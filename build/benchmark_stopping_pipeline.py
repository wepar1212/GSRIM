"""Reproducible before/after diagnostics; differences are not experimental errors."""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def cases(ions):
    from gsrim.compounds import layer_from_compound, get_element
    from gsrim.project import DEFAULT
    for ion, material, energy in [('H','Si',10),('He','Si',50),('Ar','Si',100),
                                  ('Fe','Fe',100),('Au','W',100),
                                  ('H','SiO2',100),('He','SiO2',100),('He','SiC',100)]:
        p = copy.deepcopy(DEFAULT)
        p['name'] = f'{ion}-{material}-{energy:g}keV'
        p['ion'] = {'symbol':ion, **get_element(ion), 'energy_kev':energy, 'angle_deg':0.}
        p['layers'] = [layer_from_compound(material, thickness_a=100000.)]
        p['physics'] = {'stopping':'auto', 'scattering':'table', 'validated':False}
        p['run'].update(ions=ions, batch_size=min(ions,4096), mode='ions', seed=41421,
                        bins=200, cutoff_ev=3., max_events=100000)
        yield p


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--ions', type=int, default=2048)
    args = parser.parse_args()
    report = {'purpose':__doc__, 'cases':[], 'source_sha256':{}}
    for rel in ['gsrim/iaea_stopping.py','gsrim/se_tables.py','gsrim/simulation.py']:
        report['source_sha256'][rel] = hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()
    # Import only after isolating the autosave location; never touch GUI runs.
    with tempfile.TemporaryDirectory(prefix='gsrim-precision-') as temp:
        os.environ['GSRIM_RESULTS_DIR'] = temp
        from gsrim.simulation import Simulation, ENGINE_REVISION
        report['engine_revision'] = ENGINE_REVISION
        for project in cases(args.ions):
            sim = Simulation(project, checkpoint_path=Path(temp)/(project['name']+'.npz'))
            started = time.perf_counter()
            sim.start()
            sim.thread.join(90)
            if sim.thread.is_alive():
                sim.cancel(); sim.thread.join(15)
                raise RuntimeError('Timed out: '+project['name'])
            snap = sim.snapshot()
            result = {'name':project['name'], 'project':project, 'status':sim.status,
                      'error':sim.error, 'elapsed_s':time.perf_counter()-started,
                      'se_sources':snap['se_sources'], 'stats':snap['stats'],
                      'stopping_provenance':snap.get('stopping_provenance',[])}
            report['cases'].append(result)
            args.output.parent.mkdir(parents=True,exist_ok=True)
            args.output.write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
            print(json.dumps({k:result[k] for k in ['name','status','se_sources','error']},ensure_ascii=False),flush=True)
            if sim.status!='completed':raise RuntimeError(sim.error)


if __name__ == '__main__':
    main()
