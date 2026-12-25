"""Run the 118×118 matrix in ion batches with the transport kernel, not a surrogate."""
import argparse
from collections import Counter
import csv
import hashlib
from functools import lru_cache
from unittest.mock import patch
import json
from pathlib import Path
import sys
import time

import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from build.check_element_matrix import (ROOT, SYMBOLS, PER_U, HISTORIES, fixture, grid_record,
                                        run_one, SweepSimulation, iaea_index)
from gsrim import simulation as sim


def launch(cp, kernel, group):
    ref = group[0]
    n = len(group)
    if ref.use_table not in (1,2):
        raise ValueError('Unexpected sweep scattering mode')
    for s in group:
        if ((s.ns,s.nl,s.nse,s.use_table,s.use_se_table,s.transport_flags,s.lat_max_a) !=
                (2,1,ref.nse,ref.use_table,1,ref.transport_flags,ref.lat_max_a) or
                s.project['run'] != ref.project['run'] or s.project['ion']!=ref.project['ion'] or
                not np.array_equal(s.device_se_E,ref.device_se_E) or
                any(not np.array_equal(s.device_arrays[j],ref.device_arrays[j]) for j in (1,2,5,6))):
            raise ValueError('Sweep requires homogeneous inputs')
    def stack(fn):
        return cp.asarray(np.stack([fn(s) for s in group]))
    def zeros(a):
        return cp.zeros((n,*a.shape),dtype=a.dtype)
    run,ion = ref.project['run'],ref.project['ion']
    if run['mode']!='ions' or ion['angle_deg']!=0. or run['ions']!=HISTORIES:
        raise ValueError('Expected ion-only normal incidence')
    record = cp.zeros((n,HISTORIES,sim.NREC))
    i,d = np.int32,np.float64
    args = (i(HISTORIES),i(0),np.uint64(run['seed']),i(2),i(1),i(run['bins']),i(run['max_events']),
            d(ion['energy_kev']*1000.),d(0.),d(run['cutoff_ev']),d(run['impact_scale']),i(0),i(ref.use_table),
            d(ref.lat_max_a),i(1),
            *(stack(lambda s:s.device_arrays[j]) if j in (0,3,4) else cp.asarray(ref.device_arrays[j])
              for j in range(7)),
            cp.asarray(ref.device_stab) if ref.use_table==1 else stack(lambda s:s.device_stab),
            cp.asarray(ref.device_slog_eps),cp.asarray(ref.device_slog_rho),
            i(ref.ne),i(ref.nr),cp.asarray(ref.device_se_E),
            stack(lambda s:s.device_se_G),stack(lambda s:s.device_tau_G),i(ref.nse),
            record,zeros(ref.hist),zeros(ref.tracks),zeros(ref.trackcounts),zeros(ref.lateral),
            zeros(ref.spectra),i(sim.LATBINS),i(sim.EBINS),zeros(ref.sputter_elements),
            zeros(ref.detail_hist),i(ref.transport_flags),stack(lambda s:s.device_moments))
    kernel(((HISTORIES+31)//32,n),(32,),args)
    return record.get()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output',type=Path)
    ap.add_argument('--model',default='solid-merge')
    ap.add_argument('--scattering',choices=['table','nlh','adaptive'],default='nlh')
    ap.add_argument('--transport',default='condensed-bohr')
    args=ap.parse_args()
    out=args.output
    out.mkdir(exist_ok=False,parents=True)
    cp=sim.backend('gpu')
    src=(ROOT/'gsrim/kernels/transport.cu').read_text('utf8')
    kernel=cp.RawKernel(src,'transport',options=('--std=c++11','-DGSRIM_ELEMENT_SWEEP'))
    report=dict(model=args.model,transport=args.transport,engine=sim.ENGINE_REVISION,scattering=args.scattering,grid=PER_U.tolist(),
                kernel_sha256=hashlib.sha256(src.encode()).hexdigest(),histories=HISTORIES,
                csv_sha256=iaea_index().source_sha256,completed_pairs=0,direct_nodes=0,
                low_added=0,low_nodes=0,low_pairs=0,errors=[],cross_checks=[],max_relative_error=0.)
    counts=Counter()
    start=time.monotonic()
    with patch.object(sim,'load_cached_or_build',lru_cache(maxsize=1)(sim.load_cached_or_build)), \
            (out/'matrix.csv').open('w',encoding='utf-8-sig',newline='') as f:
        for ion in SYMBOLS:
            group,rows=[],[]
            for t in SYMBOLS:
                p=fixture(ion,t)
                p['physics'].update(scattering=args.scattering,stopping=args.model,transport=args.transport)
                s=SweepSimulation(p,checkpoint_path=out/'unused.npz')
                s._prepare_arrays(np)
                group.append(s)
                row=grid_record(p)
                if args.model in ('solid-adaptive','solid-response','solid-local','solid-friction'):
                    routes=s.stopping_provenance[0].get('adaptive_routes',[])
                    row['dp_knots']=' '.join(format(x,'.7g') for x in routes[0]['dpass_fraction_at_knots']) if routes else ''
                    row['dp_dominant']=sum(t['dpass_dominant_nodes'] for t in routes)
                    row['bv_dominant']=sum(t['bv_dominant_nodes'] for t in routes)
                rows.append(row)
            records=launch(cp,kernel,group)
            for j,(row,s,r) in enumerate(zip(rows,group,records,strict=True)):
                err=float(np.max(np.abs(r[:,4:10].sum(1)/10000.-1.)))
                if (not np.isfinite(r).all() or r[:,[9,16,23]].any() or err>1e-8 or
                        not np.isin(r[:,0],[0,1,2]).all() or not np.array_equal(r[:,18],np.arange(HISTORIES))):
                    raise ArithmeticError((ion,row['target'],err))
                if (ion,row['target']) in [('H','Si'),('He','Au'),('Li','Li'),('Na','O'),
                                           ('Xe','W'),('U','H'),('U','U'),('Og','Og')]:
                    _,other=run_one(s.project,out)
                    if not np.array_equal(other,r):
                        raise ArithmeticError(('batch mismatch',ion,row['target'],np.max(np.abs(other-r))))
                    report['cross_checks'].append([ion,row['target']])
                row.update(actual_source=s.se_sources[0],signature=s.stopping_signature,
                           max_rel_error=err,max_steps=int(max(r[:,10])),stopped=int(sum(r[:,0]==0)),
                           back=int(sum(r[:,0]==1)),transmitted=int(sum(r[:,0]==2)))
                if not report['completed_pairs']:
                    writer=csv.DictWriter(f,fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                counts[row['grid_source'].split(':')[0] if row['data_nodes'] else 'no_direct']+=1
                report['completed_pairs']+=1
                report['max_relative_error']=max(report['max_relative_error'],err)
                report['direct_nodes']+=row['data_nodes']
                report['low_added']+=row['low_added']
                report['low_nodes']+=row['low_data_nodes']
                report['low_pairs']+=int(row['low_data_nodes']>0)
            f.flush()
            np.savez_compressed(out/(ion+'.npz'),records=records)
            report.update(elapsed=time.monotonic()-start,direct_counts=dict(counts))
            (out/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),'utf8')
            print(ion,report['completed_pairs'],round(report['elapsed'],2),flush=True)


if __name__=='__main__':
    main()
