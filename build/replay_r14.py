"""Re-run a frozen set with logging off and on. Neither invocation runs SRIM."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gsrim.simulation import Simulation, ENGINE_REVISION


def require(ok, what):
    if not ok:
        raise RuntimeError(what)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_one(project, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    require(not path.exists(), f'Use a new checkpoint path: {path}')
    sim = Simulation(project, checkpoint_path=path)
    sim._run()
    require(sim.status == 'completed', f'{path}: {sim.error}')
    check = Simulation.load_checkpoint(path)
    require(check.completed == project['run']['ions'], path)
    return check


def compare(path, reference, enabled):
    with np.load(path, allow_pickle=False) as d, np.load(reference, allow_pickle=False) as ref:
        require(int(ref['engine_revision']) == 13 and int(d['engine_revision']) == 14, 'revision')
        require(('primary_log' in d) == enabled, 'diagnostic flag')
        a, b = d['records'], ref['records']
        require(len(a) == 10000 and a.shape == b.shape and not a[:,[9,16,23]].any(), 'incomplete')
        require(np.isfinite(a).all() and np.array_equal(a[:,18],np.arange(len(a))), 'IDs')
        project = json.loads(str(d['project']))
        orig = json.loads(str(ref['project']))
        for p in (project,orig):
            p['run'].pop('batch_size',None)
            p['run'].pop('primary_diagnostics',None)
        require(project == orig, 'project changed')
        require(d['stopping_signature'] == ref['stopping_signature'] and
                d['se_sources'] == ref['se_sources'], 'stopping data')
        ledger = float(np.max(abs(a[:,4:10].sum(axis=1)/(project['ion']['energy_kev']*1000)-1.)))
        require(ledger < 1.e-8, 'energy ledger')
        diff = int(np.count_nonzero(np.any(a!=b,axis=1)))
        require(diff==0, f'{path.name} changed {diff} individual histories')
        for key in ('tracks','trackcounts','lateral','spectra','sputter_elements'):
            require(np.array_equal(d[key],ref[key]), f'{path.name} {key}')
        # Sums of floating energies can differ by GPU atomic addition order.
        err = {}
        for key in ('hist','detail_hist'):
            x,y = d[key],ref[key]
            ratio = float(np.max(np.abs(x-y)/np.maximum(1.,np.abs(y))))
            require(ratio<1.e-8, f'{path.name} {key} scaled discrepancy {ratio}')
            err[key] = ratio
        require(np.array_equal(d['hist'][[0,3,4]],ref['hist'][[0,3,4]]),'counts')
        return dict(n=len(a),different=diff,max_relative_energy_error=ledger,
                    histogram_error=err,signature=str(d['stopping_signature']),sha256=sha(path),
                    source=json.loads(str(d['se_sources']))[0],elapsed_s=float(d['elapsed']))


def repeat_nitrogen(out):
    """New seeds isolate sampling scatter. Both modes use identical N/Si stopping."""
    source=out/'on/profiles/N-9000-local-41421.npz'
    project=Simulation.load_checkpoint(source).project
    path=out/'repeat'
    path.mkdir(exist_ok=False)
    plan=dict(seeds=list(range(141001,141009)),transport=['screened','optical'],
              energy_MeV=9,thresholds_keV=[100,500],floor_nm=6440,
              compare=['unconditional width','depth skew','shallow fraction',
                       'peak transfer exceedance','width after nominal floor'])
    (path/'plan.json').write_text(json.dumps(plan,indent=2),encoding='utf8')
    for seed in plan['seeds']:
        project['run']['seed']=seed
        for mode in plan['transport']:
            project['physics']['transport']=mode
            sim=run_one(project,path/f'{mode}-{seed}.npz')
            print(seed,mode,len(sim.primary_records()),round(sim.elapsed,2),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('baseline',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('--resume',action='store_true',help='Recheck already completed cases in this directory')
    parser.add_argument('--repeat',action='store_true',help='Additionally run eight new paired N/Si seeds')
    args=parser.parse_args()
    require(ENGINE_REVISION==14,'requires Revision 14')
    frozen=json.loads(args.baseline.read_text(encoding='utf8'))
    inputs=[]
    for rel,digest in frozen['files'].items():
        path=ROOT/rel
        require(sha(path)==digest, f'Input changed: {rel}')
        if path.suffix=='.npz':
            inputs.append(path)
    require(len(inputs)==22,'frozen benchmark requires 22 cases')
    args.out.mkdir(parents=True,exist_ok=args.resume)
    result={}
    for reference in inputs:
        with np.load(reference,allow_pickle=False) as data:
            project=json.loads(str(data['project']))
        for enabled in (True,False):
            name=('on' if enabled else 'off')+'/'+reference.parent.name+'/'+reference.name
            dest=args.out/name
            project['run']['primary_diagnostics']=enabled
            if args.resume and dest.exists():
                Simulation.load_checkpoint(dest)
            else:
                run_one(project,dest)
            result[name]=compare(dest,reference,enabled)
            print(name,result[name]['n'],round(result[name]['elapsed_s'],2),flush=True)
            (args.out/'comparison.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    print('All paired cases reproduced the frozen histories.')
    if args.repeat:
        repeat_nitrogen(args.out)


if __name__=='__main__':
    main()
