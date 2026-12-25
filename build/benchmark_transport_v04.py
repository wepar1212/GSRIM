"""Compare full implanted-depth distributions and escape fractions with native TRIM.

This is a model-to-model software benchmark, not independent experiment.
The input manifest names completed, parameter-matched native runs.
"""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.compare_native_precision import verify_native_setup,native_statistics
from gsrim.distribution_metrics import distribution_distance


def native_endpoints(directory):
    rows=[]
    source=directory/'SRIM Outputs'/'RANGE_3D.txt'
    for line in source.read_text(encoding='cp1252').splitlines():
        cells=line.split()
        if len(cells)==4 and cells[0].isdigit():
            rows.append([float(x) for x in cells[1:]])
    result=np.asarray(rows,dtype=float)
    if result.ndim!=2 or result.shape[1]!=3 or not np.isfinite(result).all():
        raise ValueError('Native endpoints missing or invalid')
    return result


def benchmark(manifest,output,policy_path=None):
    from gsrim import __version__
    from gsrim.simulation import ENGINE_REVISION,Simulation
    report={'software_version':__version__,'engine_revision':ENGINE_REVISION,
            'comparison':'TRIM quick ion range versus GSRIM ions; model-to-model, not experiment',
            'cases':[],'source_sha256':{}}
    sources=['gsrim/simulation.py','gsrim/project.py','gsrim/se_tables.py',
             'gsrim/iaea_stopping.py','gsrim/stopping_policy.py','gsrim/distribution_metrics.py',
             'build/benchmark_transport_v04.py']
    for rel in sources:
        report['source_sha256'][rel]=hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()
    output.parent.mkdir(parents=True,exist_ok=True)
    for case in json.loads(manifest.read_text(encoding='utf-8')):
        base=case['project'];directory=Path(case['srim_directory'])
        verify_native_setup(directory,base)
        stats=native_statistics(directory);xyz=native_endpoints(directory)
        if stats['completed']!=base['run']['ions'] or len(xyz)!=stats['implanted']:
            raise ValueError('Native population does not match manifest')
        archive=output.parent/'native-inputs-and-outputs'/case['name']
        archive.mkdir(parents=True,exist_ok=True)
        for rel in ['TRIM.IN','TDATA.txt','RANGE.txt','SRIM Outputs/RANGE_3D.txt']:
            destination=archive/rel;destination.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(directory/rel,destination)
        row={'name':case['name'],'native':stats,'project':base,'models':{},
             'native_endpoints_sha256':hashlib.sha256((directory/'SRIM Outputs/RANGE_3D.txt').read_bytes()).hexdigest()}
        for model in ['auto','quality-aware']:
            project=copy.deepcopy(base);project['physics']['stopping']=model
            if model=='quality-aware' and policy_path is not None:
                project['physics']['stopping_policy']=str(policy_path.resolve())
            with tempfile.TemporaryDirectory(prefix='gsrim-distribution-') as folder:
                sim=Simulation(project,checkpoint_path=Path(folder)/'checkpoint.npz')
                sim.start();sim.thread.join(180)
                if sim.thread.is_alive():
                    sim.cancel();sim.thread.join(30)
                    raise RuntimeError('Transport benchmark timeout')
                snap=sim.snapshot();records=np.concatenate(sim.records)
                if sim.status!='completed':
                    failure={'name':case['name'],'model':model,'project':project,
                             'status':sim.status,'error':sim.error,'stats':snap['stats'],
                             'se_sources':snap['se_sources'],
                             'stopping_provenance':snap['stopping_provenance']}
                    failed=output.parent/(case['name']+'-'+model+'-failure.json')
                    failed.write_text(json.dumps(failure,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
                    np.savez_compressed(failed.with_suffix('.npz'),records=records)
                    raise RuntimeError(f'{case["name"]}/{model}: {sim.error}; diagnostic saved to {failed}')
            endpoints=records[records[:,0]==0,1:4]
            if not len(endpoints):raise ValueError('No implanted endpoints to compare')
            distances=distribution_distance(endpoints[:,2]/10.,xyz[:,0]/10.)
            total=project['run']['ions']
            result={'stats':snap['stats'],'stopping_provenance':snap['stopping_provenance'],
                    'stopping_signature':snap['stopping_signature'],'se_sources':snap['se_sources'],
                    'implanted_depth_distribution_nm':distances,
                    'relative_mean_difference':snap['stats']['mean_range_nm']/stats['mean_range_nm']-1,
                    'relative_straggle_difference':snap['stats']['range_std_nm']/stats['range_std_nm']-1,
                    'backscatter_fraction_difference':(snap['stats']['backscattered']-stats['backscattered'])/total,
                    'transmission_fraction_difference':(snap['stats']['transmitted']-stats['transmitted'])/total}
            row['models'][model]=result
            np.savez_compressed(output.parent/(case['name']+'-'+model+'-endpoints.npz'),
                                gsrim_xyz_a=endpoints,native_depth_lateral_a=xyz)
        report['cases'].append(row)
        output.write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
        print(case['name'],{m:{'mean_difference':r['relative_mean_difference'],
                              'ks':r['implanted_depth_distribution_nm']['ks_distance'],
                              'w1_nm':r['implanted_depth_distribution_nm']['wasserstein1']}
                           for m,r in row['models'].items()},flush=True)
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--policy',type=Path)
    args=parser.parse_args();benchmark(args.manifest,args.output,args.policy)


if __name__=='__main__':
    main()
