"""Matched native depth distributions before/after the device path correction.

The legacy arm uses the frozen 0.4 CUDA kernel with the same auto stopping
tables. This is a numerical-component A/B, not a new blind experiment.
"""
from pathlib import Path
import argparse
import copy
import hashlib
import json
import shutil
import sys
import tempfile
import zipfile
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.compare_native_precision import verify_native_setup,native_statistics
from build.benchmark_transport_v04 import native_endpoints
from gsrim.distribution_metrics import distribution_distance


def run(manifest,output,baseline):
    from gsrim.simulation import Simulation,ENGINE_REVISION
    from gsrim.scattering import backend
    from gsrim import __version__
    with zipfile.ZipFile(baseline) as archive:
        old_kernel=archive.read('gsrim/kernels/transport.cu').decode('utf-8')

    class LegacyPath(Simulation):
        def prepare(self):
            super().prepare()
            self.kernel=backend('gpu').RawKernel(old_kernel,'transport',options=('--std=c++11',))
            self.kernel.compile()

    report={'version':__version__,'engine_revision':ENGINE_REVISION,'scope':__doc__,
        'legacy_kernel_sha256':hashlib.sha256(old_kernel.encode()).hexdigest(),
        'current_kernel_sha256':hashlib.sha256((ROOT/'gsrim/kernels/transport.cu').read_bytes()).hexdigest(),
        'manifest_sha256':hashlib.sha256(manifest.read_bytes()).hexdigest(),'cases':[]}
    output.parent.mkdir(parents=True,exist_ok=True)
    for case in json.loads(manifest.read_text(encoding='utf-8')):
        p=case['project'];directory=Path(case['srim_directory'])
        verify_native_setup(directory,p)
        reference=native_statistics(directory);xyz=native_endpoints(directory)
        if reference['completed']!=p['run']['ions']:
            raise ValueError('Native computation incomplete: '+case['name'])
        dest=output.parent/'native-inputs-and-outputs'/case['name']
        hashes={}
        for rel in ['TRIM.IN','TDATA.txt','RANGE.txt','SRIM Outputs/RANGE_3D.txt','SRIM Restore/TDATA.sav']:
            src=directory/rel;target=dest/rel;target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src,target);hashes[rel]=hashlib.sha256(src.read_bytes()).hexdigest()
        row={'name':case['name'],'project':p,'native':reference,'native_files_sha256':hashes,'models':{}}
        for label,cls in [('legacy-linear-path',LegacyPath),('power-law-path',Simulation)]:
            project=copy.deepcopy(p);project['physics']['stopping']='auto'
            with tempfile.TemporaryDirectory(prefix='gsrim-transport-v05-') as folder:
                sim=cls(project,checkpoint_path=Path(folder)/'checkpoint.npz')
                sim.start();sim.thread.join(240)
                if sim.thread.is_alive():
                    sim.cancel();sim.thread.join(30)
                    raise RuntimeError('Timed out: '+case['name']+'/'+label)
                snap=sim.snapshot();records=np.concatenate(sim.records)
            result={'status':sim.status,'error':sim.error,'stats':snap['stats'],
                    'se_sources':snap['se_sources'],'stopping_signature':snap['stopping_signature']}
            if sim.status=='completed':
                endpoints=records[records[:,0]==0,1:4]
                result['depth_nm']=distribution_distance(endpoints[:,2]/10,xyz[:,0]/10)
                result['mean_difference']=snap['stats']['mean_range_nm']/reference['mean_range_nm']-1
                result['std_difference']=snap['stats']['range_std_nm']/reference['range_std_nm']-1
                result['backscatter_fraction_difference']=(snap['stats']['backscattered']-reference['backscattered'])/project['run']['ions']
                result['transmission_fraction_difference']=(snap['stats']['transmitted']-reference['transmitted'])/project['run']['ions']
            np.savez_compressed(output.parent/(case['name']+'-'+label+'.npz'),records=records,native_endpoints_a=xyz)
            row['models'][label]=result
        row['stopping_tables_identical_between_arms']=(row['models']['legacy-linear-path']['stopping_signature']==row['models']['power-law-path']['stopping_signature'])
        report['cases'].append(row)
        output.write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
        print(json.dumps({'case':case['name'],'models':{m:{'status':r['status'],'mean_difference':r.get('mean_difference'),'ks':r.get('depth_nm',{}).get('ks_distance')} for m,r in row['models'].items()}}),flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--baseline',type=Path,default=ROOT/'results/release-0.5-20261101/baseline-source-0.4.zip')
    args=parser.parse_args();run(args.manifest,args.output,args.baseline)
