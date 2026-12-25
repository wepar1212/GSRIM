"""Compare matched ion-range cases with completed native TRIM runs.

The manifest records complete GSRIM inputs and isolated native run locations.
Native endpoints, rather than binned profiles, supply mean and straggling.
This compares models; it is not independent experimental validation.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys
import tempfile

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))


def native_statistics(directory):
    text=(directory/'TDATA.txt').read_text(encoding='cp1252')
    def count(label):
        match=re.search(re.escape(label)+r'\s*=\s*(\d+)',text)
        if match is None:
            raise ValueError('Missing native completion field: '+label)
        return int(match.group(1))
    total=count('Total Ions calculated')
    back=count('Total Backscattered Ions')
    transmitted=count('Total Transmitted Ions')
    endpoints=[]
    identities=[]
    for line in (directory/'SRIM Outputs'/'RANGE_3D.txt').read_text(encoding='cp1252').splitlines():
        cells=line.split()
        if len(cells)==4 and cells[0].isdigit():
            identities.append(int(cells[0]))
            endpoints.append([float(x) for x in cells[1:]])
    data=np.asarray(endpoints,dtype=float)
    if (data.ndim!=2 or data.shape[1]!=3 or not np.isfinite(data).all()
        or len(set(identities))!=len(data) or len(data)+back+transmitted!=total):
        raise ValueError('Native population/endpoint completion does not reconcile')
    depth=data[:,0]/10.
    return {'completed':total,'implanted':len(depth),'backscattered':back,'transmitted':transmitted,
            'mean_range_nm':float(depth.mean()),'range_std_nm':float(depth.std()),
            'mean_range_se_nm':float(depth.std()/np.sqrt(len(depth))),
            'quantity':'Final implanted-ion depth; escaping ions excluded; unbinned endpoints'}


def verify_native_setup(directory,project):
    """Verify actual native output, not merely the intended TRIM.IN filename."""
    if len(project['layers'])!=1:
        raise ValueError('This comparison harness verifies one-layer cases only')
    text=(directory/'TDATA.txt').read_text(encoding='cp1252')
    ion=re.search(r'Ion\s*=\s*(\w+)\s*\(\s*(\d+)\)\s*Ion Mass=\s*([\d.E+-]+)',text)
    energy=re.search(r'Energy\s*=\s*([\d.E+-]+)\s*keV',text)
    if (ion is None or energy is None or ion.group(1)!=project['ion']['symbol']
        or int(ion.group(2))!=project['ion']['z']
        or abs(float(ion.group(3))-project['ion']['mass_u'])>5.1e-5
        or not np.isclose(float(energy.group(1)),project['ion']['energy_kev'],rtol=1e-6)):
        raise ValueError('Actual native ion/energy/mass does not match project')
    angle=re.search(r'Ion Angle to Surface\s*=\s*([\d.E+-]+)',text)
    density=re.search(r'=\s*([\d.E+-]+)\s*g/cm3',text)
    thickness=re.search(r'Bottom Depth=\s*([\d.E+-]+)\s*A',text)
    layer=project['layers'][0]
    if (angle is None or density is None or thickness is None
        or not np.isclose(float(angle.group(1)),project['ion']['angle_deg'],atol=.001)
        or not np.isclose(float(density.group(1)),layer['density_g_cm3'],rtol=1e-4)
        or not np.isclose(float(thickness.group(1)),layer['thickness_a'],rtol=1e-4)):
        raise ValueError('Actual native angle/density/thickness does not match project')
    actual={s:float(pct)/100 for s,pct in re.findall(
        r'([A-Z][a-z]?)\s*=\s*([\d.E+-]+)\s*Atomic Percent',text)}
    total=sum(s['amount'] for s in layer['species'])
    expected={s['symbol']:s['amount']/total for s in layer['species']}
    if (actual.keys()!=expected.keys() or any(
            # TDATA prints/truncates atomic percentages to one decimal place.
            not np.isclose(actual[s],expected[s],rtol=0,atol=.00101) for s in expected)):
        raise ValueError('Actual native target composition does not match project')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    from gsrim.simulation import Simulation,ENGINE_REVISION
    manifest=json.loads(args.manifest.read_text(encoding='utf-8'))
    report={'engine_revision':ENGINE_REVISION,'purpose':__doc__,'cases':[]}
    for case in manifest:
        directory=Path(case['srim_directory'])
        project=case['project']
        verify_native_setup(directory,project)
        native=native_statistics(directory)
        if native['completed']!=project['run']['ions']:
            raise ValueError('Native/GSRIM requested populations differ')
        archive=args.output.parent/'native-inputs-and-outputs'/case['name']
        archive.mkdir(parents=True,exist_ok=True)
        hashes={}
        for rel in ['TRIM.IN','TDATA.txt','RANGE.txt','SRIM Outputs/RANGE_3D.txt','SRIM Restore/TDATA.sav']:
            source=directory/rel
            dest=archive/rel
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(source,dest)
            hashes[rel]=hashlib.sha256(source.read_bytes()).hexdigest()
        with tempfile.TemporaryDirectory(prefix='gsrim-native-reference-') as folder:
            sim=Simulation(project,checkpoint_path=Path(folder)/'checkpoint.npz')
            sim.start();sim.thread.join(120)
            if sim.thread.is_alive():
                sim.cancel();sim.thread.join(30)
                raise RuntimeError('GSRIM comparison timed out')
            if sim.status!='completed':
                raise RuntimeError(sim.error)
            snapshot=sim.snapshot()
        result={'name':case['name'],'project':project,'srim_directory':str(directory),
                'native':native,'native_file_sha256':hashes,
                'gsrim':snapshot['stats'],'se_sources':snapshot['se_sources'],
                'stopping_provenance':snapshot['stopping_provenance'],
                'stopping_signature':snapshot['stopping_signature'],
                'relative_mean_difference':snapshot['stats']['mean_range_nm']/native['mean_range_nm']-1,
                'comparison_limits':case['comparison_limits']}
        report['cases'].append(result)
        args.output.write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
        print(json.dumps({'case':case['name'],'native':native,
                          'gsrim_nm':snapshot['stats']['mean_range_nm'],
                          'relative_difference':result['relative_mean_difference']},ensure_ascii=False),flush=True)


if __name__=='__main__':
    main()
