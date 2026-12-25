"""Read the delivered SRIM-2013.00 records. Compare with the logged GSRIM primaries."""
import argparse
from pathlib import Path
import json
import re
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.benchmark_remote34 import parse_run, specification, RUNS
from build.replay_r14 import require, sha
from build.analyze_r14 import load, save
from gsrim.diagnostics import beam_coordinates


def native_exit(d,angle,back,expected):
    file,tag=('BACKSCAT.txt','B') if back else ('TRANSMIT.txt','T')
    lines=(d/'SRIM Outputs'/file).read_text('latin1').splitlines()
    require('Cos(X)' in ' '.join(lines[:12]),'missing native angle header')
    # X normal into target, Y in the tilt plane. Keep all exiting ions.
    x=np.array([[float(s[9:].split()[0]),*map(float,s[-30:].split())] for s in lines
                if re.match('^'+tag+r' *\d',s)])
    require(x.shape==(expected,4) and np.isfinite(x).all() and
            np.all(abs(np.linalg.norm(x[:,1:],axis=1)-1)<1.e-6) and
            np.all(x[:,1]<0 if back else x[:,1]>0),'native exit data')
    a=np.deg2rad(angle)
    normal,u,v=x[:,1:].T
    along=normal*np.cos(a)+u*np.sin(a)
    if back:
        along=-along
    side=u*np.cos(a)-normal*np.sin(a)
    polar=np.degrees(np.arctan2(np.hypot(side,v),along))
    if angle:
        require(abs(np.median(u)-np.sin(a))<.02 and abs(np.median(v))<.02,'tilt plane')
    return x[:,0],polar


def angle_rows(key,label,e,deg,n):
    rows=[]
    for bound in (None,2,10,30,60):
        val=e[deg<=bound] if bound is not None else e
        rows.append(dict(case=key,sample=label,incident=n,cone_half_deg=bound,n=len(val),
                         incident_pct=100*len(val)/n,energy_mean_eV=val.mean() if len(val) else None,
                         energy_sd_eV=val.std(ddof=1) if len(val)>1 else None))
    return rows


def details(key,e,polar,n):
    if key=='E05':
        edges=[0,100,250,500,750,1000]
        return dict(reflected=len(e),reflected_pct=100*len(e)/n,energy_edges_eV=edges,
                    per_incident_pct=(np.histogram(e,bins=edges)[0]*100/n).tolist(),
                    cutoff_1eV=int(sum(e==1.)))
    # This statistic uses the full-sample center, including large-angle events.
    m=polar>10.
    return dict(n=len(e),outside_10deg=int(sum(m)),median_angle_deg=np.median(polar),
                energy_sd_eV=e.std(ddof=1),
                outside_10deg_variance_pct=100*np.sum((e[m]-e.mean())**2)/np.sum((e-e.mean())**2))


def main(base):
    out=base/'references'
    out.mkdir(exist_ok=True)
    specs,targets=specification()
    result={}
    rows=[]
    for key in ('C02','Q08','E05','G01','G02'):
        d,=RUNS.glob(key+'_*')
        report,z,energy=parse_run(d,specs[key],targets)
        src=sorted((base/'replay/on').glob('trim-*/'+key+'.npz'))
        sim,r,g=load(src)
        p=sim.project
        require(len(r)==20000 and all(p[k]==report['project'][k] for k in ['ion','layers']),'mismatch')
        record={k:v for k,v in report.items() if k!='project'}
        record['native_sha256']={s:sha(d/s) for s in ('TRIM.IN','TDATA.txt','SRIM Restore/TDATA.sav',
                                'SRIM Outputs/RANGE_3D.txt','SRIM Outputs/TRANSMIT.txt','SRIM Outputs/BACKSCAT.txt')}
        result[key]=record
        if key in ('C02','Q08'):
            record.update(native_mean_nm=z.mean()*.1,native_sd_nm=z.std(ddof=1)*.1,
                          pooled_depth_nm=r[:,3].mean()*.1)
            continue
        back=key=='E05'
        a=p['ion']['angle_deg']
        nh=report['back' if back else 'transmitted']
        e,polar=native_exit(d,a,back,nh)
        require(np.all(e<=p['ion']['energy_kev']*1.e3) and (back or np.array_equal(e,energy)),'native units')
        rows+=angle_rows(key,'SRIM-2013.00',e,polar,10000)
        record['native']=details(key,e,polar,10000)
        mask=r[:,0]==(1 if back else 2)
        e=g[mask,1]
        polar=beam_coordinates(g[mask],a,reverse=back)[0]
        record['R14']=details(key,e,polar,len(r))
        rows+=angle_rows(key,'R14',e,polar,len(r))
        if back:
            record['R14'].update(peak_turn_forward_to_backward=int(sum((g[mask,15]>0)&(g[mask,16]<0))),
                                 median_peak_eV=np.median(g[mask,8]),median_peak_depth_nm=np.median(g[mask,9])*.1,
                                 median_peak_before_eV=np.median(g[mask,11]))
        print(key,record.get('R14',record.get('native_mean_nm')),flush=True)
    save(out/'angle.csv',rows)
    (out/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf8')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('base',type=Path)
    main(ap.parse_args().base)
