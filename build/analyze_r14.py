"""Score frozen, full histories first. Detector scenarios never feed back into the scores."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.special import exprel
from scipy.stats import t as student

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from build.replay_r14 import require, sha, compare
from gsrim.diagnostics import projected_terms, observe
from gsrim.simulation import Simulation
from gsrim.scattering import screening_length, COULOMB_EV_ANGSTROM
from gsrim.scatter_table import _theta_quadrature

# Ahlgren et al., Appl. Surf. Sci. 90 (1995), Tables 1 and 2.
# Floor, floor uncertainty, range, range uncertainty, fitted width (nm), skewness
REF = [(4560,140,5180,140,138,-.36), (5000,150,5840,160,151,.17),
       (6120,180,6510,180,162,-.16), (6440,190,7250,200,175,-.29),
       (6700,200,7780,210,186,-.27)]


def read(path):
    return json.loads(path.read_text(encoding='utf8'))


def save(path,rows):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def skew(z):
    return float(np.mean(((z-z.mean())/z.std())**3))


def load(paths):
    records=[]
    logs=[]
    signatures=set()
    for path in paths:
        sim=Simulation.load_checkpoint(path)
        data=sim.records[0]
        require(sim.completed==sim.project['run']['ions']==10000 and not data[:,[9,16,23]].any()
                and np.max(abs(data[:,4:10].sum(axis=1)/1000/sim.project['ion']['energy_kev']-1))<1.e-8,
                f'bad run {path}')
        signatures.add(sim.stopping_signature)
        records.append(data)
        logs.append(sim.primary_records())
    require(len(signatures)==1 and None not in signatures,'mixed tables')
    return sim,np.concatenate(records),np.concatenate(logs)


def range_primitive(grid, stop, primitive, values):
    """Exact integral of the interpolated reciprocal continuous loss, in angstroms."""
    e=np.maximum(values,grid[0])
    require(np.all(e<=grid[-1]),'outside stopping grid')
    i=np.clip(np.searchsorted(grid,e)-1,0,len(grid)-2)
    exponent=np.log(stop[i+1]/stop[i])/np.log(grid[i+1]/grid[i])
    x=np.log(e/grid[i])
    return primitive[i]+(grid[i]/stop[i])*x*exprel((1.-exponent)*x)


def path_budget(sim,r,g):
    # Only for one homogeneous heavy-ion optical layer with every primary stopped.
    require(not r[:,0].any() and len(sim.target.layers)==1 and sim.project['ion']['z']>2
            and sim.project['physics']['transport']=='optical','wrong transport')
    sim._prepare_arrays(np)  # rebuild tables and verify the saved data signature
    p=sim.project['ion']
    grid=sim.device_se_E
    stop,primitive=sim.device_moments[0,:2]
    def length(e):
        return range_primitive(grid,stop,primitive,e)
    np.testing.assert_allclose(length(grid),primitive,rtol=2.e-13,atol=1.e-9)
    straight=float(length(p['energy_kev']*1000.))
    peak=length(g[:,11])-length(g[:,11]-g[:,8])
    other=straight-g[:,5]-peak
    require(np.min(other)>-1.e-4 and np.min(peak)>=0,'hard loss budget')
    c=.1*math.cos(math.radians(p['angle_deg']))
    terms=projected_terms(g,r,p['angle_deg'])
    parts=dict(peak_path_loss_nm=c*peak,other_path_loss_nm=c*other,
               peak_turn_loss_nm=-terms['peak_turn_nm'],
               other_turn_loss_nm=-terms['other_hard_turns_nm'],residual_nm=-terms['remaining_nm'])
    np.testing.assert_allclose(straight*c-sum(parts.values()),r[:,3]*.1,rtol=0.,atol=1.e-8)
    return parts


def collision_check(log):
    # Direct CPU quadrature for peak transfers; independent of GPU lookup interpolation.
    m1,m2=15.0001089,28.085
    a=screening_length(7,14)
    require(np.all(log[:,13]==14),'unexpected target')
    e=log[:,11]*m2/(m1+m2)*a/(COULOMB_EV_ANGSTROM*7*14)
    theta=_theta_quadrature(e,log[:,12]/a,order=128)
    kin=log[:,11]*(4*m1*m2/(m1+m2)**2)*np.sin(theta/2)**2
    return float(np.max(np.abs(theta-log[:,14]))),float(np.max(np.abs(kin-log[:,8])))


def diagnostic(sim,r,g,ref):
    floor,_,_,_,_,_=ref
    z=r[:,3]*.1
    q=z<floor
    parts=path_budget(sim,r,g)
    delta={name:float(x[q].mean()-x.mean()) for name,x in parts.items()}
    gap=float(z.mean()-z[q].mean())
    require(abs(sum(delta.values())-gap)<1.e-8,'projected deficit')
    # Signed covariance decomposition with terms centered on the whole group.
    cov={name:float(-((x-x.mean())@(z-z.mean()))/((z-z.mean())@(z-z.mean()))) for name,x in parts.items()}
    require(abs(sum(cov.values())-1.)<1.e-8,'variance budget')
    error,transfer=collision_check(g)
    return dict(n=len(z),n_shallow=int(q.sum()),shallow_variance_pct=float(100*((z[q]-z.mean())**2).sum()/((z-z.mean())**2).sum()),
                shallow_T100=int(sum(g[q,8]>=1e5)),total_T100=int(sum(g[:,8]>=1e5)),
                shallow_median_peak_keV=float(np.median(g[q,8])*.001),rest_median_peak_keV=float(np.median(g[~q,8])*.001),
                shallow_depth_gap_nm=gap,gap=delta,variance_shares=cov,
                max_angle_error_rad=error,max_transfer_error_eV=transfer)


def depth_views(energy,r,ref):
    b,db,mu,dmu,sig,sk=ref
    z=r[:,3]*.1
    ordered=np.sort(z)
    k=len(z)//100
    views={'all':z,'floor':z[z>=b],'floor_minus':z[z>=b-db],'floor_plus':z[z>=b+db],
           'shallow_1pct':ordered[k:],'deep_1pct':ordered[:-k]}
    return [dict(MeV=energy,view=label,n=len(a),mean_nm=a.mean(),sd_nm=a.std(ddof=1),skew=skew(a),
                 ref_mean_nm=mu,ref_error_nm=dmu,ref_width_nm=sig,ref_skew=sk,
                 width_error_pct=100*(a.std(ddof=1)/sig-1),mean_error_nm=a.mean()-mu)
            for label,a in views.items()]



def width_stats(r,g):
    # A backscattered primary at the front face has no implantation depth.
    implanted=r[:,0]==0
    z=r[implanted,3]*.1
    m=z<REF[3][0]
    return dict(n=len(r),implanted=len(z),reflected=int(sum(r[:,0]==1)),transmitted=int(sum(r[:,0]==2)),
                all_endpoint_sd_nm=(r[:,3]*.1).std(ddof=1),
                mean_nm=z.mean(),sd_nm=z.std(ddof=1),skew=skew(z),
                n_shallow=int(m.sum()),selected_sd_nm=z[~m].std(ddof=1),selected_skew=skew(z[~m]),
                shallow_T100=int(sum(g[implanted,8][m]>=1e5)),total_T100=int(sum(g[:,8]>=1e5)),
                total_T500=int(sum(g[:,8]>=5e5)))


def repeat(folder):
    plan=read(folder/'plan.json')
    require(plan['seeds']==list(range(141001,141009)) and plan['floor_nm']==6440,'wrong controls')
    raw=[]
    result={}
    for mode in ('optical','screened'):
        files=[folder/f'{mode}-{s}.npz' for s in plan['seeds']]
        for seed,path in zip(plan['seeds'],files):
            sim,r,g=load([path])
            require(sim.project['physics']['transport']==mode and sim.project['run']['seed']==seed
                    and sim.project['ion']['energy_kev']==9000 and np.isin(r[:,0],[0,1,2]).all(),'repeat input')
            raw.append(dict(seed=seed,mode=mode,**width_stats(r,g)))
        sim,r,g=load(files)
        result[mode]=width_stats(r,g)
        if mode=='optical':
            result['fresh_budget']=diagnostic(sim,r[r[:,0]==0],g[r[:,0]==0],REF[3])
    interval={}
    for name in ('sd_nm','selected_sd_nm','mean_nm','n_shallow','total_T100'):
        d=np.array([row[name] for row in raw]).reshape(2,-1)
        d=d[0]-d[1]
        h=student.ppf(.975,len(d)-1)*d.std(ddof=1)/np.sqrt(len(d))
        interval[name]=dict(mean=d.mean(),lower=d.mean()-h,upper=d.mean()+h)
    result['paired_seed_95pct_optical_minus_screened']=interval
    return result,raw


def trim_cases(folder):
    rows=[]
    for label in ('trim-first','trim-second'):
        by_case={}
        for name in ('C02','Q08','E05','G01','G02'):
            sim,r,g=load([folder/label/(name+'.npz')])
            by_case[name]=(r,g)
            kind='reflection' if name=='E05' else 'transmission' if name.startswith('G') else 'depth'
            for cone in ([None] if kind=='depth' else [None,10.,2.]):
                q=observe(sim,kind,cone_deg=cone)
                q.pop('response')
                rows.append(dict(case=name,series=label,**q))
        c,gc=by_case['C02']
        q,gq=by_case['Q08']
        require(np.array_equal(gc,gq) and np.array_equal(c[:,:4],q[:,:4]),'cascade feedback')
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('base',type=Path,help='Directory containing baseline.json and replay/')
    args=parser.parse_args()
    base=args.base
    folder=base/'replay'
    on=folder/'on'
    checks=[]
    frozen=read(base/'baseline.json')
    for key,digest in frozen['files'].items():
        ref=ROOT/key
        require(sha(ref)==digest,'changed R13 evidence')
        if ref.suffix=='.npz':
            for flag in ('on','off'):
                checks.append(compare(folder/flag/ref.parent.name/ref.name,ref,flag=='on'))
    require(len(checks)==44,'incomplete pairs')
    result=dict(pairs=len(checks)//2,histories=sum(q['n'] for q in checks),
                different=sum(q['different'] for q in checks),
                max_energy_rel_error=max(q['max_relative_energy_error'] for q in checks),
                max_scaled_hist_error=max(max(q['histogram_error'].values()) for q in checks))
    budgets={}
    views=[]
    for energy,ref in enumerate(REF,6):
        sim,r,g=load(sorted((on/'profiles').glob(f'N-{energy*1000}-*.npz')))
        require(len(g)==20000 and sim.project['ion']['energy_kev']==energy*1000,'missing profile')
        budgets[energy]=diagnostic(sim,r,g,ref)
        views.extend(depth_views(energy,r,ref))
        print(energy,budgets[energy]['n_shallow'],flush=True)
    result['N_original']=budgets
    result['width_mape_pct']={v:np.mean([abs(q['width_error_pct']) for q in views if q['view']==v])
                              for v in dict.fromkeys(q['view'] for q in views)}
    result['repeat'],raw=repeat(folder/'repeat')
    risk=read(base/'risk-path.json')
    for row in risk['groups']:
        require(row['path_lower']<=row['expected']<=row['path_upper'],'cross-section exposure')
        if row['group']=='fresh':
            require(result['repeat']['optical']['total_T'+str(int(row['threshold_keV']))]==row['observed'],
                    'probe reference count')
    result['risk']=risk['groups']
    sim,r,g=load(sorted((on/'profiles').glob('Se-*.npz')))
    require(len(r)==20000 and not r[:,0].any(),'Se profile')
    z=r[:,3]*.1
    result['Se_SiC']=dict(n=len(z),mean_nm=z.mean(),sd_nm=z.std(ddof=1),skew=skew(z),ref_mean_nm=87.7,
                          ref_width_nm=29.9,width_error_pct=100*(z.std(ddof=1)/29.9-1),
                          extra_sd_if_independent_gaussian_nm=math.sqrt(29.9**2-z.var(ddof=1)))
    cases=trim_cases(on)
    result['Xe_C02_Q08_equal_primaries']=20000
    foil=read(base/'foil-checked'/'response.json')['runs']
    require(len(foil)==2 and {w['seed'] for w in foil}=={141101,141102},'foil seeds')
    ar={}
    for key in ('None','11.5','2.0','0.4'):
        q=[w['views'][key] for w in foil]
        require(all(w['total']==200000 for w in q),'foil history count')
        n=sum(w['selected'] for w in q)
        mu=sum(w['selected_mean']*w['selected'] for w in q)/n
        var=sum((w['selected']-1)*w['selected_sd']**2+w['selected']*(w['selected_mean']-mu)**2 for w in q)/(n-1)
        for run in q:
            for h in [run['response']]+run.get('flight_ns',[]):
                require(abs(h['underflow']+h['overflow']+sum(h['counts'])-run['selected'])<1.e-6,'lost counts')
        ar[key]=dict(selected=n,mean_keV=mu,sd_keV=math.sqrt(var),se_keV=math.sqrt(var/n))
    result['Ar_SiC']=ar
    for w in foil:
        sim=Simulation.load_checkpoint(base/'foil-checked'/f"Ar-SiC-{w['seed']}.npz")
        require(sim.se_sources[0]==w['source'],'foil source')
        for cone,view in w['views'].items():
            again=observe(sim,'transmission',cone_deg=None if cone=='None' else float(cone),
                          edges=view['response']['edges'])
            require(all(view[k]==v for k,v in again.items()),'foil rescore')
    out=base/'analysis'
    out.mkdir(exist_ok=True)
    save(out/'depth.csv',views)
    save(out/'repeat.csv',raw)
    save(out/'primary.csv',cases)
    (out/'summary.json').write_text(json.dumps(result,allow_nan=False,indent=2),encoding='utf8')
    print('Verified',out)


if __name__=='__main__':
    main()
