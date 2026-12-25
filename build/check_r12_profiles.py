"""Additional implantation challenges. No fitting, random seed pairing and isolated checkpoints."""
import argparse
import copy
import json
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gsrim.project import DEFAULT
from gsrim.compounds import ELEMENTS, species_from_element
from gsrim.simulation import Simulation, ENGINE_REVISION

# Ahlgren et al., Applied Surface Science 90 (1995) 419, Tables 1 and 2.
# Mean and uncertainty from crater depth + NRB; widths are deconvolved.
SILICON='https://www.mv.helsinki.fi/home/tahlgren/Ahlgren_Range_profiles_Appl_Surf_Science_90_1995_419.pdf#page=3'
SIC='https://repository.up.ac.za/server/api/core/bitstreams/d98dd0c6-551c-4b53-a9e0-5deec530f778/content#page=4'
OBS=[('Se',200.,87.7,None,29.9,SIC)]
OBS.extend(('N',1000.*i,mu,err,width,SILICON) for i,(mu,err,width) in enumerate(
    [(5180,140,138),(5840,160,151),(6510,180,162),(7250,200,175),(7780,210,186)],6))
ARMS={'r11':('solid-adaptive','condensed-bohr'), 'scatter':('solid-adaptive','screened'),
      'stopping':('solid-response','condensed-bohr'), 'both':('solid-response','screened')}


def project(symbol,kev,model,mode,seed,n):
    sic=symbol=='Se'
    p=copy.deepcopy(DEFAULT)
    p['ion']=dict(symbol=symbol,z=ELEMENTS[symbol]['z'],energy_kev=kev,
                  mass_u=ELEMENTS['Se']['mass_u'] if sic else 15.0001089,
                  angle_deg=0. if sic else 7.)
    p['layers']=[dict(name='SiC' if sic else 'Si',thickness_a=300000.,phase='solid',
                density_g_cm3=3.21 if sic else 2.329,
                species=[species_from_element(t) for t in (['Si','C'] if sic else ['Si'])])]
    p['run'].update(seed=seed,ions=n,mode='ions',cutoff_ev=1.,impact_scale=1.,
                    max_events=500000,batch_size=min(n,10000))
    p['physics'].update(stopping=model,transport=mode,flight='stratified',scattering='table',
                        stopping_grid_nodes=320)
    return p


def check(p,path):
    sim=Simulation(p,checkpoint_path=path)
    sim._run()
    if sim.status!='completed' or sim.completed!=p['run']['ions']:
        raise RuntimeError((path,sim.status,sim.error))
    r=np.concatenate(sim.records)
    delta=np.max(abs(r[:,4:10].sum(axis=1)/(1000.*p['ion']['energy_kev'])-1.))
    x=r[r[:,0]==0,3]*.1
    if (len(x)<1000 or delta>1.e-8 or r[:,[9,16,23]].any() or not np.isfinite(r).all()
            or len(np.unique(r[:,18]))!=len(r) or np.any(r[:,0]==2)):
        raise ArithmeticError(path)
    return dict(stopped=len(x),back=int(sum(r[:,0]==1)),mean_nm=x.mean(),
                sigma_nm=x.std(ddof=1),se_nm=x.std(ddof=1)/np.sqrt(len(x)),
                max_balance=delta,project=p,source=sim.se_sources[0],signature=sim.stopping_signature)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--ions',type=int,default=10000)
    options=dict(ARMS,local=('solid-local','optical'))
    ap.add_argument('--arms',nargs='+',choices=list(options),default=list(ARMS))
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    rows=[]
    for symbol,kev,mu,err,sig,doi in OBS:
        for name in args.arms:
            stop,mode=options[name]
            for seed in (41421,76231):
                p=project(symbol,kev,stop,mode,seed,args.ions)
                label=f'{symbol}-{int(kev)}-{name}-{seed}'
                s=check(p,args.out/(label+'.npz'))
                row=dict(label=label,arm=name,seed=seed,measured_nm=mu,reported_error_nm=err,
                         measured_sigma_nm=sig,reference=doi,mean_pct=(s['mean_nm']/mu-1)*100.,
                         sigma_pct=(s['sigma_nm']/sig-1)*100.,**s)
                rows.append(row)
                print(label,round(row['mean_pct'],2),round(row['sigma_pct'],2),flush=True)
                (args.out/'summary.json').write_text(json.dumps(dict(engine=ENGINE_REVISION,rows=rows),
                                              indent=2,allow_nan=False),'utf8')


if __name__=='__main__':
    main()
