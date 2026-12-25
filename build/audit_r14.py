"""Independent conditional-area check for large transfers in the 9 MeV N/Si tests.

For each pre-impact energy E, solve T(E,b*)=threshold with CPU quadrature.
Before each independent disk draw the exceedance probability is (b*/R)**2.
Stop adding probabilities at the first exceedance. A compensated count divided
by sqrt(sum p(1-p)) is a diagnostic of sampling, not a physical accuracy test.
"""
import argparse
import json
import math
from pathlib import Path
import sys
import tempfile
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.replay_r14 import require
from gsrim.scattering import screening_length, COULOMB_EV_ANGSTROM, backend
from gsrim.scatter_table import _theta_quadrature
from gsrim.diagnostics import PRIMARY_COLUMNS
from gsrim.simulation import Simulation

LEVELS = (100000., 500000.)
STEPS = 1024


def critical_area(energy, threshold, m1, m2, order=96):
    """Return critical b squared, in square angstroms. Single-element N/Si only."""
    a=screening_length(7,14)
    eps=energy*m2/(m1+m2)*a/(COULOMB_EV_ANGSTROM*7*14)
    limit=energy*(4*m1*m2/(m1+m2)**2)
    target=2*np.arcsin(np.minimum(1.,np.sqrt(threshold/limit)))
    lo=np.zeros_like(energy)
    hi=np.full_like(energy,.1)
    require(np.all(_theta_quadrature(eps,hi/a,order)<target),'unbracketed threshold')
    for _ in range(36):
        mid=.5*(lo+hi)
        inside=_theta_quadrature(eps,mid/a,order)>=target
        lo=np.where(inside,mid,lo)
        hi=np.where(inside,hi,mid)
    return np.where(limit<=threshold,0.,(.5*(lo+hi))**2)


def make_table(m1,m2):
    scale=4*m1*m2/(m1+m2)**2
    tables=[]
    errors=[]
    for level in LEVELS:
        start=level/scale
        grid=np.geomspace(start,9.e6,STEPS+1)
        area=critical_area(grid,level,m1,m2)
        mid=critical_area(np.sqrt(grid[1:]*grid[:-1]),level,m1,m2,128)
        errors.append(float(np.max(abs((area[1:]+area[:-1])*.5-mid))/np.max(mid)))
        tables.append(area)
    require(max(errors)<1.e-4,'risk interpolation')
    return np.stack(tables),errors


# Independent geometric exposure along each traveled segment, until the first
# crossing. Bound the integral on the interpolated b^2 grid by its two endpoint
# values and (if crossed) the unique maximum. Do not use the sampled disk radius
# or the kernel rate here. Energy decreases monotonically between hard events.
LENGTH = """
        if(p.primary) {
            for(int it=0;it<2;++it) {
                double level=it==0?100000.:500000.;
                if(peak>=level)continue;
                double start=level*(15.0001089+28.085)*(15.0001089+28.085)/(4.*15.0001089*28.085);
                if(olde<=start)continue;
                const double* v=critical+it*(RISK_STEPS+1);
                int im=(it==0?PEAK0:PEAK1);
                double u0=fmin((double)RISK_STEPS,RISK_STEPS*log(olde/start)/log(9.e6/start));
                double u1=fmin((double)RISK_STEPS,RISK_STEPS*log(fmax(p.e,start)/start)/log(9.e6/start));
                int i=min(RISK_STEPS-1,(int)u0),j=min(RISK_STEPS-1,(int)u1);
                double a0=v[i]+(u0-i)*(v[i+1]-v[i]);
                double a1=v[j]+(u1-j)*(v[j+1]-v[j]);
                double upper=(u1<=im && im<=u0)?v[im]:fmax(a0,a1);
                double factor=ds*3.141592653589793*(2.329*.602214076/28.085);
                exposure[traceid*8+4+it]+=factor*fmin(a0,a1);
                exposure[traceid*8+6+it]+=factor*upper;
            }
        }
"""


# The probe is compiled only in this test process. No particle/RNG edits.
PROBE = """
        if(p.primary) {
            for(int it=0;it<2;++it) {
                double level=it==0?100000.:500000.;
                if(peak>=level) continue;
                double start=level*(m1+m2)*(m1+m2)/(4.*m1*m2);
                if(p.e<=start)continue;
                double u=fmin((double)RISK_STEPS, RISK_STEPS*log(p.e/start)/log(9.e6/start));
                int i=min(RISK_STEPS-1,(int)u);
                const double* v=critical+it*(RISK_STEPS+1);
                double prob=fmin(1.,(v[i]+(u-i)*(v[i+1]-v[i]))/(radius*radius));
                exposure[traceid*8+it]+=prob;
                exposure[traceid*8+it+2]+=prob*(1.-prob);
            }
        }
"""


class Probe(Simulation):
    def prepare(self):
        super().prepare()
        cp=backend('gpu')
        src=(ROOT/'gsrim/kernels/transport.cu').read_text(encoding='utf8')
        param=',double* primary_log'
        here='double b=radius*sqrt(uniform(rng));'
        require(src.count(param)==src.count(here)==1,'kernel probe locations')
        src=src.replace(param,param+',const double* critical,double* exposure').replace(here,PROBE+here)
        end='if(p.primary)primary_path+=ds;'
        require(src.count(end)==1,'missing step probe')
        src=src.replace(end,end+LENGTH)
        self.sums=cp.zeros((self.project['run']['ions'],8),dtype=cp.float64)
        table=cp.asarray(self.table)
        peaks=[]
        for v in self.table:
            i=int(np.argmax(v))
            require(np.all(np.diff(v[:i+1])>=0.) and np.all(np.diff(v[i:])<=0.),'not unimodal')
            peaks.append(i)
        kernel=cp.RawKernel(src,'transport',options=('--std=c++11',f'-DGSRIM_DIAGNOSTICS={len(PRIMARY_COLUMNS)}',
                                                     f'-DPEAK0={peaks[0]}',f'-DPEAK1={peaks[1]}',
                                                     f'-DRISK_STEPS={STEPS}'))
        self.kernel=lambda grid,block,args:kernel(grid,block,args+(table,self.sums))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('replay',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    require(not args.output.exists(),'choose a fresh output file')
    first=sorted((args.replay/'on/profiles').glob('N-9000-*.npz'))
    fresh=sorted((args.replay/'repeat').glob('optical-*.npz'))
    require(len(first)==2 and len(fresh)==8,'expected ten runs')
    table,errors=make_table(15.0001089,28.085)
    results=[]
    for file in first+fresh:
        saved=Simulation.load_checkpoint(file)
        p=saved.project
        require(p['ion']['symbol']=='N' and p['ion']['energy_kev']==9000 and
                p['ion']['mass_u']==15.0001089 and len(p['layers'])==1 and
                [(s['z'],s['mass_u']) for s in p['layers'][0]['species']]==[(14,28.085)] and
                p['layers'][0]['density_g_cm3']==2.329 and p['physics']['flight']=='stratified' and
                p['physics']['transport']=='optical' and p['physics']['scattering']=='table' and
                p['run']['mode']=='ions' and p['run']['ions']==10000,'invalid risk project')
        with tempfile.TemporaryDirectory(prefix='gsrim-risk-') as tmp:
            probe=Probe(p,checkpoint_path=Path(tmp)/'probe.npz')
            probe.table=table
            probe._run()
            require(probe.status=='completed',probe.error)
            require(np.array_equal(np.concatenate(probe.records),saved.records[0]) and
                    np.array_equal(probe.primary_records(),saved.primary_records()),'instrument changed path')
            totals=probe.sums.get().sum(0)
        for j,level in enumerate(LEVELS):
            count=int(np.sum(saved.primary_records()[:,8]>=level))
            results.append(dict(seed=p['run']['seed'],group='original' if file in first else 'fresh',
                                threshold_keV=level/1000,observed=count,expected=float(totals[j]),
                                variance=float(totals[j+2]),path_lower=float(totals[j+4]),
                                path_upper=float(totals[j+6])))
        print(file.name,'matched',flush=True)
    groups=[]
    for group in ['original','fresh','all']:
        for level in LEVELS:
            rows=[u for u in results if (group=='all' or u['group']==group) and u['threshold_keV']==level/1000]
            n,expected,var=[sum(r[k] for r in rows) for k in ('observed','expected','variance')]
            groups.append(dict(group=group,threshold_keV=level/1000,n=10000*len(rows),observed=n,
                               expected=expected,standardized_difference=(n-expected)/math.sqrt(var),
                               path_lower=sum(r['path_lower'] for r in rows),
                               path_upper=sum(r['path_upper'] for r in rows)))
    args.output.write_text(json.dumps(dict(midpoint_error_relative_to_peak=errors,rows=results,groups=groups),
                                      indent=2,allow_nan=False),encoding='utf8')
    print(groups)


if __name__=='__main__':
    main()
