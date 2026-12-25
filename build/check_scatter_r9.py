"""Check production GPU lookup, including edge and slow recoil regions."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gsrim.scatter_table import load_cached_or_build
from gsrim.scattering import backend, phi


def reference(e, b, order):
    # Dimensionless closest approach, bracketed by doubling from max(b,1).
    # Rewrite 1 - A u² - sum B_i u exp(-a_i r0 (1/u-1)) using
    # A + sum B_i = 1 at r0. No subtraction of near-equal O(1) terms.
    lo=b.copy()
    hi=np.maximum(1., b)*2.
    def f(r):
        return 1.-(b/r)**2-phi(r)/(e*r)
    while np.any(f(hi)<0):
        hi=np.where(f(hi)<0,2*hi,hi)
    for _ in range(64):
        m=(lo+hi)*.5
        good=f(m)>0
        lo=np.where(good,lo,m)
        hi=np.where(good,m,hi)
    r=.5*(lo+hi)
    a=(b/r)**2
    terms=[(c*np.exp(-k*r)/(e*r),k*r) for c,k in
           [(.1818,3.2),(.5099,.9423),(.2802,.4029),(.02817,.2016)]]
    q,w=np.polynomial.legendre.leggauss(order)
    value=0.
    for t,weight in zip((q+1.)*.5,w):
        x=t*t
        u=1.-x
        rad=a*x*(2-x)+sum(c*(x-u*np.expm1(-k*x/u)) for c,k in terms)
        value+=weight*t/np.sqrt(rad)
    return np.maximum(0.,np.pi-2.*b/r*value)


def evaluate(e,b,tab,root=ROOT):
    cp=backend('gpu')
    src=(root/'gsrim/kernels/transport.cu').read_text('utf8')
    if root!=ROOT:
        src+='''
        __device__ bool interior_zbl(const double *le,const double *lb,int ne,int nb,double e,double b){
            return e>=exp(le[0]) && e<=exp(le[ne-1]) && b>=exp(lb[0]) && b<=exp(lb[nb-1]);
        }
        '''
    kernel=cp.RawKernel(src+'''
    extern "C" __global__ void probe(const double *e,const double *b, const double *t,
        const double *le,const double *lb,int ne,int nb,int n,const double* q,
        const double* w,double *out){
        int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
        out[i]=!interior_zbl(le,lb,ne,nb,e[i],b[i])
               ? theta_quadrature(e[i],b[i],1.,1.,q,w)
               : theta_table(t,le,lb,ne,nb,e[i],b[i]);
    }''','probe')
    q,w=np.polynomial.legendre.leggauss(64)
    arr=[cp.asarray(x) for x in (e,b,tab['theta'],tab['log_eps'],tab['log_rho'])]
    out=cp.empty_like(arr[0])
    kernel(((len(e)+127)//128,),(128,),(*arr,np.int32(len(arr[3])),np.int32(len(arr[4])),
          np.int32(len(e)),cp.asarray((q+1)*.5),cp.asarray(w*.5),out))
    return cp.asnumpy(out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--seed',type=int,default=41421)
    p.add_argument('--baseline',type=Path,required=True,help='Frozen Revision 8 root with its saved ZBL table')
    args=p.parse_args()
    rng=np.random.default_rng(args.seed)
    e=10**rng.uniform(-9.,8.,65536)
    b=10**rng.uniform(-6.,np.log10(64.),len(e))
    a=reference(e,b,96)
    ref=reference(e,b,160)
    arrays=dict(eps=e,rho=b,reference=ref)
    summary={'seed':args.seed,'reference_96_160_max_rad':float(np.max(np.abs(a-ref)))}
    with np.load(args.baseline/'results/tables/zbl_theta_v2_512x512_q40.npz',allow_pickle=False) as table:
        old=dict(table)
    for key,table,root in [('r8',old,args.baseline),('r9',load_cached_or_build(),ROOT)]:
        v=evaluate(e,b,table,root)
        if not np.isfinite(v).all():
            raise ArithmeticError('invalid angles')
        arrays[key]=v
        stats=summary[key]={}
        for label,mask in [('common',e>=1e-4),('slow',e<1e-4),('all',e>0.)]:
            err=np.abs(v[mask]-ref[mask])
            tr=np.abs(np.sin(v[mask]/2)**2-np.sin(ref[mask]/2)**2)
            worst=np.flatnonzero(mask)[err.argmax()]
            stats[label]=dict(n=len(err),angle_rad_p50_p95_p99_max=np.percentile(err,[50,95,99,100]).tolist(),
                              transfer_over_tmax_p95_p99_max=np.percentile(tr,[95,99,100]).tolist(),
                              worst_eps_rho=[e[worst],b[worst]])
    np.savez_compressed(args.output.with_suffix('.npz'),**arrays)
    args.output.with_suffix('.json').write_text(json.dumps(summary,indent=2,allow_nan=False),'utf8')
    print(summary)


if __name__=='__main__':
    main()
