"""Validate the production CUDA pair interpolation and quadrature independently."""
from pathlib import Path
import sys
import argparse
import json
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gsrim.pair_physics import pair, device_table, pair_angles, PAIR_GRID_ID, PAIR_SIZE
from gsrim.scattering import backend, COULOMB_EV_ANGSTROM, screening_length

SOURCE = (Path(__file__).resolve().parents[1]/'gsrim/kernels/transport.cu').read_text('utf8')
PROBE = r'''
extern "C" __global__ void angles(const double *s,const double *le,const double *lb,int ne,int nr,
    const double *e,const double *b,double a,double k,const double *q,const double *w,double *x,double *y,int n) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    x[i]=theta_pair(e[i],b[i],a,k,s+PAIR_SIZE,q,w);
    y[i]=cached_pair(s+4*PAIR_SIZE,le,lb,ne,nr,e[i],b[i],a,k,s+PAIR_SIZE,q,w);
}'''


def evaluate(z1,z2,e,b,adaptive=False):
    cp = backend('gpu')
    p = np.zeros((2,2,PAIR_SIZE))
    c = pair(z1,z2,adaptive)
    if c is not None:
        p[0,1] = c
    qq, ww = np.polynomial.legendre.leggauss(64)
    q,w = cp.asarray((qq+1)/2),cp.asarray(ww/2)
    s,le,lb = device_table(cp,SOURCE,p,[('',z1,0.),('',z2,0.)],q,w)
    kernel = cp.RawKernel(SOURCE+PROBE,'angles',options=('--std=c++11',))
    x,y = cp.zeros(len(e)),cp.zeros(len(e))
    kernel(((len(e)+127)//128,), (128,), (s,le,lb,np.int32(len(le)),np.int32(len(lb)),
        cp.asarray(e),cp.asarray(b),np.float64(screening_length(z1,z2)),
        np.float64(COULOMB_EV_ANGSTROM*z1*z2),q,w,x,y,np.int32(len(e))))
    return cp.asnumpy(x),cp.asnumpy(y)


def stress():
    """Dense scan over the high-energy edge of the former cache guard."""
    result={}
    for z in (54,92,79,74):
        c=pair(z,z,True)
        if c is None:
            raise ValueError('Expected a supported pair')
        e=np.geomspace(6.e4*c[12]*1.00001,4.e6,65)
        e,t=[x.ravel() for x in np.meshgrid(e,np.linspace(-.009,.009,101))]
        b=c[6]*np.sqrt(1.-c[12]/e)*np.exp(t)
        x,y=evaluate(z,z,e,b,True)
        ref=pair_angles(e,b,z,z,128,adaptive=True)
        err=np.abs(y-ref)
        result[str(z)]=dict(inner_ev=float(c[12]),n=len(e),max_quad=float(max(abs(x-ref))),
                            max_table=float(max(err)),above=int(sum(err>=1.e-7)))
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--seed',type=int,default=41421)
    ap.add_argument('--n',type=int,default=8192)
    ap.add_argument('--adaptive',action='store_true')
    args=ap.parse_args()
    rng=np.random.default_rng(args.seed)
    summary=dict(grid=PAIR_GRID_ID,adaptive=args.adaptive,seed=args.seed,samples_per_pair=args.n,pairs={})
    pairs=[(1,14),(2,14),(54,14),(92,92),(1,1),(1,2),(7,79),(8,11),(79,118),(2,92)]
    if args.adaptive:
        pairs+=[(7,22),(7,74),(7,13),(54,54),(14,14),(14,8)]
    for z1,z2 in pairs:
        e=10.**rng.uniform(-4.,10.,args.n)
        b=10.**rng.uniform(-8.,1.5,args.n)
        c=pair(z1,z2,args.adaptive)
        if c is not None:
            for i in range(2):
                idx=slice(i*args.n//4,(i+1)*args.n//4)
                v=(c[12],1.)[i]
                e[idx]=10**rng.uniform(np.log10(v),9.7,len(e[idx]))
                b[idx]=c[6+i]*np.sqrt(1.-v/e[idx])*np.exp(rng.uniform(-.09,.09,len(e[idx])))
        x,y=evaluate(z1,z2,e,b,args.adaptive)
        # 128-point CPU rule with independent NumPy evaluation and root solve.
        ref=pair_angles(e,b,z1,z2,128,adaptive=args.adaptive)
        if not np.isfinite(x+y+ref).all():
            raise ArithmeticError((z1,z2))
        d=np.abs(y-ref)
        i=int(np.argmax(d))
        metrics=dict(max_quad=float(np.max(np.abs(x-ref))),p99=float(np.percentile(d,99)),
                     max_table=float(d[i]),ec=float(e[i]),b=float(b[i]),above=int(sum(d>1e-7)))
        print(z1,z2,*[float('%.4g'%v) for v in metrics.values()],flush=True)
        summary['pairs'][f'{z1}-{z2}']=metrics
    if args.adaptive:
        summary['stress']=stress()
    args.out.write_text(json.dumps(summary,indent=2,allow_nan=False),'utf8')
    if any(max(t['max_quad'],t['max_table'])>=1e-7 for t in
           [*summary['pairs'].values(),*summary.get('stress',{}).values()]):
        raise SystemExit('Angle accuracy target missed')


if __name__=='__main__':
    main()
