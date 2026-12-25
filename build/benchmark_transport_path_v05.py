"""Analytic stopping-path checks of the actual CUDA segment implementation.

These are numerical tests of dE/dx=-Se(E), not measured material accuracy.
"""
from pathlib import Path
import argparse
import json
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def evaluate_segments(e0, e1, s0, s1, energy, path_fraction):
    """Evaluate actual device helpers; node integral supplied independently."""
    from gsrim.scattering import backend
    from scipy.integrate import quad
    cp = backend('gpu')
    arrays = np.broadcast_arrays(*[np.asarray(x, dtype=float) for x in
                                  (e0, e1, s0, s1, energy, path_fraction)])
    e0, e1, s0, s1, energy, fraction = [np.ascontiguousarray(x.ravel()) for x in arrays]
    # Independent adaptive quadrature in energy; no use of the production
    # build_tau formula or device fraction formula as the numerical oracle.
    slopes = np.log(s1/s0)/np.log(e1/e0)
    total = np.array([quad(lambda e: 1/(a*(e/lo)**p), lo, hi,
                          epsabs=1e-10, epsrel=1e-12)[0]
                      for lo, hi, a, p in zip(e0, e1, s0, slopes)])
    path = np.array([quad(lambda e: 1/(a*(e/lo)**p), lo, hi,
                         epsabs=1e-10, epsrel=1e-12)[0]
                     for lo, hi, a, p in zip(e0, energy, s0, slopes)])
    source = (ROOT/'gsrim/kernels/transport.cu').read_text(encoding='utf-8')
    source = source.split('extern "C" __global__ void transport(')[0]
    source += '''
extern "C" __global__ void segment_probe(int n,const double* e0,const double* e1,
const double* s0,const double* s1,const double* e,const double* total,
const double* fraction,double* tau,double* back,double* sampled) {
 int i=blockDim.x*blockIdx.x+threadIdx.x;if(i>=n)return;
 tau[i]=segment_tau(e[i],e0[i],e1[i],s0[i],s1[i],0.,total[i]);
 back[i]=segment_energy(tau[i],e0[i],e1[i],s0[i],s1[i],0.,total[i]);
 sampled[i]=segment_energy(fraction[i]*total[i],e0[i],e1[i],s0[i],s1[i],0.,total[i]);
}
'''
    kernel = cp.RawKernel(source, 'segment_probe', options=('--std=c++11',))
    inputs = [cp.asarray(x) for x in (e0, e1, s0, s1, energy, total, fraction)]
    outputs = [cp.empty_like(inputs[0]) for _ in range(3)]
    kernel(((len(e0)+127)//128,), (128,), (np.int32(len(e0)), *inputs, *outputs))
    tau, back, sampled = [cp.asnumpy(x) for x in outputs]
    legacy_tau = total*(energy-e0)/(e1-e0)
    legacy_sampled = e0+fraction*(e1-e0)
    return {'tau': tau, 'back': back, 'sampled': sampled, 'reference_tau': path,
            'node_total': total, 'legacy_tau': legacy_tau, 'legacy_sampled': legacy_sampled,
            'energy': energy, 'slope': slopes}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    # Widely separated absolute energies/densities and steep source boundaries;
    # ratio 1.05 is representative of a 320-node wide-energy table segment.
    cases = [(e0, ratio, power, f) for e0 in [.1, 1e3, 1e6, 1e9]
             for ratio in [1.001, 1.05, 2., 10.]
             for power in [-2., -.5, 0., .5, 1.-1e-8, 1., 1.+1e-8, 2., 5.]
             for f in [.1, .5, .9]]
    a = np.array(cases);e0, ratio, power, f = a.T
    e1=e0*ratio;s0=np.full(len(e0), 2.);s1=s0*ratio**power
    energy=e0*np.exp(f*np.log(ratio))
    result=evaluate_segments(e0,e1,s0,s1,energy,f)
    denom=np.maximum(np.abs(result['reference_tau']),1e-300)
    report={'scope':__doc__, 'cases':len(cases),
            'new_max_relative_local_path_error':float(np.max(np.abs(result['tau']-result['reference_tau'])/denom)),
            'old_max_relative_local_path_error':float(np.max(np.abs(result['legacy_tau']-result['reference_tau'])/denom)),
            'new_max_relative_energy_roundtrip_error':float(np.max(np.abs(result['back']/energy-1))),
            'finite':bool(all(np.isfinite(result[k]).all() for k in ['tau','back','sampled'])),
            'relative_path_error_by_segment_ratio':{str(r):{
                'old':float(np.max(np.abs(result['legacy_tau'][ratio==r]-result['reference_tau'][ratio==r])/denom[ratio==r])),
                'new':float(np.max(np.abs(result['tau'][ratio==r]-result['reference_tau'][ratio==r])/denom[ratio==r]))}
                for r in np.unique(ratio)}}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2),encoding='utf-8')
    np.savez_compressed(args.output.with_suffix('.npz'),cases=a,**result)
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
