"""Numerical control for the new collision integral and layer subdivision."""
import argparse
import copy
from pathlib import Path
from types import SimpleNamespace
import tempfile
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.report_precision_r10 import save,require
from gsrim.optical_transport import paths
from gsrim.scattering import backend
from gsrim.compounds import ELEMENTS,species_from_element
from gsrim.simulation import Simulation
from gsrim.project import DEFAULT


def evaluate(e,table,queries):
    cp=backend('gpu')
    source=(ROOT/'gsrim/kernels/transport.cu').read_text('utf8')
    kernel=cp.RawKernel(source[:source.index('__device__ double theta_quadrature')]+r"""
    extern "C" __global__ void probe(const double *e,const double *m,int n,
                                    const double *x,double *o,int count) {
        int i=blockDim.x*blockIdx.x+threadIdx.x;
        if(i>=count)return;
        FlightStep t;
        int ok=optical_flight(e,m,n,x[3*i],x[3*i+1],x[3*i+2],t);
        o+=7*i;
        o[0]=ok ? t.event : -1;o[1]=t.e;o[2]=t.distance;o[3]=t.area;
        o[4]=t.soft;o[5]=t.angular;o[6]=t.left;
    }
    """,'probe')
    q=cp.asarray(queries,dtype=cp.float64)
    out=cp.zeros((len(q),7),dtype=cp.float64)
    kernel(((len(q)+127)//128,),(128,),(cp.asarray(e),cp.asarray(table),np.int32(len(e)),
                     q,out,np.int32(len(q))))
    return out.get()


def analytic(samples=4096):
    """Independent closed form. S=a sqrt(E), rate=b sqrt(E), H=b(E-1)/a."""
    e=np.geomspace(1.,1.e6,193)
    target=SimpleNamespace(layers=[SimpleNamespace(number_density_a3=.05)])
    r=(3./(4.*np.pi*.05))**(1./3.)
    a,b=2.7,.6
    total=a*np.sqrt(e)
    moments=np.zeros((1,len(e),4))
    moments[0,:,0]=b*np.sqrt(e)/(np.pi*r*r*.05)
    moments[0,:,1]=total*.125
    moments[0,:,2]=total*1.e-7
    table=paths(e,total[None,:]*.875,moments,target,1.)
    rng=np.random.default_rng(41421)
    start=10.**rng.uniform(.1,6.,samples)
    h=(start-1.)*b/a*rng.uniform(.05,2.,samples)
    edge=2.*(np.sqrt(start)-1.)/a*rng.uniform(.05,2.,samples)
    z=np.column_stack((start,h,edge))
    hit=np.maximum(1.,start-h*a/b)
    d=2.*(np.sqrt(start)-np.sqrt(hit))/a
    terminal=np.where(edge<d,(np.sqrt(start)-.5*a*edge)**2,hit)
    kind=np.where(edge<d,2,np.where(hit>1.,1,0))
    ref=np.column_stack((kind,terminal,np.minimum(edge,d),np.where(kind==1,b*np.sqrt(terminal),0.),
                         .125*(start-terminal),1.e-7*(start-terminal),
                         np.where(kind==2,h-(start-terminal)*b/a,0.)))
    result=evaluate(e,table,z)
    require(np.array_equal(result[:,0],kind),'incorrect optical event')
    err=np.max(np.abs(result-ref)/np.maximum(1.,np.abs(ref)),axis=0)
    require(max(err)<1.e-9,err)
    return dict(count=samples,by_type=np.bincount(kind).tolist(),scaled_error=err.tolist())


def interfaces():
    """Two distinct constant media; propagate residual depth, not a distance."""
    e=np.geomspace(8.,1.e4,97)
    def slab(n,loss,rate,part,angular):
        target=SimpleNamespace(layers=[SimpleNamespace(number_density_a3=n)])
        m=np.zeros((1,len(e),4))
        m[0,:,0]=rate/(np.pi*n*(3./(4.*np.pi*n))**(2./3.))
        m[0,:,1]=part
        m[0,:,2]=angular
        return paths(e,np.full((1,len(e)),loss-part),m,target,1.)
    a=slab(.05,2.,.5,.25,1.e-3)
    b=slab(.08,5.,1.25,1.,3.e-4)
    first,tie,zero,near=evaluate(e,a,[[100.,4.,3.],[13.,9.,2.5],[90.,.3,0.],
                                      [8.00000001,2.49999995e-9,3.]])
    second=evaluate(e,b,[[first[1],first[6],100.]])[0]
    np.testing.assert_allclose(first,[2,94.,3.,0.,.75,.003,2.5],atol=1.e-12)
    np.testing.assert_allclose(second,[1,84.,2.,1.25,2.,.0006,0.],atol=1.e-12)
    np.testing.assert_allclose(zero,[2,90.,0.,0.,0.,0.,.3],atol=1.e-15)
    require(tie[1]>=8. and near[1]>=8. and abs(tie[1]-8.)<1.e-12,'cutoff')
    # A tiny but nonzero angular contribution after a large earlier integral.
    b[0,5,:-4]=1.e2
    b[0,5,-4:]=1.e-23
    tiny=evaluate(e,b,[[9999.,.25,1.]])[0]
    require(tie[0]==0 and near[0]==1 and tiny[0]==1 and
            np.isfinite([first,second,near,tie,tiny,zero]).all(),'interface probe')
    np.testing.assert_allclose(tiny[5],1.e-23,rtol=1e-9,atol=0.)
    return dict(first=first.tolist(),second=second.tolist(),tie=tie.tolist(),
                near=near.tolist(),zero=zero.tolist(),tiny=tiny[5])


def split_project(mode,layers,count,flight='stratified',transport='optical',ion='Xe',compound=False,angle=0.,energy=10.):
    p=copy.deepcopy(DEFAULT)
    p['ion'].update(symbol=ion,**ELEMENTS[ion],energy_kev=energy)
    p['physics'].update(stopping='solid-response',scattering='table',flight=flight,transport=transport)
    p['run'].update(seed=41421,ions=count,batch_size=count,max_events=500000,mode=mode,
                    bins=128,cutoff_ev=1.,impact_scale=1.)
    p['layers']=[dict(name='Si specimen '+str(k),density_g_cm3=2.329,thickness_a=256./layers,
                  phase='solid',species=[species_from_element('Si')]) for k in range(layers)]
    p['ion']['angle_deg']=angle
    if compound:
        for k,layer in enumerate(p['layers']):
            parts=[species_from_element('Sr'),species_from_element('Ti'),species_from_element('O',3)]
            if k%2:
                for part in parts:
                    part['amount']*=.01
            layer.update(density_g_cm3=5.12,name='SrTiO3',species=parts[::-1] if k%2 else parts)
    return p


def run(p):
    with tempfile.TemporaryDirectory() as d:
        s=Simulation(p,checkpoint_path=Path(d)/'split.npz')
        s._run()
        require(s.status=='completed' and s.completed==p['run']['ions'],s.error)
        a=np.concatenate(s.records)
        require(np.isfinite(a).all() and not a[:,[9,16,23]].any() and
                max(abs(a[:,4:10].sum(1)/(p['ion']['energy_kev']*1000.)-1.))<1e-8,'split ledger')
        return a


def compare(mode,count,flight,ion='Xe',**kw):
    one=run(split_project(mode,1,count,flight,ion=ion,**kw))
    many=run(split_project(mode,8,count,flight,ion=ion,**kw))
    gap=np.abs(many[:,3]-one[:,3])
    return dict(count=count,changed_status=int(sum(many[:,0]!=one[:,0])),
                different_records=int(np.sum(np.any(many!=one,axis=1))),
                mean_absolute_a=float(gap.mean()),p90_a=float(np.percentile(gap,90)),
                nonzero_soft=int(sum(one[:,20]>0.)),largest_split_delta_ev=float(
                    np.max(abs(one[:,4:10]-many[:,4:10]))))


def uniforms(seed):
    """Independent integer reference for the two GPU random substreams."""
    mask=(1<<64)-1
    x=(seed+0x9e3779b97f4a7c15)&mask
    x=((x^(x>>30))*0xbf58476d1ce4e5b9)&mask
    x=((x^(x>>27))*0x94d049bb133111eb)&mask
    x=(x^(x>>31))|1
    while True:
        x^=x>>12
        x^=(x<<25)&mask
        x^=x>>27
        yield min(.9999999999999999,(((x*2685821657736338717 & mask)>>11)+.5)/2**53)


def tracked_interface():
    """Insert only synthetic rate tables; run the real kernel and inspect tracks."""
    from unittest.mock import patch
    p=split_project('ions',2,48,angle=86.)
    p['layers'][0]['thickness_a']=.001
    p['layers'][1].update(name='gold',density_g_cm3=19.3,species=[species_from_element('Au')])
    p['physics']['stopping']='lindhard-scharff'
    z=.001
    c=np.cos(np.radians(86.))
    distance=z/c
    report={}
    for kick in (0.,.04):
        def synthetic(e,se,moments,target,scale):
            m=np.zeros_like(moments)
            for j,layer in enumerate(target.layers):
                n=layer.number_density_a3
                m[j,:,0]=(1.+j)/(np.pi*n*(3./(4.*np.pi*n))**(2./3.))
            m[0,:,2]=kick/distance
            return paths(e,np.full_like(se,10.),m,target,scale)
        with tempfile.TemporaryDirectory() as d,patch('gsrim.optical_transport.paths',synthetic):
            s=Simulation(p,checkpoint_path=Path(d)/'control.npz')
            s._run()
            require(s.status=='completed' and s.completed==48,s.error)
        require(not (s.transport_flags&65536) and min(s.trackcounts)>=3,'missing interface')
        error=[]
        turns=0
        for i,t in enumerate(s.tracks):
            seed=(41421^(i*0xd2b74407b1ce6e93))&((1<<64)-1)
            phase=next(uniforms(seed))
            rng=uniforms(seed^0xbb67ae8584caa73b)
            theta=np.sqrt(-kick*np.log(next(rng)))
            az=2.*np.pi*next(rng)
            uz=c*np.cos(theta)+np.sqrt(1.-c*c)*np.sin(theta)*np.sin(az)
            require(phase>distance,'unexpected first collision')
            require(t[1,2]==np.nextafter(z,1. if uz>0. else -1.),'incorrect side after kick')
            turns+=int(uz<0.)
            if uz>0.:
                error.append(abs(t[2,2]-(z+uz*(phase-distance)/2.)))
        require(max(error)<1.e-8 and (0<turns<48 if kick else turns==0),'phase or reversal')
        report[str(kick)]=dict(histories=48,reversed=turns,max_z_error_a=float(max(error)))
    return report


def check_grid(ion,scale,refine):
    from gsrim.light_ion import transport_table
    p=split_project('ions',1,1,ion=ion)
    p['ion']['energy_kev']=200.
    p['physics'].update(stopping='lindhard-scharff',refine_stopping=refine)
    p['run']['impact_scale']=scale
    with tempfile.TemporaryDirectory() as d:
        s=Simulation(p,checkpoint_path=Path(d)/'unused.npz')
        s._prepare_arrays(np)
    q=np.geomspace(1.,200000.,8193)[1:-1]
    m=transport_table(p,s.target,q)[1][0]
    n=s.target.layers[0].number_density_a3
    rate=m[:,0]*np.pi*n*(scale*(3./(4.*np.pi*n))**(1./3.))**2
    e=s.device_se_E
    total=s.device_se_G[0,0,0]*np.sqrt(q/e[0])+m[:,1]
    t=s.device_moments[0]
    ref=np.array([rate,total,m[:,1]/total,m[:,2]/total])
    pred=np.array([np.exp(np.interp(np.log(q),np.log(e),np.log(v))) for v in
                   (t[0]/t[2],t[0])]+[np.interp(q,e,v) for v in t[4:]])
    peak=np.max(abs(pred-ref)/np.maximum(1.e-16,ref),axis=1)
    return dict(ion=ion,scale=scale,refine=refine,nodes=len(e),peak=peak.tolist(),
                grid=s.stopping_provenance[0].get('grid_refinement',{}))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    dest=ap.parse_args().out
    report=dict(analytic=analytic(),interfaces=interfaces(),tracked=tracked_interface())
    for mode in ('ions','cascades'):
        for law in ('stratified','poisson'):
            report[mode+'-'+law]=compare(mode,2048 if mode=='ions' else 256,law)
            report['SrTiO3-'+mode+'-'+law]=compare(mode,512 if mode=='ions' else 128,law,
                                                        compound=True,angle=83.)
    report['helium']=compare('ions',256,'stratified',ion='He',compound=True,angle=80.,energy=500.)
    require(report['helium']['nonzero_soft']>0,'light diffusion not exercised')
    report['off_grid']=[check_grid(z,k,r) for z in ('Ar','Xe') for k in (1.,2.) for r in (False,True)]
    print(report)
    dest.parent.mkdir(exist_ok=True,parents=True)
    save(dest,report)
    require(not any(v.get('different_records',0) for v in report.values() if isinstance(v,dict)),
            'Artificial boundary changed a trajectory')
    require(all(max(v['peak'])<=5.e-4 and not v['grid']['capped'] for v in
                report['off_grid'] if v['refine']), 'Optical interpolation error')


if __name__=='__main__':
    main()
