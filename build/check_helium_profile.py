"""Profile shape diagnostic for 50 keV ³He in UO₂. Not a stopping fit."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gsrim.project import DEFAULT
from gsrim.compounds import species_from_element
from gsrim.simulation import Simulation, ENGINE_REVISION

SOURCE = 'https://theses.univ-orleans.fr/public/2012ORLE2071_va.pdf#page=157'
SHA = '9adc4671e29b84ee4f4602706ce87844b0e890173be455b34fecc84d14ca4b58'


def observations(pdf):
    """Read vector marker centres in Fig. IV.4. Omit legend and simulated circles."""
    import pymupdf
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!=SHA:
        raise ValueError('Expected Orléans 2012ORLE2071 PDF')
    with pymupdf.open(pdf) as document:
        shapes=document[156].get_drawings()
    def curve(color,peak_nm):
        xy=[]
        for item in shapes:
            rect=item['rect']
            if (item['fill']!=color or not 3.<rect.width<3.2 or not 3.3<rect.height<3.5
                    or (rect.x0>320 and rect.y0<205)):
                continue
            x=(rect.x0+rect.x1)/2
            y=(rect.y0+rect.y1)/2
            xy.append(((x-209.392)*600/(416.708-209.392),(321.473-y)*.35/(321.473-142.539)))
        if len(xy)!=10:
            raise ValueError('Incorrect number of markers')
        x,y=np.array(sorted(xy)).T
        if abs(x[np.argmax(y)]-peak_nm)>3 or np.any(y<0):
            raise ValueError('Digitised points do not match Table IV.4')
        return x,y
    x,rt=curve((0.,0.,0.),110.)
    y,cold=curve((0.,0.,1.),160.)
    np.testing.assert_allclose(x,y,atol=.05)
    # Approximate bins by adjacent centres. Do not assign exact NRA resolution.
    edges=np.r_[0.,(x[1:]+x[:-1])*.5,600.]
    return x,edges,rt,cold


def compare(counts,observed,edges,x):
    # Work with normalized area over the observed window only.
    measured=observed*np.diff(edges)
    a=counts/counts.sum()
    b=measured/measured.sum()
    return dict(binned_max_cdf_difference=float(np.max(np.abs(np.cumsum(a-b)))),
                binned_w1_nm=float(np.abs(np.cumsum(a-b)[:-1])@np.diff(x)))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('pdf',type=Path)
    ap.add_argument('--ions',type=int,default=30000)
    ap.add_argument('--arms',nargs='+',default=['solid-fit/table','solid-merge/nlh','solid-dpass/nlh'])
    ap.add_argument('--refine-stopping',action='store_true')
    ap.add_argument('--transport',default='condensed-bohr')
    args=ap.parse_args()
    x,edges,rt,cold=observations(args.pdf)
    args.out.mkdir(exist_ok=False,parents=True)
    rows={'centre_nm':x,'left_nm':edges[:-1],'right_nm':edges[1:],
          'RT_at_pct':rt,'77K_at_pct':cold}
    report=dict(source=SOURCE,sha256=SHA,revision=ENGINE_REVISION,
                peak_nm_tabled={'RT':[110,24],'77K':[160,26]},
                assumptions='97% bulk density, normal incidence, amorphous, no diffusion, bin edges inferred',
                arms={})
    for arm in args.arms:
        stop,scat=arm.split('/')
        p=json.loads(json.dumps(DEFAULT))
        p['ion'].update(symbol='He',z=2,mass_u=3.01602932,energy_kev=50.,angle_deg=0.)
        u,o=species_from_element('U'),species_from_element('O',2.)
        u.update(displacement_ev=39.,lattice_ev=3.,surface_ev=5.42)
        o.update(displacement_ev=28.,lattice_ev=3.,surface_ev=2.)
        p['layers']=[dict(name='UO2',phase='solid',density_g_cm3=10.97*.97,
                          thickness_a=50000.,species=[u,o])]
        p['run'].update(ions=args.ions,batch_size=min(args.ions,65536),mode='ions',seed=41421,
                        impact_scale=1.,cutoff_ev=1.,max_events=500000)
        p['physics'].update(stopping=stop,scattering=scat,transport=args.transport,flight='stratified')
        if args.refine_stopping:
            p['physics']['refine_stopping']=True
        s=Simulation(p,checkpoint_path=args.out/(stop+'-'+scat+'.npz'))
        s._run()
        if s.status!='completed' or s.completed!=args.ions:
            raise ValueError(s.error)
        r=np.concatenate(s.records)
        err=float(np.max(np.abs(r[:,4:10].sum(1)/50000.-1.)))
        if r[:,[16,9]].any() or not np.isfinite(r).all() or err>1.e-8:
            raise ArithmeticError(arm)
        z=r[r[:,0]==0,3]/10.
        counts=np.histogram(z,edges)[0]
        rows[arm+'_counts']=counts
        peak=float(x[np.argmax(counts/np.diff(edges))])
        info=report['arms'][arm]=dict(project=p,source=s.se_sources[0],peak_bin_nm=peak,
            stopped=len(z),outside_window=int(len(z)-sum(counts)),max_relative_error=err,
            RT=compare(counts,rt,edges,x),cold=compare(counts,cold,edges,x))
        print(arm,peak,info['RT'],info['cold'],flush=True)
    with (args.out/'profile.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f)
        w.writerow(rows.keys())
        w.writerows(zip(*rows.values(),strict=True))
    (args.out/'summary.json').write_text(json.dumps(report,indent=2),'utf8')


if __name__=='__main__':
    main()
