"""Check deployed inputs against training formula and record real data support for the viewer."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.check_element_matrix import SYMBOLS, PER_U, fixture, validate, se_for_pair
from build.train_adaptive import at_nodes, ATOMIC_MASS, ELEMENTS, formula_fractions
from gsrim.iaea_stopping import load_index
from gsrim.merged_stopping import reviewed
from gsrim.adaptive_stopping import (KNOTS, fractions, prior, load_selector, DATA_SHA, QUARANTINE)
from gsrim.electronic_stopping import lindhard_scharff_coefficient
from gsrim.pair_physics import coefficients, fit_limits, QUALITY_SHA


def match_prior(selector):
    idx=reviewed(load_index())
    if idx.source_sha256!=DATA_SHA:
        raise ValueError('Unrecognized training compilation')
    peak,total,systems=0.,0,0
    for (ion,material,phase),s in sorted(idx.phase_series.items()):
        comp=formula_fractions(material)
        if (phase!='solid' or not comp or ion not in ELEMENTS or len(comp)>4
                or set(comp)-set(ELEMENTS) or (len(comp)==1 and material not in ELEMENTS and material!='Carbon')):
            continue
        if set(s.sources)&QUARANTINE:
            raise ValueError('Unreviewed data')
        e=s.energy_ev
        mass=ATOMIC_MASS[ion]
        e=e[e/mass<=25.e6]
        if not len(e):
            continue
        n=s.reference_density_g_cm3*.602214076/sum(ATOMIC_MASS[k]*v for k,v in comp.items())
        z=ELEMENTS[ion]['z']
        parts=[]
        for label,f in comp.items():
            t=ELEMENTS[label]['z']
            parts.append((t,f,lindhard_scharff_coefficient(z,t,mass,n*f)))
        y=prior(e,z,mass,n,parts,selector)
        ref=at_nodes(s,e,selector)[-1]
        np.testing.assert_allclose(y,ref,rtol=2.e-12,atol=0.)
        peak=max(peak,float(max(abs(y/ref-1.))))
        total+=len(y)
        systems+=1
    return dict(systems=systems,nodes=total,max_relative_difference=peak)


def support(rows):
    bands={}
    for row in rows:
        if not row['grid_source'].startswith(('IAEA:', 'NIST:')):
            continue
        ion,t=row['ion'],row['target']
        p=fixture(ion,t)
        layer=validate(p)[1].layers[0]
        m=p['ion']['mass_u']
        sp=layer.species[0]
        _,source,meta=se_for_pair(ion,p['ion']['z'],m,[(t,sp.z,sp.mass_u,1.)],
            layer.number_density_a3,layer.density_g_cm3,PER_U*m,'solid-adaptive',
            target_name=t,return_metadata=True)
        if source!=row['grid_source'] or meta['data_nodes']!=int(row['data_nodes']):
            raise ValueError((ion,t,'grid mismatch'))
        intervals=(np.array(meta['support_intervals_ev'])/m).tolist()
        if not int(row['data_nodes']) and any(lo<=max(PER_U) and hi>=min(PER_U) for lo,hi in intervals):
            raise ValueError((ion,t,'unresolved narrow data interval'))
        low=(np.array(meta.get('iaea_low',{}).get('intervals_ev',[]))/m).tolist()
        bands[ion+'/'+t]=dict(intervals=intervals,low=low,kind=source.split(':')[0],
                              prior_constrained=bool(meta.get('adaptive_direct')),
                              n=meta['data_nodes'],anchor=meta.get('velocity_anchor_ev',0.)/m)
    return bands


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    out=args.out
    model=load_selector()
    with (out/'matrix/matrix.csv').open('r',encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f))
    if len(rows)!=118**2:
        raise ValueError('Incomplete coverage run')
    for i,r in enumerate(rows):
        z,t=divmod(i,118)
        if (r['ion'],r['target'])!=(SYMBOLS[z],SYMBOLS[t]):
            raise ValueError('Incorrect row order')
        if max(z,t)<92:
            np.testing.assert_allclose(np.fromstring(r['dp_knots'],sep=' '),
                                       model.weight[z,t],rtol=1.e-6,atol=0.)
        elif r['dp_knots']:
            raise ValueError('Unsupported gate')
    deployment=match_prior(model)
    print('prior',deployment,flush=True)
    bands=support(rows)
    c=coefficients(True)
    lim=fit_limits()[1:,1:]
    if not np.array_equal(lim,c[1:,1:,12]):
        raise ValueError('Nuclear threshold mismatch')
    weight=model.weight
    switching=(weight.min(2)<.5)&(weight.max(2)>.5)
    changing=np.ptp(weight,axis=2)>.05
    evidence=dict(artifact=model.sha,quality_sha=QUALITY_SHA,matching=deployment,
        supported_pairs=sum(b['n']>0 for b in bands.values()),catalog_pairs=len(bands),
        switching_pairs=int(switching.sum()),vary_over_5pp=int(changing.sum()),
        nuclear_counts={int(k):int((lim==k).sum()) for k in (0,10,30)})
    payload=dict(summary=evidence,symbols=SYMBOLS,mass=[ELEMENTS[t]['mass_u'] for t in SYMBOLS],
                 log_knots=KNOTS.tolist(),weight=np.round(weight,7).tolist(),
                 threshold=lim.astype(int).tolist(),support=bands)
    (out/'selector.json').write_text(json.dumps(payload,allow_nan=False,separators=(',',':')),'utf8')
    print(evidence,flush=True)


if __name__=='__main__':
    main()
