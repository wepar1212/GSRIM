"""Scoped material corrections and low-velocity constraints for solid-local."""
from dataclasses import replace

import numpy as np

from .iaea_stopping import ATOMIC_MASS, StoppingIndex, _combine_experiments
from .residual_stopping import DATA_SHA
from .stopping_materials import composition_matches

GLASS='B2.67O68.86Al2.7Si0.35P23.12Zn2.30'
OXYNITRIDE='TiN1.1O0.27'
# Only the named reference in the hashed compilation is affected. A missing
# target means withhold direct interpolation, without guessing either axis.
RULES={
    ('H','HoF3'):('MP2007',11,'10.1016/j.nimb.2006.10.065','HoF3',14.8004418978),
    ('H','NdF3'):('MP2007',11,'10.1016/j.nimb.2006.10.065','NdF3',14.60326225342),
    ('He','TiN'):('CF2000',46,'10.1016/s0168-583x(99)00934-9',OXYNITRIDE,None),
    ('Ar','ZnP'):('Gew2018',11,'10.1063/1.5083599',GLASS,None),
    ('H','Sc2O3'):('Cn1972',5,'10.1063/1.1661350',None,None),
    ('H','Sm'):('Si1984',16,'10.1016/0168-583x(84)90577-9',None,None),
    ('H','ZnSe'):('Vk1997',11,'10.1016/s0168-583x(96)00823-3',None,None)
}


def local_index(index,*,electronic_only=False):
    if not isinstance(index,StoppingIndex) or index.source_sha256!=DATA_SHA:
        return index
    attr='_friction_solid' if electronic_only else '_local_solid'
    if hasattr(index,attr):
        return getattr(index,attr)
    fixed=StoppingIndex()
    fixed.source_sha256=index.source_sha256
    fixed.phase_series=index.phase_series.copy()
    fixed.update(index)
    fixed.local_changes=[]
    rules=RULES.copy()
    if electronic_only:
        # Te1957 measured finite-foil transmission. There is no separately
        # tabulated electronic component in the article (MathNet dan21841).
        for z,count in (('H',6),('He',9)):
            rules[z,'Ag']=('Te1957',count,'',None,None)
    for key,(ref,count,doi,target,bad_mass) in rules.items():
        ion,name=key
        ser=index.phase_series.get((*key,'solid'))
        if ser is None or ref not in ser.sources:
            continue
        groups={}
        changed={}
        factor=1.
        for ex in ser.experiments:
            obs=ex.measurements
            if ex.reference!=ref:
                groups[ex.reference,ex.isotope]=obs
                continue
            if len(obs)!=count or any(m.doi.lower()!=doi for m in obs):
                raise ValueError('Unexpected direct stopping provenance for '+ref)
            if not doi and any('Telkovskii' not in m.citation or m.year!='1957' for m in obs):
                raise ValueError('Unexpected silver foil provenance')
            if bad_mass is not None:
                # Undo this CSV's 1.661 mass conversion; recover eV/A from
                # the original 1e-15 eV cm²/atom and actual atomic density.
                mean=(ATOMIC_MASS[name[:2]]+3.*ATOMIC_MASS['F'])/4.
                factor=1.661*bad_mass*.602214076/mean
                obs=tuple(replace(m,stopping_ev_a=m.stopping_ev_a*factor) for m in obs)
            if target is not None:
                changed[ex.reference,ex.isotope]=obs
        fixed.local_changes.append(dict(ion=ion,original=name,target=target,reference=ref,
                                        count=count,doi=doi,scale=factor))
        if target==name:
            groups.update(changed)
        del fixed.phase_series[*key,'solid']
        fixed.pop(key,None)
        for dest,bucket in [(name,groups),(target,changed if target!=name else {})]:
            if not bucket:
                continue
            if (ion,dest) in fixed:
                raise ValueError('Material correction requires explicit merge')
            curve=_combine_experiments(ion,dest,'solid',bucket,index.source_sha256)
            if curve is not None:
                fixed.phase_series[ion,dest,'solid']=fixed[ion,dest]=curve
    setattr(fixed,attr,fixed)
    setattr(index,attr,fixed)
    return fixed


def note_changes(index,ion,species,metadata):
    changes=[r for r in getattr(index,'local_changes',[]) if r['ion']==ion and
             any(composition_matches(r[k],species) for k in ('original','target'))]
    if changes:
        metadata['local_direct_changes']=changes


def blend_low(e,mass,low,high,low_meta,high_meta,knots):
    """Mix already conditioned curves in log Se; NIST has unit weight by 25 keV/u."""
    start=max(1000.*mass,high_meta['support_intervals_ev'][0][0])
    stop=25000.*mass
    if start>=stop:
        raise ValueError('Invalid NIST low-velocity transition')
    w=np.clip(np.log(e/start)/np.log(stop/start),0.,1.)
    w=w*w*(3.-2.*w)
    result=np.where(e<=start,low,np.where(e>=stop,high,
                    np.exp((1.-w)*np.log(low)+w*np.log(high))))
    if knots is not None:
        knots.append(np.array([start,stop]))
    intervals=[]
    for x,y in sorted([*low_meta['support_intervals_ev'],*high_meta['support_intervals_ev']]):
        if intervals and intervals[-1][1]>=x:
            intervals[-1][1]=max(y,intervals[-1][1])
        else:
            intervals.append([x,y])
    # An observation from one source does not give the other source support.
    def mask(meta):
        return np.logical_or.reduce([(e>=a)&(e<=b) for a,b in meta['support_intervals_ev']])
    covered=((w<1.) & mask(low_meta)) | ((w>0.) & mask(high_meta))
    meta=high_meta.copy()
    source=high_meta['actual_source'].split(' [')[0]+'+solid-local('+low_meta['target']+')'
    meta.update(actual_source=source,reference_kind='local constrained IAEA / NIST log blend',
                transition_ev=[start,stop],local_curve=low_meta,nist_curve=high_meta,
                data_nodes=int(covered.sum()),fallback_nodes=int((~covered).sum()),
                nist_nodes=int(((w>0.) & mask(high_meta)).sum()),support_intervals_ev=intervals,
                blend_nodes=int(((w>0.) & (w<1.)).sum()),local_nodes=int((w<1.).sum()))
    return result,source,meta
