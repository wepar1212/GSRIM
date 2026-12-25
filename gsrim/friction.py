"""Low-velocity H/He stopping from measured cross sections per active atom.

A *friction* here is Se / (10 n_active sqrt(E/u / 1000 eV)).
It has the numerical value of the cross section in 1e-15 eV cm² at
1 keV/u for velocity-proportional stopping. No tabulated velocities,
stopping values, or thresholds are fitted from the test fold.
"""
from collections import defaultdict
import numpy as np

from .iaea_stopping import ATOMIC_MASS,StoppingIndex
from .residual_stopping import DATA_SHA
from .stopping_materials import formula_fractions

KNOTS=np.geomspace(62.5,4000.,25)  # eV/u
BANDS=(('Cu','Ag','Au'),('Zn','Cd','Hg','In','Ga','Tl'))


def channel(ion,frac):
    """The scaling for binary oxides is restricted to hydrogen."""
    keys=frozenset(s for s,x in frac.items() if x>0.)
    if len(keys)==1:
        symbol=next(iter(keys))
        group=next((row for row in BANDS if symbol in row),())
        return ('metals',group or (symbol,)),1.
    if len(keys)==2 and len(keys & {'O','F','Cl','Br','I','S','Se','Te'})==1:
        for anion in (('O','F','Cl') if ion=='H' else ('F','Cl')):
            if anion in keys and not (keys & {'H','C','N'}):
                return ('anion',anion),frac[anion]
    return None,0.


def reference_friction(ion,frac,n,f):
    """Smooth selector at the donor's own composition, before any table lookup."""
    from .adaptive_stopping import load_selector, prior
    from .element_defaults import ELEMENT_RECORDS
    from .electronic_stopping import lindhard_scharff_coefficient
    z,m=ELEMENT_RECORDS[ion]['z'],ATOMIC_MASS[ion]
    parts=[]
    for symbol,x in frac.items():
        t=ELEMENT_RECORDS[symbol]['z']
        parts.append((t,x,lindhard_scharff_coefficient(z,t,m,n*x)))
    base=prior(KNOTS*m,z,m,n,parts,load_selector())
    return np.log(base/(10.*n*f*np.sqrt(KNOTS/1000.)))


def observations(index,ion):
    # A validation split has its own index. Never cache across folds.
    if not hasattr(index,'_friction'):
        index._friction={}
    if ion in index._friction:
        return index._friction[ion]
    groups=defaultdict(list)
    for (z,name,phase),s in index.phase_series.items():
        if z!=ion or phase!='solid':
            continue
        frac=formula_fractions(name)
        if not frac or set(frac)-ATOMIC_MASS.keys() or (len(frac)==1 and name not in frac):
            continue
        key,f=channel(ion,frac)
        if key is None:
            continue
        n=.602214076*s.reference_density_g_cm3/sum(ATOMIC_MASS[t]*x for t,x in frac.items())
        # Collapse duplicate energies and isotopes within each publication.
        votes=defaultdict(list)
        for ex in s.experiments:
            v=ex.energy_ev/ATOMIC_MASS[ion]
            keep=(v>=50.)&(v<=4000.)
            if not keep.any():
                continue
            doi=next((m.doi.lower() for m in ex.measurements if m.doi),ex.reference)
            q=(ex.stopping_ev_a[keep]/(10.*n*f))/np.sqrt(v[keep]/1.e3)
            votes[doi].extend(zip(v[keep],np.log(q),strict=True))
        for doi,obs in votes.items():
            v,y=np.array(obs).T
            # One robust estimate per paper and material at each knot.
            # Require low-speed observations; do not infer a new low branch
            # from the high energy end of a scan.
            if len(np.unique(v))<3 or min(v)>=1.e3:
                continue
            dist=np.log(v[:,None]/KNOTS)
            kernel=np.exp(-.5*(dist/.40)**2)
            weight=kernel.max(axis=0)
            order=np.argsort(y)
            med=y[order[np.argmax(np.cumsum(kernel[order],axis=0)>=.5*kernel.sum(axis=0),axis=0)]]
            # Compare the donor to its own smooth, training-only prior. Very
            # large discrepancies are unsafe to export to other materials.
            gap=med-reference_friction(ion,frac,n,f)
            trust=1./(1.+(gap/np.log(2.))**8)
            groups[key].append((name,doi,weight*trust,med))
    index._friction[ion]=groups
    return groups


def apply(index,ion,species,density,e,mass,baseline,source,meta,knots):
    if (ion not in ('H','He') or not isinstance(index,StoppingIndex) or
            index.source_sha256!=DATA_SHA or any(z>92 and f>0. for _,z,_,f in species)):
        return baseline,source,meta
    frac={s:f for s,_,_,f in species if f>0.}
    key,f=channel(ion,frac)
    if key is None:
        return baseline,source,meta
    donors=observations(index,ion).get(key,())
    if not donors:
        return baseline,source,meta
    # Suppress transfer when a local series covers this speed. Each source
    # contributes at most one vote, even if it measured several targets.
    papers=defaultdict(list)
    local=np.zeros_like(KNOTS)
    targets=set()
    for name,doi,w,y in donors:
        targets.add(name)
        comp=formula_fractions(name)
        exact=comp.keys()==frac.keys() and all(abs(frac[k]-comp[k])<1.e-10 for k in frac)
        if exact:
            local=np.maximum(local,w)
        papers[doi].append((exact,w,y))
    prior=np.zeros_like(KNOTS)
    support=np.zeros_like(KNOTS)
    scatter=np.zeros_like(KNOTS)
    for rows in papers.values():
        weight=np.stack([w if exact else w*(1.-local) for exact,w,y in rows])
        values=np.stack([y for exact,w,y in rows])
        mass_w=np.maximum(1.e-60,weight.sum(0))
        vote=weight.max(0)
        mean=(weight*values).sum(0)/mass_w
        prior+=vote*mean
        scatter+=vote*(weight*values**2).sum(0)/mass_w
        support+=vote
    # Extend from a supported low knot as sqrt(E), never extrapolate a
    # threshold to negative loss. Use a bounded log slope between knots.
    strong=np.flatnonzero(support>=.25)
    if not len(strong):
        return baseline,source,meta
    first=strong[0]
    logq=prior/np.maximum(1.e-60,support)
    variance=np.maximum(0.,scatter/np.maximum(support,1.e-60)-logq**2)
    logq[:first]=logq[first]
    variance[:first]=variance[first]
    support[:first]=support[first]
    for j in range(len(KNOTS)-2,-1,-1):
        step=np.log(KNOTS[j+1]/KNOTS[j])
        logq[j]=np.clip(logq[j],logq[j+1]-1.5*step,logq[j+1]+.35*step)
    v=e/mass
    model=10.*density*f*np.sqrt(v/1.e3)*np.exp(np.interp(np.log(v),np.log(KNOTS),logq))
    w=np.interp(np.log(v),np.log(KNOTS),support/(support+.35))
    t=np.clip(np.log(v/1.e3)/np.log(4.),0.,1.)
    w*=1.-t*t*(3.-2.*t)
    if knots is not None:
        knots.append(KNOTS*mass)
    # Redescending influence in log space. A single inconsistent donor
    # cannot impose an order-of-magnitude change on its neighbours.
    if key[0]=='anion':
        fractions=[formula_fractions(name)[key[1]] for name in targets]
        lo,hi=min(fractions),max(fractions)
        # Prior support fades outside the compositions of actual donors.
        margin=min(f/lo,(1.-f)/(1.-hi))
        margin=np.clip(2.*margin-1.,0.,1.)
        w*=margin**2*(3.-2.*margin)
        if margin==0.:
            return baseline,source,meta
    ratio=np.log(model/baseline)
    dispersion=np.interp(np.log(v),np.log(KNOTS),variance)
    w/=(1.+dispersion/(np.log(1.5)**2))*(1.+(ratio/np.log(4.))**4)
    result=np.where(w>0.,np.exp(np.log(baseline)+w*ratio),baseline)
    meta['friction']=dict(channel=str(key),active_fraction=f,targets=sorted(targets),
        references=sorted({r[1] for r in donors}),nodes=int(sum(w>0.)),
        knots_ev_u=KNOTS.tolist(),values=np.exp(logq).tolist(),
        support=support.tolist(),variance=variance.tolist(),rule='one bounded vote per paper, local priority, fades from 1 to 4 keV/u')
    source+='+velocity-friction'
    meta['actual_source']=source
    return np.maximum(1.e-8,result),source,meta
