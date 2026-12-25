"""Unbinned one-dimensional distribution diagnostics, without a fit or p-value."""
import numpy as np


def distribution_distance(sample,reference):
    """Empirical KS distance and W1 in input units; condition on supplied samples.

    A depth comparison supplies implanted endpoints only. Escaping fractions
    must be compared separately; neither metric is experimental accuracy by
    itself, and no independence/uncertainty claim is inferred here.
    """
    arrays=[]
    for values in (sample,reference):
        a=np.asarray(values,dtype=float)
        if a.ndim!=1 or not a.size or not np.isfinite(a).all():
            raise ValueError('Distribution samples must be nonempty finite one-dimensional arrays')
        arrays.append(np.sort(a))
    a,b=arrays;knots=np.union1d(a,b)
    fa=np.searchsorted(a,knots,side='right')/len(a)
    fb=np.searchsorted(b,knots,side='right')/len(b)
    ks=float(np.max(np.abs(fa-fb)))
    w1=float(np.sum(np.abs(fa[:-1]-fb[:-1])*np.diff(knots)))
    quantiles=[.05,.25,.5,.75,.95]
    return {'sample_count':len(a),'reference_count':len(b),'ks_distance':ks,
            'wasserstein1':w1,'quantile_probabilities':quantiles,
            'sample_quantiles':np.quantile(a,quantiles).tolist(),
            'reference_quantiles':np.quantile(b,quantiles).tolist(),
            'is_p_value':False}
