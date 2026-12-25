"""Energy resolved hard encounters with continuous weak-collision losses."""
import math
import numpy as np

from .se_tables import build_tau

FIELDS = 6


def paths(energy, electronic, moments, target, impact_scale):
    """Build energy primitives for heavy primaries, in increasing eV order.

    Columns per layer (stored as contiguous rows) give total eV/A and range,
    eV per hard encounter and optical depth, followed by the differential
    soft loss fraction and angular variance. The first two
    integrands use exact segment power laws. The latter two use piecewise
    linear interpolation to accommodate zero moments.
    """
    e=np.asarray(energy,dtype=float)
    se=np.asarray(electronic,dtype=float)
    n=len(target.layers)
    if (se.shape!=(n,len(e)) or moments.shape!=(n,len(e),4) or
            np.any(se<=0.) or not np.isfinite(se).all() or not math.isfinite(impact_scale)
            or impact_scale<=0. or not np.isfinite(moments).all() or
            np.any(moments[:,:,0]<1.) or np.any(moments[:,:,1:]<0.)):
        raise ValueError('Invalid optical flight input')
    table=np.zeros((n,FIELDS,len(e)))
    for i,layer in enumerate(target.layers):
        density=layer.number_density_a3
        r=(3./(4.*math.pi*density))**(1./3.)*impact_scale
        area,loss,angle,_=moments[i].T
        rate=math.pi*r*r*density*area
        total=se[i]+loss
        optical=total/rate
        table[i,:4]=total,build_tau(e,total),optical,build_tau(e,optical)
        table[i,4]=loss/total
        table[i,5]=angle/total
    if not np.isfinite(table).all() or np.any(table<0.):
        raise ArithmeticError('Nonfinite integrated flight table')
    return table


def ordered_layers(target):
    """Keep the device species IDs, but make all floating point reductions deterministic."""
    from dataclasses import replace
    layers=[]
    for layer in target.layers:
        pairs=sorted(zip(layer.species,layer.stoichiometry,strict=True),key=lambda p:p[0].z)
        species,amount=zip(*pairs)
        if layers and layers[-1].species==species:
            # An amount is a relative count. Preserve the first representation
            # when a scale change leaves only floating-point round-off.
            prior=layers[-1].stoichiometry
            if all(math.isclose(x/max(amount),y/max(prior),rel_tol=8.*np.finfo(float).eps)
                   for x,y in zip(amount,prior,strict=True)):
                amount=prior
        layers.append(replace(layer,species=species,stoichiometry=amount))
    return replace(target,layers=tuple(layers))


def virtual_boundaries(flags,densities,fractions,se,moments):
    """Bits 16..22 refer to adjacent layers, checked for all tracked species."""
    for i in range(len(densities)-1):
        if bool(flags & (256<<i))!=bool(flags & (512<<i)):
            continue
        if (densities[i]==densities[i+1] and np.array_equal(fractions[i],fractions[i+1])
                and np.array_equal(se[:,i],se[:,i+1]) and np.array_equal(moments[i],moments[i+1])):
            flags |= 65536<<i
    return flags


def refine_optical(grid,beam,project,target,stopping,info):
    """Refine the hard interaction rate and both weak moment integrands.

    The path and optical depth use log-linear power interpolation; weak
    derivatives interpolate in energy. Probe each interval at three interior points.
    """
    from .grid_refinement import MAX_NODES,MIN_SPACING
    from .light_ion import transport_table
    # Leave margin for extrema between the three probes.
    log_tol=1.e-4
    moment_tol=2.5e-4
    grid=grid.copy()
    before=len(grid)
    for iteration in range(12):
        i,=np.nonzero((grid[:-1]<beam)&(grid[1:]>grid[:-1]*(1.+3.*MIN_SPACING)))
        if not i.size:
            break
        a,b=grid[i],grid[i+1]
        mid=np.sqrt(a*b)
        x=np.column_stack([a,np.sqrt(a*mid),mid,np.sqrt(mid*b),b]).ravel()
        tf=np.array([.25,.5,.75])
        linear_weight=(x.reshape(-1,5)[:,1:4]-a[:,None])/(b-a)[:,None]
        _,table=transport_table(project,target,x)
        err=np.zeros(len(mid))
        for l,m in enumerate(table):
            hard,sn,ang,_=m.T
            total=stopping(l,x)+sn
            for v in (hard,total,total/hard):
                y=np.log(v).reshape(-1,5)
                approx=y[:,:1]*(1.-tf)+y[:,4:]*tf
                err=np.maximum(err,np.max(np.abs(approx-y[:,1:4]),axis=1)/log_tol)
            for v in (sn/total,ang/total):
                y=v.reshape(-1,5)
                approx=y[:,:1]*(1.-linear_weight)+y[:,4:]*linear_weight
                error=np.abs(approx-y[:,1:4])/np.maximum(1.e-16,y[:,1:4])
                err=np.maximum(err,error.max(axis=1)/moment_tol)
        if not np.isfinite(err).all():
            raise ArithmeticError('Invalid optical refinement residual')
        info['optical_peak_tolerance_ratio']=float(err.max())
        info['optical_iterations']=iteration+1
        add=np.flatnonzero(err>1.)
        if not len(add):
            break
        if iteration==11 or len(grid)==MAX_NODES:
            info['capped']=True
            break
        if len(add)>MAX_NODES-len(grid):
            add=add[np.argsort(-err[add],kind='stable')[:MAX_NODES-len(grid)]]
        grid=np.sort(np.r_[grid,mid[add]])
    info.update(optical_added=len(grid)-before,effective_nodes=len(grid))
    return grid
