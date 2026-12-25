"""Optional refinement of the common electronic energy axis used in transport."""
import numpy as np

MAX_NODES = 8192
LOG_TOLERANCE = 2.e-4
MIN_SPACING = 1.e-10


def refine(base, curves, beam_ev):
    """Preserve base nodes. Each curve(grid, knots) may supply breakpoints."""
    grid = np.asarray(base, dtype=np.float64)
    if (grid.ndim != 1 or not 2 <= len(grid) <= MAX_NODES or not curves or
            not np.all(np.isfinite(grid)) or not np.all(np.diff(grid) > 0) or
            not 0 < grid[0] < beam_ev <= grid[-1]):
        raise ValueError('Invalid stopping refinement input')
    info = dict(base_nodes=len(grid), log_tolerance=LOG_TOLERANCE,
                probe_steps=0, capped=False)
    knots = [np.asarray([beam_ev])]
    for curve in curves:
        curve(grid, knots)
    extra = np.unique(np.concatenate(knots))
    extra = extra[(extra>grid[0]) & (extra<=beam_ev)]
    # Prevent tiny segments with indistinguishable cumulative paths.
    pos = np.searchsorted(grid, extra)
    extra = extra[(extra>grid[pos-1]*(1.+MIN_SPACING)) & (extra<grid[pos]*(1.-MIN_SPACING))]
    extra = extra[np.diff(np.r_[0.,extra])>extra*MIN_SPACING]
    if len(extra)>MAX_NODES-len(grid):
        info['capped'] = True
        extra = extra[np.linspace(0,len(extra)-1,MAX_NODES-len(grid),dtype=int)]
    grid = np.sort(np.r_[grid,extra])
    info['inserted_knots'] = len(extra)
    # Probe all intervals. A new knot needed by one active recoil or layer
    # also resolves the other curves there. This is a sampled error indicator.
    for step in range(7):
        test = np.empty(2*len(grid)-1)
        test[::2] = grid
        test[1::2] = np.sqrt(grid[:-1]*grid[1:])
        error = np.zeros(len(grid)-1)
        for curve in curves:
            y = np.log(curve(test, None))
            error = np.maximum(error, np.abs(y[1::2]-.5*(y[:-2:2]+y[2::2])))
        if not np.isfinite(error).all():
            raise ValueError('Invalid stopping on refined grid')
        error[test[1::2]>beam_ev] = 0.
        info.update(probe_steps=step+1, max_midpoint_log_error=float(error.max()))
        add, = np.nonzero((error>LOG_TOLERANCE) & (grid[1:]>grid[:-1]*(1.+3.*MIN_SPACING)))
        if not len(add) or step==6 or len(grid)==MAX_NODES:
            info['capped'] |= bool(error.max()>LOG_TOLERANCE)
            break
        if len(add)>MAX_NODES-len(grid):
            add = add[np.argsort(-error[add],kind='stable')[:MAX_NODES-len(grid)]]
        grid = np.sort(np.r_[grid,test[2*add+1]])
    info['effective_nodes'] = len(grid)
    return grid, info
