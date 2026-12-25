"""Read-only observations of primary ions. Lengths in angstrom, energies in eV."""
import math
import numpy as np

# Mirrors the optional GSRIM_DIAGNOSTICS kernel argument. All-zero exit and
# peak blocks mean no primary exit and no positive hard transfer respectively.
PRIMARY_COLUMNS = (
    "id", "exit_ev", "exit_ux", "exit_uy", "exit_uz", "path_a", "hard_count",
    "hard_transfer_ev", "peak_transfer_ev", "peak_z_a", "peak_path_a",
    "peak_incident_ev", "peak_impact_a", "peak_target_z", "peak_cm_rad",
    "peak_before_uz", "peak_after_uz", "hard_projection_loss_a",
)


def check_primary(log, records, project, offset=0):
    """Validate row identity, event bounds and direction, including resumed batches."""
    n = len(records)
    if (records.shape != (n, 24) or not np.isfinite(records).all()
            or log.shape != (n, len(PRIMARY_COLUMNS)) or log.dtype != np.float64
            or not np.isfinite(log).all() or not np.array_equal(log[:, 0], records[:, 18])
            or not np.array_equal(log[:, 0], np.arange(offset, offset+n))):
        raise ValueError("Invalid primary diagnostic rows or IDs")
    exited = np.isin(records[:, 0], [1, 2])
    peak = log[:, 8] > 0
    e0 = project['ion']['energy_kev'] * 1000.
    thickness = sum(layer['thickness_a'] for layer in project['layers'])
    elements = [s['z'] for layer in project['layers'] for s in layer['species']]
    tol = max(1e-5, e0 * 1e-9)
    length_tol = 1e-7 + log[:, 5] * 1e-9
    complete = records[:, 0] != 3
    if (np.any(np.linalg.norm(records[complete, 1:4], axis=1) > (log[:, 5]+length_tol)[complete])
            or np.any(log[:, 9] > log[:, 10]+length_tol)
            or np.any(complete & peak & (np.abs(records[:, 3]-log[:, 9]) > log[:, 5]-log[:, 10]+length_tol))
            or np.any((log[:, 6] == 0) & (log[:, 17] != 0))):
        raise ValueError("Inconsistent primary path geometry")
    if (np.any(log[~exited, 1:5]) or np.any(log[exited, 1] <= 0)
            or np.any(log[:, 1] > records[:, 8] + tol)
            or np.any((log[:, 4] > 0) != (records[:, 0] == 2))
            or np.any((log[:, 4] < 0) != (records[:, 0] == 1))
            or np.any(np.abs(np.linalg.norm(log[exited, 2:5], axis=1)-1) > 1e-8)):
        raise ValueError("Invalid primary exit")
    if (np.any(log[:, 5:15] < 0) or np.any(log[~peak, 8:17])
            or np.any(log[:, 5] > records[:, 19]+1e-7)
            or np.any(log[:, 6] != np.floor(log[:, 6])) or np.any(log[:, 6] > records[:, 10])
            or np.any(peak & (log[:, 6] == 0))
            or np.any(log[:, 7] + log[:, 1] > e0 + tol) or np.any(log[:, 8] > log[:, 7]+tol)
            or np.any(log[:, 7] > log[:, 6]*log[:, 8]+tol)
            or np.any(log[:, 9] > thickness+1e-7) or np.any(log[:, 10] > log[:, 5])
            or np.any(log[:, 8] > log[:, 11]+tol) or np.any(log[:, 11] > e0+tol)
            or not np.isin(log[peak, 13], elements).all() or np.any(log[:, 14] > math.pi + 1e-9)
            or np.any(np.abs(log[:, 15:17]) > 1+1e-8)):
        raise ValueError("Invalid primary collision or path")
    # In cascade mode the escape ledger includes recoils. Only the exit
    # direction and energy of the incident particle belong in this log.
    if project['run']['mode'] == 'ions' and (np.any(log[:, 1] != records[:, 8])
            or np.any(log[:, 5] != records[:, 19]) or np.any(log[:, 7] > records[:, 5] + tol)):
        raise ValueError("Primary log disagrees with energy or path records")
    for layer in project['layers']:
        for species in layer['species']:
            mask = log[:, 13] == species['z']
            if not mask.any():
                continue
            m1, m2 = project['ion']['mass_u'], species['mass_u']
            transfer = log[mask, 11]*(4*m1*m2/(m1+m2)**2)*np.sin(log[mask, 14]*.5)**2
            if not np.allclose(transfer, log[mask, 8], rtol=1.e-10, atol=1.e-7):
                raise ValueError("Inconsistent two-body energy transfer")


def beam_coordinates(log, angle_deg, reverse=False):
    """Polar angle from the incident (or reversed) beam and azimuth in its transverse plane."""
    a = math.radians(angle_deg)
    u, v, w = log[:, 2:5].T
    along = u * math.sin(a) + w * math.cos(a)
    side = u * math.cos(a) - w * math.sin(a)
    if reverse:
        along, side = -along, -side
    return np.degrees(np.arctan2(np.hypot(side, v), along)), np.degrees(np.arctan2(v, side))


def projected_terms(log, records, angle_deg):
    """Signed components of z (nm). Valid for complete primary paths.

    A hard turn at arc length s changes z by (L-s) times the change in uz.
    These terms are descriptive. Removing a real collision would also change L.
    """
    path = log[:, 5]
    straight = math.cos(math.radians(angle_deg)) * path
    peak = (path - log[:, 10]) * (log[:, 16] - log[:, 15])
    return dict(path_nm=straight*.1, peak_turn_nm=peak*.1,
                other_hard_turns_nm=(-log[:, 17]-peak)*.1,
                remaining_nm=(records[:, 3]-straight+log[:, 17])*.1)


def write_primary_csv(path, log, records, project):
    """Export all histories, retaining flags. Undefined measurements are empty."""
    import csv
    check_primary(log, records, project)
    angle = project['ion']['angle_deg']
    polar, azimuth = beam_coordinates(log, angle)
    terms = projected_terms(log, records, angle)
    with open(path, 'x', encoding='utf-8-sig', newline='') as f:
        rows = csv.writer(f)
        rows.writerow([*PRIMARY_COLUMNS, 'status', 'failed', 'x_a', 'y_a', 'z_a',
                       'angle_from_beam_deg', 'azimuth_deg', *terms])
        for i, (obs, rec) in enumerate(zip(log, records, strict=True)):
            fields = obs.tolist()
            fields[0], fields[6] = int(obs[0]), int(obs[6])
            if not obs[8]:
                fields[8:17] = ['']*9
            if rec[0] not in (1, 2):
                fields[1:5] = ['']*4
                angles = ['', '']
            else:
                angles = [polar[i], azimuth[i] if 0. < polar[i] < 180. else '']
            components = [v[i] for v in terms.values()] if not rec[16] else ['']*len(terms)
            rows.writerow([*fields, int(rec[0]), int(rec[16]), *rec[1:4], *angles, *components])


def response_bins(x, edges, fwhm=0.):
    """Expected counts for a Gaussian response. No random draws and no renormalization."""
    x, edges = np.asarray(x, float), np.asarray(edges, float)
    if (edges.ndim != 1 or not 2 <= edges.size <= 4097 or not np.all(np.diff(edges)>0)
            or not np.isfinite(edges).all() or x.ndim != 1 or not np.isfinite(x).all()
            or not math.isfinite(fwhm) or fwhm < 0):
        raise ValueError('Expected finite samples, ascending edges and nonnegative FWHM')
    if fwhm == 0.:
        counts = np.histogram(x, bins=edges)[0]
        under, over = np.count_nonzero(x < edges[0]), np.count_nonzero(x > edges[-1])
    else:
        from scipy.special import ndtr
        sigma = fwhm / math.sqrt(8.*math.log(2.))
        if sigma == 0:
            raise ValueError('Resolution is too small')
        step = max(1, 1_000_000 // len(edges))
        cdf = np.zeros(len(edges))
        for i in range(0, len(x), step):
            cdf += ndtr((edges[:, None]-x[None, i:i+step])/sigma).sum(axis=1)
        counts, under, over = np.diff(cdf), cdf[0], len(x)-cdf[-1]
    return dict(edges=edges.tolist(), counts=counts.tolist(), underflow=float(under),
                overflow=float(over), fwhm=fwhm)


def observe(sim, kind, *, cone_deg=None, floor_nm=0., fwhm=0., edges=None):
    """Evaluate a separate observation of a completed checkpoint, preserving the raw score."""
    from . import ENGINE_REVISION
    with sim.lock:
        if (sim.engine_revision != ENGINE_REVISION or sim.completed != sim.project['run']['ions']
                or sim.status == 'error' or not sim.records):
            raise ValueError('Requires a complete current-revision run')
        r = np.concatenate(sim.records)
        log = sim.primary_records()
    if log is None:
        raise ValueError('Enable primary_diagnostics when running the project')
    check_primary(log, r, sim.project)
    if (len(r) != sim.completed or np.any(r[:, [9, 16, 23]]) or not np.isin(r[:, 0], [0, 1, 2]).all()
            or np.max(np.abs(r[:, 4:10].sum(axis=1)/(sim.project['ion']['energy_kev']*1000.)-1)) > 1.e-8):
        raise ValueError('Failed or unbalanced histories are not scored')
    if kind not in ('depth', 'transmission', 'reflection'):
        raise ValueError('Unknown observable')
    if kind == 'depth':
        if cone_deg is not None or not math.isfinite(floor_nm) or floor_nm < 0:
            raise ValueError('Depth requires a nonnegative floor and no exit cone')
        available = r[:, 0] == 0
        selected = available & (r[:, 3] >= floor_nm*10.)
        values = r[selected, 3]*.1
        units = 'nm'
        bounds = (0., sim.target.thickness_a*.1)
    else:
        if floor_nm != 0 or (cone_deg is not None and not 0. <= cone_deg <= 180.):
            raise ValueError('Exit spectra require a 0–180 degree half-angle and no depth floor')
        back = kind == 'reflection'
        available = r[:, 0] == (1 if back else 2)
        selected = available.copy()
        if cone_deg is not None:
            polar, _ = beam_coordinates(log, sim.project['ion']['angle_deg'], reverse=back)
            selected &= polar <= cone_deg
        values = log[selected, 1]*.001
        units = 'keV'
        bounds = (0., float(sim.project['ion']['energy_kev']))
    if edges is None:
        edges = np.linspace(*bounds, sim.project['run']['bins']+1)
    return dict(observable=kind, unit=units, total=len(r), available=int(available.sum()),
                selected=len(values), cone_half_angle_deg=cone_deg, floor_nm=floor_nm,
                selected_mean=float(values.mean()) if len(values) else None,
                selected_sd=float(values.std(ddof=1)) if len(values)>1 else None,
                response=response_bins(values, edges, fwhm))
