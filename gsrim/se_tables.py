"""Build per-species/layer Se(E) grids and path primitives for the GPU kernel.

Output arrays (float64):
  E_grid [n]          energy eV, geometric
  Se_grid [n]         eV/A at E_grid
  Tau_grid [n]        path optical depth ∫_{E0}^{E} dE'/Se(E')  in angstrom
                      (Tau[0]=0 at E_grid[0])
  Se_cutoff           Se at cutoff (host)
  Tau_cutoff          Tau at cutoff (host)

Sources priority: compatible NIST direct tables > IAEA direct material >
IAEA elemental Bragg approximation > analytic fallback.
"""
from __future__ import annotations

import math
import hashlib
import numpy as np

from .electronic_stopping import (
    lindhard_scharff_coefficient,
    biersack_varelas_stopping,
    effective_z,
    mean_excitation_energy,
    light_ion_bethe_extension,
)
from .iaea_stopping import load_index, build_series, bragg_compound, find_iaea_csv
from .nist_stopping import load_nist_index, get_se_series, material_phase, NAME_TO_TAG
from .element_defaults import ELEMENT_RECORDS
from .stopping_materials import matching_materials
from .iaea_stopping import canonical_phase

_INDEX_CACHE = None
_NIST_CACHE = None


def nist_index(force_reload=False):
    global _NIST_CACHE
    if _NIST_CACHE is None or force_reload:
        _NIST_CACHE = load_nist_index()
    return _NIST_CACHE


def iaea_index(force_reload=False):
    global _INDEX_CACHE
    if _INDEX_CACHE is None or force_reload:
        if find_iaea_csv() is None:
            _INDEX_CACHE = {}
        else:
            _INDEX_CACHE = load_index()
    return _INDEX_CACHE


def se_for_pair(
    projectile_symbol: str,
    projectile_z: int,
    projectile_mass_u: float,
    target_species: list[tuple[str, int, float, float]],
    # list of (symbol, z, mass_u, atomic_fraction) for one layer
    number_density_a3: float,
    layer_density_g_cm3: float,
    energy_grid: np.ndarray,
    model: str = "auto",
    *, target_name: str | None = None, target_phase: str = "solid",
    return_metadata: bool = False,
    policy_path=None,
    refinement_knots=None,
    _skip_nist=False,
):
    """Return Se(eV/A) on energy_grid for projectile in this layer.

    model: auto | iaea | solid-fit | solid-merge | solid-dpass | solid-calibrated | solid-adaptive | solid-response | solid-local | solid-friction | quality-aware | biersack-varelas | lindhard-scharff | bethe
    """
    e = np.asarray(energy_grid, dtype=float)
    requested_model=model
    quality_aware=model=='quality-aware'
    calibrated = model == 'solid-calibrated'
    friction=model=='solid-friction'
    local = model in ('solid-local','solid-friction') and canonical_phase(target_phase)=='solid'
    local_low = False
    response = model in ('solid-response','solid-local','solid-friction') and canonical_phase(target_phase)=='solid'
    adaptive = model in ('solid-adaptive','solid-response','solid-local','solid-friction')
    adaptive_series = None
    modern = adaptive or calibrated or model in ('solid-merge','solid-dpass')
    use_fit = (modern or model=='solid-fit') and canonical_phase(target_phase)=='solid'
    merge = modern and use_fit
    use_dpass = merge and (calibrated or model=='solid-dpass')
    if quality_aware or modern or model == 'solid-fit':
        model='auto'
    if model not in ('auto','iaea','biersack-varelas','lindhard-scharff','bethe'):
        raise ValueError('Unknown stopping model')
    if (e.ndim!=1 or e.size<1 or not np.all(np.isfinite(e)) or np.any(e<=0)
        or not np.isfinite(number_density_a3) or number_density_a3<=0
        or not np.isfinite(layer_density_g_cm3) or layer_density_g_cm3<=0):
        raise ValueError('Positive finite energies and material densities are required')
    if not target_species or not math.isclose(sum(s[3] for s in target_species),1.,rel_tol=1e-10):
        raise ValueError('Target atomic fractions must sum to one')
    for sym,z,m,f in [(projectile_symbol,projectile_z,projectile_mass_u,1.),*target_species]:
        if (sym not in ELEMENT_RECORDS or ELEMENT_RECORDS[sym]['z']!=z
            or not math.isfinite(m) or m<=0 or not math.isfinite(f) or f<0):
            raise ValueError('Invalid element identity, mass or atomic fraction')
    phase = canonical_phase(target_phase)
    index = iaea_index() if model in ('auto', 'iaea') else {}
    se = None
    source = "lindhard-scharff"
    metadata = {"requested_model": requested_model, "requested_phase": phase,
                "requested_target": target_name, "projectile": projectile_symbol,
                "reference_kind": "analytic approximation", "selection_notes": []}
    # Sparse slow heavy-ion elemental data did not support pooling over Z.
    # Preserve every R11 route on these targets, including direct constraints.
    if response:
        targets={z for _,z,_,f in target_species if f>0.}
        if max(projectile_z,*targets)>92 or (projectile_z>2 and len(targets)==1):
            response=False
            metadata['response_route']='adaptive'
            metadata['selection_notes'].append('No pooled response for heavy ions in elements or pairs above Z=92')
        else:
            metadata['response_route']='compound' if len(targets)>1 else 'light-element'
    if merge:
        from .merged_stopping import reviewed, extend_low, QUARANTINE
        index = reviewed(index)
        if response:
            from .response_stopping import corrected_index
            index = corrected_index(index)
        if local:
            from .local_stopping import local_index, note_changes
            index=local_index(index,electronic_only=friction)
            note_changes(index,projectile_symbol,target_species,metadata)
        metadata['excluded_direct_references'] = sorted(QUARANTINE)
    if (requested_model == 'solid-fit' or modern) and not use_fit:
        metadata['selection_notes'].append('Non-solid phase retains auto without a solid fit')

    # Evaluated direct-material tables precede experimental compilations. Match
    # actual composition, not a mutable layer label or an invented mean atom.
    if not _skip_nist and model in ("auto", "iaea") and projectile_symbol in ("H", "He"):
        ni = nist_index()
        names = [name for ion, name in ni if ion == projectile_symbol]
        candidates = matching_materials(target_species, names, preferred=target_name)
        for material in candidates:
            if material_phase(material) != phase:
                continue
            hit = get_se_series(projectile_symbol, material, layer_density_g_cm3, ni,
                            projectile_mass_u=projectile_mass_u)
            if hit is None:
                continue
            e_n, se_n = hit
            lo, hi = float(e_n[0]), float(e_n[-1])
            covered = (e >= lo) & (e <= hi)
            if use_fit or np.any(covered):
                data_energy, data_se = e_n, se_n
                se_tab = np.exp(np.interp(np.log(np.clip(e, lo, hi)), np.log(e_n), np.log(se_n)))
                se, source = ("hybrid", se_tab, lo, hi, covered), f"NIST:{projectile_symbol}/{material}"
                metadata.update(reference_kind="NIST evaluated direct-material table",
                    target=material, phase=phase, support_intervals_ev=[[lo,hi]],
                    curve_sha256=hashlib.sha256(e_n.tobytes()+se_n.tobytes()).hexdigest())
                metadata.update(getattr(ni,'sources',{}).get(
                    (projectile_symbol,NAME_TO_TAG.get(material,material)),{}))
                if merge and index:
                    extra = extend_low(index, projectile_symbol, target_species, target_name,
                                       layer_density_g_cm3, projectile_mass_u, e_n, se_n)
                    if local and not friction and extra is not None:
                        # Keep NIST unchanged; constrain the low curve separately.
                        local_low=True
                    elif extra is not None:
                        data_energy, data_se, intervals, info = extra
                        outside = np.zeros_like(covered)
                        for a, b in info['intervals_ev']:
                            outside |= (e>=a) & (e<=b) & (e<lo)
                        se_tab[outside] = np.exp(np.interp(np.log(e[outside]),
                                                           np.log(data_energy), np.log(data_se)))
                        se = ('hybrid', se_tab, intervals[0][0], hi, covered | outside)
                        source += '+IAEA-low'
                        metadata.update(iaea_low=info, iaea_low_nodes=int(outside.sum()),
                                        nist_nodes=int(covered.sum()), support_intervals_ev=intervals,
                                        reference_kind='NIST evaluated + joined IAEA compilation',
                                        merged_sha256=hashlib.sha256(data_energy.tobytes()+data_se.tobytes()).hexdigest())
                break

    # Direct compound observations precede elemental Bragg addition. Matching
    # solids to gas measurements is prohibited by phase-aware build_series.
    if model in ("auto", "iaea") and index and se is None:
        names = [name for ion, name in index if ion == projectile_symbol]
        candidates = matching_materials(target_species, names, preferred=target_name)
        if (use_fit and not candidates and 'Carbon' in names and len(target_species)==1
                and target_species[0][0]=='C'):
            candidates = ['Carbon']
        for material in candidates:
            ser = build_series(index, projectile_symbol, material, density_g_cm3=layer_density_g_cm3,
                               projectile_mass_u=projectile_mass_u, phase=phase)
            if ser is None or not (use_fit or np.any(ser.covers(e))):
                continue
            data_energy, data_se = ser.energy_ev, ser.se_ev_a
            if adaptive and merge and ser.experiments:
                adaptive_series = ser
            lo, hi = float(ser.energy_ev[0]), float(ser.energy_ev[-1])
            se_tab = np.exp(np.interp(np.log(e), np.log(ser.energy_ev), np.log(ser.se_ev_a)))
            se, source = ("hybrid", se_tab, lo, hi, ser.covers(e)), f"IAEA:{projectile_symbol}/{material}"
            metadata.update(ser.provenance())
            if (response and projectile_symbol=='H' and material=='GaN'
                    and 'Ag2001' in ser.sources):
                from .response_stopping import GAN_FACTOR, DATA_SHA
                if ser.source_sha256==DATA_SHA:
                    metadata.update(unit_review=dict(reference='Ag2001',factor=GAN_FACTOR,
                        original='E-15 eV cm2/atom',inferred='MeV/(mg/cm2)',rows=21))
            break
        if response and se is None and len(target_species)>1:
            metadata['selection_notes'].append('No direct compound table. Apply the response to the sum of constituent priors.')
        if not response and se is None and len(target_species) > 1:
            fracs = [(s[0], s[3]) for s in target_species]
            from .iaea_stopping import ELEMENT_DENSITY
            dens = [ELEMENT_DENSITY.get(s[0], 0.)
                    for s in target_species]
            ser = bragg_compound(index, projectile_symbol, fracs, dens, number_density_a3=number_density_a3,
                                 projectile_mass_u=projectile_mass_u, phase=phase)
            if ser is not None and (use_fit or np.any(ser.covers(e))):
                data_energy, data_se = ser.energy_ev, ser.se_ev_a
                lo, hi = float(ser.energy_ev[0]), float(ser.energy_ev[-1])
                se_tab = np.exp(np.interp(np.log(np.clip(e, lo, hi)), np.log(ser.energy_ev), np.log(ser.se_ev_a)))
                se, source = ("hybrid", se_tab, lo, hi, ser.covers(e)), "IAEA-Bragg"
                metadata.update(ser.provenance())
                metadata["reference_kind"] = "elemental Bragg approximation from experimental compilations"
                metadata["selection_notes"].append("No matching direct-material data selected")

    # Analytic fallback / low-energy fill
    k_ls = 0.0
    components=[]
    for sym, z, m, frac in target_species:
        if frac > 0:
            coefficient = lindhard_scharff_coefficient(
                projectile_z, int(z), projectile_mass_u, number_density_a3 * frac
            )
            k_ls+=coefficient
            components.append((int(z),frac,coefficient))

    if se is None or (isinstance(se, tuple) and se[0] == "hybrid"):
        if model == "lindhard-scharff":
            se_analytic = k_ls * np.sqrt(e)
            src_a = "LS"
        else:
            # Bragg additivity is applied to elemental stopping functions;
            # nonlinear BV must not be evaluated at an invented mean Z.
            se_analytic=sum(biersack_varelas_stopping(
                e,k,projectile_z,projectile_mass_u,number_density_a3*f,z,ck=1.0)
                for z,f,k in components)
            src_a = "BV"
            e_sw = 25.0e3 * max(projectile_mass_u, 1.0)
            w = np.clip(e / e_sw, 0.0, 1.0) ** 2
            se_ls = k_ls * np.sqrt(e)
            se_analytic = w * se_analytic + (1.0 - w) * se_ls
            if model == 'bethe':
                # This explicit research mode does not alter auto/data source
                # precedence. Bare-Z Bethe is not applied to heavy ions.
                metadata['bethe_transition_ev_per_u'] = [2.0e6, 5.0e6]
                metadata['bethe_transition_kind'] = 'fixed engineering blend, not a physical threshold'
                metadata['bethe_corrections'] = 'finite projectile mass; no shell, Barkas, Bloch or density-effect correction'
                if projectile_z not in (1, 2):
                    metadata['bethe_extension_status'] = 'retained-BV-heavy-ion-charge-model-unavailable'
                    metadata['selection_notes'].append('Bethe high-energy extension is restricted to H/He; heavy ions retain BV')
                else:
                    try:
                        i_mean = mean_excitation_energy([s[1] for s in target_species],
                                                       [s[3] for s in target_species])
                    except ValueError as error:
                        metadata['bethe_extension_status'] = 'retained-BV-missing-published-excitation-energy'
                        metadata['selection_notes'].append(str(error))
                    else:
                        z_mean = effective_z([s[1] for s in target_species],[s[3] for s in target_species])
                        se_analytic, bethe_weight = light_ion_bethe_extension(
                            e, se_analytic, projectile_z, projectile_mass_u,
                            number_density_a3, z_mean, i_mean)
                        src_a = 'BV+Bethe(H/He;2-5MeV/u)'
                        metadata.update(bethe_extension_status='available-light-ion-extension',
                            mean_excitation_ev=i_mean, stopping_charge=float(projectile_z),
                            bethe_active_nodes=int(np.count_nonzero(bethe_weight)),
                            bethe_full_nodes=int(np.count_nonzero(bethe_weight == 1.0)))
        if use_fit:
            from .residual_stopping import solid_factor, load_fit, anchor_residual, DATA_SHA
            # Correct each elemental cross section before Bragg addition.
            # Unsupported Z pairs keep the analytic coefficients.
            comp=tuple(sorted((z,float(f)) for z,f,_ in components))
            if response and max(projectile_z,*(z for z,_ in comp))<=92:
                from .response_stopping import coefficients, interpolate, SHA, KNOTS as RESPONSE_KNOTS, family
                coef=coefficients(projectile_z,comp)
                metadata.update(response_sha256=SHA,response_family=family(comp),
                    response_ev_u=(10.**RESPONSE_KNOTS).tolist(),response_ratio=np.exp(coef).tolist())
            else:
                coef=None
            def fitted(grid,details=None):
                if adaptive:
                    from .adaptive_stopping import prior, load_selector
                    raw=prior(grid,projectile_z,projectile_mass_u,number_density_a3,
                              components,load_selector(),details)
                    return raw if coef is None else raw*interpolate(grid/projectile_mass_u,coef)
                if use_dpass:
                    from .merged_stopping import binary_prior
                    return binary_prior(grid, projectile_z, projectile_mass_u, number_density_a3,
                                        components, biersack_varelas_stopping, calibrated)
                v = grid / projectile_mass_u
                weight = np.minimum(v / 25000., 1.)**2
                result = np.zeros_like(grid)
                for z, fraction, k in components:
                    bv = biersack_varelas_stopping(grid, k, projectile_z, projectile_mass_u,
                                                   number_density_a3*fraction, z)
                    base = weight*bv + (1.-weight)*k*np.sqrt(grid)
                    result += base*solid_factor(projectile_z, z, v)
                return result

            active = [z for z, _, _ in components if max(z, projectile_z) <= 92]
            if active:
                routes=[] if adaptive else None
                se_analytic = fitted(e,routes)
                if adaptive:
                    from .adaptive_stopping import KNOTS, constrain_curve, load_selector, DPASS_SHA
                    from .iaea_stopping import ATOMIC_MASS
                    src_a='adaptive(BV+DPASS)'
                    if response:
                        from .response_stopping import robust_curve as constrain_curve
                        if coef is not None:
                            src_a+='+solid-response'
                    outside=~se[4] if se is not None else np.ones_like(e,bool)
                    v=e/projectile_mass_u
                    metadata.update(adaptive_sha256=load_selector().sha,fit_csv_sha256=DATA_SHA,
                                    dpass_sha256=DPASS_SHA,fit_training_range_ev_u=[1000.,25.e6],
                                    dpass_range_ev_u=[1000.,1.e9],adaptive_routes=routes,
                                    adaptive_knots_ev_u=(10.**KNOTS).tolist(),
                                    adaptive_outside_nodes=int(outside.sum()),
                                    adaptive_low_extension_nodes=int(np.sum(outside & (v<1000.))),
                                    adaptive_rule='per-element geometric blend at current energy per u, before Bragg sum')
                    if adaptive_series is not None:
                        data_se,info=constrain_curve(adaptive_series,fitted(data_energy),
                            projectile_mass_u/ATOMIC_MASS[projectile_symbol])
                        if info is not None:
                            metadata.update(adaptive_direct=info,
                                            reference_kind='IAEA compilation constrained by adaptive prior')
                            new_tab=np.exp(np.interp(np.log(e),np.log(data_energy),np.log(data_se)))
                            se=(se[0],new_tab,*se[2:])
                            source+=('+response' if response else '+adaptive')
                elif use_dpass:
                    from .pair_physics import DPASS_SHA
                    src_a = 'DPASS21.06+velocity'
                    if calibrated:
                        from .merged_stopping import calibrated_model
                        src_a += '+residual'
                        metadata.update(dpass_residual_sha256=calibrated_model()[1],
                                        fit_csv_sha256=DATA_SHA, fit_training_range_ev_u=[1.e3,25.e6])
                    v = e/projectile_mass_u
                    outside = ~se[4] if se is not None else np.ones_like(e, bool)
                    metadata.update(dpass_sha256=DPASS_SHA, dpass_target_z=active,
                                    dpass_range_ev_u=[1000., 1e9],
                                    dpass_model_nodes=int(np.count_nonzero(outside & (v>=1e3) & (v<=1e9))),
                                    velocity_extension_nodes=int(np.count_nonzero(outside & (v<1e3))),
                                    high_extension_nodes=int(np.count_nonzero(outside & (v>1e9))))
                else:
                    src_a = 'solid-fit(BV)'
                    metadata.update(solid_fit_sha256=load_fit()[1], fit_csv_sha256=DATA_SHA,
                                    fitted_target_z=active, fit_training_range_ev_u=[1000., 25e6],
                                    fit_kind='IAEA solid-element BV residual, experimental model')
                if se is not None:
                    # Condition on actual data endpoints, never on whichever
                    # grid nodes happened to fall within coverage.
                    intervals = metadata['support_intervals_ev']
                    edges = np.ravel(intervals)
                    obs = np.exp(np.interp(np.log(edges), np.log(data_energy), np.log(data_se)))
                    se_analytic = anchor_residual(e, se_analytic, intervals, obs, fitted(edges))
                    metadata['residual_conditioning'] = 'exponential covariance in ln E, scale 1'
                    if merge and edges[0] <= 1000.*projectile_mass_u:
                        # Do not relax back toward a different extrapolation below
                        # an already slow measured endpoint (can induce a turnover).
                        low = e < edges[0]
                        se_analytic[low] = obs[0]*np.sqrt(e[low]/edges[0])
                        if coef is not None:
                            se_analytic[low]*=(interpolate(e[low]/projectile_mass_u,coef)/
                                               interpolate(edges[0]/projectile_mass_u,coef))
                            metadata['velocity_anchor_rule']='sqrt(E) times relative response'
                        metadata['velocity_anchor_ev'] = float(edges[0])
                        metadata['velocity_anchor_nodes'] = int(low.sum())
            if len(active) < len(components):
                metadata['selection_notes'].append('Pairs beyond Z=92 use BV without a trained factor')
        if isinstance(se, tuple) and se[0] == "hybrid":
            se_tab, e_lo, e_hi = se[1], se[2], se[3]
            se_analytic = np.maximum(se_analytic, 1e-8)
            in_table = se[4]
            se = np.where(in_table, se_tab, se_analytic)
            source += f" [{e_lo:g},{e_hi:g}]eV; outside={src_a}; fallback_nodes={int((~in_table).sum())}/{e.size}"
            metadata.update(data_nodes=int(in_table.sum()), fallback_nodes=int((~in_table).sum()),
                            total_nodes=int(e.size), fallback_model=src_a,
                            gap_policy=("adaptive BV/DPASS conditioned on supported edges"
                                        if 'adaptive_sha256' in metadata else
                                        "edge-conditioned DPASS outside support, including interior gaps"
                                        if use_dpass and 'dpass_sha256' in metadata else
                                        "edge-conditioned solid fit outside support, including interior gaps"
                                        if 'residual_conditioning' in metadata else
                                        "analytic fallback outside experiment support, including interior gaps"))
        else:
            se = se_analytic
            source = src_a
            metadata.update(data_nodes=0, fallback_nodes=int(e.size), total_nodes=int(e.size),
                            fallback_model=src_a)
            if model in ('auto','iaea'):
                metadata['selection_notes'].append('No compatible data support on requested energy grid')
    if refinement_knots is not None:
        if metadata.get('support_intervals_ev'):
            refinement_knots.extend([np.ravel(metadata['support_intervals_ev']), data_energy])
        if use_fit and any(max(t,projectile_z)<=92 for t,_,_ in components):
            if adaptive or use_dpass:
                from .pair_physics import DPASS_GRID
                refinement_knots.append(np.exp(DPASS_GRID)*projectile_mass_u)
            if adaptive:
                refinement_knots.append(10.**KNOTS*projectile_mass_u)
                if 'response_ev_u' in metadata:
                    refinement_knots.append(np.asarray(metadata['response_ev_u'])*projectile_mass_u)
        refinement_knots.append(np.array([25.e3*projectile_mass_u]))
    se = np.maximum(se, 1e-8)
    if quality_aware:
        # Loading a frozen artifact is deliberately separate from calibration.
        # An absent/stale policy preserves exactly the established auto path.
        from .stopping_policy import load_policy,key_for,apply_decisions
        policy,policy_metadata=load_policy(index,policy_path)
        metadata.update(policy_metadata)
        if policy is not None and source.startswith('IAEA:'):
            material=policy['materials'].get(key_for(projectile_symbol,metadata['target'],metadata['phase']))
            if material is not None:
                se,assessment=apply_decisions(e/projectile_mass_u,se_tab,se_analytic,in_table,
                                              material.get('decisions',[]))
                metadata.update(assessment)
                source+=f"; quality-aware-bv-nodes={assessment['bv_override_nodes']}/{e.size}"
            else:
                metadata.update(quality='unassessed',policy_reason='no material/phase policy entry')
        elif policy is not None:
            metadata.update(quality=('agency-evaluated-not-independent' if source.startswith('NIST:') else 'unassessed'),
                            policy_reason='NIST preference and Bragg/analytic fallback retain the legacy source chain')
    metadata['actual_source'] = source
    if local_low:
        from .local_stopping import blend_low
        low,_,low_meta=se_for_pair(projectile_symbol,projectile_z,projectile_mass_u,
            target_species,number_density_a3,layer_density_g_cm3,e,'solid-local',
            target_name=target_name,target_phase=target_phase,return_metadata=True,
            refinement_knots=refinement_knots,_skip_nist=True)
        se,source,metadata=blend_low(e,projectile_mass_u,low,se,low_meta,metadata,refinement_knots)
    if local and friction:
        from .friction import apply
        se,source,metadata=apply(index,projectile_symbol,target_species,number_density_a3,
                                e,projectile_mass_u,se,source,metadata,refinement_knots)
    return (se, source, metadata) if return_metadata else (se, source)


def build_tau(energy_grid, se_grid):
    """Integrate dE/Se exactly for each log-log linear (power-law) segment.

    Node increments integrate the log-log power-law stopping segments. The
    Revision 8 GPU path uses the same segment's analytic path and inverse;
    finite stopping-grid resolution remains a numerical approximation.
    """
    e = np.asarray(energy_grid, dtype=float)
    se = np.asarray(se_grid, dtype=float)
    if (e.ndim!=1 or len(e)<2 or se.shape!=e.shape or not np.all(np.isfinite(e))
        or not np.all(np.isfinite(se)) or np.any(e<=0) or np.any(np.diff(e)<=0) or np.any(se<=0)):
        raise ValueError('Stopping integration requires increasing positive energies and positive finite losses')
    # q=E/Se. The integral is d(log E) times the logarithmic mean of q0,q1.
    # Work in log space, avoiding overflow in q or a power-law exponent.
    log_e = np.log(e)
    log_se = np.log(se)
    with np.errstate(over='ignore',invalid='ignore',divide='ignore'):
        step = np.log1p(np.diff(e)/e[:-1])
    # For very large ratios diff/e can overflow although its logarithm is finite.
    step = np.where(np.isfinite(step),step,np.diff(log_e))
    a = log_e[:-1]-log_se[:-1]
    b = log_e[1:]-log_se[1:]
    delta = b-a
    small = np.abs(delta)<1e-6
    # log(exprel(x)) = x/2 + x^2/24 + O(x^4); stable at p=1.
    log_mean = np.empty_like(delta)
    log_mean[small] = a[small]+delta[small]/2+delta[small]**2/24
    larger = ~small
    magnitude = np.abs(delta[larger])
    log_mean[larger] = (np.maximum(a[larger],b[larger])
        +np.log(-np.expm1(-magnitude))-np.log(magnitude))
    with np.errstate(over='ignore',under='ignore',invalid='ignore'):
        increments = np.exp(np.log(step)+log_mean)
        tau = np.concatenate(([0.],np.cumsum(increments)))
    if not np.all(np.isfinite(tau)) or np.any(np.diff(tau)<=0):
        raise ValueError('Stopping integral is not representable as increasing finite float64 values')
    return tau


def default_energy_grid(e_min=1.0, e_max=50e6, n=256):
    return np.geomspace(e_min, e_max, n)


def build_layer_tables(project_ion, layers, model="auto"):
    """For each layer build (E, Se, Tau) for every species index used on device.

    Returns dict with lists aligned to device species order.
    """
    ion_sym = project_ion.get("symbol", "?")
    ion_z = int(project_ion["z"])
    ion_m = float(project_ion["mass_u"])
    e_grid = default_energy_grid(max(1.0, project_ion.get("cutoff_hint", 1.0)),
                                 max(1e6, project_ion["energy_kev"] * 1000 * 4), 320)
    out = []
    for layer in layers:
        # layer may be Layer object or dict
        if hasattr(layer, "species"):
            species = [(s.symbol, s.z, s.mass_u, f) for s, f in zip(layer.species, layer.fractions)]
            n_a3 = layer.number_density_a3
            rho = layer.density_g_cm3
        else:
            species = []
            total = sum(s["amount"] for s in layer["species"])
            for s in layer["species"]:
                species.append((s["symbol"], s["z"], s["mass_u"], s["amount"] / total))
            # approximate number density
            avg_m = sum(s[2] * s[3] for s in species)
            n_a3 = layer["density_g_cm3"] * 6.02214076e23 / avg_m / 1e24
            rho = layer["density_g_cm3"]
        se, src = se_for_pair(ion_sym, ion_z, ion_m, species, n_a3, rho, e_grid, model=model,
                             target_name=layer.get('stopping_target',layer.get('name')) if isinstance(layer,dict) else None,
                             target_phase=layer.get('phase','solid') if isinstance(layer,dict) else 'solid')
        tau = build_tau(e_grid, se)
        out.append({"energy_ev": e_grid, "se_ev_a": se, "tau_a": tau, "source": src,
                    "n_a3": n_a3, "rho": rho})
    return out
