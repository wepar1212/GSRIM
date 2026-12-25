"""Reference comparisons and convergence helpers.

Reference values are literature/agency data, not SRIM output and not fitted
to GSRIM. NIST PSTAR/ASTAR projected-range style values follow ICRU 49
methods (https://physics.nist.gov/PhysRefData/Star/Text/).

The projected-range and CSDA columns are distinct. We use projected ranges.
NIST transport-theory ranges and implanted-only BCA endpoint means are not
identical statistics, especially when backscattering is substantial. Auto
stopping can also share NIST electronic data, so these comparisons are not
independent experimental validation. Do not tune a global scale to their ratios.
"""
from dataclasses import dataclass
import copy
import math
from pathlib import Path
import tempfile
import numpy as np
from .project import DEFAULT, validate
from .simulation import Simulation
from .nist_stopping import load_projected_range_tables
from .element_defaults import ELEMENT_RECORDS


@dataclass(frozen=True)
class RangeTarget:
    ion_symbol: str
    ion_z: int
    ion_mass_u: float
    target_symbol: str
    target_z: int
    target_mass_u: float
    target_density_g_cm3: float
    energy_kev: float
    projected_range_nm: float
    source: str
    quantity: str = "projected range (ICRU-49 / NIST PSTAR-ASTAR style)"
    source_sha256: str = ""
    reference_kind: str = "agency evaluated transport-theory range; not experimental measurement"

    def ratio(self, measured_nm):
        if measured_nm is None or not math.isfinite(measured_nm):
            return None
        return measured_nm / self.projected_range_nm


# Verified NIST ASTAR/PSTAR-style targets (He/H in Si), depths at 2.33 g/cm3.
_LEGACY_TARGETS = [
    RangeTarget("He", 2, 4.0026, "Si", 14, 28.085, 2.329, 10.0, 103.9,
                "NIST ASTAR / ICRU 49 methods"),
    RangeTarget("He", 2, 4.0026, "Si", 14, 28.085, 2.329, 50.0, 410.6,
                "NIST ASTAR / ICRU 49 methods"),
    RangeTarget("He", 2, 4.0026, "Si", 14, 28.085, 2.329, 100.0, 665.2,
                "NIST ASTAR / ICRU 49 methods"),
    RangeTarget("H", 1, 1.00794, "Si", 14, 28.085, 2.329, 10.0, 125.5,
                "NIST PSTAR / ICRU 49 methods"),
    RangeTarget("H", 1, 1.00794, "Si", 14, 28.085, 2.329, 50.0, 454.1,
                "NIST PSTAR / ICRU 49 methods"),
]


def tabulated_range_targets(tables=None):
    """26 H/He cases; read projected ranges, never CSDA or extrapolated values."""
    tables = load_projected_range_tables() if tables is None else tables
    result = []
    for ion,z,mass in [('H',1,1.007276466621),('He',2,4.001506179127)]:
        for material,rho in [('Si',2.329),('Al',2.70),('Cu',8.96),('W',19.25)]:
            table = tables.get((ion,material))
            if table is None:
                continue
            energies = [10.,100.,1000.] + ([50.] if material=='Si' else [])
            for kev in sorted(energies):
                e = kev*1000.
                if not table['energy_ev'][0] <= e <= table['energy_ev'][-1]:
                    continue
                mass_range = float(np.exp(np.interp(np.log(e), np.log(table['energy_ev']),
                                                   np.log(table['projected_g_cm2']))))
                record = ELEMENT_RECORDS[material]
                result.append(RangeTarget(ion,z,mass,material,record['z'],record['mass_u'],rho,
                    kev,mass_range/rho*1e7,table['source_file'],source_sha256=table['source_sha256']))
    return result


# Fall back to the historical five targets only if downloaded tables are absent.
VALIDATION_TARGETS = tabulated_range_targets() or _LEGACY_TARGETS


def project_for_target(target: RangeTarget, ions=8192, thickness_a=None, mode="ions", stopping="auto", stopping_policy=None):
    """Build a GSRIM project thick enough for the reference range."""
    p = copy.deepcopy(DEFAULT)
    p["name"] = f"Validation {target.ion_symbol} in {target.target_symbol} @ {target.energy_kev:g} keV"
    p["ion"] = {
        "symbol": target.ion_symbol,
        "z": target.ion_z,
        "mass_u": target.ion_mass_u,
        "energy_kev": target.energy_kev,
        "angle_deg": 0.0,
    }
    # Amorphous elemental target; displacements unused in ions mode.
    p["layers"] = [{
        "name": target.target_symbol,
        "thickness_a": float(thickness_a if thickness_a is not None
                             else max(5000.0, 8.0 * target.projected_range_nm * 10.0)),
        "density_g_cm3": target.target_density_g_cm3,
        "species": [{
            "symbol": target.target_symbol,
            "z": target.target_z,
            "mass_u": target.target_mass_u,
            "amount": 1.0,
            "displacement_ev": 25.0 if target.target_z == 14 else 40.0,
            "lattice_ev": 3.0,
            "surface_ev": 4.7,
        }],
    }]
    p["run"] = {
        "ions": int(ions),
        "seed": 12345,
        "batch_size": min(16384, max(1024, int(ions))),
        "bins": 200,
        "cutoff_ev": 3.0,
        "max_events": 100000,
        "mode": mode,
        "impact_scale": 1.0,
    }
    p["physics"] = {"stopping": stopping, "scattering": "table", "validated": False}
    if stopping_policy is not None:
        p['physics']['stopping_policy']=str(stopping_policy)
    validate(p)
    return p


def run_range_comparison(target: RangeTarget, ions=8192, timeout_s=180.0, mode="ions", stopping="auto", stopping_policy=None):
    """Run one validation case and return a structured comparison."""
    project = project_for_target(target, ions=ions, mode=mode, stopping=stopping,stopping_policy=stopping_policy)
    with tempfile.TemporaryDirectory(prefix='gsrim-range-reference-') as folder:
        sim = Simulation(project,checkpoint_path=Path(folder)/'checkpoint.npz')
        sim.start()
        sim.thread.join(timeout_s)
        if sim.thread.is_alive():
            sim.cancel()
            sim.thread.join(30)
            raise RuntimeError(f"Validation run timed out for {target}")
        if sim.status != "completed":
            raise RuntimeError(f"Validation run failed: {sim.status} {sim.error}")
        snap = sim.snapshot()
    stats = snap["stats"]
    measured = stats["mean_range_nm"]
    return {
        "ion": f"{target.ion_symbol} ({target.ion_z})",
        "target": f"{target.target_symbol}",
        "energy_kev": target.energy_kev,
        "ions": ions,
        "mode": mode,
        "reference_nm": target.projected_range_nm,
        "measured_mean_range_nm": measured,
        "measured_std_nm": stats["range_std_nm"],
        "measured_se_nm": stats["mean_range_se_nm"],
        "ratio_measured_over_reference": target.ratio(measured),
        "relative_difference": target.ratio(measured)-1 if target.ratio(measured) is not None else None,
        "source": target.source,
        "source_sha256": target.source_sha256,
        "reference_kind": target.reference_kind,
        "requested_stopping": stopping,
        "se_sources": snap['se_sources'],
        "stopping_provenance": snap['stopping_provenance'],
        "stopping_signature": snap['stopping_signature'],
        "quantity": target.quantity,
        "max_energy_error_ev": stats["max_energy_error_ev"],
        "implanted": stats["implanted"],
        "backscattered": stats["backscattered"],
        "failed_histories": stats["failed_histories"],
        "notes": [
            "NIST/ICRU values are transport-theory projected ranges, not BCA Monte Carlo means.",
            "GSRIM uses ZBL nuclear scattering and the electronic sources recorded above; model differences are expected.",
            "Auto H/He electronic stopping can share the NIST source: this is a consistency check, not independent experimental validation.",
            "The measured mean is conditional on implanted ions; escaping fractions are reported separately.",
            "Do not rescale GSRIM to force agreement; report the ratio.",
        ],
    }


def convergence_impact_scale(project, scales=(0.8, 1.0, 1.25), ions=2048):
    """Check that global physics is stable when the geometric impact scale moves."""
    results = []
    for scale in scales:
        p = copy.deepcopy(project)
        p["run"]["ions"] = ions
        p["run"]["impact_scale"] = scale
        validate(p)
        with tempfile.TemporaryDirectory(prefix='gsrim-impact-convergence-') as folder:
            sim = Simulation(p,checkpoint_path=Path(folder)/'checkpoint.npz')
            sim.start(); sim.thread.join(180)
            if sim.thread.is_alive():
                sim.cancel();sim.thread.join(30)
                raise RuntimeError(f'Convergence run timed out at scale={scale}')
            if sim.status != "completed":
                raise RuntimeError(f"Convergence run failed at scale={scale}: {sim.error}")
            stats = sim.snapshot()["stats"]
        results.append({
            "impact_scale": scale,
            "mean_range_nm": stats["mean_range_nm"],
            "displacements_per_ion": stats["displacements_per_ion"],
            "max_energy_error_ev": stats["max_energy_error_ev"],
        })
    ranges = [r["mean_range_nm"] for r in results if r["mean_range_nm"] is not None]
    spread = (max(ranges) - min(ranges)) / (sum(ranges)/len(ranges)) if ranges else None
    return {"results": results, "relative_range_spread": spread}


def convergence_stopping_grid(project, nodes=(160,320,640,1280), ions=2048, timeout_s=180.):
    """Same histories at multiple electronic grids; finest is numerical reference.

    This is not an experimental accuracy metric. A single resolution family
    cannot certify every other numerical/physical approximation in transport.
    """
    nodes=tuple(nodes)
    if len(nodes)<2 or len(set(nodes))!=len(nodes):
        raise ValueError('Use at least two distinct stopping grid resolutions')
    if any(type(count) is not int or not 64<=count<=8192 for count in nodes):
        raise ValueError('stopping_grid_nodes must be an integer in [64, 8192]')
    results=[]
    for count in sorted(nodes):
        p=copy.deepcopy(project)
        p['run']['ions']=ions
        p['physics']['stopping_grid_nodes']=count
        p,_=validate(p)
        with tempfile.TemporaryDirectory(prefix='gsrim-grid-convergence-') as folder:
            sim=Simulation(p,checkpoint_path=Path(folder)/'checkpoint.npz')
            sim.start();sim.thread.join(timeout_s)
            if sim.thread.is_alive():
                sim.cancel();sim.thread.join(30)
                raise RuntimeError(f'Grid convergence timed out at nodes={count}')
            if sim.status!='completed':
                raise RuntimeError(f'Grid convergence failed at nodes={count}: {sim.error}')
            snap=sim.snapshot()
        results.append({'stopping_grid_nodes':count,'effective_nodes':sim.nse,'stats':snap['stats'],
                        'stopping_signature':snap['stopping_signature'],'se_sources':snap['se_sources']})
    reference=results[-1]['stats']['mean_range_nm']
    for row in results:
        mean=row['stats']['mean_range_nm']
        row['relative_mean_difference_to_finest']=(mean/reference-1 if mean is not None and reference else None)
    return {'quantity':'Implanted-ion mean range compared with the finest grid in this sweep',
            'is_experimental_accuracy':False,'seed':project['run']['seed'],'ions_per_case':ions,
            'results':results}
