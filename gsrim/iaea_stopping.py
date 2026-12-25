"""IAEA electronic-stopping database loader and Se(E) table builder.

Data: IAEA NDS Stopping Power Database (Montanari et al. NIMB 2024),
bulk CSV from https://www-nds.iaea.org/stopping/download/tuples
(provider-versioned). Converted to GSRIM units: energy eV, Se eV/angstrom.

IAEA CSV labels each energy row (eV/keV/MeV, total or per u).
Linear Se [eV/A] = S_m [MeV cm^2/mg] * rho [g/cm^3] * 10.
Energy [eV] = (MeV/u) * mass_u * 1e6.
"""
from __future__ import annotations

import csv
import math
import hashlib
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from .element_defaults import ELEMENT_RECORDS

ROOT = Path(__file__).resolve().parents[1]
CSV_CANDIDATES = [
    ROOT / "data" / "stopping" / "extracted" / "StoppingPower.csv",
    ROOT / "data" / "stopping" / "StoppingPower.csv",
]
CACHE_PATH = ROOT / "data" / "stopping" / "iaea_index.npz"

# Approximate atomic masses for energy conversion when isotope mass missing.
ATOMIC_MASS = {
    "H": 1.008, "He": 4.0026, "Li": 6.94, "Be": 9.0122, "B": 10.81, "C": 12.011,
    "N": 14.007, "O": 15.999, "F": 18.998, "Ne": 20.18, "Na": 22.99, "Mg": 24.305,
    "Al": 26.982, "Si": 28.085, "P": 30.974, "S": 32.06, "Cl": 35.45, "Ar": 39.948,
    "K": 39.098, "Ca": 40.078, "Ti": 47.867, "Cr": 51.996, "Mn": 54.938, "Fe": 55.845,
    "Ni": 58.693, "Cu": 63.546, "Zn": 65.38, "Ga": 69.723, "Ge": 72.63, "As": 74.922,
    "Zr": 91.224, "Nb": 92.906, "Mo": 95.95, "Ag": 107.87, "In": 114.82, "Sn": 118.71,
    "I": 126.9, "Xe": 131.29, "Ba": 137.33, "Hf": 178.49, "Ta": 180.95, "W": 183.84,
    "Pt": 195.08, "Au": 196.97, "Pb": 207.2, "U": 238.03,
}
# One reference mass per element gives all isotope experiments a common
# velocity axis; build_series rescales that axis to the requested projectile.
ATOMIC_MASS.update({s:r['mass_u'] for s,r in ELEMENT_RECORDS.items()})

# Default densities g/cm3 for elemental linearization when table is mass stopping.
ELEMENT_DENSITY = {
    "H": 0.0000899, "He": 0.0001785, "Li": 0.534, "B": 2.34, "C": 2.267, "N": 0.001251,
    "O": 0.001429, "F": 0.001696, "Ne": 0.0009, "Na": 0.971, "Mg": 1.738, "Al": 2.70,
    "Si": 2.329, "P": 1.82, "S": 2.067, "Cl": 0.003214, "Ar": 0.001784, "K": 0.862,
    "Ca": 1.54, "Ti": 4.54, "Cr": 7.19, "Mn": 7.43, "Fe": 7.874, "Ni": 8.908, "Cu": 8.96,
    "Zn": 7.14, "Ga": 5.91, "Ge": 5.323, "Zr": 6.506, "Nb": 8.57, "Mo": 10.28,
    "Ag": 10.49, "In": 7.31, "Sn": 7.287, "I": 4.93, "Xe": 0.005887, "Ba": 3.51,
    "Hf": 13.31, "Ta": 16.69, "W": 19.25, "Pt": 21.45, "Au": 19.32, "Pb": 11.34,
    "U": 19.1,
}

# Common compound densities for mass-stopping linearization.
COMPOUND_DENSITY = {
    "SiO2": 2.20, "Si3N4": 3.17, "SiC": 3.21, "GaAs": 5.32, "GaN": 6.15, "GaP": 4.13,
    "Al2O3": 3.95, "Kapton": 1.42, "Mylar": 1.38, "Polyethylene": 0.94,
    "Polypropylene": 0.90, "Polystyrene": 1.05, "PVC": 1.3, "Teflon": 2.2,
    "Polycarbonate": 1.2, "Water": 1.0, "Air": 0.001205,
}


def find_iaea_csv() -> Path | None:
    for p in CSV_CANDIDATES:
        if p.is_file():
            return p
    return None


def _mass_for(projectile: str, ion_isotope: str) -> float:
    try:
        m = float(ion_isotope)
        if math.isfinite(m) and m > 0:
            return m
    except ValueError:
        pass
    mass=ATOMIC_MASS.get(projectile)
    if mass is None:raise ValueError('No projectile mass for '+projectile)
    return mass


def energy_to_ev(value, unit, projectile, isotope=''):
    """Convert to the element's reference-mass energy (same E/m, same speed)."""
    unit=unit.strip().lower().replace(' ', '')
    per_u=unit.endswith('/u')
    base=unit[:-2] if per_u else unit
    scale={'ev':1.,'kev':1e3,'mev':1e6}.get(base)
    if scale is None:raise ValueError('Unsupported IAEA energy unit: '+unit)
    reference=ATOMIC_MASS.get(projectile)
    if reference is None:reference=_mass_for(projectile,isotope)
    if per_u:return float(value)*scale*reference
    return float(value)*scale*reference/_mass_for(projectile,isotope)


def _density_for_target(target: str, phase: str) -> float:
    key = target.strip()
    if key in COMPOUND_DENSITY:
        return COMPOUND_DENSITY[key]
    if key in ELEMENT_DENSITY:
        rho = ELEMENT_DENSITY[key]
        # Gas-phase elemental tables: still use standard density for linear Se.
        return rho
    return 0.0


@dataclass(frozen=True)
class StoppingMeasurement:
    """One accepted observation, on the reference-mass velocity axis."""
    energy_ev: float
    stopping_ev_a: float
    reported_error_pct: float | None
    reported_error_text: str
    reference: str
    phase: str
    isotope: str
    year: str
    doi: str
    citation: str
    source_kind: str = "provider-unspecified"
    technique: str = ""


@dataclass(frozen=True)
class StoppingExperiment:
    reference: str
    phase: str
    isotope: str
    measurements: tuple[StoppingMeasurement, ...]
    energy_ev: np.ndarray
    stopping_ev_a: np.ndarray


@dataclass
class StoppingSeries:
    projectile: str
    target: str
    energy_ev: np.ndarray
    se_ev_a: np.ndarray
    n_points: int
    sources: tuple[str, ...]
    phase: str = ""
    reference_density_g_cm3: float | None = None
    experiments: tuple[StoppingExperiment, ...] = ()
    support_intervals: tuple[tuple[float, float], ...] | None = None
    source_sha256: str = ""
    scatter_log: np.ndarray | None = None
    evaluation: str = "external/legacy curve"

    def evaluate(self, energy_ev: float) -> float:
        """Legacy scalar interpolation; callers must check covers() for support."""
        e = float(energy_ev)
        if e <= 0:
            return 0.0
        e = min(max(e, self.energy_ev[0]), self.energy_ev[-1])
        return float(np.exp(np.interp(np.log(e), np.log(self.energy_ev), np.log(self.se_ev_a))))

    def covers(self, energies):
        e = np.asarray(energies, dtype=float)
        mask = np.zeros(e.shape, dtype=bool)
        intervals = self.support_intervals
        if intervals is None:
            intervals = ((float(self.energy_ev[0]), float(self.energy_ev[-1])),)
        for lo, hi in intervals:
            mask |= (e >= lo) & (e <= hi)
        return mask

    def provenance(self):
        scatter = self.scatter_log
        return {
            "reference_kind": "provider-compiled observations; experimental provenance not independently verified",
            "target": self.target, "phase": self.phase or "unspecified",
            "source_sha256": self.source_sha256,
            "evaluation": self.evaluation,
            "references": list(self.sources),
            "experiment_count": len(self.experiments),
            "measurement_count": sum(len(x.measurements) for x in self.experiments),
            "support_intervals_ev": [list(x) for x in (self.support_intervals or (
                (float(self.energy_ev[0]), float(self.energy_ev[-1])),))],
            "inter_experiment_log_scatter_median": (
                float(np.median(scatter)) if scatter is not None and len(scatter) else None),
            "scatter_is_confidence_interval": False,
            "reported_error_observations": sum(
                m.reported_error_pct is not None for x in self.experiments for m in x.measurements),
            "source_kinds": sorted({m.source_kind for x in self.experiments for m in x.measurements}),
        }


class StoppingIndex(dict):
    """Legacy pair lookup plus phase-resolved observations and import audit."""
    def __init__(self):
        super().__init__()
        self.phase_series = {}
        self.source_sha256 = ""
        self.source_path = ""
        self.accepted_rows = 0
        self.rejected_rows = {}
        self.source_classification = {}
        self.excluded_model_references = {}
        self.observations_by_phase = {}


def classify_source(row):
    """Quarantine identifiable calculations; absence of a match is not proof of experiment.

    IAEA CSV releases may mix measurements with SRIM, evaluated tables and
    theoretical calculations. Restrict recognition to explicit source labels
    and known reference identifiers, never a mention in an experiment's title.
    The remaining legacy records retain an unverified provenance label.
    """
    label = str(row.get('source_kind') or row.get('source_type') or '').strip().casefold()
    if label in {'known-model','model','theory','theoretical','calculated','calculation','simulation','evaluated'}:
        return 'known-model', 'explicit source type: '+label
    reference = str(row.get('ref_id') or '').strip()
    compact = reference.casefold().replace(' ','')
    prefixes = ('srim','mstar','dpass','espnn','slpa','rttddft','tddft-',
                'melfgos','tilda-v','casp')
    if compact.startswith(prefixes) or compact == 'icru49':
        return 'known-model', 'known calculated/evaluated reference: '+reference
    if label in {'experiment','experimental','measurement','measured'}:
        return 'experiment-labelled', 'provider explicit experimental label; not independently verified'
    return 'provider-unspecified', 'no independently verified source type in legacy schema'


def canonical_phase(value):
    phase = str(value or "").strip().lower()
    mapping = {"s":"solid", "solid":"solid", "g":"gas", "gas":"gas",
               "l":"liquid", "liquid":"liquid", "":"unspecified",
               "unknown":"unspecified", "unspecified":"unspecified"}
    if phase not in mapping:
        raise ValueError("Unknown material phase: "+phase)
    return mapping[phase]


def _combine_experiments(projectile, target, phase, groups, fingerprint):
    experiments = []
    for (_ref, isotope), measurements in sorted(groups.items()):
        # Repeated rows within one experiment do not increase its influence.
        by_energy = {}
        for m in measurements:
            by_energy.setdefault(m.energy_ev, []).append(m.stopping_ev_a)
        e = np.array(sorted(by_energy), dtype=float)
        if len(e) < 2:
            continue  # Isolated points do not define a transport interpolation.
        y = np.array([np.exp(np.median(np.log(by_energy[x]))) for x in e])
        experiments.append(StoppingExperiment(_ref, phase, isotope, tuple(measurements), e, y))
    if not experiments:
        return None
    grid = np.unique(np.concatenate([x.energy_ev for x in experiments]))
    if len(grid) < 4:
        return None
    samples = np.full((len(experiments), len(grid)), np.nan)
    for i, ex in enumerate(experiments):
        supported = (grid >= ex.energy_ev[0]) & (grid <= ex.energy_ev[-1])
        samples[i, supported] = np.interp(np.log(grid[supported]), np.log(ex.energy_ev),
                                         np.log(ex.stopping_ev_a))
    # An equal-experiment log median is a disclosed robust baseline. Reported
    # errors are retained, not treated as independent inverse-variance weights:
    # their systematic/correlation meaning is not known from this CSV alone.
    center = np.nanmedian(samples, axis=0)
    scatter = np.nanmedian(np.abs(samples-center), axis=0)
    intervals = sorted((float(x.energy_ev[0]), float(x.energy_ev[-1])) for x in experiments)
    merged = []
    for lo, hi in intervals:
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    return StoppingSeries(projectile, target, grid, np.exp(center), len(grid),
        tuple(sorted({m.reference for ex in experiments for m in ex.measurements})),
        phase=phase, reference_density_g_cm3=_density_for_target(target, phase) or 1.,
        experiments=tuple(experiments), support_intervals=tuple(merged),
        source_sha256=fingerprint, scatter_log=scatter,
        evaluation="equal-experiment log-median; piecewise log interpolation; no gap extrapolation")


def load_index(csv_path: Path | None = None) -> StoppingIndex:
    """Load observations without mixing phases or selecting the largest result.

    Mass-stopping rows are represented at a documented reference density; at
    runtime they are scaled to the actual material density. Unknown reference
    densities use 1 g/cm3 as an internal unit convention, not a material guess.
    """
    csv_path = Path(csv_path or find_iaea_csv() or "")
    if not csv_path.is_file():
        raise FileNotFoundError("IAEA StoppingPower.csv not found under data/stopping/")
    index = StoppingIndex()
    index.source_path = str(csv_path.resolve())
    index.source_sha256 = hashlib.sha256(csv_path.read_bytes()).hexdigest()
    groups = {}
    with csv_path.open(encoding="utf-8-sig", errors="strict", newline="") as f:
        reader = csv.DictReader(f)
        required = {"projectile_name", "target_name", "energy", "energy_unit"}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError("Unsupported IAEA CSV schema")
        for rownum, row in enumerate(reader, 2):
            source_kind, source_reason = classify_source(row)
            index.source_classification[source_kind] = index.source_classification.get(source_kind,0)+1
            if source_kind == 'known-model':
                key = (row.get('ref_id') or source_reason).strip()
                index.excluded_model_references[key] = index.excluded_model_references.get(key,0)+1
                reason = 'known calculated/evaluated source'
                index.rejected_rows[reason] = index.rejected_rows.get(reason,0)+1
                continue
            try:
                ion = (row.get("projectile_name") or "").strip()
                target = (row.get("target_name") or "").strip()
                if ion not in ATOMIC_MASS or not target:
                    raise ValueError("missing or unsupported identity")
                phase = canonical_phase(row.get("phase"))
                isotope = (row.get("ion_isotope") or "").strip()
                energy = energy_to_ev(row["energy"], row["energy_unit"], ion, isotope)
                # Value and unit must come from the same representation.
                converted = (row.get("stopping_power_converted") or "").strip()
                converted_unit = (row.get("stopping_unit_converted") or "").strip()
                value = converted if converted and converted_unit else row.get("stopping_power", "")
                unit = converted_unit if converted and converted_unit else row.get("stopping_unit", "")
                unit = unit.lower().replace(" ", "")
                value = float(value)
                rho = _density_for_target(target, phase) or 1.
                if unit in ("mev/(mg/cm2)", "mev/(mg/cm^2)"):
                    stopping = value*rho*10.
                elif unit in ("mev/(g/cm2)", "mev/(g/cm^2)", "mevcm2/g", "mevcm^2/g"):
                    stopping = value*rho*.01
                elif unit in ("ev/a", "ev/å", "ev/angstrom"):
                    if not _density_for_target(target, phase):
                        raise ValueError("linear stopping lacks reference density")
                    stopping = value
                else:
                    raise ValueError("unsupported stopping unit")
                if not all(math.isfinite(x) and x > 0 for x in (energy, stopping)):
                    raise ValueError("nonpositive or nonfinite observation")
            except (ValueError, TypeError, KeyError) as exc:
                reason = str(exc)
                index.rejected_rows[reason] = index.rejected_rows.get(reason, 0)+1
                continue
            reference = (row.get("ref_id") or row.get("doi") or
                         row.get("citation_reference") or "").strip()
            # Missing identities are not assumed to be independent experiments.
            reference = reference or "unidentified experiment"
            error_text = (row.get("percentage_error") or "").strip()
            try:
                error_pct = float(error_text)
                if not math.isfinite(error_pct) or error_pct <= 0:
                    error_pct = None
            except ValueError:
                error_pct = None
            measurement = StoppingMeasurement(energy, stopping, error_pct, error_text,
                reference, phase, isotope, (row.get("publication_year") or "").strip(),
                (row.get("doi") or "").strip(), (row.get("citation_reference") or "").strip(),
                source_kind, (row.get('technique') or '').strip())
            groups.setdefault((ion, target, phase), {}).setdefault((reference, isotope), []).append(measurement)
            index.observations_by_phase.setdefault((ion,target,phase),[]).append(measurement)
            index.accepted_rows += 1
    for (ion, target, phase), observations in sorted(groups.items()):
        series = _combine_experiments(ion, target, phase, observations, index.source_sha256)
        if series is not None:
            index.phase_series[ion, target, phase] = series
    # Preserve public pair-key lookups for existing callers. Runtime selection
    # below uses the phase-resolved map and will not borrow gas data for solids.
    for ion, target, phase in sorted(index.phase_series,
            key=lambda key: (key[0], key[1], ["solid","unspecified","liquid","gas"].index(key[2]))):
        index.setdefault((ion, target), index.phase_series[ion, target, phase])
    return index


def build_series(index: dict, projectile: str, target: str, density_g_cm3: float | None = None,
                 *, projectile_mass_u=None, phase="solid") -> StoppingSeries | None:
    requested = canonical_phase(phase)
    if isinstance(index, StoppingIndex):
        series = index.phase_series.get((projectile, target, requested))
        if series is None and requested != "unspecified":
            series = index.phase_series.get((projectile, target, "unspecified"))
    else:
        series = index.get((projectile, target))
        if series is not None and series.phase and canonical_phase(series.phase) not in (requested, "unspecified"):
            series = None
    if series is None:
        return None
    rho0 = series.reference_density_g_cm3 or _density_for_target(target, "") or 1.
    if density_g_cm3 is not None and (not math.isfinite(density_g_cm3) or density_g_cm3 <= 0):
        raise ValueError("Positive finite material density is required")
    scale = 1. if density_g_cm3 is None else density_g_cm3/rho0
    reference = ATOMIC_MASS.get(projectile)
    mass_scale = 1. if projectile_mass_u is None else projectile_mass_u/reference
    if not math.isfinite(mass_scale) or mass_scale <= 0:
        raise ValueError("Positive finite projectile mass is required")
    intervals = series.support_intervals
    if intervals is not None:
        intervals = tuple((lo*mass_scale, hi*mass_scale) for lo, hi in intervals)
    return replace(series, energy_ev=series.energy_ev*mass_scale,
                   se_ev_a=series.se_ev_a*scale, support_intervals=intervals)


def bragg_compound(index: dict, projectile: str, species_fractions: list[tuple[str, float]],
                   densities: list[float], *, number_density_a3: float, projectile_mass_u=None,
                   phase="solid") -> StoppingSeries | None:
    """Elemental per-atom cross sections combined on shared data support."""
    if not math.isfinite(number_density_a3) or number_density_a3 <= 0:
        raise ValueError("Actual compound number density is required")
    if len(densities) != len(species_fractions):
        raise ValueError("Element density list must match composition")
    if not math.isclose(sum(f for _, f in species_fractions), 1., rel_tol=1e-8):
        raise ValueError("Bragg composition must use normalized atomic fractions")
    pieces = []
    for (sym, frac), rho in zip(species_fractions, densities):
        if frac <= 0:
            continue
        ser = build_series(index, projectile, sym, projectile_mass_u=projectile_mass_u, phase=phase)
        if ser is None:
            return None
        mass = ATOMIC_MASS.get(sym)
        if mass is None or not math.isfinite(rho) or rho <= 0:
            return None
        # Imported mass curves may use a unit reference density (unknown element).
        reference_rho = ser.reference_density_g_cm3 or rho
        pure_n = reference_rho*6.02214076e23/mass/1e24
        pieces.append((frac*number_density_a3/pure_n, ser))
    if not pieces:
        return None
    # Intersect all experiment-support intervals, including disjoint domains.
    intervals = [(float(pieces[0][1].energy_ev[0]), float(pieces[0][1].energy_ev[-1]))]
    for _, ser in pieces:
        support = ser.support_intervals or ((float(ser.energy_ev[0]), float(ser.energy_ev[-1])),)
        intervals = [(max(a,c), min(b,d)) for a,b in intervals for c,d in support if max(a,c)<min(b,d)]
    if not intervals:
        return None
    e = np.unique(np.concatenate([np.geomspace(lo,hi,96) for lo,hi in intervals]))
    se = sum(f*np.exp(np.interp(np.log(e), np.log(p.energy_ev), np.log(p.se_ev_a))) for f,p in pieces)
    return StoppingSeries(projectile, "+".join(s for s,f in species_fractions if f>0),
        e, se, len(e), tuple(sorted({ref for _,p in pieces for ref in p.sources})),
        phase=canonical_phase(phase), support_intervals=tuple(intervals),
        source_sha256=getattr(index, "source_sha256", ""), evaluation="elemental Bragg additivity")
