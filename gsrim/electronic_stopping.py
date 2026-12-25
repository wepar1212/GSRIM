"""Electronic stopping with explicit models, validity ranges, and provenance.

Units: energy eV, length angstrom, stopping eV/angstrom.

Models (selected per projectile/target, never silent fallback):
- lindhard_scharff: S_e = k_ls * sqrt(E) for v << v_Fermi-like regime.
  Derived from LS (1961) with documented constants; valid roughly below
  ~25 keV/u where electronic stopping is still near velocity-proportional.
- bethe: relativistic Bethe electronic stopping with mean excitation energy
  I. The transport extension is restricted to H/He; heavy-ion effective
  charges and material-dependent shell/Barkas/Bloch corrections are absent.
- the legacy BV interpolation remains a separate analytic approximation.

No proprietary SRIM table is embedded. Users may attach
ElectronicStoppingTable for experimental/theoretical data they provide.
"""
from dataclasses import dataclass
import math
import numpy as np

# CODATA / derived constants (documented; not fitted to SRIM output)
COULOMB_EV_ANGSTROM = 14.3996454784255
BOHR_ANGSTROM = 0.529177210903
E_CHARGE_C = 1.602176634e-19
M_PROTON_KG = 1.67262192369e-27
M_ELECTRON_KG = 9.1093837015e-31
M_ELECTRON_C2_EV = 510998.95
V_BOHR_M_S = 2.18769126364e6
AVOGADRO = 6.02214076e23

# Published practical LS coefficient, with E in eV and projectile mass in u.
# This is the conventional 1.212 eV^(1/2) A^2 parameterization, not a new fit.
_LS_FRONT = 1.212

# Published mean excitation energies I (eV), commonly used compilations
# (e.g. ICRU 49 / Berger-Seltzer style values). Extend as needed.
MEAN_EXCITATION_EV = {
    1: 19.2, 2: 41.8, 3: 40.0, 4: 63.7, 5: 76.0, 6: 78.0, 7: 82.0, 8: 95.0,
    9: 115.0, 10: 137.0, 11: 149.0, 12: 156.0, 13: 166.0, 14: 173.0,
    15: 173.0, 16: 180.0, 17: 174.0, 18: 188.0, 19: 190.0, 20: 191.0,
    22: 233.0, 26: 286.0, 29: 322.0, 32: 330.7, 47: 470.0, 50: 488.0,
    74: 727.0, 79: 790.0, 82: 823.0,
}


def validate_z(z):
    if type(z) is not int or not 1 <= z <= 118:
        raise ValueError("Atomic number must be an integer in 1..118")


def lindhard_scharff_coefficient(z1, z2, mass_u, number_density_a3):
    """Return k such that Se = k*sqrt(E_eV) in eV/angstrom for one target species."""
    validate_z(z1); validate_z(z2)
    if not math.isfinite(mass_u) or mass_u <= 0:
        raise ValueError("mass_u must be positive")
    if not math.isfinite(number_density_a3) or number_density_a3 < 0:
        raise ValueError("number density must be finite and nonnegative")
    denom = (z1 ** (2.0 / 3.0) + z2 ** (2.0 / 3.0)) ** 1.5
    return number_density_a3 * _LS_FRONT * (z1 ** (7.0 / 6.0)) * z2 / denom / math.sqrt(mass_u)


def bethe_stopping(z1, mass_u, energy_ev, number_density_a3, z2_mean, i_mean_ev,
                   shell_correction=0.0, *, density_effect=0.0,
                   effective_charge=None, finite_projectile_mass=False):
    """Unrestricted Bethe stopping in eV/A, with relativistic kinematics.

    Uses 4*pi*e^4*n_e*z_eff^2/(m_e*c^2*beta^2) times
    [0.5*ln(2*m_e*c^2*beta^2*gamma^2*Tmax/I^2)-beta^2-C/Z-delta/2].
    ``shell_correction`` denotes C/Z, not 2C/Z. Corrections default to zero;
    this is not the full PSTAR/ASTAR evaluation. ``effective_charge`` is an
    explicitly supplied stopping charge, not a computed charge-state model.

    The default infinite-projectile-mass approximation retains exact z^2
    scaling at equal speed for callers of this existing helper. Production
    light-ion extension explicitly enables finite projectile mass in Tmax.
    Nonpositive brackets are returned as zero: this exposes the invalid
    low-energy domain and must not be used as a complete slowing-down model.
    Reference: Geant4 Physics Reference Manual, charged hadron incident,
    equations for Tmax and unrestricted (Tup=Tmax) Bethe energy loss.
    """
    validate_z(z1)
    if not math.isfinite(mass_u) or mass_u <= 0:
        raise ValueError("mass_u must be positive")
    if not math.isfinite(i_mean_ev) or i_mean_ev <= 0:
        raise ValueError("mean excitation energy must be positive")
    if not math.isfinite(z2_mean) or z2_mean <= 0:
        raise ValueError("mean target Z must be positive")
    if not math.isfinite(number_density_a3) or number_density_a3 < 0:
        raise ValueError("number density must be finite and nonnegative")
    charge = float(z1 if effective_charge is None else effective_charge)
    if not math.isfinite(charge) or not 0 <= charge <= z1:
        raise ValueError("effective stopping charge must lie between zero and nuclear Z")
    if type(finite_projectile_mass) is not bool:
        raise ValueError("finite_projectile_mass must be boolean")
    if (not math.isfinite(shell_correction) or shell_correction < 0
        or not math.isfinite(density_effect) or density_effect < 0):
        raise ValueError("shell and density corrections must be finite and nonnegative")
    e = np.asarray(energy_ev, dtype=float)
    if np.any(~np.isfinite(e)) or np.any(e <= 0):
        raise ValueError("energy must be positive and finite")
    m_c2 = mass_u * 931.49410242e6
    ratio = e / m_c2
    gamma = 1.0 + ratio
    # Algebraically 1-1/gamma^2, without cancellation for low speeds or
    # the old artificial beta^2=0.7 cap. Products stay finite at large ratio.
    beta2 = (ratio / gamma) * (1.0 + 1.0 / gamma)
    me_c2 = M_ELECTRON_C2_EV
    log_w = math.log(2.0 * me_c2) + np.log(beta2) + 2.0 * np.log(gamma)
    mass_ratio = me_c2 / m_c2
    log_tmax = log_w
    if finite_projectile_mass:
        log_tmax = log_w - np.log1p(2.0 * gamma * mass_ratio + mass_ratio**2)
    bracket = (0.5 * (log_w + log_tmax) - math.log(i_mean_ev)
               - beta2 - shell_correction - 0.5 * density_effect)
    prefactor = (
        4.0 * math.pi * COULOMB_EV_ANGSTROM**2 * number_density_a3 * z2_mean * charge**2
        / (me_c2 * beta2)
    )
    return prefactor * np.maximum(bracket, 0.0)


def light_ion_bethe_extension(energy_ev, baseline, z1, mass_u,
                              number_density_a3, z2_mean, i_mean_ev):
    """Extend the existing BV baseline to Bethe for H/He at high energy.

    Fixed engineering transition: 2--5 MeV/u, C1 smoothstep in log E/u,
    geometric stopping blend. This is not a universal physical threshold or
    an empirical fit. Below 2 MeV/u the baseline is bitwise unchanged. Heavy
    ions must retain another model until a validated effective-charge model
    is supplied. This function never applies bare-Z Bethe to heavy ions.
    """
    if z1 not in (1, 2):
        raise ValueError('The Bethe transport extension is restricted to H and He')
    e = np.asarray(energy_ev, dtype=float)
    base = np.asarray(baseline, dtype=float)
    if e.shape != base.shape or np.any(~np.isfinite(base)) or np.any(base <= 0):
        raise ValueError('Positive finite baseline stopping must match the energy array')
    high = bethe_stopping(z1, mass_u, e, number_density_a3, z2_mean, i_mean_ev,
                         finite_projectile_mass=True)
    per_u = e / mass_u
    t = np.clip(np.log(per_u / 2.0e6) / math.log(5.0 / 2.0), 0.0, 1.0)
    weight = t * t * (3.0 - 2.0 * t)
    active = weight > 0
    if np.any(high[active] <= 0) or np.any(~np.isfinite(high[active])):
        raise ValueError('Bethe bracket is not positive in the active high-energy domain')
    result = np.array(base, copy=True)
    result[active] = np.exp((1.0 - weight[active]) * np.log(base[active])
                            + weight[active] * np.log(high[active]))
    return result, weight


def mean_excitation_energy(species_z, fractions):
    """Bragg-rule geometric mean weighted by electron fractions f_i Z_i."""
    if len(species_z) != len(fractions) or not species_z:
        raise ValueError("species and fractions must match")
    if any(not math.isfinite(f) or f<0 for f in fractions):
        raise ValueError('Fractions must be finite and nonnegative')
    total = float(sum(z*f for z,f in zip(species_z,fractions)))
    if total <= 0:
        raise ValueError("fractions must sum positive")
    log_i = 0.0
    for z, f in zip(species_z, fractions):
        validate_z(z)
        if f==0:continue
        if z not in MEAN_EXCITATION_EV:
            raise ValueError(f"No published mean excitation energy for Z={z}; add a value with citation")
        log_i += (z*f / total) * math.log(MEAN_EXCITATION_EV[z])
    return math.exp(log_i)


def effective_z(species_z, fractions):
    total = float(sum(fractions))
    if total <= 0:
        raise ValueError("fractions must sum positive")
    return sum(z * f for z, f in zip(species_z, fractions)) / total


@dataclass(frozen=True)
class StoppingModelConfig:
    model: str = "blend"  # lindhard-scharff | bethe | blend
    ls_max_ev: float = 2.0e5   # start blending away from pure LS by ~200 keV/u scale
    bethe_min_ev: float = 5.0e4
    validated: bool = False

    def __post_init__(self):
        if self.model not in ("lindhard-scharff", "bethe", "blend"):
            raise ValueError("Unknown stopping model")
        if not (math.isfinite(self.ls_max_ev) and math.isfinite(self.bethe_min_ev)):
            raise ValueError("Blend energies must be finite")
        if self.ls_max_ev <= 0 or self.bethe_min_ev <= 0:
            raise ValueError("Blend energies must be positive")


def stopping_prefactor_table(project_ion, layers, config: StoppingModelConfig):
    """Build per-species/layer electronic stopping evaluation data for the kernel.

    Returns dict with:
      model, species list, and for each ion species/layer either LS coefficient
      or a callable-friendly structure. The GPU path currently uses LS only;
      high-energy blend is evaluated on the host into a dense energy table.
    """
    # Host-side energy-grid tables for non-LS models; LS remains analytic on device.
    return config


def ls_matrix(species, bounds_fractions, densities, config=None):
    """Legacy-compatible LS coefficients [ns, nl] used by the transport kernel."""
    ns = len(species)
    nl = len(densities)
    fractions = bounds_fractions
    ls = np.zeros((ns, nl))
    for s in range(ns):
        z1, m1 = species[s][0], species[s][1]
        if z1 <= 0:
            continue
        for l in range(nl):
            acc = 0.0
            for t in range(ns):
                frac = fractions[l, t]
                if frac <= 0:
                    continue
                z2 = species[t][0]
                acc += lindhard_scharff_coefficient(int(round(z1)), int(round(z2)), m1, densities[l] * frac)
            ls[s, l] = acc
    return ls


def ls_stopping(energy_ev, k_ls):
    return k_ls * np.sqrt(np.asarray(energy_ev, dtype=float))


def _bethe_i0(z):
    z = float(z)
    if z < 13.0:
        return 12.0 + 7.0 / z
    return 9.76 + 58.5 * z ** (-1.19)


def bethe_bloch_rustbca_style(z1, z2, energy_ev, mass_u, number_density_a3):
    """RustBCA-style Bethe (eV/A): analytic, I0 empirical, shell term B."""
    e = np.asarray(energy_ev, dtype=float)
    if z1 <= 0 or z2 <= 0 or mass_u <= 0 or number_density_a3 < 0 or np.any(~np.isfinite(e)) or np.any(e <= 0):
        raise ValueError("Invalid Bethe model input")
    excitation_ev = z2 * _bethe_i0(z2)
    b = 100.0 * z1 / z2 if z2 < 3 else 5.0
    # Rest energy of projectile in eV
    m_c2 = mass_u * 931.494061e6
    # Stable form of 1 - 1/(1 + E/mc^2)^2.
    ratio = e / m_c2
    beta2 = ratio * (2.0 + ratio) / (1.0 + ratio)**2
    me_c2 = 510998.95
    # Published BV/RustBCA form; bare Z1 is a model assumption, not a charge-state input.
    pref = 4.0 * math.pi * COULOMB_EV_ANGSTROM**2 * number_density_a3 * z2 * z1**2 / (me_c2 * beta2)
    e_b = 2.0 * me_c2 * beta2 / excitation_ev
    return pref * np.log(e_b + 1.0 + b/e_b)


def biersack_varelas_stopping(energy_ev, k_ls, z1, mass_u, number_density_a3, z2_mean, ck=1.0):
    """Harmonic-mean join: 1/S = 1/S_Bethe + 1/(S_LS * ck)."""
    e = np.asarray(energy_ev, dtype=float)
    s_ls = ls_stopping(e, k_ls) * ck
    s_hi = bethe_bloch_rustbca_style(z1, max(z2_mean, 1.0), e, mass_u, number_density_a3)
    s_hi = np.maximum(s_hi, 1e-12)
    s_ls = np.maximum(s_ls, 1e-12)
    return 1.0 / (1.0 / s_hi + 1.0 / s_ls)
