"""Parse NIST PSTAR/ASTAR HTML text tables into Se(E) series."""
from __future__ import annotations

import re
import hashlib
import html
from pathlib import Path

import numpy as np

NIST_DIR = Path(__file__).resolve().parents[1] / "data" / "stopping" / "nist"

# Density used by NIST for linearization (g/cm3) — from STAR material defaults.
# We read STOP(e) in MeV cm^2/g and store mass stopping; linearize at runtime
# with the project's actual density.

_ROW = re.compile(
    r"([0-9.]+E[+-][0-9]+)\s+([0-9.]+E[+-][0-9]+)\s+([0-9.]+E[+-][0-9]+)\s+"
    r"([0-9.]+E[+-][0-9]+)\s+([0-9.]+E[+-][0-9]+)\s+([0-9.]+E[+-][0-9]+)"
)

# Map GSRIM compound/element names to NIST file tags
NAME_TO_TAG = {
    "H": "H", "He": "He", "Be": "Be", "C": "C", "N": "N", "O": "O",
    "Al": "Al", "Si": "Si", "Ar": "Ar", "Ti": "Ti", "Fe": "Fe", "Cu": "Cu",
    "Ge": "Ge", "W": "W", "Pt": "Pt", "Au": "Au", "Pb": "Pb",
    "Al2O3": "Al2O3", "Kapton": "Kapton", "Polyethylene": "Polyethylene",
    "Water": "Water", "SiO2": "SiO2", "Si oxide": "SiO2", "Quartz": "SiO2",
    "Air": "Air", "Nylon": "Nylon",
}

# STAR material identities distinguish gas, liquid and condensed tables.
# Unknown material phases are excluded from automatic selection.
_SOLIDS = {'Be','C','Na','Al','Si','Ti','Fe','Cu','Ge','Mo','Ag','Sn','Gd','W','Pt','Au','Pb','U',
           'Al2O3','Kapton','Polyethylene','Polypropylene','Polystyrene',
           'Teflon','PVC','Mylar','SiO2','CaF2','CsI','LiF','Li2B4O7','Nylon'}
_GASES = {'H','He','N','O','Ne','Ar','Kr','Xe','Air','CO2','Acetylene','Ethylene','Methane','Water_vapor'}

# Check the material printed INSIDE the downloaded table. A plausible filename
# and numeric columns are insufficient (old local compound IDs were mislabeled).
MATERIAL_TITLES = {
    'Na':'SODIUM','Ne':'NEON','Kr':'KRYPTON','Xe':'XENON','U':'URANIUM',
    'Mo':'MOLYBDENUM','Ag':'SILVER','Sn':'TIN','Gd':'GADOLINIUM',
    'H':'HYDROGEN','He':'HELIUM','Be':'BERYLLIUM','C':'CARBON, AMORPHOUS',
    'N':'NITROGEN','O':'OXYGEN','Ar':'ARGON','Al':'ALUMINUM','Si':'SILICON',
    'Ti':'TITANIUM','Fe':'IRON','Cu':'COPPER','Ge':'GERMANIUM','W':'TUNGSTEN',
    'Pt':'PLATINUM','Au':'GOLD','Pb':'LEAD','Al2O3':'ALUMINUM OXIDE',
    'SiO2':'SILICON DIOXIDE','Kapton':'KAPTON POLYIMIDE FILM',
    'Polyethylene':'POLYETHYLENE','Polypropylene':'POLYPROPYLENE',
    'Polystyrene':'POLYSTYRENE','Teflon':'POLYTETRAFLUOROETHYLENE (Teflon)',
    'Mylar':'POLYETHYLENE TEREPHTHALATE (Mylar)',
    'PVC':'POLYVINYL CHLORIDE','Water':'WATER, LIQUID','Water_vapor':'WATER VAPOR',
    'Nylon':'NYLON, TYPE 6 AND TYPE 6/6','CaF2':'CALCIUM FLUORIDE',
    'CsI':'CESIUM IODIDE','LiF':'LITHIUM FLUORIDE','Li2B4O7':'LITHIUM TETRABORATE',
    'CO2':'CARBON DIOXIDE','Air':'AIR (dry, near sea level)',
    'Acetylene':'ACETYLENE','Ethylene':'ETHYLENE','Methane':'METHANE',
    'Ceric_Sulfate':'CERIC SULFATE DOSIMETER SOLUTION',
    'Ferrous_Sulfate':'FERROUS SULFATE DOSIMETER SOLUTION',
    'A-150_Tissue':'A-150 TISSUE-EQUIVALENT PLASTIC','Adipose':'ADIPOSE TISSUE (ICRP)',
    'B-100':'B-100 BONE-EQUIVALENT PLASTIC','Bone_Compact':'BONE, COMPACT (ICRU)',
    'Bone_Cortical':'BONE, CORTICAL (ICRP)','C-552':'C-552 AIR-EQUIVALENT PLASTIC',
    'Cellulose_Nitrate':'CELLULOSE NITRATE','Pyrex':'GLASS, BOROSILICATE (Pyrex, Corning 7740)',
    'M3_Wax':'M3 WAX','MS20':'MS20 TISSUE SUBSTITUTE','Muscle':'MUSCLE, SKELETAL (ICRP)',
}


def inspect_material(path, projectile, tag):
    text=path.read_text(encoding='utf-8',errors='strict')
    pre=re.search(r'<pre[^>]*>(.*?)</pre>',text,re.I|re.S)
    if pre is None:
        raise ValueError('Missing NIST table header')
    lines=[line.strip() for line in html.unescape(re.sub(r'<[^>]+>','\n',pre.group(1))).splitlines() if line.strip()]
    heading={'H':'PROTON STOPPING POWER AND RANGE','He':'ALPHA PARTICLE STOPPING POWER AND RANGE'}[projectile]
    if len(lines)<2 or lines[0]!=heading:
        raise ValueError('Missing or mismatched NIST projectile header')
    expected=MATERIAL_TITLES.get(tag)
    if tag=='C' and lines[1].casefold()=='carbon (amorphous, density 2.0 g/cm3)':
        return lines[1]
    if expected is None or lines[1].casefold()!=expected.casefold():
        raise ValueError(f'NIST material mismatch: filename={tag}, body={lines[1]}')
    return lines[1]


def material_phase(name):
    tag = NAME_TO_TAG.get(name,name)
    if tag in _SOLIDS:
        return 'solid'
    if tag in _GASES:
        return 'gas'
    if tag in {'Water','Ceric_Sulfate','Ferrous_Sulfate'}:
        return 'liquid'
    return None


def _parse_file(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace")
    # Unescape common entities if any
    rows = []
    for m in _ROW.finditer(text):
        t, se, sn, st, rc, rp = (float(x) for x in m.groups())
        if t > 0 and se > 0:
            rows.append((t * 1.0e6, se))  # eV , MeV cm2/g
    if len(rows) < 5:
        return None
    rows.sort()
    e = np.array([r[0] for r in rows], dtype=float)
    sm = np.array([r[1] for r in rows], dtype=float)
    # dedupe
    keep = np.ones(len(e), dtype=bool)
    for i in range(1, len(e)):
        if e[i] <= e[i - 1] * (1 + 1e-12):
            keep[i] = False
    return e[keep], sm[keep]


class NistIndex(dict):
    def __init__(self):
        super().__init__()
        self.sources = {}
        self.rejected_files = {}


def load_nist_index() -> dict:
    """Return {(projectile, target_tag): (E_eV, S_mass_MeV_cm2_g)}"""
    index = NistIndex()
    if not NIST_DIR.is_dir():
        return index
    for path in NIST_DIR.glob("PSTAR_*.html"):
        parts = path.stem.split("_", 2)
        if len(parts) < 3:
            continue
        tag = parts[-1]
        try:
            title=inspect_material(path,'H',tag)
        except ValueError as exc:
            index.rejected_files[path.name]=str(exc)
            continue
        parsed = _parse_file(path)
        if parsed:
            index[("H", tag)] = parsed
            index.sources['H',tag]={'source_file':str(path),'verified_material_title':title,
                                  'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    for path in NIST_DIR.glob("ASTAR_*.html"):
        parts = path.stem.split("_", 2)
        if len(parts) < 3:
            continue
        tag = parts[-1]
        try:
            title=inspect_material(path,'He',tag)
        except ValueError as exc:
            index.rejected_files[path.name]=str(exc)
            continue
        parsed = _parse_file(path)
        if parsed:
            index[("He", tag)] = parsed
            index.sources['He',tag]={'source_file':str(path),'verified_material_title':title,
                                   'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    return index


def mass_stopping_to_linear(s_mass, density_g_cm3):
    """MeV cm2/g -> eV/angstrom."""
    return s_mass * density_g_cm3 * 0.01


def get_se_series(projectile: str, target_name: str, density_g_cm3: float, index=None, *, projectile_mass_u=None):
    """Return (E_eV, Se_eV_A) or None."""
    if index is None:
        index = load_nist_index()
    tag = NAME_TO_TAG.get(target_name, target_name)
    key = (projectile, tag)
    if key not in index:
        # try alias
        return None
    e, sm = index[key]
    if projectile_mass_u is not None:
        # STAR curves refer to protons and alpha particles, respectively.
        reference={'H':1.007276466621,'He':4.001506179127}[projectile]
        e=e*(projectile_mass_u/reference)
    se = mass_stopping_to_linear(sm, density_g_cm3)
    return e, se


def load_projected_range_tables():
    """Read agency-model projected and CSDA ranges as distinct quantities.

    These are evaluated transport-theory references, not independent range
    measurements. Keep the source file fingerprint alongside every reference.
    """
    result = {}
    for prefix, projectile in [('PSTAR','H'),('ASTAR','He')]:
        for path in NIST_DIR.glob(prefix+'_*.html'):
            parts = path.stem.split('_',2)
            if len(parts)!=3:
                continue
            try:
                inspect_material(path,projectile,parts[2])
            except ValueError:
                continue
            rows = []
            for match in _ROW.finditer(path.read_text(encoding='utf-8',errors='strict')):
                values = tuple(float(x) for x in match.groups())
                if all(np.isfinite(values)) and all(x>0 for x in values):
                    rows.append((values[0]*1e6,values[4],values[5]))
            if len(rows)<5:
                continue
            unique={e:(rc,rp) for e,rc,rp in rows}
            e=np.array(sorted(unique))
            result[projectile,parts[2]]={
                'energy_ev':e,
                'csda_g_cm2':np.array([unique[x][0] for x in e]),
                'projected_g_cm2':np.array([unique[x][1] for x in e]),
                'source_file':str(path),
                'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            }
    return result
