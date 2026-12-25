"""Match stopping-table materials by composition, never by display name alone."""
from __future__ import annotations

import math
import re

# Only unambiguous chemical identities. Polymorphs and phases are not aliases.
FORMULA_ALIASES = {'Carbon':'C', 'Water':'H2O', 'Water_vapor':'H2O', 'water':'H2O', 'Polyethylene':'CH2',
                   'Polypropylene':'CH2', 'Polystyrene':'C8H8', 'Teflon':'CF2',
                   'Mylar':'C10H8O4', 'Kapton':'C22H10N2O5', 'PVC':'C2H3Cl'}
_TOKEN = re.compile(r'([A-Z][a-z]?)(\d+(?:\.\d+)?)?')
# Detector-gas trade names are not chemical formulas. In particular P10 is
# an Ar/methane mixture, not ten phosphorus atoms. Require a separately
# verified material identity before admitting such observations automatically.
NON_FORMULA_LABELS = {'p10'}


def formula_fractions(name):
    """Parse simple formulas; unsupported names/parentheses fail closed."""
    if not isinstance(name,str) or name.casefold() in NON_FORMULA_LABELS:
        return None
    formula = FORMULA_ALIASES.get(name, name)
    parts = list(_TOKEN.finditer(formula))
    if not parts or ''.join(m.group(0) for m in parts) != formula:
        return None
    counts = {}
    for m in parts:
        counts[m.group(1)] = counts.get(m.group(1), 0.) + float(m.group(2) or 1)
    total = sum(counts.values())
    if not math.isfinite(total) or total <= 0:
        return None
    return {s:n/total for s,n in counts.items() if n > 0}


def composition_matches(name, species):
    expected = formula_fractions(name)
    actual = {s[0]:s[3] for s in species if s[3] > 0}
    return (expected is not None and expected.keys() == actual.keys()
            and all(math.isclose(expected[s], actual[s], rel_tol=1e-7, abs_tol=1e-10)
                    for s in expected))


def matching_materials(species, names, preferred=None):
    """Explicit matching identity first, then generic formulas in stable order.

    Chemically equivalent polymers are not automatically substituted for one
    another. A display label may select a named material only if it also matches
    the actual composition.
    """
    available = set(names)
    result = []
    if preferred in available and composition_matches(preferred, species):
        result.append(preferred)
    for name in sorted(available):
        fractions=formula_fractions(name)
        # Pure-element composition cannot identify molecular/cluster material
        # structure (C60, P4, etc.). Such names need an explicit matching choice.
        counted_element=(fractions is not None and len(fractions)==1 and name not in fractions)
        if (not counted_element and name not in FORMULA_ALIASES
                and composition_matches(name, species) and name not in result):
            result.append(name)
    # Water's standard table name differs from its chemical formula.
    for name in ('Water','Water_vapor'):
        if name in available and composition_matches(name, species) and name not in result:
            result.append(name)
    return result
