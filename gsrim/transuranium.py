"""Reference isotopes for editable Np..Og inputs. No standard atomic weights assumed.

NIST Atomic Weights and Isotopic Compositions, "most common isotopes" table,
https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=&ascii=ascii&isotype=some
A # in the source marks an extrapolated mass. E.g. Og-294 is not a bulk material.
"""

# Z, symbol, A, neutral atomic mass in u, extrapolated mass flag
ISOTOPES = (
    (93, 'Np', 237, 237.0481736, False),
    (94, 'Pu', 244, 244.0642053, False),
    (95, 'Am', 243, 243.0613813, False),
    (96, 'Cm', 247, 247.0703541, False),
    (97, 'Bk', 247, 247.0703073, False),
    (98, 'Cf', 251, 251.0795886, False),
    (99, 'Es', 252, 252.082980, False),
    (100, 'Fm', 257, 257.0951061, False),
    (101, 'Md', 258, 258.0984315, False),
    (102, 'No', 259, 259.10103, True),
    (103, 'Lr', 262, 262.10961, True),
    (104, 'Rf', 267, 267.12179, True),
    (105, 'Db', 268, 268.12567, True),
    (106, 'Sg', 271, 271.13393, True),
    (107, 'Bh', 272, 272.13826, True),
    (108, 'Hs', 270, 270.13429, True),
    (109, 'Mt', 276, 276.15159, True),
    (110, 'Ds', 281, 281.16451, True),
    (111, 'Rg', 280, 280.16514, True),
    (112, 'Cn', 285, 285.17712, True),
    (113, 'Nh', 284, 284.17873, True),
    (114, 'Fl', 289, 289.19042, True),
    (115, 'Mc', 288, 288.19274, True),
    (116, 'Lv', 293, 293.20449, True),
    (117, 'Ts', 292, 292.20746, True),
    (118, 'Og', 294, 294.21392, True),
)


def additional_elements():
    return {sym: dict(z=z, mass_u=m, isotope=a, mass_extrapolated=estimated,
                      mass_source='NIST isotopic compositions', displacement_ev=25.,
                      lattice_ev=3., surface_ev=2., sources={
                          'displacement_ev': 'fallback-displacement',
                          'lattice_ev': 'lattice-assumption',
                          'surface_ev': 'fallback-surface'})
            for z, sym, a, m, estimated in ISOTOPES}
