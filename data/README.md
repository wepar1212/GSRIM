# Optional stopping data (not bundled)

Revision 11 uses the same importer for the NLH RMS columns in
`physics-r10/nlh-quality.npy`. Re-run it if the two earlier arrays are
present but the quality file is missing. The electronic model
`solid-adaptive` loads DPASS and verifies `gsrim/adaptive_solid.npz`.
The independent `adaptive` scattering option requires both NLH arrays.
See the [R11 report](../docs/PRECISION_R11_2026-12-21.md) for domains and checks.

Revision 10 introduces optional DPASS 21.06 and NLH data in `data/physics-r10/`.
This workspace has the verified tables. To populate a fresh checkout, install
PyMuPDF in the development environment and run the importer below from the project root.

```powershell
.\.venv\Scripts\python.exe -B build/import_physics_tables.py results/precision-r10-20261221/raw --fetch
```

Omit `--fetch` to reuse the archived PDF and libdedx files. The importer
parses numeric values, verifies hashes and retains the libdedx MIT license.
The runtime applies the published Na–O correction after verifying the March
supplement. The calibrated DPASS mode also uses `gsrim/dpass_residual.npz`.
External tables, local acquisition records and experimental PDFs are outside
the tracked source. See [data sources and validation](../docs/PRECISION_R10_2026-12-21.md)
for limits, experimental references and reproduction.

Revision 9 adds an opt-in solid stopping model in `gsrim/solid_residual.npz`.
The fit uses the original frozen IAEA CSV. See the [precision report](../docs/PRECISION_2026-12-21.md)
for coverage, validation and limitations. Record the active table hashes when comparing runs.
To stage missing STAR elemental tables in a separate directory, run
`python build/fetch_nist_stopping.py --missing-elements --output results/star-check/tables --manifest results/star-check/manifest.json`.
Check the rejected entries and body titles before installing accepted HTML files.
The local December 2026 installation added 32 tables. The proton sodium response failed validation.

The source repository does not redistribute downloaded datasets or caches.
Public accessibility does not imply that GSRIM can relicense them under MIT.

- IAEA stopping database: https://www-nds.iaea.org/stopping/
  Obtain the bulk tuples CSV from the provider and place StoppingPower.csv at
  data/stopping/extracted/StoppingPower.csv. The existing parser expects the
  provider's CSV schema; upstream schema changes may require updates.
- NIST PSTAR/ASTAR: https://physics.nist.gov/PhysRefData/Star/Text/
  The loader accepts numeric HTML tables under data/stopping/nist/, named
  PSTAR_<material-id>_<symbol>.html or ASTAR_<material-id>_<symbol>.html
  (for example PSTAR_014_Si.html). A form page or error page is not a table.
  The loader verifies the projectile and material printed inside each table.
  A filename alone is not proof of identity. Legacy mislabeled files are
  retained locally but rejected; see `nist_index().rejected_files`.

Use `build/fetch_nist_stopping.py --materials SiO2 Water --manifest <path>`
to resolve material IDs from the live official options, validate downloaded
table headers and record hashes. Do not reuse IDs guessed from another table.

IAEA imports retain phase, reference, isotope, reported error and observations.
Experiments are combined with an equal-experiment log median, rather than the
maximum of duplicate energies. This is a transparent baseline, not a validated
evaluation. Unsupported units and invalid observations are counted and rejected.
Different phases are selected separately; unspecified phase is disclosed.

Direct material data are preferred over elemental Bragg addition. Selection
also checks actual stoichiometry. Each layer may specify `phase` (`solid`,
`gas`, `liquid`; default `solid`) and an optional composition-matching
`stopping_target` identity in project JSON. These fields select electronic
data; they do not create lattice geometry or crystal channeling.

Outputs and checkpoints record `stopping_provenance` and `stopping_signature`.
Resume is rejected if a completed history would be mixed with changed tables.
Energy regions without compatible data, including interior gaps, use the
reported analytic fallback. Grid-node coverage is not a percentage of energy
loss or a confidence level. See [pipeline details](../docs/STOPPING_DATA.md).

Check provider terms before downloading, using or redistributing data. Keep
the source URL, retrieval date and original file hash with research results.

Without suitable tables, the default table mode falls back to analytic BV
stopping; LS is also selectable. Results are NOT guaranteed to match a local
installation with datasets. Inspect reported stopping_sources and warnings.
Data-dependent tests skip when their required files are absent.

Revision 6 also rejects explicitly identified simulation/evaluated rows found in newer provider exports. Unlabelled legacy observations remain provider-unspecified, not verified experiments. The current production snapshot stays frozen; newer mixed exports used for validation are kept separately. See [holdout validation](../docs/STOPPING_VALIDATION.md) and [out-of-library benchmark](../docs/BENCHMARK_EVIDENCE_2026-11-01.md) for source labels and experimental inversion dependencies.

User-supplied `stopping/extracted/SRIM_Experimental_Stopping_Powers/` contains 460 GIF plots plus help/archive files. It is a visual SRIMPICS reference, not an input CSV; no plot data are automatically loaded. All 460 plots match the local SRIM installation. Some have no experimental points; multi-ion/target panels may be theory-normalized. See the dated audit in [stopping-data documentation](../docs/STOPPING_DATA.md) before digitizing or claiming new independent measurements. The frozen production CSV and 0.4 reserve remain unchanged.
