# GSRIM and SRIM: shared framework, not equivalent implementations

GSRIM independently implements Monte Carlo binary-collision transport.
It does not launch TRIM or distribute SRIM binaries or stopping tables.

Shared concepts include screened scattering, electronic stopping, cascades
and amorphous layers. Collision sampling, numerical methods, data and
outputs are not guaranteed identical.

One CUDA thread computes an incident history and its cascade. Scattering
tables and electronic path primitives reduce per-event work. No current
speedup factor against SRIM has been established under matched conditions.

Electronic stopping uses LS/BV or optional NIST/IAEA data; compounds may use
Bragg addition. The full SRIM stopping and compound correction system is
not reproduced. Without external data the default mode uses analytic fallback.
Revision 5 checks NIST table-body material identity, separates IAEA phases
and experiment references, prefers matching direct compound tables and
records data provenance/fingerprints. These changes establish data handling
and reproducibility; they do not establish general predictive equivalence.

Recoil stacks have 128 entries in the current kernel. Displacement creation
events are not surviving vacancies. KP/NRT and damage-energy estimates are
disabled. Surface barriers are approximate. Replacement bookkeeping,
annealing and dynamic composition are absent.

Standard TRIM also models amorphous targets: lack of explicit crystal
channeling is not unique to GSRIM.

Report code revision, seed, stopping sources, mode, impact_scale, cutoff,
bins, histories and convergence evidence. Engineering tests alone do not
establish predictive accuracy or SRIM equivalence.

Revision 6 (0.3.0) adds analytic power-law segment integration, model-source rejection, publication-group holdout and an out-of-library stopping benchmark. It records case-specific evidence and remaining weak domains; it does not establish general SRIM or experimental equivalence. All chart modes now share publication-oriented raster/vector export; visual quality does not change simulation data. See [release evidence](RELEASE_0_3_2026-11-01.md).

Revision 7 (0.4.0) adds an explicit experimental quality-aware policy, a once-scored 47-value reserve and six matched native depth-distribution comparisons. Default auto remains unchanged. Small mean-range differences can coexist with substantial distribution differences; the reserve does not cover policy overrides. See [0.4 evidence](RELEASE_0_4_2026-11-01.md); general accuracy improvement remains unestablished.
