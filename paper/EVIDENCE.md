# Claim-by-claim evidence

All repository links below pin the reviewed commit
`8e7f631d8f441779c41ca78aa59a046ca2de6b8b`.

| Claim or method | Authoritative evidence |
|---|---|
| Current synthesis and distinctions between benchmarks | [Final synthesis](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/Final-Synthesis.md) and [course evidence index](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/Course-Report-Evidence.md) |
| Replayed areas, material, coverage and signed panel margins | `data/endpoint-results.csv`; original [results.csv](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/outputs/consolidated_replay/results.csv) |
| 45%/50% 4×4 reversal and 4×6 50% endpoints | `data/coverage-results.csv`; [matched transfer](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/RFFQM-Layout-Transfer.md), [alternate feasibility](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/RFFQM-Alternate-Feasibility.md) |
| Refined stopping boxes and epsilon thresholds | `data/stopping-results.csv`; [local control](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/RFFQM-Local-Stop-Control.md), [final stop audit](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/RFFQM-Final-Stop-Audit.md) |
| Distinct designs, aliases, provenance and effort accounting | `data/design-registry.json`; [verification report](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/outputs/consolidated_replay/verification_report.md) |
| Uniform/one-angle stronger baseline and 66 starts | [Final baseline audit](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/Final-Baseline-Audit.md) |
| G/H freedom, active geometry and independent G recovery | [Boundary angles](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/RFFQM-Boundary-Angles.md) |
| Later general boundary winner and recovery limitation | [Precision follow-up](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/RFFQM-Boundary-Followup.md) |
| Random-search comparison and historical acceptance protocol | [Matched-budget benchmark](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/Matched-Budget-Benchmark.md) |
| Five-cap/five-start sweep | [Material-budget sweep](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/Material-Budget-Sweep.md) |
| Local material prices and held-out requirement changes | [Constraint sensitivity](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/Constraint-Sensitivity-Study.md) |
| Archived 213 tests, 181 comparisons, zero unexplained differences | `data/archived-validation.json`; [validation record](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/Consolidation-Validation.json) |
| Contact definitions and tolerances | [Collision protocol](https://github.com/alexchen528/optimization_project_origami/blob/8e7f631d8f441779c41ca78aa59a046ca2de6b8b/docs/Sampled-Collision-Screen.md), shared collision code, and precision follow-up |

The bundled registry retains each original source commit, archive SHA-256, and
exact selector, including cases in which one shape has more than one role.
This report's fresh illustration reconstruction uses only the supplied uniform,
one-angle and G CSV parameter vectors; it is not a fresh full verification replay.

Literature entries were checked against the primary paper pages, author project
page, supplied SIGGRAPH PDF, and official SciPy documentation. The Dang paper's
journal year is 2022 (the preprint revision and DOI contain 2021).
