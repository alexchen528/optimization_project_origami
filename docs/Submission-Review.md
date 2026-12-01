# Submission review

The cleanup started at `ae1bc8821480da68a80178f126e681bc8fd56a1c` on
`main`, with a clean index and working tree. The changes are left in the
working tree for review. [Project entry point](../README.md)

## Reproduction dependencies

The core runs from the checkout. Tests exercise the adapter, solver, exporters,
verification, and study loaders. They also verify the vendored engine's checksums.
Here are the historical files that act as inputs as well as evidence. Paths in
the table are relative to `outputs/`.

| Commands or studies | Retained inputs |
|---|---|
| One-angle baseline and standalone collision diagnostic | `uniform_miura/report.json`, plus `nonuniform_miura/report.json` for the collision diagnostic |
| Matched-budget benchmark and material-budget sweep | `uniform_miura/report.json`. The benchmark records the nonuniform and collision reports as provenance. The material sweep also reads `benchmark/report.json`. |
| Deployment-window study | `material_budget_sweep/report.json` |
| Layout verification and width/material study | `layout_sweep/{report.json,summary.csv}` for layout verification, then `layout_verification/summary.csv` for width/material |
| Deployed coverage and compactness/coverage | `width_material_study/{report.json,compact_recovery.csv}`, plus `deployed_coverage_study/report.json` for compactness/coverage |
| Layout/coverage | `layout_sweep/summary.csv`, `layout_verification/summary.csv`, `compactness_coverage_study/report.json` |
| Material threshold, near-closure replays, and enclosure redesign | `layout_coverage_study/report.json`. The replays and enclosure redesign also read `layout_coverage_study/summary.csv`. |
| Constraint sensitivity and folding animation | `material_threshold_study/report.json` |
| Crease control | `layout_coverage_study/{report.json,summary.csv}` and `enclosure_redesign_study/verification.json` |
| Final baseline audit | The `report.json` files from `benchmark`, `material_budget_sweep`, `deployment_window_study`, `layout_sweep`, and `layout_verification` |

All retained outputs are byte-identical to the starting commit. The four main
studies keep their full-precision results, verification records, figures where
produced, and reproduction commands. The cleanup removed 29 tracked files
(about 6.54 MiB), plus the local Python, pytest, and Matplotlib caches.

- The course handout, original proposal PDF, and superseded scoped plan were
  removed. The [uniform baseline](Uniform-Miura-Baseline.md) now records the
  early engine preflight and the objective clarification.
- The standalone demo exports and the two initial optimizers' generated
  coordinate archives, figures, and callback CSVs were removed. The demo and
  optimization commands regenerate them. The optimization JSON reports keep
  the exact reported parameters and callback histories.
- Duplicate trace, start, and seed CSVs were removed from the benchmark,
  material sweep, deployment-window, layout sweep, and layout verification
  outputs. The corresponding JSON files retain their records. Both original
  near-closure studies also regenerate their large activation and per-crease
  CSVs. Their summaries, figures, and diagnostics remain available.
- Two tracked Finder metadata files were removed. The existing ignore rules
  cover Finder and cache files.

The code cleanup removes unused imports and an unused result unpacking. The
experiment runners remain available with their documented methods and inputs.

## Defensive review

| Finding | Location | Severity | Disposition |
|---|---|---|---|
| An output could overwrite a saved input when an export path resolved to the same file. The nonuniform exporter and the replay studies lacked checks for some direct overwrites. Some other exporters checked only the JSON destination. | [Optimizer exporter](../folding_demo/optimize.py), [near-closure replay](../folding_demo/studies/stowage/near_closure_study.py), [enclosure exporter](../folding_demo/studies/stowage/enclosure_redesign_outputs.py), [collision diagnostic](../folding_demo/screen_collisions.py) | Medium, local result integrity | Added a shared [path check](../folding_demo/output_paths.py) to the affected exporters and input-dependent commands. It checks the relevant filenames and detects direct, symlink, and hard-link aliases. Tests protect the original input bytes. |
| Some historical JSON reports contain the original machine's absolute checkout path as provenance. | `outputs/{nonuniform_miura,collision_screen,benchmark,material_budget_sweep,deployment_window_study}/report.json` | Low, metadata exposure | Kept byte-for-byte to preserve historical provenance and downstream reads. The cleanup does not replicate those path values. |
| Optional video encoding executes the FFmpeg binary selected by the caller or system path. | [Animation exporter](../folding_demo/visualization/material_threshold_animation.py) | Informational, local trust boundary | Uses an argument vector and a temporary output file. Treat the chosen binary and local command search path as trusted. |

First-party loaders use JSON and CSV. The review found no executable
deserialization or archive extraction in first-party code. The Git checks
invoke Git without a shell and construct revision arguments from declared
snapshot paths and commit IDs. The alias check is a preflight for local CLI
use. It does not guard against concurrent file replacement by another writer.

Credential-pattern scanning covered the tracked text snapshot and selected
first-party source and document history. A separate Git history check looked
for common secret filenames. None matched. The removed course PDFs also passed
targeted text checks for contact and credential patterns. The scan was
pattern-based. It did not exhaustively inspect binary contents or all report
revisions for secrets.

The [OSV public API](https://github.com/google/osv.dev/blob/master/docs/api/post-v1-querybatch.md)
returned HTTP 200 and no advisory matches for the 16 requirements pins and
`pip==26.2.2`. Installed versions matched all 17 pins and `pip check`
found no broken requirements. The Conda environment uses CPython 3.12.16,
which appears in the [official security-release record](https://www.python.org/downloads/release/python-31216/).
The OSV query covers the named PyPI releases. It does not audit native Conda
libraries, the system FFmpeg binary, or the vendored folding engine. The
release record is not a package-level scan of the installed interpreter
build. No dependencies were changed. Review any future upgrades separately
and replay the numerical comparisons against the saved evidence.

## Checks completed

- **155 tests passed** in the documented `origami` environment. This includes
  the new input-alias regressions and upstream checksum verification.
- Ran 21 CLI help checks and temporary-output smoke runs for the demo, both
  baseline optimizers, standalone collision screen, both near-closure replays,
  crease control, and the animation. Also executed the 19-state geometry CLI.
  The removed historical CSVs regenerated byte-for-byte from reports or replay.
- Exercised nine historical input loaders and checked 155 internal Markdown
  links and figures along with 21 documented module names. The heavyweight search commands were checked
  through their CLI and saved inputs. Their full searches were not repeated
  for this cleanup.
- Independently rebuilt all six baseline audit winners, checked their original
  deployment and material limits, and inspected the retained 361- and 522-state
  collision records. The main pair reproduces **115.39649 and 97.92887 cm²**,
  a **15.13705%** saving. The historical ambiguities remain recorded.
  [Final baseline audit](Final-Baseline-Audit.md)
- Rebuilt the enclosure winners and checked all 301 stowage states for each.
  They reproduce **90.94448 and 85.37021 cm²**, with **3.99998 cm** worst
  sampled height for the adjusted winner and a **6.12931%** footprint saving.
  Also rebuilt the **1086.64782 cm²** material-threshold witness and reran
  crease control. [Enclosure redesign](Enclosure-Redesign-Study.md) ·
  [Material threshold](Material-Threshold-Study.md) · [Crease control](Crease-Control-Study.md)
