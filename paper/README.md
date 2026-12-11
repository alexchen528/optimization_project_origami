# Origami optimization final report

The six-page report is `main.pdf`. Edit `main.tex`; `references.bib` contains the
bibliography. The layout is a readable, 10-point double-column article inspired
by the supplied six-page SIGGRAPH 2011 paper. It does not claim to use an official
ACM publication template or carry ACM publication metadata.

## Build or edit in Overleaf

Upload the contents of this ZIP as a new Overleaf project and select `main.tex`
as the main document. Standard pdfLaTeX with BibTeX is sufficient. All figures
are included as vector PDFs; Python is unnecessary for compiling the report.

Local build options:

```sh
latexmk -pdf main.tex
```

or:

```sh
tectonic main.tex
```

The accompanying `main.bbl` is included for convenience. The original build used
Tectonic; the source also uses only standard LaTeX packages available on Overleaf.

To regenerate the four figures from the included data:

```sh
python render_figures.py
```

This requires NumPy and Matplotlib. It runs no optimization or collision campaign.
Geometry coordinates are in centimeters. The endpoint and coverage figures use
discrete archived data; connecting sensitivity segments are visual guides.

## Source snapshot and report verification

The repository was read at commit
`8e7f631d8f441779c41ca78aa59a046ca2de6b8b` (December 10, 2026), including
the current synthesis, consolidated tables, historical experiment reports, and
shared and study-specific implementation. This ZIP contains the report and
selected evidence, rather than a copy of the repository.

The original proposal, professor feedback, project requirements, final report
guidance, syllabus AI policy, and supplied Lau et al. SIGGRAPH paper were read.
The report addresses the professor's concerns about compatibility, the folding
engine, collisions along the motion, and baseline comparison.

For this report, the uniform, one-angle, and bottom-offset G designs were freshly
reconstructed using the snapshot's adapter and pinned numerical core. Flat,
90-degree, and exact-pi configurations passed the shared geometry checks;
endpoint areas agreed with the saved CSV values within 1e-10 cm². Their numerical
coordinates and connectivity are in `data/geometry-data.npz`. Full-precision
parameter exports are also included. The final report was compiled and all six
pages were visually inspected.

The complete optimizer, 401-state deployment checks, collision campaigns, and
213-test suite were **not rerun for this report**. Their successful results are
the archived project record, identified explicitly in the paper. Original
archives remain the authoritative input source for reproducing the full project.
Code file hashes reviewed for the report are in `data/reviewed-code.json`.

## Guidance coverage

| Requested element | Report location |
|---|---|
| Motivation, current practice, overall approach, distinctive contribution | Introduction |
| Background beyond the course prerequisites | Section 2 and measurement definitions in Section 3 |
| Detailed methods, useful failed approaches and decisions | Sections 3–4; family H, collision repair, random search, and height refinement in Section 5 |
| Results, evidence, baselines, design choices and ablations | Tables 1–3, Figures 1–4, Sections 5.1–5.4 |
| Nearest related work and differences | Section 2.2; Feng, Dang, Lau, engine and solver citations |
| Discussion, limitations and future investigations | Sections 6–7 |
| Readable ACM-like double-column layout and explanatory figures | Six-page 10-point article, vector illustrations and charts |
| Required AI software/version and purpose disclosure | Final unnumbered section |

## Key interpretation choices

- The objective is folded enclosing area, while material area is a constraint.
- The 25.42% G milestone and later 25.85% general-boundary result are distinct
  designs with unequal search histories.
- The strongest current 4×4 mode comparison is 45% versus 50% coverage, replacing
  the earlier 45% versus 53% account.
- Equal 4×6 final confirmation budgets do not imply equal cumulative search effort.
- A 3-degree engine-input interval differs from a 3-degree residual at a selected
  hinge. The local-control result does not establish hardware actuator accuracy.
- Refined T2 input-window height is about 10.748 cm, versus about 10.485 cm on the
  original 0.01-degree grid. Both fail the 4 cm benchmark.
- Headline geometry designs retain the stated numerical panel-bound tolerance;
  small signed violations are disclosed rather than rounded into strict feasibility.
- Sampled zero-thickness collision clearance does not certify continuous motion,
  layer ordering, or finite-thickness manufacturability.

AI versions supplied by the author were recorded as ChatGPT 6.1 Sol/Astra and
6.2 Sol/Astra. The proposal records ChatGPT 6.0 Sol; this drafting session is
identified separately. The author name follows the supplied proposal: Alexander Chen.
