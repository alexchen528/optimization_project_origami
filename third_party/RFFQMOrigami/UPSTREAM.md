# Vendored numerical core

Source: https://github.com/AlonSardas/RFFQMOrigami

Author: Alon Sardas (as identified by upstream `setup.py`).

Exact commit: `9a9566f0fb0f636c02ac07138a07fa027c78a133`.

License: GNU GPL version 3; the original full text is in `LICENSE`.
The project-level `LICENSE` contains the same text. New demo code uses GPL-3.0-only.
This code is provided without warranty; see the license.

These files are copied byte-for-byte from that commit:

- `origami/__init__.py`
- `origami/marchingalgorithm.py`
- `origami/RFFQMOrigami.py`
- `origami/quadranglearray.py`
- `origami/utils/__init__.py`
- `origami/utils/linalgutils.py`
- `origami/utils/plotutils.py`
- `README.md` and `LICENSE`

This is a subset, not an installation of the full upstream package. The selected
modules require NumPy and Matplotlib. The latter is imported by the upstream
mesh class even when using only numerical methods. Unused examples and modules
requiring SciPy, SymPy, and uncertainties are omitted. No upstream source edits,
endpoint substitutions, or inverse-trigonometric patches have been made.
`SHA256SUMS.json` records the exact file contents, verified in the test suite.

The marching and folding modules cite Fan Feng, Xiangxin Dang, Richard D. James,
and Paul Plucinsky, *The designs and deformations of rigidly and flat-foldable
quadrilateral mesh origami*, https://doi.org/10.1016/j.jmps.2020.104018.
This repository is Alon Sardas's implementation, not a claim to be the paper
authors' official release.

To audit the snapshot, check out the commit in a separate clone and compare the
listed files with those here. All project integration behavior lives in
`folding_demo/adapter.py`, outside the unchanged snapshot.
