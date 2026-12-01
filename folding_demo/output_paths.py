"""Protect read-only study inputs from report and figure exports."""

from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]


def protect_inputs(output_dir, filenames, inputs):
    """Reject output paths that refer to source files, including file aliases."""
    sources = [(Path(path), Path(path).resolve()) for path in inputs]
    for filename in filenames:
        target = Path(output_dir) / filename
        resolved = target.resolve()
        for source, source_resolved in sources:
            if (resolved == source_resolved
                    or (target.exists() and source.exists() and target.samefile(source))):
                raise ValueError(f"Output {filename} must not overwrite an input file")
