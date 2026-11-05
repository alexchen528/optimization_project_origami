"""Miura-ori folding and uniform-footprint optimization (GPL-3.0-only)."""

import os
from pathlib import Path

# The demo saves figures without a GUI; keep its cache inside the checkout.
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault(
    "MPLCONFIGDIR", str(Path(__file__).resolve().parents[1] / ".cache" / "matplotlib")
)
