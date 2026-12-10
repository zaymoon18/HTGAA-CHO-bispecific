"""Project paths and global parameters.

All paths are resolved relative to the repository root so the pipeline runs
unchanged on any machine.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

DATA = ROOT / "data"
RAW = DATA / "raw"
PROCESSED = DATA / "processed"
METADATA = DATA / "metadata"

RESULTS = ROOT / "results"
MODELS = RESULTS / "models"
PREDICTIONS = RESULTS / "predictions"
CANDIDATES = RESULTS / "candidates"
VALIDATION = RESULTS / "validation"

FIGURES = ROOT / "figures"

# Single random seed used for every stochastic step (model fitting, bootstrap,
# random-pair baselines) so the whole pipeline is deterministic.
SEED = 20260101

# Normalised titre (% of non-targeting control) below which a knockout is
# treated as "production-collapsing" rather than "modulating". Justified in
# DECISIONS.md from the bimodal shape of the Bauer et al. screen distribution.
COLLAPSE_THRESHOLD = 50.0


def ensure_dirs() -> None:
    """Create every output directory the pipeline writes to."""
    for d in (RAW, PROCESSED, METADATA, MODELS, PREDICTIONS,
              CANDIDATES, VALIDATION, FIGURES):
        d.mkdir(parents=True, exist_ok=True)
