"""Common paths for standalone scripts and the one-core pipeline."""
import os

ROOT = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(ROOT, "results")
FIGURES = os.path.join(ROOT, "figures")
WORK = os.path.abspath(os.environ.get("PC_WORK", ".tmp/PC-009644"))
