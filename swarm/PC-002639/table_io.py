"""Portable JSON output for the calculations."""

import json
import math
from pathlib import Path

import numpy as np


def finite_values(obj):
    """Represent missing, inactive, unbounded or out-of-ramp values by null."""
    if isinstance(obj, dict):
        return {k: finite_values(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, np.ndarray)):
        return [finite_values(v) for v in obj]
    if isinstance(obj, np.generic):
        return finite_values(obj.item())
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    return obj


def write_results(filename, data):
    path = Path(__file__).resolve().parent / filename
    path.write_text(json.dumps(finite_values(data), indent=2, allow_nan=False) + "\n")
