"""Locations relative to the source tree, independent of the working directory."""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / 'data'
BIN_DIR = Path(os.environ.get('PC5953_BIN', HERE.parent / '.tmp' / 'pc5953')).resolve()


def json_safe(value):
    """Represent undefined diagnostics from the historical suites as JSON null."""
    from math import isfinite
    if isinstance(value, dict):
        return {k:json_safe(v) for k,v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    if isinstance(value, float) and not isfinite(value):
        return None
    return value
