"""JSON writing for the legacy experiment suites.

A null denotes an unavailable diagnostic or a failed solver candidate.
It is never a bound and should not be interpreted as zero.
"""
import json
import math


def _clean(obj):
    if isinstance(obj, dict):
        return {k: _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    return obj


def dump_results(obj, stream):
    json.dump(_clean(obj), stream, indent=2, allow_nan=False)
    stream.write("\n")
