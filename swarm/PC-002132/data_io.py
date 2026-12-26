"""Write finite JSON, representing undefined fits or infinite scales as null."""
import json
import math


def finite(value):
    if isinstance(value, dict):
        return {k:finite(v) for k,v in value.items()}
    if isinstance(value, (list,tuple)):
        return [finite(x) for x in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def dump(value, out, indent=1):
    json.dump(finite(value), out, indent=indent, allow_nan=False)
    out.write('\n')
