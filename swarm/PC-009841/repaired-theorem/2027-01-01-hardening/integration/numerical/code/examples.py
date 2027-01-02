"""Reproducible end-to-end command-line examples without reference tables."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from bench import circuit, DATA, HERE


def examples():
    records = []
    with tempfile.TemporaryDirectory() as d:
        # Supply the actual interferometers from replication zero of the grids.
        for m, a, v, methods in [
                (8, "1", "2", ("auto", "path", "integer")),
                (6, "1/2", "1/2", ("auto", "fixed", "warm", "integer"))]:
            U = circuit(m, 0)
            path = Path(d)/"U.npy"
            np.save(path, U)
            for method in methods:
                cmd = ["sample.py", "--method", method, "--unitary", str(path),
                       "--alpha", a, "--nu", v, "--seed", "8101", "--count", "3"]
                raw = subprocess.check_output([sys.executable]+cmd, text=True, cwd=HERE)
                result = json.loads(raw)
                del result["seconds"]
                if method == "auto":
                    assert result["method"] == ("reject" if m == 8 else "fresh")
                else:
                    assert result["method"] == method
                assert result["m"] == m and len(result["samples"]) == 3
                for outcome in result["samples"]:
                    n, mask = outcome["n"], outcome["mask"]
                    assert n % 2 == 0 and mask.bit_count() <= n and 0 <= mask < 1 << m
                    assert sum(1 << i for i in outcome["rows"]) == mask
                records.append(dict(request=method, alpha=a, circuit_rep=0, result=result))
                print(method, m, [(x["n"], x["mask"]) for x in result["samples"]], flush=True)
    return records


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=DATA)
    args = p.parse_args()
    (args.data/"examples.json").write_text(json.dumps(examples(), indent=2)+"\n")
