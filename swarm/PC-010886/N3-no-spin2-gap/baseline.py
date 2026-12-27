"""Optional unaccelerated spot checks for selected signs.

The full proof checker is verify.py. This separate check repeats selected
orders using Python integer moment arrays and no C++ or table compression.
There is no assertion of full coverage in this script.
"""

import os
os.environ["N3_NO_GMP"] = "1"

from pathlib import Path
import verify as V

ROOT = Path(__file__).resolve().parent
SAMPLES = {
    "certificates": (1, 32, 33, 64, 859),
    "ope": (1, 2),
}


def run(item):
    name, i = item
    if V.gmp is not None:
        raise RuntimeError("accelerated projection in baseline check")
    r = V.load_data(ROOT / (name + ".jsonl"))[i - 1]
    verdict = V.worker((i, r))
    return name, i, verdict, r[3]


def main():
    from multiprocessing import get_context
    items = [(name, i) for name, indices in SAMPLES.items() for i in indices]
    with get_context("fork").Pool(6) as pool:
        for name, i, verdict, box in pool.imap(run, items):
            print("Pure Python signs passed", name, i, *verdict, box, flush=True)
    print("PASS unaccelerated sign samples")


if __name__ == "__main__":
    main()
