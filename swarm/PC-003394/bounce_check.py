"""Finite scan of B(T) for the original F2 window after restoring mass terms."""

from two_step import action_scan, critical
from dr_xsm import XSM4D
import numpy as np
import json
from pathlib import Path


def run():
    records = []
    for M in (214.0, 214.5, 214.0 + 2.0 / 3.0, 215.0, 215.5, 216.0):
        m = XSM4D(M, 2.0, 1.0, np.pi)
        c = critical(m)
        s = action_scan(m, c["T_c"])
        records.append(dict(M_S=M, **c, **s))
        print(M, c["T_c"], c["vc_over_Tc"], s["T_min"], s["B_min"], flush=True)
    path = Path(__file__).resolve().parent / "data" / "bounce_check.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run()
