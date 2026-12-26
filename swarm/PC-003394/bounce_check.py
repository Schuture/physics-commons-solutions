"""Finite scan of B(T) for the original F2 window after restoring mass terms."""
from two_step import XSM4D, action_scan, critical, np
import json
from pathlib import Path


def run():
    records = []
    for M in (214., 214.5, 214.+2./3., 215., 215.5, 216.):
        m = XSM4D(M, 2., 1., np.pi)
        c = critical(m)
        s = action_scan(m, c["T_c"])
        records.append(dict(M_S=M, **c, **s))
        print(M, c["T_c"], c["vc_over_Tc"], s["T_min"], s["B_min"], flush=True)
    path = Path(__file__).resolve().parent / "data" / "bounce_check.json"
    path.write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run()
