"""Confirm that the numerical checks detect the two original failure modes.

Run after verify_revision.py. Each deliberate change is confined to memory.
"""
from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
from unittest.mock import patch

import circular_targets
import resonance_1pa
import verify_revision as verify


def expect_rejection(label, check, *args):
    try:
        with redirect_stdout(StringIO()):
            check(*args)
    except AssertionError:
        print("Rejected", label)
        return
    raise AssertionError(f"Missed regression in {label}")


def main():
    summary = verify.read(verify.DATA / "pc000982_science_results.json")
    claim = verify.read(verify.BASE / "result.json")
    original = resonance_1pa.affine_drift

    def action_only(*args, **kwargs):
        result = original(*args, **kwargs)
        result["total"] = result["action"]
        return result

    with patch.object(resonance_1pa, "affine_drift", action_only):
        expect_rejection("action gradient without feedback", verify.check_drift, claim, False)

    windows = circular_targets.all_windows()
    snapped = deepcopy(windows)
    for row in snapped.values():
        row["one_year"] = row["snapped_start"]
    with patch.object(circular_targets, "all_windows", lambda: snapped):
        expect_rejection("grid-rounded durations", verify.check_circular, summary, claim)

    with patch.object(circular_targets, "all_windows", lambda: windows):
        scaled = deepcopy(claim)
        scaled["circular_response"]["allowed_ratio"][0] *= circular_targets.EPS
        expect_rejection("physical flux error in place of the coefficient ratio",
                         verify.check_circular, summary, scaled)
        stopped = deepcopy(summary)
        s = stopped["kerr_1pa_kernels_and_targets"]["-0.9"]["sensitivities_gw_rad"]
        s["S_circ0"] = s["S_circ0_fixed_pf"]
        expect_rejection("fixed-radius response in place of the fixed-time response",
                         verify.check_circular, stopped, claim)


if __name__ == "__main__":
    main()
