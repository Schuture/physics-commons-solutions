"""Optional direct comparison with the posted eight batches for each flavor.

First build the focused integrator with 'bash code/run_ifi.sh --smoke'.
Here it uses the original pseudorandom points and the old 20/50/30 split.
This checks the integrand before changing to the randomized nets. The
replayed samples are never combined with the new integration results.
"""
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

BASE = Path(__file__).resolve().parents[1]
BUILD = BASE / ".build"
SCHEMES = ["CEEX2", "CEEX2_noIFI", "CEEX2_noFSR"]
CUTS = {"S0_incl", "S1_had_loose", "S2_lep_med", "S3_tight_bare",
        "S3_tight_dress05", "S4_hf_tag", "S4b_hf_isoveto", "V_0.99"}


def main():
    if not (BUILD / "ifi").exists():
        raise SystemExit("First run bash code/run_ifi.sh --smoke")
    old = json.loads((BASE / "data/mc_main_batches.json").read_text())
    worst_a = worst_w = 0.
    count = 0
    with TemporaryDirectory(dir=BUILD) as d:
        for f, start in (("c", 24), ("b", 32), ("mu", 40)):
            # See main_batches in qed_mc.cpp. Seed equals 10001 + row index.
            path = Path(d) / (f + ".json")
            subprocess.run([str(BUILD/"ifi"), "iid", str(path), f, "1e-4", "8",
                            str(10001+start), "80000", "200000", "120000"], check=True)
            run = json.loads(path.read_text())
            assert run["schemes"] == SCHEMES and run["flavor"] == f
            assert len(run["batches"]) == 8
            for j, b in enumerate(run["batches"], start=start):
                row = old[j]
                assert b["seed"] == 10001+j and row["flavor"] == f
                assert row["eps"] == run["eps"] and row["rts"] == run["rts"]
                assert row["n_events"] == sum(run["counts"])
                assert set(b["sums"]) == CUTS
                for s, values in b["sums"].items():
                    for m, (w, fb) in zip(SCHEMES, values, strict=True):
                        ref = row["results"][m][s]
                        aw = abs(w/ref[0]-1)
                        aa = abs(fb/w-ref[2])
                        if not (math.isfinite(aw) and math.isfinite(aa) and max(aw, aa)<1e-10):
                            raise ValueError((f, j, s, m, aw, aa))
                        worst_a, worst_w = max(worst_a, aa), max(worst_w, aw)
                        count += 1
    print(f"{count} comparisons. Largest absolute A_FB difference {worst_a:.4g}. "
          f"Largest relative cross-section difference {worst_w:.4g}.")


if __name__ == "__main__":
    main()
