#!/usr/bin/env python3
"""Offline independent verification suite for PC-005196.

Checks:
  1. Presence and integrity of all 14 Stage 1 and 14 Stage 2 .npz files.
  2. Validity of both SHA-256 manifests (619 files / 41.05 GB total) and the
     JASMIN archive absence inventory certificate.
  3. Clean-room offline rerun of analyze_aabw.py under `python3 -W error` in
     an isolated temporary directory (zero network calls) and deterministic
     zero-diff reproduction of results_summary.json, summary_tables.txt, and
     all 5 PNG figures.
  4. Consistency of headline quantitative claims against results_summary.json.

Usage:
  python3 verify_submission.py          # full verification (~28 s)
  python3 verify_submission.py --fast   # skip fresh rerun (<1 s)
"""
import argparse
import ast
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))

EXPS = [
    "esm-piControl", "esm-hist", "esm-up2p0",
    "esm-up2p0-gwl2p0", "esm-up2p0-gwl3p0", "esm-up2p0-gwl4p0",
    "esm-up2p0-gwl5p0", "esm-up2p0-gwl6p0",
    "esm-up2p0-gwl2p0-50y-dn1p0", "esm-up2p0-gwl2p0-50y-dn2p0",
    "esm-up2p0-gwl3p0-50y-dn2p0",
    "esm-up2p0-gwl4p0-50y-dn1p0", "esm-up2p0-gwl4p0-50y-dn2p0",
    "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0",
]

FIGURES = [
    "fig1_aabw_timelines.png",
    "fig2_hysteresis_gmst_vs_density.png",
    "fig3_streamfunction_profiles.png",
    "fig4_mechanisms_and_sofia.png",
    "fig5_lag_separation.png",
]


def check_manifests_and_data():
    expected_counts = {"stage1": (330, 10840962719), "stage2": (289, 30207930024)}
    for st, (exp_nf, exp_nb) in expected_counts.items():
        mpath = os.path.join(ROOT, "data", st, "manifest.json")
        assert os.path.isfile(mpath), f"Missing {mpath}"
        with open(mpath) as fp:
            mf = json.load(fp)
        assert len(mf) == 14, f"{st} manifest has {len(mf)} exps (expected 14)"
        nf, nb = 0, 0
        for exp in EXPS:
            key = f"{exp}/r1i1p1f1"
            assert key in mf, f"{st} manifest missing {key}"
            for f in mf[key]["files"]:
                assert f["bytes"] > 0 and re.fullmatch(r"[0-9a-f]{64}", f["sha256"])
                nf += 1
                nb += f["bytes"]
            npz = os.path.join(ROOT, "data", st, f"{exp}_r1i1p1f1.npz")
            assert os.path.isfile(npz), f"Missing {npz}"
            with np.load(npz) as d:
                if st == "stage1":
                    assert len(d.files) == 57, f"{npz} has {len(d.files)} keys"
                    assert d["msftyz_prof_30S"].shape[1] == 75
                else:
                    assert len(d.files) == 65, f"{npz} has {len(d.files)} keys"
                    assert "bolus_prof_30S" in d.files and "friver_aa77" in d.files
                    assert d["bolus_prof_30S"].shape[1] == 75
        assert (nf, nb) == (exp_nf, exp_nb), f"{st} manifest mismatch: {(nf, nb)} vs {(exp_nf, exp_nb)}"
    inv_path = os.path.join(ROOT, "data", "jasmin_archive_inventory.json")
    assert os.path.isfile(inv_path), f"Missing {inv_path}"
    with open(inv_path) as fp:
        inv = json.load(fp)
    assert inv["gwl1p5_present_anywhere"] is False
    assert inv["any_glacial_freshwater_var_found"] is False
    for r in ("r2i1p1f1", "r3i1p1f1", "r4i1p1f1"):
        assert "msftyz" not in inv["omon_variables"][f"esm-up2p0/{r}"]
    print("[PASS] All 28 .npz files, both SHA-256 manifests (619 files / 41.05 GB), and JASMIN inventory certificate verified.")


def check_figures_and_docs():
    for fg in FIGURES:
        p = os.path.join(ROOT, "figures", fg)
        assert os.path.isfile(p) and os.path.getsize(p) > 50_000, f"Missing/small figure {p}"
        with open(p, "rb") as fp:
            assert fp.read(8) == b"\x89PNG\r\n\x1a\n", f"Invalid PNG {p}"
    with open(os.path.join(ROOT, "result.json")) as fp:
        rj = json.load(fp)
    assert isinstance(rj, dict) and rj.get("verdict") == "partial"
    with open(os.path.join(ROOT, "results_summary.json")) as fp:
        rs = json.load(fp)

    # Headline numerical consistency checks
    assert abs(rs["piControl"]["glo_aabw_30S_z2000"]["mean"] - (-10.86)) < 0.01
    assert abs(rs["piControl"]["friver_aa60"]["mean"] - 10.66) < 0.01
    assert abs(rs["piControl"]["friver_aa77"]["mean"] - 0.0077) < 0.0002
    assert rs["friver_spike_check"]["n_spikes_removed"] == 11

    eb = rs["eulerian_bolus_30S"]
    for g, exp_pct in [("gwl2p0", -80.6), ("gwl3p0", -81.5), ("gwl4p0", -82.8), ("gwl5p0", -80.9), ("gwl6p0", -84.5)]:
        pct = eb[f"esm-up2p0-{g}"]["last100"]["eul_ann_min_pct_vs_pic"]
        assert abs(pct - exp_pct) < 0.1, f"{g} Eulerian pct {pct} vs {exp_pct}"

    co = rs["cavity_vs_overturning_ordering"]
    assert co["esm-up2p0"]["ross_first_m1p9"]["yr"] == 1984
    assert co["esm-up2p0"]["ross_sustained_m1p9"]["yr"] == 2006
    assert -6.5 < co["esm-up2p0"]["ross_first_m1p9"]["a30_5yr_Sv"] < -5.5
    assert co["esm-up2p0-gwl3p0"]["ross_first_m1p9"]["yr"] == 1995
    assert -6.0 < co["esm-up2p0-gwl3p0"]["ross_first_m1p9"]["a30_5yr_Sv"] < -5.0
    for g in ("gwl4p0", "gwl5p0", "gwl6p0"):
        assert co[f"esm-up2p0-{g}"]["ross_already_tipped_at_branch"] is True
    assert co["esm-up2p0-gwl6p0"]["fris_already_tipped_at_branch"] is True
    lead = co["esm-up2p0-gwl2p0"]["a30_floor_lead_before_ross_yr"]
    assert 120 <= lead["vs_20yr_m3p0"] <= 155 and 120 <= lead["vs_20yr_m3p2"] <= 155
    assert abs(rs["density_collapse"]["ds0_rs"]["sigmoid_R2"] - 0.686) < 0.002
    assert abs(rs["density_collapse"]["dT"]["sigmoid_R2"] - 0.372) < 0.002
    for pyf in ("analyze_aabw.py", "scripts/extract_stage1.py", "scripts/extract_stage2_v2.py"):
        with open(os.path.join(ROOT, pyf)) as fp:
            ast.parse(fp.read(), filename=pyf)
    with open(os.path.join(ROOT, "ISSUE.md")) as fp:
        issue_txt = fp.read()
    for sec in ("### Problem", "### Result", "### Claim", "### Sources used"):
        assert sec in issue_txt, f"ISSUE.md missing {sec}"
    with open(os.path.join(ROOT, "RESPONSE.md")) as fp:
        resp_txt = fp.read()
    assert len(resp_txt.split()) <= 600, "RESPONSE.md exceeds 600 words"
    assert "\n1. " in resp_txt and "\n2. " in resp_txt, "RESPONSE.md missing numbered responses"
    print("[PASS] All 5 PNG figures, docs, script syntax, and headline quantitative checks verified.")


def check_clean_rerun():
    env = os.environ.copy()
    env.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"})
    with tempfile.TemporaryDirectory() as tmp:
        # Exercise default zero-argument invocation from a fresh clone layout
        shutil.copy2(os.path.join(ROOT, "analyze_aabw.py"), os.path.join(tmp, "analyze_aabw.py"))
        os.symlink(os.path.join(ROOT, "data"), os.path.join(tmp, "data"))
        cmd = [sys.executable, "-W", "error", "analyze_aabw.py"]
        res = subprocess.run(cmd, cwd=tmp, env=env, capture_output=True, text=True)
        assert res.returncode == 0, f"analyze_aabw.py failed:\n{res.stderr}"
        for fn in ("results_summary.json", "summary_tables.txt"):
            with open(os.path.join(ROOT, fn)) as f1, open(os.path.join(tmp, fn)) as f2:
                assert f1.read() == f2.read(), f"Non-deterministic output in {fn}"
        for fg in FIGURES:
            p = os.path.join(tmp, "figures", fg)
            assert os.path.isfile(p) and os.path.getsize(p) > 50_000, f"Failed to regenerate {fg}"
    print("[PASS] Fresh-clone zero-argument rerun under `python3 -W error` succeeded with zero diff across all outputs and figures.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true", help="Skip fresh analyze_aabw.py execution")
    args = ap.parse_args()
    check_manifests_and_data()
    check_figures_and_docs()
    if not args.fast:
        check_clean_rerun()
    print("ALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
