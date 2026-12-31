#!/usr/bin/env python3
"""Ensure strict overlap-free hard-sphere geometry (min_gap >= 0) and run full verification suite."""
import json, math, os, subprocess, sys
import numpy as np
from verify_cert import load_cfg, pairwise_geom, harmonic_moduli

def make_strict_overlap_free(src, dst, target_min_gap=1e-13):
    N, L, gamma, pos, d = load_cfg(src)
    _, _, _, gap = pairwise_geom(pos, d, L, gamma)
    mg = float(np.min(gap))
    if mg < 0.0:
        # Scale L up and positions proportionally so min r/Dij - 1 >= target_min_gap
        sc = (1.0 + target_min_gap) / (1.0 + mg)
        L *= sc
        pos = pos * sc
        _, _, _, gap2 = pairwise_geom(pos, d, L, gamma)
        mg2 = float(np.min(gap2))
        assert mg2 >= 0.0, f"Still negative gap {mg2}"
        mg = mg2
    phi = float((math.pi / 6.0) * np.sum(d**3) / (L**3))
    with open(dst, "w") as f:
        f.write(f"# PC-001880 verified hard-sphere certificate (exact Jin-Yoshino P(D), c=0.45)\n")
        f.write(f"# N={N} L={L:.17g} gamma={gamma:.17g} phi={phi:.17g} min_gap={mg:.17g}\n")
        f.write(f"{N} {L:.17g} {gamma:.17g}\n")
        for p, di in zip(pos, d):
            f.write(f"{p[0]:.17g} {p[1]:.17g} {p[2]:.17g} {di:.17g}\n")
    return phi, mg

def audit_certificate(src, dst, out_json, dphis=(1e-5, 1e-4, 1e-3), skip_vor=False, skip_lp=False, n_perm=200):
    phi, mg = make_strict_overlap_free(src, dst)
    print(f"[cert] {dst}: phi={phi:.12f}, min_gap={mg:.3e}")
    cmd = ["python3", "verify_cert.py", dst, "--n-perm", str(n_perm), "--out-json", out_json]
    if skip_vor: cmd.append("--skip-vor")
    if skip_lp: cmd.append("--skip-lp")
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    data = json.load(open(out_json))
    mod_table = {}
    tmp_m = f".tmp_mod_audit_{os.getpid()}.cfg"
    for dp in dphis:
        subprocess.run(["./aqs_jam", "eval_moduli", dst, str(dp), tmp_m, "1e-13", "60000"],
                       check=True, stdout=subprocess.DEVNULL)
        Nm, Lm, gm, pm, dm = load_cfg(tmp_m)
        hm = harmonic_moduli(pm, dm, Lm, gm)
        mod_table[f"{dp:.0e}"] = hm
    if os.path.exists(tmp_m):
        os.remove(tmp_m)
    data["moduli_scaling"] = mod_table
    with open(out_json, "w") as f:
        json.dump(data, f, indent=2)
    return data

if __name__ == "__main__":
    # Usage: finalize_certs.py src dst out_json [dphis_csv] [skip_vor:0/1] [skip_lp:0/1]
    src, dst, out_j = sys.argv[1], sys.argv[2], sys.argv[3]
    dphis = tuple(float(x) for x in sys.argv[4].split(",")) if len(sys.argv) > 4 and sys.argv[4] != "-" else (1e-5, 1e-4, 1e-3)
    sv = (len(sys.argv) > 5 and sys.argv[5] == "1")
    sl = (len(sys.argv) > 6 and sys.argv[6] == "1")
    audit_certificate(src, dst, out_j, dphis=dphis, skip_vor=sv, skip_lp=sl)
    print(f"Saved {out_j}")
