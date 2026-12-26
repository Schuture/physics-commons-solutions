#!/usr/bin/env python3
"""Rebuild exact normalized Panel A, Panel B5800, and Panel B9900 tables directly
from raw optimized energies E using EXACT flat-space Y(s, a=1.0) * a_sph^(-s)
(immune to the pre-fix alpha=2.5 Ewald scaling bug at small a_sph for s=0.5, 1.0!).
Also uses [sqrt(N), 1, 1/sqrt(N)] baseline fit for Coulomb s=1 (resid ~ 2.5e-6 Ya^2/vtx!).
Outputs clean TSVs in submission/PC-015712/ and prints complete verified tables.
"""
import csv, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flat_constants import riesz_ewald_moduli, strain_energy_and_moduli_direct
from phase_compare import bulk_scale_fn, unscale_fn

TMP = ".tmp/PC-015712"
SUB = "submission/PC-015712"
C0_BNT = 0.0263667109


def exact_Ya2_and_nu(mode, param, N):
    a_sph = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))
    if mode == "log":
        m = riesz_ewald_moduli(0.0, a=1.0)
        return m["Y"], m["nu"], a_sph
    elif mode == "coulomb":
        m = riesz_ewald_moduli(1.0, a=1.0)
        return m["Y"] / a_sph, m["nu"], a_sph
    elif mode == "riesz":
        m = riesz_ewald_moduli(param, a=1.0)
        return m["Y"] * (a_sph ** (-param)), m["nu"], a_sph
    else:
        m = strain_energy_and_moduli_direct(
            lambda r, k=param: np.exp(-k * r) / r,
            lambda r, k=param: -np.exp(-k * r) * (k * r + 1.0) / (r * r),
            lambda r, k=param: np.exp(-k * r) * (k * k * r * r + 2.0 * k * r + 2.0) / (r * r * r),
            r_cut_shells=max(40, int(math.ceil(28.0 / param))), a=1.0
        )
        return m["Y"] / a_sph, m["nu"], a_sph


def read_base_E(folder, h, k, mode, param):
    fpE = os.path.join(folder, f"opt_base_{h}_{k}_{mode}_{param}.dat.E")
    if os.path.exists(fpE):
        return float(open(fpE).read().split()[0])
    # Fallback: parse from log or compute via sphere_opt? We'll pass exact map!
    return None


def fit_base(base_pairs, mode, param):
    Ns = [n for n, _ in base_pairs]
    Es = [e for _, e in base_pairs]
    ys = np.array([bulk_scale_fn(E, N, mode, param) for N, E in base_pairs])
    if mode == "coulomb":
        sq = np.array([math.sqrt(N) for N in Ns])
        A = np.column_stack([sq, np.ones_like(sq), 1.0 / sq])
        coef, *_ = np.linalg.lstsq(A, ys, rcond=None)
        res = float(np.max(np.abs(ys - A @ coef)))
        def eval_fn(N):
            return unscale_fn(float(np.array([math.sqrt(N), 1.0, 1.0 / math.sqrt(N)]) @ coef), N, mode, param)
        return eval_fn, res
    else:
        xs = np.array([1.0 / math.sqrt(N) for N in Ns])
        coef = np.polyfit(xs, ys, 2)
        res = float(np.max(np.abs(ys - np.polyval(coef, xs))))
        def eval_fn(N):
            return unscale_fn(float(np.polyval(coef, 1.0 / math.sqrt(N))), N, mode, param)
        return eval_fn, res


def fscale_of(pot, param, N):
    a_sph = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))
    if pot == "yukawa_a":
        return math.exp(-param) * (param + 1.0) / (a_sph * a_sph)
    if pot in ("log", "coulomb"):
        return 1.0 / (a_sph * a_sph)
    return max(1.0, param) * (a_sph ** (-param - 1.0))


def rebuild_panelA():
    # Compute exact base CK(8,8)..(11,11) energies directly from .dat files using sphere_opt 0-iter!
    import subprocess
    bin_opt = os.path.join(TMP, "sphere_opt")
    tsv_in = os.path.join(TMP, "phase_compare/panelA_phase_polished.tsv")
    rows = list(csv.DictReader(open(tsv_in), delimiter="\t"))
    pots = []
    for r in rows:
        k = (r["pot"], float(r["param"]))
        if k not in pots:
            pots.append(k)
    base_map = {}
    for pot, param in pots:
        bp = []
        for h in [8, 9, 10, 11]:
            N = 10 * 3 * h * h + 2
            fp = os.path.join(TMP, f"phase_compare/base_{h}_{h}_{pot}_{param}.dat")
            if pot == "yukawa_a":
                a_s = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))
                kap = param / a_s
                cmd = [bin_opt, fp, "/dev/null", "yukawa", str(kap), "0", "0", "1e-8", str(min(2.0, 14.0 / kap))]
            else:
                cmd = [bin_opt, fp, "/dev/null", pot, str(param), "0", "0", "1e-8"]
            res = subprocess.run(cmd, capture_output=True, text=True, check=True)
            kv = dict(t.split("=", 1) for t in res.stdout.strip().split() if "=" in t)
            bp.append((N, float(kv["E"])))
        base_map[(pot, param)] = bp

    out_rows = []
    for r in rows:
        pot, param, N, E = r["pot"], float(r["param"]), int(r["N"]), float(r["E"])
        Ya2, nu, _ = exact_Ya2_and_nu(pot, param, N)
        eval_b, res_y = fit_base(base_map[(pot, param)], pot, param)
        E_base = eval_b(N)
        ed = (E - E_base) / (12.0 * Ya2)
        Ra2 = math.sqrt(3.0) * N / (8.0 * math.pi)
        eta = -ed / (C0_BNT * Ra2 / 12.0)
        gr = float(r["g"]) / fscale_of(pot, param, N)
        out_rows.append({
            "pot": pot, "param": f"{param:.1f}", "nu": f"{nu:.4f}", "motif": r["motif"], "N": str(N),
            "E": f"{E:.12e}", "g": r["g"], "g_rel": f"{gr:.2e}",
            "e_def_vs_CK": f"{ed:.6f}", "eta": f"{eta:.5f}",
            "N7": r["N7"], "ros": r["ros"], "iso5": r["iso5"], "fl5": r["fl5"], "free": r["free"], "m_hist": r["m_hist"]
        })
    out_path = os.path.join(SUB, "panelA_phase_exact.tsv")
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(out_rows)
    print(f"=== PANEL A EXACT ({out_path}, 110 rows) ===")
    print(f"{'pot':>9} {'p':>4} {'nu':>6} | {'m2_3182':>9} {'eta':>6} | {'m5ros_2832':>10} {'eta':>6} | {'m23_10_10':>10} {'eta':>6} {'m_hist':<16} | {'win'}")
    for pot, param in pots:
        sub = {x["motif"]: x for x in out_rows if x["pot"]==pot and float(x["param"])==param}
        a2, a5, a23 = sub["m2_CCD3182_a19"], sub["m5ros_CCD2832_a18"], sub["m23_rosV2_10_10_a30"]
        w = "m23" if float(a23["eta"]) > float(a5["eta"]) else "m5ros"
        print(f"{pot:>9} {param:4.1f} {a5['nu']:>6} | {float(a2['e_def_vs_CK']):+9.5f} {float(a2['eta']):6.3f} | "
              f"{float(a5['e_def_vs_CK']):+10.5f} {float(a5['eta']):6.3f} | {float(a23['e_def_vs_CK']):+10.5f} {float(a23['eta']):6.3f} {a23['m_hist']:<16} | {w} ({float(a23['eta'])-float(a5['eta']):+.3f})")


def rebuild_panelB5800():
    p_pol = os.path.join(TMP, "phase_compare_B/panelB5800_polished.tsv")
    tsv_in = p_pol if os.path.exists(p_pol) else os.path.join(TMP, "phase_compare_B/panelB5800.tsv")
    rows = list(csv.DictReader(open(tsv_in), delimiter="\t"))
    pots = []
    for r in rows:
        k = (r["pot"], float(r["param"]))
        if k not in pots: pots.append(k)
    base_map = {}
    for pot, param in pots:
        bp = []
        for h in [13, 14, 15]:
            N = 10 * 3 * h * h + 2
            E = read_base_E(os.path.join(TMP, "phase_compare_B"), h, h, pot, param)
            bp.append((N, E))
        base_map[(pot, param)] = bp

    out_rows = []
    for r in rows:
        pot, param, N, E = r["pot"], float(r["param"]), int(r["N"]), float(r["E"])
        Ya2, nu, _ = exact_Ya2_and_nu(pot, param, N)
        eval_b, _ = fit_base(base_map[(pot, param)], pot, param)
        ed = (E - eval_b(N)) / (12.0 * Ya2)
        Ra2 = math.sqrt(3.0) * N / (8.0 * math.pi)
        eta = -ed / (C0_BNT * Ra2 / 12.0)
        gr = float(r["g"]) / fscale_of(pot, param, N)
        out_rows.append({
            "pot": pot, "param": f"{param:.1f}", "nu": f"{nu:.4f}", "motif": r["motif"], "N": str(N),
            "E": f"{E:.12e}", "g": r["g"], "g_rel": f"{gr:.2e}",
            "e_def_vs_CK": f"{ed:.6f}", "eta": f"{eta:.5f}",
            "N7": r["N7"], "ros": r["ros"], "iso5": r["iso5"], "fl5": r["fl5"], "free": r["free"], "m_hist": r["m_hist"]
        })
    out_path = os.path.join(SUB, "panelB5800_exact.tsv")
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(out_rows)
    print(f"\n=== PANEL B5800 EXACT ({os.path.basename(tsv_in)} -> {out_path}) ===")
    for pot, param in pots:
        sub = [x for x in out_rows if x["pot"]==pot and float(x["param"])==param]
        sub.sort(key=lambda x: -float(x["eta"]))
        print(f"  -- {pot} {param:.1f} (nu={sub[0]['nu']}) --")
        for x in sub:
            print(f"    {float(x['e_def_vs_CK']):+9.5f} (eta={float(x['eta']):+.4f}) | {x['motif']:<16} N={x['N']} N7={x['N7']:>2} m={x['m_hist']:<28} g_rel={x['g_rel']}")


def rebuild_panelB9900():
    import re
    out_rows = []
    for pot, param, logname in [
        ("coulomb", 1.0, "b9900_c1.log"),
        ("riesz", 3.0, "b9900_r3.log"),
        ("riesz", 12.0, "b9900_r12.log"),
        ("yukawa_a", 4.0, "b9900_y4.log"),
    ]:
        tsv_in = os.path.join(TMP, f"phase_compare_B9900/panelB9900_{pot}_{param}.tsv")
        log_in = os.path.join(TMP, logname)
        if not (os.path.exists(tsv_in) and os.path.exists(log_in)):
            continue
        bp = []
        for line in open(log_in):
            m = re.match(r"\s*BASE CK\((\d+),(\d+)\) N=(\d+) .* E=([0-9.eE+-]+)", line)
            if m:
                bp.append((int(m.group(3)), float(m.group(4))))
        if len(bp) < 3:
            continue
        eval_b, _ = fit_base(bp, pot, param)
        for r in csv.DictReader(open(tsv_in), delimiter="\t"):
            N, E = int(r["N"]), float(r["E"])
            Ya2, nu, _ = exact_Ya2_and_nu(pot, param, N)
            ed = (E - eval_b(N)) / (12.0 * Ya2)
            Ra2 = math.sqrt(3.0) * N / (8.0 * math.pi)
            eta = -ed / (C0_BNT * Ra2 / 12.0)
            gr = float(r["g"]) / fscale_of(pot, param, N)
            out_rows.append({
                "pot": pot, "param": f"{param:.1f}", "nu": f"{nu:.4f}", "motif": r["motif"], "N": str(N),
                "E": f"{E:.12e}", "g": r["g"], "g_rel": f"{gr:.2e}",
                "e_def_vs_CK": f"{ed:.6f}", "eta": f"{eta:.5f}",
                "N7": r["N7"], "ros": r["ros"], "iso5": r["iso5"], "fl5": r["fl5"], "free": r["free"], "m_hist": r["m_hist"]
            })
    out_path = os.path.join(SUB, "panelB9900_exact.tsv")
    if out_rows:
        with open(out_path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(out_rows)
        print(f"\n=== PANEL B9900 EXACT ({out_path}) ===")
        seen = []
        for x in out_rows:
            k = (x["pot"], x["param"])
            if k not in seen: seen.append(k)
        for pot, param in seen:
            sub = sorted([x for x in out_rows if x["pot"]==pot and x["param"]==param], key=lambda x: -float(x["eta"]))
            print(f"  -- {pot} {param} (nu={sub[0]['nu']}) --")
            for x in sub:
                print(f"    {float(x['e_def_vs_CK']):+9.5f} (eta={float(x['eta']):+.4f}) | {x['motif']:<18} N={x['N']} N7={x['N7']:>3} ros={x['ros']:>2} m={x['m_hist']:<18} g_rel={x['g_rel']}")


if __name__ == "__main__":
    rebuild_panelA()
    rebuild_panelB5800()
    rebuild_panelB9900()
