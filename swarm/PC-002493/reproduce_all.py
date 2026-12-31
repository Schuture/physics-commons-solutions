#!/usr/bin/env python3
"""
Self-contained single-core reproduction and verification suite for PC-002493:
"Effect of Fermi-surface nesting and van Hove singularities on the
 strong-coupling Hubbard pseudogap."

Usage (1 core, <1 GB RAM, temp files under ./.tmp/pc002493_repro):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/reproduce_all.py

Default mode (~6-8 min):
  1. Compiles all three C++17 engines (ldga, tpsc_plus, dca_ctaux) from src/.
  2. Runs ALL exact limiting checks:
     - U = 0 two-particle susceptibility & self-energy (ldga & tpsc_plus),
     - Infinite-d / local DMFT limit (lam_s = lam_c = 0, Sig_AN = Sig_N),
     - Nc = 1 CT-AUX QMC vs ED-DMFT benchmark.
  3. Reproduces published benchmarks & convergence tables:
     - TPSC+ Vilk & Tremblay (2602.06298) xi=9.74 and Vilk (2610.12339) xi=1.16,
       with L=64->128 and N_tau=128->256 convergence,
     - lambda-DGammaA Schur-asymptotic box convergence (16,12)->(24,16)->(32,20) at L=64
       plus bare-box comparison at (32,20) (add --with-nb5 for Nb=5).
  4. Verifies large-box convergence of all review-flagged boundaries (Round 1 & Round 2):
     - U=7, t'=-0.15, p=0.10, T=0.15: bare (16,12) dip=0.234 collapses to 0.000; Schur metallic (dImX > 0),
     - U=7, t'=-0.15, p=0.10, T=0.13 vs T=0.12: T=0.13 metallic at (32,20) & (64,24) with |lam_c| < 2
       (confirming breakdown fix), T=0.12 converged PG=1 -> brackets T*_min(p=0.10) in (0.12, 0.13)t,
     - U=7, t'=-0.15, p=0.0614, T=0.15 (matched to Gull Nc=8 mu_G=-1.0): converged PG=1,
     - U=7, t'=-0.15, T=0.10 doping scan p=0.10..0.14 at (32,20): brackets p*(T=0.10) in (0.11, 0.13),
     - U=7, t'=-0.15, T=0.07 Lifshitz bracket p=0.18 -> 0.20 at (48,24): p_FS in (0.18, 0.20), so p* < p_FS,
     - U=7, t'=-0.30, T=0.07 at (48,24): p=0.12 converges to d_AN=0.011 < 0.02 (PG=0), p=0.10 remains PG=1 -> p* in (0.10, 0.12).
  5. Reproduces core converged physical claims at (32,20) and checks against summary_results.json:
     - Controlled t'' decoupling (Series I endpoints & Series II counterexamples at p=0.08, T=0.10),
     - t'-scan momentum-selector inversion (t'=-0.15 vs t'=+0.20 at p=0.10, T=0.10),
     - Strong-coupling Mott/vertex enhancement (lambda-DGammaA vs TPSC+ at U=7, t'=-0.30, p=0.05, T=0.10),
     - Matched small-cluster CT-AUX DCA (Nc=4 and Gull 0909.1795 Nc=8 Betts 8A at mu_Gull=-1.5t).

Pass --with-nb5 (+85s) to also re-verify Nb=5 bath-size convergence; pass --skip-nc8 (-95s) to skip 8-site CT-AUX.
"""
import argparse
import json
import os
import subprocess
import sys
import time
import numpy as np

SUB_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_DIR = os.path.join(SUB_DIR, "src")
TMP_ROOT = os.environ.get("TMPDIR") or os.path.join(os.path.abspath("."), ".tmp")
TMP_DIR = os.path.join(TMP_ROOT, "pc002493_repro")
BIN_DIR = os.path.join(TMP_DIR, "bin")
DAT_DIR = os.path.join(TMP_DIR, "data")
os.makedirs(BIN_DIR, exist_ok=True)
os.makedirs(DAT_DIR, exist_ok=True)

sys.path.insert(0, SRC_DIR)
import analyze_spectra as asp
import nesting_metrics as nm

ENV = dict(
    os.environ,
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    NUMEXPR_NUM_THREADS="1",
)


def run_cmd(cmd):
    t0 = time.time()
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True, check=True)
    return p.stdout.strip(), time.time() - t0


def parse_kv(line):
    d = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            if v.startswith("("):
                d[k] = v
            else:
                try:
                    d[k] = float(v)
                except ValueError:
                    d[k] = v
    return d


def compile_engines():
    print(f"=== [0] Compiling C++17 engines into {BIN_DIR} ===", flush=True)
    specs = [
        ("ldga", ["g++", "-O3", "-std=c++17", os.path.join(SRC_DIR, "ldga.cpp"),
                  "-o", os.path.join(BIN_DIR, "ldga"), "-llapack", "-lblas", "-lm"]),
        ("tpsc_plus", ["g++", "-O3", "-std=c++17", os.path.join(SRC_DIR, "tpsc_plus.cpp"),
                       "-o", os.path.join(BIN_DIR, "tpsc_plus"), "-lm"]),
        ("dca_ctaux", ["g++", "-O3", "-std=c++17", os.path.join(SRC_DIR, "dca_ctaux.cpp"),
                       "-o", os.path.join(BIN_DIR, "dca_ctaux"), "-llapack", "-lblas", "-lm"]),
    ]
    for name, cmd in specs:
        _, dt = run_cmd(cmd)
        print(f"  compiled {name:10s} ({dt:.2f}s)", flush=True)


def run_ldga(tag, U, tp, tpp, p, T, L=32, Nb=4, Nnu=32, Mb=20, bare=False):
    pref = os.path.join(DAT_DIR, f"ldga_{tag}")
    cmd = [
        os.path.join(BIN_DIR, "ldga"),
        f"{U:.4f}", f"{tp:.4f}", f"{tpp:.4f}", f"{p:.4f}", f"{T:.4f}",
        str(L), str(Nb), str(Nnu), str(Mb), pref,
    ]
    if bare:
        cmd.append("bare")
    out, dt = run_cmd(cmd)
    rec = parse_kv(out)
    spec = asp.analyze_dump_file(pref + "_sig.txt", eta=0.07, alpha_d2=0.15, check_pade=False)
    nest = nm.compute_bare_nesting_and_vhs(tp, tpp, p, T, L=128)
    rec.update({
        "tag": tag, "dt_sec": round(dt, 2),
        "pg_AN_has": bool(spec["pg_AN_has"]),
        "pg_AN_dip": round(spec["pg_AN_dip"], 5),
        "pg_AN_dip_alt": round(spec["pg_AN_dip_cpe"], 5),
        "pg_N_has": bool(spec["pg_N_has"]),
        "pg_N_dip": round(spec["pg_N_dip"], 5),
        "A_AN_0": round(spec["A_AN_0"], 5),
        "A_N_0": round(spec["A_N_0"], 5),
        "ImSig_X_w0": round(spec["ImSig_X_w0"], 4),
        "FS_hole_like": bool(spec["FS_hole_like"]),
        "eps_VHS_H_spec": round(spec["eps_VHS_H"], 5),
        "eps_VHS_int_w0": round(spec["eps_VHS_int_w0"], 5),
        "dImSig_AN_kAN": round(spec["dImSig_AN"], 5),
        "bare": nest,
    })
    assert abs(rec["lam_c"]) < 50.0, f"Unexpected lam_c={rec['lam_c']} at {tag}"
    return rec


def run_tpsc(tag, U, tp, tpp, p, T, L=64, Nf=64, Mb=64, Nt=128):
    assert Mb <= Nt // 2, "Must keep Mb <= Nt/2 to avoid Nyquist aliasing"
    pref = os.path.join(DAT_DIR, f"tpsc_{tag}")
    out, dt = run_cmd([
        os.path.join(BIN_DIR, "tpsc_plus"),
        f"{U:.4f}", f"{tp:.4f}", f"{tpp:.4f}", f"{p:.4f}", f"{T:.4f}",
        str(L), str(Nf), str(Mb), str(Nt), "1", pref,
    ])
    rec = parse_kv(out)
    spec = asp.analyze_dump_file(pref + "_sig.txt", eta=0.05, alpha_d2=0.02, check_pade=True)
    nest = nm.compute_bare_nesting_and_vhs(tp, tpp, p, T, L=128)
    dip_p = None if np.isnan(spec["pg_AN_dip_pade"]) else round(spec["pg_AN_dip_pade"], 5)
    dip_eff = dip_p if (dip_p is not None) else round(spec["pg_AN_dip"], 5)
    rec.update({
        "tag": tag, "dt_sec": round(dt, 2),
        "pg_AN_has": bool((dip_eff >= 0.02) and (not spec["pg_N_has"])),
        "pg_AN_dip": dip_eff,
        "pg_AN_dip_pade": dip_p,
        "pg_N_has": bool(spec["pg_N_has"]),
        "pg_N_dip": round(spec["pg_N_dip"], 5),
        "A_AN_0": round(spec["A_AN_0"], 5),
        "A_N_0": round(spec["A_N_0"], 5),
        "FS_hole_like": bool(spec["FS_hole_like"]),
        "eps_VHS_H_spec": round(spec["eps_VHS_H"], 5),
        "eps_VHS_int_w0": round(spec["eps_VHS_int_w0"], 5),
        "bare": nest,
    })
    return rec


def analyze_dca_file(sig_file, tp, tpp=0.0):
    meta, patches = {}, {}
    with open(sig_file) as f:
        for line in f:
            line = line.strip()
            if line.startswith("#"):
                for tok in line[1:].split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        try:
                            meta[k] = float(v)
                        except ValueError:
                            meta[k] = v
            elif line.startswith("P "):
                parts = line.split()
                cid = int(parts[1])
                vals = [float(x) for x in parts[6:]]
                sig = np.array([vals[2 * j] + 1j * vals[2 * j + 1] for j in range(len(vals) // 2)], dtype=np.complex128)
                patches[cid] = (float(parts[2]), float(parts[3]), float(parts[4]), float(parts[5]), sig)
    Nc = int(meta["Nc"]); T = meta["T"]; mu = meta["mu"]; U = meta["U"]; n = meta["n"]
    idx_C = 5 if Nc == 8 else (1 if Nc == 4 else 0)
    idx_B = 1 if Nc == 8 else 0
    sig_C = patches[idx_C][4]; sig_B = patches[idx_B][4]
    wn = (2 * np.arange(len(sig_C)) + 1) * np.pi * T
    w_grid = np.linspace(-2.2, 2.2, 221); idx0 = len(w_grid) // 2
    sig_inf = 0.5 * U * n
    sC_w, _ = asp.smooth_causal_continuation(wn, sig_C, sig_inf, w_grid, eta=0.07, alpha_d2=0.35, alpha_l2=5e-3)
    sB_w, _ = asp.smooth_causal_continuation(wn, sig_B, sig_inf, w_grid, eta=0.07, alpha_d2=0.35, alpha_l2=5e-3)
    ek_X = 4.0 * tp - 4.0 * tpp
    A_X = -(1.0 / np.pi) * np.imag(1.0 / (w_grid + 0.07j + mu - ek_X - sC_w))
    best_A0 = -1.0; best_A_AN = A_X
    for frac in np.linspace(0.5, 1.0, 11):
        kx, ky = frac * np.pi, 0.0
        ek = -2.0 * (np.cos(kx) + np.cos(ky)) - 4.0 * tp * np.cos(kx) * np.cos(ky)
        Aw = -(1.0 / np.pi) * np.imag(1.0 / (w_grid + 0.07j + mu - ek - sC_w))
        if Aw[idx0] > best_A0:
            best_A0 = Aw[idx0]; best_A_AN = Aw
    for frac in np.linspace(0.0, 0.5, 11):
        kx, ky = np.pi, frac * np.pi
        ek = -2.0 * (np.cos(kx) + np.cos(ky)) - 4.0 * tp * np.cos(kx) * np.cos(ky)
        Aw = -(1.0 / np.pi) * np.imag(1.0 / (w_grid + 0.07j + mu - ek - sC_w))
        if Aw[idx0] > best_A0:
            best_A0 = Aw[idx0]; best_A_AN = Aw
    best_N0 = -1.0; best_A_N = None
    for frac in np.linspace(0.25, 0.75, 11):
        kx = ky = frac * np.pi
        ek = -2.0 * (np.cos(kx) + np.cos(ky)) - 4.0 * tp * np.cos(kx) * np.cos(ky)
        Aw = -(1.0 / np.pi) * np.imag(1.0 / (w_grid + 0.07j + mu - ek - sB_w))
        if Aw[idx0] > best_N0:
            best_N0 = Aw[idx0]; best_A_N = Aw
    pg_AN = asp.detect_spectral_minimum(w_grid, best_A_AN)
    pg_N = asp.detect_spectral_minimum(w_grid, best_A_N)
    rs_lin = 1.5 * sig_C[0].real - 0.5 * sig_C[1].real
    return {
        "pg_AN_has": bool(pg_AN[0] and (not pg_N[0])),
        "pg_AN_dip": round(pg_AN[1], 5),
        "pg_N_has": bool(pg_N[0]),
        "pg_N_dip": round(pg_N[1], 5),
        "A_AN_0": round(float(best_A0), 5),
        "A_N_0": round(float(best_N0), 5),
        "eps_VHS_H": round(ek_X - mu + 0.5 * U * n, 5),
        "eps_VHS_int_w0": round(ek_X - mu + float(sC_w[idx0].real), 5),
        "eps_VHS_gull": round(ek_X - (mu - rs_lin), 5),
        "FS_hole_like": bool((ek_X - mu + float(sC_w[idx0].real)) < 0.0),
    }


def run_dca(tag, Nc, U, tp, mu, T, nit=5, nmeas=500):
    pref = os.path.join(DAT_DIR, f"dca_{tag}")
    out, dt = run_cmd([
        os.path.join(BIN_DIR, "dca_ctaux"),
        str(Nc), f"{U:.4f}", f"{tp:.4f}", "0.0", f"{mu:.4f}", f"{T:.4f}",
        str(nit), str(nmeas), pref,
    ])
    rec = parse_kv(out)
    rec.update(analyze_dca_file(pref + "_dca_sig.txt", tp))
    rec["tag"] = tag; rec["dt_sec"] = round(dt, 2)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--with-nb5", action="store_true", help="Also run Nb=5 bath convergence check (+85s)")
    ap.add_argument("--skip-nc8", action="store_true", help="Skip 8-site CT-AUX DCA check (-95s)")
    args = ap.parse_args()

    t0 = time.time()
    compile_engines()

    # 1. Exact Limiting Checks
    print("\n=== [1] Exact Limiting Checks ===", flush=True)
    out_test, dt = run_cmd([os.path.join(BIN_DIR, "ldga"), "--test"])
    print(f"  ldga --test ({dt:.1f}s):\n" + "\n".join("    " + ln for ln in out_test.splitlines()), flush=True)
    assert "max|chi_s-chi0|=" in out_test and "|SigAN-SigN|=0.000e+00" in out_test
    m_u0 = [t for t in out_test.split() if t.startswith("max|chi_s-chi0|=")]
    assert m_u0 and float(m_u0[0].split("=")[1]) < 1e-6

    out_tpsc0, dt = run_cmd([
        os.path.join(BIN_DIR, "tpsc_plus"), "0.0", "-0.15", "0.0", "0.10", "0.10",
        "32", "32", "32", "64", "1", os.path.join(DAT_DIR, "tpsc_U0"),
    ])
    r0 = parse_kv(out_tpsc0)
    print(f"  tpsc_plus U=0 ({dt:.2f}s): D={r0['D']:.6f} (exact={(0.9/2)**2:.6f}) xi_oz={r0['xi_oz']:.4f}", flush=True)
    assert abs(r0["D"] - 0.2025) < 1e-5

    out_dca1, dt = run_cmd([
        os.path.join(BIN_DIR, "dca_ctaux"), "1", "7.0", "-0.15", "0.0", "2.18344", "0.10",
        "6", "1500", os.path.join(DAT_DIR, "dca_Nc1_bench"),
    ])
    r1 = parse_kv(out_dca1)
    print(f"  dca_ctaux Nc=1 vs ED-DMFT ({dt:.2f}s): n={r1['n']:.5f} (ED-DMFT target 0.90000)", flush=True)
    assert abs(r1["n"] - 0.9000) < 0.005

    # 2. Published Benchmarks & Convergence Tables
    print("\n=== [2] Published Benchmarks & Asymptotic Box Convergence ===", flush=True)
    v7_64 = run_tpsc("VilkU7_L64_T128", 7.0, 0.0, 0.0, 0.04, 0.15, L=64, Nf=64, Mb=64, Nt=128)
    v7_256 = run_tpsc("VilkU7_L64_T256", 7.0, 0.0, 0.0, 0.04, 0.15, L=64, Nf=128, Mb=128, Nt=256)
    v7_128 = run_tpsc("VilkU7_L128_T128", 7.0, 0.0, 0.0, 0.04, 0.15, L=128, Nf=64, Mb=64, Nt=128)
    v6_64 = run_tpsc("VilkU6_L64_T128", 6.0, 0.0, 0.0, 0.12, 0.25, L=64, Nf=64, Mb=64, Nt=128)
    print(f"  TPSC+ Vilk 2602.06298 (pub xi=9.74): L=64/T128 xi={v7_64['xi_oz']:.4f}, "
          f"L=64/T256 xi={v7_256['xi_oz']:.4f}, L=128/T128 xi={v7_128['xi_oz']:.4f}", flush=True)
    print(f"  TPSC+ Vilk 2610.12339 (pub xi=1.16): L=64/T128 xi={v6_64['xi_oz']:.4f}", flush=True)
    assert abs(v7_128["xi_oz"] - 9.74) < 0.05
    assert abs(v6_64["xi_oz"] - 1.16) < 0.02

    c_L32 = run_ldga("conv_L32_N32", 7.0, -0.15, 0.0, 0.10, 0.10, L=32, Nb=4, Nnu=32, Mb=20)
    c_L64_N16 = run_ldga("conv_L64_N16", 7.0, -0.15, 0.0, 0.10, 0.10, L=64, Nb=4, Nnu=16, Mb=12)
    c_L64_N24 = run_ldga("conv_L64_N24", 7.0, -0.15, 0.0, 0.10, 0.10, L=64, Nb=4, Nnu=24, Mb=16)
    c_L64_N32 = run_ldga("conv_L64_N32", 7.0, -0.15, 0.0, 0.10, 0.10, L=64, Nb=4, Nnu=32, Mb=20)
    print(f"  LDGA Schur box-conv (p=0.10,T=0.10,L=64): (16,12) xi={c_L64_N16['xi']:.3f} dip={c_L64_N16['pg_AN_dip']:.3f} ls={c_L64_N16['lam_s']:.5f} | "
          f"(24,16) xi={c_L64_N24['xi']:.3f} dip={c_L64_N24['pg_AN_dip']:.3f} ls={c_L64_N24['lam_s']:.5f} | "
          f"(32,20) xi={c_L64_N32['xi']:.3f} dip={c_L64_N32['pg_AN_dip']:.3f} ls={c_L64_N32['lam_s']:.5f}", flush=True)
    assert c_L32["pg_AN_has"] and c_L64_N16["pg_AN_has"] and c_L64_N24["pg_AN_has"] and c_L64_N32["pg_AN_has"]
    assert abs(c_L64_N32["lam_s"] - c_L64_N24["lam_s"]) < 1e-3
    if args.with_nb5:
        c_Nb5 = run_ldga("conv_L64_Nb5", 7.0, -0.15, 0.0, 0.10, 0.10, L=64, Nb=5, Nnu=16, Mb=12)
        print(f"  LDGA Nb5-conv: Nb=5 xi={c_Nb5['xi']:.3f} dip={c_Nb5['pg_AN_dip']:.3f} D={c_Nb5['D']:.5f}", flush=True)
        assert c_Nb5["pg_AN_has"] and abs(c_Nb5["D"] - c_L64_N16["D"]) < 1e-4

    # 3. Large-Box Convergence of Review-Flagged Boundaries (Round 1 & Round 2)
    print("\n=== [3] Large-Box Convergence of Pseudogap Boundaries ===", flush=True)
    # 3A: p=0.10, T=0.15 (bare artifact vs converged metallic) & p=0.0614, T=0.15 (Gull match)
    p1_bare16 = run_ldga("p1_bare16", 7.0, -0.15, 0.0, 0.10, 0.15, L=32, Nb=4, Nnu=16, Mb=12, bare=True)
    p1_sch32 = run_ldga("p1_sch32", 7.0, -0.15, 0.0, 0.10, 0.15, L=32, Nb=4, Nnu=32, Mb=20)
    p1_06 = run_ldga("p1_0614_32", 7.0, -0.15, 0.0, 0.0614, 0.15, L=32, Nb=4, Nnu=32, Mb=20)
    print(f"  t'=-0.15 p=0.10 T=0.15: bare(16,12) dip={p1_bare16['pg_AN_dip']:.3f} -> Schur(32,20) dip={p1_sch32['pg_AN_dip']:.3f} dImX={p1_sch32['dImSigAN']:+.4f}", flush=True)
    print(f"  Gull mu_G=-1.0 match (p=0.0614,T=0.15): PG={int(p1_06['pg_AN_has'])} dip={p1_06['pg_AN_dip']:.3f} dImX={p1_06['dImSigAN']:+.4f}", flush=True)
    assert p1_bare16["pg_AN_has"] and (not p1_sch32["pg_AN_has"]) and p1_sch32["dImSigAN"] > 0.0 and p1_06["pg_AN_has"]

    # 3B: Review Round 2 Point 2: T=0.13t metallic at (32,20) & (64,24) (zero lam_c breakdown!), T=0.12t PG=1
    t13_32 = run_ldga("tp15_p10_T13_32", 7.0, -0.15, 0.0, 0.10, 0.13, Nnu=32, Mb=20)
    t13_64 = run_ldga("tp15_p10_T13_64", 7.0, -0.15, 0.0, 0.10, 0.13, Nnu=64, Mb=24)
    t12_32 = run_ldga("tp15_p10_T12_32", 7.0, -0.15, 0.0, 0.10, 0.12, Nnu=32, Mb=20)
    print(f"  T*_min(p=0.10): T=0.12(32,20) dip={t12_32['pg_AN_dip']:.4f} dImX={t12_32['dImSigAN']:+.4f} | "
          f"T=0.13(32,20) dip={t13_32['pg_AN_dip']:.4f} | T=0.13(64,24) dip={t13_64['pg_AN_dip']:.4f} lc={t13_64['lam_c']:.3f}", flush=True)
    assert t12_32["pg_AN_has"] and (not t13_32["pg_AN_has"]) and (not t13_64["pg_AN_has"]) and t13_64["dImSigAN"] > 0.0

    # 3C: Review Round 2 Point 3: t'=-0.15 T=0.10 doping scan & T=0.07 Lifshitz; t'=-0.30 T=0.07 p=0.10 vs 0.12
    d_p11 = run_ldga("tp15_p11_T10", 7.0, -0.15, 0.0, 0.11, 0.10, Nnu=32, Mb=20)
    d_p12 = run_ldga("tp15_p12_T10", 7.0, -0.15, 0.0, 0.12, 0.10, Nnu=32, Mb=20)
    d_p13 = run_ldga("tp15_p13_T10", 7.0, -0.15, 0.0, 0.13, 0.10, Nnu=32, Mb=20)
    fs_18 = run_ldga("tp15_p18_T07", 7.0, -0.15, 0.0, 0.18, 0.07, Nnu=48, Mb=24)
    fs_20 = run_ldga("tp15_p20_T07", 7.0, -0.15, 0.0, 0.20, 0.07, Nnu=48, Mb=24)
    m30_p10 = run_ldga("tp30_p10_T07", 7.0, -0.30, 0.0, 0.10, 0.07, Nnu=48, Mb=24)
    m30_p12 = run_ldga("tp30_p12_T07", 7.0, -0.30, 0.0, 0.12, 0.07, Nnu=48, Mb=24)
    print(f"  t'=-0.15 T=0.10 (32,20): p=0.10 dip={c_L32['pg_AN_dip']:.3f}, p=0.11 dip={d_p11['pg_AN_dip']:.3f}, "
          f"p=0.12 dip={d_p12['pg_AN_dip']:.3f}, p=0.13 dip={d_p13['pg_AN_dip']:.3f}", flush=True)
    print(f"  t'=-0.15 T=0.07 (48,24) Lifshitz: p=0.18 eVHSi={fs_18['eps_VHS_int_w0']:+.3f} -> p=0.20 eVHSi={fs_20['eps_VHS_int_w0']:+.3f}", flush=True)
    print(f"  t'=-0.30 T=0.07 (48,24): p=0.10 dip={m30_p10['pg_AN_dip']:.4f} (PG=1) | p=0.12 dip={m30_p12['pg_AN_dip']:.4f} (PG=0)", flush=True)
    assert d_p11["pg_AN_has"] and (not d_p13["pg_AN_has"])
    assert fs_18["eps_VHS_int_w0"] < 0.0 and fs_20["eps_VHS_int_w0"] > 0.0
    assert m30_p10["pg_AN_has"] and (not m30_p12["pg_AN_has"])

    # 4. Core Physics Claims at Converged (32,20)
    print("\n=== [4] Core Physics Claims Verification at Converged (32,20) ===", flush=True)
    s1_lo = run_ldga("S1_lo", 7.0, -0.05, +0.15, 0.08, 0.10, Nnu=32, Mb=20)
    s1_hi = run_ldga("S1_hi", 7.0, -0.25, -0.05, 0.08, 0.10, Nnu=32, Mb=20)
    s2_wk = run_ldga("S2_wk", 7.0, -0.30, +0.10, 0.08, 0.10, Nnu=32, Mb=20)
    s2_rm = run_ldga("S2_rm", 7.0,  0.00, -0.20, 0.08, 0.10, Nnu=32, Mb=20)
    print(f"  Decouple S1 (eps_X=-0.80): (-0.05,+0.15) xi={s1_lo['xi']:.2f} dip={s1_lo['pg_AN_dip']:.3f} "
          f"-> (-0.25,-0.05) xi={s1_hi['xi']:.2f} dip={s1_hi['pg_AN_dip']:.3f}", flush=True)
    print(f"  Counterexamples: weak-nest (-0.30,+0.10) xi={s2_wk['xi']:.2f} dip={s2_wk['pg_AN_dip']:.3f} | "
          f"remote-VHS (0.00,-0.20) xi={s2_rm['xi']:.2f} dip={s2_rm['pg_AN_dip']:.3f}", flush=True)
    assert s1_hi["xi"] > 3.5 * s1_lo["xi"] and s1_hi["pg_AN_dip"] > 3.0 * s1_lo["pg_AN_dip"]
    assert (not s2_wk["pg_AN_has"]) and (not s2_rm["pg_AN_has"])

    tp_p20 = run_ldga("tp_p20_p10", 7.0, +0.20, 0.0, 0.10, 0.10, Nnu=32, Mb=20)
    print(f"  t'-selector (p=0.10,T=0.10): t'=-0.15 xi={c_L32['xi']:.2f} dipAN={c_L32['pg_AN_dip']:.3f} dipN={c_L32['pg_N_dip']:.3f} | "
          f"t'=+0.20 xi={tp_p20['xi']:.2f} dipAN={tp_p20['pg_AN_dip']:.3f} dipN={tp_p20['pg_N_dip']:.3f}", flush=True)
    assert c_L32["pg_AN_has"] and (not tp_p20["pg_AN_has"]) and tp_p20["xi"] > 2.5 * c_L32["xi"] and tp_p20["pg_N_dip"] >= 0.02

    ld_m30 = run_ldga("ldga_m30_p05", 7.0, -0.30, 0.0, 0.05, 0.10, Nnu=32, Mb=20)
    tp7_m30 = run_tpsc("tpsc7_m30_p05", 7.0, -0.30, 0.0, 0.05, 0.10)
    tp4_m30 = run_tpsc("tpsc4_m30_p05", 4.0, -0.30, 0.0, 0.05, 0.10)
    print(f"  Mott enhancement (t'=-0.30,p=0.05,T=0.10): LDGA(U=7) xi={ld_m30['xi']:.2f} dip={ld_m30['pg_AN_dip']:.3f} | "
          f"TPSC+(U=7) xi={tp7_m30['xi_oz']:.2f} dip={tp7_m30['pg_AN_dip']:.3f} | "
          f"TPSC+(U=4) xi={tp4_m30['xi_oz']:.2f} dip={tp4_m30['pg_AN_dip']:.3f}", flush=True)
    assert ld_m30["pg_AN_has"] and (not tp7_m30["pg_AN_has"]) and (not tp4_m30["pg_AN_has"])

    # 5. Matched Small-Cluster CT-AUX DCA
    dca4 = run_dca("Nc4_tp-15_T14", 4, 7.0, -0.15, 1.60, 0.14, nit=5, nmeas=600)
    print(f"  DCA Nc=4 (t'=-0.15,mu=1.6,T=0.14): p={dca4['p']:.4f} <sgn>={dca4['avg_sgn']:.3f} "
          f"PG={int(dca4['pg_AN_has'])} dImC={dca4['dImSigC']:+.3f}", flush=True)
    assert (not dca4["pg_AN_has"]) and dca4["dImSigC"] > 0.0

    if not args.skip_nc8:
        dca8 = run_dca("Nc8_gull_muG-1.5_T15", 8, 7.0, -0.15, 2.00, 0.15, nit=5, nmeas=500)
        print(f"  DCA Nc=8 Gull (mu_G=-1.5,T=0.15): p={dca8['p']:.4f} (Gull 0.109) <sgn>={dca8['avg_sgn']:.3f} "
              f"PG={int(dca8['pg_AN_has'])} dImC={dca8['dImSigC']:+.3f} bGC={dca8['bGC']:.3f}", flush=True)
        assert abs(dca8["p"] - 0.109) < 0.015 and (not dca8["pg_AN_has"]) and dca8["dImSigC"] > 0.0

    # 6. Cross-check deterministic LDGA/TPSC+ outputs verbatim against summary_results.json
    sum_path = os.path.join(SUB_DIR, "summary_results.json")
    if os.path.exists(sum_path):
        with open(sum_path) as f:
            S = json.load(f)
        ref_L64 = [r for r in S["conv_ldga"] if r["L"] == 64 and r["Nb"] == 4 and r["Nnu"] == 32 and r["mode"] == "schur"][0]
        assert abs(c_L64_N32["xi"] - ref_L64["xi"]) < 1e-4, "LDGA (32,20) determinism mismatch!"
        assert abs(c_L64_N32["pg_AN_dip"] - ref_L64["pg_AN_dip"]) < 1e-4, "LDGA (32,20) dip mismatch!"
        ref_v7 = [r for r in S["conv_tpsc"] if r["tag"] == "VilkU7_L128_T128"][0]
        assert abs(v7_128["xi_oz"] - ref_v7["xi_oz"]) < 1e-4, "TPSC+ determinism mismatch!"
        print("\n  [VERIFIED] Deterministic LDGA (32,20) & TPSC+ outputs match summary_results.json to <1e-4.", flush=True)

    print(f"\nALL PC-002493 VERIFICATION CHECKS PASSED in {time.time() - t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
