#!/usr/bin/env python3
"""
Master runner for PC-001860 C++ simulations (keeps strict single-core per script;
invoke sweep groups on at most 2 cores total).
"""
import subprocess, sys, os, re, json, time

HERE = os.path.dirname(os.path.abspath(__file__))
BIN_DIR = os.environ.get("BIN_DIR", os.path.join(HERE, "bin"))
BIN_EPM = os.path.join(BIN_DIR, "epm_2d3d")
BIN_MF  = os.path.join(BIN_DIR, "mf_epm")
OUT_DIR = os.path.join(HERE, "data")
os.makedirs(OUT_DIR, exist_ok=True)

ENV = os.environ.copy()
ENV.update({
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
})

def run_cmd(args):
    t0 = time.time()
    p = subprocess.run(args, env=ENV, capture_output=True, text=True, check=True)
    dt = time.time() - t0
    line = p.stdout.strip().splitlines()[-1]
    print(f"[{dt:5.1f}s] {line}", flush=True)
    return line

def parse_kv(line):
    d = {"raw": line}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                d[k] = float(v)
                if d[k].is_integer() and "." not in v and "e" not in v.lower():
                    d[k] = int(v)
            except ValueError:
                d[k] = v
    return d

def sweep_qs():
    """Quasistatic Sigma_y(L) for 2D (nu2=1.0 and nu2=0.70) and 3D."""
    res = {"qs2d_nu1": [], "qs2d_nu07": [], "qs3d": []}
    for nu2, key in [(1.0, "qs2d_nu1"), (0.70, "qs2d_nu07")]:
        Ls = [32, 64, 128, 256, 512] if nu2 > 0.9 else [32, 64, 128, 256]
        for L in Ls:
            seeds = [41, 42, 43] if L <= 128 else ([41, 42] if L == 256 else [41])
            seq = "2.0" if L == 512 else "4.0"
            sms = "3.0" if L == 512 else ("8.0" if L == 256 else "12.0")
            for sd in seeds:
                line = run_cmd([BIN_EPM, "qs2d", str(L), str(nu2), str(sd), seq, sms])
                res[key].append(parse_kv(line))
    for L in [16, 32, 64]:
        seeds = [41, 42, 43] if L <= 32 else [41]
        seq = "1.5" if L == 64 else "3.0"
        sms = "2.5" if L == 64 else "8.0"
        for sd in seeds:
            line = run_cmd([BIN_EPM, "qs3d", str(L), str(sd), seq, sms])
            res["qs3d"].append(parse_kv(line))
    with open(f"{OUT_DIR}/qs_results.json", "w") as f:
        json.dump(res, f, indent=2)

def sweep_3a_2d():
    """2D instantaneous EPM (nu2=1.0) across eta in {0, 0.25, 0.5, 1.0} and L in {32, 64, 128, 256, 512}."""
    res = {"flow": [], "dt_conv": [], "picard": [], "cont2d": []}
    # Main flow curves & FSS sizes
    for eta in [0.0, 0.25, 0.5, 1.0]:
        for L in [32, 64, 128, 256]:
            gdots = [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1] if L <= 128 else [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]
            for gd in gdots:
                # Choose dt = 0.1 (verified by dt_conv below!); strain scales gently so low rates stay fast
                dt = 0.1 if gd >= 3e-4 else 0.15
                s_eq = 2.0 if L >= 256 else 3.0
                s_ms = 5.0 if (L >= 256 and gd <= 1e-3) else (8.0 if L <= 128 else 6.0)
                line = run_cmd([BIN_EPM, "epm2d", str(L), "0", "0", "1.0", str(eta),
                                "1.0", "1.0", "1.0", "1.0", str(gd), str(dt), str(s_eq), str(s_ms), "42"])
                res["flow"].append(parse_kv(line))
    # One size beyond fit range: L=512 verification points for eta=0.0 and 0.5!
    for eta in [0.0, 0.5]:
        for gd in [1e-3, 3e-3, 1e-2, 3e-2]:
            line = run_cmd([BIN_EPM, "epm2d", "512", "0", "0", "1.0", str(eta),
                            "1.0", "1.0", "1.0", "1.0", str(gd), "0.1", "1.5", "3.0", "42"])
            res["flow"].append(parse_kv(line))
    # dt convergence check at L=128, eta=0.0 and 0.5
    for eta in [0.0, 0.5]:
        for dt in [0.2, 0.1, 0.05, 0.025]:
            line = run_cmd([BIN_EPM, "epm2d", "128", "0", "0", "1.0", str(eta),
                            "1.0", "1.0", "1.0", "1.0", "3e-3", str(dt), "3.0", "8.0", "42"])
            res["dt_conv"].append(parse_kv(line))
    # Picard rule cross-check at L=128, eta=0.0 and 0.5
    for eta in [0.0, 0.5]:
        for gd in [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
            line = run_cmd([BIN_EPM, "epm2d", "128", "0", "1", "1.0", str(eta),
                            "1.0", "1.0", "1.0", "1.0", str(gd), "0.1", "3.0", "6.0", "42"])
            res["picard"].append(parse_kv(line))
    # Continuous potential cusp vs smooth cross-check at L=128
    for smooth in [0, 1]:
        for gd in [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
            line = run_cmd([BIN_EPM, "cont2d", "128", str(smooth), str(gd), "0.05", "2.0", "5.0", "42"])
            res["cont2d"].append(parse_kv(line))
    with open(f"{OUT_DIR}/epm2d_inst_results.json", "w") as f:
        json.dump(res, f, indent=2)

def sweep_3a_3d():
    """3D instantaneous EPM across eta in {0, 0.25, 0.5, 1.0} and L in {16, 32, 64}."""
    res = {"flow": [], "dt_conv": []}
    for eta in [0.0, 0.25, 0.5, 1.0]:
        for L in [16, 32]:
            gdots = [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]
            for gd in gdots:
                dt = 0.1
                s_eq = 2.0
                s_ms = 6.0 if L == 16 else 4.0
                line = run_cmd([BIN_EPM, "epm3d", str(L), str(eta), str(gd), str(dt), str(s_eq), str(s_ms), "42"])
                res["flow"].append(parse_kv(line))
    # One size beyond fit range: L=64 verification for eta=0.0, 0.5, 1.0!
    for eta in [0.0, 0.5, 1.0]:
        for gd in [3e-3, 1e-2, 3e-2, 1e-1]:
            line = run_cmd([BIN_EPM, "epm3d", "64", str(eta), str(gd), "0.1", "1.5", "2.5", "42"])
            res["flow"].append(parse_kv(line))
    # 3D dt convergence at L=32, eta=0.0, 0.5
    for eta in [0.0, 0.5]:
        for dt in [0.2, 0.1, 0.05]:
            line = run_cmd([BIN_EPM, "epm3d", "32", str(eta), "1e-2", str(dt), "2.0", "4.0", "42"])
            res["dt_conv"].append(parse_kv(line))
    with open(f"{OUT_DIR}/epm3d_inst_results.json", "w") as f:
        json.dump(res, f, indent=2)

def sweep_3b_dyn():
    """
    2D Dynamic-Propagator Compressible Two-Mode EPM (all at fixed nu2=0.70 -> IDENTICAL static Sigma_y(L)!):
      mode 0: instantaneous reference (nu2=0.70)
      mode 1: massless Kelvin-Voigt (tau_V=2.0, q-independent -> z_prop=0)
      mode 2: massless diffusive substrate drag (D_T=1.0, and D_T=0.25, 4.0 crossover -> z_prop=2!)
      mode 3: massive + substrate drag (c_T=2.0, Gamma in {4.0, 0.5, 0.125} -> ell_M in {0.5, 4.0, 16.0})
      mode 4: massive + pairwise KV drag (c_T=2.0, tau_V in {0.25, 2.0, 8.0} -> ell_V in {0.5, 4.0, 16.0})
    Each key mode paired with BOTH sharp (eta=0.0) and smooth (eta=0.5, plus 1.0 for diffusive)!
    """
    res = {"inst_nu07": [], "kv": [], "diff": [], "inert_sub": [], "inert_kv": [], "dt_conv": []}
    # Mode 0 reference at nu2=0.70
    for eta in [0.0, 0.5, 1.0]:
        for L in [64, 128]:
            for gd in [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
                line = run_cmd([BIN_EPM, "epm2d", str(L), "0", "0", "0.70", str(eta),
                                "1.0", "1.0", "1.0", "1.0", str(gd), "0.1", "2.5", "6.0", "42"])
                res["inst_nu07"].append(parse_kv(line))

    # Mode 1: Massless Kelvin-Voigt (tau_V = 2.0) for eta = 0.0, 0.5, L = 64, 128
    for eta in [0.0, 0.5]:
        for L in [64, 128]:
            for gd in [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
                line = run_cmd([BIN_EPM, "epm2d", str(L), "1", "0", "0.70", str(eta),
                                "1.0", "2.0", "1.0", "1.0", str(gd), "0.1", "2.5", "6.0", "42"])
                res["kv"].append(parse_kv(line))

    # Mode 2: Massless Diffusive Substrate Drag (D_T = 1.0 across L=32,64,128,256; plus D_T=0.25, 4.0 crossover at L=128)
    for eta in [0.0, 0.5, 1.0]:
        for L in [32, 64, 128]:
            gdots = [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1] if L <= 64 else [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]
            for gd in gdots:
                s_eq = 2.0; s_ms = 5.0 if L <= 64 else 4.0
                line = run_cmd([BIN_EPM, "epm2d", str(L), "2", "0", "0.70", str(eta),
                                "1.0", "1.0", "1.0", "1.0", str(gd), "0.1", str(s_eq), str(s_ms), "42"])
                res["diff"].append(parse_kv(line))
    # L=256 check for diffusive mode at eta=0.0 and 0.5 (one size beyond 128!)
    for eta in [0.0, 0.5]:
        for gd in [3e-3, 1e-2, 3e-2]:
            line = run_cmd([BIN_EPM, "epm2d", "256", "2", "0", "0.70", str(eta),
                            "1.0", "1.0", "1.0", "1.0", str(gd), "0.1", "1.5", "3.0", "42"])
            res["diff"].append(parse_kv(line))
    # D_T crossover check at L=128, eta=0.0 and 0.5
    for D_T in [0.25, 4.0]:
        for eta in [0.0, 0.5]:
            for gd in [1e-3, 3e-3, 1e-2, 3e-2]:
                line = run_cmd([BIN_EPM, "epm2d", "128", "2", "0", "0.70", str(eta),
                                str(D_T), "1.0", "1.0", "1.0", str(gd), "0.1", "2.0", "4.0", "42"])
                res["diff"].append(parse_kv(line))

    # Mode 3: Massive + Substrate/Langevin drag (c_T=2.0, Gamma in {4.0, 0.5, 0.125} -> ell_M = 0.5, 4, 16)
    for Gam in [4.0, 0.5, 0.125]:
        for eta in [0.0, 0.5]:
            for gd in [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
                line = run_cmd([BIN_EPM, "epm2d", "128", "3", "0", "0.70", str(eta),
                                "1.0", "1.0", "2.0", str(Gam), str(gd), "0.1", "2.0", "4.0", "42"])
                res["inert_sub"].append(parse_kv(line))

    # Mode 4: Massive + Pairwise/Kelvin-Voigt drag (c_T=2.0, tau_V in {0.25, 2.0, 8.0} -> ell_V = 0.5, 4, 16)
    for tauV in [0.25, 2.0, 8.0]:
        for eta in [0.0, 0.5]:
            for gd in [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
                line = run_cmd([BIN_EPM, "epm2d", "128", "4", "0", "0.70", str(eta),
                                "1.0", str(tauV), "2.0", "1.0", str(gd), "0.1", "2.0", "4.0", "42"])
                res["inert_kv"].append(parse_kv(line))

    # dt convergence for diffusive & inertial modes at L=128
    for mode, D_T, tauV, cT, Gam in [(2, 1.0, 1.0, 1.0, 1.0), (3, 1.0, 1.0, 2.0, 0.5), (4, 1.0, 2.0, 2.0, 1.0)]:
        for dt in [0.2, 0.1, 0.05]:
            line = run_cmd([BIN_EPM, "epm2d", "128", str(mode), "0", "0.70", "0.5",
                            str(D_T), str(tauV), str(cT), str(Gam), "1e-2", str(dt), "2.0", "4.0", "42"])
            res["dt_conv"].append(parse_kv(line))

    with open(f"{OUT_DIR}/epm2d_dyn_results.json", "w") as f:
        json.dump(res, f, indent=2)

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "qs": sweep_qs()
    elif mode == "3a2d": sweep_3a_2d()
    elif mode == "3a3d": sweep_3a_3d()
    elif mode == "3bdyn": sweep_3b_dyn()
    else: raise ValueError(mode)
