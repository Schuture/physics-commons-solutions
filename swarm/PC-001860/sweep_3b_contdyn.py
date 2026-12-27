#!/usr/bin/env python3
"""
Clean Pillar 3b sweep (resumable): Variational 2D Dynamic-Propagator Continuous-Potential EPM
(cusp smooth=0 [eta=0] vs C^1 sinusoidal smooth=1 [eta=1/2], all at fixed nu2=0.70):
  - Mode 0: Instantaneous Eshelby (L=32, 64, 128 + L=256 verification)
  - Mode 1: Massless Kelvin-Voigt (tau_V=1.0, L=64 + L=128 verification)
  - Mode 2: Massless Diffusive Substrate Drag (D_T=0.5 FSS L=32,64,128,256; plus D_T in {0.02,0.05,0.2,1.0,4.0} at L=64 & L=128 check)
  - Mode 3: Massive + Substrate/Langevin Drag (c_T=0.5, Gamma in {2.0, 0.125, 0.02} -> ell_M in {0.25, 4, 25} at L=64 & L=128 check)
  - Mode 4: Massive + Pairwise KV Drag (c_T=0.5, tau_V in {0.05, 0.5, 4.0} -> ell_V in {0.025, 0.25, 2.0} at L=64 & L=128 check)
  - Quasistatic Sigma_y(L) + avalanche stats (S2/S ~ L^{d_f}, T2/T ~ L^z)
  - dt-halving convergence (dt = 0.1, 0.05, 0.025) & Pillar 2 impulse Green's function archive.
"""
import subprocess, os, json, time

HERE    = os.path.dirname(os.path.abspath(__file__))
BIN_DIR = os.environ.get("BIN_DIR", os.path.join(HERE, "bin"))
BIN_DYN = os.path.join(BIN_DIR, "epm_dyn_cont")
BIN_IMP = os.path.join(BIN_DIR, "epm_2d3d")
OUT     = os.path.join(HERE, "data", "epm2d_contdyn_results.json")
ENV     = os.environ.copy()
ENV.update({
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1", "NUMEXPR_NUM_THREADS": "1",
})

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

def run_cmd(args, all_lines=False):
    t0 = time.time()
    p = subprocess.run(args, env=ENV, capture_output=True, text=True, check=True)
    dt = time.time() - t0
    lines = p.stdout.strip().splitlines()
    print(f"[{dt:5.1f}s] {lines[-1]}", flush=True)
    if all_lines:
        return [parse_kv(ln) for ln in lines]
    return parse_kv(lines[-1])

if os.path.exists(OUT):
    with open(OUT) as f:
        res = json.load(f)
else:
    res = {}
for k in ["impulse", "qs_cont", "mode0", "mode1", "mode2_fss", "mode2_DT", "mode3", "mode4", "dt_conv"]:
    res.setdefault(k, [])

def save():
    with open(OUT, "w") as f:
        json.dump(res, f, indent=2)

# 0. Pillar 2 Impulse Green's Function verification archive (L=64, nu2=0.70, modes 1-4)
if not res["impulse"]:
    for mode, DT, tauV, cT, Gam in [
        (1, 1.0, 2.0, 1.0, 1.0),
        (2, 1.0, 1.0, 1.0, 1.0),
        (3, 1.0, 1.0, 2.0, 0.5),
        (4, 1.0, 2.0, 2.0, 1.0),
    ]:
        res["impulse"].extend(run_cmd([BIN_IMP, "impulse", "64", str(mode), "0.70",
                                       str(DT), str(tauV), str(cT), str(Gam), "0.05"], all_lines=True))
    save()

# 1. Mode 0 (Instantaneous): L=32, 64, 128 + L=256 verification (smooth=0 & 1)
if not res["mode0"]:
    for sm in [0, 1]:
        for L in [32, 64, 128]:
            gdots = [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1] if L <= 64 else [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]
            for gd in gdots:
                sms = 5.0 if L <= 64 else 3.5
                res["mode0"].append(run_cmd([BIN_DYN, "contdyn2d", str(L), "0", str(sm), "0.70",
                                             "1.0", "1.0", "1.0", "1.0", str(gd), "0.05", "2.0", str(sms), "42"]))
        for gd in [3e-3, 1e-2, 3e-2]:
            res["mode0"].append(run_cmd([BIN_DYN, "contdyn2d", "256", "0", str(sm), "0.70",
                                         "1.0", "1.0", "1.0", "1.0", str(gd), "0.05", "2.0", "3.0", "42"]))
    save()

# 2. Mode 1 (Massless Kelvin-Voigt, tau_V=1.0): L=64 full + L=128 check (smooth=0 & 1)
if not res["mode1"]:
    for sm in [0, 1]:
        for gd in [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
            res["mode1"].append(run_cmd([BIN_DYN, "contdyn2d", "64", "1", str(sm), "0.70",
                                         "1.0", "1.0", "1.0", "1.0", str(gd), "0.05", "2.0", "5.0", "42"]))
        for gd in [3e-3, 1e-2, 3e-2, 1e-1]:
            res["mode1"].append(run_cmd([BIN_DYN, "contdyn2d", "128", "1", str(sm), "0.70",
                                         "1.0", "1.0", "1.0", "1.0", str(gd), "0.05", "2.0", "3.5", "42"]))
    save()

# 3. Mode 2 (Massless Diffusive Substrate Drag, D_T=0.5): FSS L=32, 64, 128 + L=256 check (smooth=0 & 1)
if not res["mode2_fss"]:
    for sm in [0, 1]:
        for L in [32, 64, 128]:
            gdots = [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1] if L <= 64 else [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]
            for gd in gdots:
                sms = 5.0 if L <= 64 else 3.5
                res["mode2_fss"].append(run_cmd([BIN_DYN, "contdyn2d", str(L), "2", str(sm), "0.70",
                                                 "0.5", "1.0", "1.0", "1.0", str(gd), "0.05", "2.0", str(sms), "42"]))
        for gd in [3e-3, 1e-2, 3e-2]:
            res["mode2_fss"].append(run_cmd([BIN_DYN, "contdyn2d", "256", "2", str(sm), "0.70",
                                             "0.5", "1.0", "1.0", "1.0", str(gd), "0.05", "2.0", "3.0", "42"]))
    save()

# 4. Mode 2 D_T crossover & overdamped elastic-decoupling non-monotonicity: L=64 full + L=128 check
if not res["mode2_DT"]:
    for sm in [0, 1]:
        for DT in [0.02, 0.05, 0.2, 1.0, 4.0]:
            for gd in [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
                res["mode2_DT"].append(run_cmd([BIN_DYN, "contdyn2d", "64", "2", str(sm), "0.70",
                                                str(DT), "1.0", "1.0", "1.0", str(gd), "0.05", "2.0", "4.0", "42"]))
        for DT in [0.02, 0.2]:
            for gd in [3e-3, 1e-2, 3e-2, 1e-1]:
                res["mode2_DT"].append(run_cmd([BIN_DYN, "contdyn2d", "128", "2", str(sm), "0.70",
                                                str(DT), "1.0", "1.0", "1.0", str(gd), "0.05", "2.0", "3.5", "42"]))
    save()

# 5. Mode 3 (Massive + Substrate/Langevin Drag, c_T=0.5, Gamma in {2.0, 0.125, 0.02} -> ell_M in {0.25, 4, 25})
if not res["mode3"]:
    for sm in [0, 1]:
        for Gam in [2.0, 0.125, 0.02]:
            gdots = [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1] if (Gam == 0.02 and sm == 1) else [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]
            for gd in gdots:
                res["mode3"].append(run_cmd([BIN_DYN, "contdyn2d", "64", "3", str(sm), "0.70",
                                             "1.0", "1.0", "0.5", str(Gam), str(gd), "0.05", "2.0", "4.0" if gd >= 1e-3 else "3.5", "42"]))
        for gd in ([3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1] if sm == 1 else [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]):
            res["mode3"].append(run_cmd([BIN_DYN, "contdyn2d", "128", "3", str(sm), "0.70",
                                         "1.0", "1.0", "0.5", "0.02", str(gd), "0.05", "2.0", "3.5" if gd >= 1e-3 else "3.0", "42"]))
        for gd in [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
            res["mode3"].append(run_cmd([BIN_DYN, "contdyn2d", "256", "3", str(sm), "0.70",
                                         "1.0", "1.0", "0.5", "0.02", str(gd), "0.05", "2.0", "3.0", "42"]))
    save()

# 6. Mode 4 (Massive + Pairwise KV Drag, c_T=0.5, tau_V in {0.05, 0.5, 4.0} -> ell_V in {0.025, 0.25, 2.0})
if not res["mode4"]:
    for sm in [0, 1]:
        for tauV in [0.05, 0.5, 4.0]:
            gdots = [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1] if tauV == 0.05 else [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]
            for gd in gdots:
                res["mode4"].append(run_cmd([BIN_DYN, "contdyn2d", "64", "4", str(sm), "0.70",
                                             "1.0", str(tauV), "0.5", "1.0", str(gd), "0.05", "2.0", "4.0" if gd >= 1e-3 else "3.5", "42"]))
        for gd in [3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
            res["mode4"].append(run_cmd([BIN_DYN, "contdyn2d", "128", "4", str(sm), "0.70",
                                         "1.0", "0.05", "0.5", "1.0", str(gd), "0.05", "2.0", "3.5" if gd >= 1e-3 else "3.0", "42"]))
        for gd in [3e-3, 1e-2, 3e-2, 1e-1]:
            res["mode4"].append(run_cmd([BIN_DYN, "contdyn2d", "128", "4", str(sm), "0.70",
                                         "1.0", "4.0", "0.5", "1.0", str(gd), "0.05", "2.0", "3.5", "42"]))
        for gd in [1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
            res["mode4"].append(run_cmd([BIN_DYN, "contdyn2d", "256", "4", str(sm), "0.70",
                                         "1.0", "0.05", "0.5", "1.0", str(gd), "0.05", "2.0", "3.0", "42"]))
    save()

# 7. dt-halving convergence at L=128 (gdot=1e-2) across Modes 0, 2, 3, 4 (smooth=0 & 1)
if not res["dt_conv"]:
    for sm in [0, 1]:
        for mode, DT, tauV, cT, Gam in [
            (0, 1.0, 1.0, 1.0, 1.0),
            (2, 0.5, 1.0, 1.0, 1.0),
            (3, 1.0, 1.0, 0.5, 0.125),
            (4, 1.0, 0.5, 0.5, 1.0),
        ]:
            for dt in [0.1, 0.05, 0.025]:
                res["dt_conv"].append(run_cmd([BIN_DYN, "contdyn2d", "128", str(mode), str(sm), "0.70",
                                               str(DT), str(tauV), str(cT), str(Gam), "1e-2", str(dt), "2.0", "3.5", "42"]))
    save()

# 8. Quasistatic Sigma_y(L) + avalanche stats (L=32, 64, 128 for smooth=0; L=32, 64 for smooth=1; inertial L=64)
if not res["qs_cont"]:
    for L, sms in [(32, 4.0), (64, 3.0), (128, 1.5)]:
        res["qs_cont"].append(run_cmd([BIN_DYN, "qscont2d", str(L), "0", "0", "0.70",
                                       "1.0", "1.0", "1.0", "1.0", "0.0", "0.05", "2.0", str(sms), "42"]))
        res["qs_cont"].append(run_cmd([BIN_DYN, "qscont2d", str(L), "1", "0", "0.70",
                                       "1.0", "1.0", "1.0", "1.0", "0.0", "0.05", "2.0", str(sms), "42"]))
        res["qs_cont"].append(run_cmd([BIN_DYN, "qscont2d", str(L), "2", "0", "0.70",
                                       "0.5", "1.0", "1.0", "1.0", "0.0", "0.05", "2.0", str(sms), "42"]))
    save()
    for L, sms in [(32, 3.0), (64, 2.0)]:
        res["qs_cont"].append(run_cmd([BIN_DYN, "qscont2d", str(L), "0", "1", "0.70",
                                       "1.0", "1.0", "1.0", "1.0", "0.0", "0.05", "2.0", str(sms), "42"]))
        res["qs_cont"].append(run_cmd([BIN_DYN, "qscont2d", str(L), "2", "1", "0.70",
                                       "0.5", "1.0", "1.0", "1.0", "0.0", "0.05", "2.0", str(sms), "42"]))
    for L, sms in [(32, 3.0), (64, 2.5), (128, 1.5)]:
        res["qs_cont"].append(run_cmd([BIN_DYN, "qscont2d", str(L), "3", "0", "0.70",
                                       "1.0", "1.0", "0.5", "0.02", "0.0", "0.05", "2.0", str(sms), "42"]))
        res["qs_cont"].append(run_cmd([BIN_DYN, "qscont2d", str(L), "4", "0", "0.70",
                                       "1.0", "0.05", "0.5", "1.0", "0.0", "0.05", "2.0", str(sms), "42"]))
    save()
print("DONE sweep_3b_contdyn!", flush=True)
