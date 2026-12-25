"""Linear-amplitude (a_w=0.01) single-mover sinusoidal & square-wave damping rate
vs wavenumber k_w, testing analytic scaling k_w^(1/3) vs k_w^(1/2) vs k_w^(2/3) vs k_w^1
in the strict perturbative regime (a_w << 1, so no self-intersections or nonlinearities)."""
import json, math, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loop_analysis import load_brxn
from exp2_damping_scaling import make_kt_wiggle, measure_damping

def main():
    lib = load_brxn(".tmp/PC-002468/libbrxn_opt.so")
    rows = []
    # 1. Truly linear A-only sinusoidal wiggles on smooth KT(0.1, pi/2)
    print("=== Linear A-only sinusoid (a_w=0.01) ===")
    for kw, sub in [(2, 16), (4, 8), (8, 8), (16, 4), (16, 8), (32, 4), (64, 4)]:
        Nk = 2 * kw
        # Create A-only sin wave manually
        N_seg = Nk * sub
        v = (np.arange(N_seg) + 0.5) * (2*math.pi / N_seg)
        from exp2_damping_scaling import kt_unit_and_perp
        from loop_analysis import enforce_closure
        Ap0, Bp0, eA, eB = kt_unit_and_perp(0.1, math.pi/2, v)
        sA = np.sin(kw * v); sB = np.zeros_like(sA)
        aw = 0.01
        Ap = Ap0 + (aw * sA)[:, None] * eA
        Ap /= np.linalg.norm(Ap, axis=1, keepdims=True)
        da, db = enforce_closure((2*math.pi/N_seg)*Ap, (2*math.pi/N_seg)*Bp0)
        r = measure_damping(lib, da, db, Ap0, Bp0, eA, eB, sA, sB, aw)
        # Note measure_damping returns rate_s_A specifically (B has 0 amp)
        r.update({"family": "sin_Aonly_lin", "kw": kw, "subdiv": sub})
        rows.append(r)
        print(f"  sin_A kw={kw:2d} sub={sub:2d} (N={N_seg:3d}): rateA={r['rate_s_A']:8.3f} G={r['Gamma']:7.3f} (ex={r['Gamma_excess']:+.4f}) t={r['t_s']:.2f}s", flush=True)

    # 2. Also test a_w = 0.01, 0.05, 0.15, 0.30 at kw=16 to check amplitude dependence (linear vs quadratic!)
    print("=== Amplitude scan at kw=16, sub=4 (A-only sin) ===")
    for aw in [0.003, 0.01, 0.03, 0.10, 0.15, 0.30]:
        kw, sub = 16, 4
        N_seg = 2 * kw * sub
        v = (np.arange(N_seg) + 0.5) * (2*math.pi / N_seg)
        Ap0, Bp0, eA, eB = kt_unit_and_perp(0.1, math.pi/2, v)
        sA = np.sin(kw * v); sB = np.zeros_like(sA)
        Ap = Ap0 + (aw * sA)[:, None] * eA
        Ap /= np.linalg.norm(Ap, axis=1, keepdims=True)
        da, db = enforce_closure((2*math.pi/N_seg)*Ap, (2*math.pi/N_seg)*Bp0)
        r = measure_damping(lib, da, db, Ap0, Bp0, eA, eB, sA, sB, aw)
        r.update({"family": "sin_amp_scan", "kw": kw, "subdiv": sub})
        rows.append(r)
        print(f"  amp aw={aw:.3f}: rateA={r['rate_s_A']:8.3f} ex={r['Gamma_excess']:+.5f} ex/aw^2={r['Gamma_excess']/aw**2:+.2f}", flush=True)

    with open(".tmp/PC-002468/exp2_linear_sin.json", "w") as f:
        json.dump(rows, f, indent=2)
    print("Saved .tmp/PC-002468/exp2_linear_sin.json")

if __name__ == "__main__":
    main()
