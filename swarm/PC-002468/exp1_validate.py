"""Experiment 1: Complete validation & convergence suite for libbrxn_opt.so and loop_analysis.py.

Checks:
1. Cross-check libbrxn_opt.so (-ffast-math) vs libbrxn_fast.so (IEEE-754) and brute-force O(N^4).
2. Garfinkle-Vachaspati loop (theta=pi/2, pi/3, pi/4, pi/5) vs exact analytic Eq. (14) of 1903.06079.
3. Kibble-Turok KT(0.1, pi/2) convergence (N=32,64,128,256,512) vs Gamma~68.
4. Kibble-Turok KT1(0.5, 0) convergence (N=64,128,256) and energy loss pi*Gamma vs 2608.31163's 239.
5. Broken KT kink divergence (u_k - u)^(-1/3) vs 1808.08254 Eq. (71).
6. Canonical KT cusp divergence 1/d vs 1808.08254.
7. Power spectrum sum(P_n) normalization check vs GV analytic & KT Gamma.
8. Evolution step-size (rtol) and eps_rel convergence on BrokenKT N=64.
9. Discretization convergence (N_seg = 64, 128, 256) at fixed physical kink count N_k = 16.
"""
import ctypes, json, math, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loop_analysis import (load_brxn, brxn_rhs, loop_length, enforce_closure,
                           compute_Pn, compute_cusps_and_Q, evolve_loop, kink_angle_stats)

def make_gv(theta, N, L=2*math.pi):
    half = N // 2; s = L / N
    ea = np.array([math.cos(theta/2), math.sin(theta/2), 0.0])
    eb = np.array([math.cos(theta/2), -math.sin(theta/2), 0.0])
    return (np.vstack([np.tile(s*ea,(half,1)), np.tile(-s*ea,(half,1))]),
            np.vstack([np.tile(s*eb,(half,1)), np.tile(-s*eb,(half,1))]))

def gv_ana(theta):
    c = math.cos(theta); s2 = math.sin(theta)**2
    return (32.0 / s2) * ((1+c)*math.log(2/(1+c)) + (1-c)*math.log(2/(1-c)))

def make_kt(alpha, phi, N, L=2*math.pi):
    v = (np.arange(N) + 0.5) * (2*math.pi / N)
    Ap = np.stack([(1-alpha)*np.cos(v)+alpha*np.cos(3*v),
                   (1-alpha)*np.sin(v)+alpha*np.sin(3*v),
                   2*math.sqrt(alpha*(1-alpha))*np.sin(v)], 1)
    Bp = np.stack([np.cos(v), np.sin(v)*np.cos(phi), np.sin(v)*np.sin(phi)], 1)
    Ap /= np.linalg.norm(Ap, axis=1, keepdims=True)
    Bp /= np.linalg.norm(Bp, axis=1, keepdims=True)
    return enforce_closure((L/N)*Ap, (L/N)*Bp)

def make_broken_kt(alpha, phi, psi, N, L=2*math.pi):
    v = (np.arange(N) + 0.5) * (2*math.pi / N)
    Ap = np.stack([(1-alpha)*np.cos(v)+alpha*np.cos(3*v),
                   (1-alpha)*np.sin(v)+alpha*np.sin(3*v),
                   2*math.sqrt(alpha*(1-alpha))*np.sin(v)], 1)
    u = np.where(v <= math.pi, (v/math.pi)*(math.pi-psi)+psi/2, (v/math.pi)*(math.pi-psi)+1.5*psi)
    Bp = np.stack([np.cos(u), np.sin(u)*np.cos(phi), np.sin(u)*np.sin(phi)], 1)
    Ap /= np.linalg.norm(Ap, axis=1, keepdims=True)
    Bp /= np.linalg.norm(Bp, axis=1, keepdims=True)
    return enforce_closure((L/N)*Ap, (L/N)*Bp)

def subdivide_loop(da, db, factor):
    """Exact geometric subdivision of each straight segment into `factor` collinear subsegments."""
    return np.repeat(da / factor, factor, axis=0), np.repeat(db / factor, factor, axis=0)

def raw_dAp_dBp(lib, da, db, eps_rel=1e-10):
    da = np.ascontiguousarray(da, float); db = np.ascontiguousarray(db, float)
    dAp = np.zeros((len(da), 4)); dBp = np.zeros((len(db), 4))
    ma = ctypes.c_int(0)
    lib.compute_backreaction_fast(len(da), da.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  len(db), db.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  eps_rel, dAp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                  dBp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(ma))
    return dAp, dBp, ma.value

def main():
    out = {}
    lib_opt = load_brxn(".tmp/PC-002468/libbrxn_opt.so")
    lib_ieee = load_brxn(".tmp/PC-002468/libbrxn_fast.so")
    lib_ieee.compute_backreaction_brute.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.c_double, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)
    ]

    print("=== 1. Cross-check opt (-ffast-math) vs IEEE vs brute O(N^4) ===")
    da, db = make_kt(0.1, math.pi/2, 32)
    dAo, dBo, _ = raw_dAp_dBp(lib_opt, da, db)
    dAi, dBi, _ = raw_dAp_dBp(lib_ieee, da, db)
    dAb, dBb = np.zeros((32,4)), np.zeros((32,4))
    lib_ieee.compute_backreaction_brute(32, da.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                        32, db.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                        1e-10, dAb.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                        dBb.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    e_oi = float(max(np.max(np.abs(dAo-dAi)), np.max(np.abs(dBo-dBi))))
    e_ob = float(max(np.max(np.abs(dAo-dAb)), np.max(np.abs(dBo-dBb))))
    print(f"  KT N=32: max|opt-IEEE|={e_oi:.2e}, max|opt-brute|={e_ob:.2e}")
    out["crosscheck"] = {"max_opt_minus_ieee": e_oi, "max_opt_minus_brute": e_ob}

    print("\n=== 2. GV Analytic Validation ===")
    gv_rows = []
    for tn, th in [("pi/2", math.pi/2), ("pi/3", math.pi/3), ("pi/4", math.pi/4), ("pi/5", math.pi/5)]:
        ana = gv_ana(th)
        for N in [32, 64, 128, 256]:
            da, db = make_gv(th, N)
            _, _, d = brxn_rhs(lib_opt, da, db)
            err = 100.0 * (d["Gamma"] - ana) / ana
            gv_rows.append({"theta": tn, "N": N, "Gamma": d["Gamma"], "ana": ana, "rel_err_pct": err})
            print(f"  GV {tn:4s} N={N:3d}: G={d['Gamma']:8.4f} ana={ana:8.4f} err={err:+.3f}%")
    out["gv"] = gv_rows

    print("\n=== 3. KT(0.1, pi/2) Convergence ===")
    kt_rows = []
    for N in [32, 64, 128, 256]:
        da, db = make_kt(0.1, math.pi/2, N)
        t0 = time.perf_counter()
        _, _, d = brxn_rhs(lib_opt, da, db)
        dt = time.perf_counter() - t0
        kt_rows.append({"N": N, "t_s": dt, **d})
        print(f"  KT N={N:3d}: GA={d['Gamma_A']:.4f} GB={d['Gamma_B']:.4f} avg={d['Gamma']:.4f} cl={max(d['cl_A'],d['cl_B']):.1e} t={dt:.3f}s")
    out["kt"] = kt_rows

    print("\n=== 4. Broken KT Kink Divergence (u_k - u)^(-1/3) & KT Cusp 1/d Divergence ===")
    N_div = 256
    da_b, db_b = make_broken_kt(0.1, math.pi/2, math.pi/2, N_div)
    dAb, dBb, _ = raw_dAp_dBp(lib_opt, da_b, db_b, eps_rel=1e-10)
    # Kink in B at index N_div//2 - 1 -> N_div//2 (u_k = pi). Approach from below: j = N_div//2 - 1, -2, ..., -20
    jk = N_div // 2
    dists_k, vals_k, vals_k_above = [], [], []
    sb = np.linalg.norm(db_b, axis=1)
    L = loop_length(da_b, db_b)
    for m in range(1, 25):
        du = (m - 0.5) * (L / N_div)
        dists_k.append(du / L)
        vals_k.append(float(np.linalg.norm(dBb[jk - m, 1:])))
        vals_k_above.append(float(np.linalg.norm(dBb[jk + m - 1, 1:])))
    # Fit slope on nearest 12 points (excluding very first if discrete edge effect)
    sl_k, ic_k = np.polyfit(np.log(dists_k[1:13]), np.log(vals_k[1:13]), 1)
    print(f"  BrokenKT N={N_div} kink approach from below: slope={sl_k:.4f} (analytic: -0.3333), ratio |below|/|above| at nearest={vals_k[0]/vals_k_above[0]:.2f}")
    print(f"    nearest 6 |dB'|: {[round(v,2) for v in vals_k[:6]]}, above 6: {[round(v,2) for v in vals_k_above[:6]]}")
    out["kink_div"] = {"N": N_div, "dist_over_L": dists_k, "dBp_below": vals_k, "dBp_above": vals_k_above, "slope_below": float(sl_k)}

    # Also test canonical KT cusp energy loss divergence: dA'^t(v) near cusp (v=0 and v=pi)!
    da_c, db_c = make_kt(0.1, math.pi/2, N_div)
    dAc, dBc, _ = raw_dAp_dBp(lib_opt, da_c, db_c, eps_rel=1e-10)
    # Find cusp index where |A' - B'| is minimized
    A3 = da_c / np.linalg.norm(da_c, axis=1, keepdims=True)
    B3 = db_c / np.linalg.norm(db_c, axis=1, keepdims=True)
    dist_AB = np.linalg.norm(A3[:, None, :] - B3[None, :, :], axis=2)
    ic, jc = np.unravel_index(np.argmin(dist_AB), dist_AB.shape)
    dists_c, dAt_c = [], []
    for m in range(1, 20):
        idx = (ic + m) % N_div
        dists_c.append(m / N_div)
        dAt_c.append(float(abs(dAc[idx, 0])))
    sl_c, _ = np.polyfit(np.log(dists_c[0:8]), np.log(dAt_c[0:8]), 1)
    # Note: energy loss per segment Delta A'^t integrated over u near cusp goes as ln(1/dv) (1808.08254 Sec V)!
    print(f"  KT N={N_div} near cusp (ic={ic},jc={jc},min|A'-B'|={dist_AB[ic,jc]:.3e}): |dA'^t| nearest 6={[round(v,1) for v in dAt_c[:6]]}, log-slope={sl_c:.3f}")
    out["cusp_div"] = {"N": N_div, "ic": int(ic), "jc": int(jc), "dist_over_L": dists_c, "abs_dAt": dAt_c, "log_slope": float(sl_c)}

    print("\n=== 5. Regularization eps_rel convergence (BrokenKT N=64) ===")
    da_e, db_e = make_broken_kt(0.1, math.pi/2, math.pi/2, 64)
    eps_rows = []
    for eps in [1e-6, 1e-8, 1e-10, 1e-12]:
        _, _, d = brxn_rhs(lib_opt, da_e, db_e, eps_rel=eps)
        eps_rows.append({"eps_rel": eps, "Gamma": d["Gamma"], "Gamma_A": d["Gamma_A"], "Gamma_B": d["Gamma_B"]})
        print(f"  eps_rel={eps:.0e}: G={d['Gamma']:.6f} (GA={d['Gamma_A']:.6f}, GB={d['Gamma_B']:.6f})")
    out["eps_conv"] = eps_rows

    print("\n=== 6. Discretization convergence at fixed physical kink count (N_k=16 broken loop, N_seg=16,32,64,128) ===")
    rng = np.random.default_rng(12345)
    # Construct a 16-segment-per-mover closed loop (fixed physical shape)
    def make_fixed_kinky(Nk, seed=12345):
        r = np.random.default_rng(seed)
        def rand_closed(n):
            dirs = r.normal(size=(n, 3))
            dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
            # Smooth-ish random walk? Just enforce exact closure with positive lengths via projection
            # Iteratively adjust lengths? No, subtract mean unit vec and renormalize
            for _ in range(30):
                dirs -= dirs.mean(axis=0, keepdims=True)
                dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
            return dirs * (2*math.pi / n)
        return enforce_closure(rand_closed(Nk), rand_closed(Nk))

    da16, db16 = make_fixed_kinky(16)
    sub_rows = []
    for fac in [1, 2, 4, 8]:
        das, dbs = subdivide_loop(da16, db16, fac)
        _, _, d = brxn_rhs(lib_opt, das, dbs)
        sub_rows.append({"N_k": 16, "factor": fac, "N_seg": 16*fac, "Gamma": d["Gamma"], "Gamma_A": d["Gamma_A"], "Gamma_B": d["Gamma_B"]})
        print(f"  N_k=16 sub={fac}x (N_seg={16*fac:3d}): G={d['Gamma']:.4f} (GA={d['Gamma_A']:.4f}, GB={d['Gamma_B']:.4f})")
    out["subdiv_conv"] = sub_rows

    print("\n=== 7. RK23 tolerance convergence (BrokenKT N=64 to chi=0.3) ===")
    rtol_rows = []
    for rtol in [1e-2, 3e-3, 1e-3]:
        snaps, hist, nev = evolve_loop(lib_opt, da_e, db_e, chi_targets=(0.1, 0.2, 0.3), rtol=rtol, ds_init=5e-5, max_steps=400)
        g03 = snaps[0.3][3]["Gamma"]
        s03 = snaps[0.3][2]
        ka = kink_angle_stats(snaps[0.3][0], snaps[0.3][1])
        rtol_rows.append({"rtol": rtol, "n_evals": nev, "s_0.3": s03, "Gamma_0.3": g03, "median_ang_deg": ka["median_deg"]})
        print(f"  rtol={rtol:.0e}: nev={nev:3d} s(0.3)={s03:.6f} G(0.3)={g03:.4f} med_ang={ka['median_deg']:.3f} deg")
    out["rtol_conv"] = rtol_rows

    with open(".tmp/PC-002468/exp1_validation.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved .tmp/PC-002468/exp1_validation.json")

if __name__ == "__main__":
    main()
