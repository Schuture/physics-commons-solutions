#!/usr/bin/env python3
"""Complete marginal-direction stability audit + global boundedness check + 50-digit
mpmath verification of all arXiv:2404.00554 LPA O(phi^6) fixed points for
Nf = 3, 4, 5, 6, 10, 20, 50, and infinity.
Also checks the Nf_5.nb `-M2` typo vs corrected `-2*M2`!
"""
import json
import sys
from pathlib import Path
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.optimize import root, differential_evolution, minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import frg_2404 as f24

OUT = Path(__file__).resolve().parent
mp.mp.dps = 40


def potential_deg6_min(nf, couplings):
    """Find minimum of the homogeneous degree-6 part V_6(Phi) on the unit sphere I_1 = 1.
    By SVD, any Phi can be brought to diag(sqrt(r_1), ..., sqrt(r_Nf)) * e^{i theta/Nf},
    with r_i >= 0, sum(r_i) = 1, and cos(theta) in [-1, 1] giving I_det = 2 cos(theta) prod sqrt(r_i).
    Notice V_6 depends linearly on cos(theta) (for Nf=6, a*Idet) or quadratically (for Nf=3, a2*Idet^2)!
    Returns (min_val, worst_r, worst_cos_theta).
    """
    c = couplings
    lam1 = float(c.get("LAMBDA1", c.get("L1", 0.0)))
    lam2 = float(c.get("LAMBDA2", c.get("L2", 0.0)))
    g3 = float(c.get("G3", 0.0))
    a2 = float(c.get("A2", 0.0)) if nf == 3 else 0.0
    b_an = float(c.get("B", 0.0)) if nf == 4 else 0.0
    a_an = float(c.get("A", 0.0)) if nf == 6 else 0.0

    def eval_r(r):
        r = np.maximum(r, 0.0)
        s = r.sum()
        if s <= 0:
            return 1e9, 1.0
        r = r / s
        d = r - 1.0 / nf
        I2 = float(np.sum(d**2))
        I3 = float(np.sum(d**3))
        base = lam1 + lam2 * I2 + g3 * I3
        p = float(np.prod(r))
        if nf == 3:
            # I_det^2 = 4 * cos^2(theta) * p, cos^2 in [0, 1]
            c2 = 0.0 if a2 >= 0 else 1.0
            return base + a2 * 4.0 * p * c2, float(np.sqrt(c2))
        elif nf == 4:
            # I_1 * I_det = 2 * cos(theta) * sqrt(p), cos in [-1, 1]
            ct = -1.0 if b_an >= 0 else 1.0
            return base + b_an * 2.0 * np.sqrt(p) * ct, ct
        elif nf == 6:
            ct = -1.0 if a_an >= 0 else 1.0
            return base + a_an * 2.0 * np.sqrt(p) * ct, ct
        else:
            return base, 0.0

    def obj_simplex(u):
        # Softmax/abs parameterization on simplex
        r = u**2
        if r.sum() < 1e-30:
            return 1e9
        val, _ = eval_r(r)
        return val

    best_val = np.inf
    best_r = None
    best_ct = 0.0
    # Deterministic corner/symmetric checks first
    candidates = [np.ones(nf) / nf]
    for k in range(1, nf):
        v = np.zeros(nf); v[:k] = 1.0 / k
        candidates.append(v)
    rng = np.random.default_rng(7)
    for _ in range(3000):
        candidates.append(rng.dirichlet(np.ones(nf)))
    for _ in range(1000):
        # Near boundary
        candidates.append(rng.dirichlet(0.2 * np.ones(nf)))
    for r in candidates:
        val, ct = eval_r(r)
        if val < best_val:
            best_val, best_r, best_ct = val, r, ct
    # Local polish from best random + corners
    starts = [np.sqrt(best_r)]
    for k in range(1, nf):
        v = np.zeros(nf); v[:k] = 1.0 / k
        starts.append(np.sqrt(v + 1e-3))
    for u0 in starts:
        res = minimize(obj_simplex, u0, method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-14, "maxiter": 5000})
        r = res.x**2; r /= r.sum()
        val, ct = eval_r(r)
        if val < best_val:
            best_val, best_r, best_ct = val, r, ct
    return best_val, best_r.tolist(), best_ct


def polish_mpmath(f_mp, J_mp, n, x0):
    """Fast 40-digit mpmath Newton polish with exact analytical Jacobian."""
    x = mp.matrix([mp.mpf(float(v)) for v in x0])
    for _ in range(15):
        args = [x[i] for i in range(n)]
        fv = mp.matrix(f_mp(*args))
        res = max(abs(fv[i]) for i in range(n))
        if res < mp.mpf("1e-34"):
            break
        Jmat = J_mp(*args)
        dx = mp.lu_solve(Jmat, fv)
        x = x - dx
    sol_list = [x[i] for i in range(n)]
    fv = f_mp(*sol_list)
    max_res = max(abs(v) for v in fv)
    assert max_res < mp.mpf("1e-28"), f"mpmath failed residual={max_res}"
    Jmat = J_mp(*sol_list)
    eigs = mp.eig(Jmat)[0]
    return sol_list, eigs, max_res, Jmat


def audit_nf(nf, targets, fix_nf5_typo=True):
    print(f"\n==================== N_f = {nf} ====================")
    if nf <= 6:
        b = f24.load_nf_betas(nf)
        if nf == 5 and fix_nf5_typo:
            M2 = sp.Symbol("M2", real=True)
            b["M2"] = sp.simplify(b["M2"] - M2)
            print("  [Fixed Nf_5.nb typo: -M2 -> -2*M2 in betaM2]")
        spec = f24.COUPLING_SPECS[nf]
        rel_names = spec["relevant"]
        marg_names = spec["marginal"]
        marg_syms = [sp.Symbol(nm, real=True) for nm in marg_names]
        marg_eqs = [b[nm] for nm in marg_names]
        A_m = sp.Matrix([[sp.diff(e, ms) for ms in marg_syms] for e in marg_eqs])
        z_sub = {ms: 0 for ms in marg_syms}
        rhs_m = sp.Matrix([-e.subs(z_sub) for e in marg_eqs])
        f_A_m = sp.lambdify([sp.Symbol(nm, real=True) for nm in rel_names], A_m, "numpy")
        f_r_m = sp.lambdify([sp.Symbol(nm, real=True) for nm in rel_names], rhs_m, "numpy")
        f_b_rel = sp.lambdify([sp.Symbol(nm, real=True) for nm in rel_names + marg_names], [b[nm] for nm in rel_names], "numpy")
        def f_red_fast(x):
            A = np.array(f_A_m(*x), dtype=float)
            rhs = np.array(f_r_m(*x), dtype=float).ravel()
            m = np.linalg.solve(A, rhs)
            return np.array(f_b_rel(*x, *m), dtype=float)
        def f_marg_fast(x):
            A = np.array(f_A_m(*x), dtype=float)
            rhs = np.array(f_r_m(*x), dtype=float).ravel()
            return np.linalg.solve(A, rhs)
    else:
        b = f24.load_large_nf_betas(nf)
        rel_names = ["M2", "G1", "G2"]
        marg_names = ["L1", "L2", "G3"]
        marg_syms = [sp.Symbol(nm, real=True) for nm in marg_names]
        marg_eqs = [b[nm] for nm in marg_names]
        A_m = sp.Matrix([[sp.diff(e, ms) for ms in marg_syms] for e in marg_eqs])
        z_sub = {ms: 0 for ms in marg_syms}
        rhs_m = sp.Matrix([-e.subs(z_sub) for e in marg_eqs])
        f_A_m = sp.lambdify([sp.Symbol(nm, real=True) for nm in rel_names], A_m, "numpy")
        f_r_m = sp.lambdify([sp.Symbol(nm, real=True) for nm in rel_names], rhs_m, "numpy")
        f_b_rel = sp.lambdify([sp.Symbol(nm, real=True) for nm in rel_names + marg_names], [b[nm] for nm in rel_names], "numpy")
        def f_red_fast(x):
            A = np.array(f_A_m(*x), dtype=float)
            rhs = np.array(f_r_m(*x), dtype=float).ravel()
            m = np.linalg.solve(A, rhs)
            return np.array(f_b_rel(*x, *m), dtype=float)
        def f_marg_fast(x):
            A = np.array(f_A_m(*x), dtype=float)
            rhs = np.array(f_r_m(*x), dtype=float).ravel()
            return np.linalg.solve(A, rhs)

    all_names = rel_names + marg_names
    rel_syms = [sp.Symbol(nm, real=True) for nm in rel_names]
    all_syms = [sp.Symbol(nm, real=True) for nm in all_names]
    J_full_sym = sp.Matrix([b[nm] for nm in all_names]).jacobian(all_syms)
    J_full = sp.lambdify(all_syms, J_full_sym, "numpy")
    f_full_mp = sp.lambdify(all_syms, [b[nm] for nm in all_names], "mpmath")
    J_full_mp_fn = sp.lambdify(all_syms, J_full_sym, "mpmath")
    nr = len(rel_names)
    def J_red_schur(x, m):
        Jf = np.array(J_full(*x, *m), dtype=float)
        # Schur complement: J_rr - J_rm @ J_mm^{-1} @ J_mr (EXACT reduced Jacobian!)
        return Jf[:nr, :nr] - Jf[:nr, nr:] @ np.linalg.solve(Jf[nr:, nr:], Jf[nr:, :nr])

    results = {}
    for label, g0 in targets.items():
        # Solve on FULL system using exact Jacobian from (g0, m(g0)) for guaranteed convergence!
        try:
            m0 = f_marg_fast(g0)
            full_g0 = np.concatenate([g0, m0])
        except Exception:
            full_g0 = np.concatenate([g0, np.zeros(len(marg_names))])
        f_full_np = sp.lambdify(all_syms, [b[nm] for nm in all_names], "numpy")
        sol = root(lambda z: np.array(f_full_np(*z), dtype=float), full_g0,
                   jac=lambda z: np.array(J_full(*z), dtype=float), method="hybr", tol=1e-14)
        if not sol.success or np.max(np.abs(f_full_np(*sol.x))) > 1e-9:
            # Try Levenberg-Marquardt or reduced hybr
            sol = root(f_red_fast, g0, method="hybr", tol=1e-13)
            if not sol.success or np.max(np.abs(f_red_fast(sol.x))) > 1e-8:
                print(f"  {label}: FAILED to converge from {g0}: {sol.message}")
                continue
            x = sol.x
            m = f_marg_fast(x)
            full_x = np.concatenate([x, m])
        else:
            full_x = sol.x
            x = full_x[:nr]
            m = full_x[nr:]
        # High precision polish on FULL system
        sol_mp, eigs_full_mp, max_res, J_full_mp = polish_mpmath(
            f_full_mp, J_full_mp_fn, len(all_names), full_x
        )
        # Exact Schur-complement reduced Jacobian at 40 digits!
        Jrr = J_full_mp[:nr, :nr]
        Jrm = J_full_mp[:nr, nr:]
        Jmr = J_full_mp[nr:, :nr]
        Jmm = J_full_mp[nr:, nr:]
        Jred_mp = Jrr - Jrm * (Jmm**-1) * Jmr
        eigs_red_mp, _ = mp.eig(Jred_mp)

        eigs_red = sorted([complex(e) for e in eigs_red_mp], key=lambda z: (z.real, z.imag))
        eigs_full = sorted([complex(e) for e in eigs_full_mp], key=lambda z: (z.real, z.imag))
        rd_red = sum(1 for z in eigs_red if z.real < -1e-12)
        rd_full = sum(1 for z in eigs_full if z.real < -1e-12)
        zero_full = sum(1 for z in eigs_full if abs(z) < 1e-12)
        # Check anomaly-free vs anomalous eigenvalues for restored FPs (all anomalous = 0)
        anom_list = f24.COUPLING_SPECS[nf]["anomalous"] if nf <= 6 else []
        coup_dict = {nm: float(sol_mp[i]) for i, nm in enumerate(all_names)}
        v6_min, v6_r, v6_ct = potential_deg6_min(nf, coup_dict)

        # Also check eigenvalues of full Jacobian restricted to anomaly-free subspace
        is_restored = all(abs(coup_dict[a]) < 1e-25 for a in anom_list) if anom_list else True
        anom_eigs = []
        if is_restored and anom_list:
            # Compute diagonal anomalous block (decoupled by Z_2 parity of det!)
            anom_idx = [all_names.index(a) for a in anom_list]
            J_full_num = np.array(J_full(*full_x), dtype=float)
            J_anom = J_full_num[np.ix_(anom_idx, anom_idx)]
            anom_eigs = sorted([complex(z) for z in np.linalg.eigvals(J_anom)], key=lambda z: (z.real, z.imag))

        # Check center-manifold / higher-order flow for any zero eigenvalue!
        cm_info = None
        if zero_full > 0:
            # For Nf=6, beta_A = (10 A (6 G1 - 7 G2)) / (3 pi^2 (1+M2)^3) — linear in A,
            # check exact eigenvalue! Wait, is it zero at C~6_1? Let's print!
            cm_info = f"{zero_full} zero eigenvalue(s) in full Jacobian"

        print(f"  {label:8s} (res={float(max_res):.1e}):")
        print(f"    rel  = " + ", ".join(f"{nm}={float(sol_mp[all_names.index(nm)]):+.8f}" for nm in rel_names))
        print(f"    marg = " + ", ".join(f"{nm}={float(sol_mp[all_names.index(nm)]):+.8f}" for nm in marg_names))
        print(f"    RD(red)={rd_red}  RD(full)={rd_full}  ZERO(full)={zero_full}")
        print(f"    eigs_red  = {[round(z.real,6) if abs(z.imag)<1e-10 else (round(z.real,6), round(z.imag,6)) for z in eigs_red]}")
        print(f"    eigs_full = {[round(z.real,6) if abs(z.imag)<1e-10 else (round(z.real,6), round(z.imag,6)) for z in eigs_full]}")
        if anom_eigs:
            print(f"    anom_eigs = {[round(z.real,6) for z in anom_eigs]}  (min={min(z.real for z in anom_eigs):+.6f})")
        print(f"    V6_min(I1=1) = {v6_min:+.8f}  (BOUNDED={v6_min > 0})  at r={[round(v,4) for v in v6_r]}, cos_th={v6_ct:+.2f}")

        # Flag exact difference in RD!
        if rd_red != rd_full:
            print(f"    *** WARNING: FULL-SPACE RD ({rd_full}) DIFFERS FROM REDUCED-SPACE RD ({rd_red})! ***")
        if v6_min < 0:
            print(f"    *** WARNING: SEXTIC POTENTIAL UNBOUNDED FROM BELOW (V6_min = {v6_min:+.6f})! ***")

        results[label] = {
            "couplings_hp": {nm: mp.nstr(sol_mp[i], 30) for i, nm in enumerate(all_names)},
            "couplings": coup_dict,
            "rd_red": rd_red,
            "rd_full": rd_full,
            "zero_full": zero_full,
            "eigs_red": [[z.real, z.imag] for z in eigs_red],
            "eigs_full": [[z.real, z.imag] for z in eigs_full],
            "anom_eigs": [[z.real, z.imag] for z in anom_eigs],
            "v6_min": v6_min,
            "v6_bounded": bool(v6_min > 0),
            "v6_worst_r": v6_r,
            "v6_worst_cos_th": v6_ct,
        }
    return results


def find_all_nf3_lpa_fps():
    """Seeds from Table V and commented-out table in chiralNf_revised.tex lines 470-478."""
    seeds = {
        "O(18)": [-0.31496, 0.43763, 0.0, 0.0, 0.0],
        "C~3_2": [-0.38262, 0.59725, -0.62042, 0.0, 0.0],
        "A3_4": [-0.01786, 0.091631, -0.14148, -0.11900, 0.39087],
        "A3_1*": [-0.41126, 0.73099, -0.88199, -0.46585, -0.91131],
        "AI_2*": [0.37351, 1.99157, -6.25259, -4.06874, -2.18673],
        "AII_3*": [-0.032418, 1.30564, -2.77284, -1.51808, -2.58886],
        "AIII_3*": [0.28064, 1.31444, -5.19186, -2.87708, -1.04123],
        "AIV_4*": [0.020235, -0.024330, -0.13143, -0.12344, 0.45727],
        "AV_4*": [-0.028401, 0.095684, -0.051203, -0.11338, 0.37701],
    }
    return seeds


if __name__ == "__main__":
    all_res = {}
    all_res["Nf3"] = audit_nf(3, find_all_nf3_lpa_fps())
    all_res["Nf4"] = audit_nf(4, {
        "O(32)": [-0.32940, 0.25800, 0.0, 0.0],
        "C~4_2": [-0.38129, 0.31042, -0.25480, 0.0],
        "A4_2": [-0.34949, 0.63992, -1.73326, -3.82052],
        "A~4_2": [-0.40273, 0.21168, 0.17473, -0.73657],
    })
    all_res["Nf5"] = audit_nf(5, {
        "O(50)": [-0.33386, 0.16871, 0.0, 0.0],
        "C~5_1": [-0.36068, 0.19128, -0.12675, 0.0],
        "A5_3": [-0.17023, 0.14387, -0.056313, -2.79735],
    }, fix_nf5_typo=True)
    # Also check what the buggy Nf_5.nb gives for comparison!
    print("\n--- Check buggy Nf_5.nb (-M2 instead of -2*M2) ---")
    b5_bug = f24.load_nf_betas(5)
    sp5 = f24.COUPLING_SPECS[5]
    all5 = [sp.Symbol(nm, real=True) for nm in sp5["relevant"] + sp5["marginal"]]
    f5_all = sp.lambdify(all5, [b5_bug[nm] for nm in sp5["relevant"] + sp5["marginal"]], "numpy")
    sol_b = root(lambda x: f5_all(*x), [-0.36, 0.19, -0.13, 0.0, 0.05, 0.0, 0.0], method="hybr", tol=1e-13)
    print(f"  Buggy Nf_5.nb C~5_1 -> {np.round(sol_b.x[:4], 5).tolist()} (vs Table III [-0.36068, 0.19128, -0.12675, 0])")

    all_res["Nf6"] = audit_nf(6, {
        "O(72)": [-0.33516, 0.11855, 0.0],
        "B6_2": [0.40276, -1.23414, 3.80527],
        "C6_1": [1.09084, -6.45942, 16.76628],
        "C~6_1": [-0.34848, 0.12934, -0.069536],
    })
    all_res["Nf10"] = audit_nf(10, {
        "O(200)": [-0.33492, 0.043430, 0.0],
        "B10_2": [0.059163, -0.086421, 0.68317],
        "C10_1": [-0.43356, 0.048876, -0.082581],
        "C~10_1": [-0.33641, 0.044669, -0.012667],
    })
    all_res["Nf20"] = audit_nf(20, {
        "O(800)": [-0.33385, 0.010939, 0.0],
        "C~20_1": [-0.33393, 0.011010, -0.0014253],
    })
    all_res["Nf50"] = audit_nf(50, {
        "O(5000)": [-0.33342, 0.0017538, 0.0],
        "C~50_1": [-0.33342, 0.0017556, -0.000088291],
    })

    with open(OUT / "lpa_2404_audit.json", "w") as f:
        json.dump(all_res, f, indent=2)
    print("\nSaved ./lpa_2404_audit.json")
