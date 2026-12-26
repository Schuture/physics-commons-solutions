#!/usr/bin/env python3
"""1) Track the FULL-space stability spectrum of C~^{N_f}_1 and O(2 N_f^2) across
   N_f = 3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100, 200, 500, 1000 (from Eq. (17)!)
   and inspect the eigenvalues of J_mm to explain EXACTLY why Papenbrock-Wetterich
   Schur complement fails!
2) Dynamically integrate the actual IR RG flow d g / d s = -beta(g) (s = ln(Lambda/k))
   starting at C~6_1 + eps * Re(v_spiral), C~5_1 + eps * Re(v_spiral),
   C~4_2 + eps * Re(v_spiral), and A3_1* + eps * Re(v_spiral), proving directly
   that the complex-relevant perturbations GROW exponentially while oscillating!
"""
import json
import sys
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import root

sys.path.insert(0, str(Path(__file__).resolve().parent))
import frg_2404 as f24

OUT = Path(__file__).resolve().parent


def audit_large_nf_family():
    Nf_sym = sp.Symbol("Nf", positive=True)
    b = f24.load_large_nf_betas(Nf_sym)
    names = ["M2", "G1", "G2", "L1", "L2", "G3"]
    syms = [sp.Symbol(n, real=True) for n in names]
    # Rescale to keep conditioning O(1) even at Nf=1000!
    # g1 = u1 / Nf^2, g2 = u2 / Nf^2, l1 = v1 / Nf^4, l2 = v2 / Nf^4, g3 = v3 / Nf^4?
    # Check Table II:
    #   Nf=10: G1~0.045 (4.5/N^2), G2~-0.013 (-1.3/N^2), L1~0.0026 (26/N^4), L2~-0.010 (-100/N^4), G3~0.043 (430/N^4)!
    #   Nf=20: G1~0.011 (4.4/N^2), G2~-0.0014 (-0.56/N^2), L1~1.6e-4 (26/N^4), L2~-1.2e-3 (-197/N^4), G3~8.7e-3 (1390/N^4)!
    # WHOA! G3 ~ 1/N^3!! L2 ~ 1/N^3.5? Let's scale g1=u1/N^2, g2=u2/N^2, l1=v1/N^4, l2=v2/N^3, g3=v3/N^2!
    # Wait: similarity transform D^{-1} J D leaves ALL eigenvalues EXACTLY INVARIANT!
    # Check! At fixed Nf, define u = S^{-1} g: beta_u = S^{-1} beta_g(S u), J_u = S^{-1} J_g S -> SAME eigenvalues!
    exprs = [b[n] for n in names]
    J_sym = sp.Matrix(exprs).jacobian(syms)
    f_b = sp.lambdify([Nf_sym] + syms, exprs, "numpy")
    f_J = sp.lambdify([Nf_sym] + syms, J_sym, "numpy")

    print("=== Full-space stability of C~^{Nf}_1 (anomaly-free Eq. 17) ===")
    # Continuation starting from Nf=6 C~6_1!
    prev = np.array([-0.34847725, 0.12933590, -0.06953572, 0.02145217, -0.04710552, 0.17208910])
    # Scale factors matching C~^{Nf}_1 asymptotics: check Nf=10, 20: G2 ~ -1.3/N^2 -> -0.57/N^2 => G2 ~ 1/N^3!!
    nf_list = [3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100, 200, 500, 1000]
    # Run upward from 6 -> 1000, and downward from 6 -> 3
    results = {}
    for direction, seq in [("up", [6, 8, 10, 15, 20, 30, 50, 100, 200, 500, 1000]), ("down", [5, 4, 3])]:
        cur = prev.copy()
        prev_nf = 6.0
        for nf in seq:
            # Rescale guess for smooth continuation
            S = np.array([1.0, 1.0 / nf**2, 1.0 / nf**3, 1.0 / nf**4, 1.0 / nf**4, 1.0 / nf**3])
            S_prev = np.array([1.0, 1.0 / prev_nf**2, 1.0 / prev_nf**3, 1.0 / prev_nf**4, 1.0 / prev_nf**4, 1.0 / prev_nf**3])
            u0 = (cur / S_prev)
            sol = root(
                lambda u: np.array(f_b(float(nf), *(S * u)), dtype=float) / S,
                u0,
                jac=lambda u: (np.array(f_J(float(nf), *(S * u)), dtype=float) * S[None, :]) / S[:, None],
                method="hybr", tol=1e-13,
            )
            assert sol.success, f"Failed at Nf={nf}: {sol.message}"
            g = S * sol.x
            res = float(np.max(np.abs(np.array(f_b(float(nf), *g), dtype=float) / S)))
            assert res < 1e-11, f"Bad res={res} at Nf={nf}"
            J = np.array(f_J(float(nf), *g), dtype=float)
            # Similarity-transformed J for accurate eigvals at large Nf
            Ju = (J * S[None, :]) / S[:, None]
            ev_full = np.linalg.eigvals(Ju)
            ev_full = ev_full[np.argsort(ev_full.real)]
            # J_mm eigenvalues (indices 3,4,5)
            ev_mm = np.linalg.eigvals(Ju[3:, 3:])
            ev_mm = ev_mm[np.argsort(ev_mm.real)]
            # J_red Schur complement
            Jred = Ju[:3, :3] - Ju[:3, 3:] @ np.linalg.solve(Ju[3:, 3:], Ju[3:, :3])
            ev_red = np.linalg.eigvals(Jred)
            ev_red = ev_red[np.argsort(ev_red.real)]
            rd_r = int(np.sum(ev_red.real < -1e-9))
            rd_f = int(np.sum(ev_full.real < -1e-9))
            # Check spiral pair
            cx = [z for z in ev_full if abs(z.imag) > 1e-6]
            cx_str = f"({cx[0].real:+.6f} ± {abs(cx[0].imag):.6f}i)" if cx else "none"
            print(f"  Nf={nf:4d}: RD_red={rd_r} RD_full={rd_f} | G2*N^3={g[2]*nf**3:+.3f} G3*N^3={g[5]*nf**3:+.3f} | spiral={cx_str} | eig(J_mm)={np.round(ev_mm.real,4).tolist()} | max(eig_red)={ev_red.real[-1]:.2e}")
            results[str(nf)] = {
                "g": g.tolist(),
                "rd_red": rd_r,
                "rd_full": rd_f,
                "ev_red": [[float(z.real), float(z.imag)] for z in ev_red],
                "ev_full": [[float(z.real), float(z.imag)] for z in ev_full],
                "ev_mm": [[float(z.real), float(z.imag)] for z in ev_mm],
            }
            cur = g
            prev_nf = float(nf)

    # Also check B^{Nf}_2 and C^{Nf}_1 at Nf = 10, 20, 50, 100!
    print("\n=== Full-space stability of C^{Nf}_1 (anomaly-free Eq. 17) ===")
    cur = np.array([-0.43355872, 0.04887551, -0.08258086, 0.00165860, 0.01583454, -0.00343811])
    prev_nf = 10.0
    c_results = {}
    for nf in [10, 20, 50, 100, 500]:
        S = np.array([1.0, 1.0 / nf**2, 1.0 / nf, 1.0 / nf**4, 1.0 / nf**3, 1.0 / nf**2])
        Sp = np.array([1.0, 1.0 / prev_nf**2, 1.0 / prev_nf, 1.0 / prev_nf**4, 1.0 / prev_nf**3, 1.0 / prev_nf**2])
        sol = root(
            lambda u: np.array(f_b(float(nf), *(S * u)), dtype=float) / S,
            cur / Sp,
            jac=lambda u: (np.array(f_J(float(nf), *(S * u)), dtype=float) * S[None, :]) / S[:, None],
            method="hybr", tol=1e-13,
        )
        if not sol.success:
            print(f"  C^{nf}_1 failed: {sol.message}")
            continue
        g = S * sol.x
        J = np.array(f_J(float(nf), *g), dtype=float)
        Ju = (J * S[None, :]) / S[:, None]
        ev_full = np.linalg.eigvals(Ju); ev_full = ev_full[np.argsort(ev_full.real)]
        Jred = Ju[:3, :3] - Ju[:3, 3:] @ np.linalg.solve(Ju[3:, 3:], Ju[3:, :3])
        ev_red = np.linalg.eigvals(Jred); ev_red = ev_red[np.argsort(ev_red.real)]
        print(f"  C^{nf:3d}_1: RD_red={int(np.sum(ev_red.real<0))} RD_full={int(np.sum(ev_full.real<0))} | ev_full={[round(z.real,4) if abs(z.imag)<1e-6 else f'{z.real:+.4f}{z.imag:+.4f}i' for z in ev_full]}")
        c_results[str(nf)] = {"g": g.tolist(), "ev_red": [[float(z.real), float(z.imag)] for z in ev_red], "ev_full": [[float(z.real), float(z.imag)] for z in ev_full]}
        cur = g; prev_nf = float(nf)

    return results, c_results


def verify_ir_flow_growth():
    """Directly integrate IR RG flow dg/ds = -beta(g) (s = ln(Lambda/k) >= 0)
    starting at g* + eps * Re(v_spiral) for C~4_2, C~5_1, C~6_1, A3_1*.
    Check exact exponential growth + oscillation frequency against linearized eigenvalue!
    """
    print("\n=== Direct IR RG ODE verification of spiral relevant modes ===")
    audit = json.loads((OUT / "lpa_2404_audit.json").read_text())
    cases = [
        (3, "A3_1*", 1e-5, 2.0),
        (4, "C~4_2", 1e-5, 3.0),
        (5, "C~5_1", 1e-5, 4.0),
        (6, "C~6_1", 1e-5, 5.0),
    ]
    flow_res = {}
    for nf, label, eps, s_max in cases:
        b = f24.load_nf_betas(nf)
        if nf == 5:
            b["M2"] = sp.simplify(b["M2"] - sp.Symbol("M2", real=True))
        spec = f24.COUPLING_SPECS[nf]
        names = spec["relevant"] + spec["marginal"]
        syms = [sp.Symbol(n, real=True) for n in names]
        exprs = [b[n] for n in names]
        f_b = sp.lambdify(syms, exprs, "numpy")
        f_J = sp.lambdify(syms, sp.Matrix(exprs).jacobian(syms), "numpy")
        g_star = np.array([audit[f"Nf{nf}"][label]["couplings"][n] for n in names], dtype=float)
        # Re-polish to machine precision
        sol = root(lambda z: f_b(*z), g_star, jac=lambda z: f_J(*z), tol=1e-14)
        g_star = sol.x
        J = np.array(f_J(*g_star), dtype=float)
        evals, evecs = np.linalg.eig(J)
        # Pick the complex-conjugate pair with negative real part
        idx = [i for i, z in enumerate(evals) if z.real < -1e-6 and z.imag > 1e-4][0]
        lam = evals[idx]
        v = evecs[:, idx]
        # Normalized real initial perturbation in eigenplane
        u0 = v.real / np.linalg.norm(v.real)
        # Integrate dg/ds = -beta(g)
        s_eval = np.linspace(0.0, s_max, 201)
        ivp = solve_ivp(
            lambda s, g: -np.array(f_b(*g), dtype=float),
            (0.0, s_max), g_star + eps * u0, t_eval=s_eval,
            method="Radau", rtol=1e-11, atol=1e-14,
        )
        assert ivp.success
        # Compare ||dg(s)|| against exact linear solution ||eps * Re(e^{-lam s} * v / ||v.real||)||!
        lin = np.array([eps * np.real(np.exp(-lam * s) * (v / np.linalg.norm(v.real))) for s in s_eval])
        dg = ivp.y.T - g_star[None, :]
        rel_err = float(np.max(np.linalg.norm(dg - lin, axis=1) / np.maximum(np.linalg.norm(lin, axis=1), 1e-15)))
        amp_0 = float(np.linalg.norm(dg[0]))
        amp_end = float(np.linalg.norm(dg[-1]))
        ratio = amp_end / amp_0
        expected_growth = float(np.exp(-lam.real * s_max))
        print(f"  Nf={nf} {label:6s}: lam={lam.real:+.6f}{lam.imag:+.6f}i | s_max={s_max:.1f} | ||dg||/||dg0||={ratio:.4f} (exp(-Re*s)={expected_growth:.4f}) | max rel err vs linear={rel_err:.2e}")
        flow_res[f"Nf{nf}_{label}"] = {
            "lambda_real": float(lam.real),
            "lambda_imag": float(lam.imag),
            "s_max": s_max,
            "amp_ratio": ratio,
            "expected_exp_growth": expected_growth,
            "max_rel_err_vs_linear": rel_err,
        }
    return flow_res


if __name__ == "__main__":
    ct_res, c_res = audit_large_nf_family()
    fl_res = verify_ir_flow_growth()
    with open(OUT / "large_nf_and_ir_flow.json", "w") as f:
        json.dump({"Ctilde": ct_res, "C": c_res, "ir_flow": fl_res}, f, indent=2)
    print("\nSaved ./large_nf_and_ir_flow.json")
