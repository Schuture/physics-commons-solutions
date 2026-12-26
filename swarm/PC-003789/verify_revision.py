#!/usr/bin/env python3
"""Numerical regression checks for the two corrections. Does not modify files.

Run after verify_symbolic.py, run_1d_analysis.py and verify_fold_bvp.py.
Near-zero residuals are checked against tolerances, not bytewise equality.
"""
import json
from pathlib import Path

import numpy as np

if __package__:
    from .fold_1d import FoldProblem
else:
    from fold_1d import FoldProblem


ROOT = Path(__file__).resolve().parent


def load(name):
    return json.loads((ROOT / name).read_text())


def require(condition, detail):
    if not condition:
        raise AssertionError(detail)


def diff(y, order=1):
    """Differentiate nodal data on [0,2*pi) without the solver matrices."""
    n = len(y)
    k = np.arange(n//2 + 1)
    return np.fft.irfft((1j*k)**order * np.fft.rfft(y), n=n)


def check_residuals(name, *residuals):
    error = max(np.max(np.abs(r)) for r in residuals)
    require(error < 1e-8, f"{name}: max error {error:g}")
    print(f"{name} max error {error:.2e}")


def verify_saved_fold(study):
    """Rebuild the constraints and mode equations using the saved grid fields."""
    fold = study["periodic_noncf_fold_convergence"][-1]
    pair = study["matched_pair_example"]
    n = fold["N"]
    x = 2*np.pi*np.arange(n)/n
    fp2 = (0.4*np.cos(x))**2
    grad_phi = 0.15*np.cos(x)
    g = np.exp(-0.5*((x-np.pi)/0.55)**2)
    c1 = -0.5*fp2 - 8*np.pi*grad_phi**2
    for name in ("weak", "strong", "fold"):
        if name == "fold":
            saved = fold["fields_at_fold"]
            lam, peak = fold["lam_crit"], fold["psi_max_at_fold"]
        else:
            saved = pair[name]["fields"]
            lam, peak = pair[name]["lam"], pair[name]["psi_max"]
        p, w = np.array(saved["psi"]), np.array(saved["W"])
        require(p.size == w.size == n and p.min() > 0 and abs(p.max()-peak) < 1e-12,
                f"invalid {name} fields")
        Pi = -np.sqrt(0.01+2*lam*g)
        S = -Pi*grad_phi
        rho = 0.5*(Pi**2 + p**(-4)*grad_phi**2) + 0.2
        A2 = 2*0.15**2 + 2*fp2*w**2 + (8/3)*diff(w)**2
        # ADM scalar constraint from R_phys = psi^-5 (R_bar*psi - 8*psi'').
        H = p**(-5)*(-0.5*fp2*p - 8*diff(p, 2)) + 24 - p**(-12)*A2 - 16*np.pi*rho
        M = (4/3)*diff(w, 2) - fp2*w - 8*np.pi*p**6*S
        check_residuals(f"{name} background", H, M)
        if name == "fold":
            u, v, e = (np.array(saved[k]) for k in ("u", "v", "e"))
            require(abs(u.mean()-1) < 1e-12 and abs(e.mean()-1) < 1e-12 and e.min() > 0,
                    "mode normalization or sign")
            # Use the on-shell version of q from Section 3.1.
            q = 40*diff(p, 2)/p - 4*c1 + 12*p**(-8)*A2
            dA2 = (16/3)*diff(w)*diff(v) + 4*fp2*w*v
            Hu = 8*diff(u, 2) - q*u + p**(-7)*dA2
            Mv = (4/3)*diff(v, 2) - fp2*v - 48*np.pi*p**5*S*u
            Le = -8*diff(e, 2) + (q-fold["mu1_L_at_fold"])*e
            check_residuals("coupled kernel and fixed-W eigenfunction", Hu, Mv, Le)


def verify_saved_cmc(row):
    """Recompute both sides of the integrated equation from psi and A^xx."""
    n = row["N"]
    p, B = (np.array(row["fields"][key]) for key in ("psi", "B"))
    require(p.size == B.size == n and p.min() > 0, "invalid CMC fields")
    x = 2*np.pi*np.arange(n)/n
    dphi = 0.4*np.cos(x)
    Pi = 0.8*np.cos(x) - row["b_star"]*np.exp(-0.5*(np.minimum(x, 2*np.pi-x)/0.35)**2)
    c = (2/3)*row["K_const"]**2
    rho0 = 0.5*Pi**2 + 0.5
    A2 = 1.5*B**2
    H = 8*diff(p, 2) + 8*np.pi*p*dphi**2 - p**5*(c-16*np.pi*rho0) + p**(-7)*A2
    M = diff(B) + 8*np.pi*p**6*Pi*dphi
    check_residuals("CMC background", H, M, B.mean())
    balance = row["flat_cmc_balance"]
    terms = balance["rhs_terms"]
    check_residuals("CMC integrated terms",
                    balance["lhs"] - c*np.mean(p**4),
                    terms["rho0"] - 16*np.pi*np.mean(p**4*rho0),
                    terms["grad_phi"] - 8*np.pi*np.mean(dphi**2),
                    terms["shear"] - np.mean(p**(-8)*A2),
                    terms["grad_psi"] - 8*np.mean((diff(p)/p)**2))


def verify_derivatives():
    """Compare reduced analytic derivatives with centered differences off shell."""
    n = 32
    problem = FoldProblem(n)
    x = 2*np.pi*np.arange(n)/n
    z = np.r_[0.8 - 0.06*np.cos(x) + 0.01*np.sin(3*x), 0.15]
    center = problem.evaluate(z)
    u = 1 + 0.2*np.cos(2*x) - 0.3*np.sin(x)
    h = 1e-5
    plus = problem.evaluate(z + h*np.r_[u, 0])
    minus = problem.evaluate(z - h*np.r_[u, 0])
    lam_plus = problem.evaluate(z + h*np.r_[np.zeros(n), 1])
    lam_minus = problem.evaluate(z - h*np.r_[np.zeros(n), 1])
    comparisons = {
        "F_psi u": (center["J"] @ u, (plus["H"] - minus["H"])/(2*h)),
        "F_lambda": (center["Hlam"], (lam_plus["H"] - lam_minus["H"])/(2*h)),
        "F_psi_psi[u,u]": (problem.hessian_direction(z, center, u),
                            ((plus["J"] - minus["J"]) @ u)/(2*h)),
    }
    for name, (analytic, numeric) in comparisons.items():
        err = np.max(np.abs(analytic - numeric))/np.max(np.abs(analytic))
        require(err < 1e-6, f"{name}: relative discrepancy {err:g}")
        print(f"{name} relative max-norm discrepancy {err:.2e}")


def verify_fold(study, bvp):
    rows = study["periodic_noncf_fold_convergence"]
    steps = study["periodic_noncf_fold_step_check"]
    require([r["N"] for r in rows] == [32, 64, 96, 128], "spatial grids")
    require([r["ds"] for r in steps] == [0.02, 0.01, 0.005, 0.0025], "step sizes")
    require(all(r["ds"] == 0.02 for r in rows), "fixed step for spatial study")
    require(all(r["N"] == 128 for r in steps), "fixed N for step study")
    for r in rows + steps:
        a, b = r["bracket"]
        require(a["mu1_S"] > 0 > b["mu1_S"], "missing sign bracket")
        require(max(r["H_max_at_fold"], r["M_max_at_fold"], abs(r["mu1_S_at_fold"])) < 1e-8,
                "constraints or Schur zero")
        require(r["lam_crit"] > r["sampled_max"]["lam"], "reported fold is just a sample")
        require(abs(r["lam_crit"] - bvp["lam_crit"]) < 5e-9, "independent fold parameter")
        require(abs(r["psi_max_at_fold"] - bvp["psi_max_at_fold"]) < 5e-8, "independent peak")
        require(abs(r["mu1_L_at_fold"] - bvp["mu1_L_at_fold"]) < 5e-6, "independent fixed-W mode")
    for r in rows:
        t = r["turning_check"]
        between = r["midpoint_residuals"]
        require(0 < between["H_max"] < 5e-6 and 0 < between["M_max"] < 1e-7,
                "off-grid constraints")
        print(f"N={r['N']} midpoint H {between['H_max']:.3e}, M {between['M_max']:.3e}")
        require(r["mu2_S_real_at_fold"] > 0 and abs(r["mu1_S_imag_at_fold"]) < 1e-8,
                "non-real or non-isolated crossing")
        require(abs(t["lam"] - r["lam_crit"]) < 1e-9 and abs(t["dlam_dm_at_schur_zero"]) < 1e-8,
                "tangent check")
        require(t["d2lam_dm2"] < 0 and abs(t["d2lam_dm2"] - t["d2lam_dm2_centered"]) < 1e-3,
                "curvature check")
    pair = study["matched_pair_example"]
    a, b = pair["weak"], pair["strong"]
    require(a["lam"] == pair["lam_pair"] == b["lam"], "different free data")
    require(max(a["H_max"], a["M_max"], b["H_max"], b["M_max"]) < 1e-8, "pair residuals")
    require(a["mu1_S"] > 0 > b["mu1_S"] and min(a["mu1_L"], b["mu1_L"]) > 0, "branch signs")
    print(f"Fold parameter {rows[-1]['lam_crit']:.12f}, BVP {bvp['lam_crit']:.12f}")
    print(f"Sample gap at ds=0.02: {steps[0]['lam_crit_minus_sample']:.4e}")


def verify_balance(ex1, symbolic):
    require(symbolic["passed"] and symbolic["divergence_identity_error"] == "0"
            and symbolic["H_over_psi_minus_rhs_plus_lhs_minus_divergence"] == "0",
            "symbolic identity")
    for row in ex1:
        b = row["flat_cmc_balance"]
        terms = b["rhs_terms"]
        require(set(terms) == {"rho0", "grad_phi", "shear", "grad_psi"}, "terms of (6)")
        require(min(terms.values()) > 0, "expected nonzero terms in ex1")
        require(abs(terms["grad_phi"] - 8*np.pi*0.4**2/2) < 1e-12, "unweighted gradient")
        defect = abs(b["lhs"] - sum(terms.values()))
        require(abs(defect-b["abs_defect"]) < 1e-13 and defect < 1e-8, "integrated balance")
        if row["N"] == 96:
            verify_saved_cmc(row)
            print(f"Flat CMC means {b['lhs']:.15f}, {b['rhs']:.15f}, defect {defect:.2e}")


def main():
    data = load("data/results_1d.json")
    bvp = load("data/fold_bvp.json")[-1]
    sym = load("data/symbolic_checks.json")
    verify_derivatives()
    verify_fold(data["test_1c"], bvp)
    verify_saved_fold(data["test_1c"])
    verify_balance(data["test_1b"]["ex1_sign_changing_cmc_cf"], sym["flat_cmc_balance"])
    print("Revision checks passed.")


if __name__ == "__main__":
    main()
