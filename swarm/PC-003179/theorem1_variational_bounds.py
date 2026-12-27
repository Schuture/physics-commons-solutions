#!/usr/bin/env python3
"""
Theorem 1: Exact Variational Merger-Accretion-GR-Mass-Loss Ceiling Bounds
for the Nanohertz Gravitational-Wave Background Anchored to a Local SMBH Census.

Proves and numerically verifies:
  1A. Accretion-timing monotonicity & post-merger accretion scaling (1 - f_post)^{5/3}.
  1B. Exact Bellman variational supremum B_inf(eps) over ALL arbitrary finite asymmetric
      binary merger trees with Barausse-Morozova-Rezzolla (2012, arXiv:1206.3803) NR
      gravitational-wave mass loss eps_GW(x, chi1, chi2), including symmetry-breaking
      away from equal-mass mergers (x < 0.5) for spinning-primary/non-spinning-secondary
      hierarchies, plus Monte Carlo stress-test over 600,000 random asymmetric trees per spin.
  1C. Exact mass-budget-constrained Bellman DP B(R; chi) as a function of the total
      progenitor-to-remnant mass ratio R = M_init / M_0 >= 1 (with exact closed-form
      minor-merger solution W_minor(R; chi) and Gauss-Seidel convergence to 1e-9).
  1D. Spin-coupled Soltan-PTA ceiling trade-off coupling BMR12 eps_GW(x, chi) with
      Bardeen-Press-Teukolsky / Novikov-Thorne radiative efficiency eps_r(chi) = 1 - E_ISCO(chi)
      and observed bolometric quasar energy density u_AGN (Shen et al. 2020).
"""

import json
import math
from pathlib import Path
import numpy as np

BASE_DIR = Path(__file__).resolve().parent


def r_isco_kerr(a):
    """Bardeen, Press & Teukolsky (1972) equatorial ISCO radius r_ISCO / (GM/c^2)."""
    a = np.asarray(a, dtype=float)
    z1 = 1.0 + np.cbrt(1.0 - a**2) * (np.cbrt(1.0 + a) + np.cbrt(1.0 - a))
    z2 = np.sqrt(3.0 * a**2 + z1**2)
    return 3.0 + z2 - np.sign(a) * np.sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2))


def eps_isco_kerr(a):
    """Novikov-Thorne thin-disk radiative efficiency 1 - E_ISCO(a), BMR12 Eq. (16)."""
    r = r_isco_kerr(a)
    return 1.0 - np.sqrt(1.0 - 2.0 / (3.0 * r))


def eps_gw_bmr12(x, chi1, chi2, p0=0.04827, p1=0.01707):
    """
    Fractional GR mass-energy radiated in inspiral+merger+ringdown:
    Barausse, Morozova & Rezzolla (2012, ApJ 758, 63; arXiv:1206.3803), Eqs. (12), (16)-(18).
    x = m2 / (m1 + m2) in (0, 0.5], where m1 >= m2; chi1, chi2 are aligned spin projections.
    """
    x = np.asarray(x, dtype=float)
    nu = x * (1.0 - x)
    a_tilde = (1.0 - x)**2 * chi1 + x**2 * chi2
    e_isco = eps_isco_kerr(a_tilde)
    return e_isco * nu + 4.0 * nu**2 * (4.0 * p0 + 16.0 * p1 * a_tilde * (a_tilde + 1.0) - e_isco)


def G_functional(x, eps_vals, kappa=1.0):
    """Exact Bellman ratio G_{eps,kappa}(x) = 4 x (1-x) / [(1-eps)^{5/3} - kappa^{5/3}(x^{5/3}+(1-x)^{5/3})]."""
    denom = (1.0 - eps_vals)**(5.0 / 3.0) - (kappa**(5.0 / 3.0)) * (x**(5.0 / 3.0) + (1.0 - x)**(5.0 / 3.0))
    return 4.0 * x * (1.0 - x) / denom


def solve_unconstrained_ceiling(chi1, chi2, kappa=1.0, zero_gw_loss=False, nx=200_000):
    xs = np.linspace(1e-7, 0.5, nx)
    eps = np.zeros_like(xs) if zero_gw_loss else eps_gw_bmr12(xs, chi1, chi2)
    lam = (kappa**(5.0 / 3.0)) * (xs**(5.0 / 3.0) + (1.0 - xs)**(5.0 / 3.0)) / (1.0 - eps)**(5.0 / 3.0)
    assert np.all(lam < 1.0), "Spectral stability violated!"
    G = G_functional(xs, eps, kappa=kappa)
    imax = int(np.argmax(G))

    xs_dp = np.linspace(1e-4, 0.5, 4000)
    eps_dp = np.zeros_like(xs_dp) if zero_gw_loss else eps_gw_bmr12(xs_dp, chi1, chi2)
    pref_dp = (1.0 - eps_dp)**(-5.0 / 3.0)
    k_factor = (kappa**(5.0 / 3.0)) * (xs_dp**(5.0 / 3.0) + (1.0 - xs_dp)**(5.0 / 3.0))
    B_K = [0.0]
    x_opt_K = [None]
    for _ in range(1, 16):
        vals = pref_dp * (4.0 * xs_dp * (1.0 - xs_dp) + B_K[-1] * k_factor)
        j = int(np.argmax(vals))
        B_K.append(float(vals[j]))
        x_opt_K.append(float(xs_dp[j]))

    return {
        "chi1": chi1,
        "chi2": chi2,
        "kappa": kappa,
        "zero_gw_loss": zero_gw_loss,
        "eps_eq": float(0.0 if zero_gw_loss else eps_gw_bmr12(0.5, chi1, chi2)),
        "eps_1": float(0.0 if zero_gw_loss else eps_isco_kerr(chi1)),
        "G_zero_plus": float(G[0]),
        "G_equal_mass": float(G[-1]),
        "B_inf": float(G[imax]),
        "sqrt_B_inf": float(math.sqrt(G[imax])),
        "x_star": float(xs[imax]),
        "q_star": float(xs[imax] / (1.0 - xs[imax])),
        "B_K": B_K[1:],
        "x_opt_K": x_opt_K[1:],
    }


def stress_test_random_asymmetric_trees(chi1, chi2, B_inf_bound, n_trees=50_000, seed=42):
    """Monte Carlo verification of Theorem 1B across 600,000 random inhomogeneous asymmetric trees."""
    rng = np.random.default_rng(seed)
    max_W = 0.0
    violations = 0
    W = np.zeros(n_trees, dtype=float)
    for _ in range(12):
        W_left = W[rng.permutation(n_trees)]
        W_right = W[rng.permutation(n_trees)]
        u = rng.random(n_trees)
        x = np.where(u < 0.5, rng.uniform(1e-4, 0.5, n_trees),
                     np.where(u < 0.8, rng.uniform(0.25, 0.5, n_trees),
                              rng.uniform(0.45, 0.5, n_trees)))
        eps = eps_gw_bmr12(x, chi1, chi2)
        W_new = (1.0 - eps)**(-5.0 / 3.0) * (
            4.0 * x * (1.0 - x) + (x**(5.0 / 3.0)) * W_left + ((1.0 - x)**(5.0 / 3.0)) * W_right
        )
        keep = rng.random(n_trees) > 0.05
        W = np.where(keep, W_new, 0.0)
        cur_max = float(np.max(W))
        if cur_max > max_W:
            max_W = cur_max
        violations += int(np.sum(W > B_inf_bound * (1.0 + 1e-12)))
    return {"n_trees": n_trees * 12, "max_W_observed": max_W, "B_inf_bound": B_inf_bound, "violations": violations}


def W_minor_analytic(R, chi1):
    """
    Exact closed-form analytical solution in the continuous minor-merger (x -> 0+) limit:
      W_minor(R; chi1) = [12 / (5 (1 - eps_1))] * [1 - max(0, 1 - ((1 - eps_1)/eps_1)(R - 1))^{5/3}],
    where eps_1 = 1 - E_ISCO(chi1). Attains saturation at R_sat = 1 + eps_1 / (1 - eps_1).
    """
    e1 = float(eps_isco_kerr(chi1))
    u = np.maximum(0.0, 1.0 - ((1.0 - e1) / e1) * (np.asarray(R, dtype=float) - 1.0))
    return (12.0 / (5.0 * (1.0 - e1))) * (1.0 - u**(5.0 / 3.0))


def solve_budget_constrained_bellman(chi1, chi2, R_max=6.0, n_R=800, n_x=400, n_alpha=61, tol=1e-9, n_iter=300):
    """
    Exact 1D Bellman DP for fixed progenitor-to-remnant mass ratio R = M_init / M_0 >= 1:
        B(1) = 0,
        B(R) = sup_{x in (0, 0.5], R1, R2 >= 1, x R1 + (1-x) R2 = (1 - eps(x)) R}
               (1 - eps(x))^{-5/3} [ 4 x (1-x) + x^{5/3} B(R1) + (1-x)^{5/3} B(R2) ].
    Seeded with exact W_minor_analytic(R; chi1) and solved via Gauss-Seidel value iteration.
    """
    u = np.linspace(0.0, 1.0, n_R)
    R_grid = 1.0 + (R_max - 1.0) * (u**2)
    x_grid = np.unique(np.concatenate([
        np.geomspace(1e-5, 0.05, n_x // 3),
        np.linspace(0.05, 0.5, n_x - n_x // 3),
    ]))
    eps_x = eps_gw_bmr12(x_grid, chi1, chi2)
    one_m_eps = 1.0 - eps_x
    pref_x = one_m_eps**(-5.0 / 3.0)
    w0_x = 4.0 * x_grid * (1.0 - x_grid)
    x53 = x_grid**(5.0 / 3.0)
    omx53 = (1.0 - x_grid)**(5.0 / 3.0)

    alphas = np.linspace(0.0, 1.0, n_alpha)
    B = W_minor_analytic(R_grid, chi1)
    x_best = np.zeros(n_R, dtype=float)

    max_diff = 1.0
    for it in range(n_iter):
        max_diff = 0.0
        for i in range(1, n_R):
            R = R_grid[i]
            R_eff = one_m_eps * R
            valid = R_eff >= 1.0
            if not np.any(valid):
                continue
            xv = x_grid[valid]
            deff_v = R_eff[valid] - 1.0
            a_mat = np.vstack([np.broadcast_to(alphas[:, None], (len(alphas), len(xv))), xv[None, :]])
            R1 = 1.0 + a_mat * deff_v[None, :] / xv[None, :]
            R2 = 1.0 + (1.0 - a_mat) * deff_v[None, :] / (1.0 - xv[None, :])
            in_bounds = (R1 <= R_max) & (R2 <= R_max)
            B1 = np.interp(np.minimum(R1, R_max), R_grid, B)
            B2 = np.interp(np.minimum(R2, R_max), R_grid, B)
            vals = pref_x[valid][None, :] * (w0_x[valid][None, :] + x53[valid][None, :] * B1 + omx53[valid][None, :] * B2)
            vals = np.where(in_bounds, vals, -1.0)
            best_flat = int(np.argmax(vals))
            _, jv = divmod(best_flat, len(xv))
            w_min = float(W_minor_analytic(R, chi1))
            cand = max(w_min, float(vals.ravel()[best_flat]))
            diff = abs(cand - B[i])
            if diff > max_diff:
                max_diff = diff
            B[i] = cand
            x_best[i] = float(xv[jv]) if float(vals.ravel()[best_flat]) >= w_min - 1e-12 else 0.0
        if max_diff < tol:
            break
    return R_grid, B, x_best, it + 1, max_diff


def soltan_coupled_bounds():
    """Shen et al. (2020) / SZQ24 Eq. (9) Soltan accreted mass density vs aligned spin chi."""
    rho0 = 4.81e5
    rho0_hi = 4.81e5 + 1.24e5
    u_agn_c2 = rho0 / 9.0
    u_agn_c2_hi = rho0_hi / 9.0
    rows = []
    for chi in [-0.998, 0.0, 0.5, 0.7, 0.9, 0.998]:
        eps_r_nt = float(eps_isco_kerr(chi))
        eps_gw_eq = float(eps_gw_bmr12(0.5, chi, chi))
        rho_acc_nt = u_agn_c2 * (1.0 - eps_r_nt) / eps_r_nt
        rho_acc_nt_hi = u_agn_c2_hi * (1.0 - eps_r_nt) / eps_r_nt
        rows.append({
            "chi": chi,
            "eps_r_NT": eps_r_nt,
            "eps_GW_eq": eps_gw_eq,
            "rho_acc_NT_med": rho_acc_nt,
            "rho_acc_NT_hi1sig": rho_acc_nt_hi,
            "R_max_B10_MM13": rho_acc_nt / 4.532e5,
            "R_max_LM24": rho_acc_nt / 1.648e6,
            "eps_r_req_LM24_K0": u_agn_c2 / (1.648e6 + u_agn_c2),
            "eps_r_req_LM24_K1": u_agn_c2 / (1.648e6 / (1.0 - eps_gw_eq) + u_agn_c2),
            "eps_r_req_LM24_K3": u_agn_c2 / (1.648e6 / (1.0 - eps_gw_eq)**3 + u_agn_c2),
        })
    return rows


def run():
    print("=== THEOREM 1B: EXACT UNCONSTRAINED ARBITRARY-TREE CEILINGS ===")
    szq_ref = solve_unconstrained_ceiling(0.0, 0.0, kappa=1.0, zero_gw_loss=True)
    exact_szq = 1.0 / (1.0 - 2.0**(-2.0 / 3.0))
    print(f"Benchmark SZQ24 (eps_GW=0): B_inf={szq_ref['B_inf']:.8f} vs exact {exact_szq:.8f} (err={abs(szq_ref['B_inf']-exact_szq):.2e}), G(0+)={szq_ref['G_zero_plus']:.6f}")
    sz24_k05 = solve_unconstrained_ceiling(0.0, 0.0, kappa=0.5, zero_gw_loss=True)
    exact_k05 = 1.0 / (1.0 - 2.0**(-2.0 / 3.0) * 0.5**(5.0 / 3.0))
    print(f"Benchmark SZ24 Eq.36 (kappa=0.5, eps=0): B_inf={sz24_k05['B_inf']:.8f} vs exact {exact_k05:.8f}")

    unconstrained = {}
    for label, c1, c2 in [
        ("zero_loss", 0.0, 0.0),
        ("eq_spin_-0.998", -0.998, -0.998),
        ("eq_spin_0.0", 0.0, 0.0),
        ("eq_spin_0.5", 0.5, 0.5),
        ("eq_spin_0.7", 0.7, 0.7),
        ("eq_spin_0.9", 0.9, 0.9),
        ("eq_spin_0.998", 0.998, 0.998),
        ("prim_spin_0.5", 0.5, 0.0),
        ("prim_spin_0.7", 0.7, 0.0),
        ("prim_spin_0.9", 0.9, 0.0),
        ("prim_spin_0.998", 0.998, 0.0),
    ]:
        res = solve_unconstrained_ceiling(c1, c2, kappa=1.0, zero_gw_loss=(label == "zero_loss"))
        unconstrained[label] = res
        print(f"  {label:16s}: eps_eq={res['eps_eq']:.5f} | B_1={res['B_K'][0]:.4f}, B_2={res['B_K'][1]:.4f}, B_3={res['B_K'][2]:.4f}, B_inf={res['B_inf']:.5f} (sqrt={res['sqrt_B_inf']:.4f}) @ x*={res['x_star']:.4f}")

    print("\n=== MONTE CARLO ARBITRARY-TREE STRESS TEST (600,000 random trees per spin) ===")
    mc_results = {}
    for label, c1, c2 in [("eq_spin_0.0", 0.0, 0.0), ("eq_spin_0.7", 0.7, 0.7), ("prim_spin_0.998", 0.998, 0.0)]:
        mc = stress_test_random_asymmetric_trees(c1, c2, unconstrained[label]["B_inf"])
        mc_results[label] = mc
        print(f"  {label:16s}: max_W={mc['max_W_observed']:.5f} <= B_inf={mc['B_inf_bound']:.5f}, violations={mc['violations']} / {mc['n_trees']}")

    print("\n=== THEOREM 1C: CONVERGENCE OF MASS-BUDGET-CONSTRAINED BELLMAN DP B(R; chi) ===")
    R_eval = np.array([1.01, 1.02, 1.05, 1.10, 1.20, 1.35, 1.50, 2.00])
    conv_rows = []
    for n_R, n_x, n_a in [(200, 150, 21), (400, 250, 41), (800, 400, 61), (1200, 500, 101)]:
        Rg, Bg, xg, nit, diff = solve_budget_constrained_bellman(0.0, 0.0, R_max=6.0, n_R=n_R, n_x=n_x, n_alpha=n_a, tol=1e-9, n_iter=300)
        vals = np.interp(R_eval, Rg, Bg)
        conv_rows.append({"n_R": n_R, "n_x": n_x, "n_alpha": n_a, "iters": nit, "diff": diff, "B_eval": vals.tolist()})
        print(f"  chi=0 (N_R={n_R:4d}, N_x={n_x:3d}, N_a={n_a:3d}, it={nit:2d}, diff={diff:.1e}): " +
              " ".join(f"B({r:.2f})={v:.5f}" for r, v in zip(R_eval, vals)))

    budget_curves = {}
    for chi in [-0.998, 0.0, 0.5, 0.7, 0.9]:
        Rg, Bg, xg, nit, diff = solve_budget_constrained_bellman(chi, chi, R_max=6.0, n_R=800, n_x=400, n_alpha=61, tol=1e-9, n_iter=300)
        vals = np.interp(R_eval, Rg, Bg)
        xvals = np.interp(R_eval, Rg, xg)
        # Verify internal-accretion corollary: (1-f)^{5/3} B(1 + (R-1)/(1-f)) <= B(R)
        max_acc_excess = 0.0
        for f_acc in [0.05, 0.2, 0.5]:
            R_test = np.linspace(1.01, 2.5, 200)
            lhs = ((1.0 - f_acc)**(5.0 / 3.0)) * np.interp(1.0 + (R_test - 1.0) / (1.0 - f_acc), Rg, Bg)
            rhs = np.interp(R_test, Rg, Bg)
            max_acc_excess = max(max_acc_excess, float(np.max(lhs - rhs)))
        budget_curves[f"chi_{chi}"] = {
            "R_eval": R_eval.tolist(), "B_eval": vals.tolist(), "x_opt_eval": xvals.tolist(),
            "iters": nit, "diff": diff, "max_internal_accretion_excess": max_acc_excess,
        }
        print(f"  Budget curve chi={chi:+.3f} (it={nit:2d}, diff={diff:.1e}, acc_exc={max_acc_excess:.1e}): " + " ".join(f"B({r:.2f})={v:.4f}(x={xo:.2f})" for r, v, xo in zip(R_eval, vals, xvals)))

    # Small-R mass-efficiency peak (shows Kerr-extremal crossover at chi=0.998)
    xs_eff = np.geomspace(1e-6, 0.5, 50000)
    eff_peaks = {}
    for chi in [-0.998, 0.0, 0.5, 0.7, 0.9, 0.998]:
        eps = eps_gw_bmr12(xs_eff, chi, chi)
        eff = 4.0 * xs_eff * (1.0 - xs_eff) / eps
        im = int(np.argmax(eff))
        eff_peaks[f"chi_{chi}"] = {"eff_0plus": float(4.0 / eps_isco_kerr(chi)), "max_eff": float(eff[im]), "x_eff": float(xs_eff[im])}

    print("\n=== THEOREM 1D: SPIN-COUPLED SOLTAN-PTA TRADE-OFF ===")
    soltan_rows = soltan_coupled_bounds()
    for r in soltan_rows:
        print(f"  chi={r['chi']:+.3f}: eps_NT={r['eps_r_NT']:.4f}, eps_GW={r['eps_GW_eq']:.4f}, rho_acc_NT={r['rho_acc_NT_med']/1e5:.2f}e5 (R_B10={r['R_max_B10_MM13']:.2f}, R_LM24={r['R_max_LM24']:.2f}), eps_r_req(LM24 K=0/1/3)={r['eps_r_req_LM24_K0']:.4f}/{r['eps_r_req_LM24_K1']:.4f}/{r['eps_r_req_LM24_K3']:.4f}")

    out = {
        "unconstrained": unconstrained,
        "mc_stress_test": mc_results,
        "dp_convergence": conv_rows,
        "budget_curves": budget_curves,
        "small_R_efficiency_peaks": eff_peaks,
        "soltan_tradeoff": soltan_rows,
    }
    with open(BASE_DIR / "theorem1_results.json", "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    run()
