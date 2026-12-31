"""
Rate-Jump + Twin Minor-Loop (RJTML) Stress Decomposition Protocol for PC-007917.

Implements:
  1. Application of the standard Stokesian-dynamics resistance-matrix stress split
     (Wang & Brady, arXiv:1506.08481, Eqs. 64-66) to oscillatory contact forces/torques
     via rate jumps (Sec. 2.1).
  2. Exact Asymmetric Fast-Probe tangent modulus dG = G_- - G_+ (Theorem 2).
  3. Twin Minor-Loop L_+(s), L_-(s) basis & NNLS tomography (Theorem 4).
  4. Exact LP identifiability bounds [sigma_slide_min, sigma_slide_max] (Theorem 3).
  5. Synthetic 2-slider counterexample (State A vs B), 100-slider test, 2-particle
     raw-IK certificate (Thm 3b), and Coulomb-admissible 3-contact certificates (Thm 3c).

All operations use ONLY boundary observables (gamma, gdot, sigma) during the protocol;
microscopic contact states are used solely for ground-truth validation.
"""
import numpy as np
from scipy.optimize import nnls, linprog


def build_masing_basis(s_grid, sy_grid, r_stick_grid):
    """
    Build nonnegative basis matrices (Phi_p, Phi_m) mapping contact loading weights
    w(r, s_y) >= 0 (units of shear modulus) to twin minor-loop return-stress deficits:
      D_+(s) = sgn * (sigma_res(0) - sigma_res^{end,+}(s))
      D_-(s) = sgn * (sigma_res^{end,-}(s) - sigma_res(0))

    Exact single-contact formulas (constant f_n, constant v_t_unit):
      - Sliding (r = +1):
          Phi_p = min(s, 2*s_y),  Phi_m = 0,  stress_coeff = +1.0 * s_y
      - Sticking (r in (-1, 1)):
          s_+ = (1 - r)*s_y,  s_- = (1 + r)*s_y
          Phi_p = clip(s - s_+, 0, (1 + r)*s_y)
          Phi_m = clip(s - s_-, 0, (1 - r)*s_y)
          stress_coeff = r * s_y
    """
    ns = len(s_grid)
    n_sl = len(sy_grid)
    n_st = len(r_stick_grid) * len(sy_grid)
    n_col = n_sl + n_st

    Phi_p = np.zeros((ns, n_col))
    Phi_m = np.zeros((ns, n_col))
    stress_coef = np.zeros(n_col)
    sy_col = np.zeros(n_col)
    is_sl = np.zeros(n_col, dtype=bool)
    c_sl_sum = np.zeros(n_col)

    for j, sy in enumerate(sy_grid):
        Phi_p[:, j] = np.minimum(s_grid, 2.0 * sy)
        Phi_m[:, j] = 0.0
        stress_coef[j] = sy
        sy_col[j] = sy
        is_sl[j] = True
        c_sl_sum[j] = 1.0

    col = n_sl
    for r in r_stick_grid:
        for sy in sy_grid:
            sp = (1.0 - r) * sy
            sm = (1.0 + r) * sy
            Phi_p[:, col] = np.clip(s_grid - sp, 0.0, (1.0 + r) * sy)
            Phi_m[:, col] = np.clip(s_grid - sm, 0.0, (1.0 - r) * sy)
            stress_coef[col] = r * sy
            sy_col[col] = sy
            col += 1
    return Phi_p, Phi_m, stress_coef, sy_col, is_sl, c_sl_sum


def solve_rjtml_nnls(s_grid, Dp, Dm, dG0, sgn, lam_reg=1e-2, lam_dg=10.0,
                     r_max=0.90, n_r=9, n_sy=24, sy_max_fac=4.0,
                     penalty='yield_sym', row_floor_frac=1e-8, quad_weight=False):
    """
    Reconstruct (sr_sld_hat, sr_stk_hat, rel_fit, dG0_fit) from boundary twin-loop
    deficits (Dp, Dm) and initial sliding modulus dG0 = (Dp[0] - Dm[0]) / s_grid[0].

    penalty:
      - 'yield_sym' (default, unbiased w.r.t. r): L2 penalty on w * s_y.
      - 'r_weighted': L2 penalty on w * |r| * s_y (reported for sensitivity comparison;
        favors r < 1 slightly over r = 1 when yield distributions overlap).
    quad_weight:
      - If True, scales sticking regularization rows by sqrt(n_r) so total weight on
        sticking columns vs. the single r=+1 sliding atom incurs equal L2 penalty
        independent of n_r.
    """
    sy_grid = np.geomspace(s_grid[0], s_grid[-1] * sy_max_fac, n_sy)
    r_stick = np.linspace(-0.85, r_max, n_r)
    Phi_p, Phi_m, scoef, sy_col, is_sl, c_sl_sum = build_masing_basis(s_grid, sy_grid, r_stick)

    d_scale = max(float(np.max(np.abs(Dp))), float(np.max(np.abs(Dm))), 1e-12)
    row_w = 1.0 / np.maximum(np.hypot(Dp, Dm), row_floor_frac * d_scale)
    A_p = Phi_p * row_w[:, None]
    A_m = Phi_m * row_w[:, None]
    b_p = Dp * row_w
    b_m = Dm * row_w

    dg_tgt = max(0.0, float(dG0))
    dg_sc = lam_dg * np.sqrt(len(s_grid)) / max(dg_tgt, 1e-6 * d_scale / s_grid[0])
    A_dg = (c_sl_sum * dg_sc)[None, :]
    b_dg = np.array([dg_tgt * dg_sc])

    reg_sc = lam_reg * np.sqrt(len(s_grid)) / d_scale
    if penalty == 'yield_sym':
        reg_vec = sy_col * reg_sc
    elif penalty == 'r_weighted':
        reg_vec = np.maximum(np.abs(scoef), 1e-4 * s_grid[-1]) * reg_sc
    else:
        raise ValueError(f"Unknown penalty: {penalty}")
    if quad_weight:
        reg_vec = np.where(is_sl, reg_vec, reg_vec * np.sqrt(n_r))
    A_reg = np.diag(reg_vec)
    b_reg = np.zeros(len(sy_col))

    w, _ = nnls(np.vstack([A_p, A_m, A_dg, A_reg]), np.concatenate([b_p, b_m, b_dg, b_reg]))
    s_slide = float(sgn) * float(np.sum(w[is_sl] * scoef[is_sl]))
    s_stick = float(sgn) * float(np.sum(w[~is_sl] * scoef[~is_sl]))
    fit_err = np.linalg.norm(np.concatenate([Phi_p @ w - Dp, Phi_m @ w - Dm]))
    fit_den = np.linalg.norm(np.concatenate([Dp, Dm])) + 1e-12
    return {
        'sr_sld_hat': s_slide,
        'sr_stk_hat': s_stick,
        'sr_t_hat': s_slide + s_stick,
        'dG0_fit': float(np.sum(w[is_sl])),
        'rel_fit': float(fit_err / fit_den),
    }


def compute_lp_slide_bounds(s_grid, Dp, Dm, dG0, sgn, rel_tol=0.03, r_max=0.90,
                            n_r=8, n_sy=20, sy_max_fac=1.0, dg_tol=0.05):
    """
    Exact LP lower/upper bounds on strict sliding stress sum_{sl} w_j s_{y,j}
    over all nonnegative distributions w >= 0 fitting (Dp, Dm) within rel_tol
    and sum(w_sl) within dg_tol of dG0.
    """
    sy_grid = np.geomspace(s_grid[0], s_grid[-1] * sy_max_fac, n_sy)
    r_stick = np.linspace(-0.85, r_max, n_r)
    Phi_p, Phi_m, scoef, _, is_sl, c_sl_sum = build_masing_basis(s_grid, sy_grid, r_stick)
    d_scale = max(float(np.max(np.abs(Dp))), float(np.max(np.abs(Dm))), 1e-12)
    eps = rel_tol * np.maximum(np.hypot(Dp, Dm), 0.02 * d_scale)
    dg_tgt = max(0.0, float(dG0))
    A_ub = np.vstack([Phi_p, -Phi_p, Phi_m, -Phi_m, c_sl_sum[None, :], -c_sl_sum[None, :]])
    b_ub = np.concatenate([
        Dp + eps, -Dp + eps, Dm + eps, -Dm + eps,
        [dg_tgt * (1.0 + dg_tol) + 1e-6], [-dg_tgt * (1.0 - dg_tol) + 1e-6],
    ])
    c_obj = np.where(is_sl, scoef, 0.0)
    r_min = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method='highs')
    r_max_lp = linprog(-c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method='highs')
    if not (r_min.success and r_max_lp.success):
        return None
    vals = sorted([float(sgn) * float(r_min.fun), float(sgn) * float(-r_max_lp.fun)])
    return vals[0], vals[1]


def twin_minor_loops(sim, st, gdot, s_grid, gdot_probe, ds_sub=1.5e-3, integrator='midpoint'):
    """
    Execute boundary-only twin minor loops L_+(s), L_-(s) from saved state st.

    integrator:
      - 'midpoint' (default): 2nd-order RK2 midpoint step (step_fast_midpoint),
        eliminating O(ds_sub) Euler time-irreversibility drift on closed loops.
      - 'euler': 1st-order Euler step_fast (retained for comparison with earlier runs).
    """
    if integrator == 'midpoint' and hasattr(sim, 'step_fast_midpoint'):
        stepper = lambda obj, gd, dt: obj.step_fast_midpoint(gd, dt)
    elif integrator == 'euler':
        stepper = lambda obj, gd, dt: obj.step_fast(gd, dt)
    else:
        raise ValueError(f"Unsupported integrator={integrator!r} for {type(sim).__name__}")

    p = sim.clone()
    q = sim.clone()
    p.set_state(st)
    sgn = 1.0 if gdot >= 0.0 else -1.0
    s0 = p.solve_instantaneous(0.0)['sigma']
    Dp = np.zeros(len(s_grid))
    Dm = np.zeros(len(s_grid))
    for label, d_sgn, Dout in [('+', +sgn, Dp), ('-', -sgn, Dm)]:
        p.set_state(st)
        s_cur = 0.0
        for j, stgt in enumerate(s_grid):
            ds = stgt - s_cur
            if ds > 0.0:
                nsub = max(1, int(np.ceil(ds / ds_sub)))
                dtt = (ds / nsub) / gdot_probe
                for _ in range(nsub):
                    stepper(p, d_sgn * gdot_probe, dtt)
                s_cur = stgt
            q.set_state(p.copy_state())
            nret = max(1, int(np.ceil(stgt / ds_sub)))
            dtr = (stgt / nret) / gdot_probe
            for _ in range(nret):
                stepper(q, -d_sgn * gdot_probe, dtr)
            send = q.solve_instantaneous(0.0)['sigma']
            Dout[j] = sgn * (s0 - send) if label == '+' else sgn * (send - s0)
    dG0 = float((Dp[0] - Dm[0]) / s_grid[0])
    return s0, Dp, Dm, dG0, sgn


def run_synthetic_checks():
    """Verify exact identifiability counterexample (State A vs B) and 100-slider test."""
    out = {}
    s_grid = np.geomspace(1e-3, 10.0, 30)
    ab = {}
    for label, (a, b) in [('State_A', (0.0, 2.0)), ('State_B', (1.0, 1.0))]:
        kk = np.array([1.0, 1.0]); yy = np.array([10.0, b]); xx = np.array([a, b])
        def loop(s, dsgn):
            xt = xx.copy()
            for d in (+dsgn * s, -dsgn * s):
                tr = xt + d
                ov = kk * np.abs(tr) > yy
                tr[ov] = np.sign(tr[ov]) * yy[ov] / kk[ov]
                xt = tr
            return float(np.sum(kk * xt))
        s0 = float(np.sum(kk * xx))
        Dp = np.array([s0 - loop(s, +1) for s in s_grid])
        Dm = np.array([loop(s, -1) - s0 for s in s_grid])
        dG0 = (Dp[0] - Dm[0]) / s_grid[0]
        # Exact knee detection on reverse unload
        sg = np.linspace(0, 6.0, 6001)
        def rev(s):
            tr = xx - s
            ov = kk * np.abs(tr) > yy
            tr[ov] = np.sign(tr[ov]) * yy[ov] / kk[ov]
            return float(np.sum(kk * tr))
        sc = np.array([rev(s) for s in sg])
        slopes = -np.diff(sc) / (sg[1] - sg[0])
        drops = np.where(np.diff(slopes) < -0.5)[0]
        s_knee = float(sg[drops[0] + 1])
        dk = float(slopes[drops[0]] - slopes[drops[0] + 2])
        res = solve_rjtml_nnls(s_grid, Dp, Dm, dG0, 1.0, lam_reg=1e-3, penalty='yield_sym')
        ab[label] = {
            'sigma_C': s0, 'G_plus': 1.0, 'G_minus': 2.0,
            'true_slide': b, 'true_stick': a,
            's_knee': s_knee, 'dk': dk, 'knee_recovered_slide': 0.5 * dk * s_knee,
            'nnls': res,
        }
    out['state_AB'] = ab

    # 100-slider continuous distribution
    rng = np.random.default_rng(123)
    kk2 = rng.uniform(0.5, 2.5, 100)
    yy2 = np.exp(rng.uniform(np.log(0.005), np.log(0.5), 100))
    r2 = rng.uniform(-0.8, 0.99, 100); r2[:20] = 1.0
    xx2 = r2 * yy2 / kk2
    s_grid2 = np.geomspace(1e-4, 2.0, 30)
    s02 = float(np.sum(kk2 * xx2))
    def loop2(s, dsgn):
        xt = xx2.copy()
        for d in (+dsgn * s, -dsgn * s):
            tr = xt + d
            ov = kk2 * np.abs(tr) > yy2
            tr[ov] = np.sign(tr[ov]) * yy2[ov] / kk2[ov]
            xt = tr
        return float(np.sum(kk2 * xt))
    Dp2 = np.array([s02 - loop2(s, +1) for s in s_grid2])
    Dm2 = np.array([loop2(s, -1) - s02 for s in s_grid2])
    dG02 = (Dp2[0] - Dm2[0]) / s_grid2[0]
    res2_sym = solve_rjtml_nnls(s_grid2, Dp2, Dm2, dG02, 1.0, lam_reg=1e-3, penalty='yield_sym')
    res2_rw = solve_rjtml_nnls(s_grid2, Dp2, Dm2, dG02, 1.0, lam_reg=1e-3, penalty='r_weighted')
    out['slider_100'] = {
        'true_slide': float(np.sum(kk2[:20] * xx2[:20])),
        'true_r95': float(np.sum(kk2[r2 >= 0.95] * xx2[r2 >= 0.95])),
        'true_r90': float(np.sum(kk2[r2 >= 0.90] * xx2[r2 >= 0.90])),
        'true_stick': float(np.sum(kk2[20:] * xx2[20:])),
        'true_tot_t': float(np.sum(kk2 * xx2)),
        'M_max': float(0.5 * (Dp2[-1] - Dm2[-1])),
        'nnls_yield_sym': res2_sym,
        'nnls_r_weighted': res2_rw,
    }
    out['raw_ik_nonidentifiability'] = check_raw_ik_nonidentifiability()
    out['static_vw_vs_ik'] = check_static_vw_vs_ik_projection()
    return out


def check_raw_ik_nonidentifiability():
    """
    Exact 2-particle 1-contact boundary non-identifiability certificate (Theorem 3b):
    Two linear-regime overdamped systems with distinct lubrication partitioning
    alpha = d_t / (d_t + 2 R_n) in {0.8, 0.2} share identical lumped boundary parameters
    (eta_H^pure, G_eff, tau, sigma_res(0)) and therefore produce identical boundary shear stress
    sigma_1(t) == sigma_2(t) under arbitrary imposed shear-rate protocols gdot(t)
    (oscillation, cessation hold, step, ramp) while staying strictly compressive (f_n > 0)
    with strictly positive background viscosity (eta_bg > 0), yet their raw Irving-Kirkwood
    contact stresses differ by a factor alpha_1 / alpha_2 = 4.0 at every instant.
    """
    G_eff, tau, eta_pure, sres0, en, A = 10.0, 0.5, 25.0, 5.0, -1.0, 1.0

    def make_sys(alpha):
        kn = G_eff * A / (alpha ** 2 * en ** 2)
        R_tot = 2.0 * kn * tau
        dt_drag = alpha * R_tot
        Rn = 0.5 * (1.0 - alpha) * R_tot
        eta_lub = (dt_drag * Rn / R_tot) * (en ** 2) / A
        eta_bg = eta_pure - eta_lub
        fn0 = -sres0 * A / (alpha * en)
        return dict(alpha=alpha, kn=kn, dt_drag=dt_drag, Rn=Rn, eta_bg=eta_bg, fn0=fn0)

    s1, s2 = make_sys(0.8), make_sys(0.2)
    t_grid = np.linspace(0.0, 1.5, 1501)

    def gdot_fn(ti):
        if ti < 0.4:
            return 0.05 * np.cos(5.0 * ti)
        elif ti < 0.8:
            return 0.0
        elif ti < 1.1:
            return -0.05
        return 0.05 * np.sin(8.0 * ti)

    def sim_sys(sp):
        fn = sp['fn0']
        dt_d, Rn, kn, eb = sp['dt_drag'], sp['Rn'], sp['kn'], sp['eta_bg']
        Rt = dt_d + 2.0 * Rn
        sig, sH, sC, sr, fns = [], [], [], [], []
        for i, ti in enumerate(t_grid):
            gd = gdot_fn(ti)
            vn = (dt_d * en * gd + 2.0 * fn) / Rt
            s_C = -en * fn / A
            s_H = eb * gd + Rn * vn * en / A
            sig.append(s_H + s_C)
            sH.append(s_H)
            sC.append(s_C)
            sr.append(-(dt_d / Rt) * en * fn / A)
            fns.append(fn)
            if i + 1 < len(t_grid):
                h = t_grid[i + 1] - ti
                def rhs(tt, f):
                    return -kn * (dt_d * en * gdot_fn(tt) + 2.0 * f) / Rt
                k1 = rhs(ti, fn)
                k2 = rhs(ti + 0.5 * h, fn + 0.5 * h * k1)
                k3 = rhs(ti + 0.5 * h, fn + 0.5 * h * k2)
                k4 = rhs(ti + h, fn + h * k3)
                fn += (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        return np.array(sig), np.array(sH), np.array(sC), np.array(sr), np.array(fns)

    sig1, sH1, sC1, sr1, fn1 = sim_sys(s1)
    sig2, sH2, sC2, sr2, fn2 = sim_sys(s2)
    return {
        'alpha_1': s1['alpha'], 'alpha_2': s2['alpha'],
        'eta_bg_1': float(s1['eta_bg']), 'eta_bg_2': float(s2['eta_bg']),
        'min_fn_1': float(np.min(fn1)), 'min_fn_2': float(np.min(fn2)),
        'max_sigma_diff': float(np.max(np.abs(sig1 - sig2))),
        'max_sres_diff': float(np.max(np.abs(sr1 - sr2))),
        'sC1_t0': float(sC1[0]), 'sC2_t0': float(sC2[0]),
        'sC_ratio_max_err': float(np.max(np.abs(sC2 / sC1 - s1['alpha'] / s2['alpha']))),
        'sH1_t0': float(sH1[0]), 'sH2_t0': float(sH2[0]),
    }


def check_static_vw_vs_ik_projection():
    """
    Coulomb-admissible 3-contact static-equilibrium counterexamples (Theorem 3c)
    with exact force and torque balance (F_C = 0, tau_C = 0, so sigma_res == sigma_C)
    and full pairwise lubrication (R_n, R_t) on all three contacts, verified by
    solving the exact 3x3 resistance matrix R_UU * u_rate = R_UE:

      (1) Orthogonal 90-degree configuration (mu = 0.5, minimal compressive normals
          f_{n,B1} = f_{n,B2} = f_nB = f0 / (2*mu) = f0 on B1, B2 at +/-(1,1)/sqrt(2),
          f_{n,A} = f0 on A at (-1,1)/sqrt(2), f_{t,A} = 0, f_{t,B1} = +f0/2,
          f_{t,B2} = -f0/2, center-to-center r = 2*a, equal lubrication R_n on all 3
          contacts and R_t on all 3 contacts):
          - Satisfies f_{n,c} > 0, |f_{t,c}| <= mu * f_{n,c}, F_C = 0, tau_C = 0.
          - By B1<->B2 symmetry, p = 0 and omega = 0 for arbitrary R_{n,B}, R_{t,A},
            leaving s = -R_n * a / (d_t + R_n + 2*R_t).
          - Raw IK: sigma_C = sigma_{C,n} = (a/A)*(f0 - 2*f_nB) = -1.0 (100% normal,
            0% tangential).
          - Virtual work transfers Delta_sigma = +(a*f0/A)*R_n/(d_t + R_n + 2*R_t)
            from normal into tangential contacts: at R_n = 1000, d_t = R_t = 1,
            sigma_res_n = -1.9970 (+199.7% of sigma_C) and sigma_res_t = +0.9970
            (-99.7% of sigma_C). (Rotating all three contacts by 90 deg flips the sign
            of sigma_C to +1.0 with identical +199.7% / -99.7% ratios; at mu = 1,
            f_nB = f0/2, sigma_C = 0 splits into -0.9970 normal and +0.9970 tangential.)

      (2) Equilateral 120-degree tripod companion (mu = 0.5, f_B = 1, f_t = mu*f_B,
          f_{n,A} = f_B + sqrt(3)*f_t, equal lubrication R_n, R_t on all 3 contacts):
          - Satisfies f_{n,c} > 0, |f_{t,c}| <= mu * f_{n,c}, F_C = 0, tau_C = 0,
            with strictly positive sigma_C = sigma_res = 2*sqrt(3)*a*f_t/A > 0.
          - Raw IK is identically 50.0% normal / 50.0% tangential for any mu > 0 and
            0 < f_t <= mu*f_B; virtual work shifts monotonically to 0.13% normal /
            99.87% tangential (2.00x positive tangential amplification) at R_n = 1000.
    """
    a, f0, A_cell, d_t, d_r, R_t, mu = 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5
    r = 2.0 * a

    def _solve_3contact(ns, fn, ft, Rn_arr, Rt_arr):
        ts = np.column_stack([-ns[:, 1], ns[:, 0]])
        en = r * ns[:, 0] * ns[:, 1]
        et = 0.5 * r * (ns[:, 0] ** 2 - ns[:, 1] ** 2)
        F_C = np.sum(-fn[:, None] * ns + ft[:, None] * ts, axis=0)
        tau_C = float(np.sum(a * ft))
        coul_margin = float(np.min(mu * fn - np.abs(ft)))
        min_fn = float(np.min(fn))
        cn = np.column_stack([-ns[:, 0], -ns[:, 1], np.zeros(3)])
        ct = np.column_stack([-ts[:, 0], -ts[:, 1], -np.full(3, a)])
        R_UU = np.diag([d_t, d_t, d_r]) + sum(
            Rn_arr[k] * np.outer(cn[k], cn[k]) + Rt_arr[k] * np.outer(ct[k], ct[k]) for k in range(3)
        )
        R_UE = -sum(Rn_arr[k] * en[k] * cn[k] + Rt_arr[k] * et[k] * ct[k] for k in range(3))
        u_rate = np.linalg.solve(R_UU, R_UE)
        vn = cn @ u_rate + en
        vt = ct @ u_rate + et
        sCn = float(np.sum(-en * fn)) / A_cell
        sCt = float(np.sum(et * ft)) / A_cell
        sr_n = float(np.sum(-vn * fn)) / A_cell
        sr_t = float(np.sum(vt * ft)) / A_cell
        return {
            'F_C_norm': float(np.linalg.norm(F_C)),
            'tau_C_abs': abs(tau_C),
            'min_fn': min_fn,
            'coul_margin': coul_margin,
            'sC': sCn + sCt, 'sCn': sCn, 'sCt': sCt,
            's_res': sr_n + sr_t, 'sr_n': sr_n, 'sr_t': sr_t,
        }

    # (1) Orthogonal 90-deg Coulomb-admissible sweep (f_nB = f0 / (2*mu) = f0)
    ns_orth = np.array([[-1.0, 1.0], [1.0, 1.0], [-1.0, -1.0]]) / np.sqrt(2.0)
    fn_B = f0 / (2.0 * mu)
    fn_orth = np.array([f0, fn_B, fn_B])
    ft_orth = np.array([0.0, +0.5 * f0, -0.5 * f0])
    orth_sweep = []
    for Rn in [0.0, 1.0, 10.0, 100.0, 1000.0]:
        rec = _solve_3contact(ns_orth, fn_orth, ft_orth, np.full(3, Rn), np.full(3, R_t))
        delta_ana = (a * f0 / A_cell) * Rn / (d_t + Rn + 2.0 * R_t)
        rec['R_n'] = Rn
        rec['ana_err'] = max(abs(rec['sr_t'] - delta_ana), abs(rec['sr_n'] - (rec['sCn'] - delta_ana)))
        orth_sweep.append(rec)

    # (2) Equilateral 120-deg tripod sweep (strictly positive same-sign transfer, any mu > 0)
    e1 = np.array([-1.0, 1.0]) / np.sqrt(2.0)
    e2 = np.array([-1.0, -1.0]) / np.sqrt(2.0)
    ns_eq = np.array([e1, -0.5 * e1 + 0.5 * np.sqrt(3.0) * e2, -0.5 * e1 - 0.5 * np.sqrt(3.0) * e2])
    fB_eq = 1.0
    ft_eq_val = mu * fB_eq
    fn_eq = np.array([fB_eq + np.sqrt(3.0) * ft_eq_val, fB_eq, fB_eq])
    ft_eq = np.array([0.0, -ft_eq_val, +ft_eq_val])
    eq_sweep = []
    for Rn in [0.0, 1.0, 10.0, 100.0, 1000.0]:
        rec = _solve_3contact(ns_eq, fn_eq, ft_eq, np.full(3, Rn), np.full(3, R_t))
        sC_ana = 2.0 * np.sqrt(3.0) * a * ft_eq_val / A_cell
        frac_n_ana = 0.5 * (d_t + 3.0 * R_t) / (d_t + 1.5 * (Rn + R_t))
        rec['R_n'] = Rn
        rec['ana_err'] = max(abs(rec['sr_n'] - frac_n_ana * sC_ana), abs(rec['sr_t'] - (1.0 - frac_n_ana) * sC_ana))
        eq_sweep.append(rec)

    # (2b) 2-mobile-particle free periodic honeycomb (ZERO pinned disks, F_C=0, tau_C=0 on both particles)
    cn6 = np.column_stack([-ns_eq[:, 0], -ns_eq[:, 1], np.zeros(3), ns_eq[:, 0], ns_eq[:, 1], np.zeros(3)])
    ct6 = np.column_stack([-np.column_stack([-ns_eq[:, 1], ns_eq[:, 0]]), -np.full(3, a),
                            np.column_stack([-ns_eq[:, 1], ns_eq[:, 0]]), -np.full(3, a)])
    en_eq = r * ns_eq[:, 0] * ns_eq[:, 1]
    et_eq = 0.5 * r * (ns_eq[:, 0] ** 2 - ns_eq[:, 1] ** 2)
    F_C6 = np.sum(fn_eq[:, None] * cn6 - ft_eq[:, None] * ct6, axis=0)
    Rn_hc = 1000.0
    R_UU6 = np.diag([d_t, d_t, d_r, d_t, d_t, d_r]) + sum(
        Rn_hc * np.outer(cn6[k], cn6[k]) + R_t * np.outer(ct6[k], ct6[k]) for k in range(3)
    )
    R_UE6 = -sum(Rn_hc * en_eq[k] * cn6[k] + R_t * et_eq[k] * ct6[k] for k in range(3))
    u6 = np.linalg.solve(R_UU6, R_UE6)
    vn6 = cn6 @ u6 + en_eq; vt6 = ct6 @ u6 + et_eq
    sCn6 = float(np.sum(-en_eq * fn_eq)) / A_cell; sCt6 = float(np.sum(et_eq * ft_eq)) / A_cell
    srn6 = float(np.sum(-vn6 * fn_eq)) / A_cell; srt6 = float(np.sum(vt6 * ft_eq)) / A_cell
    frac_n_hc = 0.5 * (0.5 * d_t + 3.0 * R_t) / (0.5 * d_t + 1.5 * (Rn_hc + R_t))
    honeycomb_free = {
        'R_n': Rn_hc, 'F_C_norm': float(np.linalg.norm(F_C6)), 'tau_C_abs': float(max(abs(F_C6[2]), abs(F_C6[5]))),
        'min_fn': float(np.min(fn_eq)), 'coul_margin': float(np.min(mu * fn_eq - np.abs(ft_eq))),
        'sC': sCn6 + sCt6, 'sCn': sCn6, 'sCt': sCt6, 's_res': srn6 + srt6, 'sr_n': srn6, 'sr_t': srt6,
        'ana_err': max(abs(srn6 - frac_n_hc * (sCn6 + sCt6)), abs(srt6 - (1.0 - frac_n_hc) * (sCn6 + sCt6))),
    }

    # (1b) Additional orthogonal edge cases: strictly interior f_nB=2*f0, 90-deg rotated (sC=+1), mu=1 zero-stress (sC=0)
    rec_int = _solve_3contact(ns_orth, np.array([f0, 2.0 * f0, 2.0 * f0]), ft_orth, np.full(3, 1000.0), np.full(3, R_t))
    d_ana_hi = (a * f0 / A_cell) * 1000.0 / (d_t + 1000.0 + 2.0 * R_t)
    rec_int['R_n'] = 1000.0
    rec_int['ana_err'] = max(abs(rec_int['sr_t'] - d_ana_hi), abs(rec_int['sr_n'] - (rec_int['sCn'] - d_ana_hi)))

    ns_rot = np.array([[1.0, 1.0], [-1.0, 1.0], [1.0, -1.0]]) / np.sqrt(2.0)
    rec_rot = _solve_3contact(ns_rot, fn_orth, np.array([0.0, -0.5 * f0, +0.5 * f0]), np.full(3, 1000.0), np.full(3, R_t))
    rec_rot['R_n'] = 1000.0
    rec_rot['ana_err'] = max(abs(rec_rot['sr_t'] + d_ana_hi), abs(rec_rot['sr_n'] - (rec_rot['sCn'] + d_ana_hi)))

    mu_orig = mu
    mu = 1.0
    rec_zero = _solve_3contact(ns_orth, np.array([f0, 0.5 * f0, 0.5 * f0]), ft_orth, np.full(3, 1000.0), np.full(3, R_t))
    mu = mu_orig
    rec_zero['R_n'] = 1000.0
    rec_zero['ana_err'] = max(abs(rec_zero['sC']), abs(rec_zero['sr_t'] - d_ana_hi), abs(rec_zero['sr_n'] + d_ana_hi))

    return {
        'orthogonal_90deg': orth_sweep,
        'orthogonal_interior_fnB2': rec_int,
        'orthogonal_rot90_pos_sC': rec_rot,
        'orthogonal_mu1_zero_sC': rec_zero,
        'equilateral_120deg': eq_sweep,
        'honeycomb_2free': honeycomb_free,
        'mu': mu, 'f_nB': fn_B,
    }


if __name__ == '__main__':
    import json
    print(json.dumps(run_synthetic_checks(), indent=2))
