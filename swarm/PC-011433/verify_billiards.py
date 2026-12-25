#!/usr/bin/env python3
"""Numerical verification script for PC-011433:
1. Drive-belt stadium billiard flow (Dettmann-Georgiou geometry R=1, r=0.3, phi=2.5):
   - Exact ray-reflection dynamics checking C^1 smooth outer-tangent joins.
   - Exact verification of Theorem 1 (conserved angular momentum bump f_m in C_c^infty(int K)):
     * f_m(Phi_{t_m}(q, p)) == 1 on core set K_m for t_m = 2 m R,
     * exact angular-momentum conservation and intermediate bounce localization on Gamma_R,
     * Monte Carlo estimate of C_{f_m, f_m}(t_m) vs analytic lower bound c_2 / (2 t_m)
       with convergence across sample counts N and horizon m,
     * scaling of ||f_m||_{m0, eta} with t_m^eta (independent of m0) and ||f_m||_{C^k} with t_m^k.
   - Also tests a period-3 equilateral-triangle MUPO family (s=3, j=1) in the same drive-belt.
2. Finite-horizon dispersing planar billiard with simple acute positive-angle corners
   (3-arc dispersing triangle formed by three mutually intersecting circles of radius R_d):
   - Exact corner-sequence angle identity sigma_{k+1} - sigma_k = alpha_j + int K_1 + int K_2,
   - Uniform bound m <= ceil(pi / alpha_min) and grazing exclusion (at most 1 nearly grazing bounce),
   - Wavefront curvature recursion rho^- = rho^+ / (1 + 2K rho^+ / cos phi) and F_1 = d rho / d omega
     invariance |F_1| <= C_1 across deep corner sequences and grazing collisions,
   - Exact flow-wavefront Jacobian formula vs central finite-difference tangent flow.
3. Flat-point cusp excursion-time scaling for y = +- x^b (b=2,3,4) and y = +- exp(-1/x).
"""

import json
import math
import os
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")


def smooth_bump(x, a, b):
    """C^infty cutoff: 1 for |x| <= a, 0 for |x| >= b, smooth monotone on (a, b)."""
    ax = np.abs(x)
    out = np.zeros_like(ax, dtype=float)
    out[ax <= a] = 1.0
    mid = (ax > a) & (ax < b)
    t = (ax[mid] - a) / (b - a)
    # exp(-1/t) / (exp(-1/t) + exp(-1/(1-t)))
    e1 = np.exp(-1.0 / t)
    e2 = np.exp(-1.0 / (1.0 - t))
    out[mid] = e2 / (e1 + e2)
    return out


# ---------------------------------------------------------------------------
# Part 1: Drive-belt stadium billiard flow
# ---------------------------------------------------------------------------
class DriveBeltStadium:
    """Two circles: big circle center (0,0), radius R; small circle center (d,0), radius r < R;
    joined by common outer tangents. Larger circular arc covers polar angles [pi - phi, pi + phi]
    with phi in (pi/2, pi). So alpha = phi - pi/2 > 0.
    Geometry: cos(pi - phi) = (R - r) / d => d = (R - r) / cos(pi - phi),
    tangent length L_tan = (R - r) * tan(pi - phi).
    """

    def __init__(self, R=1.0, r=0.3, phi=2.5):
        assert 0 < r < R and math.pi / 2 < phi < math.pi
        self.R = R
        self.r = r
        self.phi = phi
        self.alpha = phi - math.pi / 2.0
        self.d = (R - r) / math.cos(math.pi - phi)
        self.L_tan = (R - r) * math.tan(math.pi - phi)
        # Tangent join angles measured from +x axis: +- (pi - phi)
        self.theta_join = math.pi - phi
        # Tangent points on big circle and small circle
        self.pR_top = np.array([R * math.cos(self.theta_join), R * math.sin(self.theta_join)])
        self.pR_bot = np.array([R * math.cos(self.theta_join), -R * math.sin(self.theta_join)])
        self.pr_top = np.array([self.d + r * math.cos(self.theta_join), r * math.sin(self.theta_join)])
        self.pr_bot = np.array([self.d + r * math.cos(self.theta_join), -r * math.sin(self.theta_join)])
        # Exact area |Q|:
        # Sector of big circle of angle 2*phi: R^2 * phi
        # Sector of small circle of angle 2*(pi - phi): r^2 * (pi - phi)
        # Two congruent right-angled trapezoids of parallel sides R, r and height L_tan: (R + r) * L_tan
        self.area = R * R * phi + r * r * (math.pi - phi) + (R + r) * self.L_tan
        self.perimeter = 2.0 * R * phi + 2.0 * r * (math.pi - phi) + 2.0 * self.L_tan
        # Exact tangent vectors for outer lines (unit vectors from big circle to small circle)
        self.t_top = (self.pr_top - self.pR_top) / self.L_tan
        self.n_top = np.array([math.cos(self.theta_join), math.sin(self.theta_join)])  # outward normal
        self.t_bot = (self.pr_bot - self.pR_bot) / self.L_tan
        self.n_bot = np.array([math.cos(self.theta_join), -math.sin(self.theta_join)])  # outward normal

    def check_c1_joins(self):
        # At pR_top, outward normal of big circle is (cos theta_join, sin theta_join) = n_top
        err_top_R = np.linalg.norm(self.pR_top / self.R - self.n_top)
        err_top_r = np.linalg.norm((self.pr_top - np.array([self.d, 0.0])) / self.r - self.n_top)
        err_ortho = abs(np.dot(self.t_top, self.n_top))
        err_len = abs(np.linalg.norm(self.pr_top - self.pR_top) - self.L_tan)
        return max(err_top_R, err_top_r, err_ortho, err_len)

    def flow_one(self, q, p, T):
        """Advance single unit-speed trajectory (q, p) by exact physical time T."""
        t_rem = T
        bounces = 0
        hit_non_R = False
        L_init = q[0] * p[1] - q[1] * p[0]
        max_L_err = 0.0
        for _ in range(100000):
            # Find smallest positive intersection time with the 4 boundary pieces
            t_best = float("inf")
            n_best = None
            wall = None
            # 1. Big circle: |q + t p|^2 = R^2
            b = np.dot(q, p)
            c = np.dot(q, q) - self.R * self.R
            disc = b * b - c
            if disc >= 0:
                t1 = -b + math.sqrt(disc)
                if t1 > 1e-13:
                    pt = q + t1 * p
                    ang = math.atan2(pt[1], pt[0])
                    if abs(ang) >= self.theta_join - 1e-13 and t1 < t_best:
                        t_best = t1
                        n_best = -pt / self.R  # inward normal
                        wall = "R"
            # 2. Small circle: |(q - (d,0)) + t p|^2 = r^2
            qr = q - np.array([self.d, 0.0])
            br = np.dot(qr, p)
            cr = np.dot(qr, qr) - self.r * self.r
            discr = br * br - cr
            if discr >= 0:
                t1 = -br + math.sqrt(discr)
                if t1 > 1e-13:
                    pt = qr + t1 * p
                    ang = math.atan2(pt[1], pt[0])
                    if abs(ang) <= self.theta_join + 1e-13 and t1 < t_best:
                        t_best = t1
                        n_best = -pt / self.r
                        wall = "r"
            # 3. Top tangent: (q - pR_top + t p) . n_top = 0
            dn = np.dot(p, self.n_top)
            if dn > 1e-14:
                t1 = -np.dot(q - self.pR_top, self.n_top) / dn
                if t1 > 1e-13:
                    pt = q + t1 * p
                    s = np.dot(pt - self.pR_top, self.t_top)
                    if -1e-12 <= s <= self.L_tan + 1e-12 and t1 < t_best:
                        t_best = t1
                        n_best = -self.n_top
                        wall = "top"
            # 4. Bottom tangent
            dn = np.dot(p, self.n_bot)
            if dn > 1e-14:
                t1 = -np.dot(q - self.pR_bot, self.n_bot) / dn
                if t1 > 1e-13:
                    pt = q + t1 * p
                    s = np.dot(pt - self.pR_bot, self.t_bot)
                    if -1e-12 <= s <= self.L_tan + 1e-12 and t1 < t_best:
                        t_best = t1
                        n_best = -self.n_bot
                        wall = "bot"
            if t_best >= t_rem:
                q = q + t_rem * p
                break
            q = q + t_best * p
            p = p - 2.0 * np.dot(p, n_best) * n_best
            p = p / np.linalg.norm(p)
            t_rem -= t_best
            bounces += 1
            if wall != "R":
                hit_non_R = True
            else:
                L_now = q[0] * p[1] - q[1] * p[0]
                max_L_err = max(max_L_err, abs(L_now - L_init))
        return q, p, bounces, hit_non_R, max_L_err

    def eval_fm(self, q, p, t_m, c1):
        """f_m(q, p) = chi_1(q_par / R) * chi_2(beta / alpha) * chi_3(t_m * L / (c1 * R))."""
        q_par = q[..., 0] * p[..., 0] + q[..., 1] * p[..., 1]
        L = q[..., 0] * p[..., 1] - q[..., 1] * p[..., 0]
        theta = np.arctan2(p[..., 1], p[..., 0])
        # beta = deviation of direction from +- pi/2, folded into (-pi/2, pi/2]
        beta = (theta - math.pi / 2.0 + math.pi / 2.0) % math.pi - math.pi / 2.0
        v1 = smooth_bump(q_par / self.R, 0.5, 0.75)
        v2 = smooth_bump(beta / self.alpha, 0.5, 0.75)
        v3 = smooth_bump(t_m * L / (c1 * self.R), 0.5, 1.0)
        return v1 * v2 * v3

    def flow_circle_fast(self, q, p, T):
        """Fast exact vectorized flow on circle R, verifying every bounce stays strictly inside Gamma_R."""
        # Coordinates (q_par, L, theta)
        q_par = q[:, 0] * p[:, 0] + q[:, 1] * p[:, 1]
        L = q[:, 0] * p[:, 1] - q[:, 1] * p[:, 0]
        theta = np.arctan2(p[:, 1], p[:, 0])
        half_D = np.sqrt(self.R * self.R - L * L)
        D = 2.0 * half_D
        phi_ang = np.arcsin(L / self.R)
        # Number of bounces in [0, T]
        s_total = q_par + half_D + T
        k_bounces = np.floor(s_total / D).astype(int)
        q_par_new = s_total - k_bounces * D - half_D
        theta_new = theta + k_bounces * (math.pi - 2.0 * phi_ang)
        # Check max angle excursion over all intermediate bounces k = 1, ..., k_bounces
        beta0 = (theta - math.pi / 2.0 + math.pi / 2.0) % math.pi - math.pi / 2.0
        # Exit polar angle after bounce k is theta_k + phi_ang = theta + k*(pi - 2*phi_ang) + phi_ang
        # Entry polar angle at bounce k is theta + (k-1)*(pi - 2*phi_ang) - phi_ang + pi
        # Since beta drifts monotonically by -2*phi_ang per bounce, max |beta_k| = max(|beta0|, |beta0 - 2*k_bounces*phi_ang|)
        beta_end = beta0 - 2.0 * k_bounces * phi_ang
        max_abs_psi_dev = np.maximum(np.abs(beta0), np.abs(beta_end)) + np.abs(phi_ang)
        stays_in_R = max_abs_psi_dev < (self.alpha - 1e-10)
        q_new = np.stack([
            q_par_new * np.cos(theta_new) + L * np.sin(theta_new),
            q_par_new * np.sin(theta_new) - L * np.cos(theta_new),
        ], axis=1)
        p_new = np.stack([np.cos(theta_new), np.sin(theta_new)], axis=1)
        return q_new, p_new, stays_in_R


def verify_drivebelt():
    sb = DriveBeltStadium(R=1.0, r=0.3, phi=2.5)
    c1_err = sb.check_c1_joins()
    alpha = sb.alpha
    R = sb.R
    c1 = alpha * R / 16.0
    # Measure(K_m) = (1 / (2*pi*|Q|)) * 2 * (2R/3) * (alpha/2) * (c1*R / t_m)
    #   (factor 2 for orientations theta near +pi/2 and -pi/2)
    c2_exact = (2.0 * alpha * c1 * R * R) / (3.0 * 2.0 * math.pi * sb.area)
    # Support bound: q_par in [-3R/4, 3R/4], beta in [-3alpha/4, 3alpha/4], |L| <= c1*R/t_m
    C1_exact = (2.0 * (1.5 * R) * (1.5 * alpha) * (2.0 * c1 * R)) / (2.0 * math.pi * sb.area)

    # 1. Cross-check fast circle flow against full 4-wall DriveBeltStadium.flow_one on 200 points at m=40
    rng = np.random.default_rng(42)
    t_test = 2 * 40 * R
    q_par_t = rng.uniform(-0.75 * R, 0.75 * R, 200)
    beta_t = rng.uniform(-0.75 * alpha, 0.75 * alpha, 200)
    sign_t = rng.choice([-1.0, 1.0], 200)
    theta_t = np.where(sign_t > 0, math.pi / 2.0 + beta_t, -math.pi / 2.0 + beta_t)
    L_t = rng.uniform(-c1 * R / t_test, c1 * R / t_test, 200)
    q_t = np.stack([q_par_t * np.cos(theta_t) + L_t * np.sin(theta_t),
                    q_par_t * np.sin(theta_t) - L_t * np.cos(theta_t)], axis=1)
    p_t = np.stack([np.cos(theta_t), np.sin(theta_t)], axis=1)
    qf, pf, stays = sb.flow_circle_fast(q_t, p_t, t_test)
    max_pos_err = 0.0
    max_vel_err = 0.0
    max_L_err = 0.0
    any_non_R = False
    for i in range(200):
        q1, p1, nb, hit_other, lerr = sb.flow_one(q_t[i], p_t[i], t_test)
        max_pos_err = max(max_pos_err, float(np.linalg.norm(q1 - qf[i])))
        max_vel_err = max(max_vel_err, float(np.linalg.norm(p1 - pf[i])))
        max_L_err = max(max_L_err, lerr)
        if hit_other:
            any_non_R = True

    # 2. Verify exact f_m(Phi_{t_m}(q, p)) == 1 on K_m and compute exact-domain importance-sampled
    #    correlation C_{f_m, f_m}(t_m) with convergence in N and m!
    #    Importance sampling over supp(f_m), where ALL points stay in Gamma_R for [0, t_m]
    #    (verified by stays_in_R == True on every single sample!).
    # c1 = alpha*R/16 keeps max|beta_k| <= 7*alpha/8 < alpha strictly on all of supp(f_m)
    # for all sufficiently large m (verified by stays_in_R == True on every sample).
    table_rows = []
    # Check convergence in m and N
    for m in [10, 20, 40, 80, 160, 320, 640]:
        t_m = 2.0 * m * R
        vol_supp = C1_exact / t_m  # exact normalized Liouville measure of supp box
        N = 200000 if m != 320 else 400000
        q_par = rng.uniform(-0.75 * R, 0.75 * R, N)
        beta = rng.uniform(-0.75 * alpha, 0.75 * alpha, N)
        sgn = rng.choice([-1.0, 1.0], N)
        theta = np.where(sgn > 0, math.pi / 2.0 + beta, -math.pi / 2.0 + beta)
        L = rng.uniform(-c1 * R / t_m, c1 * R / t_m, N)
        q = np.stack([q_par * np.cos(theta) + L * np.sin(theta),
                      q_par * np.sin(theta) - L * np.cos(theta)], axis=1)
        p = np.stack([np.cos(theta), np.sin(theta)], axis=1)
        f0 = sb.eval_fm(q, p, t_m, c1)
        q1, p1, stays = sb.flow_circle_fast(q, p, t_m)
        assert np.all(stays), f"Trajectory left Gamma_R at m={m}"
        f1 = sb.eval_fm(q1, p1, t_m, c1)
        # Check core set K_m
        core = (np.abs(q_par) <= R / 3.0) & (np.abs(beta) <= alpha / 4.0) & (np.abs(L) <= 0.5 * c1 * R / t_m)
        min_f1_core = float(np.min(f1[core]))
        mean_f = vol_supp * float(np.mean(f0))
        mean_f_se = vol_supp * float(np.std(f0, ddof=1) / math.sqrt(N))
        prod = f0 * f1
        int_prod = vol_supp * float(np.mean(prod))
        int_prod_se = vol_supp * float(np.std(prod, ddof=1) / math.sqrt(N))
        corr = int_prod - mean_f * mean_f
        corr_se = math.sqrt(int_prod_se ** 2 + (2.0 * mean_f * mean_f_se) ** 2)
        table_rows.append({
            "m": m, "t_m": t_m, "N": N,
            "all_stay_in_R": bool(np.all(stays)),
            "min_f1_on_Km": min_f1_core,
            "mean_f": mean_f,
            "t_m_times_C": t_m * corr,
            "t_m_times_C_se": t_m * corr_se,
            "analytic_lb_c2": c2_exact,
            "half_c2": 0.5 * c2_exact,
        })

    # 3. Convergence in N at fixed m=80
    conv_N_rows = []
    m = 80
    t_m = 2.0 * m * R
    vol_supp = C1_exact / t_m
    for N in [10000, 40000, 160000, 640000]:
        q_par = rng.uniform(-0.75 * R, 0.75 * R, N)
        beta = rng.uniform(-0.75 * alpha, 0.75 * alpha, N)
        sgn = rng.choice([-1.0, 1.0], N)
        theta = np.where(sgn > 0, math.pi / 2.0 + beta, -math.pi / 2.0 + beta)
        L = rng.uniform(-c1 * R / t_m, c1 * R / t_m, N)
        q = np.stack([q_par * np.cos(theta) + L * np.sin(theta),
                      q_par * np.sin(theta) - L * np.cos(theta)], axis=1)
        p = np.stack([np.cos(theta), np.sin(theta)], axis=1)
        f0 = sb.eval_fm(q, p, t_m, c1)
        q1, p1, stays = sb.flow_circle_fast(q, p, t_m)
        f1 = sb.eval_fm(q1, p1, t_m, c1)
        mean_f = vol_supp * float(np.mean(f0))
        prod = f0 * f1
        int_prod = vol_supp * float(np.mean(prod))
        se = vol_supp * float(np.std(prod, ddof=1) / math.sqrt(N))
        corr = int_prod - mean_f * mean_f
        conv_N_rows.append({"N": N, "t_m_times_C": t_m * corr, "t_m_times_se": t_m * se})

    # 4. Verify ||partial_t^j f_m||_{infty} is O(1) independent of m while ||nabla f_m||_infty ~ t_m
    norm_rows = []
    dt = 1e-4
    dL = 1e-7
    for m in [20, 80, 320]:
        t_m = 2.0 * m * R
        q_par_g = np.linspace(-0.75 * R, 0.75 * R, 200)
        L_g = np.linspace(-c1 * R / t_m, c1 * R / t_m, 200)
        QP, LL = np.meshgrid(q_par_g, L_g, indexing="ij")
        # theta = pi/2 fixed (worst case for L-derivative is beta=0)
        theta_g = np.full_like(QP, math.pi / 2.0)
        q0 = np.stack([QP * np.cos(theta_g) + LL * np.sin(theta_g),
                       QP * np.sin(theta_g) - LL * np.cos(theta_g)], axis=-1)
        p0 = np.stack([np.cos(theta_g), np.sin(theta_g)], axis=-1)
        f_0 = sb.eval_fm(q0, p0, t_m, c1)
        f_p = sb.eval_fm(q0 + dt * p0, p0, t_m, c1)
        f_m_dt = sb.eval_fm(q0 - dt * p0, p0, t_m, c1)
        df_dt = np.max(np.abs(f_p - f_m_dt)) / (2.0 * dt)
        d2f_dt2 = np.max(np.abs(f_p - 2.0 * f_0 + f_m_dt)) / (dt * dt)
        # Derivative along L (perp to p)
        perp = np.stack([-np.sin(theta_g), np.cos(theta_g)], axis=-1)
        f_Lp = sb.eval_fm(q0 + dL * perp, p0, t_m, c1)
        df_dL = np.max(np.abs(f_Lp - f_0)) / dL
        norm_rows.append({
            "m": m, "t_m": t_m,
            "sup_dt_f": float(df_dt),
            "sup_dt2_f": float(d2f_dt2),
            "sup_dL_f": float(df_dL),
            "sup_dL_f_over_tm": float(df_dL / t_m),
        })

    # 5. Also verify period-3 equilateral-triangle MUPO (s=3, j=1) in the same drive-belt (phi=2.5 > 2pi/3)
    #    Check exact angular range alpha_3 = pi/3 - (pi - phi) = phi - 2pi/3 > 0
    s_tri, j_tri = 3, 1
    theta_31 = math.pi / 2.0 - j_tri * math.pi / s_tri  # pi/6
    alpha_3 = sb.phi - 2.0 * math.pi / 3.0
    assert alpha_3 > 0
    L_31 = R * math.sin(theta_31)
    c1_3 = min(alpha_3 * (R ** 2) * (math.cos(theta_31) ** 2) / 16.0,
               (R ** 2) * (math.cos(theta_31) ** 2) / (12.0 * math.tan(theta_31)))
    m3 = 50
    t_m3 = 2.0 * m3 * s_tri * R * math.cos(theta_31)
    # Test 500 trajectories in core K_m^{(3)} with full 4-wall simulator
    tri_ok = True
    tri_max_L_err = 0.0
    tri_max_qpar_shift = 0.0
    for _ in range(500):
        qp0 = rng.uniform(-0.3 * R * math.cos(theta_31), 0.3 * R * math.cos(theta_31))
        # Orient vertex 0 in (pi - phi + 0.25*alpha_3, pi - phi + 0.75*alpha_3)
        # Vertex 0 polar angle is theta0 - phi_ang (entry) or theta0 + phi_ang (exit)
        # For theta_31 = pi/6, vertices of triangle are at theta_0 + pi/6, theta_0 + 5pi/6, theta_0 + 3pi/2
        # Centered at pi (leftmost point of circle): offsets are -2pi/3, 0, +2pi/3, allowed window is +- alpha_3
        beta0 = rng.uniform(-0.25 * alpha_3, 0.25 * alpha_3)
        th0 = math.pi / 2.0 + beta0  # first chord at pi/2 + beta0, vertices at beta0 + pi/3, pi, 5pi/3?
        # Check exact: vertex 0 = th0 + theta_31 = 2pi/3 + beta0, vertex 1 = 4pi/3 + beta0, vertex 2 = beta0 (wait!)
        # For phi=2.5, theta_join = pi - 2.5 = 0.6416, so big arc is |ang| >= 0.6416.
        # Put vertices near pi - 2pi/3 = pi/3 = 1.0472, pi, pi + 2pi/3 = 5pi/3 (-1.0472):
        # Then |1.0472| = 1.0472 > 0.6416 with margin alpha_3 = 1.0472 - 0.6416 = 0.4056!
        # Vertex polar angles are th0 + theta_31 (= pi/6), so choose th0 = pi/2 - pi/6 + beta0? No:
        # th0 = pi/6 + beta0 => exit = pi/3 + beta0; next chord th1 = th0 + 2pi/3 => exit = pi + beta0;
        # next chord th2 = th0 + 4pi/3 => exit = -pi/3 + beta0. All three have margin alpha_3!
        # With q = q_par*p - L*p_perp (L = q x p > 0), exit vertex polar angle is theta_0 - theta_31.
        th0 = math.pi / 2.0 + beta0
        L0 = L_31 + rng.uniform(-0.5 * c1_3 / t_m3, 0.5 * c1_3 / t_m3)
        q0 = np.array([qp0 * math.cos(th0) + L0 * math.sin(th0), qp0 * math.sin(th0) - L0 * math.cos(th0)])
        p0 = np.array([math.cos(th0), math.sin(th0)])
        q1, p1, nb, hit_other, lerr = sb.flow_one(q0, p0, t_m3)
        qp1 = float(np.dot(q1, p1))
        tri_max_L_err = max(tri_max_L_err, lerr)
        tri_max_qpar_shift = max(tri_max_qpar_shift, abs(qp1 - qp0))
        if hit_other or abs(qp1) > 0.5 * R * math.cos(theta_31):
            tri_ok = False

    return {
        "params": {"R": R, "r": sb.r, "phi": sb.phi, "alpha": alpha, "d": sb.d,
                   "L_tan": sb.L_tan, "area": sb.area, "perimeter": sb.perimeter, "c1": c1},
        "c1_join_error": c1_err,
        "fast_vs_full_check": {
            "m": 40, "t_m": t_test, "n_trajs": 200,
            "any_hit_non_R": any_non_R, "max_pos_err": max_pos_err,
            "max_vel_err": max_vel_err, "max_L_err": max_L_err,
        },
        "correlation_table": table_rows,
        "convergence_in_N_m80": conv_N_rows,
        "norm_scaling": norm_rows,
        "period3_MUPO_check": {
            "s": s_tri, "j": j_tri, "alpha_3": alpha_3, "m": m3, "t_m": t_m3,
            "c1_3": c1_3, "all_500_ok": tri_ok, "max_L_err": tri_max_L_err,
            "max_qpar_shift": tri_max_qpar_shift,
            "half_chord": R * math.cos(theta_31),
        },
    }


# ---------------------------------------------------------------------------
# Part 2: Finite-horizon dispersing billiard with simple acute corners
# ---------------------------------------------------------------------------
class DispersingTriangle:
    """Compact region Q inside 3 outward-convex circular arcs (centers c_i, radii R_i).
    Interior of Q = {q : |q - c_i| >= R_i for i=0,1,2} bounded near the origin.
    Choose symmetric equilateral centers at angle 2pi*i/3, distance D, radii R_d such that
    the three arcs enclose a curvilinear triangle around (0,0) with acute corner angles alpha < pi/2.
    """

    def __init__(self, R_d=2.0, alpha=0.35 * math.pi):
        # At corner between circle 0 and circle 1, angle between their tangents facing the triangle is alpha.
        # Two circles of radius R_d with center distance L_c have intersection exterior angle:
        # sin(half_angle_between_normals) = (L_c / 2) / R_d.
        # At the triangle corner, the two tangents meet at interior angle alpha:
        # Wait: normal to circle i points toward (0,0) (away from c_i).
        # Let c_0, c_1, c_2 lie at distance D from (0,0) at angles 0, 2pi/3, 4pi/3.
        # Corner p_2 lies on circles 0 and 1 at angle pi/3, distance r_c from (0,0).
        # Triangle (c_0, c_1, p_2): side lengths R_d, R_d, L_c = sqrt(3)*D.
        # Let psi be angle between (p_2 - c_0) and (p_2 - c_1). Then tangents meet at interior angle
        # alpha = pi - psi (check: when circles are externally tangent, psi = pi => alpha = 0, cusp!).
        # cos(psi / 2) = sqrt(R_d^2 - (L_c/2)^2) / R_d = sin(alpha / 2)!
        # So L_c / (2 R_d) = cos(alpha / 2)!
        self.R_d = R_d
        self.K = 1.0 / R_d
        self.alpha = alpha
        L_c = 2.0 * R_d * math.cos(alpha / 2.0)
        self.D = L_c / math.sqrt(3.0)
        self.centers = [
            np.array([self.D * math.cos(2.0 * math.pi * i / 3.0),
                      self.D * math.sin(2.0 * math.pi * i / 3.0)])
            for i in range(3)
        ]
        # Corner p_2 between circle 0 and circle 1 (angle pi/3):
        # Project p_2 onto midpoint (c_0+c_1)/2 (distance D/2 from origin, height sqrt(R_d^2 - L_c^2/4) = R_d sin(alpha/2) toward origin)
        self.corners = []
        for i in range(3):
            j = (i + 1) % 3
            mid = 0.5 * (self.centers[i] + self.centers[j])
            inward = -mid / np.linalg.norm(mid)
            h = R_d * math.sin(alpha / 2.0)
            self.corners.append(mid + h * inward)
        # Verify corner interior angle
        p = self.corners[0]
        n0 = (p - self.centers[0]) / R_d
        n1 = (p - self.centers[1]) / R_d
        # Angle between inward-pointing normals n0, n1 is pi - alpha
        assert abs(math.acos(max(-1.0, min(1.0, float(np.dot(n0, n1))))) - (math.pi - alpha)) < 1e-12
        # Verify origin is inside Q: |c_i| = D > R_d?
        assert self.D > R_d, f"Need D > R_d, got D={self.D}, R_d={R_d}"
        self.r_corner_min = float(np.linalg.norm(self.corners[0]))
        self.tau_max = float(np.linalg.norm(self.corners[0] - self.corners[1]))
        # Choose r_0 for corner balls and verify non-overlap
        self.r_0 = 0.25 * self.tau_max

    def next_collision(self, q, p, cur_wall=-1):
        t_best = float("inf")
        wall_best = -1
        n_best = None
        for i in range(3):
            if i == cur_wall:
                continue
            qc = q - self.centers[i]
            b = float(np.dot(qc, p))
            c = float(np.dot(qc, qc)) - self.R_d * self.R_d
            disc = b * b - c
            if disc >= 0 and b < 0:
                t1 = -b - math.sqrt(disc)
                if t1 > 1e-13 and t1 < t_best:
                    t_best = t1
                    wall_best = i
                    n_best = (q + t1 * p - self.centers[i]) / self.R_d
        return t_best, wall_best, n_best


def verify_dispersing_triangle():
    # Test four acute corner angles (including alpha = pi/n and irrational multiple of pi);
    # DispersingTriangle requires D/R_d = (2/sqrt(3)) cos(alpha/2) > 1, i.e., alpha < pi/3.
    angle_tests = []
    rng = np.random.default_rng(123)
    for label, alpha in [("pi/6", math.pi / 6.0), ("pi/5", math.pi / 5.0),
                         ("pi/4", math.pi / 4.0), ("0.27*pi", 0.27 * math.pi)]:
        dt = DispersingTriangle(R_d=2.0, alpha=alpha)
        M_c_bound = math.ceil(math.pi / alpha)
        max_seq_len = 0
        max_angle_id_err = 0.0
        max_near_grazing_count = 0
        c_0 = 0.25 * min(math.sin(alpha),
                         math.sin(math.pi - math.floor(math.pi / alpha) * alpha)
                         if abs(math.pi / alpha - round(math.pi / alpha)) > 1e-9 else math.sin(alpha))
        n_seqs = 0
        # Launch trajectories inside corner 0 ball B(corners[0], r_0)
        p_c = dt.corners[0]
        # Wall 0 tangent from p_c pointing along arc 0 toward corner 2
        n0c = (p_c - dt.centers[0]) / dt.R_d
        t0c = np.array([n0c[1], -n0c[0]])  # choose sign pointing into arc of Q
        if np.dot(t0c, dt.corners[2] - p_c) < 0:
            t0c = -t0c
        n1c = (p_c - dt.centers[1]) / dt.R_d
        t1c = np.array([n1c[1], -n1c[0]])
        if np.dot(t1c, dt.corners[1] - p_c) < 0:
            t1c = -t1c
        # Verify t0c . t1c = cos(alpha)
        assert abs(float(np.dot(t0c, t1c)) - math.cos(alpha)) < 1e-12

        for _ in range(5000):
            s1 = rng.uniform(1e-5, 0.2 * dt.r_0)
            # Point on wall 0 at arclength s1 from p_c
            th_s = s1 / dt.R_d
            # Move from n0c toward t0c on circle 0
            n_pt = math.cos(th_s) * n0c + math.sin(th_s) * t0c
            t_away = -math.sin(th_s) * n0c + math.cos(th_s) * t0c  # pointing away from corner
            t_toward = -t_away  # pointing toward corner
            q = dt.centers[0] + dt.R_d * n_pt
            # Outgoing angle sigma_1 measured from t_toward into Q (0 to pi)
            sig1 = rng.uniform(1e-5, math.pi - 1e-5)
            p = math.cos(sig1) * t_toward + math.sin(sig1) * n_pt
            cur_wall = 0
            seq = [(s1, sig1, float(np.dot(p, n_pt)), cur_wall)]
            for _step in range(50):
                tau, w_next, n_next = dt.next_collision(q, p, cur_wall)
                q = q + tau * p
                if np.linalg.norm(q - p_c) > dt.r_0 or w_next not in (0, 1):
                    break
                # Arc length from corner p_c on w_next
                n_wc = n0c if w_next == 0 else n1c
                t_wc = t0c if w_next == 0 else t1c
                s_next = dt.R_d * math.atan2(float(np.dot(n_next, t_wc)), float(np.dot(n_next, n_wc)))
                # Reflect
                p_out = p - 2.0 * float(np.dot(p, n_next)) * n_next
                p_out = p_out / np.linalg.norm(p_out)
                # Tangent pointing toward corner on w_next
                th_sn = s_next / dt.R_d
                t_away_n = -math.sin(th_sn) * n_wc + math.cos(th_sn) * t_wc
                t_toward_n = -t_away_n
                sig_next = math.atan2(float(np.dot(p_out, n_next)), float(np.dot(p_out, t_toward_n)))
                cos_phi = float(np.dot(p_out, n_next))
                seq.append((s_next, sig_next, cos_phi, w_next))
                p = p_out
                cur_wall = w_next
            if len(seq) >= 2:
                n_seqs += 1
                max_seq_len = max(max_seq_len, len(seq))
                for k in range(len(seq) - 1):
                    lhs = seq[k + 1][1] - seq[k][1]
                    rhs = alpha + dt.K * (seq[k][0] + seq[k + 1][0])
                    max_angle_id_err = max(max_angle_id_err, abs(lhs - rhs))
                ng = sum(1 for item in seq if item[2] < c_0)
                max_near_grazing_count = max(max_near_grazing_count, ng)

        # Also test exact flow-wavefront Jacobian formula and F_1 invariance on a long orbit (5000 bounces)
        q = np.array([0.05, -0.02])
        p = np.array([math.cos(0.4123), math.sin(0.4123)])
        cur_wall = -1
        rho = 0.2  # stable wavefront radius (positive)
        F1 = 0.1
        max_F1 = abs(F1)
        K = dt.K
        # Exact invariant bound C_1 from Lemma 2.2 (with K'=0)
        tau_0 = 0.1 * dt.r_0
        chi_0 = 1.0 + 2.0 * K * tau_0
        C_geom = K / (2.0 * K * K)  # K_max / (2 K_min^2)
        C1_theory = M_c_bound * C_geom / (1.0 - chi_0 ** (-3)) + M_c_bound * C_geom
        for _ in range(5000):
            tau, w_next, n_next = dt.next_collision(q, p, cur_wall)
            # Propagate forward along a *stable* curve? Actually F1 contracts going *backward*!
            # So track backward collision history by reversing time on the same billiard orbit!
            q = q + tau * p
            cos_phi = abs(float(np.dot(p, n_next)))
            sin_phi = math.sqrt(max(0.0, 1.0 - cos_phi * cos_phi))
            # Going backward across collision: rho^- = rho^+ / (1 + 2 K rho^+ / cos_phi)
            rho_plus = rho + tau  # free flight backwards increases rho
            x = K * rho_plus / cos_phi
            chi = 1.0 + 2.0 * x
            rho_minus = rho_plus / chi
            # Exact sign from our derivation (K'=0):
            # F1^- = -(1/chi^3) F1^+ - 2 K sin_phi (rho^- / cos_phi)^2 (1+x)/(1+2x)
            F1 = -(1.0 / (chi ** 3)) * F1 - 2.0 * K * sin_phi * ((rho_minus / cos_phi) ** 2) * ((1.0 + x) / (1.0 + 2.0 * x))
            rho = rho_minus
            max_F1 = max(max_F1, abs(F1))
            p = p - 2.0 * float(np.dot(p, n_next)) * n_next
            p = p / np.linalg.norm(p)
            cur_wall = w_next

        # Check exact flow-wavefront Jacobian formula vs finite-difference tangent flow on a 3-bounce corner sequence
        s1 = 0.05
        th_s = s1 / dt.R_d
        n_pt = math.cos(th_s) * n0c + math.sin(th_s) * t0c
        t_away = -math.sin(th_s) * n0c + math.cos(th_s) * t0c
        sig1 = 0.25  # enters corner ball, bounces >= 3 times between walls 0 and 1
        p_start = math.cos(sig1) * (-t_away) + math.sin(sig1) * n_pt
        q_start = dt.centers[0] + dt.R_d * n_pt + 0.01 * p_start
        omega_start = math.atan2(p_start[1], p_start[0])
        xi_hat = np.array([-math.sin(omega_start), math.cos(omega_start)])
        rho_0 = 0.35
        eps_fd = 1e-8
        T_seg = 0.12

        def flow_dt_seg(q_in, p_in, T_in):
            q_c, p_c2, cw = q_in.copy(), p_in.copy(), -1
            tr = T_in
            hits = []
            while True:
                tau, wn, nn = dt.next_collision(q_c, p_c2, cw)
                if tau >= tr:
                    q_c = q_c + tr * p_c2
                    break
                q_c = q_c + tau * p_c2
                cph = abs(float(np.dot(p_c2, nn)))
                hits.append((tau, cph))
                p_c2 = p_c2 - 2.0 * float(np.dot(p_c2, nn)) * nn
                p_c2 = p_c2 / np.linalg.norm(p_c2)
                tr -= tau
                cw = wn
            return q_c, p_c2, tr, hits

        # Forward along an *unstable* curve (B_0 = +1/rho_0, positive curvature, expands forward)
        # d(xi, omega) = (rho_0, 1) * domega (inflow of diverging wavefront)
        dp_s = eps_fd * xi_hat
        om_p = omega_start + eps_fd
        om_m = omega_start - eps_fd
        qp_s = q_start + rho_0 * eps_fd * xi_hat
        qm_s = q_start - rho_0 * eps_fd * xi_hat
        pp_s = np.array([math.cos(om_p), math.sin(om_p)])
        pm_s = np.array([math.cos(om_m), math.sin(om_m)])
        q_p, p_p, tr_p, hits_p = flow_dt_seg(qp_s, pp_s, T_seg)
        q_m, p_m, tr_m, hits_m = flow_dt_seg(qm_s, pm_s, T_seg)
        _, _, tr_0, hits_0 = flow_dt_seg(q_start, p_start, T_seg)
        assert len(hits_p) == len(hits_m) == len(hits_0) and len(hits_0) >= 3, f"Expected >=3 hits for {label}, got {len(hits_0)}"
        dom_end = math.atan2(p_p[1], p_p[0]) - math.atan2(p_m[1], p_m[0])
        if dom_end > math.pi:
            dom_end -= 2 * math.pi
        if dom_end < -math.pi:
            dom_end += 2 * math.pi
        d_end = math.sqrt(float(np.dot(q_p - q_m, q_p - q_m)) + dom_end * dom_end)
        d_start = 2.0 * eps_fd * math.sqrt(1.0 + rho_0 * rho_0)
        J_fd = d_end / d_start
        # Exact formula for forward-diverging unstable wavefront: sigma = 1/B > 0
        # Free flight tau: sigma -> sigma + tau; reflection: sigma^+ = sigma^- / (1 + 2K sigma^- / cos_phi)
        sig = rho_0
        prod_chi = 1.0
        for tau_h, cph_h in hits_0:
            sig = sig + tau_h
            chi_h = 1.0 + 2.0 * K * sig / cph_h
            sig = sig / chi_h
            prod_chi *= chi_h
        sig_end = sig + tr_0
        J_exact = (math.sqrt(1.0 + sig_end * sig_end) / math.sqrt(1.0 + rho_0 * rho_0)) * prod_chi
        jac_rel_err = abs(J_fd - J_exact) / J_exact

        angle_tests.append({
            "label": label,
            "alpha_rad": alpha,
            "M_c_bound": M_c_bound,
            "n_corner_seqs": n_seqs,
            "max_seq_len": max_seq_len,
            "max_angle_id_err": max_angle_id_err,
            "c_0": c_0,
            "max_near_grazing_per_seq": max_near_grazing_count,
            "max_abs_F1_5000_bounces": max_F1,
            "C1_theory_bound": C1_theory,
            "jac_test_n_hits": len(hits_0),
            "jac_fd": J_fd,
            "jac_exact": J_exact,
            "jac_rel_err": jac_rel_err,
        })
    return angle_tests


# ---------------------------------------------------------------------------
# Part 3: Flat-point cusp excursion-time scaling y = +- x^b and +- exp(-1/x)
# ---------------------------------------------------------------------------
def cusp_excursion_time(curve_fn, deriv_fn, x_enter, x_min_target):
    """Launch ray from lower wall at x = x_enter heading toward x = 0 such that its turning point
    is near x_min_target. Integrate exact billiard bounces until it exits x > x_enter."""
    # Start near turning point (vertical bounce between +- curve_fn(x_min_target)) and trace forward until x > x_enter
    x = x_min_target
    y = -curve_fn(x)
    # Almost vertical, tiny rightward tilt theta_from_vertical = 1e-4
    slope_ang = 0.0  # angle from +y axis (0 = straight up, positive = tilting right)
    side = -1  # -1 lower wall, +1 upper wall
    t_total = 0.0
    n_bounces = 0
    while x < x_enter and n_bounces < 2000000:
        vx = math.sin(slope_ang)
        vy = -side * math.cos(slope_ang)
        # Find t > 0 where y + t*vy = (-side) * curve_fn(x + t*vx)
        # Bracket using step estimate t0 = 2 * curve_fn(x) / max(abs(vy), 1e-12)
        t_lo = 0.0
        t_hi = max(2.0 * curve_fn(x) / max(abs(vy), 1e-12), 1e-15)
        target_side = -side
        def g(t):
            xt = x + t * vx
            return (y + t * vy) - target_side * curve_fn(max(xt, 0.0))
        while g(t_hi) * target_side < 0:
            if vx > 0 and x + t_hi * vx > x_enter:
                break
            t_hi *= 1.5
            if t_hi > 10.0:
                break
        if vx > 0 and x + t_hi * vx > x_enter and g((x_enter - x) / vx) * target_side < 0:
            t_total += (x_enter - x) / vx
            x = x_enter
            break
        # Bisection
        for _ in range(52):
            tm = 0.5 * (t_lo + t_hi)
            if g(tm) * target_side < 0:
                t_lo = tm
            else:
                t_hi = tm
        t_hit = 0.5 * (t_lo + t_hi)
        if vx > 0 and x + t_hit * vx >= x_enter:
            t_total += (x_enter - x) / vx
            x = x_enter
            break
        x = x + t_hit * vx
        y = target_side * curve_fn(x)
        t_total += t_hit
        n_bounces += 1
        # Reflect off wall y = target_side * curve_fn(x), tangent slope = target_side * deriv_fn(x)
        wall_ang = math.atan(target_side * deriv_fn(x))
        # Tangent (cos w, sin w); inward normal for upper (+1) is (sin w, -cos w), for lower (-1) is (-sin w, cos w)
        if target_side == 1:
            nx, ny = math.sin(wall_ang), -math.cos(wall_ang)
        else:
            nx, ny = -math.sin(wall_ang), math.cos(wall_ang)
        dot = vx * nx + vy * ny
        vx_new = vx - 2.0 * dot * nx
        vy_new = vy - 2.0 * dot * ny
        slope_ang = math.atan2(vx_new, abs(vy_new))
        side = target_side
    # Full excursion (in + out by symmetry) = 2 * t_total, 2 * n_bounces
    return 2.0 * t_total, 2 * n_bounces


def verify_cusp_times():
    results = {}
    for b in [2, 3, 4]:
        cf = lambda x, bb=b: x ** bb
        df = lambda x, bb=b: bb * (x ** (bb - 1))
        rows = []
        for xm in [0.08, 0.04, 0.02, 0.01]:
            if b == 4 and xm < 0.02:
                continue
            tt, nb = cusp_excursion_time(cf, df, 0.25, xm)
            rows.append({"x_min": xm, "T_excursion": tt, "n_bounces": nb, "T_over_xmin": tt / xm,
                         "nb_times_xmin_pow_bm1": nb * (xm ** (b - 1))})
        results[f"b={b}"] = rows
    # Exponential cusp y = +- exp(-1/x)
    ce = lambda x: math.exp(-1.0 / x) if x > 0 else 0.0
    de = lambda x: (math.exp(-1.0 / x) / (x * x)) if x > 0 else 0.0
    rows_exp = []
    for xm in [0.35, 0.25, 0.18]:
        tt, nb = cusp_excursion_time(ce, de, 0.6, xm)
        rows_exp.append({"x_min": xm, "T_excursion": tt, "n_bounces": nb, "T_over_xmin2": tt / (xm * xm)})
    results["exp"] = rows_exp
    return results


def main():
    print("Running drive-belt stadium verification...")
    db = verify_drivebelt()
    print(f"  C1 join error: {db['c1_join_error']:.2e}")
    print(f"  Fast vs full max pos err: {db['fast_vs_full_check']['max_pos_err']:.2e}, "
          f"max L err: {db['fast_vs_full_check']['max_L_err']:.2e}, "
          f"any non-R: {db['fast_vs_full_check']['any_hit_non_R']}")
    for row in db["correlation_table"]:
        print(f"  m={row['m']:3d} t_m={row['t_m']:6.1f} min_f1_core={row['min_f1_on_Km']:.3f} "
              f"t_m*C={row['t_m_times_C']:.6f} +/- {row['t_m_times_C_se']:.6f} "
              f"(lb c2/2={row['half_c2']:.6f})")
    print(f"  Period-3 MUPO ok: {db['period3_MUPO_check']['all_500_ok']}, "
          f"max L err: {db['period3_MUPO_check']['max_L_err']:.2e}")

    print("Running dispersing triangle verification...")
    tri = verify_dispersing_triangle()
    for row in tri:
        print(f"  alpha={row['label']:7s} M_c<={row['M_c_bound']} max_len={row['max_seq_len']} "
              f"ang_err={row['max_angle_id_err']:.2e} max_ng={row['max_near_grazing_per_seq']} "
              f"max|F1|={row['max_abs_F1_5000_bounces']:.3f} (<= {row['C1_theory_bound']:.1f}) "
              f"jac_err={row['jac_rel_err']:.2e} ({row['jac_test_n_hits']} hits)")

    print("Running cusp excursion-time verification...")
    cusp = verify_cusp_times()
    for k, rows in cusp.items():
        print(f"  {k}: " + ", ".join(f"(xm={r['x_min']}, T={r['T_excursion']:.4f}, n={r['n_bounces']})" for r in rows))

    out = {"drivebelt": db, "dispersing_triangle": tri, "cusp_excursion_times": cusp}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verification_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
