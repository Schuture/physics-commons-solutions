#!/usr/bin/env python3
"""Reproducible finite checks for PC-011433.

The main check concerns varying smooth observables in the closed drive-belt flow.
Compare four-piece ray tracing, disk propagation, Monte Carlo and deterministic
integration. The straight stadium is a known comparison case. Additional local
corner and cusp diagnostics do not test a spectral or asymptotic mixing theorem.

Run with Python 3 and NumPy. The analytic proof is in solution.md.
"""
import argparse
import json
import math
import os
from pathlib import Path

# Set these before importing NumPy.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np


def smooth_bump(x, a, b):
    """C^infty cutoff: 1 for |x| <= a, 0 for |x| >= b, smooth monotone on (a, b)."""
    ax = np.abs(x)
    out = np.zeros_like(ax, dtype=float)
    out[ax <= a] = 1.0
    mid = (ax > a) & (ax < b)
    t = (ax[mid] - a) / (b - a)
    # E(1-t) / (E(t) + E(1-t)) with E(t) = exp(-1/t).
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
        """Trace all four boundary pieces through prescribed physical time T."""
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
            if not math.isfinite(t_best):
                raise RuntimeError("No forward intersection in the bounded drive-belt")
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
        else:
            raise RuntimeError("Drive-belt collision cap reached before the target time")
        return q, p, bounces, hit_non_R, max_L_err

    def eval_fm(self, q, p, t_m, c1):
        """f_m(q, p) = chi_1(q_par / R) * chi_2(beta / alpha) * chi_3(t_m * L / (c1 * R))."""
        q_par = q[..., 0] * p[..., 0] + q[..., 1] * p[..., 1]
        L = q[..., 0] * p[..., 1] - q[..., 1] * p[..., 0]
        theta = np.arctan2(p[..., 1], p[..., 0])
        # beta = deviation of direction from +- pi/2, folded into [-pi/2, pi/2)
        beta = theta % math.pi - math.pi / 2.0
        v1 = smooth_bump(q_par / self.R, 0.5, 0.75)
        v2 = smooth_bump(beta / self.alpha, 0.5, 0.75)
        v3 = smooth_bump(t_m * L / (c1 * self.R), 0.5, 1.0)
        return v1 * v2 * v3

    def flow_circle_fast(self, q, p, T):
        """Vectorized disk flow with a sufficient test for all hits on Gamma_R."""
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
        beta0 = theta % math.pi - math.pi / 2.0
        # The kth impact has polar angle theta + (k-1)*(pi-2*phi_ang) - phi_ang.
        # Bound the folded deviations by the endpoints of their arithmetic progression.
        beta_end = beta0 - 2.0 * k_bounces * phi_ang
        max_abs_psi_dev = np.maximum(np.abs(beta0), np.abs(beta_end)) + np.abs(phi_ang)
        stays_in_R = max_abs_psi_dev < (self.alpha - 1e-10)
        q_new = np.stack([
            q_par_new * np.cos(theta_new) + L * np.sin(theta_new),
            q_par_new * np.sin(theta_new) - L * np.cos(theta_new),
        ], axis=1)
        p_new = np.stack([np.cos(theta_new), np.sin(theta_new)], axis=1)
        return q_new, p_new, stays_in_R


def quadrature_correlation(sb, m, order):
    """Return t_m times the centered correlation by Gauss-Legendre quadrature.

    Factorize the (a,beta) integrals for a given z = t_m L / (c1 R).
    Use a separate interval for each smooth transition of either bump.
    """
    nodes, weights = np.polynomial.legendre.leggauss(order)

    def rule(edges):
        mid = 0.5 * (edges[..., 1:] + edges[..., :-1])
        rad = 0.5 * (edges[..., 1:] - edges[..., :-1])
        return mid[..., None] + rad[..., None] * nodes, rad[..., None] * weights

    def overlap(shifts):
        # J(s) = integral chi(x) chi(x + s) dx. For zero-width pieces the
        # corresponding weights are zero, including when s rounds to zero.
        edges = np.array([-0.75, -0.5, 0.5, 0.75])
        shifted = edges - shifts[:, None]
        breaks = np.sort(np.hstack([np.broadcast_to(edges, shifted.shape), shifted]))
        x, w = rule(breaks)
        val = smooth_bump(x, 0.5, 0.75) * smooth_bump(x + shifts[:, None, None], 0.5, 0.75)
        return np.sum(w * val, axis=(1, 2))

    z, w = rule(np.array([0.0, 0.5, 1.0]))  # integrand is even
    z, w = z.ravel(), w.ravel()
    t_m = 2 * m * sb.R
    c1 = sb.alpha * sb.R / 16
    scale = sb.alpha * c1 * sb.R**2 / (math.pi * sb.area)
    ell = c1 * z / t_m  # L / R
    # Rationalized expression avoids cancellation in 1 - sqrt(1-ell**2).
    da = 2 * m * ell**2 / (1 + np.sqrt(1 - ell**2))
    dbeta = -2 * m * np.arcsin(ell) / sb.alpha
    yz = smooth_bump(z, 0.5, 1.0)**2 * overlap(da) * overlap(dbeta)
    scaled_product = 2 * scale * np.sum(w * yz)
    scaled_mean = scale * (5/4)**2 * (3/2)
    return float(scaled_product - scaled_mean**2 / t_m)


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

    assert 2 * C1_exact**2 / c2_exact < 2 * R
    # For the symmetric cutoffs the transition has mean 1/2, so the
    # integrals of chi_1, chi_2, chi_3 are 5/4, 5/4, 3/2, respectively.
    scaled_mean = (alpha * c1 * R**2 / (math.pi * sb.area)) * (5/4)**2 * (3/2)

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
    assert np.all(stays)
    max_pos_err = 0.0
    max_vel_err = 0.0
    max_L_err = 0.0
    any_non_R = False
    all_counts_equal_m = True
    for i in range(200):
        q1, p1, nb, hit_other, lerr = sb.flow_one(q_t[i], p_t[i], t_test)
        all_counts_equal_m = all_counts_equal_m and nb == 40
        max_pos_err = max(max_pos_err, float(np.linalg.norm(q1 - qf[i])))
        max_vel_err = max(max_vel_err, float(np.linalg.norm(p1 - pf[i])))
        max_L_err = max(max_L_err, lerr)
        if hit_other:
            any_non_R = True

    assert all_counts_equal_m and not any_non_R and max(max_pos_err, max_vel_err, max_L_err) < 1e-9
    # Negative control. A horizontal launch from the center exits the large disk
    # into the extension of the table and hits the smaller cap.
    _, _, _, hit_small, _ = sb.flow_one(np.zeros(2), np.array([1., 0.]), sb.d + sb.r + 0.01)
    assert hit_small

    # 2. Importance sample the support box. Both orientations are equiprobable.
    # Subtract the analytic mean squared, so the SE concerns only the product.
    def sample(m, size, generator):
        t_m = 2.0 * m * R
        vol_supp = C1_exact / t_m
        q_par = generator.uniform(-0.75 * R, 0.75 * R, size)
        beta = generator.uniform(-0.75 * alpha, 0.75 * alpha, size)
        sgn = generator.choice([-1.0, 1.0], size)
        theta = sgn * math.pi / 2.0 + beta
        L = generator.uniform(-c1 * R / t_m, c1 * R / t_m, size)
        q = np.stack([q_par * np.cos(theta) + L * np.sin(theta),
                      q_par * np.sin(theta) - L * np.cos(theta)], axis=1)
        p = np.stack([np.cos(theta), np.sin(theta)], axis=1)
        f0 = sb.eval_fm(q, p, t_m, c1)
        q1, p1, stays = sb.flow_circle_fast(q, p, t_m)
        f1 = sb.eval_fm(q1, p1, t_m, c1)
        core = ((np.abs(q_par) <= R / 3.0) & (np.abs(beta) <= alpha / 4.0)
                & (np.abs(L) <= 0.5 * c1 * R / t_m))
        assert np.all(stays) and np.any(core)
        assert np.all(f0[core] == 1.0) and np.all(f1[core] == 1.0)
        mean_f = scaled_mean / t_m
        prod = f0 * f1
        corr = vol_supp * float(np.mean(prod)) - mean_f**2
        se = vol_supp * float(np.std(prod, ddof=1) / math.sqrt(size))
        return {
            "m": m, "t_m": t_m, "N": size,
            "all_stay_in_R": bool(np.all(stays)),
            "n_core": int(np.sum(core)), "min_f1_on_Km": float(np.min(f1[core])),
            "mean_f": mean_f, "sample_mean_f": vol_supp * float(np.mean(f0)),
            "t_m_times_C": t_m * corr, "t_m_times_C_se": t_m * se,
            "analytic_lb_c2": c2_exact, "half_c2": 0.5 * c2_exact,
        }

    # Use a separate seed for the early times to retain the original long-time samples.
    early = np.random.default_rng(11433)
    table_rows = [sample(m, 200000, early) for m in (1, 3)]
    for m in (10, 20, 40, 80, 160, 320, 640):
        table_rows.append(sample(m, 400000 if m == 320 else 200000, rng))

    # Direct integration in normalized coordinates uses no sample or ray tracer.
    for row in table_rows:
        for order in (16, 32, 64):
            value = quadrature_correlation(sb, row["m"], order)
            row[f"quad_{order}"] = value
        row["deviation_in_se"] = (row["t_m_times_C"] - row["quad_64"]) / row["t_m_times_C_se"]
        assert abs(row["quad_32"] - row["quad_64"]) < 1e-11
        assert row["quad_64"] > row["half_c2"] and abs(row["deviation_in_se"]) < 6

    # 3. Convergence in sample size at m = 80.
    conv_N_rows = []
    for size in (10000, 40000, 160000, 640000):
        row = sample(80, size, rng)
        conv_N_rows.append({"N": size, "t_m_times_C": row["t_m_times_C"],
                            "t_m_times_se": row["t_m_times_C_se"]})

    # 4. Sample derivatives at a fixed direction. The grid maxima are diagnostics.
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
        # Difference in the negative L direction. Only its magnitude is used.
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
        # At L_31 the forward endpoint angle is th0 - theta_31, followed
        # by steps of 2*pi/3. The ideal vertices are pi/3, pi, 5*pi/3.
        beta0 = rng.uniform(-0.25 * alpha_3, 0.25 * alpha_3)
        th0 = math.pi / 2.0 + beta0
        L0 = L_31 + rng.uniform(-0.5 * c1_3 / t_m3, 0.5 * c1_3 / t_m3)
        q0 = np.array([qp0 * math.cos(th0) + L0 * math.sin(th0), qp0 * math.sin(th0) - L0 * math.cos(th0)])
        p0 = np.array([math.cos(th0), math.sin(th0)])
        q1, p1, nb, hit_other, lerr = sb.flow_one(q0, p0, t_m3)
        qp1 = float(np.dot(q1, p1))
        tri_max_L_err = max(tri_max_L_err, lerr)
        tri_max_qpar_shift = max(tri_max_qpar_shift, abs(qp1 - qp0))
        beta1 = math.atan2(-p1[0], p1[1])
        L1 = q1[0] * p1[1] - q1[1] * p1[0]
        if (hit_other or nb != m3 * s_tri
                or abs(qp1) > 0.5 * R * math.cos(theta_31)
                or abs(beta1) > 0.5 * alpha_3 or abs(L1 - L_31) > 0.5 * c1_3 / t_m3):
            tri_ok = False

    assert tri_ok and tri_max_L_err < 1e-9
    return {
        "params": {"R": R, "r": sb.r, "phi": sb.phi, "alpha": alpha, "d": sb.d,
                   "L_tan": sb.L_tan, "area": sb.area, "perimeter": sb.perimeter, "c1": c1,
                   "c2": c2_exact, "support_constant": C1_exact, "scaled_mean": scaled_mean},
        "c1_join_error": c1_err,
        "fast_vs_full_check": {
            "m": 40, "t_m": t_test, "n_trajs": 200,
            "any_hit_non_R": any_non_R, "max_pos_err": max_pos_err,
            "all_counts_equal_m": all_counts_equal_m, "control_hit_non_R": hit_small,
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
    """Bounded component outside three equal disks with equilateral centers.

    At a corner the two radius vectors make angle pi - alpha. The center
    distance is 2 R_d cos(alpha/2), so 0 < alpha < pi/3 leaves an open
    triangle at the origin.
    """

    def __init__(self, R_d=2.0, alpha=math.pi / 6):
        assert 0 < alpha < math.pi / 3 and R_d > 0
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
        # Each inner corner is the intersection closer to the origin.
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
        # The origin is in the bounded component.
        assert self.D > R_d, f"Need D > R_d, got D={self.D}, R_d={R_d}"
        self.tau_max = float(np.linalg.norm(self.corners[0] - self.corners[1]))
        # Nonoverlapping corner balls for this diagnostic.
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
        if wall_best < 0:
            raise RuntimeError("No forward intersection in the dispersing triangle")
        return t_best, wall_best, n_best


def verify_dispersing_triangle():
    # Test three angles pi/n and one angle with pi/alpha nonintegral.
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

        assert max_angle_id_err < 1e-11 and max_seq_len <= M_c_bound
        assert max_near_grazing_count <= 1

        # Check expansion on a diverging wavefront and contraction on the
        # time-reversed converging wavefront, on a single smooth itinerary.
        K = dt.K
        s1 = 0.05
        th_s = s1 / dt.R_d
        n_pt = math.cos(th_s) * n0c + math.sin(th_s) * t0c
        t_away = -math.sin(th_s) * n0c + math.cos(th_s) * t0c
        sig1 = 0.25  # Start near a corner and follow the actual hit sequence.
        p_start = math.cos(sig1) * (-t_away) + math.sin(sig1) * n_pt
        q_start = dt.centers[0] + dt.R_d * n_pt + 0.01 * p_start
        sig0 = 0.35
        eps_fd = 1e-7
        T_seg = 0.12

        def propagate(q_in, p_in):
            q, p, wall = q_in.copy(), p_in.copy(), -1
            remaining, hits = T_seg, []
            while True:
                tau, wall, normal = dt.next_collision(q, p, wall)
                if tau >= remaining:
                    return q + remaining*p, p, remaining, hits
                q = q + tau*p
                incidence = float(np.dot(p, normal))
                hits.append((wall, tau, abs(incidence)))
                p = p - 2.0 * incidence * normal
                p /= np.linalg.norm(p)
                remaining -= tau

        def finite_difference(q, p, radius, itinerary):
            # dq = radius * p_perp d(omega). Use a negative signed radius
            # for the time-reversed converging wavefront.
            perp = np.array([-p[1], p[0]])
            ends = []
            for d_omega in (eps_fd, -eps_fd):
                q0 = q + radius * d_omega * perp
                p0 = p * math.cos(d_omega) + perp * math.sin(d_omega)
                q1, p1, _, hits = propagate(q0, p0)
                assert [row[0] for row in hits] == itinerary
                ends.append((q1, p1))
            (qp, pp), (qm, pm) = ends
            d_omega = math.atan2(pp[1]*pm[0] - pp[0]*pm[1], float(np.dot(pp, pm)))
            d_end = math.hypot(float(np.linalg.norm(qp - qm)), d_omega)
            return d_end / (2 * eps_fd * math.hypot(1., radius))

        q_end, p_end, rest, hits = propagate(q_start, p_start)
        itinerary = [row[0] for row in hits]
        assert len(hits) >= 3
        # Free flight adds time to sigma = 1/B. Diverging reflections divide
        # sigma by chi and multiply the absolute angular variation by chi.
        sig = sig0
        prod_chi = 1.0
        for _, flight, cos_phi in hits:
            sig += flight
            chi = 1.0 + 2.0 * K * sig / cos_phi
            sig /= chi
            prod_chi *= chi
        sig_end = sig + rest
        J_exact = math.hypot(1., sig_end) / math.hypot(1., sig0) * prod_chi
        J_fd = finite_difference(q_start, p_start, sig0, itinerary)
        J_rev_fd = finite_difference(q_end, -p_end, -sig_end, itinerary[::-1])
        jac_rel_err = abs(J_fd / J_exact - 1)
        rev_rel_err = abs(J_rev_fd * J_exact - 1)
        assert J_fd > 1 > J_rev_fd > 0 and max(jac_rel_err, rev_rel_err) < 1e-5

        angle_tests.append({
            "label": label,
            "alpha_rad": alpha,
            "M_c_bound": M_c_bound,
            "n_corner_seqs": n_seqs,
            "max_seq_len": max_seq_len,
            "max_angle_id_err": max_angle_id_err,
            "c_0": c_0,
            "max_near_grazing_per_seq": max_near_grazing_count,
            "jac_test_n_hits": len(hits),
            "jac_fd_step": eps_fd,
            "jac_fd": J_fd,
            "jac_exact": J_exact,
            "jac_rel_err": jac_rel_err,
            "reverse_stable_jac_fd": J_rev_fd,
            "reverse_stable_jac_exact": 1.0 / J_exact,
            "reverse_stable_jac_rel_err": rev_rel_err,
        })
    return angle_tests


# ---------------------------------------------------------------------------
# Part 3: Symmetric excursions for y = +- x^b and +- exp(-1/x)
# ---------------------------------------------------------------------------

def cusp_excursion_time(curve_fn, deriv_fn, x_enter, x_min_target, inflection=None):
    """Measure the symmetric mouth-to-mouth excursion, starting on its midline.

    The walls are y = +/- f(x), increasing in absolute value. The slope f'
    increases up to the mouth for the power laws, and peaks at x=1/2 for
    the exponential profile. Use that information to bracket the first hit.
    """
    x = x_min_target
    y = curve_fn(x)
    # At time zero the ray points up from (x_min, 0). At time f(x_min)
    # it first hits the upper wall. Reflecting in y and reversing time
    # generates the other half, with no double-counted vertical chord.
    vx, vy = 0.0, 1.0
    half_time = y
    side = 1
    max_residual = 0.0
    peak = x_enter if inflection is None else min(inflection, x_enter)
    peak_slope = deriv_fn(peak)
    for n_hits in range(1, 2000001):
        slope = deriv_fn(x)
        # The outward normal at the hit is proportional to (-slope, side).
        outward = -slope * vx + side * vy
        if outward <= 0:
            raise RuntimeError("Cusp impact is not incoming")
        impulse = 2 * outward / (1 + slope*slope)
        vx, vy = vx + slope * impulse, vy - side * impulse
        speed = math.hypot(vx, vy)
        vx, vy = vx / speed, vy / speed
        assert vx > 0.0
        exit_time = (x_enter - x) / vx
        # Keep the signed reflected velocity. A shallow reflection can keep
        # the same sign of vy. Only the wall in that direction can be hit.
        target = 1 if vy > 0 else -1
        ay = abs(vy)

        def gap(t):
            return target*y + ay*t - curve_fn(x + vx*t)

        # A negative gap at the mouth need not imply a free exit. A line
        # may cross a convex wall twice. Test an earlier local maximum of
        # gap, if one exists. Its slope is zero when f'(x') = |vy| / vx.
        hi = exit_time
        if x < peak and slope*vx < ay < peak_slope*vx:
            left, right = x, peak
            for _ in range(54):
                mid = (left + right) / 2
                if deriv_fn(mid)*vx < ay:
                    left = mid
                else:
                    right = mid
            peak_time = ((left + right)/2 - x) / vx
            if gap(peak_time) > 0:
                hi = peak_time
        if gap(hi) <= 0:
            half_time += exit_time
            return 2 * half_time, 2 * n_hits, max_residual

        # For very small vx the time to the mouth can greatly exceed the
        # short flight to the next hit. Tighten the bracket before bisecting.
        lo = 0.0
        if target != side:
            trial = min(hi, 4*abs(y) / ay)
            while trial < hi and gap(trial) < 0:
                lo, trial = trial, min(hi, 2 * trial)
            hi = trial
        for _ in range(56):
            tm = (lo + hi) / 2
            if gap(tm) <= 0:
                lo = tm
            else:
                hi = tm
        t_hit = (lo + hi) / 2
        max_residual = max(max_residual, abs(gap(t_hit)))
        x += t_hit * vx
        y = target * curve_fn(x)
        half_time += t_hit
        side = target
    raise RuntimeError("Cusp collision cap reached before the mouth")


def verify_cusp_times():
    results = {}
    for b in (2, 3, 4):
        rows = []
        for xm in (0.08, 0.04, 0.02, 0.01):
            if b == 4 and xm < 0.02:
                continue
            t, n, err = cusp_excursion_time(lambda x: x**b, lambda x: b*x**(b-1), 0.25, xm)
            assert err < 1e-12 and t >= 2 * (0.25 - xm)
            rows.append({"x_min": xm, "T_excursion": t, "n_bounces": n,
                         "nb_times_xmin_pow_bm1": n*xm**(b-1), "max_impact_residual": err})
        results[f"b={b}"] = rows

    def f(x):
        return math.exp(-1/x)

    rows = []
    for xm in (0.35, 0.25, 0.18):
        t, n, err = cusp_excursion_time(f, lambda x: f(x)/x**2, 0.60, xm, inflection=0.5)
        assert err < 1e-12 and t >= 2 * (0.60 - xm)
        rows.append({"x_min": xm, "T_excursion": t, "n_bounces": n,
                     "max_impact_residual": err})
    results["exp"] = rows
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).resolve().with_name("verification_data.json"),
                        help="destination JSON (default: verification_data.json beside the script)")
    args = parser.parse_args()
    print("Running drive-belt stadium checks...")
    db = verify_drivebelt()
    print(f"  C1 join error: {db['c1_join_error']:.2e}")
    print(f"  Fast vs full max pos err: {db['fast_vs_full_check']['max_pos_err']:.2e}, "
          f"max L err: {db['fast_vs_full_check']['max_L_err']:.2e}, "
          f"any non-R: {db['fast_vs_full_check']['any_hit_non_R']}")
    for row in db["correlation_table"]:
        print(f"  m={row['m']:3d} t_m={row['t_m']:6.1f} min_f1_core={row['min_f1_on_Km']:.3f} "
              f"t_m*C={row['t_m_times_C']:.6f} +/- {row['t_m_times_C_se']:.6f} "
              f"quad={row['quad_64']:.10f} (lb c2/2={row['half_c2']:.6f})")
    print(f"  Period-3 MUPO ok: {db['period3_MUPO_check']['all_500_ok']}, "
          f"max L err: {db['period3_MUPO_check']['max_L_err']:.2e}")

    print("Running dispersing triangle verification...")
    tri = verify_dispersing_triangle()
    for row in tri:
        print(f"  alpha={row['label']:7s} M_c<={row['M_c_bound']} max_len={row['max_seq_len']} "
              f"ang_err={row['max_angle_id_err']:.2e} max_ng={row['max_near_grazing_per_seq']} "
              f"jac_err={row['jac_rel_err']:.2e} rev_err={row['reverse_stable_jac_rel_err']:.2e} "
              f"({row['jac_test_n_hits']} hits)")

    print("Running cusp excursion-time verification...")
    cusp = verify_cusp_times()
    for k, rows in cusp.items():
        print(f"  {k}: " + ", ".join(f"(xm={r['x_min']}, T={r['T_excursion']:.4f}, n={r['n_bounces']})" for r in rows))

    out = {"drivebelt": db, "dispersing_triangle": tri, "cusp_excursion_times": cusp}
    with args.output.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"Wrote {args.output.name}")


if __name__ == "__main__":
    main()
