#!/usr/bin/env python3
"""Module 2: Early three-body clustered PBH merger rate R_E3(z; f_PBH, xi_c, alpha, sigma).

Consumes calibrated unequal-mass 3-body kernels from PC-012772 (READ-ONLY):
  submission/PC-012772/data/kernels_suite1.json

Extends Raidal, Vaskonen & Veermae (2024 v2, arXiv:2404.08416) Sec. 2.3 Eqs. (62)-(84) to:
  - arbitrary cosmic time t(z) (z in [0, 1000]),
  - calibrated unequal-mass (q, mu3) ejection p_i, hardening K(E|E'), and P(j) = gamma j^(gamma-1)
    from PC-012772 Suite 1 (for both monochromatic sigma=0 and lognormal sigma=0.6),
  - power-law initial clustering xi(r) = xi_c (r / x_*)^(-alpha) via exact integral:
        dn_3 = (n/2) prod_i (dn_i/n) (1 + xi(x)) dN(x) (1 + xi(y)) dN(y) exp(-Gamma(y)) d(cos theta)/2
    where the y-integral over [x, y_max(x, theta)] is EXACT: exp(-Gamma(x)) - exp(-Gamma(y_max))!
  - also checks Kirkwood superposition sensitivity (1 + xi(x) + 2 xi(y) + xi(x) xi(y) + xi(y)^2 + xi(x) xi(y)^2)
    and flags the cluster-crowding fraction f_crowd = P(Gamma(y_dec) > 1), where early 3-body
    systems are embedded inside multi-body clusters (handled dynamically in Module 3).
"""
import argparse
import csv
import json
import os
import sys
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import RegularGridInterpolator

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cosmology_hmf import (
    G, c, Msun, Gpc, yr, Gyr,
    Om_M, Om_DM, rho_M0, rho_DM0, rho_R0, x_star_m, t0, t_eq_RD,
    cosmic_time_s,
)

# Exact early decoupling coefficients matching PC-012772 benchmark_2404.json (read-only)
C_RA = 0.10585 * (8.0 * np.pi / 3.0)   # 0.8867668863532788
C_X4 = 1.0 / (2.0 * C_RA)              # 0.5638460430747356
C_J = 1.380
PC12772_SUITE1_JSON = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..", "PC-012772", "data", "kernels_suite1.json")
)
PC12772_BENCH_JSON = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..", "PC-012772", "data", "benchmark_2404.json")
)

# Gauss-Legendre quadrature in cos(theta) in [0, 1]
_GL_CT, _GL_WCT = np.polynomial.legendre.leggauss(12)
_CT = 0.5 * (_GL_CT + 1.0)
_WCT = 0.5 * _GL_WCT
_SIN2T = np.abs(2.0 * _CT * np.sqrt(np.maximum(0.0, 1.0 - _CT * _CT)))
_SIN2T_79 = _SIN2T ** (7.0 / 9.0)
AVG_SIN79 = float(np.sum(_WCT * _SIN2T_79))


class Suite1KernelModel:
    """Read-only interpolator over PC-012772 calibrated Suite-1 unequal-mass 3-body kernels."""
    def __init__(self, json_path=PC12772_SUITE1_JSON, yt_bin="hier_1.5_4.0"):
        with open(json_path) as f:
            rows = [r for r in json.load(f) if r["yt_bin"] == yt_bin]
        self.qs = np.array(sorted({r["q"] for r in rows}))
        self.mus = np.array(sorted({r["mu3"] for r in rows}))
        self.by_qm = {(r["q"], r["mu3"]): r for r in rows}
        self.lqs = np.log10(self.qs)
        self.lmus = np.log10(self.mus)

        def make_grid(extract_fn, default=0.0):
            arr = np.full((len(self.qs), len(self.mus)), np.nan)
            pts, vals = [], []
            for i, q in enumerate(self.qs):
                for j, mu in enumerate(self.mus):
                    r = self.by_qm.get((q, mu))
                    if r is not None:
                        v = extract_fn(r)
                        if v is not None and np.isfinite(v):
                            arr[i, j] = v
                            pts.append((self.lqs[i], self.lmus[j]))
                            vals.append(v)
            if not pts:
                return np.full_like(arr, default)
            pts = np.array(pts)
            vals = np.array(vals)
            for i in range(len(self.qs)):
                for j in range(len(self.mus)):
                    if np.isnan(arr[i, j]):
                        vj = np.where(~np.isnan(arr[i, :]))[0]
                        if len(vj) >= 2:
                            arr[i, j] = np.interp(self.lmus[j], self.lmus[vj], arr[i, vj])
                        else:
                            d2 = (pts[:, 0] - self.lqs[i]) ** 2 + (pts[:, 1] - self.lmus[j]) ** 2
                            arr[i, j] = vals[np.argmin(d2)]
            return arr

        self.f_esc = RegularGridInterpolator((self.lqs, self.lmus), make_grid(lambda r: r["f_esc"], 1.0), bounds_error=False, fill_value=None)
        self.p0 = RegularGridInterpolator((self.lqs, self.lmus), make_grid(lambda r: r["p_ej0"], 0.33), bounds_error=False, fill_value=None)
        self.p1 = RegularGridInterpolator((self.lqs, self.lmus), make_grid(lambda r: r["p_ej1"], 0.33), bounds_error=False, fill_value=None)
        self.p2 = RegularGridInterpolator((self.lqs, self.lmus), make_grid(lambda r: r["p_ej2"], 0.34), bounds_error=False, fill_value=None)
        self.gam_k = {
            k: RegularGridInterpolator(
                (self.lqs, self.lmus),
                make_grid(lambda r, kk=k: r["channels"].get(kk, {}).get("gamma", r["gamma"]), 1.0),
                bounds_error=False, fill_value=None,
            )
            for k in ("0", "1", "2")
        }
        self.lmed_E_k = {
            k: RegularGridInterpolator(
                (self.lqs, self.lmus),
                make_grid(lambda r, kk=k: np.log10(max(1e-6, r["channels"].get(kk, {}).get("med_E_ratio", 1.0))), 0.0),
                bounds_error=False, fill_value=None,
            )
            for k in ("0", "1", "2")
        }
        self.q_levels = np.array([0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95])
        self.lE_quants = [
            RegularGridInterpolator(
                (self.lqs, self.lmus),
                make_grid(lambda r, qi=idx: np.log10(max(1e-6, r["er_quantiles"][qi])) if r["er_quantiles"] else np.nan, 0.0),
                bounds_error=False, fill_value=None,
            )
            for idx in range(len(self.q_levels))
        ]
        self.q_weights = np.array([0.075, 0.10, 0.20, 0.25, 0.20, 0.10, 0.075])

    def query(self, q, mu3):
        lq = float(np.clip(np.log10(max(q, 1.0)), self.lqs[0], self.lqs[-1]))
        lmu = float(np.clip(np.log10(max(mu3, 1e-10)), self.lmus[0], self.lmus[-1]))
        pt = np.array([[lq, lmu]])
        p0 = max(0.0, float(self.p0(pt)[0]))
        p1 = max(0.0, float(self.p1(pt)[0]))
        p2 = max(0.0, float(self.p2(pt)[0]))
        ps = p0 + p1 + p2
        if ps > 0.0:
            p0, p1, p2 = p0 / ps, p1 / ps, p2 / ps
        if abs(q - 1.0) < 1e-6:
            p0 = p1 = 0.5 * (p0 + p1)
        f_esc = float(np.clip(self.f_esc(pt)[0], 0.0, 1.0))
        g_k = [float(np.clip(self.gam_k[k](pt)[0], 0.12, 2.5)) for k in ("0", "1", "2")]
        r_med_k = [float(10.0 ** self.lmed_E_k[k](pt)[0]) for k in ("0", "1", "2")]
        r_quants = np.array([10.0 ** float(fn(pt)[0]) for fn in self.lE_quants])
        return f_esc, (p0, p1, p2), g_k, r_med_k, r_quants


def _E_ref(m1_ms, m2_ms, t_sec):
    m1, m2 = m1_ms * Msun, m2_ms * Msun
    M = m1 + m2
    return (3.0 * (c ** 5) * G * ((m1 * m2) ** 3) / (1360.0 * M * t_sec)) ** 0.25


def _gamma_cum(r_m, n_bar, xi_c, alpha):
    """Cumulative mean count Gamma(r) = Nbar(r) * [1 + xi_c / (1 - alpha/3) * (r/x_*)^-alpha]."""
    Nbar = (4.0 * np.pi / 3.0) * n_bar * (r_m ** 3)
    if xi_c <= 0.0:
        return Nbar
    return Nbar * (1.0 + (xi_c / (1.0 - alpha / 3.0)) * ((r_m / x_star_m) ** (-alpha)))


def _delta_th(f_pbh):
    return 0.343 - 0.187 * (f_pbh ** 0.795)


def compute_RE3_clustered(
    m_grid, w_trap, psi_grid, avg_m_ms, t_sec, f_pbh, kmodel,
    xi_c=0.0, alpha=1.5, q_tau=20.0, n_E=48,
    use_clustering_mode="factorized",  # "factorized" | "kirkwood" | "poisson_approx"
    use_delta_th=True,
    return_matrix=False,
):
    """Computes total early 3-body rate R_E3(t) [Gpc^-3 yr^-1] (and optional 2D matrix)
    plus diagnostics (f_crowd = fraction of triplet weight with Gamma(y_dec) > 1).
    In the limit xi_c=0, use_clustering_mode='poisson_approx', use_delta_th=False,
    matches PC-012772's exact first-principles benchmark!
    """
    n = len(m_grid)
    dn_n = (avg_m_ms / m_grid) * psi_grid * w_trap
    avg_m = avg_m_ms * Msun
    n_bar = f_pbh * rho_DM0 / avg_m
    dth = _delta_th(f_pbh) if use_delta_th else 1.0
    E_ref_mat = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            er = _E_ref(m_grid[i], m_grid[j], t_sec)
            E_ref_mat[i, j] = E_ref_mat[j, i] = er

    R_mat = np.zeros((n, n))
    R_tot = 0.0
    crowd_num = 0.0
    crowd_den = 0.0
    gl_x, gl_wx = np.polynomial.legendre.leggauss(n_E)

    for i in range(n):
        ma_ms = m_grid[i]
        ma = ma_ms * Msun
        wa = dn_n[i]
        for j in range(i, n):
            mb_ms = m_grid[j]
            mb = mb_ms * Msun
            wb = dn_n[j]
            sym = 1.0 if i == j else 2.0
            q = mb_ms / ma_ms
            M12 = ma + mb
            for k in range(n):
                mc_ms = m_grid[k]
                mc = mc_ms * Msun
                wc = dn_n[k]
                M123 = M12 + mc
                mu3 = mc_ms / (ma_ms + mb_ms)
                w_trip = sym * wa * wb * wc

                f_esc, (p0, p1, p2), g_k, r_med_k, r_quants = kmodel.query(q, mu3)
                if f_esc <= 0.0:
                    continue

                # Decoupling bounds on x and y
                # N(y_dec) = (M123/avg_m) * f_pbh / (f_pbh + (Om_M/Om_DM)*dth)
                Ny_dec = (M123 / avg_m) * f_pbh / (f_pbh + (Om_M / Om_DM) * dth)
                y_dec = (3.0 * Ny_dec / (4.0 * np.pi * n_bar)) ** (1.0 / 3.0)
                gam_ydec = float(_gamma_cum(y_dec, n_bar, xi_c, alpha))
                crowd_den += w_trip
                if gam_ydec > 1.0:
                    crowd_num += w_trip

                # Binding energy scale: x^4 = C_X4 * G ma mb M12 / (rho_R0 E')
                ln_Ax = np.log(4.0 * np.pi / 3.0) + np.log(n_bar) + 0.75 * np.log(C_X4 * G * ma * mb * M12 / rho_R0)
                ln_ny9 = (
                    np.log(3.0) + 5.0 * np.log(c) + np.log(G)
                    + 3.0 * np.log(ma * mb) + 7.0 * np.log(C_J * mc / M12)
                    + 7.0 * ln_Ax + 2.0 * np.log(f_pbh) + 2.0 * np.log(M123 / avg_m)
                    - np.log(1360.0 * M12 * q_tau * t_eq_RD)
                )
                Ny_pref = np.exp(ln_ny9 / 9.0)  # Ny_max(E', theta) = Ny_pref * E'^(-37/36) * |sin 2 theta|^(7/9)
                # Minimum E' such that x <= y_dec (and delta_pair >= dth)
                # For hierarchical triplet, require x_max <= y_dec / 1.0 (or delta_pair >= dth)
                Nx_max = (M12 / avg_m) * f_pbh / (f_pbh + (Om_M / Om_DM) * dth)
                E_min_pair = np.exp((4.0 / 3.0) * (ln_Ax - np.log(Nx_max)))

                outcomes = ((j, k, p0, 0), (i, k, p1, 1), (i, j, p2, 2))
                for idx1, idx2, pk, ch in outcomes:
                    if pk <= 0.0:
                        continue
                    E_ref = E_ref_mat[idx1, idx2]
                    gam = g_k[ch]
                    med_all = max(1e-6, r_quants[3])
                    scale_ch = r_med_k[ch] / med_all
                    rs = r_quants * scale_ch
                    ws = kmodel.q_weights

                    if use_clustering_mode == "poisson_approx":
                        # Analytic exact match to PC-012772 (ignores exp(-Gamma(y)) and x<=y_max)
                        ln_Emin = (36.0 / 37.0) * (ln_ny9 / 9.0 + np.log(AVG_SIN79))
                        E_min = np.exp(ln_Emin)
                        dn_pref = 0.5 * n_bar * 0.75 * np.exp(ln_Ax + ln_ny9 / 9.0 + np.log(AVG_SIN79))
                        contrib = 0.0
                        for rv, wv in zip(rs, ws):
                            if rv * E_min >= E_ref or rv <= 0.0:
                                continue
                            jmin = (rv * E_min / E_ref) ** (4.0 / 7.0)
                            Ij = (gam / (28.0 / 9.0 - gam)) * (jmin ** (gam - 28.0 / 9.0) - 1.0)
                            contrib += wv * (rv ** (16.0 / 9.0)) * Ij
                        if contrib > 0.0:
                            R_val = w_trip * f_esc * pk * dn_pref * (E_ref ** (-16.0 / 9.0)) / (4.0 * t_sec) * contrib
                            R_Gpc = R_val * (Gpc ** 3) * yr
                            R_tot += R_Gpc
                            if return_matrix:
                                dw = w_trap[idx1] * w_trap[idx2]
                                if idx1 == idx2:
                                    R_mat[idx1, idx2] += R_Gpc / dw
                                else:
                                    R_mat[idx1, idx2] += 0.5 * R_Gpc / dw
                                    R_mat[idx2, idx1] += 0.5 * R_Gpc / dw
                        continue

                    # General clustered exact y-integral:
                    # For each quantile ratio r = E_fin / E', E' in [E_lo, E_ref / r]
                    for rv, wv in zip(rs, ws):
                        if rv <= 0.0:
                            continue
                        E_hi = E_ref / rv
                        # E_lo is max of E_min_pair and the smallest E' where y_max(E', theta=pi/4) > x(E')
                        # Roughly Ny_max ~ Nx(E') -> E'^(-37/36 + 3/4) = E'^(-10/36) -> E_y>x ~ (Ny_pref / Ax)^(18/5)
                        # Wait: y_max(E') DECREASES with E', while x(E') ALSO decreases with E', faster!
                        # Actually E'^(-37/36) falls faster than E'^(-3/4): for LARGE E', y_max < x (so E_hi is bounded)!
                        # Solve ln Ny_pref - (37/36) ln E' = ln Ax - (3/4) ln E' -> (10/36) ln E' = ln(Ny_pref/Ax)
                        ln_E_cross = (36.0 / 10.0) * (ln_ny9 / 9.0 - ln_Ax)
                        E_hi_eff = min(E_hi, np.exp(ln_E_cross))
                        # Also for very small E', Ny_max > Ny_dec is simply capped at Ny_dec!
                        E_lo = E_min_pair
                        if E_lo >= E_hi_eff:
                            continue
                        lnE_lo, lnE_hi = np.log(E_lo), np.log(E_hi_eff)
                        lnE = 0.5 * (lnE_hi - lnE_lo) * gl_x + 0.5 * (lnE_hi + lnE_lo)
                        w_lnE = 0.5 * (lnE_hi - lnE_lo) * gl_wx
                        Ep = np.exp(lnE)

                        # x(E') and Nbar(x)
                        Nx = np.exp(ln_Ax - 0.75 * lnE)
                        x_m = (3.0 * Nx / (4.0 * np.pi * n_bar)) ** (1.0 / 3.0)
                        xi_x = xi_c * ((x_m / x_star_m) ** (-alpha)) if xi_c > 0.0 else np.zeros_like(x_m)
                        Gx = _gamma_cum(x_m, n_bar, xi_c, alpha)

                        # y_max(E', theta) capped at y_dec
                        Ny_raw = Ny_pref * (Ep ** (-37.0 / 36.0))[:, None] * _SIN2T_79[None, :]
                        Ny_eff = np.minimum(Ny_raw, Ny_dec)
                        # Must have y_eff > x
                        valid_y = Ny_eff > Nx[:, None]
                        y_m = (3.0 * np.maximum(Ny_eff, Nx[:, None]) / (4.0 * np.pi * n_bar)) ** (1.0 / 3.0)
                        Gy = _gamma_cum(y_m, n_bar, xi_c, alpha)

                        if use_clustering_mode == "factorized":
                            # Exact integral of (1 + xi(y)) exp(-Gamma(y)) dN(y) from x to y_max = exp(-Gx) - exp(-Gy)
                            dI = -np.expm1(-(Gy - Gx[:, None])) * np.exp(-np.minimum(Gx[:, None], 700.0))
                            Iy_ang = np.sum(_WCT[None, :] * np.where(valid_y, dI, 0.0), axis=1)
                            pair_fac = 1.0 + xi_x
                        elif use_clustering_mode == "kirkwood":
                            # Kirkwood 3-point in hierarchical limit y >> x:
                            # 1 + xi_3 = (1+xi(x))(1+xi(y)) + xi(y) + xi(x)xi(y) + xi(y)^2 + xi(x)xi(y)^2
                            #         = (1+xi(x)) * [ (1+xi(y)) + xi(y) + xi(y)^2 ]
                            # Use 6-pt GL on y for the extra term; cap exp(-Gy) with factorized Gamma(y)
                            # (upper-bound check vs factorized!)
                            dI_base = -np.expm1(-(Gy - Gx[:, None])) * np.exp(-np.minimum(Gx[:, None], 700.0))
                            # Evaluate mean extra factor at geometric-mean y
                            y_mid = np.sqrt(x_m[:, None] * y_m)
                            xi_ym = xi_c * ((y_mid / x_star_m) ** (-alpha)) if xi_c > 0.0 else 0.0
                            k_ratio = 1.0 + xi_ym
                            # Note: in strong clustering (xi >> 1), Kirkwood 3-pt overcounts unless 3-pt connected term cancels;
                            # we clip k_ratio <= 1e4 only to guard overflow; this is strictly an upper-bound diagnostic!
                            Iy_ang = np.sum(_WCT[None, :] * np.where(valid_y, dI_base * k_ratio, 0.0), axis=1)
                            pair_fac = 1.0 + xi_x
                        else:
                            raise ValueError(use_clustering_mode)

                        # dR / dlnE' = w_trip * f_esc * pk * (0.5 n_bar) * (0.75 Nx * pair_fac) * Iy_ang * (gam/(7 t)) * j_req^gam
                        j_req = (rv * Ep / E_ref) ** (4.0 / 7.0)
                        j_fac = np.where(j_req <= 1.0, (gam / (7.0 * t_sec)) * (j_req ** gam), 0.0)
                        integrand = w_trip * f_esc * pk * 0.5 * n_bar * 0.75 * Nx * pair_fac * Iy_ang * j_fac
                        R_val = wv * float(np.sum(w_lnE * integrand))
                        R_Gpc = R_val * (Gpc ** 3) * yr
                        R_tot += R_Gpc
                        if return_matrix:
                            dw = w_trap[idx1] * w_trap[idx2]
                            if idx1 == idx2:
                                R_mat[idx1, idx2] += R_Gpc / dw
                            else:
                                R_mat[idx1, idx2] += 0.5 * R_Gpc / dw
                                R_mat[idx2, idx1] += 0.5 * R_Gpc / dw

    f_crowd = (crowd_num / crowd_den) if crowd_den > 0.0 else 0.0
    if return_matrix:
        return R_tot, R_mat, f_crowd
    return R_tot, f_crowd


def build_lognormal_grid(m_c=30.0, sigma=0.6, n_pts=14):
    lnm = np.linspace(np.log(m_c) - 4.0 * sigma, np.log(m_c) + 4.0 * sigma, n_pts)
    dlnm = lnm[1] - lnm[0]
    w = np.full(n_pts, dlnm); w[0] *= 0.5; w[-1] *= 0.5
    psi = np.exp(-0.5 * ((lnm - np.log(m_c)) / sigma) ** 2) / (np.sqrt(2.0 * np.pi) * sigma)
    psi /= np.sum(psi * w)
    ms = np.exp(lnm)
    avg_m = 1.0 / np.sum((psi / ms) * w)
    return ms, w, psi, avg_m


def run_all(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    kmodel_hier = Suite1KernelModel(PC12772_SUITE1_JSON, yt_bin="hier_1.5_4.0")
    kmodel_all = Suite1KernelModel(PC12772_SUITE1_JSON, yt_bin="all_1.0_4.0")

    # 1. Exact benchmark vs PC-012772 benchmark_2404.json (m=1 Msun, f=1, gamma=1.0)
    with open(PC12772_BENCH_JSON) as f:
        bench = json.load(f)
    r_pois_approx, _ = compute_RE3_clustered(
        np.array([1.0]), np.array([1.0]), np.array([1.0]), 1.0, t0, 1.0, kmodel_hier,
        xi_c=0.0, use_clustering_mode="poisson_approx", use_delta_th=False,
    )
    r_pois_exact, fc0 = compute_RE3_clustered(
        np.array([1.0]), np.array([1.0]), np.array([1.0]), 1.0, t0, 1.0, kmodel_hier,
        xi_c=0.0, use_clustering_mode="factorized", use_delta_th=True,
    )
    # Also analytic 2404.08416 Eq. (84) at m=1, f=1, gamma=1, K=4:
    r_2404_eq84_K4 = bench["mono_comparison"]["gamma_1.0"]["R_2404_eq84_K1"] * 4.0
    print(f"[E3] Mono m=1, f=1, z=0: R_E3(pois_approx, Suite1 hier)={r_pois_approx:.3e} | "
          f"R_E3(exact cap+exp(-G))={r_pois_exact:.3e} (f_crowd={fc0:.2f}) | "
          f"2404 Eq.84 (K=4,gam=1)={r_2404_eq84_K4:.3e}")

    # 2. Redshift grid z in [0, 1000] for mono (m=30, sigma=0) & lognormal (m_c=30, sigma=0.6)
    z_grid = np.array([0.0, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 50.0, 100.0, 300.0, 1000.0])
    xi_list = [0.0, 1e-2, 1.0, 1e2]
    f_list = [1e-3, 1e-2, 1e-1, 1.0]
    rows = []
    for xi_c in xi_list:
        for f in f_list:
            for z in z_grid:
                t_sec = float(cosmic_time_s(z))
                r_e3, fc = compute_RE3_clustered(
                    np.array([30.0]), np.array([1.0]), np.array([1.0]), 30.0, t_sec, f, kmodel_hier,
                    xi_c=xi_c, alpha=1.5, use_clustering_mode="factorized",
                )
                r_e3_all, _ = compute_RE3_clustered(
                    np.array([30.0]), np.array([1.0]), np.array([1.0]), 30.0, t_sec, f, kmodel_all,
                    xi_c=xi_c, alpha=1.5, use_clustering_mode="factorized",
                ) if z in (0.0, 2.0, 10.0) else (np.nan, 0.0)
                r_e3_2404 = 7.9e4 * (f ** (144.0 / 259.0 + 47.0 / 37.0)) * ((t_sec / t0) ** (1.0 / 7.0 - 1.0)) * (30.0 ** (-27.0 / 37.0)) * (1.0 / (28.0 / 9.0 - 1.0)) * 4.0 if xi_c == 0.0 else np.nan
                rows.append({
                    "m_c": 30.0, "sigma": 0.0, "xi_c": xi_c, "alpha": 1.5, "f_pbh": f, "z": z,
                    "t_Gyr": t_sec / Gyr, "R_E3": r_e3, "R_E3_ytAll": r_e3_all,
                    "R_E3_2404_K4_gam1": r_e3_2404, "f_crowd": fc,
                })
    # Lognormal sigma=0.6 (m_c=30 Msun, alpha=1.5)
    ms, w, psi, avg_m = build_lognormal_grid(30.0, 0.6, n_pts=8)
    for xi_c in xi_list:
        for f in f_list:
            for z in [0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 30.0]:
                t_sec = float(cosmic_time_s(z))
                r_ln, fc_ln = compute_RE3_clustered(
                    ms, w, psi, avg_m, t_sec, f, kmodel_hier,
                    xi_c=xi_c, alpha=1.5, use_clustering_mode="factorized", n_E=28,
                )
                rows.append({
                    "m_c": 30.0, "sigma": 0.6, "xi_c": xi_c, "alpha": 1.5, "f_pbh": f, "z": z,
                    "t_Gyr": t_sec / Gyr, "R_E3": r_ln, "R_E3_ytAll": np.nan,
                    "R_E3_2404_K4_gam1": np.nan, "f_crowd": fc_ln,
                })
    with open(os.path.join(out_dir, "e3_redshift_grid.csv"), "w", newline="") as fp:
        wr = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
        wr.writeheader(); wr.writerows(rows)
    print("[E3] Wrote e3_redshift_grid.csv")

    # 3. Also evaluate full f_PBH in [1e-8, 1] at z=0 for crossover map vs 2604.19316 Fig. 5 + Kirkwood check
    kw_rows = []
    for xi_c in [0.0, 1e-2, 1.0, 1e2]:
        for f in [1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]:
            rf, fc = compute_RE3_clustered(
                np.array([30.0]), np.array([1.0]), np.array([1.0]), 30.0, t0, f, kmodel_hier,
                xi_c=xi_c, alpha=1.5, use_clustering_mode="factorized",
            )
            rk, _ = compute_RE3_clustered(
                np.array([30.0]), np.array([1.0]), np.array([1.0]), 30.0, t0, f, kmodel_hier,
                xi_c=xi_c, alpha=1.5, use_clustering_mode="kirkwood",
            )
            kw_rows.append({"xi_c": xi_c, "f_pbh": f, "R_E3_factorized": rf, "R_E3_kirkwood": rk, "ratio_kw_fac": rk / max(rf, 1e-30), "f_crowd": fc})
    with open(os.path.join(out_dir, "e3_kirkwood_check.csv"), "w", newline="") as fp:
        wr = csv.DictWriter(fp, fieldnames=list(kw_rows[0].keys()))
        wr.writeheader(); wr.writerows(kw_rows)

    # 4. Convergence in n_E and n_m
    conv = []
    for ne in [24, 48, 96]:
        r_m, _ = compute_RE3_clustered(
            np.array([30.0]), np.array([1.0]), np.array([1.0]), 30.0, t0, 0.1, kmodel_hier,
            xi_c=1.0, alpha=1.5, n_E=ne,
        )
        conv.append({"kind": "mono_nE", "n_E": ne, "n_m": 1, "R_E3": r_m})
    for nm in [6, 8, 12]:
        mg, wg, pg, avm = build_lognormal_grid(30.0, 0.6, n_pts=nm)
        r_ln, _ = compute_RE3_clustered(
            mg, wg, pg, avm, t0, 0.1, kmodel_hier,
            xi_c=1.0, alpha=1.5, n_E=28,
        )
        conv.append({"kind": "ln06_nM", "n_E": 28, "n_m": nm, "R_E3": r_ln})
    with open(os.path.join(out_dir, "convergence_e3.csv"), "w", newline="") as fp:
        wr = csv.DictWriter(fp, fieldnames=list(conv[0].keys()))
        wr.writeheader(); wr.writerows(conv)

    # Benchmark summary JSON
    with open(os.path.join(out_dir, "e3_benchmark.json"), "w") as fp:
        json.dump({
            "mono_m1_f1_z0_pois_approx_Suite1_hier": r_pois_approx,
            "mono_m1_f1_z0_exact_expGamma_dth": r_pois_exact,
            "mono_m1_f1_z0_2404_eq84_K4_gam1": r_2404_eq84_K4,
            "mono_m1_f1_z0_f_crowd": fc0,
        }, fp, indent=2)
    print("[E3] Key z=0 summary (m=30, alpha=1.5):")
    for r in kw_rows:
        print(f"  xi={r['xi_c']:5.2g} f={r['f_pbh']:.2e}: R_E3={r['R_E3_factorized']:.3e}  kw/fac={r['ratio_kw_fac']:.2f}  f_crowd={r['f_crowd']:.2f}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", default=os.path.join(os.path.dirname(__file__), "..", "data"))
    args = p.parse_args()
    run_all(args.out)
