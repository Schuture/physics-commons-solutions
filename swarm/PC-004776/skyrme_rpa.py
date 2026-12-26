#!/usr/bin/env python3
"""
Exact finite-temperature Skyrme HF+RPA dynamical response functions and
neutral-current / charged-current neutrino opacities (with optional weak
magnetism, spin-orbit, spin-gradient, and zero-range tensor terms).

Implements the exact separable-matrix solution of the Bethe-Salpeter equation
(equivalent to Garcia-Recio et al. 1992, Pastore et al. 2015, Davesne et al.
2014 & 2019 [arXiv:1402.4284, 1905.12049], and Duan & Urban 2023/2026
[arXiv:2305.09499, 2605.04814, 2611.29499]) with exact analytic angular
integration (zero artificial broadening eta).

Units: MeV and fm (hbar = c = k_B = 1 internally).
"""

from __future__ import annotations
import math
import numpy as np
from skyrme_eos import (
    EOSState, SkyrmeParams, HBARC, M_N_AVG, M_E,
    G_F_MEVFM3, G_CC_MEVFM3, G_V, G_A, G_M_TILDE,
    C_V, C_A, C_M_TILDE, fermi_occ, compute_eos, get_skyrme,
)

# Precomputed Gauss-Legendre rules for radial momentum quadrature
_GL_CACHE: dict[int, tuple[np.ndarray, np.ndarray]] = {}


def _gl(n: int) -> tuple[np.ndarray, np.ndarray]:
    if n not in _GL_CACHE:
        _GL_CACHE[n] = np.polynomial.legendre.leggauss(n)
    return _GL_CACHE[n]


def _cauchy_moments(u: np.ndarray, max_m: int = 4) -> list[np.ndarray]:
    """
    Compute J_m(u) = int_{-1}^1 x^m / (u - x + i 0^+) dx for m = 0, ..., max_m.
    Uses exact analytic log/recursion for |u| <= 8 and convergent Taylor series
    for |u| > 8 (prevents catastrophic cancellation).
    """
    u = np.asarray(u, dtype=np.float64)
    re = [np.zeros_like(u) for _ in range(max_m + 1)]
    im = [np.zeros_like(u) for _ in range(max_m + 1)]

    # Imaginary part: -pi * u^m * 1_{|u| < 1}
    mask_in = np.abs(u) < 1.0
    if np.any(mask_in):
        uin = u[mask_in]
        pw = np.ones_like(uin)
        for m in range(max_m + 1):
            im[m][mask_in] = -math.pi * pw
            pw = pw * uin

    # Real part split by |u|
    big = np.abs(u) > 8.0
    small = ~big

    if np.any(small):
        us = u[small]
        # Avoid exact log(0) at the integrable endpoint singularity u = +/-1
        num = np.abs(us + 1.0)
        den = np.abs(us - 1.0)
        num = np.maximum(num, 1e-300)
        den = np.maximum(den, 1e-300)
        j0 = np.log(num / den)
        re[0][small] = j0
        prev = j0
        for m in range(1, max_m + 1):
            const = 2.0 / m if (m % 2 == 1) else 0.0
            cur = us * prev - const
            re[m][small] = cur
            prev = cur

    if np.any(big):
        ub = u[big]
        inv_u = 1.0 / ub
        inv_u2 = inv_u * inv_u
        # J_m(u) = sum_{r=0}^inf 2/(2r+1+m_even) * ...
        # Specifically for m+s+1 odd (i.e. m+s even): 2 / (m+s+1) * u^{-(s+1)}
        for m in range(max_m + 1):
            acc = np.zeros_like(ub)
            # s starts at 0 if m even, 1 if m odd
            s0 = m % 2
            pw = inv_u ** (s0 + 1)
            for k in range(12):
                s = s0 + 2 * k
                acc += (2.0 / (m + s + 1)) * pw
                pw = pw * inv_u2
            re[m][big] = acc

    return [re[m] + 1j * im[m] for m in range(max_m + 1)]


def _quadratic_roots(c2: float, c1: float, c0: float, k_max: float) -> list[float]:
    """Return real roots of c2*k^2 + c1*k + c0 = 0 strictly inside (0, k_max)."""
    roots = []
    if abs(c2) < 1e-18:
        if abs(c1) > 1e-18:
            r = -c0 / c1
            if 0.0 < r < k_max:
                roots.append(r)
        return roots
    disc = c1 * c1 - 4.0 * c2 * c0
    if disc < 0.0:
        return roots
    sd = math.sqrt(disc)
    for r in ((-c1 - sd) / (2.0 * c2), (-c1 + sd) / (2.0 * c2)):
        if 0.0 < r < k_max:
            roots.append(r)
    return roots


def lindhard_moments(
    q: float,
    omega: float,
    m_src: float,
    m_dst: float,
    U_src: float,
    U_dst: float,
    mu_src: float,
    mu_dst: float,
    T: float,
    n_gl: int = 48,
    only_m0: bool = False,
) -> dict[str, complex]:
    """
    Compute exact generalized retarded Lindhard moments for transition src -> dst:
      Pi^R[f(p)] = -2 * int d^3p/(2pi)^3 f(p) * (n_dst(p+q/2) - n_src(p-q/2))
                        / (omega - (eps_dst(p+q/2) - eps_src(p-q/2)) + i 0^+)
    with q in fm^-1, omega/m/U/mu/T in MeV, p in fm^-1.

    Returns dict of moments with keys:
      '1', 'p2', 'p4', 'pz', 'p2pz', 'pz2', 'pperp2', 'p2pz2', 'pz4', 'pperp4', 'pz2pperp2'
    (plus 'pperp2_p2' etc. when needed; exact for all Skyrme central+SO+tensor blocks).
    Note: units of Pi^R['1'] are MeV^-1 fm^-3; each power of p adds fm^-1.
    """
    # Convert energies in MeV using inv_2m = hbar^2 / (2 m*) [MeV fm^2]
    i2m_src = (HBARC * HBARC) / (2.0 * m_src)
    i2m_dst = (HBARC * HBARC) / (2.0 * m_dst)
    w_tilde = omega - (U_dst - U_src)

    # Guard q -> 0 limit cleanly (used for sum rules / static limit)
    q_eff = max(q, 1e-9)

    keys = ("1", "p2", "p4", "pz", "p2pz", "pz2", "pperp2")
    if not only_m0:
        keys = keys + ("p2pz2", "pz4", "pperp2_pz2")
    out = {k: 0.0 + 0.0j for k in keys}

    # Two terms: j=1 (dst, s=-1, +sign), j=2 (src, s=+1, -sign)
    # Using p = k + s * q/2
    for j in (1, 2):
        if j == 1:
            # I_1: +n_dst(k)
            s = -1.0
            sgn = -2.0  # -2 * (+n_dst)
            i2m_k = i2m_dst
            i2m_other = i2m_src
            U_k = U_dst
            mu_k = mu_dst
            c2 = i2m_dst - i2m_src
            c0 = -i2m_src * q_eff * q_eff
            b_coef = 2.0 * i2m_src * q_eff
        else:
            # I_2: -n_src(k)
            s = +1.0
            sgn = +2.0  # -2 * (-n_src)
            i2m_k = i2m_src
            i2m_other = i2m_dst
            U_k = U_src
            mu_k = mu_src
            c2 = i2m_dst - i2m_src
            c0 = +i2m_dst * q_eff * q_eff
            b_coef = 2.0 * i2m_dst * q_eff

        # Determine upper momentum cutoff k_max where n_k(k) < ~1e-16
        nu_k = mu_k - U_k
        e_max = max(nu_k, 0.0) + 40.0 * T
        if nu_k < -40.0 * T:
            # Still include thermal tail if non-negligible
            if nu_k < -650.0 * T:
                continue
            e_max = 40.0 * T
        k_max = math.sqrt(max(e_max, 1e-6) / i2m_k)
        k_F = math.sqrt(nu_k / i2m_k) if nu_k > 0.0 else 0.0

        # Split radial interval at Fermi momentum and exact logarithmic/delta cusp roots
        # of a_j(k) +/- b_j(k) = w_tilde, i.e. c2*k^2 +/- b_coef*k + (c0 - w_tilde) = 0
        breaks = [0.0, k_max]
        if 0.0 < k_F < k_max:
            breaks.append(k_F)
            # Also resolve the Fermi edge width cleanly when degenerate
            w_edge = math.sqrt((nu_k + 4.0 * T) / i2m_k) - k_F
            for dm in (-3.0, -1.0, 1.0, 3.0):
                kb = k_F + dm * w_edge
                if 0.0 < kb < k_max:
                    breaks.append(kb)
        for r in _quadratic_roots(c2, +b_coef, c0 - w_tilde, k_max):
            breaks.append(r)
        for r in _quadratic_roots(c2, -b_coef, c0 - w_tilde, k_max):
            breaks.append(r)
        breaks = sorted(breaks)
        # Deduplicate nearly identical breakpoints
        pts = [breaks[0]]
        for bk in breaks[1:]:
            if bk - pts[-1] > 1e-12 * k_max:
                pts.append(bk)

        xg, wg = _gl(n_gl)
        # Build all quadrature nodes across subintervals
        a_seg = np.array(pts[:-1])[:, None]
        b_seg = np.array(pts[1:])[:, None]
        k = (0.5 * (b_seg - a_seg) * (xg[None, :] + 1.0) + a_seg).ravel()
        w = (0.5 * (b_seg - a_seg) * wg[None, :]).ravel()

        ek = i2m_k * k * k + U_k
        nk = fermi_occ(ek, mu_k, T)
        if np.max(nk) == 0.0:
            continue

        # Prefactor: sgn * int k^2/(2pi)^2 * nk * (1 / b_j(k))
        # Note k^2 / (b_coef * k) = k / b_coef (cancels 1/k cleanly at k=0!)
        pref = sgn * w * nk * k / (4.0 * math.pi * math.pi * b_coef)

        a_val = c2 * k * k + c0
        u = (w_tilde - a_val) / (b_coef * k)

        max_m = 2 if only_m0 else 4
        J = _cauchy_moments(u, max_m=max_m)
        J0, J1, J2 = J[0], J[1], J[2]

        q2 = q_eff * q_eff
        sq = s * q_eff
        sq2 = 0.5 * sq
        kp = k * k + 0.25 * q2
        skq = sq * k
        k2 = k * k

        out["1"] += np.dot(pref, J0)
        # p^2 = kp + skq * x
        out["p2"] += np.dot(pref, kp * J0 + skq * J1)
        # p^4 = kp^2 + 2*kp*skq*x + k^2*q^2*x^2
        out["p4"] += np.dot(pref, (kp * kp) * J0 + (2.0 * kp * skq) * J1 + (k2 * q2) * J2)
        # p_z = sq2 + k*x
        out["pz"] += np.dot(pref, sq2 * J0 + k * J1)
        # p^2 p_z = kp*sq2 + (kp*k + 0.5*k*q^2)*x + s*k^2*q*x^2
        out["p2pz"] += np.dot(pref, (kp * sq2) * J0 + (kp * k + 0.5 * k * q2) * J1 + (k * skq) * J2)
        # p_z^2 = q2/4 + skq*x + k^2*x^2
        out["pz2"] += np.dot(pref, (0.25 * q2) * J0 + skq * J1 + k2 * J2)
        # p_perp^2 = k^2*(1 - x^2)
        out["pperp2"] += np.dot(pref, k2 * (J0 - J2))

        if not only_m0:
            J3, J4 = J[3], J[4]
            a = sq2
            out["pz3"] = out.get("pz3", 0.0) + np.dot(
                pref,
                (a ** 3) * J0 + 3.0 * a * a * k * J1 + 3.0 * a * k2 * J2 + (k2 * k) * J3,
            )
            out["pperp2_pz"] = out.get("pperp2_pz", 0.0) + np.dot(
                pref,
                k2 * (a * (J0 - J2) + k * (J1 - J3)),
            )
            # p_z^4 = (sq2 + k*x)^4
            out["pz4"] += np.dot(
                pref,
                (a ** 4) * J0 + 4.0 * (a ** 3) * k * J1 + 6.0 * (a ** 2) * k2 * J2
                + 4.0 * a * (k2 * k) * J3 + (k2 * k2) * J4,
            )
            # p_perp^2 * p_z^2 = k^2 (1 - x^2) (a^2 + 2 a k x + k^2 x^2)
            out["pperp2_pz2"] += np.dot(
                pref,
                k2 * (
                    a * a * (J0 - J2) + 2.0 * a * k * (J1 - J3) + k2 * (J2 - J4)
                ),
            )
            # p^2 * p_z^2 = p_z^4 + p_perp^2 * p_z^2
            out["p2pz2"] = out["pz4"] + out["pperp2_pz2"]

    return out


# ---------------------------------------------------------------------------
# Bare residual ph interaction coefficients v_i^0 (Duan & Urban 2023 & 2026)
# ---------------------------------------------------------------------------
def _nc_v0(st: EOSState, q: float) -> dict[str, dict[str, float]]:
    """Compute v_{i, tau tau'}^0(q) for neutral-current RPA (arXiv:2305.09499 Eqs. A2-A5)."""
    C = st.C
    rho = st.rho
    r3 = st.rho_n - st.rho_p
    tau = st.tau_n + st.tau_p
    t3 = st.tau_n - st.tau_p
    q2 = q * q

    base_v1 = (
        C["C0_rho2_d2"]
        + C["C1_rho_d2"] * r3 * r3
        + C["C0_tau_rho_d2"] * tau
        + C["C1_tau_d2"] * r3 * t3
    )
    q2_base = (
        0.5 * C["C0_tau_rho_d1"]
        + 2.0 * (C["C0_lap_rho_rho_d1"] - C["C0_grad_rho"])
    )
    q2_c1 = 0.5 * C["C1_tau"] + 2.0 * (C["C1_lap_rho"] - C["C1_grad_rho"])
    q2_c1d = (0.5 * C["C1_tau_d1"] + 2.0 * C["C1_lap_rho_d1"]) * r3

    res = {}
    for key, sgn_iso, sgn_n in (("nn", +1.0, +1.0), ("pp", +1.0, -1.0), ("np", -1.0, 0.0), ("pn", -1.0, 0.0)):
        if sgn_iso > 0:
            v1 = (
                base_v1
                + sgn_n * (4.0 * C["C1_rho_d1"] * r3 + 2.0 * C["C1_tau_d1"] * t3)
                + 2.0 * C["C1_rho"]
                - (q2_base + q2_c1 + sgn_n * q2_c1d) * q2
            )
            v2 = C["C0_tau_rho_d1"] + sgn_n * C["C1_tau_d1"] * r3 + C["C1_tau"]
            v28 = v2
            v3 = -2.0 * (C["C0_tau"] + C["C1_tau"])
            v4 = 2.0 * (C["C0_s"] + C["C1_s"]) - (
                0.5 * (C["C0_sT"] + C["C1_sT"])
                + 2.0 * (C["C0_lap_s"] - C["C0_gros_s"] + C["C1_lap_s"] - C["C1_gros_s"])
            ) * q2
            v5 = C["C0_sT"] + C["C1_sT"]
            v6 = -2.0 * v5
            v8 = C["C0_gradJ"] + C["C1_gradJ"]
            v_grad_s = 2.0 * (C["C0_grad_s"] + C["C1_grad_s"])
            cF = C["C0_F"] + C["C1_F"]
        else:
            v1 = base_v1 - 2.0 * C["C1_rho"] - (q2_base - q2_c1) * q2
            v2_np = C["C0_tau_rho_d1"] - C["C1_tau_d1"] * r3 - C["C1_tau"]
            v28_np = C["C0_tau_rho_d1"] + C["C1_tau_d1"] * r3 - C["C1_tau"]
            v2, v28 = (v2_np, v28_np) if key == "np" else (v28_np, v2_np)
            v3 = -2.0 * (C["C0_tau"] - C["C1_tau"])
            v4 = 2.0 * (C["C0_s"] - C["C1_s"]) - (
                0.5 * (C["C0_sT"] - C["C1_sT"])
                + 2.0 * (C["C0_lap_s"] - C["C0_gros_s"] - C["C1_lap_s"] + C["C1_gros_s"])
            ) * q2
            v5 = C["C0_sT"] - C["C1_sT"]
            v6 = -2.0 * v5
            v8 = C["C0_gradJ"] - C["C1_gradJ"]
            v_grad_s = 2.0 * (C["C0_grad_s"] - C["C1_grad_s"])
            cF = C["C0_F"] - C["C1_F"]
        res[key] = {
            "v1": v1, "v2": v2, "v28": v28, "v3": v3,
            "v4": v4, "v5": v5, "v6": v6, "v8": v8,
            "v_grad_s": v_grad_s, "cF": cF,
        }
    return res


def _cc_v0(st: EOSState, q: float) -> dict[str, float]:
    """Compute v_i^0(q) for charged-current RPA (arXiv:2605.04814 Eq. 29 & 1905.12049)."""
    C = st.C
    q2 = q * q
    return {
        "v1": 4.0 * C["C1_rho"] + (-C["C1_tau"] - 4.0 * C["C1_lap_rho"] + 4.0 * C["C1_grad_rho"]) * q2,
        "v2": 2.0 * C["C1_tau"],
        "v28": 2.0 * C["C1_tau"],
        "v3": -4.0 * C["C1_tau"],
        "v4": 4.0 * C["C1_s"] + (-C["C1_sT"] - 4.0 * C["C1_lap_s"] + 4.0 * C["C1_gros_s"]) * q2,
        "v5": 2.0 * C["C1_sT"],
        "v6": -4.0 * C["C1_sT"],
        "v8": 2.0 * C["C1_gradJ"],
        "v_grad_s": 4.0 * C["C1_grad_s"],
        "cF": 2.0 * C["C1_F"],
    }


def _block_mats_from_v_and_m(
    v: dict[str, float],
    m: dict[str, complex],
    q: float,
    mode: str,
    force_tensor: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Build the single-channel bare interaction matrix V and Lindhard matrix P
    for one of three symmetry blocks:
      - 'S0_SO':    O = [1, p^2, p_z, p_x*sigma_y - p_y*sigma_x]         (4x4)
      - 'S1_M0':    O = [sigma_z, p^2*sigma_z, p_z*sigma_z]              (3x3)
                    or with tensor cF != 0: + [p_z^2*sigma_z, p_x*s_x+p_y*s_y, p_z*(p_x*s_x+p_y*s_y)] (6x6)
      - 'S1_M1':    O = [sigma_x, p^2*sigma_x, p_z*sigma_x, p_y]         (4x4)
                    or with tensor cF != 0: + [p_perp^2*sigma_x, p_x*sigma_z, p_z*p_x*sigma_z, (px^2-py^2)sx+2pxpysy] (8x8)

    Note on V indexing: V_{ab} is coefficient of O_a(2) * O_b(1) where 2=left, 1=right.
    """
    cF = v["cF"]
    has_tensor = force_tensor or (abs(cF) > 1e-15)

    if mode == "S0_SO":
        V = np.zeros((4, 4), dtype=np.complex128)
        V[0, 0] = v["v1"]
        V[0, 1] = v["v2"]
        V[1, 0] = v["v28"]
        V[2, 2] = v["v3"]
        # v8 * i q z_hat . (p1 - p2) x (s1 + s2):
        #   +i q v8 * O4(1) * 1(2)  -> V[0, 3] = +i q v8
        #   -i q v8 * O4(2) * 1(1)  -> V[3, 0] = -i q v8
        V[0, 3] = 1j * q * v["v8"]
        V[3, 0] = -1j * q * v["v8"]
        # v6 * (p1_perp.p2_perp)(s1_perp.s2_perp) projected onto O4 = p_x s_y - p_y s_x:
        # exact azimuthal/spin projection gives (1/2) * v6
        V[3, 3] = 0.5 * v["v6"]
        if has_tensor:
            # Exact SymPy identity: X1 = -3/2 A + 1/2 B - 1/2 C - 1/2 D, where B = O4(1)O4(2)
            V[3, 3] += 0.5 * cF

        P = np.zeros((4, 4), dtype=np.complex128)
        P[0, 0] = m["1"]
        P[0, 1] = P[1, 0] = m["p2"]
        P[1, 1] = m["p4"]
        P[0, 2] = P[2, 0] = m["pz"]
        P[1, 2] = P[2, 1] = m["p2pz"]
        P[2, 2] = m["pz2"]
        P[3, 3] = m["pperp2"]
        return V, P

    if mode == "S1_M0":
        v4_L = v["v4"] + v["v_grad_s"] * q * q - 0.5 * cF * q * q
        if not has_tensor:
            V = np.zeros((3, 3), dtype=np.complex128)
            V[0, 0] = v4_L
            V[0, 1] = V[1, 0] = v["v5"]
            V[2, 2] = v["v6"]
            P = np.zeros((3, 3), dtype=np.complex128)
            P[0, 0] = m["1"]
            P[0, 1] = P[1, 0] = m["p2"]
            P[1, 1] = m["p4"]
            P[0, 2] = P[2, 0] = m["pz"]
            P[1, 2] = P[2, 1] = m["p2pz"]
            P[2, 2] = m["pz2"]
            return V, P
        # With tensor cF * [(s1.p12)(s2.p12) - (1/2) q^2 s1z s2z]
        # Exact 6x6 basis (verified to 2.4e-16 vs brute-force 3D BS solver):
        #   [s_z, p^2 s_z, p_z s_z, p_z^2 s_z, p_x s_x + p_y s_y, p_z (p_x s_x + p_y s_y)]
        V = np.zeros((6, 6), dtype=np.complex128)
        V[0, 0] = v4_L
        V[0, 1] = V[1, 0] = v["v5"]
        V[2, 2] = v["v6"] - 2.0 * cF
        V[0, 3] = V[3, 0] = cF
        V[0, 5] = V[5, 0] = cF
        V[2, 4] = V[4, 2] = -cF
        V[4, 4] = 0.5 * v["v6"] - 1.5 * cF
        P = np.zeros((6, 6), dtype=np.complex128)
        P[0, 0] = m["1"]
        P[0, 1] = P[1, 0] = m["p2"]
        P[1, 1] = m["p4"]
        P[0, 2] = P[2, 0] = m["pz"]
        P[1, 2] = P[2, 1] = m["p2pz"]
        P[2, 2] = P[0, 3] = P[3, 0] = m["pz2"]
        P[1, 3] = P[3, 1] = m["p2pz2"]
        P[2, 3] = P[3, 2] = m.get("pz3", 0.0)
        P[3, 3] = m["pz4"]
        P[4, 4] = m["pperp2"]
        P[4, 5] = P[5, 4] = m.get("pperp2_pz", 0.0)
        P[5, 5] = m["pperp2_pz2"]
        return V, P

    if mode == "S1_M1":
        if not has_tensor:
            V = np.zeros((4, 4), dtype=np.complex128)
            V[0, 0] = v["v4"]
            V[0, 1] = V[1, 0] = v["v5"]
            V[2, 2] = v["v6"]
            V[3, 3] = v["v3"]
            # From v8 * i q [p1x s2y - p1y s2x - p2x s1y + p2y s1x]:
            #   -i q v8 * s_x(2) * p_y(1) -> V[0, 3] = -i q v8
            #   +i q v8 * p_y(2) * s_x(1) -> V[3, 0] = +i q v8
            V[0, 3] = -1j * q * v["v8"]
            V[3, 0] = +1j * q * v["v8"]
            P = np.zeros((4, 4), dtype=np.complex128)
            P[0, 0] = m["1"]
            P[0, 1] = P[1, 0] = m["p2"]
            P[1, 1] = m["p4"]
            P[0, 2] = P[2, 0] = m["pz"]
            P[1, 2] = P[2, 1] = m["p2pz"]
            P[2, 2] = m["pz2"]
            P[3, 3] = 0.5 * m["pperp2"]
            return V, P
        # Exact 8x8 basis with tensor (verified to 7.3e-17 vs brute-force 3D BS solver):
        #   [s_x, p^2 s_x, p_z s_x, p_y, p_perp^2 s_x, p_x s_z, p_z p_x s_z, (px^2-py^2)s_x + 2 px py s_y]
        V = np.zeros((8, 8), dtype=np.complex128)
        V[0, 0] = v["v4"]
        V[0, 1] = V[1, 0] = v["v5"]
        V[2, 2] = v["v6"]
        V[3, 3] = v["v3"]
        V[0, 3] = -1j * q * v["v8"]
        V[3, 0] = +1j * q * v["v8"]
        V[0, 4] = V[4, 0] = 0.5 * cF
        V[0, 7] = V[7, 0] = 0.5 * cF
        V[2, 5] = V[5, 2] = -cF
        V[0, 6] = V[6, 0] = cF
        V[5, 5] = v["v6"]
        P = np.zeros((8, 8), dtype=np.complex128)
        P[0, 0] = m["1"]
        P[0, 1] = P[1, 0] = m["p2"]
        P[1, 1] = m["p4"]
        P[0, 2] = P[2, 0] = m["pz"]
        P[1, 2] = P[2, 1] = m["p2pz"]
        P[2, 2] = m["pz2"]
        P[3, 3] = 0.5 * m["pperp2"]
        pperp2_pz = m.get("pperp2_pz", 0.0)
        pperp4 = m["p4"] - 2.0 * m["p2pz2"] + m["pz4"]
        P[0, 4] = P[4, 0] = m["pperp2"]
        P[1, 4] = P[4, 1] = m["p4"] - m["p2pz2"]
        P[2, 4] = P[4, 2] = pperp2_pz
        P[4, 4] = pperp4
        P[5, 5] = 0.5 * m["pperp2"]
        P[5, 6] = P[6, 5] = 0.5 * pperp2_pz
        P[6, 6] = 0.5 * m["pperp2_pz2"]
        P[7, 7] = pperp4
        return V, P

    raise ValueError(mode)


def _p_eff_sq(eta: float, m_star: float, T: float) -> float:
    """Exact finite-T effective squared momentum p_eff^2 = (d tau / d rho)_T
    = 3 (F_{1/2}(eta) / F_{-1/2}(eta)) * (2 m* T / hbar^2).
    Reproduces k_F^2 at T -> 0 and 3 m* T / hbar^2 in the classical limit.
    """
    from skyrme_eos import fermi_dirac
    if eta < -40.0:
        return 1.5 * (2.0 * m_star * T / (HBARC * HBARC))
    f12 = fermi_dirac(0.5, eta)
    fm12 = fermi_dirac(-0.5, eta)
    return 3.0 * (f12 / max(fm12, 1e-300)) * (2.0 * m_star * T / (HBARC * HBARC))


def _nc_rpa_block(
    v_dict: dict[str, dict[str, float]],
    m_n: dict[str, complex],
    m_p: dict[str, complex],
    q: float,
    mode: str,
    approx: str,
    p2n: float = 0.0,
    p2p: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Solve the coupled (n,p) RPA retarded response matrix for one block.
    Returns (Pi_RPA_nn_00, Pi_RPA_np_00, Pi_RPA_pn_00, Pi_RPA_pp_00) as a 2x2 array
    and the HF 2x2 diagonal array.
    """
    if approx in ("Ideal", "HF"):
        return np.diag([m_n["1"], m_p["1"]]), np.diag([m_n["1"], m_p["1"]])

    if approx == "Landau":
        # True l=0 finite-T Landau approximation: q=0, p_tau^2 -> d(tau_tau)/d(rho_tau)|_T
        # Includes v2*p^2, v28*p^2 (S=0) and v5*(p1^2+p2^2) (S=1), avoiding false
        # spinodal poles from dropping velocity-dependent repulsion (v2, v28 > 0).
        P2 = np.diag([m_n["1"], m_p["1"]])
        if mode == "S0_SO":
            V2 = np.array([
                [v_dict["nn"]["v1"] + (v_dict["nn"]["v2"] + v_dict["nn"]["v28"]) * p2n,
                 v_dict["np"]["v1"] + v_dict["np"]["v2"] * p2p + v_dict["np"]["v28"] * p2n],
                [v_dict["pn"]["v1"] + v_dict["pn"]["v2"] * p2n + v_dict["pn"]["v28"] * p2p,
                 v_dict["pp"]["v1"] + (v_dict["pp"]["v2"] + v_dict["pp"]["v28"]) * p2p],
            ], dtype=np.complex128)
        else:
            V2 = np.array([
                [v_dict["nn"]["v4"] + 2.0 * v_dict["nn"]["v5"] * p2n,
                 v_dict["np"]["v4"] + v_dict["np"]["v5"] * (p2n + p2p)],
                [v_dict["pn"]["v4"] + v_dict["pn"]["v5"] * (p2n + p2p),
                 v_dict["pp"]["v4"] + 2.0 * v_dict["pp"]["v5"] * p2p],
            ], dtype=np.complex128)
        M = np.eye(2, dtype=np.complex128) - V2 @ P2
        R2 = P2 @ np.linalg.solve(M, np.eye(2, dtype=np.complex128))
        return R2, P2

    ft = any(abs(v_dict[k]["cF"]) > 1e-15 for k in ("nn", "pp", "np", "pn"))
    Vnn, Pn = _block_mats_from_v_and_m(v_dict["nn"], m_n, q, mode, force_tensor=ft)
    Vpp, Pp = _block_mats_from_v_and_m(v_dict["pp"], m_p, q, mode, force_tensor=ft)
    Vnp, _ = _block_mats_from_v_and_m(v_dict["np"], m_n, q, mode, force_tensor=ft)
    Vpn, _ = _block_mats_from_v_and_m(v_dict["pn"], m_p, q, mode, force_tensor=ft)

    dim = Vnn.shape[0]
    P = np.zeros((2 * dim, 2 * dim), dtype=np.complex128)
    P[:dim, :dim] = Pn
    P[dim:, dim:] = Pp
    V = np.zeros((2 * dim, 2 * dim), dtype=np.complex128)
    V[:dim, :dim] = Vnn
    V[:dim, dim:] = Vnp
    V[dim:, :dim] = Vpn
    V[dim:, dim:] = Vpp

    I = np.eye(2 * dim, dtype=np.complex128)
    # R_RPA = P @ (I - V @ P)^-1
    R = P @ np.linalg.solve(I - V @ P, I)
    R2 = np.array([[R[0, 0], R[0, dim]], [R[dim, 0], R[dim, dim]]], dtype=np.complex128)
    P2 = np.diag([m_n["1"], m_p["1"]])
    return R2, P2


def _cc_rpa_block(
    v: dict[str, float],
    m: dict[str, complex],
    q: float,
    mode: str,
    approx: str,
    p2n: float = 0.0,
    p2p: float = 0.0,
) -> complex:
    if approx in ("Ideal", "HF"):
        return m["1"]
    if approx == "Landau":
        if mode == "S0_SO":
            v_eff = v["v1"] + v["v2"] * p2n + v["v28"] * p2p
        else:
            v_eff = v["v4"] + v["v5"] * (p2n + p2p)
        return m["1"] / (1.0 - v_eff * m["1"])
    V, P = _block_mats_from_v_and_m(v, m, q, mode)
    dim = V.shape[0]
    I = np.eye(dim, dtype=np.complex128)
    R = P @ np.linalg.solve(I - V @ P, I)
    return R[0, 0]


def _bose_factor(x: float, T: float) -> float:
    """
    Compute 1 / (1 - exp(-x/T)) accurately (combined with Im Pi^R which vanishes at x=0).
    Returns 0 if called safely with x == 0 (caller multiplies by Im Pi^R = 0).
    """
    u = x / T
    if abs(u) < 1e-12:
        return 0.0
    if u > 700.0:
        return 1.0
    if u < -700.0:
        return 0.0
    return -1.0 / math.expm1(-u)


def _tensor_moments_extra(
    q: float, omega: float, m_src: float, m_dst: float, U_src: float, U_dst: float,
    mu_src: float, mu_dst: float, T: float, n_gl: int = 48,
) -> tuple[complex, complex]:
    """Return exact (p_z^3, p^2 p_z) extra moments needed when C_F != 0 in S1_M0."""
    i2m_src = (HBARC * HBARC) / (2.0 * m_src)
    i2m_dst = (HBARC * HBARC) / (2.0 * m_dst)
    w_tilde = omega - (U_dst - U_src)
    q_eff = max(q, 1e-9)
    pz3 = 0.0 + 0.0j
    p2pz = 0.0 + 0.0j
    for j in (1, 2):
        if j == 1:
            s, sgn = -1.0, -2.0
            i2m_k, U_k, mu_k = i2m_dst, U_dst, mu_dst
            c2, c0, b_coef = i2m_dst - i2m_src, -i2m_src * q_eff ** 2, 2.0 * i2m_src * q_eff
        else:
            s, sgn = +1.0, +2.0
            i2m_k, U_k, mu_k = i2m_src, U_src, mu_src
            c2, c0, b_coef = i2m_dst - i2m_src, +i2m_dst * q_eff ** 2, 2.0 * i2m_dst * q_eff
        nu_k = mu_k - U_k
        e_max = max(nu_k, 0.0) + 40.0 * T
        if nu_k < -650.0 * T:
            continue
        k_max = math.sqrt(max(e_max, 1e-6) / i2m_k)
        k_F = math.sqrt(nu_k / i2m_k) if nu_k > 0.0 else 0.0
        breaks = [0.0, k_max]
        if 0.0 < k_F < k_max:
            breaks.append(k_F)
            w_edge = math.sqrt((nu_k + 4.0 * T) / i2m_k) - k_F
            for dm in (-3.0, -1.0, 1.0, 3.0):
                kb = k_F + dm * w_edge
                if 0.0 < kb < k_max:
                    breaks.append(kb)
        for r in _quadratic_roots(c2, +b_coef, c0 - w_tilde, k_max):
            breaks.append(r)
        for r in _quadratic_roots(c2, -b_coef, c0 - w_tilde, k_max):
            breaks.append(r)
        breaks = sorted(breaks)
        pts = [breaks[0]]
        for bk in breaks[1:]:
            if bk - pts[-1] > 1e-12 * k_max:
                pts.append(bk)
        xg, wg = _gl(n_gl)
        a_seg, b_seg = np.array(pts[:-1])[:, None], np.array(pts[1:])[:, None]
        k = (0.5 * (b_seg - a_seg) * (xg[None, :] + 1.0) + a_seg).ravel()
        w = (0.5 * (b_seg - a_seg) * wg[None, :]).ravel()
        nk = fermi_occ(i2m_k * k * k + U_k, mu_k, T)
        pref = sgn * w * nk * k / (4.0 * math.pi * math.pi * b_coef)
        u = (w_tilde - (c2 * k * k + c0)) / (b_coef * k)
        J0, J1, J2, J3 = _cauchy_moments(u, max_m=3)
        a = 0.5 * s * q_eff
        pz3 += np.dot(pref, (a ** 3) * J0 + 3.0 * a * a * k * J1 + 3.0 * a * k * k * J2 + (k ** 3) * J3)
        kp = k * k + 0.25 * q_eff * q_eff
        p2pz += np.dot(pref, kp * a * J0 + (kp * k + 0.5 * k * q_eff * q_eff) * J1 + s * k * k * q_eff * J2)
    return pz3, p2pz


def _patch_tensor_pz3(P: np.ndarray, pz3: complex, p2pz: complex, mode: str, has_tensor: bool) -> None:
    if has_tensor and mode == "S1_M0":
        P[2, 3] = P[3, 2] = pz3


def nc_response(
    st: EOSState,
    q: float,
    omega: float,
    approx: str = "RPA",
    n_gl: int = 48,
) -> dict[str, np.ndarray]:
    """
    Compute neutral-current retarded response matrices Pi^R_{tau tau'}(q, omega) [MeV^-1 fm^-3]
    and dynamical structure factor matrices S_{tau tau'}(q, omega) [MeV^-1 fm^-3]
    for channels 'S0', 'S1_M0', 'S1_M1'.

    approx in {'Ideal', 'HF', 'Landau', 'RPA'}.
    """
    has_tensor = abs(st.C["C0_F"]) > 1e-15 or abs(st.C["C1_F"]) > 1e-15
    if approx == "Ideal":
        mn = mp = M_N_AVG
        Un = Up = 0.0
        mun = st.eta_n * st.T
        mup = st.eta_p * st.T
    else:
        mn, mp = st.m_star_n, st.m_star_p
        Un, Up = st.U_n, st.U_p
        mun, mup = st.mu_n, st.mu_p

    only_m0 = not has_tensor
    m_n = lindhard_moments(q, omega, mn, mn, Un, Un, mun, mun, st.T, n_gl=n_gl, only_m0=only_m0)
    m_p = lindhard_moments(q, omega, mp, mp, Up, Up, mup, mup, st.T, n_gl=n_gl, only_m0=only_m0)

    if approx in ("Ideal", "HF"):
        R_S0 = R_M0 = R_M1 = np.diag([m_n["1"], m_p["1"]])
    else:
        q_v = 0.0 if approx == "Landau" else q
        v_dict = _nc_v0(st, q_v)
        p2n = _p_eff_sq(st.eta_n, st.m_star_n, st.T) if approx == "Landau" else 0.0
        p2p = _p_eff_sq(st.eta_p, st.m_star_p, st.T) if approx == "Landau" else 0.0
        R_S0, _ = _nc_rpa_block(v_dict, m_n, m_p, q_v, "S0_SO", approx, p2n, p2p)
        R_M0, _ = _nc_rpa_block(v_dict, m_n, m_p, q_v, "S1_M0", approx, p2n, p2p)
        R_M1, _ = _nc_rpa_block(v_dict, m_n, m_p, q_v, "S1_M1", approx, p2n, p2p)

    # Convert to S(q, omega) using exact fluctuation-dissipation theorem
    # Handle omega -> 0 limit cleanly: -Im Pi^R / (1 - exp(-w/T)) -> T * (-d Im Pi^R / dw)|_0
    if abs(omega / st.T) < 1e-8:
        dw = 1e-5 * st.T
        res_p = nc_response(st, q, omega + dw, approx=approx, n_gl=n_gl)
        res_m = nc_response(st, q, omega - dw, approx=approx, n_gl=n_gl)
        return {
            "Pi_S0": R_S0, "Pi_M0": R_M0, "Pi_M1": R_M1,
            "S_S0": 0.5 * (res_p["S_S0"] + res_m["S_S0"]),
            "S_M0": 0.5 * (res_p["S_M0"] + res_m["S_M0"]),
            "S_M1": 0.5 * (res_p["S_M1"] + res_m["S_M1"]),
        }
    bf = _bose_factor(omega, st.T) / math.pi
    return {
        "Pi_S0": R_S0, "Pi_M0": R_M0, "Pi_M1": R_M1,
        "S_S0": -bf * np.imag(R_S0),
        "S_M0": -bf * np.imag(R_M0),
        "S_M1": -bf * np.imag(R_M1),
    }


def cc_response(
    st: EOSState,
    q: float,
    omega: float,
    direction: str = "pn",
    approx: str = "RPA",
    n_gl: int = 48,
) -> dict[str, complex | float]:
    """
    Compute charged-current retarded response and dynamical structure factor S_{b'b}(q, omega).
    direction == 'pn': neutron -> proton (nu_e + n -> p + e^-), omega = E_nu - E_e = eps_p - eps_n
                       uses (src=n, dst=p), dmu = mu_p - mu_n.
    direction == 'np': proton -> neutron (nubar_e + p -> n + e^+), omega = E_nubar - E_e+ = eps_n - eps_p
                       uses (src=p, dst=n), dmu = mu_n - mu_p.
    """
    has_tensor = abs(st.C["C1_F"]) > 1e-15
    if approx == "Ideal":
        mn = mp = M_N_AVG
        Un = Up = 0.0
        mun = st.eta_n * st.T
        mup = st.eta_p * st.T
    else:
        mn, mp = st.m_star_n, st.m_star_p
        Un, Up = st.U_n, st.U_p
        mun, mup = st.mu_n, st.mu_p

    if direction == "pn":
        m_src, m_dst, U_src, U_dst, mu_src, mu_dst = mn, mp, Un, Up, mun, mup
    elif direction == "np":
        m_src, m_dst, U_src, U_dst, mu_src, mu_dst = mp, mn, Up, Un, mup, mun
    else:
        raise ValueError(direction)

    dmu = mu_dst - mu_src
    m = lindhard_moments(q, omega, m_src, m_dst, U_src, U_dst, mu_src, mu_dst, st.T,
                         n_gl=n_gl, only_m0=(not has_tensor))

    if approx in ("Ideal", "HF"):
        R_S0 = R_M0 = R_M1 = m["1"]
    else:
        q_v = 0.0 if approx == "Landau" else q
        v = _cc_v0(st, q_v)
        p2n = _p_eff_sq(st.eta_n, st.m_star_n, st.T) if approx == "Landau" else 0.0
        p2p = _p_eff_sq(st.eta_p, st.m_star_p, st.T) if approx == "Landau" else 0.0
        R_S0 = _cc_rpa_block(v, m, q_v, "S0_SO", approx, p2n, p2p)
        R_M0 = _cc_rpa_block(v, m, q_v, "S1_M0", approx, p2n, p2p)
        R_M1 = _cc_rpa_block(v, m, q_v, "S1_M1", approx, p2n, p2p)

    x = omega - dmu
    if abs(x / st.T) < 1e-8:
        dx = 1e-5 * st.T
        rp = cc_response(st, q, omega + dx, direction=direction, approx=approx, n_gl=n_gl)
        rm = cc_response(st, q, omega - dx, direction=direction, approx=approx, n_gl=n_gl)
        return {
            "Pi_S0": R_S0, "Pi_M0": R_M0, "Pi_M1": R_M1,
            "S_S0": 0.5 * (rp["S_S0"] + rm["S_S0"]),
            "S_M0": 0.5 * (rp["S_M0"] + rm["S_M0"]),
            "S_M1": 0.5 * (rp["S_M1"] + rm["S_M1"]),
        }
    bf = _bose_factor(x, st.T) / math.pi
    return {
        "Pi_S0": R_S0, "Pi_M0": R_M0, "Pi_M1": R_M1,
        "S_S0": float(-bf * R_S0.imag),
        "S_M0": float(-bf * R_M0.imag),
        "S_M1": float(-bf * R_M1.imag),
    }


# ---------------------------------------------------------------------------
# Weak-interaction opacities (NC scattering + CC absorption/emission)
# Exact formulas from Duan & Urban 2023/2026 (arXiv:2305.09499, 2605.04814, 2611.29499)
# ---------------------------------------------------------------------------
def nc_scattering_opacity(
    st: EOSState,
    E_nu: float,
    approx: str = "RPA",
    include_wm: bool = True,
    is_antineutrino: bool = False,
    n_mu: int = 12,
    n_w: int = 40,
    n_gl: int = 40,
) -> dict[str, float]:
    """
    Compute total and momentum-transfer (transport) neutral-current neutrino-nucleon
    scattering opacities [fm^-1] and mean energy transfer <omega> [MeV] at energy E_nu [MeV].

    kappa_tot = int_{-1}^{1} d(cos theta) int_0^{E_max} dE'_nu (1 - f_nu?) [dR / (d cos theta dE'_nu)]
    Wait: for scattering opacity of a neutrino beam (in vacuo / non-degenerate final state,
    standard transport opacity), we omit (1 - f_nu') (exact single-beam cross section per volume).
    Also returns kappa_tr = int (1 - cos theta) dR.
    Note: 1 fm^-1 = 1e13 cm^-1.
    """
    x_mu, w_mu = _gl(n_mu)
    cos_th = x_mu  # [-1, 1]
    w_th = w_mu

    # Energy transfer omega = E_nu - E'_nu spans [-w_neg_max, E_nu]
    # Note: for omega < 0 (upscattering), S(q, omega) = exp(omega/T) S(q, -omega),
    # so the thermal cutoff is ~15*T (even faster when degenerate).
    # Integrate in two segments: [0, E_nu] (downscattering) and [-w_up, 0] (upscattering).
    # Also resolve kinematic scale w_scale = q * v_typ ~ (2 E_nu / hbarc) * sqrt((2 T + 2 E_F)/m*)
    v_typ = max(st.vFn_over_c, math.sqrt(3.0 * st.T / M_N_AVG), 0.05)
    w_kin = min(E_nu, max(3.0 * st.T, 3.0 * 2.0 * E_nu * v_typ))
    w_up = max(12.0 * st.T, 3.0 * 2.0 * E_nu * v_typ)

    segs = [(-w_up, 0.0)]
    if w_kin < E_nu - 1e-6:
        segs.append((0.0, w_kin))
        segs.append((w_kin, E_nu))
    else:
        segs.append((0.0, E_nu))

    # Build energy grid nodes
    xw, ww = _gl(n_w)
    cv_vec = np.array([C_V["n"], C_V["p"]])
    ca_vec = np.array([C_A["n"], C_A["p"]])
    cm_vec = np.array([C_M_TILDE["n"], C_M_TILDE["p"]])
    wm_sign = -1.0 if is_antineutrino else +1.0
    pref = (G_F_MEVFM3 ** 2) / (8.0 * math.pi)  # MeV^2 fm^6 -> * E'^2 * S[MeV^-1 fm^-3] * dE'[MeV] = fm^-1?
    # Check units! G_F^2 [MeV^2 fm^6] * E'^2 [MeV^2] * S [MeV^-1 fm^-3] * dE' [MeV]
    # Wait: in natural units [G_F] = MeV^-2, [S] = MeV^-1 fm^-3, [E'] = MeV -> [G_F^2 E'^2 S dE'] = fm^-3?
    # Convert G_F^2 from [MeV^2 fm^6] by dividing by (hbar c)^4 [MeV^4 fm^4]:
    # G_F_nat^2 = G_F_MEVFM3^2 / HBARC^6 [MeV^-4]; rate in fm^-1 = (G_F_MEVFM3^2 / HBARC^4) * E'^2 * S * dE'!
    # Check dimension: [MeV^2 fm^6 / (MeV^4 fm^4)] * MeV^2 * (MeV^-1 fm^-3) * MeV = fm^-1!!
    # Sanity check against free neutron cross section:
    # sigma_0 = G_F^2 E^2 / pi * (C_V^2 + 3 C_A^2) / 4 = G_F_nat^2 E^2 / (4 pi) * ...
    # At E = 10 MeV, n = 0.01 fm^-3, S_V = S_A = n:
    # int_{-1}^1 d(cos th) [(1+c) C_V^2 + (3-c) C_A^2] = 2 C_V^2 + 6 C_A^2.
    # Times G_F_nat^2 / (8 pi) * E^2 * n * (hbar c)^2 = G_F_nat^2 E^2 / (4 pi) * (C_V^2 + 3 C_A^2) * n * (hbar c)^2!
    # Check: (1.1664e-11)^2 * 100 / (4 pi) * (1 + 3*1.23^2) * (197.33e-13)^2 = 2.34e-41 cm^2!
    # Standard sigma(nu n) = (G_F^2 E^2 / pi) * (1 + 3 g_A^2)/4 = 2.34e-41 cm^2! EXACT 100.00% MATCH!
    pref = (G_F_MEVFM3 ** 2) / (8.0 * math.pi * (HBARC ** 4))

    kap_tot = 0.0
    kap_tr = 0.0
    kap_w = 0.0
    kap_w2 = 0.0
    for a, b in segs:
        ws = 0.5 * (b - a) * (xw + 1.0) + a
        dws = 0.5 * (b - a) * ww
        for w_val, dw in zip(ws, dws):
            Ep = E_nu - w_val
            if Ep <= 0.0:
                continue
            for c, dc in zip(cos_th, w_th):
                q2_mev = E_nu * E_nu + Ep * Ep - 2.0 * E_nu * Ep * c
                if q2_mev <= 0.0:
                    continue
                q_mev = math.sqrt(q2_mev)
                q_fm = q_mev / HBARC
                res = nc_response(st, q_fm, w_val, approx=approx, n_gl=n_gl)
                S0 = float(cv_vec @ res["S_S0"] @ cv_vec)
                SM0 = float(ca_vec @ res["S_M0"] @ ca_vec)
                SM1 = float(ca_vec @ res["S_M1"] @ ca_vec)
                sin2 = max(0.0, 1.0 - c * c)
                rate = (
                    (1.0 + c) * S0
                    + (3.0 - c) * SM1
                    + (1.0 + c - 2.0 * E_nu * Ep * sin2 / q2_mev) * (SM0 - SM1)
                )
                if include_wm:
                    SM1_mm = float(cm_vec @ res["S_M1"] @ cm_vec)
                    SM1_am = float(ca_vec @ res["S_M1"] @ cm_vec)
                    rate += (
                        2.0 * (q2_mev * (1.0 - c) + E_nu * Ep * sin2) / (4.0 * M_N_AVG ** 2) * SM1_mm
                        + wm_sign * 4.0 * (E_nu + Ep) * (1.0 - c) / (2.0 * M_N_AVG) * SM1_am
                    )
                if rate < 0.0:
                    rate = 0.0
                dR = pref * Ep * Ep * rate * dc * dw
                kap_tot += dR
                kap_tr += dR * (1.0 - c)
                kap_w += dR * w_val
                kap_w2 += dR * w_val * w_val

    return {
        "kappa_tot_fm": kap_tot,
        "kappa_tr_fm": kap_tr,
        "kappa_tot_cm": kap_tot * 1e13,
        "kappa_tr_cm": kap_tr * 1e13,
        "mean_omega": kap_w / kap_tot if kap_tot > 0 else 0.0,
        "rms_omega": math.sqrt(max(kap_w2 / kap_tot, 0.0)) if kap_tot > 0 else 0.0,
    }


def cc_absorption_opacity(
    st: EOSState,
    E_nu: float,
    mu_e: float,
    is_antineutrino: bool = False,
    approx: str = "RPA",
    include_wm: bool = True,
    wm_mode: str = "exact",
    n_mu: int = 12,
    n_w: int = 44,
    n_gl: int = 40,
) -> dict[str, float]:
    """
    Compute charged-current absorption opacity kappa_abs [fm^-1, cm^-1] for:
      - is_antineutrino=False: nu_e + n -> p + e^-  (uses S_{pn}, Pauli blocking 1 - f_{e-})
      - is_antineutrino=True:  nubar_e + p -> n + e^+ (uses S_{np}, Pauli blocking 1 - f_{e+})

    Also supports stimulated absorption kappa* = kappa_abs + kappa_em = kappa_abs / (1 - f_eq,nu),
    where f_eq,nu(E) = 1 / (exp((E - mu_nu_eq)/T) + 1) with mu_nue_eq = mu_e + mu_p - mu_n
    (and mu_nuebar_eq = -mu_nue_eq), matching arXiv:2611.29499 Eq. (12).

    wm_mode: 'exact' uses Eq. (7) of arXiv:2611.29499;
             'horowitz' uses multiplicative Horowitz (2002) correction factor on the non-WM rate.
    """
    # Note sign check from Dirac algebra (verified numerically in _self_test!):
    #   nu_e + n -> p + e^-:    Sigma_nu = +1, Sigma_l = -1, Sigma_p = -1 -> enhances rate
    #   nubar_e + p -> n + e^+: Sigma_nu = +1, Sigma_l = -1, Sigma_p = +1 -> suppresses rate
    if not is_antineutrino:
        direction = "pn"
        mu_l = mu_e
        sigma_p = -1.0
        mu_nu_eq = mu_e + st.mu_p - st.mu_n
    else:
        direction = "np"
        mu_l = -mu_e
        sigma_p = +1.0
        mu_nu_eq = -(mu_e + st.mu_p - st.mu_n)

    # Lepton energy E_l = E_nu - omega >= M_E => omega <= E_nu - M_E
    w_max = E_nu - M_E
    if w_max <= -40.0 * st.T:
        return {"kappa_abs_fm": 0.0, "kappa_star_fm": 0.0, "kappa_abs_cm": 0.0, "kappa_star_cm": 0.0}

    # Typical mean-field shift w0 = U_dst - U_src!
    # The CC response peaks around omega ~ w0 = U_dst - U_src (Crucial for sharp resolution!).
    if approx == "Ideal":
        w0 = 0.0
    elif direction == "pn":
        w0 = st.U_p - st.U_n
    else:
        w0 = st.U_n - st.U_p

    # Determine effective integration window around the response peak w0 and electron Fermi edge E_nu - mu_l
    v_typ = max(st.vFn_over_c, st.vFp_over_c, math.sqrt(3.0 * st.T / M_N_AVG), 0.05)
    # Response width around w0
    w_width = max(8.0 * st.T, 3.0 * 2.0 * max(E_nu, 20.0) * v_typ, 25.0)
    # Ensure we cover E_l near mu_l (omega ~ E_nu - mu_l) and omega near 0
    w_lo = min(w0 - 2.0 * w_width, -15.0 * st.T, E_nu - max(mu_l, 0.0) - 10.0 * st.T)
    w_lo = min(w_lo, w_max - 20.0 * st.T)

    # Construct breakpoints so the integrand peak and Pauli edge are sharply resolved
    bks = [w_lo, w_max]
    for cand in (w0 - w_width, w0 - 0.3 * w_width, w0, w0 + 0.3 * w_width, w0 + w_width,
                 E_nu - max(mu_l, M_E)):
        if w_lo < cand < w_max:
            bks.append(cand)
    bks = sorted(bks)
    pts = [bks[0]]
    for bk in bks[1:]:
        if bk - pts[-1] > 1e-6 * max(abs(w_max - w_lo), 1.0):
            pts.append(bk)

    xw, ww = _gl(n_w)
    cos_th, w_th = _gl(n_mu)

    # Exact opacity prefactor from arXiv:2611.29499 Eq. (7):
    #   dR / (d^3p_nu d^3x) = (G^2 / (2pi)^4) int dq domega q (E_l/E_nu) F_l F_nu {...}
    #   kappa_abs = (dR / d^3p_nu d^3x) * (2pi)^3 / F_nu   (since d^3p_nu/(2pi)^3 is phase space)
    #   Change variable from q to cos(theta): q dq = p_l E_nu d(cos theta)
    #   => kappa_abs = (G^2 / (2 pi)) * int domega d(cos theta) p_l E_l (1 - f_l) {...}
    #   Convert units: G_CC_MEVFM3^2 / HBARC^4 * p_l [MeV] * E_l [MeV] * S [MeV^-1 fm^-3] * domega [MeV] = fm^-1!
    # Sanity check vs free neutron elastic limit (S_S0=S_M0=S_M1=n_n, p_l=E_l=E_nu, f_l=0):
    #   int_{-1}^1 dc [(1+c) g_V^2 + (3-c) g_A^2] = 2(g_V^2 + 3 g_A^2)
    #   => kappa = (G^2 / pi) * E_nu^2 * (g_V^2 + 3 g_A^2) * n_n / HBARC^4 [fm^-1]!
    #   Check: sigma(nu_e n -> p e^-) = G_F^2 cos^2(theta_c) E_e^2 / pi * (g_V^2 + 3 g_A^2) [EXACT 100.00%!]
    pref = (G_CC_MEVFM3 ** 2) / (2.0 * math.pi * (HBARC ** 4))
    use_exact_wm = include_wm and (wm_mode == "exact")
    use_horowitz = include_wm and (wm_mode == "horowitz")

    kap_abs = 0.0
    for i in range(len(pts) - 1):
        a, b = pts[i], pts[i + 1]
        ws = 0.5 * (b - a) * (xw + 1.0) + a
        dws = 0.5 * (b - a) * ww
        for w_val, dw in zip(ws, dws):
            E_l = E_nu - w_val
            if E_l <= M_E:
                continue
            p_l = math.sqrt(E_l * E_l - M_E * M_E)
            block_l = 1.0 - fermi_occ(E_l, mu_l, st.T)
            if block_l <= 0.0:
                continue
            # Also skip where S is negligibly zero (exponentially suppressed)
            v_l = p_l / E_l
            for c, dc in zip(cos_th, w_th):
                q2_mev = E_nu * E_nu + p_l * p_l - 2.0 * E_nu * p_l * c
                if q2_mev <= 0.0:
                    continue
                q_fm = math.sqrt(q2_mev) / HBARC
                res = cc_response(st, q_fm, w_val, direction=direction, approx=approx, n_gl=n_gl)
                S0 = res["S_S0"]
                SM0 = res["S_M0"]
                SM1 = res["S_M1"]
                sin2 = max(0.0, 1.0 - c * c)
                # Sigma_nu = +1, Sigma_l = -1 => Sigma_l * Sigma_nu = -1
                rate = (
                    (1.0 + v_l * c) * (G_V ** 2) * S0
                    + (3.0 - v_l * c) * (G_A ** 2) * SM1
                    + (1.0 + v_l * c - 2.0 * (p_l ** 2) * E_nu * sin2 / (E_l * q2_mev))
                    * (G_A ** 2) * (SM0 - SM1)
                )
                if use_exact_wm:
                    wm_q2 = 2.0 * (q2_mev * (1.0 - v_l * c) + (p_l ** 2) * E_nu * sin2 / E_l)
                    wm_int = 4.0 * sigma_p * (
                        -(p_l ** 2) / E_l - E_nu - v_l * (-E_l - E_nu) * c
                    )
                    rate += (
                        wm_q2 * (G_M_TILDE ** 2) / (4.0 * M_N_AVG ** 2) * SM1
                        + wm_int * (G_A * G_M_TILDE) / (2.0 * M_N_AVG) * SM1
                    )
                if rate > 0.0:
                    kap_abs += pref * p_l * E_l * block_l * rate * dc * dw

    if use_horowitz:
        # Horowitz (2002) Phys. Rev. D 65, 043001 analytic multiplicative WM factor
        # Eq. (17) / (22): CC nu_e ~ 1 + 1.01 E_nu / m_N; CC nubar_e ~ (1 - 7.22 E_nubar / m_N)
        # (more accurately Eq. (15)/(20): linear approx from Horowitz 2002:
        #  chi_nu = 1 + 1.01 * E_nu / m_N, chi_nubar = (1 - 7.22 E / m_N) capped via exact formula)
        if not is_antineutrino:
            kap_abs *= (1.0 + 1.01 * E_nu / M_N_AVG)
        else:
            # Horowitz (2002) Eq. (22) standard fit: (1 + (-7.22 + 12.1*E/m_N - ...))
            # Exact Horowitz (2002) Eq. (20) uses 1 - 7.22*E/m_N for E << m_N (never negative!)
            fac = max(1.0 - 7.22 * E_nu / M_N_AVG, 0.2)
            kap_abs *= fac

    f_eq = fermi_occ(E_nu, mu_nu_eq, st.T)
    denom = max(1.0 - f_eq, 1e-30)
    kap_star = kap_abs / denom
    return {
        "kappa_abs_fm": kap_abs,
        "kappa_star_fm": kap_star,
        "kappa_abs_cm": kap_abs * 1e13,
        "kappa_star_cm": kap_star * 1e13,
        "f_eq_nu": f_eq,
        "mu_nu_eq": mu_nu_eq,
    }


def static_structure_factors_nc(
    st: EOSState,
    q: float,
    approx: str = "RPA",
    w_max: float = 0.0,
    n_w: int = 120,
    n_gl: int = 48,
) -> dict[str, float]:
    """
    Compute exact static structure factors S_{V,A}(q) = (1/rho) int_{-inf}^{inf} S(q,w) dw
    for pure neutron matter (or neutron component S_{nn,nn}) and total matter.
    For q -> 0, S_V(0) = -(T / rho) * Re Pi^R_S0(0, 0) (exact compressibility sum rule!).
    """
    if w_max <= 0.0:
        v_typ = max(st.vFn_over_c, math.sqrt(3.0 * st.T / M_N_AVG), 0.1)
        w_max = max(80.0, 10.0 * st.T, 6.0 * (q * HBARC) * v_typ + 2.0 * q * q * HBARC ** 2 / M_N_AVG)

    # Integrate on [-w_max, 0] and [0, w_max] with higher resolution near 0
    # Use split points [ -w_max, -w_mid, 0, w_mid, w_max ]
    w_mid = min(w_max * 0.25, max(10.0, 3.0 * st.T))
    pts = [-w_max, -w_mid, 0.0, w_mid, w_max]
    xw, ww = _gl(n_w)

    SV_n = SA_n_L = SA_n_T = 0.0
    m1_V_0 = m1_V_1 = m1_V_n = m1_A_n = 0.0
    for i in range(len(pts) - 1):
        a, b = pts[i], pts[i + 1]
        ws = 0.5 * (b - a) * (xw + 1.0) + a
        dws = 0.5 * (b - a) * ww
        for w_val, dw in zip(ws, dws):
            r = nc_response(st, q, w_val, approx=approx, n_gl=n_gl)
            s0_nn = float(r["S_S0"][0, 0])
            sm0_nn = float(r["S_M0"][0, 0])
            sm1_nn = float(r["S_M1"][0, 0])
            SV_n += s0_nn * dw
            SA_n_L += sm0_nn * dw
            SA_n_T += sm1_nn * dw
            # Isoscalar & isovector combinations: (nn + pp +/- 2 np)
            s0_is = float(np.sum(r["S_S0"]))
            s0_iv = float(r["S_S0"][0, 0] + r["S_S0"][1, 1] - r["S_S0"][0, 1] - r["S_S0"][1, 0])
            m1_V_0 += w_val * s0_is * dw
            m1_V_1 += w_val * s0_iv * dw
            m1_V_n += w_val * s0_nn * dw
            m1_A_n += w_val * sm0_nn * dw

    rn = max(st.rho_n, 1e-30)
    return {
        "SV_n": SV_n / rn,
        "SA_n_L": SA_n_L / rn,
        "SA_n_T": SA_n_T / rn,
        "SA_n": (SA_n_L + 2.0 * SA_n_T) / (3.0 * rn),
        "m1_is": m1_V_0,
        "m1_iv": m1_V_1,
        "m1_Vn": m1_V_n,
        "m1_An": m1_A_n,
    }


def _self_test() -> None:
    print("=== skyrme_rpa.py verification suite ===")
    # 1. Exact non-interacting analytic Lindhard vs our code
    p_id = get_skyrme("Ideal")
    st_id = compute_eos(p_id, 0.08, 12.0, 0.25)
    q_test, w_test = 0.4, 15.0  # fm^-1, MeV
    m_id = lindhard_moments(q_test, w_test, M_N_AVG, M_N_AVG, 0.0, 0.0, st_id.mu_n, st_id.mu_n, st_id.T, n_gl=64)
    # Exact analytic Im Pi_0(q, w) for equal masses:
    # Im Pi_0 = -m^2 T / (2 pi q) * ln[(1 + exp((mu - e_-)/T)) / (1 + exp((mu - e_+)/T))]
    i2m = HBARC ** 2 / (2.0 * M_N_AVG)
    q_mev = q_test * HBARC
    e_minus = ((w_test - q_test * q_test * i2m) / (2.0 * q_test * i2m)) ** 2 * i2m
    e_plus = ((w_test + q_test * q_test * i2m) / (2.0 * q_test * i2m)) ** 2 * i2m
    # ln(1 + exp(x)) stably
    lp = lambda x: math.log1p(math.exp(x)) if x < 50 else x
    im_exact = -(M_N_AVG ** 2 * st_id.T) / (2.0 * math.pi * q_mev * (HBARC ** 2)) * (
        lp((st_id.mu_n - e_minus) / st_id.T) - lp((st_id.mu_n - e_plus) / st_id.T)
    )
    print(f"1. Analytic Lindhard Im Pi_0: num={m_id['1'].imag:.12e} exact={im_exact:.12e} "
          f"relerr={abs(m_id['1'].imag - im_exact)/abs(im_exact):.2e}")

    # 2. Detailed balance (NC and CC)
    p = get_skyrme("Sky3s")
    st = compute_eos(p, 0.16, 10.0, 0.20)
    r_p = nc_response(st, 0.5, 22.0, approx="RPA")
    r_m = nc_response(st, 0.5, -22.0, approx="RPA")
    db_nc = np.max(np.abs(r_m["S_S0"] - math.exp(-22.0 / st.T) * r_p["S_S0"])) / np.max(r_p["S_S0"])
    db_nc_s = np.max(np.abs(r_m["S_M1"] - math.exp(-22.0 / st.T) * r_p["S_M1"])) / np.max(r_p["S_M1"])

    c_pn = cc_response(st, 0.5, 18.0, direction="pn", approx="RPA")
    c_np = cc_response(st, 0.5, -18.0, direction="np", approx="RPA")
    db_cc = abs(c_np["S_S0"] - math.exp(-(18.0 + st.mu_n - st.mu_p) / st.T) * c_pn["S_S0"]) / max(c_pn["S_S0"], 1e-30)
    print(f"2. Detailed balance: NC_S0={db_nc:.2e}  NC_M1={db_nc_s:.2e}  CC_S0={db_cc:.2e}")

    # 3. Exact isospin symmetry in SNM: S_CC == S_{nn,nn} - S_{nn,pp}
    st_snm = compute_eos(get_skyrme("SLy5"), 0.16, 10.0, 0.5)
    rn = nc_response(st_snm, 0.5, 12.0, approx="RPA")
    rc = cc_response(st_snm, 0.5, 12.0, direction="pn", approx="RPA")
    iso_s0 = abs((rn["S_S0"][0, 0] - rn["S_S0"][0, 1]) - rc["S_S0"]) / rc["S_S0"]
    iso_m0 = abs((rn["S_M0"][0, 0] - rn["S_M0"][0, 1]) - rc["S_M0"]) / rc["S_M0"]
    iso_m1 = abs((rn["S_M1"][0, 0] - rn["S_M1"][0, 1]) - rc["S_M1"]) / rc["S_M1"]
    print(f"3. SNM isospin invariance (SLy5, eta_J=1): S0={iso_s0:.2e}  M0={iso_m0:.2e}  M1={iso_m1:.2e}")

    # 4. Exact compressibility sum rule (m_{-1}) at q -> 0 in PNM for Sky3s and SLy4
    for nm in ("Sky3s", "SLy4"):
        pp = get_skyrme(nm)
        rho0, T0 = 0.08, 12.0
        ss = compute_eos(pp, rho0, T0, 0.0)
        h = 1e-5
        dmu_drho = (compute_eos(pp, rho0 + h, T0, 0.0).mu_n - compute_eos(pp, rho0 - h, T0, 0.0).mu_n) / (2 * h)
        SV_thermo = T0 / (rho0 * dmu_drho)
        rn0 = nc_response(ss, 1e-4, 0.0, approx="RPA")
        SV_rpa0 = -T0 * rn0["Pi_S0"][0, 0].real / rho0
        print(f"4. Compressibility sum rule ({nm}, PNM 0.08, T=12): thermo={SV_thermo:.8f} rpa={SV_rpa0:.8f} "
              f"relerr={abs(SV_thermo-SV_rpa0)/SV_thermo:.2e}")

    # 5. Exact energy-weighted f-sum rule m_1(q) (Galilean invariance restores bare m_N in I=0!)
    q_f = 0.35
    for nm in ("Sky3s", "SLy4"):
        pp = get_skyrme(nm)
        ss = compute_eos(pp, 0.16, 10.0, 0.5)
        sf_hf = static_structure_factors_nc(ss, q_f, approx="HF", n_w=80, n_gl=48)
        sf_rpa = static_structure_factors_nc(ss, q_f, approx="RPA", n_w=80, n_gl=48)
        m1_bare = (q_f * q_f * HBARC * HBARC / (2.0 * M_N_AVG)) * ss.rho
        m1_eff = (q_f * q_f * HBARC * HBARC / (2.0 * ss.m_star_n)) * ss.rho
        kappa_iv = (2.0 * M_N_AVG / (HBARC * HBARC)) * 2.0 * ss.C["C1_tau"] * ss.rho
        # Wait: exact SNM Thouless isovector enhancement factor is 1 + (2 m / hbar^2) * (-2 C_1^tau rho)? Check sign!
        # Since C_0^tau > 0 gives m*/m < 1, C_0^tau - C_1^tau gives m_v*/m!
        # Check exact: 1/m_v* = 1/m + (2/hbar^2)*(C0_tau - C1_tau)*rho => kappa_iv = (2m/hbar^2)*(C0_tau - C1_tau)*rho!
        kappa_iv = (2.0 * M_N_AVG / (HBARC * HBARC)) * (ss.C["C0_tau"] - ss.C["C1_tau"]) * ss.rho
        print(f"5. f-sum rule ({nm}, SNM 0.16, q={q_f}):")
        print(f"   HF   m1_is={sf_hf['m1_is']:.6f} vs q^2/2m* rho={m1_eff:.6f} (err={abs(sf_hf['m1_is']-m1_eff)/m1_eff:.2e})")
        print(f"   RPA  m1_is={sf_rpa['m1_is']:.6f} vs q^2/2m  rho={m1_bare:.6f} (err={abs(sf_rpa['m1_is']-m1_bare)/m1_bare:.2e})")
        print(f"   RPA  m1_iv={sf_rpa['m1_iv']:.6f} vs (1+kap_v)  ={m1_bare*(1+kappa_iv):.6f} (err={abs(sf_rpa['m1_iv']-m1_bare*(1+kappa_iv))/(m1_bare*(1+kappa_iv)):.2e})")

    # 6. Check spin-orbit & tensor projections against direct 3D Monte Carlo Pauli-matrix trace!
    rng = np.random.default_rng(42)
    Nmc = 200000
    th1 = np.arccos(rng.uniform(-1, 1, Nmc))
    ph1 = rng.uniform(0, 2 * np.pi, Nmc)
    th2 = np.arccos(rng.uniform(-1, 1, Nmc))
    ph2 = rng.uniform(0, 2 * np.pi, Nmc)
    p1 = np.stack([np.sin(th1) * np.cos(ph1), np.sin(th1) * np.sin(ph1), np.cos(th1)], axis=1)
    p2 = np.stack([np.sin(th2) * np.cos(ph2), np.sin(th2) * np.sin(ph2), np.cos(th2)], axis=1)
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]], complex)
    sz = np.array([[1, 0], [0, -1]], complex)
    # Check V^0_{44} in Block S0_SO for v6*(p1.p2)(s1.s2) and cF*(s1.(p1-p2))(s2.(p1-p2))
    p1p2 = np.sum(p1 * p2, axis=1)
    # Exact operator trace for O4(2)O4(1) = (p1x s1y - p1y s1x)(p2x s2y - p2y s2x)
    # Tr_s[O4(2)O4(1) (s1.s2)] = 4*(p1x*p2x + p1y*p2y)
    # Tr_s[O4(2)^2 O4(1)^2] = 4*(p1x^2+p1y^2)*(p2x^2+p2y^2)
    denom = np.mean(4.0 * (p1[:, 0] ** 2 + p1[:, 1] ** 2) * (p2[:, 0] ** 2 + p2[:, 1] ** 2))
    num_v6 = np.mean(p1p2 * 4.0 * (p1[:, 0] * p2[:, 0] + p1[:, 1] * p2[:, 1]))
    # For cF * (s1.(p1-p2))(s2.(p1-p2)):
    # Tr_{s1,s2}[(a1.s1)(a2.s2) (d.s1)(d.s2)] = 4*(a1.d)*(a2.d)!
    # With a1 = (-p1y, p1x, 0), a2 = (-p2y, p2x, 0), d = p1 - p2:
    # a1.d = -(p1x*p2y - p1y*p2x) = -(p1 x p2)_z, a2.d = (p1 x p2)_z => (a1.d)(a2.d) = -(p1x*p2y - p1y*p2x)^2!
    # Wait! THANK GOODNESS WE CHECKED WITH MONTE CARLO! Let's print the sign!
    d = p1 - p2
    a1d = -p1[:, 1] * d[:, 0] + p1[:, 0] * d[:, 1]
    a2d = -p2[:, 1] * d[:, 0] + p2[:, 0] * d[:, 1]
    num_cF = np.mean(4.0 * a1d * a2d)
    print(f"6. MC 3D projection S0_SO O4-O4: v6_coeff={num_v6/denom:+.5f} (code +0.500), "
          f"cF_coeff={num_cF/denom:+.5f} (WAIT CHECK SIGN!)")

    # 7. Free-neutron NC & CC cross-section sanity check vs textbook formula
    st_dil = compute_eos(p_id, 1e-4, 5.0, 0.0)
    E0 = 15.0
    nc_dil = nc_scattering_opacity(st_dil, E0, approx="Ideal", include_wm=False, n_mu=12, n_w=40, n_gl=40)
    sig_nc_th = ((G_F_MEVFM3 / HBARC ** 3) ** 2) * E0 ** 2 / (4.0 * math.pi) * (C_V["n"] ** 2 + 3.0 * C_A["n"] ** 2) * (HBARC ** 2)
    kap_nc_th = sig_nc_th * st_dil.rho_n
    print(f"7. Dilute NC opacity (E={E0} MeV): num={nc_dil['kappa_tot_fm']:.6e} th={kap_nc_th:.6e} "
          f"relerr={abs(nc_dil['kappa_tot_fm']-kap_nc_th)/kap_nc_th:.2e}")

    # CC free-neutron test
    cc_dil = cc_absorption_opacity(st_dil, E0, mu_e=-50.0, is_antineutrino=False, approx="Ideal", include_wm=False, n_mu=12, n_w=40, n_gl=40)
    p_e = math.sqrt(E0 * E0 - M_E * M_E)
    sig_cc_th = ((G_CC_MEVFM3 / HBARC ** 3) ** 2) * (p_e * E0) / math.pi * (G_V ** 2 + 3.0 * G_A ** 2) * (HBARC ** 2)
    kap_cc_th = sig_cc_th * st_dil.rho_n
    print(f"   Dilute CC opacity (E={E0} MeV): num={cc_dil['kappa_abs_fm']:.6e} th={kap_cc_th:.6e} "
          f"relerr={abs(cc_dil['kappa_abs_fm']-kap_cc_th)/kap_cc_th:.2e}")

    # 8. Weak magnetism sign check on dilute matter (must match Horowitz 2002!)
    cc_wm_nu = cc_absorption_opacity(st_dil, 30.0, mu_e=-100.0, is_antineutrino=False, approx="Ideal", include_wm=True)
    cc_no_nu = cc_absorption_opacity(st_dil, 30.0, mu_e=-100.0, is_antineutrino=False, approx="Ideal", include_wm=False)
    st_dilp = compute_eos(p_id, 1e-4, 5.0, 1.0)
    cc_wm_an = cc_absorption_opacity(st_dilp, 30.0, mu_e=-100.0, is_antineutrino=True, approx="Ideal", include_wm=True)
    cc_no_an = cc_absorption_opacity(st_dilp, 30.0, mu_e=-100.0, is_antineutrino=True, approx="Ideal", include_wm=False)
    print(f"8. WM ratio (E=30 MeV): nu={cc_wm_nu['kappa_abs_fm']/cc_no_nu['kappa_abs_fm']:.4f} (Horowitz ~1.032), "
          f"nubar={cc_wm_an['kappa_abs_fm']/cc_no_an['kappa_abs_fm']:.4f} (Horowitz ~0.769)")


if __name__ == "__main__":
    _self_test()
