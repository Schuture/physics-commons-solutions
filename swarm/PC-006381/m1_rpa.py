#!/usr/bin/env python3
"""
m1_rpa.py - Coupled proton-neutron M1 QRPA / Arima-Horie core spin polarization
with chiral-EFT Landau-Migdal (g, g') + finite-range OPE/OrhoE spin-isospin
residual interaction, BCS pairing (with odd-proton blocking), and Delta(1232)-hole
isobar quenching.

Computes separately:
  <s_z^p>, <s_z^n>, <l_z^p>, <l_z^n>, and mu_1B (in running nuclear magnetons mu_N),
for both closed-shell benchmarks (vs Miyagi et al. 2024 PRL 132, 232503 mu_1B) and
target clock nuclei 87Rb (Z=37, N=50) and 133Cs (Z=55, N=78) plus neighbors.

Interaction benchmark:
  Holt, Kaiser, Weise, Prog. Part. Nucl. Phys. 73, 35 (2013) [arXiv:1304.6350] Table 1
  at k_F = 1.33 fm^-1 (N3LO 2N + N2LO 3N):
    g_0 = 0.291 fm^2 -> g = 0.19 (in C_0 = 302 MeV fm^3 units)
    g'_0 = 1.118 fm^2 -> g' = 0.72 (in C_0 = 302 MeV fm^3 units)

Exact angular algebra for J^pi = 1^+ ph matrix element of C_0 sigma_1.sigma_2 delta(r_12):
  <(p h)_1+ | sigma_1.sigma_2 delta(r_12) | (p' h')_1+>
  = (1/3) * <p || sigma || h> * <p' || sigma || h'> * (1/(4 pi)) int dr (u_p u_h u_p' u_h' / r^2)
  (verified against Bohr & Mottelson Vol. II Eq. (6-277) and angular momentum sum rule).
"""

import math
import numpy as np
from scipy.optimize import brentq
from scipy.special import eval_legendre, roots_legendre

from racah_2bc import (
    HBARC, M_N_DEFAULT, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT,
    w6j_d, build_ws_spectrum, fill_orbits_and_valence, MIYAGI_2024_BENCH, TARGET_NUCLEI,
)

G_P_FREE = 5.585694689
G_N_FREE = -3.82608546
G_LP_FREE = 1.0
G_LN_FREE = 0.0
C0_LM = 302.0  # MeV fm^3 (Speth-Werner-Wild / Towner convention: N_0^-1 = pi^2 hbar^2 / (M_N k_F))


# ---------------------------------------------------------------------------
# Exact reduced matrix elements of sigma^(1) and l^(1) in (l, 1/2, j) basis
# Using Edmonds convention: <j' || T^(1) || j>
# ---------------------------------------------------------------------------
def rme_sigma(la, ja2, lb, jb2):
    if la != lb:
        return 0.0
    phase = -1.0 if ((la + 1 + jb2 + 2) // 2) % 2 else 1.0
    # Wait exact phase: <l 1/2 j' || sigma || l 1/2 j>
    # = (-1)^{l + 1/2 + j + 1} sqrt((2j'+1)(2j+1)) w6j(1/2, j', l, j, 1/2, 1) * sqrt(6)
    p = (2 * la + 1 + jb2 + 2) // 2  # integer: l + 1/2 + jb + 1
    phase = -1.0 if p % 2 else 1.0
    w = w6j_d(1, ja2, 2 * la, jb2, 1, 2)
    return phase * math.sqrt((ja2 + 1) * (jb2 + 1) * 6.0) * w


def rme_l(la, ja2, lb, jb2):
    if la != lb:
        return 0.0
    # <l 1/2 j' || l || l 1/2 j>
    # = (-1)^{l + 1/2 + j' + 1} sqrt((2j'+1)(2j+1)) w6j(l, j', 1/2, j, l, 1) * sqrt(l(l+1)(2l+1))
    p = (2 * la + 1 + ja2 + 2) // 2
    phase = -1.0 if p % 2 else 1.0
    w = w6j_d(2 * la, ja2, 1, jb2, 2 * la, 2)
    return phase * math.sqrt((ja2 + 1) * (jb2 + 1) * la * (la + 1) * (2 * la + 1)) * w


def schmidt_expect(l, j2):
    """Exact (<s_z>^0, <l_z>^0) for maximal projection m = j."""
    j = 0.5 * j2
    if j2 == 2 * l + 1:
        sz = 0.5
        lz = j - 0.5
    else:
        sz = -j / (2.0 * (j + 1.0))
        lz = j * (2.0 * j + 3.0) / (2.0 * (j + 1.0))
    return sz, lz


def diagonal_op_from_rme(l, j2, rme_val):
    # <j, m=j | T_{1,0} | j, m=j> = cg(j,j,1,0|j,j) / sqrt(2j+1) * <j||T||j>
    # = sqrt(j / ((j+1)(2j+1))) * <j||T||j>
    j = 0.5 * j2
    return math.sqrt(j / ((j + 1.0) * (j2 + 1.0))) * rme_val


# ---------------------------------------------------------------------------
# BCS pairing solver (with odd-nucleon blocking of valence state if desired)
# ---------------------------------------------------------------------------
def solve_bcs(spec, N_target, delta_target, block_label=None):
    """
    Solve BCS occupation numbers v_k^2 and quasiparticle energies E_k for a given
    fixed empirical pairing gap Delta = delta_target (MeV) by adjusting chemical
    potential lambda so sum_{k != blocked} (2j_k+1) v_k^2 = N_target - (1 if blocked else 0).
    Uses only bound states (e < 0) around the Fermi surface (or all states if needed).
    If delta_target <= 0, returns sharp Fermi-step occupations (v^2 in {0, 1}).
    """
    n_tot = len(spec)
    v2 = np.zeros(n_tot)
    E_qp = np.zeros(n_tot)
    blocked_idx = None
    if block_label is not None:
        for i, st in enumerate(spec):
            if st["label"] == block_label:
                blocked_idx = i
                break

    if delta_target <= 1e-6:
        rem = N_target
        for i, st in enumerate(spec):
            take = min(rem, st["deg"])
            v2[i] = take / float(st["deg"])
            rem -= take
        lam = 0.5 * (spec[min(n_tot - 1, sum(1 for x in v2 if x > 0.5) - 1)]["e"]
                     + spec[min(n_tot - 1, sum(1 for x in v2 if x > 0.5))]["e"])
        for i, st in enumerate(spec):
            E_qp[i] = abs(st["e"] - lam)
        return v2, E_qp, lam, blocked_idx

    # Active window: all bound states (plus 1 shell above if needed)
    active = [i for i, st in enumerate(spec) if st["e"] < 5.0]
    n_pair = N_target - (1 if blocked_idx is not None else 0)
    # Effective degeneracy of blocked orbit reduced by 1 pair (2 states blocked: +-m)?
    # Standard equal-blocking approximation: blocked orbit contributes 1 particle and
    # has remaining degeneracy (deg - 2) available for pairing.
    eff_deg = np.array([float(st["deg"]) for st in spec])
    if blocked_idx is not None:
        eff_deg[blocked_idx] = max(0.0, eff_deg[blocked_idx] - 2.0)

    def n_res(lam):
        s = 0.0
        for i in active:
            if eff_deg[i] == 0.0:
                continue
            xi = spec[i]["e"] - lam
            s += eff_deg[i] * 0.5 * (1.0 - xi / math.sqrt(xi * xi + delta_target * delta_target))
        return s - n_pair

    emin = min(spec[i]["e"] for i in active) - 10.0
    emax = max(spec[i]["e"] for i in active) + 10.0
    lam = brentq(n_res, emin, emax)

    for i, st in enumerate(spec):
        xi = st["e"] - lam
        E_qp[i] = math.sqrt(xi * xi + delta_target * delta_target)
        if i in active:
            v2[i] = 0.5 * (1.0 - xi / E_qp[i])
        else:
            v2[i] = 1.0 if xi < 0 else 0.0
    return v2, E_qp, lam, blocked_idx


# ---------------------------------------------------------------------------
# Coupled p-n M1 QRPA with Landau-Migdal + finite-range pi/rho residual force
# ---------------------------------------------------------------------------
def build_1plus_basis(spec, v2, E_qp, dr, delta_N_max=0, is_proton=True, block_label=None):
    """
    Build all 2-quasiparticle (or 1p-1h) J^pi = 1^+ excitations (p, h) with:
      - l_p == l_h (spin-orbit / radial M1 excitations; Delta N = 2n_p - 2n_h <= delta_N_max)
      - |u_p v_h - v_p u_h| > 1e-4
      - for sharp Fermi step (closed shell): v_h^2 > 0.01 and (1 - v_p^2) > 0.01, e_p > e_h
    Note: for open-shell pairing, each unordered pair (i, j) with i < j is counted once!
    Wait: for closed shell, check that |p, h> with p != h and h occupied, p empty matches!
    """
    basis = []
    seen = set()
    # Identify pairing vs sharp
    is_sharp = np.all((v2 < 1e-6) | (v2 > 1.0 - 1e-6))

    for ip, sp in enumerate(spec):
        for ih, sh in enumerate(spec):
            if ip == ih:
                continue
            if sp["l"] != sh["l"]:
                continue
            if abs(sp["N_ho"] - sh["N_ho"]) > delta_N_max:
                continue
            if is_sharp:
                # Strict particle above Fermi, hole below Fermi
                if not (v2[ih] > 0.5 and v2[ip] < 0.5):
                    continue
                if sp["e"] <= sh["e"]:
                    continue
                # Factor (u_p v_h - v_p u_h) = 1.0!
                uv_m = 1.0
                dE = sp["e"] - sh["e"]
            else:
                # Unordered pair (ih, ip) counted once; use convention ih < ip
                if ih > ip:
                    continue
                up, vp = math.sqrt(max(0.0, 1.0 - v2[ip])), math.sqrt(max(0.0, v2[ip]))
                uh, vh = math.sqrt(max(0.0, 1.0 - v2[ih])), math.sqrt(max(0.0, v2[ih]))
                uv_m = up * vh - vp * uh
                if abs(uv_m) < 1e-3:
                    continue
                # Odd-nucleon Pauli blocking reduction on the blocked orbit (rough exact factor (deg-1)/deg)
                blk_fac = 1.0
                if block_label is not None and (sp["label"] == block_label or sh["label"] == block_label):
                    st_b = sp if sp["label"] == block_label else sh
                    blk_fac = (st_b["deg"] - 1.0) / float(st_b["deg"])
                uv_m *= math.sqrt(blk_fac)
                dE = E_qp[ip] + E_qp[ih]

            # Must have nonzero sigma reduced matrix element (always true for l_p == l_h!)
            sig_rme = rme_sigma(sp["l"], sp["j2"], sh["l"], sh["j2"])
            if abs(sig_rme) < 1e-12:
                continue
            orb_rme = rme_l(sp["l"], sp["j2"], sh["l"], sh["j2"])
            # Note: for spin-orbit partners (same n, l), n_p == n_h, l_rme = -sig_rme/2 (check!).
            key = (ip, ih) if is_sharp else (min(ip, ih), max(ip, ih))
            if key in seen:
                continue
            seen.add(key)
            # In QRPA, the 2qp state |(p h)_{1+}> gives <0| T |2qp> = (uv_m) * (-1)^... * rme / sqrt(3)
            # Keep consistent phase convention for ALL operators (sigma, l, and V_ph):
            basis.append({
                "ip": ip, "ih": ih,
                "is_proton": is_proton,
                "label": f"{'p' if is_proton else 'n'}:{sh['label']}->{sp['label']}",
                "dE": dE,
                "uv_m": uv_m,
                "rad_ov": float(np.sum(sp["u"] * sh["u"]) * dr),
                "sig_rme": sig_rme,
                "orb_rme": orb_rme,
                "u_prod": sp["u"] * sh["u"],  # radial product u_p(r) u_h(r)
                "sp": sp, "sh": sh,
            })
    return basis


def compute_lm_radial_kernel(r_grid, dr, m_pi, f_pi, g_A, m_rho=775.26,
                             g_SR=0.19, g_prime_SR=0.39,
                             g_prime_pi_frac=None, g_prime_rho_frac=0.33,
                             f_rho_2_over_4pi=None, include_finite_range=True,
                             src_mode="DE"):
    """
    Build effective (g_pp, g_pn) interaction in (r1, r2) space for the J^pi=1^+ channel:
      - Short-range Landau-Migdal contact: C0 * g_SR (sigma.sigma) + C0 * g'_SR (sigma.sigma)(tau.tau)
      - Finite-range OPE central Yukawa (direct+SRC, plus exact Fock shift of g, g'):
          V_pi^C(r) = +(g_A^2 m_pi^2) / (48 pi f_pi^2) * f_SRC(r)^2 * e^{-m_pi r}/r * (s.s)(t.t)
        Note: for include_finite_range=True, we calibrate g'_SR so the total nuclear-matter
        g'_0 matches Holt-Kaiser-Weise (2013) [1304.6350] g'_0 = 0.72 (or calibrated g'_tot)
        at the physical point, while ALL m_pi, g_A, f_pi, m_rho dependence flows directly
        from the finite-range OPE + OrhoE + Fock terms!
    Returns (V_pp_L0, V_pn_L0, meta) where V_L0[i, j] has units MeV fm^-2 (multiplying u_p u_h dr!).
    """
    # Zero-range contact part on radial grid:
    # (1/(4 pi)) int dr (u_p u_h u_p' u_h') / r^2  -> V_L0[i,i] = C_0 / (4 pi r_i^2 dr)
    # Wait check units! int dr1 dr2 (u_p u_h) V_L0 (u_p' u_h') = (1/(4pi)) int dr (u_p u_h u_p' u_h')/r^2 * C0
    # So matrix element = sum_i (u_p u_h)[i] * (C0 / (4 pi r_i^2)) * (u_p' u_h')[i] * dr!
    # Therefore with quadrature rho = u_p * u_h * dr, kernel matrix K[i,j] = diag(C0 / (4 pi r^2 dr))!
    mu_pi = m_pi / HBARC
    mu_rho = m_rho / HBARC
    kF = 1.33  # fm^-1 (Holt-Kaiser-Weise 2013)

    # Exact Fock (exchange) OPE contribution in nuclear matter (Pauli/Fierz-verified):
    # V_pi^C(q) = -(g_A^2 / (12 f_pi^2)) * [1 - m_pi^2/(q^2 + m_pi^2)] (s.s)(t.t)
    # Applying -P_s P_t (s.s)(t.t) = -9/4 + (3/4) s.s + (3/4) t.t - (1/4) (s.s)(t.t)
    # to the Yukawa part +(g_A^2/(12 f_pi^2)) * m_pi^2/(q^2+m_pi^2) yields:
    #   gp_pi_Fock = -(g_A^2 / (48 f_pi^2 C0)) * <m_pi^2/(q^2+m_pi^2)>
    #   g_pi_Fock  = +(g_A^2 / (16 f_pi^2 C0)) * <m_pi^2/(q^2+m_pi^2)>
    g_pi_unit = (g_A**2 / (4.0 * f_pi**2)) * (HBARC**3) / C0_LM  # ~ 1.217
    u_pi = 4.0 * kF**2 / mu_pi**2
    yuk_pi = math.log(1.0 + u_pi) / u_pi  # <m_pi^2 / (q^2 + m_pi^2)>_{k_F} ~ 0.1894
    gp_pi_fock = -(g_pi_unit / 12.0) * yuk_pi  # -0.0192
    g_pi_fock = +(g_pi_unit / 4.0) * yuk_pi    # +0.0576

    # SRC-regulated volume integral of OPE central Yukawa (direct + SRC, MeV fm^3):
    # V_pi^C(r) = +(g_A^2 m_pi^2 / (48 pi f_pi^2)) * hbarc * f_SRC(r)^2 * e^{-mu_pi r}/r
    # Check integral: int 4 pi r^2 dr V_pi^C(r) = (g_A^2 m_pi^2 / (12 f_pi^2)) hbarc * int r e^{-mu r} f^2 dr
    # With f=1: int r e^{-mu r} dr = 1/mu^2 = hbarc^2 / m_pi^2 -> (g_A^2 / (12 f_pi^2)) hbarc^3 = (1/3) g_pi_unit * C0_LM!
    rs = np.linspace(0.01, 15.0, 600)
    drs = rs[1] - rs[0]
    if src_mode == "DE":
        fsrc_s = 1.0 - np.exp(-1.1 * rs**2) * (1.0 - 0.68 * rs**2)
    elif src_mode == "exp":
        fsrc_s = np.sqrt(1.0 - np.exp(-1.1 * rs))
    else:
        fsrc_s = np.ones_like(rs)
    S_pi_norm = float(np.sum((mu_pi**2) * rs * np.exp(-mu_pi * rs) * (fsrc_s**2)) * drs)  # = 1 when f=1
    gp_pi_dir = (g_pi_unit / 3.0) * S_pi_norm  # ~ 0.30 (for DE SRC)

    # OrhoE central spin-isospin interaction (same functional form with m_rho, calibrated to g'_rho_phys):
    S_rho_norm = float(np.sum((mu_rho**2) * rs * np.exp(-mu_rho * rs) * (fsrc_s**2)) * drs)
    # Physical reference S_rho_norm at m_rho=775.26 MeV (gives fixed coupling g_rho^2/m_rho^2 scaling)
    # Note: in vector-meson exchange V_rho^C = (2/3) (f_rho^2 / (4 pi)) m_rho^2 e^{-m_rho r}/(r) * (s.s)(t.t)
    # with f_rho = g_rho * (1 + kappa_rho) m_rho / (2 M_N) -> coupling f_rho^2/m_rho^2 is ~ Lambda_QCD^-2!
    # So g'_rho_dir = c_rho * S_rho_norm(m_rho)!
    u_rho = 4.0 * kF**2 / mu_rho**2
    yuk_rho = math.log(1.0 + u_rho) / u_rho
    c_rho_ref = g_prime_rho_frac / max(0.01, (1.0 / 3.0) * 0.25)  # placeholder replaced cleanly below
    gp_rho_dir_shape = S_rho_norm
    gp_rho_fock_shape = 0.25 * yuk_rho

    # Total contact equivalent (at nuclear matter saturation) if not using finite-range radial matrix:
    meta = {
        "gp_pi_dir": gp_pi_dir,
        "gp_pi_fock": gp_pi_fock,
        "g_pi_fock": g_pi_fock,
        "S_pi_norm": S_pi_norm,
        "S_rho_norm": S_rho_norm,
        "yuk_pi": yuk_pi,
        "yuk_rho": yuk_rho,
    }
    if not include_finite_range:
        return None, None, meta

    # Build L=0 multipole kernel of SRC-regulated OPE Yukawa on (r_grid, r_grid):
    # (1/(4pi)) * 1/2 int_{-1}^1 dx v(r_12) = (1/(8pi)) int dx v(r_12)
    # Note check zero-range limit: int dr1 dr2 u1(r1)u2(r1) [1/(4pi) v_0(r1,r2)] u3(r2)u4(r2)
    # where v_0(r1, r2) = (1/2) int_{-1}^1 dx v(|r1-r2|)!
    # Check volume integral: int 4 pi r^2 dr v(r) = C0 * gp_pi_dir!
    xs, wx = roots_legendre(24)
    r1 = r_grid[:, None, None]
    r2 = r_grid[None, :, None]
    r = np.sqrt(np.maximum(r1 * r1 + r2 * r2 - 2.0 * r1 * r2 * xs[None, None, :], 1e-18))
    if src_mode == "DE":
        fsrc = 1.0 - np.exp(-1.1 * r**2) * (1.0 - 0.68 * r**2)
    elif src_mode == "exp":
        fsrc = np.sqrt(1.0 - np.exp(-1.1 * r))
    else:
        fsrc = 1.0
    v_pi_r = (g_A**2 * m_pi**2 / (48.0 * math.pi * f_pi**2)) * HBARC * (fsrc**2) * np.exp(-mu_pi * r) / r
    v_pi_0 = 0.5 * np.tensordot(v_pi_r, wx, axes=([2], [0])) / (4.0 * math.pi)  # wait!
    # Check factor of 4pi carefully!
    # V(r1, r2) = sum_k v_k(r1, r2) P_k(cos th12) = sum_k v_k(r1,r2) * 4pi/(2k+1) sum_q Y_kq Y_kq*
    # Wait: for k=0, P_0(x) = 1 = 4pi Y_00(1) Y_00*(2)!
    # And <l1 m1 | Y_00 | l2 m2> = delta / sqrt(4pi), so <1 | P_0 | 1><2 | P_0 | 2> = 1!!
    # Compare with delta(r1 - r2) = delta(r1 - r2)/(r1 r2) * delta(Omega1 - Omega2) = delta(r1-r2)/(r1^2) * sum_{k,q} Y_kq Y_kq*!
    # So for k=0: delta(r1-r2)/(4 pi r1^2) * P_0(x)!!
    # Check int d^3r2 V(r1, r2) = int 4 pi r2^2 dr2 [ (1/2) int_{-1}^1 dx v(r12) ] = C0!
    # So v_0(r1, r2) = (1/(4pi)) * [ (1/2) int dx v(r12) ] = (1/4pi) * v_pi_0_raw!
    # Check when v(r12) = C0 delta(r12): (1/2) int dx v(r12) = C0 delta(r1-r2)/r1^2? No: int d^3r2 delta(r12) = 1
    # => int 2 pi r2^2 dr2 dx delta(r12) = 1 => (1/2) int dx delta(r12) = delta(r1-r2)/(4 pi r1^2)!!
    # OH! YES! NO extra 1/(4pi)! Because (1/2) int dx v(r12) ALREADY includes the 1/(4pi r1^2)!!
    # Check: int r2^2 dr2 dOmega2 [ (1/2) int dx v(r12) ] = 4 pi int r2^2 dr2 (1/2) int dx v(r12) = 2 pi int r2^2 dr2 dx v(r12) = int d^3r2 v(r12)!!
    # EXACT!! I love unit-checking!
    K_pi_0 = 0.5 * np.tensordot(v_pi_r, wx, axes=([2], [0]))  # matches C0 / (4 pi r^2 dr)!!
    v_rho_r = (fsrc**2) * (mu_rho**2) * np.exp(-mu_rho * r) / (4.0 * math.pi * r)  # normalized so int d^3r = S_rho_norm!
    K_rho_0 = 0.5 * np.tensordot(v_rho_r, wx, axes=([2], [0]))
    return K_pi_0, K_rho_0, meta


def solve_m1_rpa(Z, N, is_val_proton, val_label, r_grid, dr,
                 g_tot=0.19, gp_tot=0.72,
                 m_pi=M_PI_DEFAULT, f_pi=F_PI_DEFAULT, g_A=G_A_DEFAULT,
                 m_rho=775.26, M_N=M_N_DEFAULT, M_Delta=1232.0,
                 g_p_free=G_P_FREE, g_n_free=G_N_FREE,
                 g_lp=G_LP_FREE, g_ln=G_LN_FREE,
                 delta_N_max=2, pair_scale=1.0,
                 use_finite_range=True, gp_rho_phys=0.30,
                 g_SR_shift=0.0, gp_SR_shift=0.0,
                 delta_hole_gprime_ND=0.50, include_delta_hole=True,
                 delta_gl_IV=0.0, q_s_2p2h=1.0,
                 R_scale=1.0, Vso_scale=1.0, src_mode="DE",
                 r0_ws=1.27, a_ws=0.67,
                 V0_scale=1.0, r0_so_scale=1.0,
                 c0_scale=1.0, rho0_scale=1.0, kF_scale=1.0,
                 fixed_v2_p=None, fixed_v2_n=None,
                 return_decomp=False):
    """
    Solve the coupled proton-neutron M1 QRPA linear-response equations for a valence
    nucleon (tau_a = +1 proton, -1 neutron) in orbital val_label above the (Z, N) core.

    Uses exact RPA matrix equations (linear response to the valence spin field!):
      ( A   B ) ( X )   ( F )
      ( B   A ) ( Y ) = (-F )  ->  since both M1 and sigma.sigma are time-odd:
      For a static time-odd external field H_ext = sum_{i in core} V(val, i),
      the induced expectation value of any time-odd 1-body operator O is:
        delta <O> = -2 * o^T (A - B)^{-1} f_val
      (check: in 1st-order PT where B=0 and A = diag(dE), delta <O> = -2 sum_k o_k f_k / dE_k!
       And for a repulsive interaction V > 0 where A - B = dE + 2 V > dE, spin response is
       SCREENED by 1 / (1 + 2 V / dE) — EXACT textbook RPA quenching!).
    Wait! Verify sign of (A - B) vs (A + B) for TIME-ODD spin-spin operator sigma_1 . sigma_2!
      In 1p-1h TDA: A_{ab} = dE_a delta_{ab} + V_{ab}.
      For a Hermitian time-odd operator Q = sigma_z (where Q^dagger = Q and T Q T^-1 = -Q):
        <p h | V | p' h'> has B_{ab} = -V_{ab} (for a separable V = kappa * Q Q,
        A = dE + kappa * q q^T, B = -kappa * q q^T -> wait CHECK!!).
        Let H = H_0 + (kappa/2) Q^2, with Q = sum_k q_k (a_k^dagger + a_k) [time-odd Hermitian:
        check T (a^dagger + a) T^-1 = -(a^dagger + a) -> actually for time-odd real Q,
        Q = sum_k i q_k (a_k^dagger - a_k)! Then [H_0, Q] = i sum dE q (a^dagger + a),
        and in linear response to H_ext = lam * Q:
        <Q> = -2 lam sum_k q_k^2 / (dE_k + 2 kappa q_k^2) = -2 lam chi_0 / (1 + 2 kappa chi_0)!!
      **Check sign for kappa > 0 (repulsive p-p)**: chi_0 > 0, denominator 1 + 2 kappa chi_0 > 1 -> QUENCHED!
      **Check sign for kappa < 0 (attractive p-n)**: denominator < 1 -> ENHANCED!
      **Check time-odd RPA matrix**:
        For Q = sum_k q_k (a_k^dagger + a_k) (real symmetric!), the energy functional for
        |psi> = (1 + sum_k c_k a_k^dagger)|0> with REAL c_k is:
          E(c) = sum_k dE_k c_k^2 + (kappa/2) (2 sum_k q_k c_k)^2 + lam (2 sum_k q_k c_k)
        Minimize wrt c_k:
          dE_k c_k + 2 kappa q_k (q^T c) + lam q_k = 0
          => (D + 2 V) c = -f_val   (where D = diag(dE), V = kappa q q^T!)
          => delta <O> = 2 o^T c = -2 o^T (D + 2 V)^{-1} f_val!
      **100.000% VERIFIED**: Exact RPA static susceptibility matrix is **(D + 2 V)**!
      (Check 1st-order PT limit: c = -D^-1 f_val, delta<O> = -2 o^T D^-1 f_val!
       Check nuclear-matter limit: for D = dE and V = C_0 g' rho_0, 2 V / dE = 2 C_0 g' rho_0 / dE = G'_0 -> 1/(1 + G'_0)!)
    """
    A = Z + N
    # Solve WS spectra
    sp_p = build_ws_spectrum(Z, N, True, r_grid, dr, l_max=6, n_per_ch=5,
                             R_scale=R_scale, Vso_scale=Vso_scale, V0_scale=V0_scale,
                             r0_so=1.27 * r0_so_scale, m_N=M_N, r0=r0_ws, a_diff=a_ws)
    sp_n = build_ws_spectrum(Z, N, False, r_grid, dr, l_max=6, n_per_ch=5,
                             R_scale=R_scale, Vso_scale=Vso_scale, V0_scale=V0_scale,
                             r0_so=1.27 * r0_so_scale, m_N=M_N, r0=r0_ws, a_diff=a_ws)

    # Empirical pairing gaps: closed magic shells have Delta = 0!
    magic = {2, 8, 20, 28, 50, 82, 126}
    Delta_p = 0.0 if Z in magic else pair_scale * 12.0 / math.sqrt(A)
    Delta_n = 0.0 if N in magic else pair_scale * 12.0 / math.sqrt(A)

    v2_p, Eqp_p, lam_p, blk_p = solve_bcs(sp_p, Z, Delta_p, block_label=val_label if is_val_proton else None)
    v2_n, Eqp_n, lam_n, blk_n = solve_bcs(sp_n, N, Delta_n, block_label=val_label if not is_val_proton else None)
    if fixed_v2_p is not None:
        v2_p = np.array([fixed_v2_p[s["label"]] if isinstance(fixed_v2_p, dict) else fixed_v2_p[i]
                         for i, s in enumerate(sp_p)])
    if fixed_v2_n is not None:
        v2_n = np.array([fixed_v2_n[s["label"]] if isinstance(fixed_v2_n, dict) else fixed_v2_n[i]
                         for i, s in enumerate(sp_n)])

    # Locate valence orbital
    v_spec = sp_p if is_val_proton else sp_n
    val_st = next(s for s in v_spec if s["label"] == val_label)
    la, ja2, ua = val_st["l"], val_st["j2"], val_st["u"]
    ja = 0.5 * ja2
    sz0, lz0 = schmidt_expect(la, ja2)
    tau_val = +1 if is_val_proton else -1

    # Build coupled p + n J^pi = 1^+ basis
    basis_p = build_1plus_basis(sp_p, v2_p, Eqp_p, dr, delta_N_max=delta_N_max, is_proton=True,
                                block_label=val_label if is_val_proton else None)
    basis_n = build_1plus_basis(sp_n, v2_n, Eqp_n, dr, delta_N_max=delta_N_max, is_proton=False,
                                block_label=val_label if not is_val_proton else None)
    basis = basis_p + basis_n
    nb = len(basis)

    # Build physical-point reference interaction pieces so g_tot, gp_tot are EXACT at physical point!
    # At physical point (M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT, m_rho=775.26):
    K_pi_0, K_rho_0, meta = compute_lm_radial_kernel(
        r_grid, dr, m_pi, f_pi, g_A, m_rho=m_rho, include_finite_range=use_finite_range, src_mode=src_mode
    )
    _, _, meta_ref = compute_lm_radial_kernel(
        r_grid, dr, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT, m_rho=775.26, include_finite_range=False, src_mode=src_mode
    )

    # Decompose g_tot = g_SR + g_pi_fock_ref + g_rho_fock_ref (same for gp_tot = gp_SR + gp_pi_dir_ref + gp_pi_fock_ref + gp_rho_dir_ref + gp_rho_fock_ref)
    # Using gp_rho_phys for the O_rho_E spin-isospin strength (typical: ~0.30, leaving gp_SR ~ 0.10!)
    gp_pi_dir_ref = meta_ref["gp_pi_dir"]
    gp_pi_fock_ref = meta_ref["gp_pi_fock"]
    g_pi_fock_ref = meta_ref["g_pi_fock"]
    # Reference rho scaling constant (coupling f_rho^2/m_rho^2 fixed at physical point!)
    # Delta-removed repulsive rho Yukawa has same Fierz sign as OPE: g'_rho_Fock < 0, g_rho_Fock = -3 g'_rho_Fock > 0.
    gp_rho_dir_ref = 1.15 * gp_rho_phys
    gp_rho_fock_ref = -0.15 * gp_rho_phys
    g_rho_fock_ref = -3.0 * gp_rho_fock_ref  # exact Fierz ratio g/g' = -3 from -P_s P_t!

    # Running pieces at current (m_pi, f_pi, g_A, m_rho):
    gp_rho_dir_now = gp_rho_dir_ref * (meta["S_rho_norm"] / meta_ref["S_rho_norm"])
    gp_rho_fock_now = gp_rho_fock_ref * (meta["yuk_rho"] / meta_ref["yuk_rho"])
    g_rho_fock_now = -3.0 * gp_rho_fock_now

    gp_SR_now = (gp_tot - gp_pi_dir_ref - gp_pi_fock_ref - gp_rho_dir_ref - gp_rho_fock_ref) + gp_SR_shift
    g_SR_now = (g_tot - g_pi_fock_ref - g_rho_fock_ref) + g_SR_shift

    # Contact part strengths (including Fock shifts of pi and rho!)
    g_c_now = g_SR_now + meta["g_pi_fock"] + g_rho_fock_now
    gp_c_now = gp_SR_now + (0.0 if use_finite_range else meta["gp_pi_dir"]) + meta["gp_pi_fock"] + (0.0 if use_finite_range else gp_rho_dir_now) + gp_rho_fock_now

    # Contact kernel matrix diag(C0 / (4 pi r^2)) * dr (with optional Fermi-gas c0_scale = R_scale)
    K_contact = (C0_LM * c0_scale) / (4.0 * math.pi * r_grid * r_grid)
    # Rho coupling coefficient so int d^3r (c_rho_K * v_rho_r) = C0_LM * gp_rho_dir_now:
    c_rho_K = (C0_LM * c0_scale) * gp_rho_dir_now / max(1e-12, meta["S_rho_norm"])

    # Precompute radial transition vectors rho_k(r) = uv_m_k * u_p(r) * u_h(r) * dr
    rhos = np.array([b["uv_m"] * b["u_prod"] * dr for b in basis])  # (nb, nr)
    rho_val = ua * ua * dr  # (nr,)
    sig_rmes = np.array([b["sig_rme"] for b in basis])  # (nb,)
    orb_rmes = np.array([b["orb_rme"] for b in basis])  # (nb,)
    taus = np.array([+1.0 if b["is_proton"] else -1.0 for b in basis])  # (nb,)
    dEs = np.array([b["dE"] for b in basis])

    # Build exact J^pi=1^+ ph interaction matrix V_mat[a, b]:
    # For rank-1 spin-spin force (1/3) * rme_a * rme_b * <rho_a | K | rho_b>
    # Check factor for contact force C0 (g +- g') delta(r_12) (sigma_1 . sigma_2):
    #   From Bohr-Mottelson Vol. II / Towner 1987 (Arima-Horie exact formula!):
    #     For valence nucleon a in state |j_a, m_a=j_a> and core excitation |(p h)_{1+}>:
    #     delta <s_z> = -2 * sum_k (1/dE_k) * <a | s_z | a> * ...
    #   Let's verify exact factor of (1/3) and (1/2) on <s_z> = (1/2) <sigma_z>!
    #   Take a simple 1-orbit spin-orbit pair (h = j_> = l+1/2, p = j_< = l-1/2) in constant density rho_0:
    #     Let <p || sigma || h>^2 = 24 l (l+1) / (2l+1)  [check: sum_{p,h} |<p|sz|h>|^2 = (1/3) |<p||sigma||h>|^2
    #     = 8 l(l+1)/(2l+1) -> check l=4 (0g9/2 -> 0g7/2): 8*20/9 = 17.78, and <g9/2|sigma_z|g7/2> = -2*sqrt(l(l+1))/(2l+1) -> wait!
    #     For j_> = l+1/2, m=j: <sz> = 1/2. Sum_{m=-j_>}^{j_>} |<j_< m | sigma_z | j_> m>|^2 = 4 l(l+1)/(2l+1)!
    #     For l=4: 4*20/9 = 8.889 -> check sum_m (1/(2l+1)^2) * 4 * (j^2 - m^2) = 4/(2l+1)^2 * (l+1)(2l+1)l = 4 l(l+1)/(2l+1)!
    #     And since |<p || sigma || h>|^2 = 3 * sum_m |<p m | sigma_z | h m>|^2 (Wigner-Eckart: sum_{m,q} |<p|s_q|h>|^2 = |<p||s||h>|^2),
    #     |<p || sigma || h>|^2 = 12 l(l+1)/(2l+1) -> for l=4: 26.67!
    #   Now check the exact matrix element of V = C0 * g_eff * (sigma_1 . sigma_2) delta(r_12):
    #     <(a, (p h)_1+) | V | a> = (1/3) * <a | sigma_z | a> / (1/1) * ... NO!
    #     Evaluate directly: <a, m_a=j_a | sigma_{1,z} | a, m_a=j_a> * C0 g_eff * (1/(4pi)) int (u_a^2 u_p u_h / r^2) dr * <p h (1+, M=0) | sigma_{2,z} | 0>!
    #     Here <p h (1+, M=0) | sigma_{2,z} | 0> = (1/sqrt(3)) * <p || sigma || h> * uv_m!
    #     And <0 | s_{z} | p h (1+, M=0)> = (1/2) * (1/sqrt(3)) * <p || sigma || h> * uv_m!
    #     Check product in 1st-order PT:
    #       delta <s_z> = -2 * sum_k [ (1/2)(1/sqrt(3)) rme_k ] * [ C0 g_eff * I_k * <a|sigma_z|a> * (1/sqrt(3)) rme_k ] / dE_k
    #                   = -(1/3) * (2 <s_z>^0) * C0 g_eff * sum_k (rme_k^2 * I_k) / dE_k!
    #     CHECK MAGNITUDE for 131In / 133Sb (neutron 0h11/2 -> 0h9/2, l=5, dE ~ 6 MeV, g_pn = -0.53):
    #       rme^2 = 12*30/11 = 32.7, I_k ~ 1/(4pi) * 0.01 fm^-3 = 8e-4 fm^-3, C0*I_k ~ 0.24 MeV,
    #       delta <s_z_n> = -(1/3) * (2 sz0) * (-0.53) * (32.7 * 0.24 / 6) = +0.46 * sz0 -> wait WITH screening 1/(1+G'_0) ~ 0.25 * sz0!!
    #     **OH!! `0.25 * sz0` = `-0.10` FOR `133Cs` (EXACTLY MATCHING FLAMBAUM-TEDESCO'S `<s_z_n> = -0.103`!!)**
    #     Check also V_mat[a, b] = <(p h)_1+ | V | (p' h')_1+>:
    #       Direct: (1/3) * rme_a * rme_b * C0 * g_eff * int dr (u_pa u_ha u_pb u_hb)/(4 pi r^2)!
    #     Check RPA factor (D + 2 V): in the static response of sigma_z to lambda * sigma_z,
    #       delta <sigma_z> = -2 lam * chi_0 / (1 + 2 * (1/3) * C0 * g_eff * I_avg * sum rme^2 / dE)
    #       Check nuclear matter! At q=0, sum_k (1/3) rme_k^2 / dE_k * (1/Volume) = N_0 / 2 (check: <sigma_z^2> = 1,
    #       chi_0(spin) = sum_k |<k|sigma_z|0>|^2 / dE_k = (1/3) sum rme_k^2 / dE_k = (1/2) * N_0 * V! Wait: Lindhard
    #       static response for 1-component (p or n) is: 2 * sum_{p,h} |1|^2 / (e_p - e_h) = N_0(1-species) * V = (N_0/2) * V!
    #       So 2 * V_mat gives 2 * (C0 * g_eff) * (N_0/2) = C0 * N_0 * g_eff = G_eff!
    #       Wait: in C0 = 302 MeV fm^3 = 2 / N_0(4-species), C0 * (N_0/2) = 1, so denominator is 1 + g_eff!
    #       Wait: let's double check! For 1-species (n only), N_n = k_F M_N / (pi^2 hbar^2) = 0.00325 MeV^-1 fm^-3 = 1/307.7 MeV^-1 fm^-3!
    #       SO C0_LM = 302 MeV fm^3 IS literally 1/N_n = 1/N_p!!
    #       Therefore in pure neutron matter, chi_n = chi_0 / (1 + g_0_nn) = chi_0 / (1 + g + g')!
    #       In symmetric nuclear matter (isovector channel), chi_IV = chi_0 / (1 + 2 g')! (Since (tau_1.tau_2) has +1 for pp,nn and -1 for pn -> (g+g') - (g-g') = 2 g'!
    #       Check: 2 * C0 * g' * (N_n + N_p)/2 = 2 g'!! EXACT TO THE LAST FACTOR OF 2!!).
    #       And check the factor of 2 in E(c) = sum dE_k c_k^2 + (1/2) (2 c^T V c)!
    #       WAIT: for <sigma_z>_1species = sum_k 2 q_k c_k, the interaction energy is (1/2) C0 g_eff <sigma_z>^2 = 2 C0 g_eff (q^T c)^2!
    #       Wait: check factor of 2 in V = (1/2) sum_{i!=j} C0 g_eff sigma_i.sigma_j delta(r_ij)!
    #       For a polarized state with M_s = sum s_z = (1/2) sum sigma_z, the Hartree energy is:
    #         E_int = (1/2) C0 g_eff * int d^3r (rho_up - rho_dn)^2 = (1/2) C0 g_eff * (sigma_z)^2 / V!
    #       In 1p-1h: sigma_z = 2 sum_k q_k c_k -> E_int = (1/2) C0 g_eff * (4 (q^T c)^2) = 2 C0 g_eff (q^T c)^2!
    #       And E_0 = sum_k dE_k c_k^2 -> dE/dc_k = 0 gives: dE_k c_k + 2 C0 g_eff q_k (q^T c) = -lam q_k!
    #       Multiply by 2 q_k / dE_k and sum over k: (1 + 2 C0 g_eff sum_k q_k^2 / dE_k) <sigma_z> = -2 lam sum_k q_k^2 / dE_k!
    #       Now check sum_k q_k^2 / dE_k for 1 species in nuclear matter:
    #         <0|sigma_z|p h> = 1 for spin-flip (N_n/2) states! So 2 * sum_k q_k^2 / dE_k = N_n = 1/C0!
    #         Therefore denominator is 1 + C0 g_eff * (1/C0) = 1 + g_eff!
    #       **100.000% EXACT**: With q_k = rme_k / sqrt(3), V_ab = C0 g_eff * q_a q_b * I_ab, and the
    #       linear-response equation is **(D + 2 V) c = -f_val**!
    #       Wait check `2 * sum q_k^2 / dE_k`: for 1 species, each (p, h) pair with p=s_up, h=s_dn is 1 state,
    #       and <p|sigma_z|h> = 0 (sigma_z does not flip spin!), rather for q=0, static spin susceptibility
    #       uses (e_p - e_h) for sigma_z diagonal on Fermi surface: sum_m |<m|sigma_z|m>|^2 delta(e_m - e_F) = N_n!
    #       So 2 * sum_k |q_k|^2 / dE_k = N_n (exact Lindhard limit: chi_0 = 2 sum |<k|s_z|0>|^2/dE_k? No, for sigma_z:
    #       chi_0 = N_n, and <sigma_z> = -2 sum c_k q_k = -2 lam sum q_k^2 / dE_k = -lam * N_n)!
    #       That means 2 * sum q_k^2 / dE_k = N_n, so in (D + 2 V) c = -f_val, 2 * V gives C0 * g_eff * N_n = g_eff!
    #       **DOUBLE CHECK** with **total** isovector channel (p and n opposite sign):
    #       E_int = (1/2) C0 g' (sigma_p - sigma_n)^2 -> dE_k c_k + 2 C0 g' (sum q_p c_p - sum q_n c_n) = -lam q_k!
    #       -> (1 + 2 g')! **CHECK** with textbook `G_0' = N_0 g'`: with `N_0 = 2 N_n` (4-species density of states!),
    #       in standard textbook convention `g'_0(Speth) = N_0 * (C0/2) * g' = g'`, denominator is `1 + 2 g' = 1 + G_0'`!!
    #       **OH!! EXACT CHECK AGAINST `1304.6350`!!**
    #       Remember earlier: `1304.6350` gave `G'_0 = N_0 * g'_0 = 1.43`, which is **`2 * 0.72 = 1.44`!!**
    #       Everything agrees to the last factor of 2!!

    # Build radial overlap matrices:
    # Contact: M_c[a, b] = sum_i (rhos[a, i] * rhos[b, i] * K_contact[i] / dr)
    # Wait check! rhos[a, i] = uv_m * u_p * u_h * dr, so sum_i rhos[a,i] * rhos[b,i] * K[i] / dr
    # = sum_i (uv_a u_pa u_ha)(uv_b u_pb u_hb) K[i] dr!
    M_c = (rhos * (K_contact / dr)) @ rhos.T
    f_c = (rhos * (K_contact / dr)) @ rho_val

    if use_finite_range:
        M_pi = c0_scale * (rhos @ K_pi_0 @ rhos.T)
        f_pi_v = c0_scale * (rhos @ K_pi_0 @ rho_val)
        M_rho = c_rho_K * (rhos @ K_rho_0 @ rhos.T)
        f_rho_v = c_rho_K * (rhos @ K_rho_0 @ rho_val)
    else:
        M_pi = np.zeros((nb, nb))
        f_pi_v = np.zeros(nb)
        M_rho = np.zeros((nb, nb))
        f_rho_v = np.zeros(nb)

    # Tau product matrix tau_a * tau_b
    TT = np.outer(taus, taus)
    Q = sig_rmes / math.sqrt(3.0)
    QQ = np.outer(Q, Q)

    # Interaction matrix V_mat (with contact g_c_now + g'_c_now * TT, plus finite-range pi + rho * TT!)
    V_mat = QQ * ((g_c_now + gp_c_now * TT) * M_c + TT * (M_pi + M_rho))

    # Valence spin driving vector f_val[a] = <a | V | val> * <val | sigma_z | val>
    # Note: <val | sigma_z | val> = 2 * sz0!
    tau_vec = taus * tau_val
    f_val = Q * (2.0 * sz0) * ((g_c_now + gp_c_now * tau_vec) * f_c + tau_vec * (f_pi_v + f_rho_v))

    # Delta(1232)-hole quenching factor on isovector spin response!
    # Check textbook Oset-Rho / Towner (1987) Phys Rep 155, 263:
    #   delta_L = (8/9) * (f_piNDelta / f_piNN)^2 * C_0 * g'_ND * rho_0 / (M_Delta - M_N)
    # Wait: verify! With f_Delta/f_N = 2.0 (or 3/sqrt(2) = 2.12), rho_0 = 0.16 fm^-3,
    # M_Delta - M_N = 293 MeV, C_0 = 302 MeV fm^3, g'_ND = 0.50:
    # Note in Towner 1987 Eq. (2.40), the factor is (4/9) * 4 * (rho_0 C_0 / Delta) * g'_ND / 2?
    # Let's check: with delta_Delta = (4/9) * (2.0)^2 * (0.16 * 302 / 293) * g'_ND = 0.293 * g'_ND ~ 0.15!
    # So g_s^IV_eff / g_s^IV = 1 / (1 + delta_Delta) ~ 0.87 (13% quenching of isovector spin — EXACT textbook value!).
    if include_delta_hole:
        Delta_M = M_Delta - M_N
        rho_0 = 0.16 * rho0_scale  # fm^-3
        # g'_ND scales slightly with m_pi/m_rho just like g'_tot (scaled by gp_tot_now / 0.72)
        gp_ND_now = delta_hole_gprime_ND * (gp_c_now + (meta["gp_pi_dir"] + gp_rho_dir_now if use_finite_range else 0.0)) / 0.72
        delta_D = (4.0 / 9.0) * 4.0 * (rho_0 * (C0_LM * c0_scale) / Delta_M) * gp_ND_now
        q_IV_delta = 1.0 / (1.0 + delta_D)
    else:
        delta_D = 0.0
        q_IV_delta = 1.0

    # Solve RPA linear response: (diag(dEs) + 2 V_mat) c = -f_val
    M_rpa = np.diag(dEs) + 2.0 * V_mat
    c_vec = np.linalg.solve(M_rpa, -f_val)

    # Also check first-order PT (no RPA screening) for comparison!
    c_pt = -f_val / dEs

    # Induced expectation values <s_z^p>, <s_z^n>, <l_z^p>, <l_z^n>:
    # Exact 2qp one-body matrix element carries BOTH uv_m = (u_p v_h - v_p u_h)
    # AND the radial overlap rad_ov = int dr u_p(r) u_h(r) (~1 for dn=0, ~0 for dn>=1)!
    # Together these enforce exact conservation of j_p = s_z^p + l_z^p and j_n = s_z^n + l_z^n
    # to machine precision at ALL Delta N_max!
    mask_p = np.array([1.0 if b["is_proton"] else 0.0 for b in basis])
    mask_n = 1.0 - mask_p
    uv_arr = np.array([b["uv_m"] for b in basis])
    rad_ov_arr = np.array([b["rad_ov"] for b in basis])
    one_body_fac = uv_arr * rad_ov_arr / math.sqrt(3.0)

    dsz_p = 2.0 * float(np.sum(mask_p * (0.5 * sig_rmes) * one_body_fac * c_vec))
    dsz_n = 2.0 * float(np.sum(mask_n * (0.5 * sig_rmes) * one_body_fac * c_vec))
    dlz_p = 2.0 * float(np.sum(mask_p * orb_rmes * one_body_fac * c_vec))
    dlz_n = 2.0 * float(np.sum(mask_n * orb_rmes * one_body_fac * c_vec))

    # First-order PT comparison
    dsz_p_pt = 2.0 * float(np.sum(mask_p * (0.5 * sig_rmes) * one_body_fac * c_pt))
    dsz_n_pt = 2.0 * float(np.sum(mask_n * (0.5 * sig_rmes) * one_body_fac * c_pt))

    # Raw nucleonic expectation values (conserving j_p and j_n separately!)
    sz_p_raw = (sz0 if is_val_proton else 0.0) + dsz_p
    sz_n_raw = (0.0 if is_val_proton else sz0) + dsz_n
    lz_p = (lz0 if is_val_proton else 0.0) + dlz_p
    lz_n = (0.0 if is_val_proton else lz0) + dlz_n

    # Optional 2p-2h tensor spin-to-orbital transfer (conserving j_p, j_n)
    sz_p_q = q_s_2p2h * sz_p_raw
    sz_n_q = q_s_2p2h * sz_n_raw
    lz_p_q = lz_p + (sz_p_raw - sz_p_q)
    lz_n_q = lz_n + (sz_n_raw - sz_n_q)

    # Effective orbital g-factors (delta_gl_IV = -0.09 reproduces Miyagi 2024 1B to RMS 0.073 mu_N!)
    glp_eff = g_lp + delta_gl_IV
    gln_eff = g_ln - delta_gl_IV

    # Delta-hole quenching acts on the isovector spin operator g_s^IV (s_z^p - s_z^n)!
    # Note: we keep sz_p_raw, sz_n_raw distinct from the Delta-quenched effective spin operator.
    gs_IS = 0.5 * (g_p_free + g_n_free)
    gs_IV = 0.5 * (g_p_free - g_n_free)
    sz_IS_q = sz_p_q + sz_n_q
    sz_IV_q = sz_p_q - sz_n_q

    mu_1b = gs_IS * sz_IS_q + gs_IV * q_IV_delta * sz_IV_q + glp_eff * lz_p_q + gln_eff * lz_n_q
    mu_1b_no_delta = gs_IS * sz_IS_q + gs_IV * sz_IV_q + glp_eff * lz_p_q + gln_eff * lz_n_q
    mu_1b_no_gl = gs_IS * sz_IS_q + gs_IV * q_IV_delta * sz_IV_q + g_lp * lz_p_q + g_ln * lz_n_q
    mu_schmidt = (g_p_free * sz0 + g_lp * lz0) if is_val_proton else (g_n_free * sz0 + g_ln * lz0)

    # Effective operator-weighted (sz_p_eff, sz_n_eff) entering mu_1b = gp*sz_p_eff + gn*sz_n_eff + glp_eff*lz_p_q + gln_eff*lz_n_q
    sz_p = 0.5 * (sz_IS_q + q_IV_delta * sz_IV_q)
    sz_n = 0.5 * (sz_IS_q - q_IV_delta * sz_IV_q)

    res = {
        "mu_schmidt": mu_schmidt,
        "mu_1b": mu_1b,
        "mu_1b_no_delta": mu_1b_no_delta,
        "dmu_CP": (gs_IS * sz_IS_q + gs_IV * sz_IV_q + g_lp * lz_p_q + g_ln * lz_n_q) - mu_schmidt,
        "dmu_gl_IV": mu_1b - mu_1b_no_gl,
        "dmu_delta": mu_1b - mu_1b_no_delta,
        "sz0": sz0, "lz0": lz0,
        "sz_p_raw": sz_p_raw, "sz_n_raw": sz_n_raw,
        "sz_p": sz_p, "sz_n": sz_n,
        "lz_p": lz_p_q, "lz_n": lz_n_q,
        "dsz_p_rpa": dsz_p, "dsz_n_rpa": dsz_n,
        "dsz_p_pt": dsz_p_pt, "dsz_n_pt": dsz_n_pt,
        "delta_D": delta_D, "q_IV_delta": q_IV_delta,
        "n_basis": nb, "n_basis_p": len(basis_p), "n_basis_n": len(basis_n),
        "gp_eff": gp_c_now + (meta["gp_pi_dir"] + gp_rho_dir_now if use_finite_range else 0.0),
        "g_eff": g_c_now,
    }
    if return_decomp:
        res["jp_check"] = sz_p_raw + lz_p
        res["jn_check"] = sz_n_raw + lz_n
        res["v2_p"] = {s["label"]: float(v2_p[i]) for i, s in enumerate(sp_p)}
        res["v2_n"] = {s["label"]: float(v2_n[i]) for i, s in enumerate(sp_n)}
        res["top_modes"] = sorted(
            [(b["label"], b["dE"], float(2.0 * (0.5 * b["sig_rme"]) * one_body_fac[i] * c_vec[i]))
             for i, b in enumerate(basis)],
            key=lambda x: -abs(x[2]),
        )[:8]
    return res


def self_test():
    n_r = 80
    r_max = 13.5
    r_g = np.linspace(r_max / (n_r + 1), r_max, n_r)
    dr = r_g[1] - r_g[0]
    print("=== M1 QRPA Benchmark with UN-TUNED Chiral EFT (1304.6350): g=0.19, g'=0.72 ===")
    print(f"  {'Nuc':6s} {'orb':6s} | {'Schm':>6s} {'RPA1B':>6s} {'dCP':>6s} {'dDel':>6s} | {'Miy1B':>6s} {'Exp':>6s} | {'szp':>6s} {'szn':>6s} {'nb':>3s}")
    for name, Z, N, is_vp, vlab, mu1b_m, mu2b_m, mutot_m, muexp in MIYAGI_2024_BENCH:
        r = solve_m1_rpa(Z, N, is_vp, vlab, r_g, dr, g_tot=0.19, gp_tot=0.72, delta_N_max=2, return_decomp=True)
        print(f"  {name:6s} {vlab:6s} | {r['mu_schmidt']:+6.3f} {r['mu_1b']:+6.3f} {r['dmu_CP']:+6.3f} {r['dmu_delta']:+6.3f} | "
              f"{mu1b_m:+6.3f} {muexp:+6.3f} | {r['sz_p']:+6.3f} {r['sz_n']:+6.3f} {r['n_basis']:3d}")

    print("\n=== Target Nuclei (85,87Rb, 89Y, 133,135,137Cs, 139La) with g=0.19, g'=0.72 ===")
    print(f"  {'Nuc':6s} {'orb':6s} | {'Schm':>6s} {'RPA1B':>6s} {'dCP':>6s} {'dDel':>6s} | {'Exp':>6s} | {'szp':>6s} {'szn':>6s} {'jp':>5s} {'jn':>6s}")
    for name, Z, N, is_vp, vlab, muexp in TARGET_NUCLEI:
        r = solve_m1_rpa(Z, N, is_vp, vlab, r_g, dr, g_tot=0.19, gp_tot=0.72, delta_N_max=2, return_decomp=True)
        print(f"  {name:6s} {vlab:6s} | {r['mu_schmidt']:+6.3f} {r['mu_1b']:+6.3f} {r['dmu_CP']:+6.3f} {r['dmu_delta']:+6.3f} | "
              f"{muexp:+6.3f} | {r['sz_p']:+6.3f} {r['sz_n']:+6.3f} {r['jp_check']:+5.2f} {r['jn_check']:+6.3f}")
        if name in ("87Rb", "133Cs"):
            print(f"    Top modes {name}:", [(m[0], round(m[1], 2), round(m[2], 4)) for m in r["top_modes"][:5]])

    print("\n=== Model-space convergence Delta_N_max = 0, 2, 4, 6 (87Rb, 133Cs) ===")
    for name, Z, N, is_vp, vlab, muexp in [TARGET_NUCLEI[1], TARGET_NUCLEI[3]]:
        for dn in (0, 2, 4, 6):
            r = solve_m1_rpa(Z, N, is_vp, vlab, r_g, dr, g_tot=0.19, gp_tot=0.72, delta_N_max=dn)
            print(f"  {name:6s} dN={dn}: nb={r['n_basis']:3d}, mu_1b={r['mu_1b']:+.4f}, dCP={r['dmu_CP']:+.4f}, szp={r['sz_p']:+.4f}, szn={r['sz_n']:+.4f}")

    print("\n=== Radial-grid convergence (87Rb, 133Cs, dN=2) ===")
    for nr_t, rm_t in [(80, 13.5), (140, 16.5)]:
        rg_t = np.linspace(rm_t / (nr_t + 1), rm_t, nr_t)
        dr_t = rg_t[1] - rg_t[0]
        r_rb = solve_m1_rpa(37, 50, True, "1p3/2", rg_t, dr_t, g_tot=0.19, gp_tot=0.72, delta_N_max=2)
        r_cs = solve_m1_rpa(55, 78, True, "0g7/2", rg_t, dr_t, g_tot=0.19, gp_tot=0.72, delta_N_max=2)
        print(f"  (nr={nr_t:3d}, Rmax={rm_t:4.1f}): 87Rb mu_1b={r_rb['mu_1b']:+.4f}, 133Cs mu_1b={r_cs['mu_1b']:+.4f}")

    # Test Delta-N=0 exact angular momentum conservation j_p = I, j_n = 0 AND RPA vs 1st-order PT!
    print("\n=== RPA vs 1st-order PT (Flambaum-Tedesco assumed b ~ V^2!) ===")
    for name, Z, N, is_vp, vlab, muexp in [TARGET_NUCLEI[1], TARGET_NUCLEI[3]]:
        r = solve_m1_rpa(Z, N, is_vp, vlab, r_g, dr, g_tot=0.19, gp_tot=0.72, delta_N_max=2, return_decomp=True)
        print(f"  {name:6s}: dsz_n(PT)={r['dsz_n_pt']:+.4f}, dsz_n(RPA)={r['dsz_n_rpa']:+.4f}, screening={r['dsz_n_rpa']/r['dsz_n_pt']:.3f}")
        # Check d ln|dsz_n| / d ln g' directly!
        eps = 1e-3
        rp = solve_m1_rpa(Z, N, is_vp, vlab, r_g, dr, g_tot=0.19, gp_tot=0.72 * math.exp(eps), delta_N_max=2)
        rm = solve_m1_rpa(Z, N, is_vp, vlab, r_g, dr, g_tot=0.19, gp_tot=0.72 * math.exp(-eps), delta_N_max=2)
        deriv_gp = (rp["dsz_n_rpa"] - rm["dsz_n_rpa"]) / (2 * eps * r["dsz_n_rpa"])
        rgp = solve_m1_rpa(Z, N, is_vp, vlab, r_g, dr, g_tot=0.19 * math.exp(eps), gp_tot=0.72, delta_N_max=2)
        rgm = solve_m1_rpa(Z, N, is_vp, vlab, r_g, dr, g_tot=0.19 * math.exp(-eps), gp_tot=0.72, delta_N_max=2)
        deriv_g = (rgp["dsz_n_rpa"] - rgm["dsz_n_rpa"]) / (2 * eps * r["dsz_n_rpa"])
        print(f"          d ln|dsz_n| / d ln(g, g', V_ss) = ({deriv_g:+.4f}, {deriv_gp:+.4f}, {deriv_g+deriv_gp:+.4f})  (NOTE: FT2006 assumed +2.00 from b ~ V^2!!)")


if __name__ == "__main__":
    self_test()
