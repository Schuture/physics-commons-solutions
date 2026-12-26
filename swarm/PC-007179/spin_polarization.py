"""J^pi = 1^+ core spin polarization (Arima-Horie / QRPA) and magnetic moment of 129Xe.

Computes the core-induced isovector (s_1 = s_n - s_p) and isoscalar (s_0 = s_n + s_p)
spin densities around an odd valence neutron in |a, m_a = j_a>, using standard
Landau-Migdal spin-spin residual interaction:
  V_spin(r1, r2) = C_0 * [ g_0 (sigma_1 . sigma_2) + g_0' (sigma_1 . sigma_2)(tau_1 . tau_2) ] delta(r1 - r2)
where C_0 = 300 MeV fm^3 (or exact Skyrme Landau parameters g_0, g_0' at rho_0 = 0.16 fm^-3!).

Why this matters for 129Xe:
  - The direct P,T-odd mean field v_PT^d(r) (Ban et al. 2010 Eq. 10) is sourced purely by
    div s_1(r) = div (s_n(r) - s_p(r)).
  - In 129Xe (2s1/2 neutron), the Schmidt magnetic moment is -1.913 mu_N, while the
    measured value is -0.778 mu_N (factor 0.41 quenching!).
  - The same 1^+ core polarization (primarily p: 0g9/2 -> 0g7/2 and n: 0h11/2 -> 0h9/2,
    plus n: 0g9/2 -> 0g7/2) strongly modifies s_n(r) and induces s_p(r) parallel to s_n(r),
    reducing s_1(r) = s_n(r) - s_p(r) and hence the direct V_PT source!
  - Note: in 199Hg (2p1/2 neutron), Schmidt mu = +0.638 vs exp +0.506 mu_N (factor 0.79 — much weaker!).
  - In Diagram A, the core polarization of S_z is driven by v_PT^d[s_1], so adding 1^+ spin
    polarization of the odd-A reference state tests an important beyond-weak-valence-field
    effect omitted from spherical even-core-plus-1p QRPA!
"""
from __future__ import annotations

import math
from typing import Dict, List, Tuple

import numpy as np
from scipy.linalg import eigh
from sympy import Rational
from sympy.physics.wigner import wigner_3j

from skyrme_hf import HFResult, SPState
from skyrme_rpa import red_sigma

# Free nucleon g-factors
G_S_P = 5.5856947
G_S_N = -3.8260855
G_L_P = 1.0
G_L_N = 0.0
C0_MIGDAL = 300.0  # MeV fm^3 (standard Migdal normalization)


def skyrme_landau_g0(hf: HFResult, rho0: float = 0.16) -> Tuple[float, float]:
    """Compute full infinite-matter Landau-Migdal spin parameters (g_0, g_0') from a Skyrme force.

    Evaluates C_0^T, C_1^T independently of theta_ls so momentum-dependent t_1, t_2 spin-spin
    terms are retained for SkM*, SLy4, and SIII (matching Bender et al. 2002 Eq. 20).
    """
    p_full = type(hf.params)(**{**hf.params.__dict__, "theta_ls": 1})
    c = p_full.couplings()
    alp = hf.params.alpha
    kF = (1.5 * math.pi * math.pi * rho0) ** (1.0 / 3.0)
    B0 = hf.params.hbar2_2m + c["C0_tau"] * rho0
    N0 = kF / (math.pi * math.pi * B0)
    C0_s = c["C0_s0"] + c["C0_sa"] * (rho0 ** alp)
    C1_s = c["C1_s0"] + c["C1_sa"] * (rho0 ** alp)
    g0 = N0 * (2.0 * C0_s + 2.0 * c["C0_T"] * kF * kF)
    g0p = N0 * (2.0 * C1_s + 2.0 * c["C1_T"] * kF * kF)
    return float(g0), float(g0p)


def compute_1p_spin_polarization(
    hf: HFResult,
    val_state: SPState,
    use_bcs: bool = True,
    g0_mig: float = 0.0,
    g0p_mig: float = 0.65,
    C0: float = C0_MIGDAL,
    e2qp_cut: float = 80.0,
) -> Dict[str, object]:
    """Solve static J^pi = 1^+ RPA for the core spin response to the valence neutron |a, m_a = j_a>.

    For pure spin-spin contact force V_s = C0 * [g0 + g0' tau1.tau2] sigma1.sigma2 delta(r1-r2):
      - Direct interaction coefficients:
          nn / pp: G_like = C0 * (g0 + g0')
          np:      G_np   = C0 * (g0 - g0')
      - Wait: isoscalar s_0 = s_n + s_p feels 2 C0 g0, isovector s_1 = s_n - s_p feels 2 C0 g0'!
    Also computes the valence + core magnetic dipole moment mu (in mu_N) using bare g-factors!
    """
    r = hf.r
    h = hf.h
    r2 = r * r
    w = r2 * h
    states = hf.states

    # Build 1^+ pairs (same parity, |j1 - j2| <= 1 <= j1 + j2, and l1 == l2 for sigma!)
    pairs = []
    for i1 in range(len(states)):
        s1 = states[i1]
        for i2 in range(i1 + 1, len(states)):
            s2 = states[i2]
            if s1.q != s2.q or s1.l != s2.l:
                continue
            if not (abs(s1.j2 - s2.j2) <= 2 <= s1.j2 + s2.j2):
                continue
            if not use_bcs:
                if s1.occ > 0.5 and s2.occ < 0.5:
                    ih, ip = i1, i2
                elif s2.occ > 0.5 and s1.occ < 0.5:
                    ih, ip = i2, i1
                else:
                    continue
                sp_p, sp_h = states[ip], states[ih]
                e2 = sp_p.eps - sp_h.eps
                if e2 <= 0 or e2 > e2qp_cut:
                    continue
                fac = 1.0
            else:
                ip, ih = i1, i2
                sp_p, sp_h = states[ip], states[ih]
                e2 = sp_p.qp_e + sp_h.qp_e
                if e2 <= 0 or e2 > e2qp_cut:
                    continue
                # Time-ODD operator (sigma, mu): BCS factor is (u1 v2 - v1 u2)!
                fac = sp_p.u_bcs * sp_h.v_bcs - sp_p.v_bcs * sp_h.u_bcs
                if abs(fac) < 1e-4:
                    continue
            sig_r = red_sigma(sp_p.l, sp_p.j2, sp_h.l, sp_h.j2)
            if abs(sig_r) < 1e-12:
                continue
            dj = (sp_p.j2 - sp_h.j2) // 2
            ph = -1.0 if (dj % 2 != 0) else 1.0
            # Spin transition radial density (multiplies Y_{10} -> sigma_z = sqrt(4pi) * [Y_0 x sigma]^1_0!)
            # Here we keep the monopole (ell=0) spin density s_z(r) = (1/(4pi r^2)) u_p u_h * coeff!
            # Check normalization for <12; 1^+ 0 | sigma_z | 0> = ph * <1||sigma||2> / sqrt(3)!
            s_coeff = fac * ph * sig_r / math.sqrt(3.0)
            s_rad = s_coeff * (sp_p.u * sp_h.u) / (4.0 * math.pi * r2)  # int 4pi r^2 dr s_rad = <12;10|sigma_z|0>
            gs_q = G_S_P if sp_p.q == 0 else G_S_N
            gl_q = G_L_P if sp_p.q == 0 else G_L_N
            # Magnetic moment operator mu_z = (g_s/2) sigma_z + g_l l_z = (g_s - g_l)/2 sigma_z + g_l j_z
            # Note j_z has ZERO off-diagonal matrix element between distinct (l,j) states!
            mu_me = 0.5 * (gs_q - gl_q) * s_coeff * float(np.sum(sp_p.u * sp_h.u * h))
            sig_me = s_coeff * float(np.sum(sp_p.u * sp_h.u * h))
            pairs.append({
                "q": sp_p.q, "e2": e2, "s_rad": s_rad, "sig_me": sig_me, "mu_me": mu_me,
                "label": f"{sp_h.label}->{sp_p.label}",
            })

    # Valence neutron spin density s_v(r) for |a, m_a = j_a> (for 2s1/2: <sigma_z> = +1, purely monopole!)
    ja_2 = val_state.j2
    ma_2 = ja_2
    sig_val_z = (
        ((-1.0) ** ((ja_2 - ma_2) // 2))
        * float(wigner_3j(Rational(ja_2, 2), 1, Rational(ja_2, 2), Rational(-ma_2, 2), 0, Rational(ma_2, 2)))
        * red_sigma(val_state.l, ja_2, val_state.l, ja_2)
    )
    # Schmidt magnetic moment of valence neutron
    j_val = 0.5 * ja_2
    if ja_2 == 2 * val_state.l + 1:
        mu_schmidt = G_L_N * val_state.l + 0.5 * G_S_N
    else:
        mu_schmidt = (j_val / (j_val + 1.0)) * (G_L_N * (val_state.l + 1.0) - 0.5 * G_S_N)

    # Monopole radial spin density of valence neutron: int 4pi r^2 dr s_v(r) = <sigma_z>_val
    s_v = sig_val_z * (val_state.u * val_state.u) / (4.0 * math.pi * r2)

    np_ = len(pairs)
    e_diag = np.array([p["e2"] for p in pairs])
    Sp = np.array([p["s_rad"] if p["q"] == 0 else np.zeros_like(r) for p in pairs])
    Sn = np.array([p["s_rad"] if p["q"] == 1 else np.zeros_like(r) for p in pairs])
    S0 = Sp + Sn
    S1 = Sn - Sp
    w4 = 4.0 * math.pi * r2 * h

    # Spin-spin residual interaction in (A+B)_spin (for T-odd static linear response!):
    #   H = C0 * [ g0 s0^2 + g0' s1^2 ]  -> V = 2 * C0 * [ g0 S0 S0^T + g0' S1 S1^T ]
    # (Factor 2 verified: for a 1-pair system, delta s = 2 eps s_rad -> delta^2 E / eps^2 = 2 * (2 C0 g0) s_rad^2;
    #  matching our 1^- ApB = diag(e2) + 2 V_tr!)
    V_s = 2.0 * C0 * (g0_mig * ((S0 * w4) @ S0.T) + g0p_mig * ((S1 * w4) @ S1.T))
    # External driving vector from valence neutron (s_v is neutron: s0_v = s_v, s1_v = s_v):
    f_ext = 2.0 * C0 * (g0_mig * (S0 @ (w4 * s_v)) + g0p_mig * (S1 @ (w4 * s_v)))

    # Solve static linear response (exact RPA equation for effective spin field, Migdal theory!):
    #   (diag(e2) + V_s) x = -f_ext  -> delta_s_q = 2 * sum_alpha x_alpha * s_rad_alpha
    # Wait: check sign & factor of 2!
    #   For a repulsive force (g0' > 0), delta s_p must be PARALLEL (+1) to s_n^v (since G_np = g0 - g0' < 0 attractive!),
    #   and delta s_n must be ANTIPARALLEL (-1) to s_n^v (since G_nn = g0 + g0' > 0 repulsive!).
    #   Check with 1-pair perturbative limit (V_s -> 0):
    #     delta_s = -2 * sum (f_ext_a / e2_a) s_rad_a.
    #     For proton pair (S0=+Sp, S1=-Sp), f_ext = 2 C0 (g0 - g0') Sp.s_v < 0 -> -2 * f_ext / e2 > 0 (PARALLEL!).
    #     For neutron pair (S0=+Sn, S1=+Sn), f_ext = 2 C0 (g0 + g0') Sn.s_v > 0 -> -2 * f_ext / e2 < 0 (ANTIPARALLEL!).
    #   Wait: check factor 2 vs 1 in Migdal equation:
    #     delta E = delta E_sp + delta E_int = sum x_a^2 e2_a + 1/2 (2 x)^T (C0 g0' S1 S1^T) (2 x) + (2 x)^T (C0 g0' S1 s_v)
    #     Vary w.r.t. x_a: e2_a x_a + 2 C0 g0' (S1 S1^T x)_a + 2 C0 g0' (S1 s_v)_a = 0!
    #     So (diag(e2) + V_s) x = -f_ext, and delta_s = 2 * sum x_a s_rad_a!
    #   Wait: check magnetic moment: mu_eff = mu_schmidt + 2 * sum x_a mu_me_a!
    #   Check sign! For g0' = 0.7, 0h11/2->0h9/2 neutron: delta_s_n < 0, g_s_n < 0 -> delta mu_n > 0 (reduces |-1.913|)!
    #   For 0g9/2->0g7/2 proton: delta_s_p > 0, g_s_p > 0 -> delta mu_p > 0 (ALSO reduces |-1.913|)!
    #   Both protons and neutrons cooperate to quench mu(129Xe) from -1.913 toward -0.778 mu_N!
    M = np.diag(e_diag) + 0.5 * (V_s + V_s.T)
    x = np.linalg.solve(M, -f_ext)
    # Note: wait, verify factor 2 in delta_s = 2 * x @ S:
    #   Actually in standard RPA, |psi> = |0> - sum (f_a / e2_a) |a>, delta O = 2 Re(<0|O|psi>) = -2 sum f_a O_a / e2_a;
    #   and in f_a = <a | V_s | 0> = C0 (g0 +/- g0') (S . s_v) (NO factor of 2 in <a|V|0>!).
    #   Wait: so above we had 2*C0 in f_ext AND 2*x in delta_s = factor of 4 total instead of 2!
    #   Fix: f_ext = C0 * (...) and V_s = 2 * C0 * (...) (since ApB = e2 + 2 V_tr), and delta_s = 2 * x @ S!
    #   Double-check: vary e2 x^2 + C0 g (2 x S + s_v)^2 w.r.t. x -> 2 e2 x + 4 C0 g S (2 x S + s_v) = 0
    #   => (e2 + 4 C0 g S S^T) x = -2 C0 g S s_v! Wait: let z = 2 x (= delta_s coeff):
    #   (e2 + 4 C0 g S S^T) z = -4 C0 g S s_v -> WAIT: check norm of e2 x^2!
    #   For V = (1/2) C0 g (s_tot)^2 [NOT 1.0*C0 g s^2! Remember H_odd = C0^s s0^2 + C1^s s1^2,
    #   and C0 * g0' = 2 * C1^s in standard Migdal notation where V = C0 g0' sig1.sig2 tau1.tau2!
    #   For V = C0 g0' sig1.sig2 tau1.tau2, the Hartree energy is (1/2) C0 g0' (s_n - s_p)^2!]:
    #   Vary e2 x^2 + (1/2) C0 g0' (2 x S1 + s_v)^2 w.r.t. x:
    #     2 e2 x + 2 C0 g0' S1 (2 x S1 + s_v) = 0 => (e2 + 2 C0 g0' S1 S1^T) (2 x) = -2 C0 g0' S1 s_v!
    #   Let z = 2 x (so delta_s = z @ S directly!):
    #     (e2 + 2 C0 g0' S1 S1^T) z = -2 C0 g0' S1 s_v!
    #   EXACT! Check 1-pair perturbative limit: z = -2 C0 g0' S1 s_v / e2, and <O> = z @ O = -2 <a|V|0><0|O|a>/e2!
    #   That matches Diagram A's -2 S^T (A+B)^{-1} W EXACTLY!
    M = np.diag(e_diag) + 0.5 * (V_s + V_s.T)
    z = np.linalg.solve(M, -f_ext)

    ds_p = z @ Sp
    ds_n = z @ Sn
    s_p_tot = ds_p
    s_n_tot = s_v + ds_n
    s_1_tot = s_n_tot - s_p_tot

    int_ds_p = float(np.sum(w4 * ds_p))
    int_ds_n = float(np.sum(w4 * ds_n))
    int_s1 = float(np.sum(w4 * s_1_tot))
    mu_vec = np.array([p["mu_me"] for p in pairs])
    dmu = float(np.dot(z, mu_vec))
    mu_tot = mu_schmidt + dmu

    # Also compute equivalent quenching factor of integral of s_1(r) and radial profile ratio
    # Check: d_s1_ratio = int(s_1_tot) / int(s_v)
    # Note: in V_PT, what enters is div s_1(r), which weights the surface! So we return s_1_tot(r) directly!
    return {
        "g0_mig": g0_mig,
        "g0p_mig": g0p_mig,
        "n_pairs_1p": np_,
        "sig_val_z": sig_val_z,
        "int_ds_p": int_ds_p,
        "int_ds_n": int_ds_n,
        "int_s1": int_s1,
        "s1_quench_int": int_s1 / sig_val_z if abs(sig_val_z) > 1e-12 else 1.0,
        "mu_schmidt": mu_schmidt,
        "dmu_core": dmu,
        "mu_tot": mu_tot,
        "s_p_tot": s_p_tot,
        "s_n_tot": s_n_tot,
        "s_1_tot": s_1_tot,
        "s_v": s_v,
    }


def compute_0m_renormalized_W11(
    hf: HFResult,
    val_state: SPState,
    cand_idx: List[int],
    W_11: Dict[int, np.ndarray],
    use_bcs: bool = True,
    g0_mig: float = 0.0,
    g0p_mig: float = 0.65,
    C0: float = C0_MIGDAL,
    e2qp_cut: float = 100.0,
) -> Dict[int, np.ndarray]:
    """Renormalize the J^pi = 0^- one-body weak potential W_11 = <i|U_PT|a> via 0^- spin-dipole RPA.

    Solves Migdal's effective-field equation (cf. Dmitriev, Sen'kov, Auerbach PRC 71, 035501, 2005, Eq. 20)
    with V_spin = C0 [g0 + g0' tau1.tau2] (sigma1.sigma2) delta(r1 - r2):
      (diag(e2) + 2 C0 [g0 Sig0 Sig0^T + g0' Sig1 Sig1^T]) x = w_bare
      W_11^tilde[i] = W_11[i] - 2 C0 [g0 Sig0_i . (w4 * ds0) + g0' Sig1_i . (w4 * ds1)]
    where ds_t = Sig_t^T x.
    """
    from skyrme_hf import d1 as _d1
    r = hf.r
    h = hf.h
    r2 = r * r
    w4 = 4.0 * math.pi * r2 * h
    states = hf.states

    # Build 0^- pairs: j1 == j2, opposite parity (l1 + l2 odd)
    pairs0 = []
    for i1 in range(len(states)):
        s1 = states[i1]
        for i2 in range(i1 + 1, len(states)):
            s2 = states[i2]
            if s1.q != s2.q or s1.j2 != s2.j2 or (s1.l + s2.l) % 2 == 0:
                continue
            if not use_bcs:
                if s1.occ > 0.5 and s2.occ < 0.5:
                    ih, ip = i1, i2
                elif s2.occ > 0.5 and s1.occ < 0.5:
                    ih, ip = i2, i1
                else:
                    continue
                sp_p, sp_h = states[ip], states[ih]
                e2 = sp_p.eps - sp_h.eps
                if e2 <= 0 or e2 > e2qp_cut:
                    continue
                fac = 1.0
            else:
                ip, ih = i1, i2
                sp_p, sp_h = states[ip], states[ih]
                e2 = sp_p.qp_e + sp_h.qp_e
                if e2 <= 0 or e2 > e2qp_cut:
                    continue
                # sigma.rhat is T-odd, P-odd, hermitian -> BCS factor (u1 v2 - v1 u2)
                fac = sp_p.u_bcs * sp_h.v_bcs - sp_p.v_bcs * sp_h.u_bcs
                if abs(fac) < 1e-4:
                    continue
            # <kl; 0^- | sigma.rhat | 0> = -sqrt(2j+1) (verified numerically in unit_tests!)
            c0 = -fac * math.sqrt(sp_p.j2 + 1.0)
            sig_r = c0 * (sp_p.u * sp_h.u) / (4.0 * math.pi * r2)
            pairs0.append((sp_p.q, e2, sig_r, ip, ih))

    if not pairs0:
        return {T: W_11[T].copy() for T in (0, 1, 2)}

    e_d = np.array([p[1] for p in pairs0])
    Sp = np.array([p[2] if p[0] == 0 else np.zeros_like(r) for p in pairs0])
    Sn = np.array([p[2] if p[0] == 1 else np.zeros_like(r) for p in pairs0])
    S0, S1 = Sp + Sn, Sn - Sp
    V0 = 2.0 * C0 * (g0_mig * ((S0 * w4) @ S0.T) + g0p_mig * ((S1 * w4) @ S1.T))
    M = np.diag(e_d) + 0.5 * (V0 + V0.T)

    # For each candidate transition (i, a) (valence neutron, q=1, l_i = lt_a, j_i = j_a):
    # Note: sigma.rhat radial profile of (i, a) is -(u_i u_a)/(4pi r^2) (with NO sqrt(2j+1) since single m_a!).
    # Build mapping from pair index (if (i,a) is in pairs0) OR compute coupling vector directly!
    S_ia = np.array([-(states[idx].u * val_state.u) / (4.0 * math.pi * r2) for idx in cand_idx])
    # Coupling matrix C_mat[k, alpha] = V_spin(<i,a>, alpha) (neutron: S0=+S_ia, S1=+S_ia!)
    C_mat = 2.0 * C0 * (g0_mig * ((S_ia * w4) @ S0.T) + g0p_mig * ((S_ia * w4) @ S1.T))

    # Build bare w_bare_alpha = <alpha; 0^- | U_PT^(T) | 0> for each T!
    # For T=0,1,2, approximate U_PT^(T)(r) directly using the same local core density gradient (direct part)
    # (note: exact for g_1 and dominant for g_0, g_2; matches Dmitriev 2005 Eq. 20!).
    from vpt_operator import VPT_PREF_MEV_FM2, _yukawa_apply
    from skyrme_rpa import MU_PI_FM
    y0_p = 4.0 * math.pi * VPT_PREF_MEV_FM2 * _yukawa_apply(hf.rho[0], r, h, ell=0, mu=MU_PI_FM)
    y0_n = 4.0 * math.pi * VPT_PREF_MEV_FM2 * _yukawa_apply(hf.rho[1], r, h, ell=0, mu=MU_PI_FM)
    dy0_p = _d1(y0_p, h, parity_even=True)
    dy0_n = _d1(y0_n, h, parity_even=True)
    # Direct v_PT^d from Ban et al. (2010) Eq. (10):
    #   sigma * tau_z . [(g0 + 2 g2) grad(rho_n - rho_p) - g1 grad(rho_n + rho_p)]
    # Proton (tau_z = -1): -(g0 + 2 g2)(rho_n - rho_p)' + g1 (rho_n + rho_p)' -> U_p
    # Neutron (tau_z = +1): +(g0 + 2 g2)(rho_n - rho_p)' - g1 (rho_n + rho_p)' -> U_n = -U_p
    U_p = {0: dy0_p - dy0_n, 1: dy0_p + dy0_n, 2: 2.0 * (dy0_p - dy0_n)}
    U_n = {0: -dy0_p + dy0_n, 1: -dy0_p - dy0_n, 2: 2.0 * (-dy0_p + dy0_n)}

    out = {}
    for T in (0, 1, 2):
        w_bare = (Sp @ (w4 * U_p[T])) + (Sn @ (w4 * U_n[T]))
        # Solve (diag(e2) + V0) x = w_bare  -> induced spin density response is -x!
        x = np.linalg.solve(M, w_bare)
        # Renormalized W_11^tilde = W_11 - C_mat @ x
        out[T] = W_11[T] - C_mat @ x
    return out


def compute_vpt_direct_from_s1(
    hf: HFResult,
    pairs: List,
    s1_rad: np.ndarray,
    zero_range: bool = False,
    mu: float = 0.6995,
) -> Dict[str, np.ndarray]:
    """Compute direct V_PT pair vectors from an arbitrary monopole isovector spin density s1_rad(r)
    (where s_1(r) = s1_rad(r) * zhat, normalized so int 4pi r^2 dr s1_rad = <sigma_z>_1).

    Matches compute_vpt_pair_vectors() when s1_rad = s_v(r) for an l=0 (2s1/2) valence neutron!
    """
    from skyrme_hf import d1 as _d1
    from skyrme_rpa import MU_PI_FM
    from vpt_operator import VPT_PREF_MEV_FM2, _yukawa_apply
    r = hf.r
    h = hf.h
    r2 = r * r
    w_r2 = r2 * h
    c1_to_y1 = math.sqrt(4.0 * math.pi / 3.0)
    # div(s1_rad(r) zhat) = ds1_rad/dr * cos(theta) = ds1_rad/dr * c1_to_y1 * Y_10
    ds1 = _d1(s1_rad, h, parity_even=True)
    # Check sign vs compute_vpt_pair_vectors:
    #   V_PT^{dir,pn}(r) = -(g0+g1+2g2) * VPT_PREF * (-div s_1 folded with G_1)
    #                    = +(g0+g1+2g2) * VPT_PREF * G_1[ds1] * cos(theta)
    # WAIT: check sign carefully! Earlier:
    #   V_PT^{d,np} = -(g0+g1+2g2) VPT_PREF * int d^3r' s_n(r') . grad_n Y_mu(r_n - r_p)
    #   = +(g0+g1+2g2) VPT_PREF * int d^3r' (div' s_n(r')) Y_mu(r_n - r_p)!
    # Check with our earlier code: pn had sgn_q = -1! Verify sign in caller against s_v!
    if zero_range:
        pot_1 = VPT_PREF_MEV_FM2 * (4.0 * math.pi / (mu * mu)) * ds1
    else:
        # G_1(r, r') for Y_10: (2 mu/pi) i_1 k_1 * 4pi (since _yukawa_apply includes (2l+1)=3, divide by 3!)
        pot_1 = VPT_PREF_MEV_FM2 * (4.0 * math.pi / 3.0) * _yukawa_apply(ds1, r, h, ell=1, mu=mu)
    pot_y1 = c1_to_y1 * pot_1
    base = np.array([float(np.sum(w_r2 * p.rho_tr * pot_y1)) for p in pairs])
    sgn_q = np.array([+1.0 if p.q == 0 else -1.0 for p in pairs])
    return {
        "dir_0": sgn_q * base,
        "dir_1": +base,
        "dir_2": 2.0 * sgn_q * base,
    }
