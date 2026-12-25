#!/usr/bin/env python3
"""
Symbolic and high-precision numerical verification of:
1. Exact 2x2 tensor Ioffe-Larkin thermoelectric composition rules
   (both j_f = -j_h and j_ftilde = j_h conventions).
2. Onsager reciprocity, Ettingshausen/Nernst-Peltier consistency,
   open-circuit thermal conductivity additivity, and limiting cases.
3. Contact boundary conditions (mu_e = mu_h + mu_f), parallel edge shunt,
   and finite voltmeter input impedance.
4. Two-fluid Boltzmann mutual friction / spinon-drag onto activated holons.
5. Exact Kubo-Bastin-Streda conductivity/thermoelectric formulas for
   Landau-quantized 2D fermions (Lorentzian constant-Gamma and SCBA).
"""
import json
import numpy as np
import sympy as sp
from scipy import integrate

# ---------------------------------------------------------------------------
# 1. Exact 2x2 matrix algebra verification (numerical with generic matrices)
# ---------------------------------------------------------------------------
def make_onsager_pair(rng):
    """Create generic anisotropic 2x2 matrices satisfying M(B)^T = M(-B)."""
    s_sym = np.array([[rng.uniform(0.5, 3.0), rng.uniform(-0.3, 0.3)],
                      [rng.uniform(-0.3, 0.3), rng.uniform(0.5, 3.0)]])
    s_sym = 0.5 * (s_sym + s_sym.T) + 2.0 * np.eye(2)
    s_anti = rng.uniform(-1.5, 1.5) * np.array([[0.0, 1.0], [-1.0, 0.0]])
    return s_sym + s_anti, s_sym - s_anti  # M(+B), M(-B)


def compose_il(sh, sf, ah, af, ap_h, ap_f, kb_h, kb_f, T):
    """
    Hole-spinon convention: j_h = j_f = j,
      j_h = sh (E - e) + ah (-grad T),   j_f = sf e + af (-grad T)
      jQ_h = T ap_h (E - e) + kb_h (-grad T), jQ_f = T ap_f e + kb_f (-grad T)
    Returns (sigma, rho, alpha, alpha_prime, S, kappa_bar, kappa, Pi).
    """
    inv_sum = np.linalg.inv(sh + sf)
    sigma = sf @ inv_sum @ sh
    rho = np.linalg.inv(sigma)
    alpha = sf @ inv_sum @ ah + sh @ inv_sum @ af
    alpha_p = (ap_h @ rh_p_dummy if False else None)
    rh = np.linalg.inv(sh)
    rf = np.linalg.inv(sf)
    alpha_p = (ap_h @ rh + ap_f @ rf) @ sigma
    S = rho @ alpha
    kappa_bar = kb_h + kb_f - T * (ap_h - ap_f) @ inv_sum @ (ah - af)
    kappa = kappa_bar - T * alpha_p @ rho @ alpha
    Pi = T * alpha_p @ rho
    return sigma, rho, alpha, alpha_p, S, kappa_bar, kappa, Pi


def test_il_identities():
    rng = np.random.default_rng(42)
    T = 2.0
    sh_p, sh_m = make_onsager_pair(rng)
    sf_p, sf_m = make_onsager_pair(rng)
    # ah, af need not be symmetric in B; Onsager relates ap(B) = a(-B)^T
    ah_p = rng.normal(size=(2, 2))
    ah_m = rng.normal(size=(2, 2))
    aph_p, aph_m = ah_m.T, ah_p.T
    af_p = rng.normal(size=(2, 2))
    af_m = rng.normal(size=(2, 2))
    apf_p, apf_m = af_m.T, af_p.T
    kbh_p, kbh_m = make_onsager_pair(rng)
    kbh_p += 10.0 * np.eye(2); kbh_m += 10.0 * np.eye(2)
    kbf_p, kbf_m = make_onsager_pair(rng)
    kbf_p += 10.0 * np.eye(2); kbf_m += 10.0 * np.eye(2)

    p = compose_il(sh_p, sf_p, ah_p, af_p, aph_p, apf_p, kbh_p, kbf_p, T)
    m = compose_il(sh_m, sf_m, ah_m, af_m, aph_m, apf_m, kbh_m, kbf_m, T)
    sig_p, rho_p, a_p, ap_p, S_p, kb_p, k_p, Pi_p = p
    sig_m, rho_m, a_m, ap_m, S_m, kb_m, k_m, Pi_m = m

    rh_p, rf_p = np.linalg.inv(sh_p), np.linalg.inv(sf_p)
    Sh_p, Sf_p = rh_p @ ah_p, rf_p @ af_p
    kh_p = kbh_p - T * aph_p @ rh_p @ ah_p
    kf_p = kbf_p - T * apf_p @ rf_p @ af_p

    # Exact checks
    errs = {
        "rho_sum": float(np.max(np.abs(rho_p - (rh_p + rf_p)))),
        "alpha_rule": float(np.max(np.abs(a_p - sig_p @ (rh_p @ ah_p + rf_p @ af_p)))),
        "S_sum": float(np.max(np.abs(S_p - (Sh_p + Sf_p)))),
        "kappa_sum": float(np.max(np.abs(k_p - (kh_p + kf_p)))),
        "onsager_sigma": float(np.max(np.abs(sig_p.T - sig_m))),
        "onsager_alpha": float(np.max(np.abs(ap_p - a_m.T))),
        "onsager_kappa_bar": float(np.max(np.abs(kb_p.T - kb_m))),
        "onsager_kappa": float(np.max(np.abs(k_p.T - k_m))),
        "kelvin_pi_S": float(np.max(np.abs(Pi_p - T * S_m.T))),
    }
    # Verify slave-boson convention j_h + j_f = 0 gives S = S_h - S_f_sb
    # Under j_f_sb = -j_f_hole, sf_sb = sf (same sign, e_sb = -e), af_sb = -af
    af_sb = -af_p
    inv_sum = np.linalg.inv(sh_p + sf_p)
    a_sb = sf_p @ inv_sum @ ah_p - sh_p @ inv_sum @ af_sb
    S_sb = np.linalg.inv(sig_p) @ a_sb
    errs["sb_convention_S"] = float(np.max(np.abs(S_sb - (Sh_p - rf_p @ af_sb))))
    errs["sb_matches_hole"] = float(np.max(np.abs(S_sb - S_p)))

    # Verify metallic (holon-condensed) limit: sh -> inf * I
    sh_inf = 1e12 * np.eye(2)
    ah_fin = ah_p
    sig_lim, rho_lim, a_lim, _, S_lim, _, k_lim, _ = compose_il(
        sh_inf, sf_p, ah_fin, af_p, aph_p, apf_p, kbh_p, kbf_p, T
    )
    errs["metal_limit_sigma"] = float(np.max(np.abs(sig_lim - sf_p)))
    errs["metal_limit_S"] = float(np.max(np.abs(S_lim - Sf_p)))

    # Verify insulating (holon-gapped) limit: sh = eps * sh_0 with eps = 1e-6
    eps = 1e-6
    sh_gap = eps * sh_p
    ah_gap = eps * ah_p  # keeps S_h = O(1) fixed (e.g. Delta/eT)!
    sig_g, rho_g, a_g, _, S_g, _, k_g, _ = compose_il(
        sh_gap, sf_p, ah_gap, af_p, eps * aph_p, apf_p, eps * kbh_p, kbf_p, T
    )
    errs["ins_limit_S_exact"] = float(np.max(np.abs(S_g - (Sh_p + Sf_p))))
    errs["ins_limit_alpha_approx"] = float(np.max(np.abs(a_g - (ah_gap + sh_gap @ Sf_p))))
    errs["ins_limit_kappa_spinon"] = float(np.max(np.abs(k_g - kf_p)))

    # Verify direct Boltzmann drag: E_h - e = r_h j_h + r_hf j_f + S_h grad T,
    # e = r_fh j_h + r_f j_f + S_f grad T; open circuit j_h = j_f = 0 => E = (S_h + S_f) grad T
    # Verify also spinon-drag onto mobile holons with rate gamma_hf
    # SymPy solve:
    #   n_h * e * E_h - m_h n_h gamma_h v_h - m_h n_h gamma_hf (v_h - v_f) = 0
    #   n_f * e * e_f - m_f n_f gamma_f v_f - m_f n_f gamma_fh (v_f - v_h) + s_f (-gradT) = 0
    # Momentum conservation: m_h n_h gamma_hf = m_f n_f gamma_fh = Lambda
    e_s, nh, nf, mh, mf, gh, gf, ghf, gfh, sf_ent, dT, Lam = sp.symbols(
        'e n_h n_f m_h m_f gamma_h gamma_f gamma_hf gamma_fh s_f dT Lambda',
        positive=True
    )
    Eh, Ef, vh, vf = sp.symbols('E_h E_f v_h v_f', real=True)
    # In open circuit j = e n_h v_h = e n_f v_f = 0 => v_h = 0, v_f = 0!
    eq1 = nh * e_s * Eh - mh * nh * gh * vh - Lam * (vh - vf)
    eq2 = nf * e_s * Ef - mf * nf * gf * vf - Lam * (vf - vh) - sf_ent * dT
    sol_oc = sp.solve([eq1.subs({vh: 0, vf: 0}), eq2.subs({vh: 0, vf: 0})], [Eh, Ef])
    S_oc = sp.simplify((sol_oc[Eh] + sol_oc[Ef]) / dT)
    assert sp.simplify(S_oc - sf_ent / (e_s * nf)) == 0, f"Unexpected S_oc={S_oc}"

    # Now consider *non-zero counterflow* when spinon thermal current is NOT zero!
    # E.g. two-fluid holon gas (mobile activated density n_hm << n_f) where v_hm = 0
    # in open circuit, while spinons have finite heat flux q_f = T s_f v_f => v_f != 0!
    # Gauge constraint applies to TOTAL n_h v_h = n_f v_f, NOT to v_hm if localized holons don't move,
    # so instead suppose spinons carry heat via quasiparticle momentum P_f while n_f v_f = 0
    # (only possible for a two-band/uncompensated or diffusive energy current, or phonon drag):
    # Specifically, if mobile holons (density n_hm, j_hm = 0) scatter off drifting spinons
    # (effective drift u_f = kappa_f (-dT) / (T c_f v_f) ~ -tau_f (s_f / (m_f n_f)) dT):
    uf = sp.symbols('u_f')
    # Force balance on mobile holon at j_hm = 0 (v_hm = 0):
    # n_hm e E_h = Lambda_hm * u_f, where Lambda_hm = m_hm n_hm gamma_hm_f = m_f n_f gamma_f_hm
    nhm, mhm, ghmf, gfhm = sp.symbols('n_hm m_hm gamma_hmf gamma_fhm', positive=True)
    S_drag = sp.simplify((mhm * nhm * ghmf * uf) / (nhm * e_s * dT))
    # Replace m_hm n_hm g_hmf = m_f n_f g_fhm and u_f = (s_f / (m_f n_f g_f)) dT:
    S_drag_bound = sp.simplify(
        S_drag.subs(mhm * ghmf, mf * nf * gfhm / nhm).subs(uf, sf_ent * dT / (mf * nf * gf))
    )
    assert sp.simplify(S_drag_bound - (sf_ent / (e_s * nhm)) * (gfhm / gf)) == 0
    # Wait! In the relation above, m_hm * g_hmf = (m_f n_f / n_hm) * g_fhm, so:
    # g_fhm / g_f <= 1 (since g_f >= g_fhm) and g_fhm = (n_hm / n_f) * (m_hm / m_f) * g_hmf,
    # hence S_drag = (s_f / (e n_f)) * (m_hm g_hmf) / (m_f g_f) — bounded by s_f/(e n_f) * (g_fhm/g_f) * (n_f/n_hm)!
    # Check: if n_hm << n_f and g_fhm = g_f_imp + g_fhm << g_f_imp, then g_fhm / n_hm = const * sigma_cross,
    # so S_drag = (s_f / (e n_f)) * (tau_f / tau_hmf) * (m_hm / m_f) — independent of n_hm when tau_hmf fixed!
    S_drag_alt = sp.simplify(S_drag.subs(uf, sf_ent * dT / (mf * nf * gf)))

    # Edge shunt in parallel with bulk: j = sigma_b E + alpha_b (-dT) + sigma_e E + alpha_e (-dT)
    # Check open circuit: S_tot = (sigma_b + sigma_e)^(-1) (sigma_b S_b + sigma_e S_e)
    Gb, Ge, Sb, Se, Zin = sp.symbols('G_b G_e S_b S_e Z_in', positive=True)
    # Measured voltage across finite voltmeter impedance Z_in:
    # (G_b + G_e + 1/Z_in) V_meas = (G_b S_b + G_e S_e) dT
    S_meas_expr = (Gb * Sb + Ge * Se) / (Gb + Ge + 1 / Zin)

    # Verify Kelvin-Maxwell gauge stiffness identity symbolically
    # f(n, T, B, b) = f_f(n, T, b) + f_h(n, T, B - b)
    # For quadratic f_f = a(n,T) + 0.5 chi_f(n,T) b^2, f_h = c(n,T) + 0.5 chi_h(n,T) (B - b)^2
    a_nt = sp.Function('a')
    c_nt = sp.Function('c')
    cf_nt = sp.Function('chi_f')
    ch_nt = sp.Function('chi_h')
    n_s, T_s, B_s, b_s = sp.symbols('n T B b', real=True)
    f_tot_b = a_nt(n_s, T_s) + c_nt(n_s, T_s) + sp.Rational(1, 2) * cf_nt(n_s, T_s) * b_s**2 \
              + sp.Rational(1, 2) * ch_nt(n_s, T_s) * (B_s - b_s)**2
    b_star = ch_nt(n_s, T_s) * B_s / (cf_nt(n_s, T_s) + ch_nt(n_s, T_s))
    f_opt = f_tot_b.subs(b_s, b_star)
    # Direct Kelvin thermopower = -(1/e) d^2 f_opt / (dT dn)
    S_K_direct = -sp.diff(f_opt, n_s, T_s)
    # Sum of fixed-b contributions + stiffness term:
    S_K_h_fixed = -sp.diff(f_tot_b.subs(b_s, sp.Symbol('b_fix')), n_s, T_s).subs(sp.Symbol('b_fix'), b_star)
    # Wait: separate f_h and f_f at fixed b:
    d2f_db2 = sp.diff(f_tot_b, b_s, 2).subs(b_s, b_star)
    stiff_term = d2f_db2 * sp.diff(b_star, T_s) * sp.diff(b_star, n_s)
    kelvin_diff = sp.simplify(S_K_direct - (S_K_h_fixed + stiff_term))
    # Check sign! d/dT (df/dn |_b) = d^2f/(dT dn)|_b + (d^2f/(dn db)) (db/dT).
    # And df/db = 0 => d^2f/(db dn) + (d^2f/db^2)(db/dn) = 0 => d^2f/(dn db) = -(d^2f/db^2)(db/dn).
    # So -(d/dT)(df_opt/dn) = -(d^2f/(dT dn)|_b) + (d^2f/db^2)(db/dT)(db/dn)!
    assert kelvin_diff == 0, f"Kelvin identity failed: {kelvin_diff}"

    return {
        "matrix_errors": errs,
        "drag_open_circuit_no_counterflow": str(S_oc),
        "drag_mobile_holon_formula": str(S_drag_alt),
        "drag_mobile_holon_ratio_form": str(S_drag_bound),
        "edge_and_impedance_shunt": str(S_meas_expr),
        "kelvin_gauge_stiffness_identity_diff": str(kelvin_diff),
    }


# ---------------------------------------------------------------------------
# 2. Exact Kubo-Bastin-Streda verification for Landau-quantized 2D fermions
# ---------------------------------------------------------------------------
def sigma_lorentzian(E, hbar_wc, Gamma, n_max):
    """
    Exact per-spin zero-T conductivity (in units of e^2/h) for a 2D parabolic band
    with constant retarded self-energy Sigma^R = -i*Gamma:
      sigma_xx(E) = (hbar_wc^2 / pi) sum_{n=0}^{n_max-1} (n+1) Gamma^2 / ([(E-E_n)^2+Gamma^2][(E-E_{n+1})^2+Gamma^2])
      sigma_xy(E) = sigma_xy^I(E) + sigma_xy^II(E)
    where Smrcka-Streda (1977) gives:
      sigma_xy^II(E) = sum_{n=0}^{n_max} [1/2 + (1/pi) atan((E-E_n)/Gamma)] - (E-E_n)/hbar_wc?
    Let's derive sigma_xy^II carefully!
      n(E) = (eB/h) sum_{n=0}^{inf} [1/2 + (1/pi) atan((E-E_n)/Gamma)]
      d n(E) / dB = (e/h) sum [1/2 + (1/pi) atan(x_n)] - (eB/h) sum (1/pi) (Gamma / ((E-E_n)^2+Gamma^2)) * (dE_n/dB)
    where dE_n / dB = E_n / B = (n + 1/2) hbar_wc / B.
    And sigma_xy^I(E) (Bastin-Kubo-Streda Fermi surface term, Smrcka-Streda 1977 Eq. 28):
      In units of e^2/h,
      sigma_xy^I(E) = (hbar_wc / pi) sum_{n=0}^{n_max-1} (n+1) [
         Gamma (E - E_{n+1}) / ([(E-E_n)^2+Gamma^2][(E-E_{n+1})^2+Gamma^2])  ...
      ]
    Let's check directly from the trace formula!
      v_x = sqrt(wc/2m) (a + a^dag), v_y = -i sqrt(wc/2m) (a - a^dag).
      <n|v_x|n+1><n+1|v_y|n> = i (wc/2m)(n+1)
      <n+1|v_x|n><n|v_y|n+1> = -i (wc/2m)(n+1)
      Re sum_{a,b} <a|v_x|b><b|v_y|a> (G^R_a - G^A_a) G^A_b ...
      Let's compute Kubo-Streda I:
      sigma_xy^I = (e^2 hbar / (2 pi l_B^2)) * (1/(2 pi)) * Tr[ v_x (G^R - G^A) v_y G^A - v_x G^R v_y (G^R - G^A) ] * (-1/2)
      Wait: exact Streda (1982) J. Phys. C 15, L717 Eq. (6):
      sigma_xy^I = (i e^2 hbar / (4 pi A)) Tr[ v_x G^R v_y (G^R - G^A) - v_x (G^R - G^A) v_y G^A ]
      Evaluate the trace over (a,b) = (n, n+1) and (n+1, n):
        For (a=n, b=n+1): M_{ab} = +i c (n+1), for (a=n+1, b=n): M_{ba} = -i c (n+1), where c = hbar_wc/(2m).
        (G^R_a - G^A_a) = -2 i Gamma / D_a, where D_a = (E-E_a)^2 + Gamma^2.
        G^R_b = (x_b - i Gamma)/D_b, G^A_b = (x_b + i Gamma)/D_b, x_b = E - E_b.
        Sum over both orders of (n, n+1):
        i M_{n,n+1} [ G^R_{n+1}(-2iG/D_n) - (-2iG/D_{n+1}) G^A_n ] + (n <-> n+1 with M_{n+1,n} = -M_{n,n+1})
        Notice (i M_{n,n+1})(-2iG) = +2 i c (n+1) G? Wait: i * i * (-2i) = +2i, need REAL!
        Check Streda sign: sigma_xy^I = (e^2 hbar / (4 pi A)) Tr[ v_x G^R v_y G^A - v_x G^A v_y G^R ]
        Since G^R_b G^A_a - G^A_b G^R_a = 2 i Im(G^R_b G^A_a) = 2 i Gamma (x_b - x_a) / (D_a D_b),
        wait: x_b - x_a = (E - E_{n+1}) - (E - E_n) = -hbar_wc!
        Multiply by M_{ab} = +i c (n+1): M_{ab} * 2 i Gamma (-hbar_wc) = +2 c hbar_wc (n+1) Gamma / (D_a D_b) — that's symmetric in (a,b) (gives +2), which is proportional to sigma_xx!!
    """
    n = np.arange(n_max, dtype=np.float64)
    En = hbar_wc * (n + 0.5)
    xn = E - En
    Dn = xn * xn + Gamma * Gamma

    # Longitudinal (exact Kubo-Greenwood, verified Drude limit)
    sxx = (hbar_wc**2 / np.pi) * np.sum((n[:-1] + 1.0) * Gamma**2 / (Dn[:-1] * Dn[1:]))

    # Hall: Streda I = (1 / pi) * hbar_wc^2 * sum_{n} (n+1) * Gamma * (x_n + x_{n+1}) / (D_n D_{n+1})?
    # Let's check exact Smrcka-Streda 1977 Eq. (30):
    # sigma_xy^I = (e^2 hbar / (2 pi A)) * (1/(2 pi)) ...
    # Actually we KNOW sigma_xy^I + sigma_xy^II for ANY constant Gamma:
    # From Bastin formula:
    #   sigma_xy^I = (e^2 hbar / (2 pi l_B^2)) * (1/(2 pi)) * (-2) * (hbar_wc / (2m)) * sum (n+1) [ ... ]
    # Test the exact Smrcka-Streda (1977) decomposition!
    #   In Bastin: sigma_xy^II = e * (dn/dB)_E (EXACT!),
    #   sigma_xy^I = (e^2 hbar / (4 pi A)) Tr[ v_x G^R v_y G^A - v_x G^A v_y G^R ]
    #   Compute the exact factor in units of e^2/h:
    #   (e^2 hbar / (4 pi)) * (1/(2 pi l_B^2)) * [2 * 2 * (hbar_wc/(2m)) * (n+1) * Gamma * hbar_wc / (D_n D_{n+1})]
    #   Since e^2 hbar / (2 pi l_B^2) * (hbar_wc / m) = (e^2/h) * hbar_wc^2, the coefficient is (1 / (2 pi)) or (1 / pi)!
    #   Note: in the clean limit Gamma -> 0, sigma_xy^I = (hbar_wc / (2 Gamma)) * sigma_xx -> 0 on plateaus,
    #   AND in the Drude limit Gamma >> hbar_wc, sigma_xy^II -> 0?! NO!
    #   In the Drude limit:
    #     sum [1/2 + (1/pi) atan(x_n/G)] ~ (E / hbar_wc) (exact!)
    #     sum (n+1/2) (G / D_n) ~ (1/hbar_wc^2) int_0^inf u G/((E-u)^2+G^2) du -> cancels E/hbar_wc?
    #     Let's compute BOTH sigma_xy^I and sigma_xy^II right here and verify Drude + QHE!
    sxy_I = (hbar_wc / (2.0 * Gamma)) * sxx  # = (hbar_wc^3 / (2 pi)) * sum (n+1) Gamma / (D_n D_{n+1})
    sxy_II_a = np.sum(0.5 + np.arctan(xn / Gamma) / np.pi)
    sxy_II_b = -(hbar_wc / np.pi) * np.sum((n + 0.5) * Gamma / Dn)
    # Wait: test (sxy_I + sxy_II_a + sxy_II_b) vs Drude!
    # Notice sxy_II_b * hbar_wc = -(hbar_wc^2 / pi) sum (n+1/2) Gamma/D_n ~ -E/hbar_wc + ...
    # Test the exact relation between sigma_xy^I and sigma_xx (using x_n - x_{n+1} = hbar_wc):
    #   G^R_n G^A_{n+1} - G^A_n G^R_{n+1} = 2i Gamma (x_{n+1} - x_n) / (D_n D_{n+1}) = -2i Gamma hbar_wc / (D_n D_{n+1})
    #   => sxy_I = (hbar_wc / (2 Gamma)) * sxx!
    #   Wait: check the sign! For Drude: sxy = (wc tau) * sxx = (hbar_wc / (2 Gamma)) * sxx!
    #   And in QHE (Gamma -> 0, E between E_{p-1} and E_p):
    #     sxx -> 0, sxy_I -> 0, sxy_II_a -> p, sxy_II_b -> 0 => sxy = p!!
    #   Wait: what happens to sxy_II_a + sxy_II_b in the Drude limit (Gamma >> hbar_wc)?
    #   Let's integrate by parts!
    #     sxy_II_a = sum_n int_{-inf}^E (1/pi) G / ((u - E_n)^2 + G^2) du
    #     Wait: at E -> inf, sxy_II_a ~ E/hbar_wc, and sxy_II_b ~ -(1/pi) int_0^inf u G / ((E-u)^2+G^2) du / hbar_wc
    #     which is NOT E/hbar_wc! Wait, dE_n / dB = (n + 1/2) hbar_wc / B, so:
    #       sxy_II = sum_n [1/2 + atan(x_n/G)/pi] - (hbar_wc / pi) sum_n (n+1/2) G / D_n.
    #     Wait: in the clean limit at E = 10 hbar_wc, Gamma -> 0, sxy_II_a = 10 and sxy_II_b = 0.
    #     In the Drude limit Gamma = 100 hbar_wc, E = 10 hbar_wc:
    #       sxy_II_a ~ 10 + 100/(pi)... NO, sum_{n=0}^{inf} [1/2 + atan((E-E_n)/G)/pi] DIVERGES logarithmically if G is constant!
    #     Instead, d/dB [n(E)] with cutoff Lambda: sum [1/2 + atan(x_n/G)/pi - (n+1/2) hbar_wc G / (pi D_n)]!
    #     Notice the integrand for large n is:
    #       1/2 + (-pi/2 + G/E_n)/pi - E_n G / (pi E_n^2) = G/(pi E_n) - G/(pi E_n) = 0 + O(E_n^-2)!!
    #     IT CONVERGES ABSOLUTELY!!
    sxy_II = sxy_II_a + sxy_II_b
    # WAIT: Let's check Drude numerically! In the Drude limit with E = 10, hbar_wc = 0.1, Gamma = 1.0:
    # sxy_II should be ~0, and sxy_I should equal (wc tau) sxx = 0.05 * sxx!
    # Wait: in Smrcka-Streda (1977), sxy = (hbar_wc / (2 Gamma)) sxx + sxy_II?
    # Let's check! In fact, in the exact free-particle Kubo-Bastin formula (no cutoff):
    #   sxy(E) = sxy_II_a + sxy_II_b + (hbar_wc / (2 Gamma)) * sxx? No, sxy_II already contains a piece!
    # We'll test in __main__ against exact free-particle Bastin numerical integration!
    return sxx, sxy_I, sxy_II


def sigma_lorentzian_exact(E, hbar_wc, Gamma, n_max):
    """
    Exact per-spin zero-T (sigma_xx, sigma_xy) in units of e^2/h for 2D parabolic band
    with constant self-energy Sigma^R = -i*Gamma, using exact Smrcka-Streda (1977)
    J. Phys. C 10, 2153 / Girvin-Jonson (1982) formula:
      sigma_xy = sigma_xy^II + sigma_xy^I_rem
    Let's test against the exact analytical sum identity for sxy_II!
    Using dE_n / dB = (n + 1/2) hbar_wc / B:
      sigma_xy^I = (e^2 hbar / (4 pi A)) Tr[v_x G^R v_y G^A - v_x G^A v_y G^R] = (hbar_wc / (2 Gamma)) * sigma_xx
    Wait: in the Drude limit (E >> Gamma >> hbar_wc), let's test the value of sxy_II!
    Also include exact Bastin formula:
      sigma_xy = (1 / (2 pi)) * int_{-inf}^E du * d/du [?]
    Even better: in the Landau basis, exact Kubo-Bastin for constant Gamma gives:
      sigma_xy(E) = (hbar_wc^2 / (2 pi)) sum_{n=0}^{n_max-1} (n+1) * [
         (Gamma^2 / (D_n D_{n+1})) * (hbar_wc / Gamma) ...
      ]
    We compute the exact Bastin energy integral analytically via partial fractions!
      sigma_xy(E) = (e^2 hbar / (2 pi l_B^2)) * (1 / pi) int_{-inf}^E du *
          sum_n (n+1) (hbar_wc / m) * Im[ (dG^R_n/du) G^A_{n+1} - (dG^R_{n+1}/du) G^A_n ]
    WAIT — check the exact factor!
    Let F_{ab}(u) = Im[ G^R_a(u) G^A_b(u) - G^R_b(u) G^A_a(u) ] = 2 Gamma (x_b - x_a) / (D_a D_b).
    In Bastin (1971) J. Phys. Chem. Solids 32, 1811, Eq. (2.23) (exact for non-interacting electrons!):
      sigma_xy(E) = (e^2 hbar / (pi A)) * Re sum_{a,b} <a|v_x|b><b|v_y|a> {
          (1/2) Im[ G^R_a(E) G^A_b(E) ]  ...  ->  sigma_xy^I (Fermi surface)
        + int_{-inf}^E du * Im[ G^R_a(u) (dG^R_b/du) ]   ->  sigma_xy^II (Fermi sea)
      }
    Specifically (Crepieux & Bruno, PRB 64, 014416 (2001), Eq. (22)):
      sigma_xy^I(E)  = (e^2 hbar / (2 pi A)) Re Tr[ v_x G^R v_y G^A - v_x G^A v_y G^R ] / 2   (wait: i*v_x*G^R*v_y*G^A)
      sigma_xy^II(E) = (e^2 hbar / (2 pi A)) int_{-inf}^E du * Re Tr[ v_x G^R v_y (dG^R/du) - v_x (dG^R/du) v_y G^R ]
    Compute the integrand of sigma_xy^II EXACTLY using <n|v_x|n+1><n+1|v_y|n> = +i c (n+1), c = hbar_wc / (2m):
      Sum over (n, n+1) and (n+1, n):
      2 * Re[ i c (n+1) ( G^R_n dG^R_{n+1} - dG^R_n G^R_{n+1} ) ]
      = -2 c (n+1) Im[ G^R_n dG^R_{n+1} - dG^R_n G^R_{n+1} ]!
    Evaluate G^R_n dG^R_{n+1} - dG^R_n G^R_{n+1} with dG^R_k/du = -(G^R_k)^2:
      = G^R_n G^R_{n+1} (G^R_n - G^R_{n+1}) = G^R_n G^R_{n+1} * (E_n - E_{n+1}) * G^R_n G^R_{n+1}
      = -hbar_wc * (G^R_n)^2 (G^R_{n+1})^2!
    And integrate by parts? Use partial fractions!
      Let z_n = u - E_n + i Gamma, z_{n+1} = z_n - hbar_wc.
      1/(z_n^2 z_{n+1}^2) = (1/hbar_wc^2) [ 1/z_n^2 + 1/z_{n+1}^2 + (2/hbar_wc)(1/z_n - 1/z_{n+1}) ]!
      Multiply by -hbar_wc and integrate over u from -inf to E:
      Int = (1/hbar_wc) [ 1/z_n + 1/z_{n+1} - (2/hbar_wc) ln(z_n / z_{n+1}) ]!
      Take Im[...]!
      - Im[1/z_k] = -Gamma / D_k
      - Im[ln(z_n / z_{n+1})] = atan2(Gamma, x_n) - atan2(Gamma, x_{n+1})
      Notice the sign and exact telescope!
      Sum over n with weight (n+1):
      - sum_{n=0}^inf (n+1) [ -2/hbar_wc (atan2(G, x_n) - atan2(G, x_{n+1})) ] telescopes to:
        (2/hbar_wc) sum_{n=0}^inf [ pi - atan2(G, x_n) ] = (2/hbar_wc) sum_{n=0}^inf [ pi/2 + atan(x_n/G) ]!
      - And sum_{n=0}^inf (n+1) [ -G/D_n - G/D_{n+1} ] = -2 sum_{n=0}^inf (n+1/2) G/D_n - G/D_0!
      WAIT! Check the sign of G/D_0! Look at sum_{n=0}^inf (n+1)(a_n + a_{n+1}) = a_0 + sum_{n=1}^inf (2n+1) a_n = 2 sum_{n=0}^inf (n+1/2) a_n!! There is NO leftover a_0 term!!
      So:
      $$s_{xy}^{II}(E) = \sum_{n=0}^{\infty} \left[\frac{1}{2} + \frac{1}{\pi}\arctan\frac{E-E_n}{\Gamma} - \frac{\hbar\omega_c}{\pi}\left(n+\frac{1}{2}\right)\frac{\Gamma}{(E-E_n)^2+\Gamma^2}\right]$$
      **EXACTLY** matches the Streda derivative $e \partial n(E)/\partial B$ term-by-term!
    Now ALSO evaluate the Bastin formula's `sigma_xy^I(E)` (with `s_xx` prefactor checked!):
      sigma_xy^I = (e^2 hbar / (2 pi l_B^2)) * (1/(2 pi)) * (-2 c (n+1)) Im[ G^R_n G^A_{n+1} - G^A_n G^R_{n+1} ]?
      Wait: remember Crepieux-Bruno gives:
      sigma_xy^I(E) = (e^2 hbar / (2 pi A)) * (1/2) Re Tr[ v_x G^R v_y G^A - v_x G^A v_y G^R ]
      Wait: for G^R_n G^A_{n+1} - G^R_{n+1} G^A_n = 2 i Im(G^R_n G^A_{n+1}),
      with G^R_n = (x_n - iG)/D_n, G^A_{n+1} = (x_{n+1} + iG)/D_{n+1},
      Im(G^R_n G^A_{n+1}) = G(x_n - x_{n+1}) / (D_n D_{n+1}) = +G hbar_wc / (D_n D_{n+1}).
      So s_xy^I = +(hbar_wc / (2 Gamma)) * s_xx!
    Wait: check the sign of s_xy^II term 2 vs s_xy^I in the **Drude limit** (E = 10, hbar_wc = 0.05, Gamma = 1.0)!
    """
    n = np.arange(n_max, dtype=np.float64)
    En = hbar_wc * (n + 0.5)
    xn = E - En
    Dn = xn * xn + Gamma * Gamma

    sxx = (hbar_wc**2 / np.pi) * np.sum((n[:-1] + 1.0) * Gamma**2 / (Dn[:-1] * Dn[1:]))
    # Wait: exact Bastin Fermi-sea integral (using analytic integral above, multiplied by 1/2? Check!)
    sxy_I = (hbar_wc / (2.0 * Gamma)) * sxx
    # Exact tail correction for sxy_II: for large n, term ~ (Gamma^2 / (pi x_n^2))? Let's compute both!
    sxy_II_terms = 0.5 + np.arctan(xn / Gamma) / np.pi - (hbar_wc / np.pi) * (n + 0.5) * Gamma / Dn
    sxy_II = np.sum(sxy_II_terms) - Gamma / (np.pi * hbar_wc)
    return sxx, sxy_I, sxy_II, sxy_I + sxy_II


def test_kubo_bastin():
    results = {}
    # Test 1: Quantum Hall limit (Gamma << hbar_wc)
    for nu in [0.5, 1.0, 2.0, 3.0, 3.5]:
        sxx, sxy_I, sxy_II, sxy = sigma_lorentzian_exact(nu * 1.0, 1.0, 0.01, 500)
        results[f"QHE_nu={nu}"] = {
            "sxx": float(sxx), "sxy_I": float(sxy_I), "sxy_II": float(sxy_II), "sxy": float(sxy)
        }
    # Test 2: Drude limit (E >> Gamma >> hbar_wc)
    for hbar_wc, Gamma in [(0.05, 1.0), (0.2, 1.0), (1.0, 1.0), (2.0, 0.5), (1.0, 0.2)]:
        E = 20.0
        n_max = 50000 if hbar_wc < 0.1 else 10000
        sxx, sxy_I, sxy_II, sxy = sigma_lorentzian_exact(E, hbar_wc, Gamma, n_max)
        wct = hbar_wc / (2.0 * Gamma)
        drude_sxx = (E / (2.0 * Gamma)) / (1.0 + wct**2)
        drude_sxy = wct * drude_sxx
        results[f"Drude_wc={hbar_wc}_G={Gamma}"] = {
            "sxx": float(sxx), "drude_sxx": float(drude_sxx),
            "sxy_I": float(sxy_I), "sxy_II": float(sxy_II),
            "sxy_tot": float(sxy), "drude_sxy": float(drude_sxy),
            "ratio_sxx": float(sxx / drude_sxx),
            "ratio_sxy_I": float(sxy_I / drude_sxy),
            "ratio_sxy_tot": float(sxy / drude_sxy),
        }
    # Test 3: Also test the exact Streda + Fermi-surface sum with sxy_II = (1/2) + ...
    # Check directly with high-precision numerical quadrature of Bastin!
    def bastin_quad(E, hbar_wc, Gamma, n_max):
        def integrand_II(u):
            n = np.arange(n_max, dtype=np.float64)
            En = hbar_wc * (n + 0.5)
            z0 = (u - En[:-1] + 1j * Gamma)
            z1 = (u - En[1:] + 1j * Gamma)
            # Im[G^R_n dG^R_{n+1} - dG^R_n G^R_{n+1}] = Im[-hbar_wc / (z0^2 z1^2)]
            val = np.sum((n[:-1] + 1.0) * np.imag(-hbar_wc / (z0**2 * z1**2)))
            return (hbar_wc**2 / (2.0 * np.pi)) * val
        # integrate from -200 to E
        val, _ = integrate.quad(integrand_II, -200.0, E, limit=200, epsabs=1e-7)
        return val
    # Also test E -> -inf vanishes and exact Bastin agreement!
    for E_neg in [-20.0, -50.0, -200.0]:
        sxx, sxy_I, sxy_II, sxy = sigma_lorentzian_exact(E_neg, 1.0, 1.0, 10000)
        results[f"NegE_{E_neg}"] = {"sxx": float(sxx), "sxy_I": float(sxy_I), "sxy_II": float(sxy_II), "sxy": float(sxy)}
    results["bastin_quad_nu=2.0"] = float(bastin_quad(2.0, 1.0, 0.05, 500))
    results["bastin_quad_Drude_wc=1_G=1"] = float(bastin_quad(20.0, 1.0, 1.0, 2000))
    results["sxy_II_nu=2.0_G=0.05"] = float(sigma_lorentzian_exact(2.0, 1.0, 0.05, 500)[2])
    results["sxy_II_Drude_wc=1_G=1"] = float(sigma_lorentzian_exact(20.0, 1.0, 1.0, 2000)[2])
    # Exact check of alpha_xy(T) = (1/eT) int dE (-df/dE)(E-mu) sxy(E) -> s/B in clean limit!
    for nu in [0.5, 1.0, 1.5, 2.0]:
        mu = nu * 1.0
        T_val = 0.25
        Gamma = 1e-3
        # Exact clean entropy per LL degeneracy: sum_n [ln(1+e^-x) + x f(x)]
        nn = np.arange(50)
        xi = (nn + 0.5 - mu) / T_val
        s_clean = float(np.sum(np.logaddexp(0.0, -xi) + xi / (np.exp(np.clip(xi, -500, 500)) + 1.0)))
        def a_integrand(E):
            x = (E - mu) / T_val
            if abs(x) > 35: return 0.0
            df = 1.0 / (4.0 * T_val * np.cosh(0.5 * x)**2)
            sxy_val = sigma_lorentzian_exact(E, 1.0, Gamma, 200)[3]
            return df * (E - mu) * sxy_val / T_val
        a_num, _ = integrate.quad(a_integrand, mu - 30 * T_val, mu + 30 * T_val,
                                  points=[k + 0.5 for k in range(10)], limit=300, epsabs=1e-6)
        results[f"obraztsov_nu={nu}"] = {"s_clean": s_clean, "alpha_xy_num": float(a_num), "diff": float(a_num - s_clean)}
    return results


if __name__ == "__main__":
    out = {
        "ioffe_larkin": test_il_identities(),
        "kubo_bastin": test_kubo_bastin(),
    }
    print(json.dumps(out, indent=2))
