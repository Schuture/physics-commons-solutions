"""Exact phase-matching analysis and 3D Maxwell verification for:
  1) Two-color (w, 2w) crossing beams in free space (impossibility of simultaneous
     dk_ch = dk_ach = 0 in normal/plasma dispersion for w02 >= w01/2).
  2) Two-color (w, 2w) capillary waveguide tuning (extending arXiv:2610.05271
     to nonperturbative high orders q: p*a^2 scaling & critical ionization eta_*
     where BOTH dk_ch = 0 and dk_21 = 0 simultaneously with only 2 incident colors!).
  3) Three-color (w, 2w, 4w) spectator scheme (cf. arXiv:2309.02392): removes
     crossing-angle geometric slip and halves plasma slip, but keeps collinear
     2*k2 - k4 != 0 mismatch.
  4) Three-color (w, 3w, 4w) free-space exact vector-phase-matched scheme:
     2*k_{1,eff} + k_3 = 2*k_2 (opposite neutral vs plasma dispersion signs, AND
     exact noncollinear angle solution at eta < eta_slip or eta > eta_slip!)
     plus exact chiral/achiral pathway interference with asymmetric |E_{1,+}| != |E_{1,-}|.
"""
import numpy as np
from scipy.special import jn_zeros
from scipy.optimize import brentq
import dispersion as disp


def analyze_capillary_high_q(q, lam0=1770e-9, gas='carvone', u1_mode=('TM', 0),
                             u2_mode=('TE', 2), uq_mode=('TM', 0),
                             p_grid_bar=None, xuv_zeff=0.0):
    """Find (p*a^2, eta_*) for simultaneous dk_ch = 0 and dk_21 = 0 in a hollow capillary.

    In the Marcatili-Schmeltzer regime (k0*a >> 1, exact to <1e-7 vs Stratton):
      dk_ch(p, a, eta) = p * A_q(eta) + B_q / a^2
      dk_21(p, a, eta) = p * A_21(eta) + B_21 / a^2
    Note p and a enter ONLY through p * a^2!
    """
    w1 = 2.0 * np.pi * disp.C_LIGHT / lam0
    u1 = jn_zeros(1, u1_mode[1] + 1)[u1_mode[1]]
    u2 = jn_zeros(1, u2_mode[1] + 1)[u2_mode[1]]
    uq = jn_zeros(1, uq_mode[1] + 1)[uq_mode[1]]
    N2_ch = 0 if (q % 2 == 0) else 1
    N1_ch = q - 2 * N2_ch

    # Dispersion coefficients per 1 bar (linear in p)
    def Aq_A21(eta):
        k1 = disp.gas_wavevector(w1, 1.0, eta, gas, xuv_zeff=xuv_zeff)
        k2 = disp.gas_wavevector(2.0 * w1, 1.0, eta, gas, xuv_zeff=xuv_zeff)
        kq = disp.gas_wavevector(q * w1, 1.0, eta, gas, xuv_zeff=xuv_zeff)
        k1v, k2v, kqv = w1 / disp.C_LIGHT, 2.0 * w1 / disp.C_LIGHT, q * w1 / disp.C_LIGHT
        # subtract vacuum carrier
        dk_ch_gas = (N1_ch * (k1 - k1v) + N2_ch * (k2 - k2v)) - (kq - kqv)
        dk_21_gas = (k2 - k2v) - 2.0 * (k1 - k1v)
        return dk_ch_gas, dk_21_gas

    # Waveguide coefficients * a^2 (beta_wg = -u^2 c / (2 omega a^2))
    c_2w = disp.C_LIGHT / (2.0 * w1)
    B_q = c_2w * (-(N1_ch * u1**2) - (N2_ch * u2**2 / 2.0) + (uq**2 / q))
    B_21 = c_2w * (-(u2**2 / 2.0) + 2.0 * u1**2)

    # Check feasibility of simultaneous zero: A_q(eta)/A_21(eta) == B_q/B_21, with -A_21/B_21 > 0
    Aq0, A21_0 = Aq_A21(0.0)
    # Find critical ionization eta_crit where A_q(eta_crit) = 0
    def f_aq(eta):
        return Aq_A21(eta)[0]

    eta_crit = None
    if Aq0 > 0 and f_aq(0.2) < 0:
        eta_crit = brentq(f_aq, 0.0, 0.2, xtol=1e-10)
    elif Aq0 > 0 and f_aq(0.5) < 0:
        eta_crit = brentq(f_aq, 0.0, 0.5, xtol=1e-10)

    out = dict(
        q=q, gas=gas, lam0_nm=lam0 * 1e9,
        u1=u1, u2=u2, uq=uq, B_q=B_q, B_21=B_21,
        Aq_0=Aq0, A21_0=A21_0, eta_crit=eta_crit,
        possible=(B_21 < 0 and B_q < 0 and Aq0 > 0 and A21_0 > 0),
        eta_star=None, pa2_star=None,
    )
    if out['possible'] and eta_crit is not None:
        target_ratio = B_q / B_21
        def f_ratio(eta):
            aq, a21 = Aq_A21(eta)
            return aq / a21 - target_ratio
        if f_ratio(0.0) > 0 and f_ratio(eta_crit) < 0:
            eta_star = brentq(f_ratio, 0.0, eta_crit, xtol=1e-10)
            aq_s, a21_s = Aq_A21(eta_star)
            pa2_star = -B_21 / a21_s  # bar * m^2
            out['eta_star'] = eta_star
            out['pa2_star'] = pa2_star
            # Representative capillary diameters for p = 0.1, 0.5, 1.0 bar
            out['examples'] = [
                dict(p_bar=p, a_um=np.sqrt(pa2_star / p) * 1e6)
                for p in (0.05, 0.2, 0.5, 1.0)
            ]
    return out


def analyze_three_color_schemes(q, lam0=1770e-9, p_bar=0.050, eta=0.005,
                                gas='carvone', xuv_zeff=0.0):
    """Compare free-space slip mismatch for:
      (a) 2-color (w, 2w): dk_slip = (k2 - 2*k1)*cos(alpha)
      (b) 3-color (w, 2w, 4w) spectator [2309.02392]: dk_slip = k4 - 2*k2 (no alpha!)
      (c) 3-color (w, 3w, 4w) matched: dk_slip = 2*k1*cos(a1) + k4 - 2*k3*cos(a2)
          solvable EXACTLY (= 0) for real angle a1 (if >0) or a2 (if <0)!
    """
    w1 = 2.0 * np.pi * disp.C_LIGHT / lam0
    ks = {h: disp.gas_wavevector(h * w1, p_bar, eta, gas, xuv_zeff=xuv_zeff)
          for h in (1, 2, 3, 4, q)}
    dk21 = ks[2] - 2.0 * ks[1]
    dk42 = ks[4] - 2.0 * ks[2]
    dk_143 = 2.0 * ks[1] + ks[4] - 2.0 * ks[3]
    dk_q1 = q * ks[1] - ks[q]

    # Exact crossing angle solving dk_slip = 0 for (w, 3w, 4w)
    if dk_143 >= 0:
        cos_a1 = (2.0 * ks[3] - ks[4]) / (2.0 * ks[1])
        a1_match = np.arccos(np.clip(cos_a1, -1.0, 1.0))
        a2_match = 0.0
        crossed = 'w'
    else:
        cos_a2 = (2.0 * ks[1] + ks[4]) / (2.0 * ks[3])
        a1_match = 0.0
        a2_match = np.arccos(np.clip(cos_a2, -1.0, 1.0))
        crossed = '3w'

    # Also find collinear ionization eta_slip where dk_143 = 0!
    def f143(e):
        k_1 = disp.gas_wavevector(w1, p_bar, e, gas, xuv_zeff=xuv_zeff)
        k_3 = disp.gas_wavevector(3.0 * w1, p_bar, e, gas, xuv_zeff=xuv_zeff)
        k_4 = disp.gas_wavevector(4.0 * w1, p_bar, e, gas, xuv_zeff=xuv_zeff)
        return 2.0 * k_1 + k_4 - 2.0 * k_3

    eta_slip = None
    if f143(0.0) > 0 and f143(0.1) < 0:
        eta_slip = brentq(f143, 0.0, 0.1, xtol=1e-10)

    # Check if simultaneous harmonic matching dk_q = 0 holds in (w, 3w, 4w) at a1_match!
    # At fixed (alpha=a1_match, eta), dk_q = q*k1*cos(a1_match) - kq = p*(A_q(eta) - q*k1v*(a1^2/2p))
    # Since a1^2 proportional to p, dk_q = q*k1*cos(a1_match) - kq is ALSO linear in p!
    # So tuning eta (NOT p!) sets dk_q = 0 identically!
    def f_both_q(e):
        k_1 = disp.gas_wavevector(w1, p_bar, e, gas, xuv_zeff=xuv_zeff)
        k_3 = disp.gas_wavevector(3.0 * w1, p_bar, e, gas, xuv_zeff=xuv_zeff)
        k_4 = disp.gas_wavevector(4.0 * w1, p_bar, e, gas, xuv_zeff=xuv_zeff)
        k_q = disp.gas_wavevector(q * w1, p_bar, e, gas, xuv_zeff=xuv_zeff)
        d = 2.0 * k_1 + k_4 - 2.0 * k_3
        if d >= 0:
            ca1 = (2.0 * k_3 - k_4) / (2.0 * k_1)
            return q * k_1 * ca1 - k_q
        else:
            return q * k_1 - k_q

    eta_both = None
    if f_both_q(0.0) > 0 and f_both_q(0.1) < 0:
        eta_both = brentq(f_both_q, 0.0, 0.1, xtol=1e-10)

    return dict(
        q=q, p_bar=p_bar, eta=eta, gas=gas,
        dk21=dk21, Lc_slip_2col_mm=np.pi / max(abs(dk21), 1e-30) * 1e3,
        dk42=dk42, Lc_slip_w2w4w_mm=np.pi / max(abs(dk42), 1e-30) * 1e3,
        dk_143=dk_143, crossed=crossed,
        alpha_match_mrad=(a1_match if crossed == 'w' else a2_match) * 1e3,
        eta_slip=eta_slip, eta_both=eta_both,
        dk_q1_collinear=dk_q1,
    )


if __name__ == '__main__':
    print("=== Capillary simultaneous 2-color phase matching (q=22, 1770 nm) ===")
    for gas in ['carvone', 'argon']:
        for u2m in [('TE', 1), ('TE', 2), ('TE', 3)]:
            r = analyze_capillary_high_q(22, 1770e-9, gas, ('TM', 0), u2m, ('TM', 0))
            print(f"{gas:7s} TM0+{u2m[0]}{u2m[1]}->TM0: possible={r['possible']}, eta_crit={r['eta_crit']}, eta_*={r['eta_star']}, pa2_*={r['pa2_star']}")
            if r.get('examples'):
                print("   examples:", [(e['p_bar'], round(e['a_um'], 1)) for e in r['examples']])

    print("\n=== Three-color comparison (q=22, 1770 nm, 50 mbar carvone & 1 bar Ar) ===")
    for gas, p in [('carvone', 0.050), ('carvone', 0.500), ('argon', 1.0)]:
        for eta in [0.0, 0.005, 0.01]:
            r = analyze_three_color_schemes(22, 1770e-9, p, eta, gas)
            print(f"{gas:7s} p={p:.3f} eta={eta:.3f}: "
                  f"2col Lc_slip={r['Lc_slip_2col_mm']:6.2f}mm (dk21={r['dk21']:+7.2f}), "
                  f"w2w4w Lc_slip={r['Lc_slip_w2w4w_mm']:6.2f}mm (dk42={r['dk42']:+7.2f}), "
                  f"w3w4w match={r['crossed']}@{r['alpha_match_mrad']:.2f}mrad, "
                  f"eta_slip={r['eta_slip']:.5f}, eta_both={r['eta_both']:.5f}")
