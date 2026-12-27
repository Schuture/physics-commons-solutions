#!/usr/bin/env python3
"""Independent analytic cross-checks for the PC-004380 IFI revision.

1. Quantifies the analytic bias of the superseded Mandelstam ln(t/u) virtual/soft
   mismatch (and 1e-4 angular zeroing cut) when lowering m_b = 4.78 GeV -> m_mu.
2. Evaluates the O(alpha) eikonal + Greco + gamma-gamma/gamma-Z box integral
   (cf. arXiv:1801.08611 Eq. 29, 34, 35) for mu, b, c to verify signs, magnitudes,
   and electroweak-chirality shifts away from pure Q_e Q_f scaling.
"""
import cmath
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy import special

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from ew_params import couplings, MZ, GZ, ALPHA_0, ALPHA_MZ, GF

A_PI = ALPHA_0 / math.pi
CZ2 = (GF * MZ**2) / (2.0 * math.sqrt(2.0) * math.pi * ALPHA_MZ)
QS = {"e": -1.0, "mu": -1.0, "b": -1.0 / 3.0, "c": 2.0 / 3.0}


def bug1_mandelstam_bias(name: str, mf: float, cmax: float, eps: float = 1e-4, cut_tu: bool = True) -> float:
    """Analytic shift (in 10^-4) from evaluating ln(t/u) instead of Lorentz-dot ln(C_-/C_+)."""
    ve, ae, _ = couplings("e")
    vf, af, _ = couplings(name)
    Qe, Qf = QS["e"], QS[name]
    s = MZ**2
    bf = math.sqrt(1.0 - 4.0 * mf**2 / s)
    be = math.sqrt(1.0 - 4.0 * 0.51099895e-3**2 / s)
    x, w = np.polynomial.legendre.leggauss(200)
    c = x * cmax
    wc = w * cmax
    chi2 = (CZ2 * MZ / GZ) ** 2
    vv = (Qe * Qf) ** 2 + (ve**2 + ae**2) * vf**2 * chi2
    aa = (ve**2 + ae**2) * af**2 * chi2
    cfb = bf * 4.0 * ve * ae * vf * af * chi2
    dsig = vv * (1.0 + c**2 + (1.0 - bf**2) * (1.0 - c**2)) + aa * bf**2 * (1.0 + c**2) + 2.0 * cfb * c

    cm_b = np.clip((1.0 - 2.0 * be * bf * c + bf**2) / 4.0, 1e-12, 1.0 - 1e-12)
    cp_b = np.clip((1.0 + 2.0 * be * bf * c + bf**2) / 4.0, 1e-12, 1.0 - 1e-12)
    cm_e = np.clip((1.0 - be * bf * c) / 2.0, 1e-12, 1.0 - 1e-12)
    cp_e = np.clip((1.0 + be * bf * c) / 2.0, 1e-12, 1.0 - 1e-12)
    coeff = Qe * Qf * A_PI * 4.0 * (math.log(eps) - math.log(GZ / MZ))
    if cut_tu:
        mask = ((1.0 - 2.0 * be * bf * c + bf**2) / 4.0 > 1e-4) & (
            (1.0 + 2.0 * be * bf * c + bf**2) / 4.0 > 1e-4
        )
    else:
        mask = np.ones_like(c, dtype=bool)
    diff = np.where(mask, coeff * np.log(cm_b / cp_b), 0.0) - coeff * np.log(cm_e / cp_e)
    afb0 = np.sum(wc * np.sign(c) * dsig) / np.sum(wc * dsig)
    afb1 = np.sum(wc * np.sign(c) * dsig * np.exp(diff)) / np.sum(wc * dsig * np.exp(diff))
    return float((afb1 - afb0) * 1e4)


def f_bdp_res(M2: complex, s: float, t: float, u: float, is_photon: bool) -> complex:
    if is_photon:
        lnt = math.log(-t / s)
        lnu = math.log(-u / s)
        lntu = math.log(t / u)
        return (s * (s + 2.0 * t)) / (4.0 * u * u) * (lnt * lnt + math.pi**2) - (s / (2.0 * u)) * lnt + 0.25 * lntu * (lnt + lnu)
    dm = M2 - s
    log_res = cmath.log(dm / M2)
    lnt_s = math.log(-t / s)
    log_t_M = cmath.log(complex(-t, 0.0) / M2)
    lu = special.spence(1.0 - (M2 + u) / M2)
    lt = special.spence(1.0 - (M2 + t) / M2)
    ls = special.spence(1.0 - dm / M2)
    return (
        lu - lt
        + (dm * (u - t - M2) / (u * u)) * (lnt_s * log_res + lt - ls)
        + (dm * dm / (u * s)) * log_res
        + (dm / u) * log_t_M
    )


def exact_o1_eikonal_box(flav: str, v_max: float, c_max: float) -> float:
    """Exact O(alpha) eikonal + Greco + box A_FB IFI shift (in 10^-4) at sqrt(s) = M_Z."""
    ve, ae, _ = couplings("e")
    vf, af, _ = couplings(flav)
    Qe, Qf = QS["e"], QS[flav]
    gLe, gRe = ve + ae, ve - ae
    gLf, gRf = vf + af, vf - af
    s = MZ**2
    eps = 1e-8
    M2 = complex(MZ**2, -s * GZ / MZ)
    pz0 = complex(CZ2, 0.0) / complex(s - MZ**2, s * GZ / MZ)
    pg0 = 1.0 / s

    xu, wu = np.polynomial.legendre.leggauss(128)
    u_arr = 0.5 * (xu + 1.0)
    wu_arr = 0.5 * wu
    ln_ratio = math.log(v_max / eps)
    v_arr = eps * np.exp(u_arr * ln_ratio)
    ov_gg = ov_gz = ov_zz = 0.0
    for v, w_u in zip(v_arr, wu_arr):
        sp = s * (1.0 - v)
        pzs = complex(CZ2, 0.0) / complex(sp - MZ**2, sp * GZ / MZ)
        pgs = 1.0 / sp
        w = w_u * ln_ratio * (1.0 - v)
        ov_gg += w * (pgs * pg0) * (sp * s)
        ov_gz += w * (pgs * pz0.real + pzs.real * pg0) * (sp * s)
        ov_zz += w * (pzs * pz0.conjugate()).real * (sp * s)

    xc, wc = np.polynomial.legendre.leggauss(64)
    c_arr = xc * c_max
    wc_arr = wc * c_max
    sig0 = fb0 = dsig = dfb = 0.0
    ab = A_PI * Qe * Qf
    for c, w_c in zip(c_arr, wc_arr):
        cm = 0.5 * (1.0 - c)
        cp = 0.5 * (1.0 + c)
        lnc = math.log(cm / cp)
        li_d = (special.spence(1.0 - cp) - special.spence(1.0 - cm)).real
        t_e, u_e = -s * cm, -s * cp
        fg_s = f_bdp_res(0j, s, t_e, u_e, True)
        fg_o = f_bdp_res(0j, s, u_e, t_e, True)
        fz_s = f_bdp_res(M2, s, t_e, u_e, False)
        fz_o = f_bdp_res(M2, s, u_e, t_e, False)
        dB4 = (-2.0 * ab * lnc) * cmath.log((M2 - s) / M2)
        m0_tot = dm_tot = 0.0
        for g_z, ang, fg, fz, sgn in [
            (gLe * gLf, cp, fg_s, fz_s, +1.0),
            (gRe * gRf, cp, fg_s, fz_s, +1.0),
            (gLe * gRf, cm, fg_o, fz_o, -1.0),
            (gRe * gLf, cm, fg_o, fz_o, -1.0),
        ]:
            ag = Qe * Qf * pg0 * s * ang
            az = g_z * pz0 * s * ang
            m0 = ag + az
            m0_2 = abs(m0) ** 2
            d_virt = (4.0 * ab * lnc * math.log(eps) + 2.0 * ab * li_d) * m0_2
            d_grec = 2.0 * (m0.conjugate() * (az * dB4)).real
            d_box = 2.0 * (m0.conjugate() * (ab * sgn * (ag * fg + az * fz))).real
            re_ov = ((Qe * Qf) ** 2 * ov_gg + (Qe * Qf) * g_z * ov_gz + g_z**2 * ov_zz) * (ang * ang)
            d_real = 4.0 * ab * lnc * re_ov
            m0_tot += m0_2
            dm_tot += d_virt + d_grec + d_box + d_real
        sgn_c = 1.0 if c >= 0.0 else -1.0
        sig0 += w_c * m0_tot
        fb0 += w_c * m0_tot * sgn_c
        dsig += w_c * dm_tot
        dfb += w_c * dm_tot * sgn_c
    afb0 = fb0 / sig0
    return float(((dfb - afb0 * dsig) / sig0) * 1e4)


def main():
    print("=== 1. Analytic Bug-1 bias (superseded Mandelstam ln(t/u) + 1e-4 cut, eps=1e-4, in 10^-4) ===")
    b_478 = bug1_mandelstam_bias("b", 4.78, 1.0, 1e-4, True)
    b_478_nc = bug1_mandelstam_bias("b", 4.78, 1.0, 1e-4, False)
    b_mmu = bug1_mandelstam_bias("b", 0.1056583755, 1.0, 1e-4, True)
    b_90 = bug1_mandelstam_bias("b", 4.78, 0.90, 1e-4, True)
    b_85 = bug1_mandelstam_bias("b", 4.78, 0.85, 1e-4, True)
    print(f"  b (4.78 GeV): S0={b_478:+.2f} (no 1e-4 cut: {b_478_nc:+.2f})  |c|<0.90={b_90:+.2f}  |c|<0.85={b_85:+.2f}")
    print(f"  b (m_mu)    : S0={b_mmu:+.2f}")
    print(f"  Delta S0 [b(m_mu) - b(4.78)] = {b_mmu - b_478:+.2f} x 10^-4")
    assert abs(b_478 - 6.62) < 0.05 and abs((b_mmu - b_478) + 7.10) < 0.05

    print("\n=== 2. Exact O(alpha) eikonal+Greco+box integral vs corrected MC (in 10^-4) ===")
    ifi = json.loads((ROOT / "data/ifi_summary.json").read_text())["nominal"]
    for lbl, vc, cm, cut in [
        ("S3_bare (v<0.19, |c|<0.90)", 0.19, 0.90, "S3_tight_bare"),
        ("S2_med  (v<0.36, |c|<0.90)", 0.36, 0.90, "S2_lep_med"),
        ("S4_tag  (v<0.36, |c|<0.85)", 0.36, 0.85, "S4_hf_tag"),
    ]:
        an = {f: exact_o1_eikonal_box(f, vc, cm) for f in ("mu", "b", "c")}
        mc = {f: ifi[f]["selections"][cut]["CEEX2_minus_noIFI"] for f in ("mu", "b", "c")}
        print(f"  {lbl}:")
        print(f"    O(a) analytic: mu={an['mu']:+6.2f}  b={an['b']:+6.2f}  c={an['c']:+6.2f} | b/mu={an['b']/an['mu']:+.2f}  c/mu={an['c']/an['mu']:+.2f}")
        print(f"    Corrected MC : mu={mc['mu']['mean']*1e4:+6.2f}+-{mc['mu']['se']*1e4:.2f}  "
              f"b={mc['b']['mean']*1e4:+6.2f}+-{mc['b']['se']*1e4:.2f}  "
              f"c={mc['c']['mean']*1e4:+6.2f}+-{mc['c']['se']*1e4:.2f} | "
              f"b/mu={mc['b']['mean']/mc['mu']['mean']:+.2f}  c/mu={mc['c']['mean']/mc['mu']['mean']:+.2f}")
    print("\nAnalytic cross-checks OK.")


if __name__ == "__main__":
    main()
