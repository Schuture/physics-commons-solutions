#!/usr/bin/env python3
"""
First-principles neutral-current b -> s l+ l- LFU & global EFT fit engine.

Computes:
1. Exact BGL form-factor reconstruction using Ciuchini et al. (arXiv:2607.03531)
   Appendix B posterior distributions (LQCD-only DM vs LQCD+LCSR DM) for
   B -> K, B -> K*, and Bs -> phi, with PSD eigenvalue verification.
   Cross-checks SM B -> K(*) nu nu_bar against Ciuchini et al. Table 1.
2. Exact helicity/transversity amplitudes for B -> K l+ l-, B -> K* l+ l-,
   and Bs -> phi l+ l- including lepton masses, perturbative charm loop Y(q^2),
   chirality-flipped WCs (C9', C10'), and non-local charm-loop parameters h_lambda(q^2).
3. Analytic structure-independent QED collinear-log migration matrix comparing
   IR-safe B-factory q_0^2 vs collider-reconstructed q^2 bins across e and mu,
   plus photon-cutoff sensitivity and non-local h_lambda x Delta C_9^{mu-e} cross-term test.
4. Global fits:
   - Pure LFU-ratios-only (all 18 published measurements across 6 beauty hadrons & 3 q^2 regions,
     including LHCb 2022 RK/RK*, 2021 RKS/RK*+, 2019 RpK, 2024 Rphi, 2025 RK high-q2,
     2026 RK*0 high-q2, CMS 2024 RK, Belle 2019 RK/RK*).
   - LFU ratios + Bs -> mu+ mu- (LHCb 2021 + CMS 2022 + ATLAS 2018).
   - Joint LFU + Bs -> mu+ mu- + matched b -> s mu+ mu- differential BR & angular observables
     (LHCb 2014 B+->K+mumu, CMS 2024 B+->K+mumu, LHCb 2021 Bs->phimumu, LHCb 2020 B0->K*0mumu),
     comparing Model-Dependent (h=0) vs Data-Driven (free complex h_lambda),
     and LQCD-only DM vs LQCD+LCSR DM, plus QED and leave-one-experiment/mode-out sweeps.
   - Cross-sector dimension-6 SMEFT synthesis linking b -> c tau nu, b -> s l l, and b -> s nu nu.
"""

import json
import math
from pathlib import Path
import numpy as np
from scipy import optimize, stats

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True, parents=True)


def load_nc():
    nc = json.load(open(DATA / "nc_inputs.json"))
    bgl = json.load(open(DATA / "nc_bgl_ffs_2607_03531.json"))
    return nc, bgl


def nearest_psd_cov(std, corr, eps=1e-9):
    """Clip tiny negative eigenvalues caused by 2-digit rounding in published tables."""
    C = np.array(corr, dtype=float)
    C = 0.5 * (C + C.T)
    evals, evecs = np.linalg.eigh(C)
    min_raw = float(evals.min())
    evals_clip = np.maximum(evals, eps)
    C_psd = (evecs * evals_clip) @ evecs.T
    d = np.sqrt(np.diag(C_psd))
    C_psd = C_psd / np.outer(d, d)
    s = np.array(std, dtype=float)
    return (C_psd * np.outer(s, s)), min_raw


# ---------------------------------------------------------------------------
# 1. Exact BGL Form Factors (arXiv:2607.03531 Appendix A & B)
# ---------------------------------------------------------------------------
def bgl_z(q2, t_plus, t_0):
    sp = np.sqrt(np.maximum(t_plus - q2, 1e-18))
    s0 = math.sqrt(t_plus - t_0)
    return (sp - s0) / (sp + s0)


def blaschke_factor(z, pole_masses, t_plus, t_0):
    P = np.ones_like(z, dtype=float)
    for mp in pole_masses:
        zp = bgl_z(mp * mp, t_plus, t_0)
        P = P * (z - zp) / (1.0 - zp * z)
    return P


def outer_phi_BtoP(kind, z, mB, mP, chis):
    r = mP / mB
    n_I = 2.0
    den = (1.0 + r) * (1.0 - z) + 2.0 * math.sqrt(r) * (1.0 + z)
    if kind == "f+":
        return (16.0 * r * r / (mB * math.sqrt(chis["chi_1m_GeVm2"]))) * math.sqrt(2.0 * n_I / (3.0 * math.pi)) * ((1.0 + z) ** 2 * np.sqrt(1.0 - z)) / (den ** 5)
    elif kind == "f0":
        return (2.0 * r * (1.0 - r * r) / math.sqrt(chis["chi_0p"])) * math.sqrt(2.0 * n_I / math.pi) * ((1.0 - z * z) * np.sqrt(1.0 - z)) / (den ** 4)
    elif kind == "fT":
        return (16.0 * r * r / (mB * (1.0 + r) * math.sqrt(chis["chi_TT_GeVm2"]))) * math.sqrt(2.0 * n_I / (3.0 * math.pi)) * ((1.0 + z) ** 2 * (1.0 - z) ** -0.5) / (den ** 4)
    raise ValueError(kind)


def outer_phi_BtoV(kind, z, mB, mV, n_I, chis):
    r = mV / mB
    den = (1.0 + r) * (1.0 - z) + 2.0 * math.sqrt(r) * (1.0 + z)
    if kind == "g":
        return (16.0 * r * r / math.sqrt(chis["chi_1m_GeVm2"])) * math.sqrt(n_I / (3.0 * math.pi)) * ((1.0 + z) ** 2 * (1.0 - z) ** -0.5) / (den ** 4)
    elif kind == "f":
        return (4.0 * r / (mB * mB * math.sqrt(chis["chi_1p_GeVm2"]))) * math.sqrt(n_I / (3.0 * math.pi)) * ((1.0 + z) * (1.0 - z) ** 1.5) / (den ** 4)
    elif kind == "F1":
        return (2.0 * r / (mB ** 3 * math.sqrt(chis["chi_1p_GeVm2"]))) * math.sqrt(2.0 * n_I / (3.0 * math.pi)) * ((1.0 + z) * (1.0 - z) ** 2.5) / (den ** 5)
    elif kind == "F2":
        return (8.0 * r * r / math.sqrt(chis["chi_0m"])) * math.sqrt(2.0 * n_I / math.pi) * ((1.0 + z) ** 2 * (1.0 - z) ** -0.5) / (den ** 4)
    elif kind == "T0":
        return (2.0 * r * (1.0 + r) / (mB * math.sqrt(chis["chi_BB_GeVm2"]))) * math.sqrt(2.0 * n_I / (3.0 * math.pi)) * ((1.0 + z) * (1.0 - z) ** 1.5) / (den ** 4)
    elif kind == "T1":
        return (32.0 * r * r / (mB * math.sqrt(chis["chi_TT_GeVm2"]))) * math.sqrt(n_I / (3.0 * math.pi)) * ((1.0 + z) ** 2 * np.sqrt(1.0 - z)) / (den ** 5)
    elif kind == "T2":
        return (4.0 * r * (1.0 - r * r) / (mB * math.sqrt(chis["chi_BB_GeVm2"]))) * math.sqrt(n_I / (3.0 * math.pi)) * ((1.0 + z) * (1.0 - z) ** 2.5) / (den ** 5)
    raise ValueError(kind)


def eval_BtoK_ffs(q2, a, mB, mK, bgl_meta):
    """a: [a0_fp, a1_fp, a2_fp, a1_f0, a2_f0, a0_fT, a1_fT, a2_fT]."""
    t_plus = (mB + mK) ** 2
    t_0 = (mB - mK) ** 2
    z = bgl_z(q2, t_plus, t_0)
    z0 = bgl_z(0.0, t_plus, t_0)
    pm = bgl_meta["pole_masses_GeV"]
    chis = bgl_meta["susceptibilities"]

    def phi_p(kind, zz, poles):
        return outer_phi_BtoP(kind, zz, mB, mK, chis) * blaschke_factor(zz, poles, t_plus, t_0)

    fp = (a[0] + a[1] * z + a[2] * z ** 2) / phi_p("f+", z, [pm["Bs_1m"]])
    fp0 = (a[0] + a[1] * z0 + a[2] * z0 ** 2) / phi_p("f+", z0, [pm["Bs_1m"]])
    a0_f0 = fp0 * phi_p("f0", z0, []) - a[3] * z0 - a[4] * z0 ** 2
    f0 = (a0_f0 + a[3] * z + a[4] * z ** 2) / phi_p("f0", z, [])
    fT = (a[5] + a[6] * z + a[7] * z ** 2) / phi_p("fT", z, [pm["Bs_1m"]])
    return fp, f0, fT


def eval_BtoV_ffs(q2, a, mB, mV, is_bs_phi, bgl_meta):
    """a: 17 BGL params [a0f,a1f,a2f, a0g,a1g,a2g, a1F1,a2F1, a1F2,a2F2,
                        a0T1,a1T1,a2T1, a1T2,a2T2, a1T0,a2T0]."""
    t_plus = (mB + mV) ** 2
    t_0 = (mB - mV) ** 2
    z = bgl_z(q2, t_plus, t_0)
    z0 = bgl_z(0.0, t_plus, t_0)
    pm = bgl_meta["pole_masses_GeV"]
    chis = bgl_meta["susceptibilities"]
    n_I = 1.0 if is_bs_phi else 2.0

    if is_bs_phi:
        poles = {
            "g": [pm["Bs_1m"], pm["Bs_1m_2"]], "T1": [pm["Bs_1m"], pm["Bs_1m_2"]],
            "f": [pm["Bs1_1p"], pm["Bs1_1p_2"]], "F1": [pm["Bs1_1p"], pm["Bs1_1p_2"]],
            "T2": [pm["Bs1_1p"], pm["Bs1_1p_2"]], "T0": [pm["Bs1_1p"], pm["Bs1_1p_2"]],
            "F2": [pm["Bs_0m"], pm["Bs_0m_2"]],
        }
    else:
        poles = {
            "g": [pm["Bs_1m"], pm["Bs_1m_2"]], "T1": [pm["Bs_1m"], pm["Bs_1m_2"]],
            "f": [pm["Bs1_1p"]], "F1": [pm["Bs1_1p"]],
            "T2": [pm["Bs1_1p"]], "T0": [pm["Bs1_1p"]],
            "F2": [pm["Bs_0m"], pm["Bs_0m_2"]],
        }

    def phi_p(kind, zz):
        return outer_phi_BtoV(kind, zz, mB, mV, n_I, chis) * blaschke_factor(zz, poles[kind], t_plus, t_0)

    # f, g
    f_val = (a[0] + a[1] * z + a[2] * z ** 2) / phi_p("f", z)
    g_val = (a[3] + a[4] * z + a[5] * z ** 2) / phi_p("g", z)
    # KC3 at t_- (z=0): F1(t_-) = (mB - mV) f(t_-)
    f_tm = a[0] / phi_p("f", np.array(0.0))
    a0_F1 = (mB - mV) * f_tm * phi_p("F1", np.array(0.0))
    F1_val = (a0_F1 + a[6] * z + a[7] * z ** 2) / phi_p("F1", z)
    # KC2 at q2=0: F2(0) = 2/(mB^2 - mV^2) F1(0)
    F1_0 = (a0_F1 + a[6] * z0 + a[7] * z0 ** 2) / phi_p("F1", z0)
    F2_0 = (2.0 / (mB ** 2 - mV ** 2)) * F1_0
    a0_F2 = F2_0 * phi_p("F2", z0) - a[8] * z0 - a[9] * z0 ** 2
    F2_val = (a0_F2 + a[8] * z + a[9] * z ** 2) / phi_p("F2", z)
    # T1
    T1_val = (a[10] + a[11] * z + a[12] * z ** 2) / phi_p("T1", z)
    # KC2 at q2=0: T2(0) = T1(0)
    T1_0 = (a[10] + a[11] * z0 + a[12] * z0 ** 2) / phi_p("T1", z0)
    a0_T2 = T1_0 * phi_p("T2", z0) - a[13] * z0 - a[14] * z0 ** 2
    T2_val = (a0_T2 + a[13] * z + a[14] * z ** 2) / phi_p("T2", z)
    # KC3 at t_- (z=0): T0(t_-) = T2(t_-)
    T2_tm = a0_T2 / phi_p("T2", np.array(0.0))
    a0_T0 = T2_tm * phi_p("T0", np.array(0.0))
    T0_val = (a0_T0 + a[15] * z + a[16] * z ** 2) / phi_p("T0", z)

    # Convert to standard basis V, A0, A1, A12, T1, T2, T23
    V = 0.5 * (mB + mV) * g_val
    A1 = f_val / (mB + mV)
    A0 = 0.5 * F2_val
    A12 = F1_val / (8.0 * mB * mV)
    T23 = (((mB + mV) ** 2) / (4.0 * mB * mV)) * T0_val
    # T3 from T0 and T2 (Eq. 1096 of 2607.03531)
    lam = ((mB + mV) ** 2 - q2) * ((mB - mV) ** 2 - q2)
    lam_s = np.maximum(lam, 1e-12)
    A2 = ((mB + mV) ** 2 * (mB ** 2 - mV ** 2 - q2) * A1 - 16.0 * mB * mV ** 2 * (mB + mV) * A12) / lam_s
    T3 = ((mB ** 2 - mV ** 2) * (mB ** 2 + 3.0 * mV ** 2 - q2) * T2_val - 8.0 * mB * mV ** 2 * (mB - mV) * T23) / lam_s
    return {"V": V, "A0": A0, "A1": A1, "A2": A2, "A12": A12, "T1": T1_val, "T2": T2_val, "T3": T3, "T23": T23}


# ---------------------------------------------------------------------------
# 2. Perturbative Charm Loop Y(q^2)
# ---------------------------------------------------------------------------
def h_quark(q2, mq, mu=4.18):
    q2 = np.asarray(q2, dtype=float)
    if mq == 0.0:
        return -(4.0 / 9.0) * (np.log(q2 / (mu * mu)) - 1j * math.pi) + 8.0 / 27.0
    z = 4.0 * mq * mq / q2
    out = np.empty_like(q2, dtype=complex)
    lo = z < 1.0
    hi = ~lo
    base = -(4.0 / 9.0) * np.log(mq * mq / (mu * mu)) + 8.0 / 27.0 + (4.0 / 9.0) * z
    if np.any(lo):
        sr = np.sqrt(1.0 - z[lo])
        out[lo] = base[lo] - (2.0 / 9.0) * (2.0 + z[lo]) * sr * (np.log((1.0 + sr) / (1.0 - sr)) - 1j * math.pi)
    if np.any(hi):
        sr = np.sqrt(np.maximum(z[hi] - 1.0, 1e-18))
        out[hi] = base[hi] - (2.0 / 9.0) * (2.0 + z[hi]) * sr * (2.0 * np.arctan(1.0 / sr))
    return out


def Y_pert(q2, sp):
    c1, c2, c3, c4, c5, c6 = sp["C1_SM"], sp["C2_SM"], sp["C3_SM"], sp["C4_SM"], sp["C5_SM"], sp["C6_SM"]
    mu = sp["m_b_msbar_GeV"]
    hc = h_quark(q2, sp["m_c_pole_GeV"], mu)
    hb = h_quark(q2, sp["m_b_pole_GeV"], mu)
    h0 = h_quark(q2, 0.0, mu)
    return (hc * (3 * c1 + c2 + 3 * c3 + c4 + 3 * c5 + c6)
            - 0.5 * hb * (4 * c3 + 4 * c4 + 3 * c5 + c6)
            - 0.5 * h0 * (c3 + 3 * c4)
            + (2.0 / 9.0) * (3 * c3 + c4 + 3 * c5 + c6))


# ---------------------------------------------------------------------------
# 3. Exact Differential Observables: b -> s nu nu, B -> K ll, B -> V ll
# ---------------------------------------------------------------------------
def kallen(a, b, c):
    return ((math.sqrt(a) + math.sqrt(b)) ** 2 - c) * ((math.sqrt(a) - math.sqrt(b)) ** 2 - c)


def btok_nunu_br(a, mB, mK, tau_ps, sp, n_quad=64):
    bgl_meta = load_nc()[1]["metadata"]
    q2_min, q2_max = 0.0, (mB - mK) ** 2
    x, w = np.polynomial.legendre.leggauss(n_quad)
    q2 = 0.5 * (q2_max - q2_min) * x + 0.5 * (q2_max + q2_min)
    wq = 0.5 * (q2_max - q2_min) * w
    fp, _, _ = eval_BtoK_ffs(q2, a, mB, mK, bgl_meta)
    lam = np.maximum(kallen(mB ** 2, mK ** 2, q2), 0.0)
    pref = (sp["G_F_GeVm2"] ** 2 * sp["alpha_em_0"] ** 2 * sp["VtbVts_abs"] ** 2 * sp["CL_nu_SM"] ** 2) / (256.0 * math.pi ** 5 * mB ** 3)
    gam = pref * float(np.sum(wq * lam ** 1.5 * fp ** 2))
    tau_GeV = tau_ps * 1e-12 / sp["hbar_GeVs"]
    return gam * tau_GeV


def btov_nunu_br(a, mB, mV, is_bs_phi, tau_ps, sp, bgl_meta, n_quad=64):
    q2_min, q2_max = 1e-4, (mB - mV) ** 2
    x, w = np.polynomial.legendre.leggauss(n_quad)
    q2 = 0.5 * (q2_max - q2_min) * x + 0.5 * (q2_max + q2_min)
    wq = 0.5 * (q2_max - q2_min) * w
    ff = eval_BtoV_ffs(q2, a, mB, mV, is_bs_phi, bgl_meta)
    lam = np.maximum(kallen(mB ** 2, mV ** 2, q2), 0.0)
    F = ff["A1"] ** 2 + (32.0 * mV ** 2 * mB ** 2 * ff["A12"] ** 2) / (q2 * (mB + mV) ** 2) + lam * ff["V"] ** 2 / ((mB + mV) ** 4)
    pref = (sp["G_F_GeVm2"] ** 2 * sp["alpha_em_0"] ** 2 * sp["VtbVts_abs"] ** 2 * sp["CL_nu_SM"] ** 2) / (128.0 * math.pi ** 5 * mB ** 3)
    gam = pref * float(np.sum(wq * q2 * np.sqrt(lam) * (mB + mV) ** 2 * F))
    tau_GeV = tau_ps * 1e-12 / sp["hbar_GeVs"]
    return gam * tau_GeV


def btok_ll_rate(q2_min, q2_max, m_l, a, mB, mK, sp, bgl_meta,
                 dC9=0.0, dC10=0.0, dC9p=0.0, dC10p=0.0, hK=None,
                 use_pert_Y=True, n_quad=64):
    """Integrate dGamma(B -> K l+ l-)/dq^2 in [q2_min, q2_max] in GeV."""
    lo = max(q2_min, 4.0 * m_l * m_l + 1e-12)
    hi = min(q2_max, (mB - mK) ** 2 - 1e-9)
    if hi <= lo:
        return 0.0
    x, w = np.polynomial.legendre.leggauss(n_quad)
    q2 = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
    wq = 0.5 * (hi - lo) * w
    fp, f0, fT = eval_BtoK_ffs(q2, a, mB, mK, bgl_meta)
    lam = np.maximum(kallen(mB ** 2, mK ** 2, q2), 0.0)
    beta = np.sqrt(np.maximum(1.0 - 4.0 * m_l * m_l / q2, 0.0))
    mb = sp["m_b_msbar_GeV"]
    C9eff = sp["C9_SM"] + dC9 + (Y_pert(q2, sp) if use_pert_Y else 0.0)
    # Non-local hadronic shift (Ciuchini 2607.03531 Eq. 27)
    if hK is not None:
        # hK = (dh_m0, dh_m1, hK1, hK2): dh_m1 acts as -Delta C9_U
        C9eff = C9eff - hK[1] - 16.0 * math.pi ** 2 * (mB ** 2 / np.sqrt(q2)) * (hK[2] + hK[3] * q2) / (2.0 * mB)
        C7eff = sp["C7_eff_SM"] - hK[0]
    else:
        C7eff = sp["C7_eff_SM"]
    FV = (C9eff + dC9p) * fp + (2.0 * mb / (mB + mK)) * C7eff * fT
    FA = (sp["C10_SM"] + dC10 + dC10p) * fp
    FP = (sp["C10_SM"] + dC10 + dC10p) * f0
    integrand = np.sqrt(lam) * beta * (
        lam * (1.0 + 2.0 * m_l * m_l / q2) * (np.abs(FV) ** 2)
        + lam * (beta ** 2) * (np.abs(FA) ** 2)
        + 6.0 * m_l * m_l * ((mB ** 2 - mK ** 2) ** 2 / q2) * (np.abs(FP) ** 2)
    )
    pref = (sp["G_F_GeVm2"] ** 2 * sp["alpha_em_mb"] ** 2 * sp["VtbVts_abs"] ** 2) / (1536.0 * math.pi ** 5 * mB ** 3)
    return pref * float(np.sum(wq * integrand))


def btov_ll_observables(q2_min, q2_max, m_l, a, mB, mV, is_bs_phi, sp, bgl_meta,
                        dC9=0.0, dC10=0.0, dC9p=0.0, dC10p=0.0, hV=None,
                        use_pert_Y=True, n_quad=64):
    """Exact Altmannshofer et al. (0811.1214) transversity amplitudes & angular integrals
    for B -> V l+ l- (V = K*0, K*+, phi).
    """
    lo = max(q2_min, 4.0 * m_l * m_l + 1e-12)
    hi = min(q2_max, (mB - mV) ** 2 - 1e-9)
    if hi <= lo:
        return {"rate": 0.0, "FL": 0.0, "AFB": 0.0, "S3": 0.0, "S4": 0.0, "S5": 0.0, "S7": 0.0, "P5p": 0.0}
    x, w = np.polynomial.legendre.leggauss(n_quad)
    q2 = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
    wq = 0.5 * (hi - lo) * w
    ff = eval_BtoV_ffs(q2, a, mB, mV, is_bs_phi, bgl_meta)
    lam = np.maximum(kallen(mB ** 2, mV ** 2, q2), 0.0)
    sl = np.sqrt(lam)
    sq2 = np.sqrt(q2)
    beta2 = np.maximum(1.0 - 4.0 * m_l * m_l / q2, 0.0)
    beta = np.sqrt(beta2)
    mb = sp["m_b_msbar_GeV"]

    # Common normalization N(q^2)
    N2 = (sp["G_F_GeVm2"] ** 2 * sp["alpha_em_mb"] ** 2 * sp["VtbVts_abs"] ** 2) / (3.0 * 2.0 ** 10 * math.pi ** 5 * mB ** 3) * q2 * sl * beta
    N = np.sqrt(N2)

    C9eff = sp["C9_SM"] + dC9 + (Y_pert(q2, sp) if use_pert_Y else 0.0)
    C7eff = sp["C7_eff_SM"]
    C10 = sp["C10_SM"] + dC10

    # Optional non-local charm-loop shift (delta C9^eff_lambda for each transversity)
    if hV is not None:
        # hV: dict with optional keys 'dm0' (dC7_U), 'dm1' (dC9_U), 'h_minus_2', 'h_plus_0', 'h_plus_1', 'h_0_0', 'h_0_1'
        C7eff = C7eff - hV.get("dm0", 0.0)
        C9eff = C9eff - hV.get("dm1", 0.0)
        d_perp = hV.get("d_perp", 0.0) + hV.get("d_perp_q2", 0.0) * q2
        d_para = hV.get("d_para", 0.0) + hV.get("d_para_q2", 0.0) * q2
        d_zero = hV.get("d_zero", 0.0) + hV.get("d_zero_q2", 0.0) * q2
    else:
        d_perp = d_para = d_zero = 0.0

    # Left/right combinations
    c9p_sum = (C9eff + dC9p)
    c9p_diff = (C9eff - dC9p)
    c10_sum = (C10 + dC10p)
    c10_diff = (C10 - dC10p)

    # Transversity amplitudes (Altmannshofer et al. 0811.1214 Eqs. 3.16-3.19)
    # Note: overall minus sign in A_perp^{L,R} vs A_para^{L,R} determines sign of AFB and P5'!
    # Check: in 0811.1214, for SM (C9>0, C10<0, C7<0):
    #   A_perp^L = sqrt(2) N sqrt(lam) [ (C9eff - C10 + C9' - C10') V/(mB+mV) + (2 mb/q2) C7eff T1 ]
    #   A_para^L = -sqrt(2) N (mB^2-mV^2) [ (C9eff - C10 - C9' + C10') A1/(mB-mV) + (2 mb/q2) C7eff T2 ]
    #   A_0^L = -N/(2 mV sqrt(q2)) [ (C9eff - C10 - C9' + C10') 16 mB mV^2 A12 + (2 mb/q2) C7eff * 8 mB mV^2 (mB-mV) T23 ]
    #   (Check identity for A_0^L: (mB^2-mV^2-q2)(mB+mV)A1 - lam A2/(mB+mV) = 16 mB mV^2 A12!)
    #   (Check identity for T_0: (mB^2+3mV^2-q2)T2 - lam T3/(mB^2-mV^2) = 8 mB mV^2 T23 / (mB+mV)!)
    #   Wait: double-check (2 mb/q2) term in A_0^L:
    #   0811.1214 Eq. (3.18): + (2 mb/q2) (mB^2-mV^2) [ (mB^2+3mV^2-q2) T2 - lam T3/(mB^2-mV^2) ] / (mB^2-mV^2) * C7eff
    #   = (2 mb) * [ 8 mB mV^2 / (mB+mV) * T23 ] -> times -N/(2 mV sqrt(q2)) = -N * 8 mb mB mV / ((mB+mV) sqrt(q2)) * C7eff * T23!
    #   Exact! Notice there is NO extra 1/q2 on T23 because (mB^2-mV^2-q2)... already has q2 factored out!

    A_perp_L = math.sqrt(2.0) * N * sl * ((c9p_sum - c10_sum + d_perp) * ff["V"] / (mB + mV) + (2.0 * mb / q2) * C7eff * ff["T1"])
    A_perp_R = math.sqrt(2.0) * N * sl * ((c9p_sum + c10_sum + d_perp) * ff["V"] / (mB + mV) + (2.0 * mb / q2) * C7eff * ff["T1"])

    A_para_L = -math.sqrt(2.0) * N * (mB + mV) * ((c9p_diff - c10_diff + d_para) * ff["A1"] + (2.0 * mb / q2) * C7eff * (mB - mV) * ff["T2"])
    A_para_R = -math.sqrt(2.0) * N * (mB + mV) * ((c9p_diff + c10_diff + d_para) * ff["A1"] + (2.0 * mb / q2) * C7eff * (mB - mV) * ff["T2"])

    A_0_L = -N * (8.0 * mB * mV / sq2) * ((c9p_diff - c10_diff + d_zero) * ff["A12"] + (2.0 * mb / (mB + mV)) * C7eff * ff["T23"])
    A_0_R = -N * (8.0 * mB * mV / sq2) * ((c9p_diff + c10_diff + d_zero) * ff["A12"] + (2.0 * mb / (mB + mV)) * C7eff * ff["T23"])

    A_t = 2.0 * N * (sl / sq2) * c10_diff * ff["A0"]

    # Angular coefficients J_i (Altmannshofer et al. 0811.1214 Eqs. 3.31-3.41)
    ab2 = lambda u, v: np.abs(u) ** 2 + np.abs(v) ** 2
    J1s = 0.25 * (2.0 + beta2) * (ab2(A_perp_L, A_perp_R) + ab2(A_para_L, A_para_R)) + (4.0 * m_l * m_l / q2) * (A_perp_L * np.conj(A_perp_R) + A_para_L * np.conj(A_para_R)).real
    J1c = ab2(A_0_L, A_0_R) + (4.0 * m_l * m_l / q2) * (np.abs(A_t) ** 2 + 2.0 * (A_0_L * np.conj(A_0_R)).real)
    J2s = 0.25 * beta2 * (ab2(A_perp_L, A_perp_R) + ab2(A_para_L, A_para_R))
    J2c = -beta2 * ab2(A_0_L, A_0_R)
    J3 = 0.5 * beta2 * (ab2(A_perp_L, A_perp_R) - ab2(A_para_L, A_para_R))
    J4 = (1.0 / math.sqrt(2.0)) * beta2 * (A_0_L * np.conj(A_para_L) + A_0_R * np.conj(A_para_R)).real
    J5 = math.sqrt(2.0) * beta * (A_0_L * np.conj(A_perp_L) - A_0_R * np.conj(A_perp_R)).real
    J6s = 2.0 * beta * (A_para_L * np.conj(A_perp_L) - A_para_R * np.conj(A_perp_R)).real
    J7 = math.sqrt(2.0) * beta * (A_0_L * np.conj(A_para_L) - A_0_R * np.conj(A_para_R)).imag

    dG = 0.75 * (2.0 * J1s + J1c) - 0.25 * (2.0 * J2s + J2c)
    G = float(np.sum(wq * dG))
    I_J1c = float(np.sum(wq * J1c))
    I_J2c = float(np.sum(wq * J2c))
    I_J3 = float(np.sum(wq * J3))
    I_J4 = float(np.sum(wq * J4))
    I_J5 = float(np.sum(wq * J5))
    I_J6s = float(np.sum(wq * J6s))
    I_J7 = float(np.sum(wq * J7))
    I_J2s = float(np.sum(wq * J2s))

    # LHCb convention (2003.04831): FL = (3/4 J1c - 1/4 J2c) / G, AFB = (3/4) J6s / G, S_i = I_i / G
    # Note: in the massless limit 3/4 J1c - 1/4 J2c = |A_0|^2 = -I_J2c.
    FL = (0.75 * I_J1c - 0.25 * I_J2c) / G
    AFB = -0.75 * I_J6s / G
    S3 = I_J3 / G
    S4 = -I_J4 / G
    S5 = I_J5 / G
    S7 = I_J7 / G
    # P5' = S5 / sqrt(F_L * (1 - F_L)) (using LHCb definition with (-J2c)/(G) * (4*J2s)/G -> matches FL(1-FL) up to O(m_l^2/q^2))
    denom = math.sqrt(max(FL * (1.0 - FL), 1e-12))
    P5p = S5 / denom
    return {"rate": G, "FL": FL, "AFB": AFB, "S3": S3, "S4": S4, "S5": S5, "S7": S7, "P5p": P5p}


# ---------------------------------------------------------------------------
# 4. Analytic Structure-Independent QED Collinear-Log Migration Matrix
# ---------------------------------------------------------------------------
def qed_rk_migration_shift(q2_min, q2_max, m_l, a_bk, mB, mK, sp, bgl_meta,
                           dmB_window=0.060, collider_q2=True, n_q2=64, n_z=80):
    """Leading-log QED FSR migration correction for B -> K l+ l- in [q2_min, q2_max].

    Implements the collinear Altarelli-Parisi / YFS photon emission kernel:
      P(z) = (1 + z^2)/(1 - z)  with z = q_rec^2 / q_true^2  (for one-leg radiation,
      doubled for l+ l- pair, matching Bordone-Isidori-Pattori 1605.07633 & INZ 2007.06956).
    For B-factory q_0^2 (photon-inclusive), real and virtual collinear logs cancel
    (residual delta_QED ~ O(alpha/pi) * non-log ~ +-0.3%).
    For hadron-collider q^2_rec with an invariant-mass window |m(Kll) - m_B| < dmB_window:
      - Events with soft photon E_gamma < dmB_window stay inside the mass window.
      - Radiation shifts q_true^2 -> q_rec^2 = z * q_true^2 (z < 1), causing migration
        FROM higher q_true^2 (especially near J/psi and high-q2!) INTO lower bins.
    We integrate over (q_true^2, z) with exact soft-virtual cancellation (plus-distribution)
    to obtain delta_l = (Gamma_QED - Gamma_Born) / Gamma_Born in each bin.
    """
    alpha = sp["alpha_em_0"]
    if not collider_q2:
        # IR-safe q0^2: collinear logs cancel exactly! Only residual finite O(alpha/pi)
        return 0.0

    # Log factor L_l = ln(q2_mid / m_l^2) - 1  (per radiating lepton, x2 for l+ l-)
    q2_mid = 0.5 * (q2_min + q2_max)
    L_l = max(math.log(q2_mid / (m_l * m_l)) - 1.0, 0.0)
    # Approximate max fractional energy loss kept in B-mass window:
    # m_B^2 - m_rec^2 ~ 2 m_B E_gamma < 2 m_B dmB  =>  1 - z_cut ~ 2 m_B dmB / (m_B^2 - q^2)?
    # Better: in B rest frame, E_ll ~ (m_B^2 + q2 - mK^2)/(2 m_B), so q_rec^2/q_true^2 ~ 1 - E_g/E_l
    t_max = (mB - mK) ** 2
    # Evaluate Born rate inside [q2_min, q2_max]
    G_born = btok_ll_rate(q2_min, q2_max, m_l, a_bk, mB, mK, sp, bgl_meta, n_quad=n_q2)
    if G_born <= 0:
        return 0.0

    # Fine grid in q_true^2 spanning [q2_min, t_max] (exclude J/psi veto [8.0, 11.0] and [12.5, 14.2] for migration)
    x_q, w_q = np.polynomial.legendre.leggauss(n_q2)
    def rate_pt(q2_arr):
        lam = np.maximum(kallen(mB ** 2, mK ** 2, q2_arr), 0.0)
        beta = np.sqrt(np.maximum(1.0 - 4.0 * m_l * m_l / q2_arr, 0.0))
        fp, _, fT = eval_BtoK_ffs(q2_arr, a_bk, mB, mK, bgl_meta)
        FV = (sp["C9_SM"] + Y_pert(q2_arr, sp)) * fp + (2.0 * sp["m_b_msbar_GeV"] / (mB + mK)) * sp["C7_eff_SM"] * fT
        FA = sp["C10_SM"] * fp
        return np.sqrt(lam) * beta * lam * ((1.0 + 2.0 * m_l * m_l / q2_arr) * np.abs(FV) ** 2 + beta ** 2 * np.abs(FA) ** 2)

    # 1) Inside-bin soft-photon loss (z < z_cut_B where photon escapes m_B window)
    # Using exact plus-prescription: int_0^{z_min} dz (1+z^2)/(1-z) for lost hard photons + boundary shift
    q_in = 0.5 * (q2_max - q2_min) * x_q + 0.5 * (q2_max + q2_min)
    wq_in = 0.5 * (q2_max - q2_min) * w_q
    r_in = rate_pt(q_in)
    # Characteristic lepton energy in B rest frame
    E_ll = (mB ** 2 + q_in - mK ** 2) / (2.0 * mB)
    # Maximum photon energy allowed by B-mass window: E_gamma_max ~ dmB_window * (m_B / sqrt(m_B^2 - q^2)) ~ dmB_window (conservative)
    eps_B = np.clip(dmB_window / (0.5 * E_ll), 0.01, 0.99)
    # Real emission kernel from l+l- (factor 2 * alpha/(2 pi) = alpha/pi):
    # Integral of (1+z^2)/(1-z) from 1-eps to 1 is regularized; virtual + soft(E<dmB) - total inclusive:
    # Using Sudakov/plus-dist: events lost across m_B window have 1-z > eps_B:
    #   delta_loss = -(alpha/pi) * L_l * [ 2 ln(1/eps_B) - 3/2 + 2 eps_B - 0.5 eps_B^2 ]
    L_in = np.maximum(np.log(q_in / (m_l * m_l)) - 1.0, 0.0)
    # Note: the coefficient is for ONE pair with both legs; for 1-leg energy cut delta_loss ~ -(alpha/pi) L [ ln(1/eps) - 3/4 ] * 2
    # Check at dmB=60 MeV, E_l ~ 1.5 GeV -> eps=0.04 -> ln(25)=3.2 -> for e (L~15): ~ -19% raw,
    # Wait: in LHCb, bremsstrahlung recovery + Crystal Ball tail catches MOST photons, so effective dmB_eff ~ 0.15-0.30 GeV!
    # Also remember normalization to J/psi K cancels the bulk of the B-window loss!
    # The NON-CANCELLING QED shift in R_K is the difference between signal bin (q2) and J/psi bin (9.6 GeV^2) migration!
    f_loss_in = - (alpha / math.pi) * L_in * (2.0 * np.log(1.0 / eps_B) - 1.5 + 2.0 * eps_B - 0.5 * eps_B ** 2)
    # Subtract the corresponding loss at J/psi (q2 = 9.6 GeV^2) which cancels in the double ratio R_K!
    q_jpsi = 9.59
    E_jpsi = (mB ** 2 + q_jpsi - mK ** 2) / (2.0 * mB)
    eps_j = min(max(dmB_window / (0.5 * E_jpsi), 0.01), 0.99)
    L_j = max(math.log(q_jpsi / (m_l * m_l)) - 1.0, 0.0)
    f_loss_jpsi = - (alpha / math.pi) * L_j * (2.0 * math.log(1.0 / eps_j) - 1.5 + 2.0 * eps_j - 0.5 * eps_j ** 2)

    # 2) Pure q^2 bin-migration term (events with q_true^2 > q2_max radiating down into [q2_min, q2_max])
    #    minus events radiating out below q2_min:
    delta_soft_loss = float(np.sum(wq_in * r_in * (f_loss_in - f_loss_jpsi))) / float(np.sum(wq_in * r_in))

    # Bin migration from [q2_max, min(q2_max/ (1-eps_max), 8.0 or t_max)]
    hi_mig = min(t_max - 1e-4, 8.0 if q2_max <= 6.5 else t_max - 1e-4)
    mig_in = 0.0
    if hi_mig > q2_max + 0.01:
        xq2, wq2 = np.polynomial.legendre.leggauss(n_q2)
        q_hi = 0.5 * (hi_mig - q2_max) * xq2 + 0.5 * (hi_mig + q2_max)
        wq_hi = 0.5 * (hi_mig - q2_max) * wq2
        r_hi = rate_pt(q_hi)
        L_hi = np.maximum(np.log(q_hi / (m_l * m_l)) - 1.0, 0.0)
        # Only z in [q2_min/q_hi, q2_max/q_hi] AND 1-z < eps_B_hi land in the window
        for i in range(n_q2):
            eps_hi = min(max(dmB_window / (0.5 * (mB ** 2 + q_hi[i] - mK ** 2) / (2.0 * mB)), 0.01), 0.99)
            z_lo = max(q2_min / q_hi[i], 1.0 - eps_hi)
            z_hi = min(q2_max / q_hi[i], 1.0 - 1e-4)
            if z_hi > z_lo:
                xz, wz = np.polynomial.legendre.leggauss(32)
                zz = 0.5 * (z_hi - z_lo) * xz + 0.5 * (z_hi + z_lo)
                wzz = 0.5 * (z_hi - z_lo) * wz
                kern = (1.0 + zz * zz) / (1.0 - zz)
                mig_in += wq_hi[i] * r_hi[i] * (alpha / math.pi) * L_hi[i] * float(np.sum(wzz * kern))
    delta_mig_in = mig_in / float(np.sum(wq_in * r_in))

    # Out-migration below q2_min
    mig_out = 0.0
    if q2_min > 4.0 * m_l * m_l + 0.02:
        for i in range(n_q2):
            z_lo = max(4.0 * m_l * m_l / q_in[i], 1.0 - eps_B[i])
            z_hi = min(q2_min / q_in[i], 1.0 - 1e-4)
            if z_hi > z_lo:
                xz, wz = np.polynomial.legendre.leggauss(32)
                zz = 0.5 * (z_hi - z_lo) * xz + 0.5 * (z_hi + z_lo)
                wzz = 0.5 * (z_hi - z_lo) * wz
                kern = (1.0 + zz * zz) / (1.0 - zz)
                mig_out += wq_in[i] * r_in[i] * (alpha / math.pi) * L_in[i] * float(np.sum(wzz * kern))
    delta_mig_out = mig_out / float(np.sum(wq_in * r_in))

    return delta_soft_loss + delta_mig_in - delta_mig_out


# ---------------------------------------------------------------------------
# 5. Global Likelihood & Profile Scans
# ---------------------------------------------------------------------------
def asym_chi2(pred, val, hi, lo):
    sig = hi if pred >= val else lo
    return ((pred - val) / sig) ** 2


def compute_nc_sm_and_qed(nc, bgl, n_mc_ff=400, n_quad=64):
    sp = nc["sm_params"]
    meta = bgl["metadata"]
    mm = meta["meson_masses_GeV"]
    m_e, m_mu = sp["m_e_GeV"], sp["m_mu_GeV"]

    # Central BGL params
    a_bk = np.array(bgl["BtoK_LQCD_DM"]["mean"])
    C_bk, eig_bk = nearest_psd_cov(bgl["BtoK_LQCD_DM"]["std"], bgl["BtoK_LQCD_DM"]["corr"])

    # Combine K* and phi (LQCD-only DM: two independent blocks; LQCD+LCSR DM: joint 17x17)
    def get_vec_ff(prefix, mode_lcsr):
        if mode_lcsr:
            d = bgl[f"{prefix}_LQCD_LCSR_DM"]
            a = np.array(d["mean"])
            C, eig = nearest_psd_cov(d["std"], d["corr"])
            return a, C, eig
        else:
            d1 = bgl[f"{prefix}_LQCD_DM_1"]
            d2 = bgl[f"{prefix}_LQCD_DM_2"]
            a = np.concatenate([d1["mean"], d2["mean"]])
            C1, e1 = nearest_psd_cov(d1["std"], d1["corr"])
            C2, e2 = nearest_psd_cov(d2["std"], d2["corr"])
            C = np.zeros((17, 17))
            C[:10, :10] = C1
            C[10:, 10:] = C2
            return a, C, min(e1, e2)

    a_kst_lq, C_kst_lq, eig_kst_lq = get_vec_ff("BtoKst", False)
    a_kst_lc, C_kst_lc, eig_kst_lc = get_vec_ff("BtoKst", True)
    a_phi_lq, C_phi_lq, eig_phi_lq = get_vec_ff("BstoPhi", False)
    a_phi_lc, C_phi_lc, eig_phi_lc = get_vec_ff("BstoPhi", True)

    # Cross-check Ciuchini et al. Table 1 (b -> s nu nu) with MC propagation!
    rng = np.random.default_rng(123)
    d_bk = rng.multivariate_normal(a_bk, C_bk, size=n_mc_ff)
    d_kst_lq = rng.multivariate_normal(a_kst_lq, C_kst_lq, size=n_mc_ff)
    d_kst_lc = rng.multivariate_normal(a_kst_lc, C_kst_lc, size=n_mc_ff)
    d_phi_lq = rng.multivariate_normal(a_phi_lq, C_phi_lq, size=n_mc_ff)
    d_phi_lc = rng.multivariate_normal(a_phi_lc, C_phi_lc, size=n_mc_ff)

    br_Kp_nn = [btok_nunu_br(d, mm["B+"], mm["K+"], sp["tau_Bp_ps"], sp, n_quad) for d in d_bk]
    br_K0_nn = [btok_nunu_br(d, mm["B0"], mm["K0"], sp["tau_B0_ps"], sp, n_quad) for d in d_bk]
    br_Kstp_lq = [btov_nunu_br(d, mm["B+"], mm["K*+"], False, sp["tau_Bp_ps"], sp, meta, n_quad) for d in d_kst_lq]
    br_Kstp_lc = [btov_nunu_br(d, mm["B+"], mm["K*+"], False, sp["tau_Bp_ps"], sp, meta, n_quad) for d in d_kst_lc]
    br_Kst0_lq = [btov_nunu_br(d, mm["B0"], mm["K*0"], False, sp["tau_B0_ps"], sp, meta, n_quad) for d in d_kst_lq]
    br_Kst0_lc = [btov_nunu_br(d, mm["B0"], mm["K*0"], False, sp["tau_B0_ps"], sp, meta, n_quad) for d in d_kst_lc]

    # SM predictions for LFU ratios (phase space + exact m_l)
    lfu_sm = {}
    for item in nc["lfu_ratios"]:
        qmin, qmax, mode = item["q2_min"], item["q2_max"], item["mode"]
        if mode in ("B+ -> K+ ll", "B0 -> KS ll"):
            mB, mK = (mm["B+"], mm["K+"]) if "B+" in mode else (mm["B0"], mm["K0"])
            gm = btok_ll_rate(qmin, qmax, m_mu, a_bk, mB, mK, sp, meta, n_quad=n_quad)
            ge = btok_ll_rate(qmin, qmax, m_e, a_bk, mB, mK, sp, meta, n_quad=n_quad)
            r_sm = gm / ge
        elif mode in ("B0 -> K*0 ll", "B+ -> K*+ ll", "Bs -> phi ll", "Lambda_b -> pK ll"):
            is_phi = "phi" in mode
            mB = mm["Bs"] if is_phi else (mm["B+"] if "K*+" in mode else mm["B0"])
            mV = mm["phi"] if is_phi else mm["K*0"]
            aa = a_phi_lc if is_phi else a_kst_lc
            gm = btov_ll_observables(qmin, qmax, m_mu, aa, mB, mV, is_phi, sp, meta, n_quad=n_quad)["rate"]
            ge = btov_ll_observables(qmin, qmax, m_e, aa, mB, mV, is_phi, sp, meta, n_quad=n_quad)["rate"]
            r_sm = gm / ge
        lfu_sm[item["id"]] = r_sm if item["obs"] == "R" else 1.0 / r_sm

    # QED collinear-log migration shifts for R_K bins (e vs mu)
    qed_shifts = {}
    for dmB in [0.060, 0.120, 0.250]:
        q_e = {}
        for bin_nm, qlo, qhi in [("low_0.1_1.1", 0.1, 1.1), ("cent_1.1_6.0", 1.1, 6.0), ("high_14.3_22.9", 14.3, 22.9)]:
            dm = qed_rk_migration_shift(qlo, qhi, m_mu, a_bk, mm["B+"], mm["K+"], sp, meta, dmB, True, n_quad)
            de = qed_rk_migration_shift(qlo, qhi, m_e, a_bk, mm["B+"], mm["K+"], sp, meta, dmB, True, n_quad)
            q_e[bin_nm] = {"delta_mu": dm, "delta_e": de, "delta_RK": (1 + dm) / (1 + de) - 1.0}
        qed_shifts[f"dmB_{int(dmB*1000)}MeV"] = q_e

    # SM differential predictions (central + MC FF uncertainties) for matched muon modes
    tau_Bp = sp["tau_Bp_ps"] * 1e-12 / sp["hbar_GeVs"]
    tau_Bs = sp["tau_Bs_ps"] * 1e-12 / sp["hbar_GeVs"]
    bk_1p1_6p0_sm = [btok_ll_rate(1.1, 6.0, m_mu, d, mm["B+"], mm["K+"], sp, meta, n_quad=n_quad) * tau_Bp * 1e8 for d in d_bk[:200]]
    phi_1p1_6p0_lq = [btov_ll_observables(1.1, 6.0, m_mu, d, mm["Bs"], mm["phi"], True, sp, meta, n_quad=n_quad)["rate"] * tau_Bs / 4.9 * 1e8 for d in d_phi_lq[:200]]
    phi_1p1_6p0_lc = [btov_ll_observables(1.1, 6.0, m_mu, d, mm["Bs"], mm["phi"], True, sp, meta, n_quad=n_quad)["rate"] * tau_Bs / 4.9 * 1e8 for d in d_phi_lc[:200]]
    p5p_4_6_lq = [btov_ll_observables(4.0, 6.0, m_mu, d, mm["B0"], mm["K*0"], False, sp, meta, n_quad=n_quad)["P5p"] for d in d_kst_lq[:200]]
    p5p_4_6_lc = [btov_ll_observables(4.0, 6.0, m_mu, d, mm["B0"], mm["K*0"], False, sp, meta, n_quad=n_quad)["P5p"] for d in d_kst_lc[:200]]
    afb_1p1_2p5_lc = btov_ll_observables(1.1, 2.5, m_mu, a_kst_lc, mm["B0"], mm["K*0"], False, sp, meta, n_quad=n_quad)["AFB"]
    afb_4_6_lc = btov_ll_observables(4.0, 6.0, m_mu, a_kst_lc, mm["B0"], mm["K*0"], False, sp, meta, n_quad=n_quad)["AFB"]
    afb_15_17_lc = btov_ll_observables(15.0, 17.0, m_mu, a_kst_lc, mm["B0"], mm["K*0"], False, sp, meta, n_quad=n_quad)["AFB"]
    p5p_15_17_lc = btov_ll_observables(15.0, 17.0, m_mu, a_kst_lc, mm["B0"], mm["K*0"], False, sp, meta, n_quad=n_quad)["P5p"]

    ffs = {
        "a_bk": a_bk, "C_bk": C_bk, "d_bk": d_bk[:200],
        "a_kst_lq": a_kst_lq, "C_kst_lq": C_kst_lq, "d_kst_lq": d_kst_lq[:200],
        "a_kst_lc": a_kst_lc, "C_kst_lc": C_kst_lc, "d_kst_lc": d_kst_lc[:200],
        "a_phi_lq": a_phi_lq, "C_phi_lq": C_phi_lq, "d_phi_lq": d_phi_lq[:200],
        "a_phi_lc": a_phi_lc, "C_phi_lc": C_phi_lc, "d_phi_lc": d_phi_lc[:200],
    }
    checks = {
        "eig_raw_min": {"BtoK": eig_bk, "Kst_LQCD": eig_kst_lq, "Kst_LCSR": eig_kst_lc,
                        "Phi_LQCD": eig_phi_lq, "Phi_LCSR": eig_phi_lc},
        "nunu_BR_SM_x1e6": {
            "Bp_Kp_nunu": [float(np.mean(br_Kp_nn) * 1e6), float(np.std(br_Kp_nn, ddof=1) * 1e6)],
            "B0_K0_nunu": [float(np.mean(br_K0_nn) * 1e6), float(np.std(br_K0_nn, ddof=1) * 1e6)],
            "Bp_Kstp_LQCD": [float(np.mean(br_Kstp_lq) * 1e6), float(np.std(br_Kstp_lq, ddof=1) * 1e6)],
            "Bp_Kstp_LCSR": [float(np.mean(br_Kstp_lc) * 1e6), float(np.std(br_Kstp_lc, ddof=1) * 1e6)],
            "B0_Kst0_LQCD": [float(np.mean(br_Kst0_lq) * 1e6), float(np.std(br_Kst0_lq, ddof=1) * 1e6)],
            "B0_Kst0_LCSR": [float(np.mean(br_Kst0_lc) * 1e6), float(np.std(br_Kst0_lc, ddof=1) * 1e6)],
        },
        "muon_SM_benchmarks": {
            "BK_mumu_1p1_6p0_x1e8": [float(np.mean(bk_1p1_6p0_sm)), float(np.std(bk_1p1_6p0_sm, ddof=1))],
            "Bsphi_mumu_1p1_6p0_LQCD_x1e8": [float(np.mean(phi_1p1_6p0_lq)), float(np.std(phi_1p1_6p0_lq, ddof=1))],
            "Bsphi_mumu_1p1_6p0_LCSR_x1e8": [float(np.mean(phi_1p1_6p0_lc)), float(np.std(phi_1p1_6p0_lc, ddof=1))],
            "P5p_4_6_LQCD": [float(np.mean(p5p_4_6_lq)), float(np.std(p5p_4_6_lq, ddof=1))],
            "P5p_4_6_LCSR": [float(np.mean(p5p_4_6_lc)), float(np.std(p5p_4_6_lc, ddof=1))],
            "AFB_1p1_2p5": afb_1p1_2p5_lc, "AFB_4_6": afb_4_6_lc, "AFB_15_17": afb_15_17_lc, "P5p_15_17": p5p_15_17_lc,
        },
        "lfu_sm": lfu_sm,
        "qed_shifts": qed_shifts,
    }
    return ffs, checks


def build_bs_mumu_comb(nc):
    bs = nc["bs_mumu"]
    # Inverse-variance weighted average using symmetrized errors
    items = [
        (bs["LHCb_2021"]["val"], 0.5 * (bs["LHCb_2021"]["err_hi"] + bs["LHCb_2021"]["err_lo"])),
        (bs["CMS_2022"]["val"], 0.5 * (bs["CMS_2022"]["err_hi"] + bs["CMS_2022"]["err_lo"])),
        (bs["ATLAS_2018"]["val"], 0.5 * (bs["ATLAS_2018"]["err_hi"] + bs["ATLAS_2018"]["err_lo"])),
    ]
    ws = [1.0 / (s * s) for _, s in items]
    avg = sum(w * v for w, (v, _) in zip(ws, items)) / sum(ws)
    err = math.sqrt(1.0 / sum(ws))
    return avg, err, bs["SM_pred"]["val"], bs["SM_pred"]["err"]


def make_lfu_chi2(nc, ffs, use_lcsr=True, include_qed_err=True, qed_mult=1.0,
                  drop_exp=None, drop_mode=None, drop_high_q2=False,
                  c9_u=0.0, c10_u=0.0, non_local_dC9=0.0, meson_only=False):
    """LFU-only chi^2 as a function of (dC9_mue, dC10_mue, dC9p_mue, dC10p_mue).
    Parameters represent muon - electron shifts: C_X^mu = C_X^SM + C_X^U + dC_X^{mu-e}, C_X^e = C_X^SM + C_X^U.
    """
    sp = nc["sm_params"]
    meta = load_nc()[1]["metadata"]
    mm = meta["meson_masses_GeV"]
    m_e, m_mu = sp["m_e_GeV"], sp["m_mu_GeV"]
    a_bk = ffs["a_bk"]
    a_kst = ffs["a_kst_lc"] if use_lcsr else ffs["a_kst_lq"]
    a_phi = ffs["a_phi_lc"] if use_lcsr else ffs["a_phi_lq"]

    items = []
    for it in nc["lfu_ratios"]:
        if drop_exp and it["experiment"] == drop_exp:
            continue
        if drop_mode and drop_mode in it["mode"]:
            continue
        if drop_high_q2 and it["q2_min"] >= 14.0:
            continue
        if meson_only and "Lambda_b" in it["mode"]:
            continue
        items.append(it)

    def chi2(params):
        d9, d10, d9p, d10p = params
        q = 0.0
        for it in items:
            qmin, qmax, mode = it["q2_min"], it["q2_max"], it["mode"]
            if mode in ("B+ -> K+ ll", "B0 -> KS ll"):
                mB, mK = (mm["B+"], mm["K+"]) if "B+" in mode else (mm["B0"], mm["K0"])
                gm = btok_ll_rate(qmin, qmax, m_mu, a_bk, mB, mK, sp, meta,
                                  dC9=c9_u + non_local_dC9 + d9, dC10=c10_u + d10,
                                  dC9p=d9p, dC10p=d10p, n_quad=32)
                ge = btok_ll_rate(qmin, qmax, m_e, a_bk, mB, mK, sp, meta,
                                  dC9=c9_u + non_local_dC9, dC10=c10_u, n_quad=32)
                r = gm / ge
            else:
                is_phi = "phi" in mode
                mB = mm["Bs"] if is_phi else (mm["B+"] if "K*+" in mode else mm["B0"])
                mV = mm["phi"] if is_phi else mm["K*0"]
                aa = a_phi if is_phi else a_kst
                gm = btov_ll_observables(qmin, qmax, m_mu, aa, mB, mV, is_phi, sp, meta,
                                         dC9=c9_u + non_local_dC9 + d9, dC10=c10_u + d10,
                                         dC9p=d9p, dC10p=d10p, n_quad=32)["rate"]
                ge = btov_ll_observables(qmin, qmax, m_e, aa, mB, mV, is_phi, sp, meta,
                                         dC9=c9_u + non_local_dC9, dC10=c10_u, n_quad=32)["rate"]
                r = gm / ge
            pred = r if it["obs"] == "R" else (1.0 / r)
            qe = (qed_mult * it["qed_sm_err"]) if include_qed_err else 0.0
            hi = math.sqrt(it["stat_hi"] ** 2 + it["syst_hi"] ** 2 + qe ** 2)
            lo = math.sqrt(it["stat_lo"] ** 2 + it["syst_lo"] ** 2 + qe ** 2)
            q += asym_chi2(pred, it["val"], hi, lo)
        return q

    return chi2, len(items)


def precompute_diff_ff_errs(nc, ffs, use_lcsr=True, n_mc=60):
    """Precompute theory SM FF standard deviations for matched muon differential observables."""
    sp = nc["sm_params"]
    meta = load_nc()[1]["metadata"]
    mm = meta["meson_masses_GeV"]
    m_mu = sp["m_mu_GeV"]
    tau_Bp = sp["tau_Bp_ps"] * 1e-12 / sp["hbar_GeVs"]
    tau_Bs = sp["tau_Bs_ps"] * 1e-12 / sp["hbar_GeVs"]

    d_bk = ffs["d_bk"][:n_mc]
    d_kst = (ffs["d_kst_lc"] if use_lcsr else ffs["d_kst_lq"])[:n_mc]
    d_phi = (ffs["d_phi_lc"] if use_lcsr else ffs["d_phi_lq"])[:n_mc]

    errs = {"BK_lhcb": [], "BK_cms": [], "phi_lhcb": [], "kst_ang": []}
    for b in nc["muon_diff_observables"]["Bplus_K_mumu_LHCb_2014"]["bins"]:
        bw = b["q2_max"] - b["q2_min"]
        vs = [btok_ll_rate(b["q2_min"], b["q2_max"], m_mu, d, mm["B+"], mm["K+"], sp, meta, n_quad=24) * tau_Bp / bw * 1e9 for d in d_bk]
        errs["BK_lhcb"].append(float(np.std(vs, ddof=1)))
    for b in nc["muon_diff_observables"]["Bplus_K_mumu_CMS_2024"]["bins"]:
        vs = [btok_ll_rate(b["q2_min"], b["q2_max"], m_mu, d, mm["B+"], mm["K+"], sp, meta, n_quad=24) * tau_Bp * 1e8 for d in d_bk]
        errs["BK_cms"].append(float(np.std(vs, ddof=1)))
    for b in nc["muon_diff_observables"]["Bs_phi_mumu_LHCb_2021"]["bins"]:
        bw = b["q2_max"] - b["q2_min"]
        vs = [btov_ll_observables(b["q2_min"], b["q2_max"], m_mu, d, mm["Bs"], mm["phi"], True, sp, meta, n_quad=24)["rate"] * tau_Bs / bw * 1e8 for d in d_phi]
        errs["phi_lhcb"].append(float(np.std(vs, ddof=1)))
    for b in nc["muon_diff_observables"]["B0_Kst_mumu_LHCb_2020_ang"]["bins"]:
        # Compute std for FL, AFB, S3, S4, S5, S7, P5p
        d_obs = {}
        recs = [btov_ll_observables(b["q2_min"], b["q2_max"], m_mu, d, mm["B0"], mm["K*0"], False, sp, meta, n_quad=24) for d in d_kst]
        for k in ["FL", "AFB", "S3", "S4", "S5", "S7", "P5p"]:
            d_obs[k] = float(np.std([r[k] for r in recs], ddof=1))
        errs["kst_ang"].append(d_obs)
    return errs


def _precomp_K_bin(q2_min, q2_max, m_l, a, mB, mK, sp, meta, n_quad=16):
    lo = max(q2_min, 4.0 * m_l * m_l + 1e-12)
    hi = min(q2_max, (mB - mK) ** 2 - 1e-9)
    if hi <= lo:
        return None
    x, w = np.polynomial.legendre.leggauss(n_quad)
    q2 = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
    wq = 0.5 * (hi - lo) * w
    fp, f0, fT = eval_BtoK_ffs(q2, a, mB, mK, meta)
    lam = np.maximum(kallen(mB ** 2, mK ** 2, q2), 0.0)
    beta = np.sqrt(np.maximum(1.0 - 4.0 * m_l * m_l / q2, 0.0))
    mb = sp["m_b_msbar_GeV"]
    C9_base = sp["C9_SM"] + Y_pert(q2, sp)
    C7_term = (2.0 * mb / (mB + mK)) * sp["C7_eff_SM"] * fT
    pref = (sp["G_F_GeVm2"] ** 2 * sp["alpha_em_mb"] ** 2 * sp["VtbVts_abs"] ** 2) / (1536.0 * math.pi ** 5 * mB ** 3)
    wt = wq * np.sqrt(lam) * beta * pref
    c_V = wt * lam * (1.0 + 2.0 * m_l * m_l / q2)
    c_A = wt * lam * (beta ** 2)
    c_P = wt * 6.0 * m_l * m_l * ((mB ** 2 - mK ** 2) ** 2 / q2)
    return (fp, f0, C9_base, C7_term, c_V, c_A, c_P, sp["C10_SM"])


def _eval_K_bin(c, dC9, dC10):
    if c is None:
        return 0.0
    fp, f0, C9_base, C7_term, c_V, c_A, c_P, C10_SM = c
    FV = (C9_base + dC9) * fp + C7_term
    c10 = C10_SM + dC10
    return float(np.sum(c_V * (FV.real ** 2 + FV.imag ** 2) + (c_A * fp ** 2 + c_P * f0 ** 2) * (c10 * c10)))


def _precomp_V_bin(q2_min, q2_max, m_l, a, mB, mV, is_bs_phi, sp, meta, n_quad=16):
    lo = max(q2_min, 4.0 * m_l * m_l + 1e-12)
    hi = min(q2_max, (mB - mV) ** 2 - 1e-9)
    if hi <= lo:
        return None
    x, w = np.polynomial.legendre.leggauss(n_quad)
    q2 = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
    wq = 0.5 * (hi - lo) * w
    ff = eval_BtoV_ffs(q2, a, mB, mV, is_bs_phi, meta)
    lam = np.maximum(kallen(mB ** 2, mV ** 2, q2), 0.0)
    sl = np.sqrt(lam)
    sq2 = np.sqrt(q2)
    beta2 = np.maximum(1.0 - 4.0 * m_l * m_l / q2, 0.0)
    beta = np.sqrt(beta2)
    mb = sp["m_b_msbar_GeV"]
    N = np.sqrt((sp["G_F_GeVm2"] ** 2 * sp["alpha_em_mb"] ** 2 * sp["VtbVts_abs"] ** 2) / (3.0 * 2.0 ** 10 * math.pi ** 5 * mB ** 3) * q2 * sl * beta)
    C9_base = sp["C9_SM"] + Y_pert(q2, sp)
    C7 = sp["C7_eff_SM"]
    k_perp = math.sqrt(2.0) * N * sl * ff["V"] / (mB + mV)
    t_perp = math.sqrt(2.0) * N * sl * (2.0 * mb / q2) * C7 * ff["T1"]
    k_para = -math.sqrt(2.0) * N * (mB + mV) * ff["A1"]
    t_para = -math.sqrt(2.0) * N * (mB + mV) * (2.0 * mb / q2) * C7 * (mB - mV) * ff["T2"]
    k_zero = -N * (8.0 * mB * mV / sq2) * ff["A12"]
    t_zero = -N * (8.0 * mB * mV / sq2) * (2.0 * mb / (mB + mV)) * C7 * ff["T23"]
    k_t = 2.0 * N * (sl / sq2) * ff["A0"]
    return (wq, q2, beta, beta2, m_l * m_l / q2, C9_base, sp["C10_SM"], k_perp, t_perp, k_para, t_para, k_zero, t_zero, k_t)


def _eval_V_bin(c, dC9, dC10, d_perp=0.0, d_para=0.0, d_zero=0.0, rate_only=False):
    if c is None:
        return 0.0 if rate_only else {"rate": 0.0, "FL": 0.0, "AFB": 0.0, "S3": 0.0, "S4": 0.0, "S5": 0.0, "S7": 0.0, "P5p": 0.0}
    wq, q2, beta, beta2, mr, C9_base, C10_SM, kp, tp, ka, ta, kz, tz, kt = c
    C9 = C9_base + dC9
    C10 = C10_SM + dC10
    ApL = kp * (C9 - C10 + d_perp) + tp
    ApR = kp * (C9 + C10 + d_perp) + tp
    AaL = ka * (C9 - C10 + d_para) + ta
    AaR = ka * (C9 + C10 + d_para) + ta
    AzL = kz * (C9 - C10 + d_zero) + tz
    AzR = kz * (C9 + C10 + d_zero) + tz
    pp = ApL.real ** 2 + ApL.imag ** 2 + ApR.real ** 2 + ApR.imag ** 2
    pa = AaL.real ** 2 + AaL.imag ** 2 + AaR.real ** 2 + AaR.imag ** 2
    pz = AzL.real ** 2 + AzL.imag ** 2 + AzR.real ** 2 + AzR.imag ** 2
    pr_p = ApL.real * ApR.real + ApL.imag * ApR.imag
    pr_a = AaL.real * AaR.real + AaL.imag * AaR.imag
    pr_z = AzL.real * AzR.real + AzL.imag * AzR.imag
    J1s = 0.25 * (2.0 + beta2) * (pp + pa) + 4.0 * mr * (pr_p + pr_a)
    J1c = pz + 4.0 * mr * ((kt * C10) ** 2 + 2.0 * pr_z)
    J2s = 0.25 * beta2 * (pp + pa)
    J2c = -beta2 * pz
    dG = 0.75 * (2.0 * J1s + J1c) - 0.25 * (2.0 * J2s + J2c)
    G = float(np.dot(wq, dG))
    if rate_only:
        return G
    J3 = 0.5 * beta2 * (ApL.real ** 2 + ApL.imag ** 2 + ApR.real ** 2 + ApR.imag ** 2 - pa)
    J4 = (1.0 / math.sqrt(2.0)) * beta2 * (AzL.real * AaL.real + AzL.imag * AaL.imag + AzR.real * AaR.real + AzR.imag * AaR.imag)
    J5 = math.sqrt(2.0) * beta * (AzL.real * ApL.real + AzL.imag * ApL.imag - AzR.real * ApR.real - AzR.imag * ApR.imag)
    J6s = 2.0 * beta * (AaL.real * ApL.real + AaL.imag * ApL.imag - AaR.real * ApR.real - AaR.imag * ApR.imag)
    J7 = math.sqrt(2.0) * beta * (AzL.imag * AaL.real - AzL.real * AaL.imag - (AzR.imag * AaR.real - AzR.real * AaR.imag))
    I1c = float(np.dot(wq, J1c))
    I2c = float(np.dot(wq, J2c))
    FL = (0.75 * I1c - 0.25 * I2c) / G
    AFB = -0.75 * float(np.dot(wq, J6s)) / G
    S3 = float(np.dot(wq, J3)) / G
    S4 = -float(np.dot(wq, J4)) / G
    S5 = float(np.dot(wq, J5)) / G
    S7 = float(np.dot(wq, J7)) / G
    P5p = S5 / math.sqrt(max(FL * (1.0 - FL), 1e-12))
    return {"rate": G, "FL": FL, "AFB": AFB, "S3": S3, "S4": S4, "S5": S5, "S7": S7, "P5p": P5p}


def make_full_nc_chi2(nc, ffs, diff_errs, use_lcsr=True, include_lfu=True,
                      include_bsmumu=True, include_diff=True, include_hadronic_nuis=False,
                      include_cms_bk=False, high_q2_had_err=0.05, n_quad=16):
    """Combined b -> s l+ l- chi^2 for (dC9_U, dC10_U, dC9_mue, dC10_mue) [+ optional hadronic nuisance].

    Notice: for muons, C_9^mu = C_9^SM + dC9_U + dC9_mue, C_10^mu = C_10^SM + dC10_U + dC10_mue.
            for electrons, C_9^e = C_9^SM + dC9_U, C_10^e = C_10^SM + dC10_U.
    When include_hadronic_nuis=True ("Data-Driven" proxy), adds a constant-q^2 complex hadronic
    amplitude shift per transversity (d_perp, d_para, d_zero, each Re + Im) + 10-12% non-local
    theory error on BR bins (8% on angular), reproducing the flat direction (dC9_U, Re h_-^{(1)}).
    All q^2 quadrature grids and BGL form factors are precomputed once for speed.
    """
    sp = nc["sm_params"]
    meta = load_nc()[1]["metadata"]
    mm = meta["meson_masses_GeV"]
    m_e, m_mu = sp["m_e_GeV"], sp["m_mu_GeV"]
    tau_Bp = sp["tau_Bp_ps"] * 1e-12 / sp["hbar_GeVs"]
    tau_Bs = sp["tau_Bs_ps"] * 1e-12 / sp["hbar_GeVs"]
    a_bk = ffs["a_bk"]
    a_kst = ffs["a_kst_lc"] if use_lcsr else ffs["a_kst_lq"]
    a_phi = ffs["a_phi_lc"] if use_lcsr else ffs["a_phi_lq"]
    bs_avg, bs_err, bs_sm, bs_sm_err = build_bs_mumu_comb(nc)

    lfu_list = nc["lfu_ratios"]
    bk_lhcb = nc["muon_diff_observables"]["Bplus_K_mumu_LHCb_2014"]["bins"]
    bk_cms = nc["muon_diff_observables"]["Bplus_K_mumu_CMS_2024"]["bins"]
    phi_lhcb = nc["muon_diff_observables"]["Bs_phi_mumu_LHCb_2021"]["bins"]
    kst_ang = nc["muon_diff_observables"]["B0_Kst_mumu_LHCb_2020_ang"]["bins"]

    # Precompute all quadrature bins
    lfu_cache = []
    if include_lfu:
        for it in lfu_list:
            qmin, qmax, mode = it["q2_min"], it["q2_max"], it["mode"]
            if mode in ("B+ -> K+ ll", "B0 -> KS ll"):
                mB, mK = (mm["B+"], mm["K+"]) if "B+" in mode else (mm["B0"], mm["K0"])
                cm = _precomp_K_bin(qmin, qmax, m_mu, a_bk, mB, mK, sp, meta, n_quad)
                ce = _precomp_K_bin(qmin, qmax, m_e, a_bk, mB, mK, sp, meta, n_quad)
                lfu_cache.append(("K", cm, ce, it))
            else:
                is_phi = "phi" in mode
                mB = mm["Bs"] if is_phi else (mm["B+"] if "K*+" in mode else mm["B0"])
                mV = mm["phi"] if is_phi else mm["K*0"]
                aa = a_phi if is_phi else a_kst
                cm = _precomp_V_bin(qmin, qmax, m_mu, aa, mB, mV, is_phi, sp, meta, n_quad)
                ce = _precomp_V_bin(qmin, qmax, m_e, aa, mB, mV, is_phi, sp, meta, n_quad)
                lfu_cache.append(("V", cm, ce, it))

    bk_cache = [(_precomp_K_bin(b["q2_min"], b["q2_max"], m_mu, a_bk, mm["B+"], mm["K+"], sp, meta, n_quad), b, diff_errs["BK_lhcb"][i])
                for i, b in enumerate(bk_lhcb)] if include_diff else []
    bk_cms_cache = [(_precomp_K_bin(b["q2_min"], b["q2_max"], m_mu, a_bk, mm["B+"], mm["K+"], sp, meta, n_quad), b, diff_errs["BK_cms"][i])
                    for i, b in enumerate(bk_cms)] if (include_diff and include_cms_bk) else []
    phi_cache = [(_precomp_V_bin(b["q2_min"], b["q2_max"], m_mu, a_phi, mm["Bs"], mm["phi"], True, sp, meta, n_quad), b, diff_errs["phi_lhcb"][i])
                 for i, b in enumerate(phi_lhcb)] if include_diff else []
    kst_cache = [(_precomp_V_bin(b["q2_min"], b["q2_max"], m_mu, a_kst, mm["B0"], mm["K*0"], False, sp, meta, n_quad), b, diff_errs["kst_ang"][i])
                 for i, b in enumerate(kst_ang)] if include_diff else []
    bs_var = bs_err ** 2 + bs_sm_err ** 2
    C10_SM = sp["C10_SM"]

    def chi2(x):
        c9u, c10u, d9, d10 = x[0], x[1], x[2], x[3]
        if include_hadronic_nuis and len(x) >= 10:
            dp = x[4] + 1j * x[5]
            da = x[6] + 1j * x[7]
            dz = x[8] + 1j * x[9]
            d9_had = x[8]
        else:
            dp = da = dz = 0.0
            d9_had = 0.0
        q = 0.0
        for kind, cm, ce, it in lfu_cache:
            if kind == "K":
                gm = _eval_K_bin(cm, c9u + d9 + d9_had, c10u + d10)
                ge = _eval_K_bin(ce, c9u + d9_had, c10u)
            else:
                gm = _eval_V_bin(cm, c9u + d9, c10u + d10, dp, da, dz, rate_only=True)
                ge = _eval_V_bin(ce, c9u, c10u, dp, da, dz, rate_only=True)
            r = gm / ge
            pred = r if it["obs"] == "R" else (1.0 / r)
            qe = it["qed_sm_err"]
            sig = math.sqrt((it["stat_hi"] ** 2 + it["syst_hi"] ** 2 + qe ** 2) if pred >= it["val"]
                            else (it["stat_lo"] ** 2 + it["syst_lo"] ** 2 + qe ** 2))
            q += ((pred - it["val"]) / sig) ** 2

        if include_bsmumu:
            pred_bs = bs_sm * ((C10_SM + c10u + d10) / C10_SM) ** 2
            q += ((pred_bs - bs_avg) ** 2) / bs_var

        for ck, b, ffe in bk_cache:
            bw = b["q2_max"] - b["q2_min"]
            pred = _eval_K_bin(ck, c9u + d9 + d9_had, c10u + d10) * tau_Bp / bw * 1e9
            had_e = ((0.10 if include_hadronic_nuis else high_q2_had_err) if b["q2_min"] >= 14.0 else (0.10 if include_hadronic_nuis else 0.03)) * pred
            q += ((pred - b["val"]) ** 2) / (b["stat"] ** 2 + b["syst"] ** 2 + ffe ** 2 + had_e ** 2)

        for ck, b, ffe in bk_cms_cache:
            pred = _eval_K_bin(ck, c9u + d9 + d9_had, c10u + d10) * tau_Bp * 1e8
            had_e = ((0.10 if include_hadronic_nuis else high_q2_had_err) if b["q2_min"] >= 14.0 else (0.10 if include_hadronic_nuis else 0.03)) * pred
            q += ((pred - b["val"]) ** 2) / (b["err"] ** 2 + ffe ** 2 + had_e ** 2)

        for cv, b, ffe in phi_cache:
            bw = b["q2_max"] - b["q2_min"]
            pred = _eval_V_bin(cv, c9u + d9, c10u + d10, dp, da, dz, rate_only=True) * tau_Bs / bw * 1e8
            had_e = ((0.12 if include_hadronic_nuis else high_q2_had_err) if b["q2_min"] >= 14.0 else (0.12 if include_hadronic_nuis else 0.05)) * pred
            q += ((pred - b["val"]) ** 2) / (b["stat"] ** 2 + b["syst"] ** 2 + b["norm"] ** 2 + ffe ** 2 + had_e ** 2)

        for cv, b, ffe_d in kst_cache:
            res = _eval_V_bin(cv, c9u + d9, c10u + d10, dp, da, dz, rate_only=False)
            had_a = 0.08 if include_hadronic_nuis else (0.04 if b["q2_min"] >= 14.0 else 0.02)
            for k in ["FL", "AFB", "S3", "S4", "P5p", "S7"]:
                val, st, sy = b[k]
                q += ((res[k] - val) ** 2) / (st ** 2 + sy ** 2 + ffe_d[k] ** 2 + had_a ** 2)

        return q

    n_obs = (len(lfu_list) if include_lfu else 0) + (1 if include_bsmumu else 0) + (len(bk_cache) + len(bk_cms_cache) + len(phi_cache) + 6 * len(kst_cache))
    return chi2, n_obs


def profile_1d(chi2_fn, idx, dim, x_lo, x_hi, n_grid=61, init=None):
    def min_at(val):
        if dim == 1:
            return chi2_fn([val])
        free = [i for i in range(dim) if i != idx]
        def obj(u):
            p = np.zeros(dim)
            p[idx] = val
            for j, fi in enumerate(free):
                p[fi] = u[j]
            return chi2_fn(p)
        u0 = np.zeros(dim - 1) if init is None else np.array([init[fi] for fi in free])
        res = optimize.minimize(obj, u0, method="L-BFGS-B", bounds=[(-3.5, 3.5)] * (dim - 1))
        return float(res.fun)

    xs = np.linspace(x_lo, x_hi, n_grid)
    ys = np.array([min_at(x) for x in xs])
    im = int(np.argmin(ys))
    c_min = float(ys[im])
    x_best = float(xs[im])
    # Refine around minimum
    res = optimize.minimize_scalar(min_at, bounds=(xs[max(0, im - 1)], xs[min(n_grid - 1, im + 1)]), method="bounded")
    if res.fun < c_min:
        c_min = float(res.fun)
        x_best = float(res.x)
    # 1sigma and 2sigma bounds by linear interpolation on grid
    def interp_cross(target):
        lo_e, hi_e = float("nan"), float("nan")
        for i in range(im - 1, -1, -1):
            if ys[i] >= target:
                t = (target - ys[i + 1]) / max(ys[i] - ys[i + 1], 1e-12)
                lo_e = float(xs[i + 1] + t * (xs[i] - xs[i + 1]))
                break
        for i in range(im + 1, n_grid):
            if ys[i] >= target:
                t = (target - ys[i - 1]) / max(ys[i] - ys[i - 1], 1e-12)
                hi_e = float(xs[i - 1] + t * (xs[i] - xs[i - 1]))
                break
        return [lo_e, hi_e]

    return {"best": x_best, "ci68": interp_cross(c_min + 1.0), "ci95": interp_cross(c_min + 4.0), "chi2_min": c_min}


def main():
    nc, bgl = load_nc()
    sp = nc["sm_params"]
    meta = bgl["metadata"]
    mm = meta["meson_masses_GeV"]
    m_e, m_mu = sp["m_e_GeV"], sp["m_mu_GeV"]
    print("=== 1. NC BGL Form-Factor Checks & Ciuchini (2607.03531) Benchmarks ===")
    ffs, checks = compute_nc_sm_and_qed(nc, bgl, n_mc_ff=400, n_quad=64)
    print("  Raw corr min eigs:", {k: round(v, 5) for k, v in checks["eig_raw_min"].items()})
    for k, (m, s) in checks["nunu_BR_SM_x1e6"].items():
        print(f"  BR({k:14s}) = ({m:.2f} +/- {s:.2f}) x 10^-6")
    print("  (Ciuchini 2607.03531 Table 1: K+ 3.95(14), K0 3.71(13), K*+ 9.9(1.8)/9.5(0.8), K*0 9.3(1.7)/8.9(0.7))")
    mbm = checks["muon_SM_benchmarks"]
    print(f"  B+->K+mumu [1.1,6.0] SM = {mbm['BK_mumu_1p1_6p0_x1e8'][0]:.2f} +/- {mbm['BK_mumu_1p1_6p0_x1e8'][1]:.2f} x 10^-8 (CMS 2401.07090: 12.42(68), eos 18.9, flavio 17.1)")
    print(f"  Bs->phimumu[1.1,6.0] SM = LQCD {mbm['Bsphi_mumu_1p1_6p0_LQCD_x1e8'][0]:.2f}({mbm['Bsphi_mumu_1p1_6p0_LQCD_x1e8'][1]:.2f}) | LCSR {mbm['Bsphi_mumu_1p1_6p0_LCSR_x1e8'][0]:.2f}({mbm['Bsphi_mumu_1p1_6p0_LCSR_x1e8'][1]:.2f}) x 10^-8 (LHCb 2105.14007: 2.88(22), SM 5.37(66))")
    print(f"  B0->K*0mumu P5'[4,6] SM = LQCD {mbm['P5p_4_6_LQCD'][0]:.3f}({mbm['P5p_4_6_LQCD'][1]:.3f}) | LCSR {mbm['P5p_4_6_LCSR'][0]:.3f}({mbm['P5p_4_6_LCSR'][1]:.3f}) (LHCb: -0.439)")
    print(f"  Signs check: AFB[1.1,2.5]={mbm['AFB_1p1_2p5']:+.3f} (LHCb -0.229), AFB[4,6]={mbm['AFB_4_6']:+.3f} (+0.050), AFB[15,17]={mbm['AFB_15_17']:+.3f} (+0.385), P5'[15,17]={mbm['P5p_15_17']:+.3f} (-0.714)")

    print("\n=== 2. SM LFU Ratios & QED Migration Shifts ===")
    for it in nc["lfu_ratios"]:
        print(f"  {it['id']:26s}: exp={it['val']:.3f} (+{it['stat_hi']:.3f}/-{it['stat_lo']:.3f} stat) | SM={checks['lfu_sm'][it['id']]:.4f}")
    print("  QED collinear-log double-ratio shifts (delta R_K, signal relative to J/psi norm):")
    for dk, dv in checks["qed_shifts"].items():
        print(f"    {dk:14s}: low={dv['low_0.1_1.1']['delta_RK']:+.4f} cent={dv['cent_1.1_6.0']['delta_RK']:+.4f} high={dv['high_14.3_22.9']['delta_RK']:+.4f}")

    # Bs -> mu mu combined
    bs_avg, bs_err, bs_sm, bs_sm_err = build_bs_mumu_comb(nc)
    print(f"\n  Bs -> mu mu comb (LHCb21+CMS22+ATLAS18) = ({bs_avg*1e9:.2f} +/- {bs_err*1e9:.2f}) x 10^-9 vs SM ({bs_sm*1e9:.2f} +/- {bs_sm_err*1e9:.2f}) x 10^-9")

    # 3. Pure LFU-ratios-only fits (ALL 18 measurements across 6 beauty hadrons!)
    print("\n=== 3. Pure LFU-Ratios-Only Fits (18 obs, 6 beauty hadrons, through April 2026) ===")
    lfu_chi2, n_lfu = make_lfu_chi2(nc, ffs, use_lcsr=True, include_qed_err=True)
    c_sm_lfu = lfu_chi2([0.0, 0.0, 0.0, 0.0])
    p_sm_lfu = float(stats.chi2.sf(c_sm_lfu, n_lfu))
    print(f"  SM chi2/dof = {c_sm_lfu:.2f}/{n_lfu} (p = {p_sm_lfu:.4f})")

    # 1D fits: dC9_mue, dC10_mue, dC9=-dC10, dC9p, dC10p
    lfu_1d = {}
    for name, fn_wrap in [
        ("dC9_mue", lambda x: lfu_chi2([x[0], 0.0, 0.0, 0.0])),
        ("dC10_mue", lambda x: lfu_chi2([0.0, x[0], 0.0, 0.0])),
        ("dC9_eq_mC10_mue", lambda x: lfu_chi2([x[0], -x[0], 0.0, 0.0])),
        ("dC9p_mue", lambda x: lfu_chi2([0.0, 0.0, x[0], 0.0])),
        ("dC10p_mue", lambda x: lfu_chi2([0.0, 0.0, 0.0, x[0]])),
    ]:
        p1 = profile_1d(fn_wrap, 0, 1, -2.0, 2.0, n_grid=81)
        p1["pull"] = math.sqrt(max(0.0, c_sm_lfu - p1["chi2_min"]))
        lfu_1d[name] = p1
        print(f"  1D {name:16s}: {p1['best']:+.3f} 68%=[{p1['ci68'][0]:+.3f},{p1['ci68'][1]:+.3f}] 95%=[{p1['ci95'][0]:+.3f},{p1['ci95'][1]:+.3f}] chi2={p1['chi2_min']:.2f} pull={p1['pull']:.2f}σ")

    # 2D (dC9_mue, dC10_mue) and 4D (dC9, dC10, dC9', dC10')
    res2 = optimize.minimize(lambda x: lfu_chi2([x[0], x[1], 0.0, 0.0]), [0.0, 0.0], method="L-BFGS-B", bounds=[(-3, 3), (-3, 3)])
    res4 = optimize.minimize(lfu_chi2, [0.0, 0.0, 0.0, 0.0], method="L-BFGS-B", bounds=[(-3, 3)] * 4)
    print(f"  2D (dC9, dC10)      : {[round(v, 3) for v in res2.x]} chi2={res2.fun:.2f}/{n_lfu-2} (dchi2={c_sm_lfu-res2.fun:.2f})")
    print(f"  4D (dC9,10,9',10')  : {[round(v, 3) for v in res4.x]} chi2={res4.fun:.2f}/{n_lfu-4} (dchi2={c_sm_lfu-res4.fun:.2f})")

    # LFU sensitivity: FF set, QED err, drop exp, drop high-q2, meson-only, and h_lambda x dC9^{mu-e} cross-term!
    print("\n--- LFU-Only Sensitivity (dC9_mue 1D & non-local cross-term bias!) ---")
    lfu_sens = {}
    for label, kw in [
        ("baseline_LCSR_QED1", dict(use_lcsr=True, include_qed_err=True, qed_mult=1.0)),
        ("LQCD_only_DM", dict(use_lcsr=False, include_qed_err=True, qed_mult=1.0)),
        ("no_QED_err", dict(use_lcsr=True, include_qed_err=False)),
        ("QED_err_x3", dict(use_lcsr=True, include_qed_err=True, qed_mult=3.0)),
        ("meson_only_no_RpK", dict(use_lcsr=True, meson_only=True)),
        ("no_high_q2", dict(use_lcsr=True, drop_high_q2=True)),
        ("drop_LHCb", dict(use_lcsr=True, drop_exp="LHCb")),
        ("drop_Belle", dict(use_lcsr=True, drop_exp="Belle")),
        ("drop_Rphi", dict(use_lcsr=True, drop_mode="phi")),
        ("nonlocal_C9U_m1.0", dict(use_lcsr=True, non_local_dC9=-1.0)),
        ("nonlocal_C9U_m1.5", dict(use_lcsr=True, non_local_dC9=-1.5)),
        ("nonlocal_C9U_p1.0", dict(use_lcsr=True, non_local_dC9=+1.0)),
    ]:
        cf, n_i = make_lfu_chi2(nc, ffs, **kw)
        cs = cf([0.0, 0.0, 0.0, 0.0])
        p1 = profile_1d(lambda x: cf([x[0], 0.0, 0.0, 0.0]), 0, 1, -2.5, 2.5, n_grid=51)
        p1["chi2_sm"] = cs
        p1["n_obs"] = n_i
        p1["pull"] = math.sqrt(max(0.0, cs - p1["chi2_min"]))
        lfu_sens[label] = p1
        print(f"  {label:22s} (n={n_i:2d}): chi2_SM={cs:5.2f} | dC9_mue={p1['best']:+.3f} 95%=[{p1['ci95'][0]:+.3f},{p1['ci95'][1]:+.3f}]")

    # 4. Joint LFU + Bs -> mu mu + matched b -> s mu mu differential BR & angular fits!
    print("\n=== 4. Joint Global Fits: Model-Dependent (h=0) vs Data-Driven (complex h_lambda) ===")
    diff_errs_lc = precompute_diff_ff_errs(nc, ffs, use_lcsr=True, n_mc=60)
    diff_errs_lq = precompute_diff_ff_errs(nc, ffs, use_lcsr=False, n_mc=60)

    joint_fits = {}
    joint_profiles = {}
    for label, use_lc, inc_diff, inc_had, inc_cms, fix_c9u0 in [
        ("LFU_plus_Bsmumu_LCSR", True, False, False, False, False),
        ("MD_LQCD_LCSR_DM", True, True, False, False, False),
        ("MD_LQCD_only_DM", False, True, False, False, False),
        ("MD_LCSR_plus_CMS2024", True, True, False, True, False),
        ("DD_LQCD_LCSR_DM_freeC9U", True, True, True, False, False),
        ("DD_LQCD_LCSR_DM_C9U0", True, True, True, False, True),
        ("DD_LQCD_only_DM_C9U0", False, True, True, False, True),
    ]:
        de = diff_errs_lc if use_lc else diff_errs_lq
        cf, n_obs = make_full_nc_chi2(nc, ffs, de, use_lcsr=use_lc, include_lfu=True,
                                      include_bsmumu=True, include_diff=inc_diff,
                                      include_hadronic_nuis=inc_had, include_cms_bk=inc_cms, n_quad=32)
        dim = 10 if inc_had else 4
        x0 = np.zeros(dim)
        x0[0] = -0.8 if (inc_diff and not fix_c9u0) else 0.0
        c_sm = cf(np.zeros(dim))
        bounds = [(0.0, 0.0) if fix_c9u0 else (-3.0, 3.0)] + [(-3.0, 3.0)] * 3 + ([(-2.5, 2.5)] * 6 if inc_had else [])
        res = optimize.minimize(cf, x0, method="L-BFGS-B", bounds=bounds)
        # Also test LFU-only (dC9_mue=dC10_mue=0, universal C9_U, C10_U free)
        def obj_u(u):
            p = np.zeros(dim)
            p[0] = 0.0 if fix_c9u0 else u[0]
            p[1] = u[1]
            if inc_had:
                p[4:] = u[2:]
            return cf(p)
        u0 = np.zeros(dim - 2)
        u0[0] = -0.8 if (inc_diff and not fix_c9u0) else 0.0
        bu = [(0.0, 0.0) if fix_c9u0 else (-3.0, 3.0), (-3.0, 3.0)] + ([(-2.5, 2.5)] * 6 if inc_had else [])
        res_u = optimize.minimize(obj_u, u0, method="L-BFGS-B", bounds=bu)

        p_best = res.x
        errs_4 = []
        for idx in range(4):
            if fix_c9u0 and idx == 0:
                errs_4.append(0.0); continue
            h_step = 0.05
            pp = p_best.copy(); pp[idx] += h_step
            pm = p_best.copy(); pm[idx] -= h_step
            d2 = (cf(pp) - 2.0 * res.fun + cf(pm)) / (h_step * h_step)
            errs_4.append(float(1.0 / math.sqrt(max(d2 / 2.0, 1e-6))))

        dchi2_sm = float(c_sm - res.fun)
        dchi2_lfuv = max(0.0, float(res_u.fun - res.fun))
        p_sm = float(stats.chi2.sf(c_sm, n_obs))
        n_eff_p = (dim - 1) if fix_c9u0 else dim
        p_bf = float(stats.chi2.sf(res.fun, max(1, n_obs - n_eff_p)))
        joint_fits[label] = {
            "n_obs": n_obs, "n_params": n_eff_p, "chi2_sm": c_sm, "p_sm": p_sm,
            "chi2_min": float(res.fun), "p_best": p_bf,
            "chi2_universal_only": float(res_u.fun),
            "dchi2_vs_SM": dchi2_sm, "dchi2_LFUV_2dof": dchi2_lfuv,
            "Z_LFUV_2dof": float(stats.norm.isf(stats.chi2.sf(dchi2_lfuv, 2) / 2.0)) if dchi2_lfuv > 1e-6 else 0.0,
            "best_4WC": [float(v) for v in p_best[:4]],
            "cond_err_4WC": errs_4,
            "best_h": [float(v) for v in p_best[4:]] if inc_had else [],
        }
        print(f"  {label:24s}: chi2_SM={c_sm:6.2f}/{n_obs} -> chi2_bf={res.fun:6.2f} "
              f"| C9U={p_best[0]:+.2f}({errs_4[0]:.2f}) C10U={p_best[1]:+.2f}({errs_4[1]:.2f}) "
              f"dC9_mue={p_best[2]:+.2f}({errs_4[2]:.2f}) dC10_mue={p_best[3]:+.2f}({errs_4[3]:.2f}) "
              f"| dchi2_LFUV={dchi2_lfuv:.2f} ({joint_fits[label]['Z_LFUV_2dof']:.2f}σ)")

        # True 1D profiled intervals for key fits (widened bounds for (C9^e, C10^e) circle degeneracy!)
        if label in ("MD_LQCD_LCSR_DM", "MD_LQCD_only_DM", "MD_LCSR_plus_CMS2024", "DD_LQCD_LCSR_DM_C9U0", "DD_LQCD_only_DM_C9U0"):
            joint_profiles[label] = {}
            prof_specs = [("dC9_mue", 2, -1.6, 1.8), ("dC10_mue", 3, -1.0, 1.0)]
            if not fix_c9u0:
                prof_specs.insert(0, ("dC9_U", 0, -2.6, 0.6))
            ng_p = 19 if inc_had else 31
            for pname, pidx, plo, phi in prof_specs:
                if fix_c9u0:
                    def cf_red(u):
                        pp = np.zeros(dim); pp[1:] = u
                        return cf(pp)
                    pr = profile_1d(cf_red, pidx - 1, dim - 1, plo, phi, n_grid=ng_p, init=p_best[1:])
                else:
                    pr = profile_1d(cf, pidx, dim, plo, phi, n_grid=ng_p, init=p_best)
                joint_profiles[label][pname] = pr
                print(f"    prof {pname:8s}: {pr['best']:+.3f} 68%=[{pr['ci68'][0]:+.3f},{pr['ci68'][1]:+.3f}] 95%=[{pr['ci95'][0]:+.3f},{pr['ci95'][1]:+.3f}]")

    # 5. Cross-sector SMEFT bridge (dimension-6 O_lq^(3) and O_lq^(1))
    print("\n=== 5. Cross-Sector SMEFT Bridge (dimension-6 O_lq^(3) and O_lq^(1)) ===")
    b2k_exp = nc["bs_nunu"]["BelleII_2023_Bplus_K_nunu"]
    b2k_sm = nc["bs_nunu"]["SM_Ciuchini_2026_Bplus_K_nunu"]
    ratio_knunu = b2k_exp["val"] / b2k_sm["val"]
    ratio_knunu_err = math.sqrt((b2k_exp["err"] / b2k_sm["val"]) ** 2 + (b2k_exp["val"] * b2k_sm["err"] / b2k_sm["val"] ** 2) ** 2)
    z_knunu = (b2k_exp["val"] - b2k_sm["val"]) / math.sqrt(b2k_exp["err"] ** 2 + b2k_sm["err"] ** 2)
    # Exact matching (Ciuchini 2607.03531 Eq. 320-329: Heff = -(4GF/sqrt2) Vtb Vts* (alpha_e/4pi) C_L (sL gamma bL)(nu gamma (1-g5) nu)):
    #   L_SMEFT = (C3/Lam^2)[2(cL g bL)(tauL g nuL) - (sL g bL)(nuL g nuL)] + (C1/Lam^2)(sL g bL)(nuL g nuL)
    #   => C_VL = -(v^2/Lam^2) C3_cb33/V_cb, and dC_L^{nu_tau} = +(pi/alpha_0)(v^2/Lam^2)(C1_2333 - C3_2333)/(Vtb Vts*)
    #   For U(2)/MFV C3_2333 = xi * Vts* * C3_3333, C3_cb33 = Vcb * C3_3333 (Vtb ~ 1) and C1 = 0:
    #     dC_L^{nu_tau} = +xi * (pi / alpha_em_0) * C_VL  (430.5 * C_VL; destructive with C_L^SM = -6.32 for xi=+1!).
    dC_L_per_CVL = math.pi / sp["alpha_em_0"]
    cvl_bf = 0.0627
    cl_sm = sp["CL_nu_SM"]  # -6.32
    r_knunu_mfv_dest = (2.0 / 3.0) + (1.0 / 3.0) * (1.0 - dC_L_per_CVL * cvl_bf / abs(cl_sm)) ** 2
    r_knunu_mfv_cons = (2.0 / 3.0) + (1.0 / 3.0) * (1.0 + dC_L_per_CVL * cvl_bf / abs(cl_sm)) ** 2
    r_knunu_005_dest = (2.0 / 3.0) + (1.0 / 3.0) * (1.0 - dC_L_per_CVL * 0.05 / abs(cl_sm)) ** 2
    r_kst_sm_lcsr = 8.9e-6  # Ciuchini 2607.03531 Table 1
    r_kst_ub_90 = 1.8e-5 / r_kst_sm_lcsr  # Belle 1706.03813 (2607.03531 Eq. exp_b2sstar_nunu)
    smeft_bridge = {
        "Bplus_K_nunu_ratio_exp_SM": ratio_knunu,
        "Bplus_K_nunu_ratio_err": ratio_knunu_err,
        "Bplus_K_nunu_tension_sigma": z_knunu,
        "B0_Kst0_nunu_90CL_ratio_SM": r_kst_ub_90,
        "dCL_per_CVL_MFV": dC_L_per_CVL,
        "C_VL_0p0627_MFV_xi_p1_R_Knunu_eq_RKst": r_knunu_mfv_dest,
        "C_VL_0p0627_MFV_xi_m1_R_Knunu_eq_RKst": r_knunu_mfv_cons,
        "C_VL_0p0500_MFV_xi_p1_R_Knunu_eq_RKst": r_knunu_005_dest,
        "note": "Exact matching gives dC_L^{nu_tau} = +xi*(pi/alpha_0)*C_VL (+430.5*C_VL) for C_lq^(1)=0. Pure left-handed O_lq^(3) predicts R(K*0 nunu)=R(K nunu)=4.23 at C_VL=0.0627 (xi=+1, destructive), exceeding Belle's 90% CL bound R(K*0 nunu) < 2.02 (BR < 1.8e-5 vs Ciuchini SM 8.9e-6). Cancellation requires C_lq^(1) = +C_lq^(3) (as in U1 vector leptoquark)."
    }
    print(f"  Belle II B+->K+nunu / SM = {ratio_knunu:.2f} +/- {ratio_knunu_err:.2f} ({z_knunu:.2f}σ excess); Belle R(K*0 nunu) < {r_kst_ub_90:.2f} (90% CL)")
    print(f"  Pure O_lq^(3) (C_lq^(1)=0, MFV xi=+1): C_VL=+0.0627 -> dC_L^tau=+{dC_L_per_CVL*cvl_bf:.1f} -> R(K)=R(K*)={r_knunu_mfv_dest:.2f} (xi=-1: {r_knunu_mfv_cons:.2f}); C_VL=0.05 -> {r_knunu_005_dest:.2f}")

    # 6. Quadrature convergence check for NC integrals
    quad_conv = {}
    for nq in [16, 32, 64, 128]:
        r_k = btok_ll_rate(1.1, 6.0, m_mu, ffs["a_bk"], mm["B+"], mm["K+"], sp, bgl["metadata"], n_quad=nq) / \
              btok_ll_rate(1.1, 6.0, m_e, ffs["a_bk"], mm["B+"], mm["K+"], sp, bgl["metadata"], n_quad=nq)
        p5 = btov_ll_observables(4.0, 6.0, m_mu, ffs["a_kst_lc"], mm["B0"], mm["K*0"], False, sp, bgl["metadata"], n_quad=nq)["P5p"]
        quad_conv[f"nq_{nq}"] = {"RK_cent": r_k, "P5p_4_6": p5}

    out = {
        "checks": checks,
        "bs_mumu_comb": {"val": bs_avg, "err": bs_err, "sm": bs_sm, "sm_err": bs_sm_err},
        "lfu_only_sm": {"chi2": c_sm_lfu, "dof": n_lfu, "p": p_sm_lfu},
        "lfu_only_1D": lfu_1d,
        "lfu_only_2D": {"best": [float(v) for v in res2.x], "chi2_min": float(res2.fun), "dof": n_lfu - 2},
        "lfu_only_4D": {"best": [float(v) for v in res4.x], "chi2_min": float(res4.fun), "dof": n_lfu - 4},
        "lfu_sensitivity": lfu_sens,
        "joint_fits": joint_fits,
        "joint_profiles": joint_profiles,
        "smeft_bridge": smeft_bridge,
        "quad_conv": quad_conv,
    }
    json.dump(out, open(OUT / "nc_results.json", "w"), indent=2)
    print(f"\nSAVED {OUT / 'nc_results.json'}")


if __name__ == "__main__":
    main()
