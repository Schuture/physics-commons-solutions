#!/usr/bin/env python3
"""Run-2 rate reinterpretation for one lambda'_211 simplified slepton doublet.

The main tables, including every charged-track projection, impose equal
physical masses. This is not the generic MSSM spectrum. conversion_check.py
separately treats weak charged-to-neutral conversion for a nonzero splitting.
Only lambda'_211 is varied in the mass-eigenstate down-quark basis. The
other superpartners are decoupled. All output paths are script-relative.
"""
from functools import lru_cache
import gzip
from pathlib import Path
import json
import math
import os
import re
import numpy as np
from scipy.interpolate import RegularGridInterpolator

# ---------------------------------------------------------------------------
# Numerical inputs to the original rate model
# ---------------------------------------------------------------------------
SQRT_S = 13000.0  # GeV
S_HAD = SQRT_S ** 2
GEV2_TO_PB = 0.3893793721e9
GEV2_TO_FB = 0.3893793721e12
HBAR_C_GEV_MM = 1.973269804e-13  # GeV * mm
C_M_PER_NS = 0.299792458          # m / ns  (= 299.792458 mm / ns)

MZ = 91.1876
GAM_Z = 2.4952
MW = 80.377
GAM_W = 2.085
SW2 = 0.23121          # MS-bar sin^2(theta_W)(M_Z)
CW2 = 1.0 - SW2
ALPHA_EM_MZ = 1.0 / 127.95
GF = 1.1663788e-5      # GeV^-2
V_UD = 0.97373
V_US = 0.2243
V_CD = 0.221
V_CS = 0.975
V_CB = 0.0411
V_TD = 0.0086
ALPHA_S_MZ = 0.1180

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "data"
LIMITS_JSON = OUT_DIR / "extracted_limits.json"
PDF_BASE = Path(os.environ.get("RPV_GRID_DIR", OUT_DIR / "grids"))


@lru_cache(maxsize=None)
def gauss_nodes(n):
    """Unmodified nodes and weights, reused over mass/scale/channel scans."""
    return np.polynomial.legendre.leggauss(n)


# ---------------------------------------------------------------------------
# 1. Pure-Python LHAPDF6 Grid Reader
# ---------------------------------------------------------------------------
class LHAPDFGrid:
    """LHAPDF6 member 0, bilinear interpolation of xf in log x and log Q."""

    def __init__(self, name, base_dir=PDF_BASE):
        self.name = name
        info_path = os.path.join(base_dir, name, f"{name}.info")
        dat_path = os.path.join(base_dir, name, f"{name}_0000.dat")
        self.alpha_s_qs, self.alpha_s_vals = [], []
        with open(info_path) as f:
            txt = f.read()
        m_q = re.search(r"AlphaS_Qs:\s*\[([^\]]+)\]", txt)
        m_v = re.search(r"AlphaS_Vals:\s*\[([^\]]+)\]", txt)
        if m_q and m_v:
            self.alpha_s_qs = np.array([float(x) for x in m_q.group(1).split(",")])
            self.alpha_s_vals = np.array([float(x) for x in m_v.group(1).split(",")])

        # Accept unpacked LHAPDF files or the lossless gzip copies supplied here.
        op = open(dat_path) if os.path.isfile(dat_path) else gzip.open(dat_path + ".gz", "rt")
        with op as f:
            raw = f.read()
        blocks = [b.strip() for b in raw.split("---") if b.strip()]
        # block 0 is YAML header, remaining blocks are subgrids
        self.subgrids = []
        for blk in blocks[1:]:
            lines = [ln.strip() for ln in blk.splitlines() if ln.strip()]
            xs = np.array([float(v) for v in lines[0].split()])
            qs = np.array([float(v) for v in lines[1].split()])
            pids = [int(v) for v in lines[2].split()]
            data = np.loadtxt(lines[3:], dtype=float)
            assert data.shape == (len(xs) * len(qs), len(pids)), (data.shape, len(xs), len(qs), len(pids))
            grid = data.reshape(len(xs), len(qs), len(pids))
            # Store log(x), log(Q) interpolator per pid
            lx = np.log(xs)
            lq = np.log(qs)
            interps = {}
            for k, pid in enumerate(pids):
                interps[pid] = RegularGridInterpolator(
                    (lx, lq), grid[:, :, k], method="linear", bounds_error=False, fill_value=None
                )
            self.subgrids.append((float(qs[0]), float(qs[-1]), float(xs[0]), float(xs[-1]), interps, pids))
        self.q_min = self.subgrids[0][0]
        self.q_max = self.subgrids[-1][1]

    def _pick_subgrid(self, q):
        qc = min(max(float(q), self.q_min), self.q_max)
        for sg in self.subgrids:
            if sg[0] - 1e-9 <= qc <= sg[1] + 1e-9:
                return sg, qc
        return self.subgrids[-1], qc

    def xfx(self, pid, x, q):
        """Return x * f_pid(x, Q) for scalar or ndarray x."""
        sg, qc = self._pick_subgrid(q)
        if pid not in sg[4]:
            return np.zeros_like(x, dtype=float) if np.ndim(x) > 0 else 0.0
        xarr = np.asarray(x, dtype=float)
        mask = (xarr > 0.0) & (xarr < 1.0)
        xc = np.clip(xarr, sg[2], sg[3])
        pts = np.stack([np.log(xc), np.full_like(xc, np.log(qc))], axis=-1)
        val = sg[4][pid](pts)
        val = np.where(mask, np.maximum(val, 0.0), 0.0)
        return val.item() if np.ndim(x) == 0 else val

    def f(self, pid, x, q):
        xarr = np.asarray(x, dtype=float)
        res = self.xfx(pid, xarr, q) / np.maximum(xarr, 1e-300)
        return float(res) if np.ndim(x) == 0 else res

    def alpha_s(self, q):
        if len(self.alpha_s_qs) >= 2:
            lq = np.log(np.clip(q, self.alpha_s_qs[0], self.alpha_s_qs[-1]))
            return float(np.interp(lq, np.log(self.alpha_s_qs), self.alpha_s_vals))
        return alpha_s_2loop(q)

    def momentum_sum(self, q):
        # Integrate sum_pid x f_pid(x, q) dx over x in [1e-6, 1] via Gauss-Legendre in log x
        u, w = gauss_nodes(200)
        la, lb = np.log(1e-6), 0.0
        lx = 0.5 * (lb - la) * u + 0.5 * (lb + la)
        xs = np.exp(lx)
        jac = 0.5 * (lb - la) * xs
        tot = 0.0
        pids = self.subgrids[0][5]
        for pid in pids:
            tot += float(np.sum(w * jac * self.xfx(pid, xs, q)))
        return tot


def alpha_s_2loop(mu, nf=5):
    """2-loop QCD running alpha_s(mu) anchored at alpha_s(M_Z) = 0.1180."""
    b0 = (33.0 - 2.0 * nf) / (12.0 * math.pi)
    b1 = (153.0 - 19.0 * nf) / (24.0 * math.pi ** 2)
    t = math.log(max(mu, 1.0) / MZ)
    a = ALPHA_S_MZ
    # RK4 integration of d a / d ln mu = -2 b0 a^2 - 2 b1 a^3
    n = 64
    dt = t / n
    def rhs(x):
        return -2.0 * b0 * x * x - 2.0 * b1 * x ** 3
    for _ in range(n):
        k1 = rhs(a)
        k2 = rhs(a + 0.5 * dt * k1)
        k3 = rhs(a + 0.5 * dt * k2)
        k4 = rhs(a + dt * k3)
        a += dt * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
    return a


# ---------------------------------------------------------------------------
# 2. RPV partial width and its associated proper length
# ---------------------------------------------------------------------------
def width_2body(m, lam, qcd_1loop=True, pdf=None):
    """RPV partial width [GeV] of snu_mu -> d dbar or smu_L^- -> d q_u bar.

    The inclusive charged RPV width uses the light-flavor unitarity
    approximation. For a split doublet add the weak conversion width
    before calculating the charged lifetime or RPV branching fraction.

    At mu = m (MS-bar running coupling lam = lambda'_211(mu = m)):
      Gamma = (3 |lam|^2 m / (16 pi)) * [1 + (17/3) alpha_s(m) / pi]
    """
    g0 = 3.0 * (abs(lam) ** 2) * m / (16.0 * math.pi)
    if not qcd_1loop:
        return g0
    als = pdf.alpha_s(m) if pdf is not None else alpha_s_2loop(m)
    return g0 * (1.0 + (17.0 / 3.0) * als / math.pi)


def ctau0_mm(m, lam, qcd_1loop=True, pdf=None):
    """RPV-only length. In the split check use this for the sneutrino only."""
    g = width_2body(m, lam, qcd_1loop=qcd_1loop, pdf=pdf)
    return HBAR_C_GEV_MM / g if g else math.inf


def lam_from_ctau0_mm(m, ct_mm, qcd_1loop=True, pdf=None):
    """Invert an RPV-only proper length, never a split smuon lifetime."""
    g = HBAR_C_GEV_MM / ct_mm
    fac = 1.0 + (17.0 / 3.0) * (pdf.alpha_s(m) if pdf is not None else alpha_s_2loop(m)) / math.pi if qcd_1loop else 1.0
    return math.sqrt(g * 16.0 * math.pi / (3.0 * m * fac))


def lam_indirect_bounds(m_squark):
    """Historical reference coefficients, separate from the collider scan.

    Use a common down-squark mass just for comparing the formulae of
    Barbier et al., hep-ph/0406039, Eqs. 6.19, 6.21 and 6.36. No updated
    flavor fit or matching to the collider coupling is attempted here.
    """
    scale = m_squark / 100.
    return {
        "m_dR_GeV": m_squark, "m_dL_GeV": m_squark,
        "R_pi_barbier04_2sig": 0.059 * scale,
        "R_taupi_barbier04": 0.08 * scale,
        "numu_q_dR_barbier04": 0.15 * scale,
        "numu_q_dL_barbier04": 0.18 * scale,
    }



# ---------------------------------------------------------------------------
# 3. Single-resonant production pp -> snu_mu + snu_mu* + smu_L^+ + smu_L^-
# ---------------------------------------------------------------------------
def resonant_xsec_pb(m, lam, pdf, mu_scale=1.0, ny=128, k_factor=1.0, ystar_cut=None, eta_max=2.5):
    """LO (+ optional K-factor) single-resonant production in pb at 13 TeV.

    Returns dict with per-channel sigma [pb], total sigma, and exact isotropic acceptance A(m).
    For a spin-0 resonance at rapidity y, |y*| < ystar_cut and |y +/- y*| < eta_max
    gives A(y) = max(0, tanh(min(ystar_cut, eta_max - |y|))).
    """
    tau0 = (m / SQRT_S) ** 2
    if tau0 >= 1.0:
        return {"tot_pb": 0.0, "tot_acc_pb": 0.0, "acc": 0.0, "snu_pb": 0.0, "smup_pb": 0.0, "smum_pb": 0.0}
    ymax = -0.5 * math.log(tau0)
    mu = mu_scale * m
    u, w = gauss_nodes(ny)
    y = ymax * u
    wy = ymax * w
    rt = math.sqrt(tau0)
    x1 = rt * np.exp(y)
    x2 = rt * np.exp(-y)

    # PDG IDs: d=1, u=2, s=3, c=4, b=5 (antiquarks negative)
    d1, db2 = pdf.f(1, x1, mu), pdf.f(-1, x2, mu)
    db1, d2 = pdf.f(-1, x1, mu), pdf.f(1, x2, mu)
    u1, ub2 = pdf.f(2, x1, mu), pdf.f(-2, x2, mu)
    ub1, u2 = pdf.f(-2, x1, mu), pdf.f(2, x2, mu)
    c1, cb2 = pdf.f(4, x1, mu), pdf.f(-4, x2, mu)
    cb1, c2 = pdf.f(-4, x1, mu), pdf.f(4, x2, mu)

    lum_snu = d1 * db2 + db1 * d2                       # snu_mu (same for snu_mu*)
    lum_smup = (V_UD ** 2) * (u1 * db2 + db1 * u2) + (V_CD ** 2) * (c1 * db2 + db1 * c2)
    lum_smum = (V_UD ** 2) * (d1 * ub2 + ub1 * d2) + (V_CD ** 2) * (d1 * cb2 + cb1 * d2)

    pref = math.pi * (abs(lam) ** 2) / (12.0 * S_HAD) * GEV2_TO_PB * k_factor
    s_snu_pair = 2.0 * pref * float(np.sum(wy * lum_snu))  # snu_mu + snu_mu*
    s_smup = pref * float(np.sum(wy * lum_smup))
    s_smum = pref * float(np.sum(wy * lum_smum))
    s_tot = s_snu_pair + s_smup + s_smum

    if ystar_cut is not None:
        eff_y = np.maximum(0.0, np.minimum(ystar_cut, eta_max - np.abs(y)))
        ay = np.tanh(eff_y)
        lum_tot = 2.0 * lum_snu + lum_smup + lum_smum
        s_acc = pref * float(np.sum(wy * lum_tot * ay))
        acc = s_acc / s_tot if s_tot > 0 else 0.0
    else:
        s_acc, acc = s_tot, 1.0

    return {
        "snu_pb": s_snu_pair,
        "smup_pb": s_smup,
        "smum_pb": s_smum,
        "tot_pb": s_tot,
        "tot_acc_pb": s_acc,
        "acc": acc,
    }


# ---------------------------------------------------------------------------
# 4. LO Drell-Yan pair production and boost distribution
# ---------------------------------------------------------------------------
def _quark_params(pid):
    if abs(pid) in (2, 4):  # u, c
        return 2.0 / 3.0, 0.5
    return -1.0 / 3.0, -0.5  # d, s, b


def _shat_neutral_dy(shat, m, q_s, i3_s, pid):
    """LO partonic sigma(q qbar -> gamma*/Z* -> s s*) in GeV^-2."""
    beta2 = 1.0 - 4.0 * m * m / shat
    beta = np.sqrt(np.maximum(beta2, 0.0))
    qq, i3q = _quark_params(pid)
    gLq = i3q - qq * SW2
    gRq = -qq * SW2
    gs = i3_s - q_s * SW2
    prop = shat / ((shat - MZ ** 2) ** 2 + (MZ * GAM_Z) ** 2)
    denom = SW2 * CW2
    c_gam = (qq * q_s) ** 2
    c_int = (qq * q_s) * (gLq + gRq) * gs * (shat - MZ ** 2) * prop / denom
    c_z = 0.5 * (gLq ** 2 + gRq ** 2) * (gs ** 2) * shat * prop / (denom ** 2)
    return (math.pi * ALPHA_EM_MZ ** 2 / (9.0 * shat)) * (beta ** 3) * (c_gam + c_int + c_z)


def _shat_charged_dy(shat, m, ckm2=V_UD ** 2, m_partner=None):
    """Partonic sigma(u dbar -> W+* -> smu_L+ snu_mu) in GeV^-2.

    For unequal masses use [lambda(shat, M^2, m^2)/shat^2]^(3/2).
    The massless incoming quark current is transverse.
    """
    other = m if m_partner is None else m_partner
    beta2 = np.where(shat > (m + other) ** 2,
                     (1.0 - (m + other) ** 2 / shat) *
                     (1.0 - (m - other) ** 2 / shat), 0.0)
    beta = np.sqrt(np.maximum(beta2, 0.0))
    prop_sq = (shat ** 2) / ((shat - MW ** 2) ** 2 + (MW * GAM_W) ** 2)
    return (math.pi * ALPHA_EM_MZ ** 2 / (72.0 * shat * (SW2 ** 2))) * (beta ** 3) * ckm2 * prop_sq


def dy_weights(m, channel, pdf, mu_scale=1., n_s=96, n_y=64, m_partner=None):
    """Partonic mass squared, CM rapidity and quadrature weights in GeV^-2.

    For the associated channel, m is the charged mass and m_partner
    the neutral mass. The scale is the mean of the produced masses.
    """
    if m_partner is not None and channel != "smuL_snu":
        raise ValueError("Unequal masses apply only to the associated channel")
    m_avg = m if m_partner is None else 0.5*(m+m_partner)
    if not 0. < 2*m_avg < SQRT_S:
        raise ValueError("Pair threshold outside the collider energy")

    # log(tau) = log(tau_min) * (1 - t^2) resolves the threshold.
    u, w = gauss_nodes(n_s)
    t = 0.5*(u+1.)
    lmin = 2.*math.log(2.*m_avg/SQRT_S)
    ltau = lmin*(1.-t**2)
    tau = np.exp(ltau)
    shat = tau*S_HAD
    dtau = -w*tau*lmin*t
    uy, wy = gauss_nodes(n_y)
    ymax = -0.5*ltau[:, None]
    Y = ymax*uy
    jac = dtau[:, None]*ymax*wy
    x1 = np.sqrt(tau)[:, None]*np.exp(Y)
    # Symmetric Gauss nodes give x2[j] = x1[-1-j] at each shat.
    parton = {i:pdf.f(i, x1, mu_scale*m_avg) for i in range(-5,6) if i}

    def lumi(i, j):
        return parton[i]*parton[j][:, ::-1] + parton[j]*parton[i][:, ::-1]

    if channel == "smuL_snu":
        # Both W charges and beam orderings, including CKM-suppressed terms.
        pairs = [(2,1,V_UD), (2,3,V_US), (4,1,V_CD), (4,3,V_CS), (4,5,V_CB)]
        lum = sum(v**2 * (lumi(i,-j) + lumi(j,-i)) for i,j,v in pairs)
        rate = _shat_charged_dy(shat, m, ckm2=1., m_partner=m_partner)[:, None] * lum
    else:
        charges = {"smuL":(-1., -0.5), "stauR":(-1., 0.),
                   "snu":(0., 0.5), "Z_scalar":(0., 0.5)}
        if channel not in charges:
            raise ValueError(channel)
        q, t3 = charges[channel]
        rate = sum(_shat_neutral_dy(shat, m, q, t3, i)[:, None]*lumi(i,-i)
                   for i in range(1,6))
    return shat, Y, jac*rate


def dy_pair_xsec_pb(m, channel, pdf, mu_scale=1.0, n_s=96, n_y=64, k_factor=1.0, m_partner=None):
    """Scalar pair production at 13 TeV with an optional constant multiplier.

    smuL and stauR denote opposite-sign pairs, snu a complex neutral pair,
    smuL_snu both signs of associated production. Z_scalar is a boost proxy.
    """
    if m + (m if m_partner is None else m_partner) >= SQRT_S:
        return 0.
    _, _, weights = dy_weights(m, channel, pdf, mu_scale, n_s, n_y, m_partner)
    return float(weights.sum()*GEV2_TO_PB*k_factor)


def scalar_angles(n):
    """cos(theta*) and weights for scalar production from a vector current."""
    c, w = gauss_nodes(n)
    return c, 0.75*(1.-c*c)*w



def dy_pair_survival_and_boost(m, channel, pdf, ctau_list_mm, r_det_mm=1100.0, r_min_mm=1.0, r_max_mm=500.0,
                               mu_scale=1.0, n_s=64, n_y=40, n_th=24, eta_max=2.5):
    """LO differential (shat, y, cos theta*) integration of:
      - mean <beta*gamma> and <beta*gamma*sin(theta)>
      - P_surv_1: single-track survival past r_det_mm (eta fractions are separate diagnostics)
      - P_surv_2: di-track both survive past r_det_mm
      - P_disp_any: at least 1 of 2 decays inside transverse radius [r_min, r_max]
      - P_disp_both: both decay inside transverse radius [r_min, r_max]
    """
    shat, Y, W_sy = dy_weights(m, channel, pdf, mu_scale, n_s, n_y)
    cth, ang_w = scalar_angles(n_th)
    tot_w = float(np.sum(W_sy))
    # Kinematics of particles 1 and 2 in lab frame: (n_s, n_y, n_th)
    gamma_cm = np.sqrt(shat) / (2.0 * m)
    beta_cm = np.sqrt(np.maximum(1.0 - 1.0 / (gamma_cm ** 2), 0.0))
    # In CM: E* = m*gamma_cm, p* = m*gamma_cm*beta_cm, pT = p* sin(theta*)
    pT_over_m = (gamma_cm * beta_cm)[:, None, None] * np.sqrt(np.maximum(1.0 - cth ** 2, 0.0))[None, None, :]
    pz1_over_m = (
        np.sinh(Y)[:, :, None] * gamma_cm[:, None, None]
        + np.cosh(Y)[:, :, None] * (gamma_cm * beta_cm)[:, None, None] * cth[None, None, :]
    )
    pz2_over_m = (
        np.sinh(Y)[:, :, None] * gamma_cm[:, None, None]
        - np.cosh(Y)[:, :, None] * (gamma_cm * beta_cm)[:, None, None] * cth[None, None, :]
    )
    bg1 = np.sqrt(pT_over_m ** 2 + pz1_over_m ** 2)
    bg2 = np.sqrt(pT_over_m ** 2 + pz2_over_m ** 2)
    bgs1 = pT_over_m  # invariant under longitudinal boosts
    W3 = W_sy[:, :, None] * ang_w[None, None, :] / tot_w

    mean_bg = float(np.sum(W3 * 0.5 * (bg1 + bg2)))
    mean_bgs = float(np.sum(W3 * bgs1))
    # Also compute mean beta (useful for HSCP)
    beta1 = bg1 / np.sqrt(1.0 + bg1 ** 2)
    mean_beta = float(np.sum(W3 * beta1))

    ct_arr = np.asarray(ctau_list_mm, dtype=float)
    ps1, ps2, pd_any, pd_both, pd_p1_in = [], [], [], [], []
    # Separate angular diagnostics for the chosen eta_max.
    eta1 = np.arcsinh(pz1_over_m / np.maximum(pT_over_m, 1e-12))
    eta2 = np.arcsinh(pz2_over_m / np.maximum(pT_over_m, 1e-12))
    acc_eta1 = float(np.sum(W3 * (np.abs(eta1) < eta_max)))
    acc_eta2 = float(np.sum(W3 * ((np.abs(eta1) < eta_max) & (np.abs(eta2) < eta_max))))

    for ct in ct_arr:
        lam_T = np.maximum(bgs1 * ct, 1e-30)  # transverse lab decay length (mm)
        s_det = np.exp(-r_det_mm / lam_T)
        p_in = np.exp(-r_min_mm / lam_T) - np.exp(-r_max_mm / lam_T)
        ps1.append(float(np.sum(W3 * s_det)))
        ps2.append(float(np.sum(W3 * (s_det ** 2))))
        pd_any.append(float(np.sum(W3 * (1.0 - (1.0 - p_in) ** 2))))
        pd_both.append(float(np.sum(W3 * (p_in ** 2))))
        pd_p1_in.append(float(np.sum(W3 * p_in)))

    return {
        "sigma_lo_pb": tot_w * GEV2_TO_PB,
        "mean_bg": mean_bg,
        "mean_bgs": mean_bgs,
        "mean_beta": mean_beta,
        "acc_eta1": acc_eta1,
        "acc_eta2": acc_eta2,
        "P_surv_1": ps1,
        "P_surv_2": ps2,
        "P_disp_any": pd_any,
        "P_disp_both": pd_both,
        "P_disp_single": pd_p1_in,
    }


# ---------------------------------------------------------------------------
# 5. Interpolators for extracted LHC limits
# ---------------------------------------------------------------------------
def interp_loglog(x, xs, ys):
    lx = np.log10(np.asarray(xs, dtype=float))
    ly = np.log10(np.asarray(ys, dtype=float))
    return float(10.0 ** np.interp(math.log10(x), lx, ly))


def interp_linlog(x, xs, ys):
    ly = np.log10(np.asarray(ys, dtype=float))
    return float(10.0 ** np.interp(x, np.asarray(xs, dtype=float), ly))


# The right panel gives the mass dependence at four fixed proper lengths.
FIG7_CT_MM = np.array([3., 30., 300., 3000.])


def right_panel_limits(m, lim_data, curve="obs"):
    """Observed or expected CMS Fig. 7 limits in fb, log-linear in mass."""
    rows = []
    for ct in FIG7_CT_MM:
        pts = np.asarray(lim_data["right_vs_mass"][f"ct{ct:g}"][curve])
        if not pts[0, 0] <= m <= pts[-1, 0]:
            raise ValueError("Mass outside the common right-panel support")
        rows.append(interp_linlog(m, pts[:, 0], pts[:, 1]))
    return np.array(rows)


def displaced_profile(m, lim_data, curve="obs", with_shape=True, match_slices=True):
    """Log10(ct/mm) knots and log10(sigma/fb) for CMS Fig. 7.

    Anchor to the right-panel mass curves at 3, 30, 300 and 3000 mm.
    Between 300 and 1000 GeV, retain the lifetime curvature measured
    on the left panel instead of joining just the four anchors. Outside
    this mass interval use only the right panel, with no extrapolation.
    """
    t_r = np.log10(FIG7_CT_MM)
    y_r = np.log10(right_panel_limits(m, lim_data, curve))
    if not with_shape or not 300. <= m <= 1000.:
        return t_r, y_r
    left = lim_data["left_vs_ctau"]
    a, b = [np.log10(np.asarray(left[name][curve])).T for name in ("m300", "m1000")]
    # Preserve all breakpoints. The two left curves reach slightly beyond
    # 1 and 10000 mm because of PDF coordinate rounding.
    t = np.unique(np.clip(np.r_[0., a[0], b[0], t_r, 4.], 0., 4.))
    f = math.log(m / 300.) / math.log(1000. / 300.)
    base = (1. - f) * np.interp(t, *a) + f * np.interp(t, *b)
    if not match_slices:
        return t, base  # left panel alone, to test matching in the tails
    residual = y_r - np.interp(t_r, t, base)
    # Carry the nearest residual out to the lifetime-domain ends.
    y = base + np.interp(t, t_r, residual)
    return t, y


def cms_displaced_limit_fb(m, ct_mm, lim_data, curve="obs"):
    """Read a right-panel slice directly, or interpolate a supported lifetime."""
    curves = [series[curve] for series in lim_data["right_vs_mass"].values()]
    if not 1. <= ct_mm <= 10000. or any(m < v[0][0] or m > v[-1][0] for v in curves):
        return None
    if ct_mm in FIG7_CT_MM:
        return float(right_panel_limits(m, lim_data, curve)[FIG7_CT_MM == ct_mm][0])
    t, y = displaced_profile(m, lim_data, curve)
    x = math.log10(ct_mm)
    if not t[0] <= x <= t[-1]:
        return None
    return float(10**np.interp(x, t, y))


def ct_interval(profile, sigma_fb):
    """Cross a piecewise log-linear curve and identify domain-clipped ends.

    The profiles used here give one contiguous interval or none. Check
    contiguity explicitly rather than silently connecting disjoint regions.
    """
    t, y = profile
    excess = math.log10(sigma_fb) - y
    ok = np.flatnonzero(excess >= 0)
    if not len(ok):
        return [None, None], [False, False]
    if np.any(np.diff(ok) > 1):
        raise ValueError("Disconnected lifetime intervals")
    a, b = int(ok[0]), int(ok[-1])
    clipped = [a == 0, b == len(t) - 1]

    def cross(i, j):
        x = t[i] - excess[i] * (t[j] - t[i]) / (excess[j] - excess[i])
        return float(10**x)

    lo = round(float(10**t[a]), 8) if clipped[0] else cross(a-1, a)
    hi = round(float(10**t[b]), 8) if clipped[1] else cross(b, b+1)
    return [lo, hi], clipped


def map_ct_interval(m, endpoints, pdf):
    if endpoints[0] is None:
        return [None, None]
    return [lam_from_ctau0_mm(m, ct, pdf=pdf) for ct in reversed(endpoints)]



def main():
    print("Loading LHAPDF6 grids...")
    pdf_nnpdf = LHAPDFGrid("NNPDF31_lo_as_0118")
    pdf_ct14 = LHAPDFGrid("CT14lo")
    pdf_nlo = LHAPDFGrid("NNPDF31_nlo_as_0118")
    limits = json.loads(LIMITS_JSON.read_text())

    # 1. PDF checks (momentum sum rule + alpha_s)
    pdf_checks = {}
    for nm, pd in [("NNPDF31_lo_as_0118", pdf_nnpdf), ("CT14lo", pdf_ct14), ("NNPDF31_nlo_as_0118", pdf_nlo)]:
        pdf_checks[nm] = {
            "mom_sum_Q100": pd.momentum_sum(100.0),
            "mom_sum_Q1000": pd.momentum_sum(1000.0),
            "alpha_s_MZ": pd.alpha_s(MZ),
            "alpha_s_1000": pd.alpha_s(1000.0),
            "alpha_s_2loop_1000": alpha_s_2loop(1000.0),
        }
    print("PDF checks:", json.dumps(pdf_checks, indent=2))

    # 2. Validate LO + NLO K-factor DY against CMS 2410.09164 Fig. 6r (stau_L+stau_L- + stau_R+stau_R-)
    cms_h = limits["cms_hscp_2410_09164_fig6r"]
    cms_th = cms_h["cms_theory_stau_LR_pb"]
    dy_val = []
    k_ratios = []
    for m_pt, sig_cms in cms_th:
        sL_lo = dy_pair_xsec_pb(m_pt, "smuL", pdf_nnpdf, mu_scale=1.0, k_factor=1.0)
        sR_lo = dy_pair_xsec_pb(m_pt, "stauR", pdf_nnpdf, mu_scale=1.0, k_factor=1.0)
        sL_nlo_pdf = dy_pair_xsec_pb(m_pt, "smuL", pdf_nlo, mu_scale=1.0, k_factor=1.0)
        sR_nlo_pdf = dy_pair_xsec_pb(m_pt, "stauR", pdf_nlo, mu_scale=1.0, k_factor=1.0)
        k_lo = sig_cms / (sL_lo + sR_lo)
        k_nlopdf = sig_cms / (sL_nlo_pdf + sR_nlo_pdf)
        k_ratios.append(k_nlopdf)
        dy_val.append({
            "m_GeV": m_pt,
            "cms_NLO_NLL_pb": sig_cms,
            "lo_nnpdf31_pb": sL_lo + sR_lo,
            "lo_nnpdf31_nlo_pdf_pb": sL_nlo_pdf + sR_nlo_pdf,
            "K_vs_NNPDF31_lo": k_lo,
            "K_vs_NNPDF31_nlo_pdf": k_nlopdf,
            "frac_L": sL_lo / (sL_lo + sR_lo),
        })
    k_nlo_cal = float(np.median(k_ratios))
    print(f"\nDY validation vs CMS 2410.09164 NLO+NLL stau_LR (median K_NLO_pdf = {k_nlo_cal:.3f}):")
    for r in dy_val:
        print(f"  m={r['m_GeV']:6.1f}: CMS={r['cms_NLO_NLL_pb']:.5f} LO={r['lo_nnpdf31_pb']:.5f} "
              f"K_lo={r['K_vs_NNPDF31_lo']:.3f} K_nlopdf={r['K_vs_NNPDF31_nlo_pdf']:.3f} fracL={r['frac_L']:.3f}")

    # Validate CMS 2410.09164 Table 3 mass limits
    def find_cross(ms, s_th, s_lim):
        diff = np.log10(s_th) - np.log10(s_lim)
        for i in range(len(ms) - 1):
            if diff[i] >= 0 and diff[i + 1] <= 0:
                f = diff[i] / (diff[i] - diff[i + 1])
                return float(ms[i] + f * (ms[i + 1] - ms[i]))
        return None

    m_val_grid = np.linspace(250.0, 1000.0, 76)
    ion_pts = cms_h["obs_dy_ioniz_pb"]
    mas_pts = cms_h["obs_dy_mass_pb"]
    s_ion = np.array([interp_linlog(mv, [p[0] for p in ion_pts], [p[1] for p in ion_pts]) for mv in m_val_grid])
    s_mas = np.array([interp_linlog(mv, [p[0] for p in mas_pts], [p[1] for p in mas_pts]) if mv >= 308.0 else np.nan for mv in m_val_grid])
    sL_arr = np.array([dy_pair_xsec_pb(mv, "smuL", pdf_nlo, k_factor=k_nlo_cal) for mv in m_val_grid])
    sR_arr = np.array([dy_pair_xsec_pb(mv, "stauR", pdf_nlo, k_factor=k_nlo_cal) for mv in m_val_grid])
    cms_t3_check = {
        "stauR_ioniz_GeV": find_cross(m_val_grid, sR_arr, s_ion), "cms_stauR_ioniz_GeV": 520.0,
        "stauR_mass_GeV": find_cross(m_val_grid[6:], sR_arr[6:], s_mas[6:]), "cms_stauR_mass_GeV": 510.0,
        "stauL_ioniz_GeV": find_cross(m_val_grid, sL_arr, s_ion), "cms_stauL_ioniz_GeV": 640.0,
        "stauL_mass_GeV": find_cross(m_val_grid[6:], sL_arr[6:], s_mas[6:]), "cms_stauL_mass_GeV": 610.0,
        "stauLR_ioniz_GeV": find_cross(m_val_grid, sL_arr + sR_arr, s_ion), "cms_stauLR_ioniz_GeV": 690.0,
        "stauLR_mass_GeV": find_cross(m_val_grid[6:], sL_arr[6:] + sR_arr[6:], s_mas[6:]), "cms_stauLR_mass_GeV": 640.0,
    }
    print("\nCMS 2410.09164 Table 3 validation:", json.dumps({k: round(v, 1) if v else None for k, v in cms_t3_check.items()}, indent=2))

    # Validate CMS 2206.09997 Fig. 12 stop exclusion
    p12 = limits["cms_paired_2206_09997_fig12"]
    m_st_g = np.linspace(500.0, 1000.0, 201)
    st_th = np.array([interp_linlog(mv, [p[0] for p in p12["cms_stop_theory_pb"]], [p[1] for p in p12["cms_stop_theory_pb"]]) for mv in m_st_g])
    st_ob = np.array([interp_linlog(mv, [p[0] for p in p12["obs_pb"]], [p[1] for p in p12["obs_pb"]]) for mv in m_st_g])
    st_excl = st_th >= st_ob
    intervals = []
    in_seg, start = False, None
    for mv, ex in zip(m_st_g, st_excl):
        if ex and not in_seg:
            in_seg, start = True, float(mv)
        elif not ex and in_seg:
            in_seg = False
            intervals.append([start, float(mv)])
    if in_seg:
        intervals.append([start, float(m_st_g[-1])])
    print("CMS 2206.09997 Fig. 12 stop validation (published: 500-520, 580-770 GeV):", intervals)

    # 3. Convergence table (quadrature resolution & PDF/scale/boost)
    print("\nRunning quadrature convergence checks...")
    conv_res = []
    for ny in (16, 32, 64, 128, 256):
        r = resonant_xsec_pb(1000.0, 0.1, pdf_nnpdf, ny=ny, ystar_cut=0.55, eta_max=2.5)
        conv_res.append({"ny": ny, "tot_pb": r["tot_pb"], "acc": r["acc"]})
    conv_dy = []
    for ns, ny in [(16, 16), (32, 24), (64, 40), (96, 64), (160, 96)]:
        s_l = dy_pair_xsec_pb(500.0, "smuL", pdf_nnpdf, n_s=ns, n_y=ny)
        s_w = dy_pair_xsec_pb(500.0, "smuL_snu", pdf_nnpdf, n_s=ns, n_y=ny)
        conv_dy.append({"n_s": ns, "n_y": ny, "smuL_pb": s_l, "smuL_snu_pb": s_w})
    conv_surv = []
    for ns, ny, nt in [(16, 12, 8), (32, 20, 12), (64, 40, 24), (96, 56, 36)]:
        b = dy_pair_survival_and_boost(500.0, "smuL", pdf_nnpdf, [30.0, 3000.0], n_s=ns, n_y=ny, n_th=nt)
        conv_surv.append({"n_s": ns, "n_y": ny, "n_th": nt, "mean_bg": b["mean_bg"], "P_surv_2_3m": b["P_surv_2"][1], "P_disp_any_30mm": b["P_disp_any"][0]})
    print("Res conv:", conv_res)
    print("DY conv:", conv_dy)
    print("Surv conv:", conv_surv)

    # 4. Boost distribution comparison: snu_mu, smu_L, smu_L+snu_mu vs CMS jet-jet (Z* -> XX*)
    boost_cmp = []
    for mv in (300.0, 500.0, 700.0, 1000.0):
        b_z = dy_pair_survival_and_boost(mv, "Z_scalar", pdf_nnpdf, [3.0, 30.0, 300.0, 3000.0])
        b_l = dy_pair_survival_and_boost(mv, "smuL", pdf_nnpdf, [3.0, 30.0, 300.0, 3000.0])
        b_w = dy_pair_survival_and_boost(mv, "smuL_snu", pdf_nnpdf, [3.0, 30.0, 300.0, 3000.0])
        # Diagnostic probability ratios at 30 and 3000 mm.
        ratios_30 = [b_l["P_disp_any"][1] / b_z["P_disp_any"][1], b_w["P_disp_any"][1] / b_z["P_disp_any"][1]]
        ratios_3000 = [b_l["P_disp_any"][3] / b_z["P_disp_any"][3], b_w["P_disp_any"][3] / b_z["P_disp_any"][3]]
        boost_cmp.append({
            "m_GeV": mv,
            "mean_bg_Z": b_z["mean_bg"], "mean_bg_smuL": b_l["mean_bg"], "mean_bg_W": b_w["mean_bg"],
            "mean_bgs_Z": b_z["mean_bgs"], "mean_bgs_smuL": b_l["mean_bgs"], "mean_bgs_W": b_w["mean_bgs"],
            "P_disp_ratio_30mm_smuL_W": ratios_30,
            "P_disp_ratio_3000mm_smuL_W": ratios_3000,
            "mean_beta_smuL": b_l["mean_beta"], "mean_beta_W": b_w["mean_beta"],
        })
    print("\nBoost comparison vs CMS jet-jet (Z* -> XX*):")
    for bc in boost_cmp:
        print(f"  m={bc['m_GeV']:6.0f}: <bg> Z={bc['mean_bg_Z']:.3f} L={bc['mean_bg_smuL']:.3f} W={bc['mean_bg_W']:.3f} | "
              f"P_disp(30mm) ratio L={bc['P_disp_ratio_30mm_smuL_W'][0]:.4f} W={bc['P_disp_ratio_30mm_smuL_W'][1]:.4f} | "
              f"P_disp(3m) L={bc['P_disp_ratio_3000mm_smuL_W'][0]:.4f} W={bc['P_disp_ratio_3000mm_smuL_W'][1]:.4f}")

    # 5. Rate contours on the original mass grids, with imposed degeneracy.
    # 5A. Prompt single-resonant dijet upper limits on |lambda'_211|(m)
    prompt_masses = [
        451, 500, 550, 600, 650, 700, 750, 800, 850, 900, 950, 1000, 1100, 1200, 1300, 1400, 1500, 1600, 1700, 1800,
        1900, 2000, 2200, 2400, 2600, 2800, 3000, 3200, 3400, 3600, 3800, 4000
    ]
    tla = limits["atlas_tla_1804_03496_fig6"]["curves"]
    c18_t1 = limits["cms_dijet_1806_00843_tables"]["table1_low_mass_qq_pb"]
    c18_t2 = limits["cms_dijet_1806_00843_tables"]["table2_high_mass_qq_pb"]
    c19 = limits["cms_dijet_1911_03947_fig6ul"]

    prompt_rows = []
    for mv in prompt_masses:
        row = {"m_GeV": float(mv)}
        # ATLAS TLA (451-1800 GeV): |y*|<0.3 for m<=700, |y*|<0.6 for m>700
        if 451 <= mv <= 1800:
            yst = 0.3 if mv <= 700 else 0.6
            r_lo = resonant_xsec_pb(mv, 1.0, pdf_nnpdf, mu_scale=1.0, k_factor=1.0, ystar_cut=yst, eta_max=2.5)
            r_ct = resonant_xsec_pb(mv, 1.0, pdf_ct14, mu_scale=1.0, k_factor=1.0, ystar_cut=yst, eta_max=2.5)
            r_nl = resonant_xsec_pb(mv, 1.0, pdf_nlo, mu_scale=1.0, k_factor=1.0, ystar_cut=yst, eta_max=2.5)
            r_mu05 = resonant_xsec_pb(mv, 1.0, pdf_nnpdf, mu_scale=0.5, k_factor=1.0, ystar_cut=yst, eta_max=2.5)
            r_mu20 = resonant_xsec_pb(mv, 1.0, pdf_nnpdf, mu_scale=2.0, k_factor=1.0, ystar_cut=yst, eta_max=2.5)
            lim_res = interp_linlog(mv, [p[0] for p in tla["res"]["obs_pb"]], [p[1] for p in tla["res"]["obs_pb"]])
            lim_exp = interp_linlog(mv, [p[0] for p in tla["res"]["exp_pb"]], [p[1] for p in tla["res"]["exp_pb"]])
            lam_lo = math.sqrt(lim_res / r_lo["tot_acc_pb"])
            # Self-consistency width check: Gamma/m ~ 0.070 * lam^2 (with 1-loop QCD)
            gw_m = width_2body(mv, lam_lo / math.sqrt(1.30), True, pdf_nnpdf) / mv
            if gw_m > 0.05 and mv > 700:
                lim_use = interp_linlog(mv, [p[0] for p in tla["w05"]["obs_pb"]], [p[1] for p in tla["w05"]["obs_pb"]])
            else:
                lim_use = lim_res
            row["tla_obs_pb"] = lim_res
            row["tla_acc"] = r_lo["acc"]
            row["tla_lam_LO"] = lam_lo
            row["tla_lam_NLO_K130"] = math.sqrt(lim_use / (1.30 * r_lo["tot_acc_pb"]))
            row["tla_lam_K120"] = math.sqrt(lim_use / (1.20 * r_lo["tot_acc_pb"]))
            row["tla_lam_K145"] = math.sqrt(lim_use / (1.45 * r_lo["tot_acc_pb"]))
            row["tla_lam_CT14"] = math.sqrt(lim_use / (1.30 * r_ct["tot_acc_pb"]))
            row["tla_lam_NNPDFnlo"] = math.sqrt(lim_use / (1.30 * r_nl["tot_acc_pb"]))
            row["tla_lam_mu05"] = math.sqrt(lim_use / (1.30 * r_mu05["tot_acc_pb"]))
            row["tla_lam_mu20"] = math.sqrt(lim_use / (1.30 * r_mu20["tot_acc_pb"]))
            row["tla_lam_exp_K130"] = math.sqrt(lim_exp / (1.30 * r_lo["tot_acc_pb"]))
            row["tla_Gamma_over_m_K130"] = width_2body(mv, row["tla_lam_NLO_K130"], True, pdf_nnpdf) / mv

        # CMS 1806.00843 Tables 1 (600-1600) & 2 (1600-8100): exact printed qq limits, |dEta|<1.3 -> |y*|<0.65
        if 600 <= mv <= 4000:
            tbl = c18_t1 if mv <= 1600 else c18_t2
            lim_obs = interp_linlog(mv, [d["m_GeV"] for d in tbl], [d["obs_pb"] for d in tbl])
            lim_exp = interp_linlog(mv, [d["m_GeV"] for d in tbl], [d["exp_pb"] for d in tbl])
            r_lo = resonant_xsec_pb(mv, 1.0, pdf_nnpdf, mu_scale=1.0, k_factor=1.0, ystar_cut=0.65, eta_max=2.5)
            row["cms18_obs_pb"] = lim_obs
            row["cms18_acc"] = r_lo["acc"]
            row["cms18_lam_LO"] = math.sqrt(lim_obs / r_lo["tot_acc_pb"])
            row["cms18_lam_NLO_K130"] = math.sqrt(lim_obs / (1.30 * r_lo["tot_acc_pb"]))
            row["cms18_lam_exp_K130"] = math.sqrt(lim_exp / (1.30 * r_lo["tot_acc_pb"]))

        # CMS 1911.03947 Fig. 6ul (1800-8700 GeV): |dEta|<1.1 -> |y*|<0.55
        if 1800 <= mv <= 4000:
            lim_obs = interp_linlog(mv, [p[0] for p in c19["obs_pb"]], [p[1] for p in c19["obs_pb"]])
            lim_exp = interp_linlog(mv, [p[0] for p in c19["exp_pb"]], [p[1] for p in c19["exp_pb"]])
            r_lo = resonant_xsec_pb(mv, 1.0, pdf_nnpdf, mu_scale=1.0, k_factor=1.0, ystar_cut=0.55, eta_max=2.5)
            r_ct = resonant_xsec_pb(mv, 1.0, pdf_ct14, mu_scale=1.0, k_factor=1.0, ystar_cut=0.55, eta_max=2.5)
            r_nl = resonant_xsec_pb(mv, 1.0, pdf_nlo, mu_scale=1.0, k_factor=1.0, ystar_cut=0.55, eta_max=2.5)
            r_mu05 = resonant_xsec_pb(mv, 1.0, pdf_nnpdf, mu_scale=0.5, k_factor=1.0, ystar_cut=0.55, eta_max=2.5)
            r_mu20 = resonant_xsec_pb(mv, 1.0, pdf_nnpdf, mu_scale=2.0, k_factor=1.0, ystar_cut=0.55, eta_max=2.5)
            row["cms19_obs_pb"] = lim_obs
            row["cms19_acc"] = r_lo["acc"]
            row["cms19_lam_LO"] = math.sqrt(lim_obs / r_lo["tot_acc_pb"])
            row["cms19_lam_NLO_K130"] = math.sqrt(lim_obs / (1.30 * r_lo["tot_acc_pb"]))
            row["cms19_lam_K120"] = math.sqrt(lim_obs / (1.20 * r_lo["tot_acc_pb"]))
            row["cms19_lam_K145"] = math.sqrt(lim_obs / (1.45 * r_lo["tot_acc_pb"]))
            row["cms19_lam_CT14"] = math.sqrt(lim_obs / (1.30 * r_ct["tot_acc_pb"]))
            row["cms19_lam_NNPDFnlo"] = math.sqrt(lim_obs / (1.30 * r_nl["tot_acc_pb"]))
            row["cms19_lam_mu05"] = math.sqrt(lim_obs / (1.30 * r_mu05["tot_acc_pb"]))
            row["cms19_lam_mu20"] = math.sqrt(lim_obs / (1.30 * r_mu20["tot_acc_pb"]))
            row["cms19_lam_exp_K130"] = math.sqrt(lim_exp / (1.30 * r_lo["tot_acc_pb"]))
            row["cms19_Gamma_over_m_K130"] = width_2body(mv, row["cms19_lam_NLO_K130"], True, pdf_nnpdf) / mv
            row["cms19_ctau0_at_lim_mm"] = ctau0_mm(mv, row["cms19_lam_NLO_K130"], True, pdf_nnpdf)
        prompt_rows.append(row)

    # 5B. Prompt pair-produced 4-jet check vs CMS 2206.09997 Fig. 12
    pair4j_rows = []
    for mv in (500.0, 600.0, 700.0, 800.0, 1000.0, 1500.0):
        s_n = dy_pair_xsec_pb(mv, "snu", pdf_nlo, k_factor=k_nlo_cal)
        s_l = dy_pair_xsec_pb(mv, "smuL", pdf_nlo, k_factor=k_nlo_cal)
        s_w = dy_pair_xsec_pb(mv, "smuL_snu", pdf_nlo, k_factor=k_nlo_cal)
        s_tot = s_n + s_l + s_w
        lim_4j = interp_linlog(mv, [p[0] for p in p12["obs_pb"]], [p[1] for p in p12["obs_pb"]])
        pair4j_rows.append({
            "m_GeV": mv,
            "snu_pb": s_n, "smuL_pb": s_l, "smuL_snu_pb": s_w, "tot_doublet_pb": s_tot,
            "cms2206_obs_sigBA_pb": lim_4j,
            "ratio_tot_to_limit_even_at_A1": s_tot / lim_4j,
        })
    print("\nPrompt 4-jet pair check (assuming B*A=1):")
    for r in pair4j_rows:
        print(f"  m={r['m_GeV']:6.0f}: sig_tot={r['tot_doublet_pb']:.3e} pb vs lim={r['cms2206_obs_sigBA_pb']:.3e} pb (ratio={r['ratio_tot_to_limit_even_at_A1']:.4f})")

    # 5C. Conditional displaced-dijet rates (CMS 2012.01581 Fig. 7).
    disp_masses = [200, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700, 750, 800, 850, 900, 950, 1000, 1100]
    fig7 = limits["cms_displaced_2012_01581_fig7"]
    disp_table = []
    for mv in disp_masses:
        s_n_nlo = dy_pair_xsec_pb(mv, "snu", pdf_nlo, k_factor=k_nlo_cal)
        s_l_nlo = dy_pair_xsec_pb(mv, "smuL", pdf_nlo, k_factor=k_nlo_cal)
        s_w_nlo = dy_pair_xsec_pb(mv, "smuL_snu", pdf_nlo, k_factor=k_nlo_cal)
        s_tot_fb = (s_n_nlo + s_l_nlo + s_w_nlo) * 1000.0
        s_tot_lo_fb = (
            dy_pair_xsec_pb(mv, "snu", pdf_nnpdf, k_factor=1.0)
            + dy_pair_xsec_pb(mv, "smuL", pdf_nnpdf, k_factor=1.0)
            + dy_pair_xsec_pb(mv, "smuL_snu", pdf_nnpdf, k_factor=1.0)
        ) * 1000.0
        s_tot_ct14_fb = (
            dy_pair_xsec_pb(mv, "snu", pdf_ct14, k_factor=k_nlo_cal)
            + dy_pair_xsec_pb(mv, "smuL", pdf_ct14, k_factor=k_nlo_cal)
            + dy_pair_xsec_pb(mv, "smuL_snu", pdf_ct14, k_factor=k_nlo_cal)
        ) * 1000.0

        profile = displaced_profile(mv, fig7)
        sparse = displaced_profile(mv, fig7, with_shape=False)
        obs_ct, clipped = ct_interval(profile, s_tot_fb)
        snu_ct, snu_clipped = ct_interval(profile, s_n_nlo * 1000.)
        sparse_ct, sparse_clipped = ct_interval(sparse, s_tot_fb)
        entry = {
            "m_GeV": float(mv),
            "sig_tot_fb": s_tot_fb, "sig_snu_fb": s_n_nlo * 1000.0,
            "sig_smuL_fb": s_l_nlo * 1000.0, "sig_W_fb": s_w_nlo * 1000.0,
            "sig_tot_LO_fb": s_tot_lo_fb, "sig_tot_CT14_fb": s_tot_ct14_fb,
            "ct_domain_mm": [round(float(10**profile[0][i]), 8) for i in (0, -1)],
            "obs_ct_mm": obs_ct, "obs_ct_clipped": clipped,
            "obs_lam": map_ct_interval(mv, obs_ct, pdf_nnpdf),
            "exp_ct_mm": ct_interval(displaced_profile(mv, fig7, "exp"), s_tot_fb)[0],
            "LO_ct_mm": ct_interval(profile, s_tot_lo_fb)[0],
            "CT14_ct_mm": ct_interval(profile, s_tot_ct14_fb)[0],
            "snu_only_ct_mm": snu_ct, "snu_only_ct_clipped": snu_clipped,
            "snu_only_lam": map_ct_interval(mv, snu_ct, pdf_nnpdf),
            "four_slice_check_ct_mm": sparse_ct,
            "four_slice_check_clipped": sparse_clipped,
        }
        if 300 <= mv <= 1000:
            base = displaced_profile(mv, fig7, match_slices=False)
            entry["left_panel_check_ct_mm"], entry["left_panel_check_clipped"] = ct_interval(base, s_tot_fb)
        disp_table.append(entry)

    print("\nCMS 2012.01581 displaced-dijet exclusion (doublet, NLO-K calibrated):")
    for e in disp_table:
        if e["obs_ct_mm"][0] is not None:
            print(f"  m={e['m_GeV']:5.0f}: sig={e['sig_tot_fb']:7.3f} fb | ctau=[{e['obs_ct_mm'][0]:6.2f}, {e['obs_ct_mm'][1]:7.1f}] mm | "
                  f"lam=[{e['obs_lam'][0]:.2e}, {e['obs_lam'][1]:.2e}]")
        else:
            print(f"  m={e['m_GeV']:5.0f}: sig={e['sig_tot_fb']:7.3f} fb | not excluded")

    print("All charged-track estimates below impose exact physical degeneracy.")
    # 5D. ATLAS 2502.06694 di-track HSCP (smu_L+ smu_L- only, imposed degeneracy)
    # Rescale ATLAS's (tau, m_LR) contour to m_L where sigma(smu_L+smu_L-) = sigma(stau_LR)(m_LR(tau))
    # Rate-equivalent only. MET and isolation response can depend on the decay.
    atlas_pts = limits["atlas_hscp_2502_06694_fig13a"]["obs"]
    m_fine = np.linspace(200.0, 750.0, 111)
    sL_fine = np.array([dy_pair_xsec_pb(mv, "smuL", pdf_nlo, k_factor=k_nlo_cal) for mv in m_fine])
    sR_fine = np.array([dy_pair_xsec_pb(mv, "stauR", pdf_nlo, k_factor=k_nlo_cal) for mv in m_fine])
    sLR_fine = sL_fine + sR_fine
    atlas_reint = []
    for tau_ns, m_lr in atlas_pts:
        sig_at_lr = float(10.0 ** np.interp(m_lr, m_fine, np.log10(sLR_fine)))
        # Mass m_L with same pair cross section (assuming constant di-track efficiency)
        m_l_eq = find_cross(m_fine, sL_fine, np.full_like(m_fine, sig_at_lr))
        ct_mm = tau_ns * C_M_PER_NS * 1000.0
        lam_l = lam_from_ctau0_mm(m_l_eq, ct_mm, True, pdf_nnpdf) if m_l_eq else None
        atlas_reint.append({
            "tau_ns": tau_ns, "ctau0_mm": ct_mm,
            "atlas_m_LR_GeV": m_lr, "reint_m_L_GeV": m_l_eq, "lam_at_m_L": lam_l,
        })
    print("\nATLAS 2502.06694 di-track HSCP reinterpretation (smu_L+ smu_L- only):")
    for r in atlas_reint:
        print(f"  tau={r['tau_ns']:8.1f} ns (ctau={r['ctau0_mm']:9.0f} mm): m_LR={r['atlas_m_LR_GeV']:.1f} -> m_L={r['reint_m_L_GeV']:.1f} GeV, lam={r['lam_at_m_L']:.2e}")

    # 5E. CMS 2410.09164 stable tracks, imposed degeneracy only.
    # Vary associated production efficiency relative to pairs.
    m_hscp = np.linspace(250.0, 1029.0, 157)
    s_ion_h = np.array([interp_linlog(mv, [p[0] for p in ion_pts], [p[1] for p in ion_pts]) for mv in m_hscp])
    s_mas_h = np.array([interp_linlog(mv, [p[0] for p in mas_pts], [p[1] for p in mas_pts]) if mv >= 308.0 else np.nan for mv in m_hscp])
    sL_h = np.array([dy_pair_xsec_pb(mv, "smuL", pdf_nlo, k_factor=k_nlo_cal) for mv in m_hscp])
    sW_h = np.array([dy_pair_xsec_pb(mv, "smuL_snu", pdf_nlo, k_factor=k_nlo_cal) for mv in m_hscp])
    i_m = int(np.searchsorted(m_hscp, 308.0))
    stable_cms = {
        "smuL_only_ioniz_GeV": find_cross(m_hscp, sL_h, s_ion_h),
        "smuL_only_mass_GeV": find_cross(m_hscp[i_m:], sL_h[i_m:], s_mas_h[i_m:]),
        "doublet_rho05_ioniz_GeV": find_cross(m_hscp, sL_h + 0.5 * sW_h, s_ion_h),
        "doublet_rho075_ioniz_GeV": find_cross(m_hscp, sL_h + 0.75 * sW_h, s_ion_h),
        "doublet_rho10_ioniz_GeV": find_cross(m_hscp, sL_h + 1.0 * sW_h, s_ion_h),
        "doublet_rho05_mass_GeV": find_cross(m_hscp[i_m:], sL_h[i_m:] + 0.5 * sW_h[i_m:], s_mas_h[i_m:]),
        "doublet_rho10_mass_GeV": find_cross(m_hscp[i_m:], sL_h[i_m:] + 1.0 * sW_h[i_m:], s_mas_h[i_m:]),
    }
    print("\nCMS 2410.09164 detector-stable HSCP mass limits:", {k: round(v, 1) if v else None for k, v in stable_cms.items()})

    # Illustrative geometric projection for tracker and muon-system radii.
    ct_hscp_grid = np.geomspace(500.0, 1e6, 40)
    cms_hscp_life = []
    for mv in (250.0, 300.0, 400.0, 500.0, 600.0, 650.0, 700.0, 750.0, 800.0):
        lim_s = interp_linlog(mv, [p[0] for p in ion_pts], [p[1] for p in ion_pts])
        surv_11 = dy_pair_survival_and_boost(mv, "smuL", pdf_nnpdf, ct_hscp_grid, r_det_mm=1100.0)
        surv_50 = dy_pair_survival_and_boost(mv, "smuL", pdf_nnpdf, ct_hscp_grid, r_det_mm=5000.0)
        surv_W50 = dy_pair_survival_and_boost(mv, "smuL_snu", pdf_nnpdf, ct_hscp_grid, r_det_mm=5000.0)
        surv_W11 = dy_pair_survival_and_boost(mv, "smuL_snu", pdf_nnpdf, ct_hscp_grid, r_det_mm=1100.0)
        sL_v = dy_pair_xsec_pb(mv, "smuL", pdf_nlo, k_factor=k_nlo_cal)
        sW_v = dy_pair_xsec_pb(mv, "smuL_snu", pdf_nlo, k_factor=k_nlo_cal)
        # Require both charged tracks to survive in CC and one in CN.
        # This is a survival test, not the experimental efficiency.
        def min_ct(sig_eff_arr):
            for ct, se in zip(ct_hscp_grid, sig_eff_arr):
                if se >= lim_s:
                    return float(ct)
            return None
        ct_min_L_5m = min_ct(sL_v * np.array(surv_50["P_surv_2"]))
        ct_min_LW_5m = min_ct(sL_v * np.array(surv_50["P_surv_2"]) + 0.5 * sW_v * np.array(surv_W50["P_surv_1"]))
        ct_min_LW_1m = min_ct(sL_v * np.array(surv_11["P_surv_2"]) + 0.5 * sW_v * np.array(surv_W11["P_surv_1"]))
        cms_hscp_life.append({
            "m_GeV": mv,
            "ct_min_smuL_R5m_mm": ct_min_L_5m,
            "ct_min_doublet05_R5m_mm": ct_min_LW_5m,
            "ct_min_doublet05_R1p1m_mm": ct_min_LW_1m,
            "lam_max_doublet05_R5m": lam_from_ctau0_mm(mv, ct_min_LW_5m, True, pdf_nnpdf) if ct_min_LW_5m else None,
            "lam_max_smuL_R5m": lam_from_ctau0_mm(mv, ct_min_L_5m, True, pdf_nnpdf) if ct_min_L_5m else None,
        })
    print("\nCMS 2410.09164 finite-lifetime projection (R_det=5 m proxy, P_surv_2 for CC + 0.5*P_surv_1 for CN):")
    for r in cms_hscp_life:
        print(f"  m={r['m_GeV']:5.0f}: smuL_R5m={r['ct_min_smuL_R5m_mm']} mm | doublet05_R5m={r['ct_min_doublet05_R5m_mm']} mm | doublet05_R1.1m={r['ct_min_doublet05_R1p1m_mm']} mm")

    # Geometric survival at selected points on the ATLAS stau curve.
    atlas_surv_check = []
    for tau_ns, m_lr in atlas_pts[:5]:
        ct_mm = tau_ns * C_M_PER_NS * 1000.0
        b1 = dy_pair_survival_and_boost(m_lr, "smuL", pdf_nnpdf, [ct_mm], r_det_mm=1000.0)
        b3 = dy_pair_survival_and_boost(m_lr, "smuL", pdf_nnpdf, [ct_mm], r_det_mm=3000.0)
        atlas_surv_check.append({"tau_ns": tau_ns, "m_LR": m_lr, "P_surv_2_R1m": b1["P_surv_2"][0], "P_surv_2_R3m": b3["P_surv_2"][0]})
    print("\nATLAS di-track survival check:", atlas_surv_check)

    # 6. Indirect low-energy bounds
    indirect = {
        "m_dR_eq_1TeV": lam_indirect_bounds(1000.0),
        "m_dR_eq_2TeV": lam_indirect_bounds(2000.0),
        "m_dR_eq_5TeV": lam_indirect_bounds(5000.0),
    }
    print("\nIndirect bounds:", json.dumps(indirect, indent=2))

    # 7. Save full JSON results
    results = {
        "benchmark": {
            "model": "Simplified doublet with only lambda'_211 (mass-eigenstate down-quark basis). No generic MSSM charged-track limits.",
            "spectrum": "Imposed pole masses m(snu_mu) = m(smu_L) = m, including radiative effects. All other superpartners decoupled.",
            "decays": "RPV dijets only in this imposed model for nonzero coupling. Neutral -> d dbar. Charged -> d ubar or d cbar and conjugates. Zero coupling gives stable particles.",
            "charged_RPV_flavor_weights_normalized": {
                "ud": V_UD**2 / (V_UD**2 + V_CD**2),
                "cd": V_CD**2 / (V_UD**2 + V_CD**2),
            },
            "hscp_applicability": "All HSCP results require the imposed exact degeneracy and efficiency assumptions in solution.md. For split smuons add the weak width.",
            "displaced_applicability": "Equal-efficiency estimates compared with neutral CMS jet-jet limits. See conversion_check.py for nonzero splitting.",
            "sqrt_s_GeV": SQRT_S,
            "K_DY_NLO_NLL_calibrated_to_CMS_2410_09164": k_nlo_cal,
            "K_res_NLO_nominal": 1.30,
            "K_res_NLO_band": [1.20, 1.45],
            "sources": [
                "hep-ph/9709356 (Martin, tree slepton mass relation, Eq. 8.4.16)",
                "arXiv:1003.5664 (Katz and Tweedie, Eq. 1 and Fig. 1)",
                "hep-ph/0503172 (Djouadi, scalar-current QCD factor, Eq. 2.11)",
                "hep-ph/0406039 (Barbier et al., Phys. Rep. 420 (2005) 1)",
                "hep-ph/0207247 (Choudhury, Majhi, Ravindran, Nucl. Phys. B 660 (2003) 343)",
                "arXiv:1804.03496 (ATLAS TLA dijet, 3.6 & 29.3 fb^-1, Fig. 6)",
                "arXiv:1806.00843 (CMS scouting + high-mass dijet, 27 & 36 fb^-1, Tables 1-2)",
                "arXiv:1911.03947 (CMS high-mass dijet, 137 fb^-1, Fig. 6ul)",
                "arXiv:2012.01581 (CMS displaced dijets, 132 fb^-1, Fig. 7)",
                "arXiv:2206.09997 (CMS nonresonant pair-produced dijets, 138 fb^-1, Fig. 12)",
                "arXiv:2410.09164 (CMS HSCP dE/dx, 101 fb^-1, Fig. 6r & Table 3)",
                "arXiv:2502.06694 (ATLAS di-track HSCP dE/dx + ToF, 140 fb^-1, Fig. 13a)",
            ],
        },
        "rpv_width_example": {
            "m_GeV": 1000.,
            "lambda_0p1_tree_GeV": width_2body(1000., 0.1, False),
            "lambda_0p1_corrected_GeV": width_2body(1000., 0.1, pdf=pdf_nnpdf),
            "lambda_1e-8_ct_mm": ctau0_mm(1000., 1.e-8, pdf=pdf_nnpdf),
            "lambda_1e-7_ct_mm": ctau0_mm(1000., 1.e-7, pdf=pdf_nnpdf)
        },
        "pdf_checks": pdf_checks,
        "dy_validation_vs_cms_2410_09164": dy_val,
        "cms_2410_09164_table3_validation": cms_t3_check,
        "cms_2206_09997_stop_validation_GeV": intervals,
        "cms_2012_01581_L_vs_R_max_rel_diff": max(c["rel_diff"] for c in limits["cms_displaced_2012_01581_fig7"]["left_right_crosscheck"]),
        "convergence": {"resonant_ny": conv_res, "dy_ns_ny": conv_dy, "survival_ns_ny_nth": conv_surv},
        "boost_comparison_vs_cms_jetjet": boost_cmp,
        "prompt_resonant_limits": prompt_rows,
        "prompt_pair_4jet_check": pair4j_rows,
        "displaced_conventions": {
            "model": "Imposed equal physical masses. Event efficiency set to the CMS jet-jet efficiency.",
            "method": "30 mm uses the right panel directly. Between 300 and 1000 GeV, match left-panel lifetime shapes to four right-panel slices. Outside these masses use only the four slices.",
            "clipping": "Booleans in order of increasing proper length. True means a domain edge, not an observed crossing. Lambda intervals are in increasing coupling order.",
            "diagnostics": "four_slice_check uses log-linear interpolation in proper length (log-log) on 3 to 3000 mm. left_panel_check omits the right-panel correction."
        },
        "displaced_dijet_limits": disp_table,
        "atlas_hscp_2502_06694_reint": atlas_reint,
        "atlas_hscp_survival_check": atlas_surv_check,
        "cms_hscp_2410_09164_stable_GeV": stable_cms,
        "cms_hscp_2410_09164_finite_lifetime": cms_hscp_life,
        "indirect_bounds": indirect,
    }
    out_path = os.path.join(OUT_DIR, "rpv_lambda211_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2, allow_nan=False)
        f.write("\n")
    print("\nSaved", os.path.basename(out_path))

    return results


if __name__ == "__main__":
    main()
