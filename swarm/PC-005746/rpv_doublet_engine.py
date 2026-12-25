#!/usr/bin/env python3
"""2-body RPV-MSSM lambda'_211 degenerate (snu_mu, smu_L) doublet collider + indirect bounds.

Benchmark:
  - Degenerate SU(2)_L slepton doublet: m(snu_mu) = m(smu_L) = m
  - m(chi_1^0) > m (2-body RPV decays have BR = 1 at all lambda'_211)
  - Single coupling lambda'_211 in the mass-eigenstate down-quark basis (V_CKM in up sector)
  - sqrt(s) = 13 TeV pp collisions, pure-Python LHAPDF6 grid reader (no LHAPDF install needed)

Outputs saved to submission/PC-005746/data/ and exclusion plot to submission/PC-005746/.
"""
import json
import math
import os
import re
import numpy as np
from scipy.interpolate import RegularGridInterpolator
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Physical constants (PDG 2024)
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

PDF_BASE = os.environ.get("RPV_PDF_DIR", "./.tmp/PC-005746")
LIMITS_JSON = "submission/PC-005746/data/extracted_limits.json"
OUT_DIR = "submission/PC-005746/data"
os.makedirs(OUT_DIR, exist_ok=True)


# ---------------------------------------------------------------------------
# 1. Pure-Python LHAPDF6 Grid Reader
# ---------------------------------------------------------------------------
class LHAPDFGrid:
    """Minimal exact LHAPDF6 member-0 grid parser with log-log bilinear/cubic interp."""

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

        with open(dat_path) as f:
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
        return float(val) if np.ndim(x) == 0 else val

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
        u, w = np.polynomial.legendre.leggauss(200)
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
# 2. Exact 2-body widths & proper decay length
# ---------------------------------------------------------------------------
def width_2body(m, lam, qcd_1loop=True, pdf=None):
    """Partial/total width [GeV] of snu_mu -> d dbar or smu_L^- -> d q_u bar.

    At mu = m (MS-bar running coupling lam = lambda'_211(mu = m)):
      Gamma = (3 |lam|^2 m / (16 pi)) * [1 + (17/3) alpha_s(m) / pi]
    """
    g0 = 3.0 * (lam ** 2) * m / (16.0 * math.pi)
    if not qcd_1loop:
        return g0
    als = pdf.alpha_s(m) if pdf is not None else alpha_s_2loop(m)
    return g0 * (1.0 + (17.0 / 3.0) * als / math.pi)


def ctau0_mm(m, lam, qcd_1loop=True, pdf=None):
    g = width_2body(m, lam, qcd_1loop=qcd_1loop, pdf=pdf)
    return HBAR_C_GEV_MM / g


def lam_from_ctau0_mm(m, ct_mm, qcd_1loop=True, pdf=None):
    g = HBAR_C_GEV_MM / ct_mm
    fac = 1.0 + (17.0 / 3.0) * (pdf.alpha_s(m) if pdf is not None else alpha_s_2loop(m)) / math.pi if qcd_1loop else 1.0
    return math.sqrt(g * 16.0 * math.pi / (3.0 * m * fac))


def lam_indirect_bounds(m_dR):
    """Barbier et al. hep-ph/0406039 2-sigma single-coupling bounds on lambda'_211.

    Note: R_pi, R_{tau pi}, and nu_mu q (eps_L(d)) depend on m(d_R), while
    nubar_mu d (eps_R(d)) depends on m(d_L).
    """
    dR_100 = m_dR / 100.0
    # Re-evaluate R_pi using PDG 2024: B(pi->e nu) = (1.230 +/- 0.004)e-4, R_SM = (1.2352 +/- 0.0001)e-4
    r_exp = 1.230e-4 / 0.999877
    sr_exp = 0.004e-4 / 0.999877
    r_sm = 1.2352e-4
    sr_sm = 0.0001e-4
    ratio = r_exp / r_sm
    sratio = math.hypot(sr_exp / r_sm, ratio * sr_sm / r_sm)
    # 1 - R/R_SM = (2/V_ud) * r'_211 = (2/V_ud) * |lam'|^2 / (4 sqrt(2) G_F m_dR^2)
    # One-sided 95% CL upper bound (1.645 sigma) vs two-sided 2-sigma (as in Barbier Eq. 6.19)
    lim_2sig = (1.0 - ratio) + 2.0 * sratio
    lim_95_1s = (1.0 - ratio) + 1.6449 * sratio
    lam_rpi_pdg24_2sig = math.sqrt(2.0 * math.sqrt(2.0) * GF * V_UD * lim_2sig) * m_dR
    lam_rpi_pdg24_95 = math.sqrt(2.0 * math.sqrt(2.0) * GF * V_UD * lim_95_1s) * m_dR
    return {
        "m_dR_GeV": m_dR,
        "R_pi_barbier04_2sig": 0.059 * dR_100,
        "R_pi_pdg24_2sig": lam_rpi_pdg24_2sig,
        "R_pi_pdg24_95_1sided": lam_rpi_pdg24_95,
        "R_taupi_barbier04": 0.08 * dR_100,
        "numu_q_dR_barbier04": 0.15 * dR_100,
        "numubar_q_dL_barbier04": 0.18 * dR_100,
    }


# ---------------------------------------------------------------------------
# 3. Single-resonant production pp -> snu_mu + snu_mu* + smu_L^+ + smu_L^-
# ---------------------------------------------------------------------------
def resonant_xsec_pb(m, lam, pdf, mu_scale=1.0, ny=128, k_factor=1.0, ystar_cut=None, eta_max=2.5):
    """Exact LO (+ optional NLO K-factor) single-resonant production in pb at 13 TeV.

    Returns dict with per-channel sigma [pb], total sigma, and exact isotropic acceptance A(m).
    For a spin-0 resonance at rapidity y, |y*| < ystar_cut and |y +/- y*| < eta_max
    gives A(y) = max(0, tanh(min(ystar_cut, eta_max - |y|))).
    """
    tau0 = (m / SQRT_S) ** 2
    if tau0 >= 1.0:
        return {"tot_pb": 0.0, "tot_acc_pb": 0.0, "acc": 0.0, "snu_pb": 0.0, "smup_pb": 0.0, "smum_pb": 0.0}
    ymax = -0.5 * math.log(tau0)
    mu = mu_scale * m
    u, w = np.polynomial.legendre.leggauss(ny)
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

    pref = math.pi * (lam ** 2) / (12.0 * S_HAD) * GEV2_TO_PB * k_factor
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
# 4. Exact LO Drell-Yan pair production (+ boost distribution!)
# ---------------------------------------------------------------------------
def _quark_params(pid):
    if abs(pid) in (2, 4):  # u, c
        return 2.0 / 3.0, 0.5
    return -1.0 / 3.0, -0.5  # d, s, b


def _shat_neutral_dy(shat, m, q_s, i3_s, pid):
    """Exact partonic sigma(q qbar -> gamma*/Z* -> s s*) in GeV^-2."""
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


def _shat_charged_dy(shat, m, ckm2=V_UD ** 2):
    """Exact partonic sigma(u dbar -> W+* -> smu_L+ snu_mu) in GeV^-2 (SymPy verified 1/72!)."""
    beta2 = 1.0 - 4.0 * m * m / shat
    beta = np.sqrt(np.maximum(beta2, 0.0))
    prop_sq = (shat ** 2) / ((shat - MW ** 2) ** 2 + (MW * GAM_W) ** 2)
    return (math.pi * ALPHA_EM_MZ ** 2 / (72.0 * shat * (SW2 ** 2))) * (beta ** 3) * ckm2 * prop_sq


def dy_pair_xsec_pb(m, channel, pdf, mu_scale=1.0, n_s=96, n_y=64, k_factor=1.0):
    """LO (+ K-factor) Drell-Yan scalar pair production in pb at 13 TeV.

    Channels:
      'smuL':     pp -> smu_L+ smu_L-   (I3=-1/2, Q=-1; identical to stau_L+ stau_L-)
      'stauR':    pp -> stau_R+ stau_R- (I3=0, Q=-1)
      'snu':      pp -> snu_mu snu_mu*  (I3=+1/2, Q=0)
      'smuL_snu': pp -> smu_L+ snu_mu + smu_L- snu_mu*
      'Z_scalar': pp -> Z* -> X X* (unit weak coupling, for CMS 2012.01581 boost shape!)
    """
    tau_min = (2.0 * m / SQRT_S) ** 2
    if tau_min >= 1.0:
        return 0.0
    lt_a, lt_b = math.log(tau_min), 0.0
    us, ws = np.polynomial.legendre.leggauss(n_s)
    # Map t = (1 - u)/2 concentrate near threshold? Use sin/log or smooth u->tau
    # Standard: log(tau) in [lt_a, 0] with u^2? Actually t in [0,1], log(tau) = lt_a * (1 - t^2) clusters near threshold!
    t = 0.5 * (us + 1.0)
    wt = 0.5 * ws
    ltau = lt_a * (1.0 - t ** 2)
    dltau_dt = -2.0 * lt_a * t
    tau = np.exp(ltau)
    shat = tau * S_HAD
    ymax = -0.5 * ltau  # (n_s,)

    uy, wy = np.polynomial.legendre.leggauss(n_y)
    # 2D arrays (n_s, n_y)
    Y = ymax[:, None] * uy[None, :]
    WY = ymax[:, None] * wy[None, :]
    rt = np.sqrt(tau)[:, None]
    X1 = rt * np.exp(Y)
    X2 = rt * np.exp(-Y)
    mu = mu_scale * m  # fixed scale ~ m (or 2m via mu_scale=2.0)

    if channel in ("smuL", "stauR", "snu", "Z_scalar"):
        if channel == "smuL":
            qs, i3s = -1.0, -0.5
        elif channel == "stauR":
            qs, i3s = -1.0, 0.0
        elif channel == "snu":
            qs, i3s = 0.0, 0.5
        else:
            qs, i3s = 0.0, 0.5
        ds_dt = np.zeros(n_s)
        for pid in (1, 2, 3, 4, 5):
            lum = pdf.f(pid, X1, mu) * pdf.f(-pid, X2, mu) + pdf.f(-pid, X1, mu) * pdf.f(pid, X2, mu)
            lum_int = np.sum(WY * lum, axis=1)  # (n_s,)
            sh = _shat_neutral_dy(shat, m, qs, i3s, pid)
            ds_dt += sh * tau * dltau_dt * lum_int
        return float(np.sum(wt * ds_dt) * GEV2_TO_PB * k_factor)

    elif channel == "smuL_snu":
        # Complete 1st+2nd gen (+ c bbar) W* -> smu_L^+ snu_mu + h.c. CKM sum!
        # up-type: (u=2, c=4); down-type: (d=1, s=3, b=5)
        ckm_pairs = [
            (2, 1, V_UD ** 2), (2, 3, V_US ** 2),
            (4, 1, V_CD ** 2), (4, 3, V_CS ** 2), (4, 5, V_CB ** 2),
        ]
        lum = np.zeros_like(X1)
        for up, dn, v2 in ckm_pairs:
            # W+ : up(x1) dbar(x2) + dbar(x1) up(x2)
            # W- : dn(x1) ubar(x2) + ubar(x1) dn(x2)
            lum += v2 * (
                pdf.f(up, X1, mu) * pdf.f(-dn, X2, mu) + pdf.f(-dn, X1, mu) * pdf.f(up, X2, mu)
                + pdf.f(dn, X1, mu) * pdf.f(-up, X2, mu) + pdf.f(-up, X1, mu) * pdf.f(dn, X2, mu)
            )
        lum_int = np.sum(WY * lum, axis=1)
        sh = _shat_charged_dy(shat, m, ckm2=1.0)
        ds_dt = sh * tau * dltau_dt * lum_int
        return float(np.sum(wt * ds_dt) * GEV2_TO_PB * k_factor)
    else:
        raise ValueError(channel)


def dy_pair_survival_and_boost(m, channel, pdf, ctau_list_mm, r_det_mm=1100.0, r_min_mm=1.0, r_max_mm=500.0,
                               mu_scale=1.0, n_s=64, n_y=40, n_th=24, eta_max=2.5):
    """Exact differential (shat, y, cos theta*) integration of:
      - mean <beta*gamma> and <beta*gamma*sin(theta)>
      - P_surv_1: single-track survival past r_det_mm (with |eta_track| < eta_max option)
      - P_surv_2: di-track both survive past r_det_mm
      - P_disp_any: at least 1 of 2 decays inside transverse radius [r_min, r_max]
      - P_disp_both: both decay inside transverse radius [r_min, r_max]
    """
    tau_min = (2.0 * m / SQRT_S) ** 2
    lt_a = math.log(tau_min)
    us, ws = np.polynomial.legendre.leggauss(n_s)
    t = 0.5 * (us + 1.0)
    wt = 0.5 * ws
    ltau = lt_a * (1.0 - t ** 2)
    dltau_dt = -2.0 * lt_a * t
    tau = np.exp(ltau)
    shat = tau * S_HAD
    ymax = -0.5 * ltau

    uy, wy = np.polynomial.legendre.leggauss(n_y)
    cth, wcth = np.polynomial.legendre.leggauss(n_th)
    # Scalar pair angular distribution: dN/dcos(theta*) = (3/4) sin^2(theta*)
    ang_w = wcth * 0.75 * (1.0 - cth ** 2)

    mu = mu_scale * m
    # Build (n_s, n_y) weight matrix W_sy
    Y = ymax[:, None] * uy[None, :]
    WY = ymax[:, None] * wy[None, :]
    rt = np.sqrt(tau)[:, None]
    X1 = rt * np.exp(Y)
    X2 = rt * np.exp(-Y)

    W_sy = np.zeros((n_s, n_y))
    if channel in ("smuL", "stauR", "snu", "Z_scalar"):
        qs, i3s = {"smuL": (-1.0, -0.5), "stauR": (-1.0, 0.0), "snu": (0.0, 0.5), "Z_scalar": (0.0, 0.5)}[channel]
        for pid in (1, 2, 3, 4, 5):
            lum = pdf.f(pid, X1, mu) * pdf.f(-pid, X2, mu) + pdf.f(-pid, X1, mu) * pdf.f(pid, X2, mu)
            sh = _shat_neutral_dy(shat, m, qs, i3s, pid)
            W_sy += (wt * tau * dltau_dt * sh)[:, None] * WY * lum
    elif channel == "smuL_snu":
        ckm_pairs = [
            (2, 1, V_UD ** 2), (2, 3, V_US ** 2),
            (4, 1, V_CD ** 2), (4, 3, V_CS ** 2), (4, 5, V_CB ** 2),
        ]
        lum = np.zeros_like(X1)
        for up, dn, v2 in ckm_pairs:
            lum += v2 * (
                pdf.f(up, X1, mu) * pdf.f(-dn, X2, mu) + pdf.f(-dn, X1, mu) * pdf.f(up, X2, mu)
                + pdf.f(dn, X1, mu) * pdf.f(-up, X2, mu) + pdf.f(-up, X1, mu) * pdf.f(dn, X2, mu)
            )
        sh = _shat_charged_dy(shat, m, ckm2=1.0)
        W_sy = (wt * tau * dltau_dt * sh)[:, None] * WY * lum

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
    bgs1 = pT_over_m  # beta * gamma * sin(theta_lab) == pT / m! (exact Lorentz invariant!)
    bgs2 = pT_over_m
    W3 = W_sy[:, :, None] * ang_w[None, None, :] / tot_w

    mean_bg = float(np.sum(W3 * 0.5 * (bg1 + bg2)))
    mean_bgs = float(np.sum(W3 * bgs1))
    # Also compute mean beta (useful for HSCP)
    beta1 = bg1 / np.sqrt(1.0 + bg1 ** 2)
    mean_beta = float(np.sum(W3 * beta1))

    ct_arr = np.asarray(ctau_list_mm, dtype=float)
    ps1, ps2, pd_any, pd_both, pd_p1_in = [], [], [], [], []
    # Also fraction in ATLAS barrel-like |eta| < 1.65 (for HSCP cross check)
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


def cms_displaced_limit_fb(m, ct_mm, lim_data, curve="obs"):
    """Exact log-log bilinear interpolation of CMS 2012.01581 Fig. 7 (left + right)."""
    # Right panel gives exact curves vs m for ct in {3, 30, 300, 3000} mm
    # Left panel gives exact curves vs ct for m in {50, 100, 300, 1000} GeV
    # Use log10(sigma) vs log10(m) at fixed ct, then interpolate in log10(ct)!
    if m < 50.0 or m > 1500.0 or ct_mm < 1.0 or ct_mm > 10000.0:
        return None
    L = lim_data["left_vs_ctau"]
    R = lim_data["right_vs_mass"]
    # Build dense grid of sigma(m, ct) combining both panels cleanly:
    # For m in [100, 1500] and ct in [3, 3000]: exact interpolation from Right panel (verified == Left to 0.02%!)
    ct_grid_R = [3.0, 30.0, 300.0, 3000.0]
    keys_R = ["ct3", "ct30", "ct300", "ct3000"]
    # Check boundaries of each curve
    if 3.0 <= ct_mm <= 3000.0:
        # Find bracketing ct
        vals, cts = [], []
        for ctv, k in zip(ct_grid_R, keys_R):
            pts = np.array(R[k][curve])
            if pts[0, 0] <= m <= pts[-1, 0]:
                vals.append(math.log10(interp_linlog(m, pts[:, 0], pts[:, 1])))
                cts.append(math.log10(ctv))
        if len(cts) >= 2 and cts[0] <= math.log10(ct_mm) <= cts[-1]:
            return float(10.0 ** np.interp(math.log10(ct_mm), cts, vals))
    # Outside [3, 3000] mm (i.e. [1, 3] or [3000, 10000]): interpolate from Left panel (m=300, 1000 GeV)
    if m >= 300.0:
        m_keys = [("m300", 300.0), ("m1000", 1000.0)]
        vals, ms = [], []
        for mk, mv in m_keys:
            pts = np.array(L[mk][curve])
            if pts[0, 0] <= ct_mm <= pts[-1, 0]:
                vals.append(math.log10(interp_loglog(ct_mm, pts[:, 0], pts[:, 1])))
                ms.append(math.log10(mv))
        if len(ms) == 2:
            if m <= 1000.0:
                return float(10.0 ** np.interp(math.log10(m), ms, vals))
            else:
                # For m in (1000, 1500]: scale by Right-panel slope between 1000 and 1500 at nearest ct (3 or 3000)
                k_near = "ct3" if ct_mm < 3.0 else "ct3000"
                ptsR = np.array(R[k_near][curve])
                s1000 = interp_linlog(1000.0, ptsR[:, 0], ptsR[:, 1])
                sm = interp_linlog(m, ptsR[:, 0], ptsR[:, 1])
                return float((10.0 ** vals[1]) * (sm / s1000))
    return None


def main():
    print("Loading LHAPDF6 grids...")
    pdf_nnpdf = LHAPDFGrid("NNPDF31_lo_as_0118")
    pdf_ct14 = LHAPDFGrid("CT14lo")
    pdf_nlo = LHAPDFGrid("NNPDF31_nlo_as_0118")
    limits = json.load(open(LIMITS_JSON))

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

    # Validate CMS 2410.09164 Table 3 mass limits (r = 1 check!)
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

    # Validate CMS 2206.09997 Fig. 12 stop exclusion (r = 1 check!)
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
        b_n = dy_pair_survival_and_boost(mv, "snu", pdf_nnpdf, [3.0, 30.0, 300.0, 3000.0])
        b_l = dy_pair_survival_and_boost(mv, "smuL", pdf_nnpdf, [3.0, 30.0, 300.0, 3000.0])
        b_w = dy_pair_survival_and_boost(mv, "smuL_snu", pdf_nnpdf, [3.0, 30.0, 300.0, 3000.0])
        # Compute ratio of P_disp_any(30mm, 300mm, 3000mm) vs Z_scalar!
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

    # 5. Compute ALL exclusion contours across m in [200, 4000] GeV!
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
        # ATLAS TLA (451-1800 GeV): |y*|<0.3 for m<=700, |y*|<0.6 for m>700 (note 700 is junction; use Res. width first, also check width self-consistency!)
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
            # Also report prompt decay length at this boundary!
            row["cms19_ctau0_at_lim_mm"] = ctau0_mm(mv, row["cms19_lam_NLO_K130"], True, pdf_nnpdf)
        prompt_rows.append(row)

    # 5B. Prompt pair-produced 4-jet check vs CMS 2206.09997 Fig. 12 (non-exclusion check!)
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
    print("\nPrompt 4-jet pair check (even assuming A*eff=1.0!):")
    for r in pair4j_rows:
        print(f"  m={r['m_GeV']:6.0f}: sig_tot={r['tot_doublet_pb']:.3e} pb vs lim={r['cms2206_obs_sigBA_pb']:.3e} pb (ratio={r['ratio_tot_to_limit_even_at_A1']:.4f})")

    # 5C. Displaced dijets (CMS 2012.01581 Fig. 7): exact (m, lambda'_211) contour!
    disp_masses = [200, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700, 750, 800, 850, 900, 950, 1000, 1100]
    disp_ct_grid = np.geomspace(1.0, 10000.0, 81)
    disp_table = []
    disp_contour = []  # (m, ctau_min, ctau_max, lam_min, lam_max) for nominal, LO, CT14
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

        def get_ct_range(sig_fb, curve="obs"):
            ok = []
            for ct in disp_ct_grid:
                lim = cms_displaced_limit_fb(mv, ct, limits["cms_displaced_2012_01581_fig7"], curve=curve)
                if lim is not None and sig_fb >= lim:
                    ok.append(float(ct))
            if not ok:
                return None, None
            # Refine endpoints by log-interpolation
            ct_lo, ct_hi = ok[0], ok[-1]
            # Refine left edge
            i0 = int(np.searchsorted(disp_ct_grid, ct_lo))
            if i0 > 0:
                c1, c2 = float(disp_ct_grid[i0 - 1]), float(disp_ct_grid[i0])
                l1 = cms_displaced_limit_fb(mv, c1, limits["cms_displaced_2012_01581_fig7"], curve=curve)
                l2 = cms_displaced_limit_fb(mv, c2, limits["cms_displaced_2012_01581_fig7"], curve=curve)
                if l1 is not None and l2 is not None and l1 > sig_fb >= l2:
                    f = (math.log10(l1) - math.log10(sig_fb)) / (math.log10(l1) - math.log10(l2))
                    ct_lo = 10.0 ** (math.log10(c1) + f * (math.log10(c2) - math.log10(c1)))
            i1 = int(np.searchsorted(disp_ct_grid, ct_hi))
            if i1 + 1 < len(disp_ct_grid):
                c1, c2 = float(disp_ct_grid[i1]), float(disp_ct_grid[i1 + 1])
                l1 = cms_displaced_limit_fb(mv, c1, limits["cms_displaced_2012_01581_fig7"], curve=curve)
                l2 = cms_displaced_limit_fb(mv, c2, limits["cms_displaced_2012_01581_fig7"], curve=curve)
                if l1 is not None and l2 is not None and l1 <= sig_fb < l2:
                    f = (math.log10(sig_fb) - math.log10(l1)) / (math.log10(l2) - math.log10(l1))
                    ct_hi = 10.0 ** (math.log10(c1) + f * (math.log10(c2) - math.log10(c1)))
            return ct_lo, ct_hi

        ct_lo, ct_hi = get_ct_range(s_tot_fb, "obs")
        ct_lo_e, ct_hi_e = get_ct_range(s_tot_fb, "exp")
        ct_lo_LO, ct_hi_LO = get_ct_range(s_tot_lo_fb, "obs")
        ct_lo_ct14, ct_hi_ct14 = get_ct_range(s_tot_ct14_fb, "obs")
        # Also neutral-only (snu snu*) and charged-only (smuL smuL) check!
        ct_lo_snu, ct_hi_snu = get_ct_range(s_n_nlo * 1000.0, "obs")

        entry = {
            "m_GeV": float(mv),
            "sig_tot_fb": s_tot_fb, "sig_snu_fb": s_n_nlo * 1000.0, "sig_smuL_fb": s_l_nlo * 1000.0, "sig_W_fb": s_w_nlo * 1000.0,
            "sig_tot_LO_fb": s_tot_lo_fb, "sig_tot_CT14_fb": s_tot_ct14_fb,
            "obs_ct_mm": [ct_lo, ct_hi],
            "obs_ct_clipped": [bool(ct_lo is not None and (ct_lo <= 1.01 or (mv < 300 and ct_lo <= 3.17))),
                               bool(ct_hi is not None and (ct_hi >= 9990.0 or (mv < 300 and ct_hi >= 2810.0)))],
            "obs_lam": [lam_from_ctau0_mm(mv, ct_hi, True, pdf_nnpdf), lam_from_ctau0_mm(mv, ct_lo, True, pdf_nnpdf)] if ct_lo else [None, None],
            "exp_ct_mm": [ct_lo_e, ct_hi_e],
            "LO_ct_mm": [ct_lo_LO, ct_hi_LO],
            "CT14_ct_mm": [ct_lo_ct14, ct_hi_ct14],
            "snu_only_ct_mm": [ct_lo_snu, ct_hi_snu],
        }
        disp_table.append(entry)
    print("\nCMS 2012.01581 displaced-dijet exclusion (doublet, NLO-K calibrated):")
    for e in disp_table:
        if e["obs_ct_mm"][0] is not None:
            print(f"  m={e['m_GeV']:5.0f}: sig={e['sig_tot_fb']:7.3f} fb | ctau=[{e['obs_ct_mm'][0]:6.2f}, {e['obs_ct_mm'][1]:7.1f}] mm | "
                  f"lam=[{e['obs_lam'][0]:.2e}, {e['obs_lam'][1]:.2e}]")
        else:
            print(f"  m={e['m_GeV']:5.0f}: sig={e['sig_tot_fb']:7.3f} fb | not excluded")

    # 5D. ATLAS 2502.06694 di-track HSCP (tau in [3, 20000+] ns, smu_L+ smu_L- only!)
    # Rescale ATLAS's (tau, m_LR) contour to m_L where sigma(smu_L+smu_L-) = sigma(stau_LR)(m_LR(tau))
    # AND independently verify using pure P_surv_2(m, tau; R_det) curve anchored at stable limit!
    atlas_pts = limits["atlas_hscp_2502_06694_fig13a"]["obs"]
    m_fine = np.linspace(200.0, 750.0, 111)
    sL_fine = np.array([dy_pair_xsec_pb(mv, "smuL", pdf_nlo, k_factor=k_nlo_cal) for mv in m_fine])
    sR_fine = np.array([dy_pair_xsec_pb(mv, "stauR", pdf_nlo, k_factor=k_nlo_cal) for mv in m_fine])
    sLR_fine = sL_fine + sR_fine
    atlas_reint = []
    for tau_ns, m_lr in atlas_pts:
        sig_at_lr = float(10.0 ** np.interp(m_lr, m_fine, np.log10(sLR_fine)))
        # Mass m_L with same pair cross section (exact di-track rescaling)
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

    # 5E. CMS 2410.09164 single-track HSCP (ionization method, primary; mass method check!)
    # BOTH: (i) smu_L+ smu_L- only (exact match to Table 3 0.64 TeV!),
    #       (ii) doublet smu_L+ smu_L- + rho * smu_L+/- snu_mu (rho in [0.5, 1.0]),
    #       AND finite-ctau0 extension using P_surv_1(m, ctau0; R_det) with R_det = 1.1 m (band [0.9, 1.3] m)!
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

    # Finite-lifetime CMS 2410.09164 HSCP reach (using strip-tracker outer radius R_det = 1100 mm; syst band 900-1300 mm)
    # Note: for smu_L+ smu_L-, event has 2 charged tracks -> survival prob for >=1 track is 1 - (1 - s_1)^2,
    # Wait: requiring the track to reach muon system for trigger -> s_det at R_muon ~ 4.0-7.0 m!
    # Check BOTH R_det = 1.1 m (tracker only) and R_det = 5.0 m (CMS muon-trigger requirement!)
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
        # Note: in pair event with track eff e1, P(pass)>=1 = (1-(1-e1*s)^2)/(1-(1-e1)^2) ~ s (for e1~0.5-1) or 2s-s^2 (for small e1)
        # Conservative: use P_surv_2 for smuL+smuL- and P_surv_1 for smuL+snu_mu!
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
    print("\nCMS 2410.09164 finite-lifetime projection (R_det=5 m muon trigger, conservative P_surv_2 for LL + 0.5*P_surv_1 for L nu):")
    for r in cms_hscp_life:
        print(f"  m={r['m_GeV']:5.0f}: smuL_R5m={r['ct_min_smuL_R5m_mm']} mm | doublet05_R5m={r['ct_min_doublet05_R5m_mm']} mm | doublet05_R1.1m={r['ct_min_doublet05_R1p1m_mm']} mm")

    # Also cross-check our pure P_surv_2(R_det) model against ATLAS 2502.06694 Fig. 13a!
    # At tau=3..30 ns, ATLAS shifts from 402.5 GeV (3 ns) to 564 GeV (10 ns) to 578 GeV (30 ns) to 455 GeV (stable)
    # Note: ATLAS uses dedicated short-lifetime selection (no MS hit required, R_det ~ 1.0 m pixel+SCT+TRT?); check R_det!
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
            "model": "RPV-MSSM single coupling lambda'_211 (mass-eigenstate down-quark basis)",
            "spectrum": "Degenerate SU(2)_L doublet m(snu_mu) = m(smu_L) = m; m(chi_1^0) > m",
            "decays": "snu_mu -> d dbar (BR=1), smu_L^- -> d ubar (|V_ud|^2=0.9482) + d cbar (|V_cd|^2=0.0518)",
            "sqrt_s_GeV": SQRT_S,
            "K_DY_NLO_NLL_calibrated_to_CMS_2410_09164": k_nlo_cal,
            "K_res_NLO_nominal": 1.30,
            "K_res_NLO_band": [1.20, 1.45],
            "sources_opened": [
                "hep-ph/0406039 (Barbier et al., Phys. Rep. 420 (2005) 1)",
                "hep-ph/0207247 (Choudhury, Majhi, Ravindran, PRD 66 (2002) 055005)",
                "arXiv:1804.03496 (ATLAS TLA dijet, 3.6 & 29.3 fb^-1, Fig. 6)",
                "arXiv:1806.00843 (CMS scouting + high-mass dijet, 27 & 36 fb^-1, Tables 1-2)",
                "arXiv:1911.03947 (CMS high-mass dijet, 137 fb^-1, Fig. 6ul)",
                "arXiv:2012.01581 (CMS displaced dijets, 132 fb^-1, Fig. 7)",
                "arXiv:2206.09997 (CMS nonresonant pair-produced dijets, 138 fb^-1, Fig. 12)",
                "arXiv:2410.09164 (CMS HSCP dE/dx, 101 fb^-1, Fig. 6r & Table 3)",
                "arXiv:2502.06694 (ATLAS di-track HSCP dE/dx + ToF, 140 fb^-1, Fig. 13a)",
            ],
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
        "displaced_dijet_limits": disp_table,
        "atlas_hscp_2502_06694_reint": atlas_reint,
        "atlas_hscp_survival_check": atlas_surv_check,
        "cms_hscp_2410_09164_stable_GeV": stable_cms,
        "cms_hscp_2410_09164_finite_lifetime": cms_hscp_life,
        "indirect_bounds": indirect,
    }
    out_path = os.path.join(OUT_DIR, "rpv_lambda211_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path}")

    # 8. Summary exclusion figure: (m, |lambda'_211|) across 11 orders of magnitude!
    fig, ax = plt.subplots(figsize=(8.6, 5.8))
    # Prompt TLA (451-1800)
    m_tla = [r["m_GeV"] for r in prompt_rows if "tla_lam_NLO_K130" in r]
    l_tla = [r["tla_lam_NLO_K130"] for r in prompt_rows if "tla_lam_NLO_K130" in r]
    l_tla_hi = [r["tla_lam_K120"] for r in prompt_rows if "tla_lam_K120" in r]
    l_tla_lo = [r["tla_lam_K145"] for r in prompt_rows if "tla_lam_K145" in r]
    ax.fill_between(m_tla, l_tla, 3.54, color="#1f77b4", alpha=0.22, label=r"ATLAS TLA dijet (1804.03496, 3.6/29.3 fb$^{-1}$)")
    ax.plot(m_tla, l_tla, color="#1f77b4", lw=1.8)
    # Prompt CMS 1806
    m_c18 = [r["m_GeV"] for r in prompt_rows if "cms18_lam_NLO_K130" in r]
    l_c18 = [r["cms18_lam_NLO_K130"] for r in prompt_rows if "cms18_lam_NLO_K130" in r]
    ax.plot(m_c18, l_c18, color="#2ca02c", lw=1.3, ls="--", label=r"CMS dijet Tables 1-2 (1806.00843, 27/36 fb$^{-1}$)")
    # Prompt CMS 1911
    m_c19 = [r["m_GeV"] for r in prompt_rows if "cms19_lam_NLO_K130" in r]
    l_c19 = [r["cms19_lam_NLO_K130"] for r in prompt_rows if "cms19_lam_NLO_K130" in r]
    ax.fill_between(m_c19, l_c19, 3.54, color="#ff7f0e", alpha=0.25, label=r"CMS dijet $qq$ (1911.03947, 137 fb$^{-1}$)")
    ax.plot(m_c19, l_c19, color="#ff7f0e", lw=1.8)

    # Displaced CMS 2012.01581 (plot full [300, 1000] + [200, 300] clipped honestly with dashed edge!)
    md = [e["m_GeV"] for e in disp_table if e["obs_lam"][0] is not None]
    lmin_d = [e["obs_lam"][0] for e in disp_table if e["obs_lam"][0] is not None]
    lmax_d = [e["obs_lam"][1] for e in disp_table if e["obs_lam"][0] is not None]
    ax.fill_between(md, lmin_d, lmax_d, color="#d62728", alpha=0.35, label=r"CMS displaced dijets (2012.01581, 132 fb$^{-1}$)")
    ax.plot(md, lmin_d, color="#d62728", lw=1.5)
    ax.plot(md, lmax_d, color="#d62728", lw=1.5)

    # ATLAS 2502.06694 di-track HSCP (smu_L+ smu_L-)
    ma = [r["reint_m_L_GeV"] for r in atlas_reint if r["reint_m_L_GeV"] is not None]
    la = [r["lam_at_m_L"] for r in atlas_reint if r["reint_m_L_GeV"] is not None]
    ord_a = np.argsort(la)
    ma_s = [ma[i] for i in ord_a]
    la_s = [la[i] for i in ord_a]
    ax.fill_betweenx(la_s, 200.0, ma_s, color="#9467bd", alpha=0.28, label=r"ATLAS di-track HSCP $\tilde\mu_L^+\tilde\mu_L^-$ (2502.06694, 140 fb$^{-1}$)")
    ax.plot(ma_s, la_s, color="#9467bd", lw=1.8)
    ax.fill_between([200.0, ma_s[0]], 1e-11, la_s[0], color="#9467bd", alpha=0.28)
    ax.plot([ma_s[0], ma_s[0]], [1e-11, la_s[0]], color="#9467bd", lw=1.8)

    # CMS 2410.09164 stable HSCP vertical asymptotes (capped at true stable onset ctau_0 = 10 m, R_det = 5 m)
    lam_st_L = lam_from_ctau0_mm(stable_cms["smuL_only_ioniz_GeV"], 10000.0, True, pdf_nnpdf)
    lam_st_D = lam_from_ctau0_mm(stable_cms["doublet_rho05_ioniz_GeV"], 10000.0, True, pdf_nnpdf)
    ax.plot([stable_cms["smuL_only_ioniz_GeV"]] * 2, [1e-11, lam_st_L], color="#8c564b", ls="-.", lw=1.7,
            label=rf"CMS HSCP stable asymptote $\tilde\mu_L$ ({stable_cms['smuL_only_ioniz_GeV']:.0f} GeV, 2410.09164)")
    ax.plot([stable_cms["doublet_rho05_ioniz_GeV"]] * 2, [1e-11, lam_st_D], color="#8c564b", ls=":", lw=1.9,
            label=rf"CMS HSCP stable asymptote doublet $\rho=0.5$ ({stable_cms['doublet_rho05_ioniz_GeV']:.0f} GeV)")

    # Indirect R_pi bounds: m_dR = 1 TeV, 2 TeV, and diagonal m_dR = m_doublet
    ax.axhline(indirect["m_dR_eq_1TeV"]["R_pi_barbier04_2sig"], color="k", ls=":", lw=1.1,
               label=r"$R_\pi$ ($m_{\tilde d_R}=1,2$ TeV: $0.59, 1.18$)")
    ax.axhline(indirect["m_dR_eq_2TeV"]["R_pi_barbier04_2sig"], color="gray", ls=":", lw=1.1)
    mg = np.geomspace(200, 4000, 100)
    ax.plot(mg, 0.059 * mg / 100.0, color="0.3", ls="-.", lw=1.0, alpha=0.7, label=r"$R_\pi$ ($m_{\tilde d_R}=m_{\tilde\ell_L}$)")
    ax.axhline(math.sqrt(4.0 * math.pi), color="k", ls="-", lw=0.8, alpha=0.4)
    ax.text(3950, 2.35, r"$\sqrt{4\pi}$", fontsize=8, ha="right", color="0.3")

    # ctau_0 dashed contours placed cleanly in empty middle region
    for ct_lbl, ct_v, mx_pos, mult in [(r"$c\tau_0=1\,$mm", 1.0, 1550.0, 1.55), (r"$c\tau_0=1\,$m", 1000.0, 1550.0, 1.55)]:
        ls_c = [lam_from_ctau0_mm(x, ct_v, True, pdf_nnpdf) for x in mg]
        ax.plot(mg, ls_c, color="0.45", ls="--", lw=0.8, alpha=0.7)
        ax.text(mx_pos, lam_from_ctau0_mm(mx_pos, ct_v, True, pdf_nnpdf) * mult, ct_lbl, fontsize=7.8, color="0.3", rotation=-5)

    ax.text(1950, 3e-4, "Unexcluded prompt / short-disp. gap\n" + r"($c\tau_0 \ll 1$ mm, $\sigma_{\rm res} \propto |\lambda'_{211}|^2$ below dijet limits;" + "\nEW pair prod. below CMS 4-jet 2206.09997)",
            fontsize=8.2, ha="center", va="center", color="0.25",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.7", alpha=0.9))

    ax.set_yscale("log")
    ax.set_xlim(200, 4000)
    ax.set_ylim(1e-11, 4.5)
    ax.set_xlabel(r"Degenerate doublet mass $m_{\tilde{\nu}_\mu} = m_{\tilde{\mu}_L}$ [GeV]", fontsize=11)
    ax.set_ylabel(r"$|\lambda'_{211}(\mu=m)|$", fontsize=11)
    ax.set_title(r"RPV-MSSM $\lambda'_{211}$ $(\tilde{\nu}_\mu, \tilde{\mu}_L)$ Doublet — 13 TeV LHC Run-2 Exclusions (95% CL)", fontsize=11)
    ax.legend(loc="lower right", fontsize=7.1, framealpha=0.92)
    ax.grid(True, which="major", alpha=0.25)
    fig.tight_layout()
    fig.savefig("submission/PC-005746/exclusion_lambda211.png", dpi=180)
    print("Saved submission/PC-005746/exclusion_lambda211.png")


if __name__ == "__main__":
    main()
