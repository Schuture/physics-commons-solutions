"""Core CGC + NLO Sudakov + WW TMD + nuclear geometry module for PC-013799.

Implements:
- Running coupling (1-loop & 2-loop with IR freeze).
- Proton dipole models:
  1. CCNU PINN ciBK global fit (model_ciBK_best.pt, x0=0.03; arXiv:2609.03434, 2603.08008, 2607.27603).
  2. Analytic MV / MV^gamma dipole (arXiv:2308.00022, 2512.21466).
  3. Target-rapidity kinematically constrained 1D rcBK solver (kc-rcBK; cf. arXiv:1902.06637, 2308.00022).
- Gaussian-approximation coordinate-space WW gluon TMDs (G^0, h^0) in the normalization used below.
- Woods-Saxon Au (A=197) thickness profile T_A(b) and impact-parameter averaging.
- Ogata double-exponential Hankel transforms (J_0, J_2).
- Model with NLO coefficient functions for back-to-back dijets (arXiv:2308.00022) and
  dihadrons (arXiv:2405.19404), plus fiducial hadronic recoil c_fid(Delta eta) (arXiv:2609.02280).
- Sudakov resummation (dijet, fiducial recoil, dihadron) with b_* & NP prescriptions.
- Fixed-scale mapping (P_1T, P_2T, Delta phi) -> (q_T, phi) and away-side width extractors.
"""
from __future__ import annotations

import hashlib
import math
from functools import lru_cache
from pathlib import Path
from typing import Callable, Tuple

import numpy as np
import torch
from scipy.integrate import quad
from scipy.interpolate import CubicSpline, interp1d
from scipy.optimize import curve_fit
from scipy.special import jn_zeros, jv, roots_legendre, spence, yv

from nn_model import Net

# QCD & EW constants
NC = 3.0
CA = NC
CF = (NC * NC - 1.0) / (2.0 * NC)  # 4/3
GAMMA_E = 0.5772156649015329
C0 = 2.0 * math.exp(-GAMMA_E)  # 1.1229189671337703
ALPHA_EM = 1.0 / 137.035999
SUM_EF2_UDS = (2.0 / 3.0) ** 2 + (-1.0 / 3.0) ** 2 + (-1.0 / 3.0) ** 2  # 2/3
FM_TO_GEVINV = 5.067730716


def beta0_2308(nf: int) -> float:
    """One-loop beta coefficient beta_0 = (11 Nc - 2 nf) / 12 (arXiv:2308.00022 convention).

    Note: arXiv:2609.02280 defines beta_0^(2609) = beta_0_2308 / Nc.
    """
    return (11.0 * NC - 2.0 * nf) / 12.0


def alpha_s_1loop(mu, lam_qcd: float = 0.24, nf: int = 3, alpha_max_over_pi: float | None = 0.24):
    """1-loop running alpha_s(mu) with optional IR freezing at alpha_max_over_pi * pi."""
    b0 = beta0_2308(nf)
    mu_arr = np.asarray(mu, dtype=np.float64)
    val = np.where(
        mu_arr > lam_qcd * 1.01,
        math.pi / (b0 * np.log(np.maximum(mu_arr * mu_arr / (lam_qcd * lam_qcd), 1.0001))),
        (alpha_max_over_pi * math.pi) if alpha_max_over_pi is not None else 10.0,
    )
    if alpha_max_over_pi is not None:
        val = np.minimum(val, alpha_max_over_pi * math.pi)
    return val


def alpha_s_2loop(mu, lam_qcd: float = 0.213, nf: int = 5, alpha_max_over_pi: float | None = 0.24):
    """2-loop running alpha_s(mu) with smooth IR freezing."""
    b0 = 11.0 - 2.0 * nf / 3.0
    b1 = 102.0 - 38.0 * nf / 3.0
    mu_arr = np.asarray(mu, dtype=np.float64)
    amax = (alpha_max_over_pi * math.pi) if alpha_max_over_pi is not None else 10.0
    ratio = np.maximum(mu_arr * mu_arr / (lam_qcd * lam_qcd), 1.5)
    L = np.log(ratio)
    val = (4.0 * math.pi / (b0 * L)) * (1.0 - (b1 / (b0 * b0)) * np.log(L) / L)
    val = np.where(mu_arr <= lam_qcd * 1.8, amax, val)
    val = np.clip(val, 0.01, amax)
    return val


def alpha_s_eval(mu, mode: str = "1loop_nf3", alpha_max_over_pi: float = 0.24):
    if mode == "1loop_nf3":
        return alpha_s_1loop(mu, lam_qcd=0.24, nf=3, alpha_max_over_pi=alpha_max_over_pi)
    if mode == "1loop_nf4":
        return alpha_s_1loop(mu, lam_qcd=0.20, nf=4, alpha_max_over_pi=alpha_max_over_pi)
    if mode == "2loop_nf5":
        return alpha_s_2loop(mu, lam_qcd=0.213, nf=5, alpha_max_over_pi=alpha_max_over_pi)
    raise ValueError(f"Unknown alpha_s mode: {mode}")


# ---------------------------------------------------------------------------
# Dipole models
# ---------------------------------------------------------------------------
class CiBKDipole:
    """CCNU PINN ciBK proton dipole (float64 autograd derivatives of Gamma=-ln(1-N))."""

    def __init__(self, ckpt_path: str | Path | None = None, x0: float = 0.03):
        if ckpt_path is None:
            ckpt_path = Path(__file__).resolve().parent / "model_ciBK_best.pt"
            digest = hashlib.sha256(ckpt_path.read_bytes()).hexdigest()
            if digest != "b634d93b1bc2f971bf00cd60bde4d1e20ea75d37b5ef3dc34bbcfcef7f2569e5":
                raise ValueError("Unexpected model_ciBK_best.pt checksum. See README.md for the pinned checkpoint.")
        self.x0 = x0
        sd = torch.load(str(ckpt_path), map_location="cpu", weights_only=True)
        self.net = Net(2, 2)
        self.net.load_state_dict(sd["state_dict"])
        self.net.eval().double()
        self._cache: dict[tuple[float, int, float, float], tuple] = {}

    def eval_gamma_derivs(self, r_arr, x: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Return (N_F, Gamma, dGamma/dr, d2Gamma/dr2) in float64."""
        r_np = np.asarray(r_arr, dtype=np.float64)
        x_eff = min(max(float(x), 1e-7), self.x0)
        Y_val = math.log(self.x0 / x_eff)
        r_t = torch.tensor(r_np, dtype=torch.float64)
        u_t = (-torch.log(r_t)).detach().requires_grad_(True)
        y_t = torch.full_like(u_t, Y_val)
        inp = torch.stack([u_t, y_t], dim=-1)
        out = self.net(inp)[0].squeeze(-1)
        N_clamped = torch.clamp(out, min=1e-15, max=1.0 - 1e-15)
        Gamma = -torch.log1p(-N_clamped)
        g1 = torch.autograd.grad(Gamma.sum(), u_t, create_graph=True)[0]
        g2 = torch.autograd.grad(g1.sum(), u_t, create_graph=False)[0]
        with torch.no_grad():
            N_np = out.numpy().copy()
            G_np = Gamma.numpy().copy()
            g1_np = g1.numpy().copy()
            g2_np = g2.numpy().copy()
        dG_dr = -g1_np / r_np
        d2G_dr2 = (g2_np + g1_np) / (r_np * r_np)
        return N_np, G_np, dG_dr, d2G_dr2

    def Qs2(self, x: float) -> float:
        r_scan = np.logspace(-2.5, 1.8, 1200)
        N_np, _, _, _ = self.eval_gamma_derivs(r_scan, x)
        target = 1.0 - math.exp(-0.5)
        idx = int(np.argmin(np.abs(N_np - target)))
        return 2.0 / (float(r_scan[idx]) ** 2)

    def build_ww_interpolator(
        self,
        x: float,
        c_nuc: float = 1.0,
        use_large_nc: bool = False,
        b_profiles: tuple[np.ndarray, np.ndarray] | None = None,
        r_min: float = 1e-4,
        r_max: float = 80.0,
        n_r: int = 500,
    ) -> Callable[[np.ndarray], Tuple[np.ndarray, np.ndarray]]:
        """Build fast log-r spline evaluator returning (alpha_s G^0(r), alpha_s h^0(r)).

        If b_profiles = (c_vals, weights) is given, performs exact impact-parameter
        averaging over nuclear thickness ratios c_vals with normalized weights.
        """
        r_grid = np.geomspace(r_min, r_max, n_r)
        key = (round(float(x), 10), n_r, r_min, r_max)
        if key not in self._cache:
            self._cache[key] = self.eval_gamma_derivs(r_grid, x)
        _, G_p, dG_p, d2G_p = self._cache[key]
        lap_p = d2G_p + dG_p / r_grid
        tr_p = d2G_p - dG_p / r_grid
        ratio = 2.0 if use_large_nc else (NC / CF)
        if b_profiles is None:
            G_A = c_nuc * G_p
            xx = ratio * G_A
            fac = np.where(xx > 1e-8, -np.expm1(-xx) / np.maximum(G_A, 1e-30), ratio * (1.0 - 0.5 * xx + xx * xx / 6.0))
            G0_vals = 2.0 * CF * fac * (c_nuc * lap_p)
            h0_vals = 2.0 * CF * fac * (c_nuc * tr_p)
        else:
            c_vals, weights = b_profiles
            c_vals = np.asarray(c_vals, dtype=np.float64)
            weights = np.asarray(weights, dtype=np.float64)
            weights = weights / np.sum(weights)
            G0_vals = np.zeros_like(r_grid)
            h0_vals = np.zeros_like(r_grid)
            for cv, wv in zip(c_vals, weights):
                if cv <= 0.0:
                    continue
                G_b = cv * G_p
                xx = ratio * G_b
                fac = np.where(xx > 1e-8, -np.expm1(-xx) / np.maximum(G_b, 1e-30), ratio * (1.0 - 0.5 * xx + xx * xx / 6.0))
                G0_vals += wv * 2.0 * CF * fac * (cv * lap_p)
                h0_vals += wv * 2.0 * CF * fac * (cv * tr_p)
        # Apply large-x continuation if x > 0.025 (matches 2609.03434 / 2512.21466)
        x_scale = 1.0
        if x > 0.025:
            x_scale = ((1.0 - min(x, 0.99)) / (1.0 - 0.025)) ** 4
        lr = np.log(r_grid)
        cs_G = CubicSpline(lr, G0_vals * x_scale)
        cs_h = CubicSpline(lr, h0_vals * x_scale)
        lr_lo, lr_hi = float(lr[0]), float(lr[-1])

        def eval_fn(rs):
            rs_arr = np.asarray(rs, dtype=np.float64)
            lrs = np.log(np.maximum(rs_arr, 1e-12))
            in_range = (lrs >= lr_lo) & (lrs <= lr_hi)
            lrc = np.clip(lrs, lr_lo, lr_hi)
            g_out = np.where(in_range, cs_G(lrc), np.where(lrs < lr_lo, G0_vals[0] * x_scale, 0.0))
            h_out = np.where(in_range, cs_h(lrc), np.where(lrs < lr_lo, h0_vals[0] * x_scale, 0.0))
            return g_out, h_out

        eval_fn.support_max = r_max
        return eval_fn


def mv_gamma_derivs(r_arr, Qs02: float, lam: float = 0.24, gamma: float = 1.0):
    """Exact analytic MV^gamma dipole: Gamma = (r^2 Qs02)^gamma / 4 * ln(1/(r lam) + e)."""
    r = np.asarray(r_arr, dtype=np.float64)
    z = 1.0 / (r * lam) + math.e
    L = np.log(z)
    a = 1.0 / (r * lam)
    Lp = a / z
    Lpp = a * math.e / (z * z)
    A = 0.25 * (r * r * Qs02) ** gamma
    Ap = -2.0 * gamma * A
    App = (4.0 * gamma * gamma) * A
    Gamma = A * L
    g1 = Ap * L + A * Lp
    g2 = App * L + 2.0 * Ap * Lp + A * Lpp
    N = -np.expm1(-Gamma)
    dG_dr = -g1 / r
    d2G_dr2 = (g2 + g1) / (r * r)
    return N, Gamma, dG_dr, d2G_dr2


def ww_from_mv_fn(Qs02: float, lam: float = 0.24, gamma: float = 1.0, use_large_nc: bool = False):
    """Exact analytic MV^gamma WW gluon TMD evaluator (alpha_s G^0(r), alpha_s h^0(r))."""
    ratio = 2.0 if use_large_nc else (NC / CF)

    def eval_fn(rs):
        rs_arr = np.asarray(rs, dtype=np.float64)
        _, G, dG, d2G = mv_gamma_derivs(rs_arr, Qs02, lam=lam, gamma=gamma)
        lap = d2G + dG / rs_arr
        tr = d2G - dG / rs_arr
        xx = ratio * G
        fac = np.where(xx > 1e-8, -np.expm1(-xx) / np.maximum(G, 1e-30), ratio * (1.0 - 0.5 * xx + xx * xx / 6.0))
        return 2.0 * CF * fac * lap, 2.0 * CF * fac * tr

    return eval_fn


def solve_kc_rcbk(
    r_grid: np.ndarray,
    Y_max: float,
    Qs02: float,
    lam: float = 0.24,
    gamma: float = 1.0,
    dY: float = 0.05,
    n_th: int = 16,
    alpha_max_over_pi: float = 0.24,
    nf: int = 3,
    lam_qcd: float = 0.24,
    C_rc: float = 1.0,
) -> np.ndarray:
    """Solve target-rapidity kinematically constrained 1D rcBK (minimal dipole coupling).

    Ref: Ducloue et al. arXiv:1902.06637, Caucal et al. arXiv:2308.00022.
    """
    n_r = len(r_grid)
    log_r = np.log(r_grid)
    w_lr = np.zeros(n_r)
    w_lr[0] = 0.5 * (log_r[1] - log_r[0])
    w_lr[-1] = 0.5 * (log_r[-1] - log_r[-2])
    w_lr[1:-1] = 0.5 * (log_r[2:] - log_r[:-2])

    xg, wg = roots_legendre(n_th)
    th = 0.5 * math.pi * (xg + 1.0)
    w_th = 0.5 * math.pi * wg
    cos_th = np.cos(th)

    r0 = r_grid[:, None, None]
    r1 = r_grid[None, :, None]
    r2 = np.sqrt(np.maximum(r0 * r0 + r1 * r1 - 2.0 * r0 * r1 * cos_th[None, None, :], 1e-24))
    r_min = np.minimum(np.minimum(r0, r1), r2)
    r_pair_min = np.minimum(r1, r2)
    mu_min = 2.0 * C_rc / np.maximum(r_min, 1e-10)
    as_min = alpha_s_1loop(mu_min, lam_qcd=lam_qcd, nf=nf, alpha_max_over_pi=alpha_max_over_pi)
    ker = (NC / (math.pi * math.pi)) * as_min * (r0 * r0 / np.maximum(r2 * r2, 1e-16))
    ker *= w_lr[None, :, None] * w_th[None, None, :]

    delay = np.maximum(0.0, np.log((r0 * r0) / np.maximum(r_pair_min * r_pair_min, 1e-24)))
    log_r2 = np.log(r2)
    lr_min, lr_max = float(log_r[0]), float(log_r[-1])
    dlr = (lr_max - lr_min) / (n_r - 1)
    pos = np.clip((log_r2 - lr_min) / dlr, 0.0, n_r - 1.000001)
    idx_lo = pos.astype(np.int32)
    frac = pos - idx_lo

    _, G0, _, _ = mv_gamma_derivs(r_grid, Qs02, lam=lam, gamma=gamma)
    N0_init = -np.expm1(-G0)
    if Y_max <= 1e-12:
        return N0_init
    n_steps = max(1, int(round(Y_max / dY)))
    dt = Y_max / n_steps
    hist = np.zeros((n_steps + 1, n_r), dtype=np.float64)
    hist[0] = N0_init.copy()

    ir1 = np.broadcast_to(np.arange(n_r)[None, :, None], delay.shape)
    for step in range(n_steps):
        eta_now = step * dt
        eta_src = eta_now - delay
        valid = eta_src >= 0.0
        idx_t = np.clip(np.round(eta_src / dt).astype(np.int32), 0, step)
        N1 = hist[idx_t, ir1]
        N2_interp = hist[idx_t, idx_lo] * (1.0 - frac) + hist[idx_t, idx_lo + 1] * frac
        N2 = np.where(
            log_r2 >= lr_max,
            1.0,
            np.where(log_r2 <= lr_min, hist[idx_t, 0] * np.exp(2.0 * (log_r2 - lr_min)), N2_interp),
        )
        N0_cur = hist[step][:, None, None]
        rhs = np.sum(np.where(valid, ker * (N1 + N2 - N0_cur - N1 * N2), 0.0), axis=(1, 2))
        hist[step + 1] = np.clip(hist[step] + dt * rhs, 0.0, 1.0)
    return hist[-1]


def ww_interpolator_from_N(r_grid: np.ndarray, N_grid: np.ndarray, use_large_nc: bool = False):
    """Build smooth (alpha_s G^0(r), alpha_s h^0(r)) interpolator from discrete N(r)."""
    u = -np.log(r_grid)[::-1]
    G = -np.log(np.clip(1.0 - N_grid, 1e-15, 1.0))[::-1]
    G = np.maximum(G, 1e-30)
    cs = CubicSpline(u, np.log(G))
    u_min, u_max = float(u[0]), float(u[-1])
    ratio = 2.0 if use_large_nc else (NC / CF)

    def eval_fn(rs):
        rs_arr = np.asarray(rs, dtype=np.float64)
        u_q = -np.log(np.maximum(rs_arr, 1e-12))
        u_c = np.clip(u_q, u_min, u_max)
        lnG = cs(u_c)
        d1 = cs(u_c, 1)
        d2 = cs(u_c, 2)
        hi = u_q > u_max
        lo = u_q < u_min
        if np.any(hi):
            lnG = np.where(hi, cs(u_max) - 2.0 * (u_q - u_max), lnG)
            d1 = np.where(hi, -2.0, d1)
            d2 = np.where(hi, 0.0, d2)
        G_q = np.exp(np.clip(lnG, -60.0, 50.0))
        g1 = G_q * d1
        g2 = G_q * (d2 + d1 * d1)
        dG_dr = -g1 / np.maximum(rs_arr, 1e-12)
        d2G_dr2 = (g2 + g1) / np.maximum(rs_arr * rs_arr, 1e-24)
        lap = d2G_dr2 + dG_dr / np.maximum(rs_arr, 1e-12)
        tr = d2G_dr2 - dG_dr / np.maximum(rs_arr, 1e-12)
        xx = ratio * G_q
        fac = np.where(xx > 1e-8, -np.expm1(-xx) / np.maximum(G_q, 1e-30), ratio * (1.0 - 0.5 * xx + xx * xx / 6.0))
        g_out = np.where(lo, 0.0, 2.0 * CF * fac * lap)
        h_out = np.where(lo, 0.0, 2.0 * CF * fac * tr)
        return g_out, h_out

    eval_fn.support_max = float(r_grid[-1])
    return eval_fn


def qs2_from_N(r_grid: np.ndarray, N_grid: np.ndarray) -> float:
    """Invert N(r_s) = 1 - exp(-1/2) by linear interpolation in log(r) and return Q_s^2 = 2/r_s^2."""
    target = 1.0 - math.exp(-0.5)
    r_arr = np.asarray(r_grid, dtype=np.float64)
    n_arr = np.asarray(N_grid, dtype=np.float64)
    order = np.argsort(r_arr)
    r_s, n_s = r_arr[order], n_arr[order]
    cross = np.where(n_s >= target)[0]
    if len(cross) == 0:
        r_val = float(r_s[-1])
    elif cross[0] == 0:
        r_val = float(r_s[0])
    else:
        i = int(cross[0])
        n0, n1 = float(n_s[i - 1]), float(n_s[i])
        lr0, lr1 = math.log(float(r_s[i - 1])), math.log(float(r_s[i]))
        t = (target - n0) / (n1 - n0) if abs(n1 - n0) > 1e-30 else 0.0
        r_val = math.exp(lr0 + t * (lr1 - lr0))
    return 2.0 / (r_val * r_val)


# ---------------------------------------------------------------------------
# Woods-Saxon nuclear geometry (Au, A=197)
# ---------------------------------------------------------------------------
def woods_saxon_au_profiles(
    A: float = 197.0,
    R_A: float = 6.38,
    a_ws: float = 0.535,
    b_max_cut: float = 12.0,
    b_min_cut: float = 0.0,
    n_b: int = 36,
    tp_eff: float | None = None,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Return (c_vals, weights, info) for Au impact-parameter average S_A(r; b) = S_p(r)^c(b).

    Weights are proportional to 2 pi b db * (A T_A(b)) (hard-scattering / DIS minimum-bias
    probability weight, matching binary/parton density weighting).
    If tp_eff is None, sets tp_eff so that <A T_A>_MB / tp_eff = 2.67 (matching arXiv:2512.21466).
    """
    r_vals = np.linspace(0.0, 20.0, 2000)
    rho_raw = 1.0 / (1.0 + np.exp((r_vals - R_A) / a_ws))
    rho0 = 1.0 / (4.0 * math.pi * np.trapezoid(r_vals * r_vals * rho_raw, r_vals))
    b_dense = np.linspace(0.0, 12.0, 481)
    z_vals = np.linspace(-20.0, 20.0, 800)
    T_dense = np.zeros_like(b_dense)
    for i, b in enumerate(b_dense):
        rad = np.sqrt(b * b + z_vals * z_vals)
        T_dense[i] = np.trapezoid(rho0 / (1.0 + np.exp((rad - R_A) / a_ws)), z_vals)
    norm_TA = 2.0 * math.pi * np.trapezoid(b_dense * T_dense, b_dense)
    mean_ATA_mb = 2.0 * math.pi * np.trapezoid(b_dense * (A * T_dense) ** 2, b_dense) / (A * norm_TA)
    if tp_eff is None:
        # Match minimum-bias <A T_A> / T_p = 2.67 (nominal model inspired by arXiv:2512.21466)
        tp_eff = mean_ATA_mb / 2.67

    b_edges = np.linspace(b_min_cut, b_max_cut, n_b + 1)
    b_mid = 0.5 * (b_edges[:-1] + b_edges[1:])
    db = b_edges[1:] - b_edges[:-1]
    T_mid = np.interp(b_mid, b_dense, T_dense)
    c_vals = (A * T_mid) / tp_eff
    weights = 2.0 * math.pi * b_mid * db * (A * T_mid)
    weights = weights / np.sum(weights)
    mean_c = float(np.sum(weights * c_vals))
    info = {
        "A": A,
        "R_A_fm": R_A,
        "a_ws_fm": a_ws,
        "int_TA": float(norm_TA),
        "A_rho0_fm3": float(A * rho0),
        "A_TA_0_fm2": float(A * T_dense[0]),
        "mean_ATA_MB_fm2": float(mean_ATA_mb),
        "tp_eff_fm2": float(tp_eff),
        "mean_c_selected": mean_c,
        "b_window_fm": [float(b_min_cut), float(b_max_cut)],
    }
    return c_vals, weights, info


# ---------------------------------------------------------------------------
# Ogata DE Hankel transform (J_0 and J_2)
# ---------------------------------------------------------------------------
def precompute_ogata(nu: int, N: int = 400, h: float = 0.02) -> tuple[np.ndarray, np.ndarray]:
    zeros = jn_zeros(nu, N).astype(np.float64)
    xi = zeros / math.pi
    w = yv(nu, zeros) / jv(nu + 1.0, zeros)
    t = h * xi
    sh = np.sinh(np.clip(t, -20.0, 20.0))
    ch = np.cosh(np.clip(t, -20.0, 20.0))
    a = 0.5 * math.pi * sh
    tanh_a = np.tanh(np.clip(a, -50.0, 50.0))
    sech2_a = 1.0 - tanh_a * tanh_a
    knots = (math.pi / h) * t * tanh_a
    psip = 0.5 * math.pi * t * sech2_a * ch + tanh_a
    # weights for int_0^inf x J_nu(x) f(x) dx = sum weights * f(knots)
    weights = math.pi * w * jv(nu, knots) * psip * knots
    return knots, weights


def ogata_hankel(func_r: Callable[[np.ndarray], np.ndarray], q_arr, knots: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Compute int_0^inf (r dr / (2 pi)) J_nu(q r) func_r(r)."""
    q_arr = np.asarray(q_arr, dtype=np.float64)
    out = np.zeros_like(q_arr)
    for i, q in enumerate(q_arr):
        if q <= 0.0:
            out[i] = 0.0
            continue
        vals = func_r(knots / q)
        out[i] = float(np.dot(weights, vals)) / (2.0 * math.pi * q * q)
    return out


# ---------------------------------------------------------------------------
# Model with NLO coefficient functions (2308.00022, 2405.19404) & fiducial c_fid (2609.02280)
# ---------------------------------------------------------------------------
def li2(x: float) -> float:
    return float(spence(1.0 - x))


def I_kc_2308(X: float) -> float:
    if X <= 0.0:
        return 0.0
    if X >= 2.0:
        return 4.0 * math.log(X) ** 2 + 2.0 * li2(1.0 / (X * X))
    if abs(X - 1.0) < 1e-10:
        return 2.0 * math.pi * math.pi / 27.0

    def ig(u):
        if u <= 1.0 + 1e-12:
            return 16.0 / (u * (u + 1.0)) * (math.sqrt(3.0) / 2.0) * math.log(u * X)
        arg = ((u - 1.0) / (u + 1.0)) * math.sqrt((2.0 * u + 1.0) / (2.0 * u - 1.0))
        return 16.0 / (u * (u * u - 1.0)) * math.atan(arg) * math.log(u * X)

    if 1.0 / X < 1.0:
        return quad(ig, 1.0 / X, 1.0, limit=200)[0] + quad(ig, 1.0, np.inf, limit=200)[0]
    return quad(ig, 1.0 / X, np.inf, limit=200)[0]


def _sym_L1(z1, z2, chi):
    chi2 = chi * chi
    d = z2 - z1 * chi2
    if abs(d) < 1e-4:
        return 0.5 * (_sym_L1(z1, z2, chi + 3e-4) + _sym_L1(z1, z2, chi - 3e-4))
    return (li2(d / (z2 * (1.0 + chi2))) - 0.25 / d
            + (1.0 + chi2) * (z2 * (2.0 * z2 - z1) + z1 * (2.0 * z1 - z2) * chi2) / (4.0 * d * d)
            * math.log(z2 * (1.0 + chi2) / chi2))


def _sym_L2(z1, z2, chi):
    chi2 = chi * chi
    d = z2 - z1 * chi2
    if abs(d) < 1e-4:
        return 0.5 * (_sym_L2(z1, z2, chi + 3e-4) + _sym_L2(z1, z2, chi - 3e-4))
    return (0.25 / d
            + (1.0 + chi2) * z1 * (z2 - (1.0 + z1) * chi2) / (4.0 * d * d)
            * math.log(z2 * (1.0 + chi2) / chi2)
            + 0.5 * li2(d) - 0.5 * li2(d / z2))


def f1_f2_dijet_L(chi: float, z1: float, R: float, xc_over_xf: float = 1.0 / (math.e * C0 * C0)):
    z2 = 1.0 - z1
    chi2 = chi * chi
    rk = math.log(xc_over_xf) ** 2 + 2.0 * math.log(xc_over_xf) - I_kc_2308(math.sqrt(xc_over_xf))
    f1 = (9.0 - 1.5 * math.pi ** 2 - 1.5 * math.log(z1 * z2 * R * R / chi2)
          - math.log(z1) * math.log(z2) - math.log(1.0 + chi2) * math.log((1.0 + chi2) / (z1 * z2))
          + _sym_L1(z1, z2, chi) + _sym_L1(z2, z1, chi) + rk)
    f2 = (-8.0 + (19.0 / 12.0) * math.pi ** 2 + 1.5 * math.log(z1 * z2 * R * R)
          - 0.75 * math.log(z1 / z2) ** 2 - math.log(chi)
          + _sym_L2(z1, z2, chi) + _sym_L2(z2, z1, chi))
    return f1, f2


def _sym_TA1(z1, z2, chi):
    chi2 = chi * chi
    d = z2 - z1 * chi2
    if abs(d) < 1e-4:
        return 0.5 * (_sym_TA1(z1, z2, chi + 3e-4) + _sym_TA1(z1, z2, chi - 3e-4))
    zsq = z1 * z1 + z2 * z2
    return (z1 * z1 * chi2 / (2.0 * d * zsq) + li2(d / (z2 * (1.0 + chi2)))
            - z1 * z2 * (4.0 * chi2 - 3.0 * z1 * z2 * (1.0 + chi2) ** 2) / (2.0 * zsq * d * d)
            * math.log(z2 * (1.0 + chi2) / chi2))


def _sym_TA2(z1, z2, chi):
    chi2 = chi * chi
    d = z2 - z1 * chi2
    if abs(d) < 1e-4:
        return 0.5 * (_sym_TA2(z1, z2, chi + 3e-4) + _sym_TA2(z1, z2, chi - 3e-4))
    zsq = z1 * z1 + z2 * z2
    return ((2.0 * z2 + z1 * z1 * (1.0 + chi2)) / ((1.0 + chi2) * zsq) * (li2(d) - li2(d / z2))
            + z1 * z2 * (-z2 * (2.0 + z1) + 2.0 * (1.0 + z1 * z1) * chi2 - z1 * z2 * chi2 * chi2)
            / (2.0 * d * d * zsq) * math.log(z2 * (1.0 + chi2) / chi2))


def _sym_TB1(z1, z2, chi):
    chi2 = chi * chi
    d = z2 - z1 * chi2
    if abs(d) < 1e-4:
        return 0.5 * (_sym_TB1(z1, z2, chi + 3e-4) + _sym_TB1(z1, z2, chi - 3e-4))
    zsq = z1 * z1 + z2 * z2
    return (li2(d / (z2 * (1.0 + chi2)))
            - z1 * z2 * (1.0 + chi2) * (z2 * (2.0 * z2 - z1) + z1 * (2.0 * z1 - z2) * chi2)
            / (2.0 * d * d * zsq) * math.log(z2 * (1.0 + chi2) / chi2))


def _sym_TB2(z1, z2, chi):
    chi2 = chi * chi
    d = z2 - z1 * chi2
    if abs(d) < 1e-4:
        return 0.5 * (_sym_TB2(z1, z2, chi + 3e-4) + _sym_TB2(z1, z2, chi - 3e-4))
    zsq = z1 * z1 + z2 * z2
    return ((1.0 - z1 * z2) / zsq * (li2(d) - li2(d / z2))
            - z1 * z1 * z2 * (1.0 + chi2) * (z2 - (1.0 + z1) * chi2)
            / (2.0 * d * d * zsq) * math.log(z2 * (1.0 + chi2) / chi2))


def f1_f2_dijet_T(chi: float, z1: float, R: float, xc_over_xf: float = 1.0 / (math.e * C0 * C0), return_components: bool = False):
    z2 = 1.0 - z1
    chi2 = chi * chi
    chi4 = chi2 * chi2
    zsq = z1 * z1 + z2 * z2
    if abs(z2 - z1 * chi2) < 1e-4 or abs(z1 - z2 * chi2) < 1e-4 or chi < 1e-3:
        if chi >= 1e-3:
            return tuple(0.5 * (a + b) for a, b in zip(f1_f2_dijet_T(chi + 3e-4, z1, R, xc_over_xf, return_components),
                                                       f1_f2_dijet_T(chi - 3e-4, z1, R, xc_over_xf, return_components)))
        chi = 1e-3
        chi2 = chi * chi
        chi4 = chi2 * chi2
    rk = math.log(xc_over_xf) ** 2 + 2.0 * math.log(xc_over_xf) - I_kc_2308(math.sqrt(xc_over_xf))
    fA1 = (9.5 - 1.5 * math.pi ** 2 - 1.5 * math.log(z1 * z2 * R * R / chi2) + z1 * z2 / zsq
           - math.log(1.0 + chi2) * math.log((1.0 + chi2) / (z1 * z2)) - math.log(z1) * math.log(z2)
           + _sym_TA1(z1, z2, chi) + _sym_TA1(z2, z1, chi) + rk)
    d12 = (z1 - z2 * chi2) * (z2 - z1 * chi2)
    fA2 = (-7.0 + 1.5 * math.pi ** 2 + 1.5 * math.log(z1 * z2 * R * R)
           - 0.5 * (1.0 + (2.0 * z2 + z1 * z1 * (1.0 + chi2)) / ((1.0 + chi2) * zsq)) * math.log(z1 / z2) ** 2
           + (1.0 + z1 * z1 + z2 * z2 * chi2) / ((1.0 + chi2) * zsq) * (math.pi ** 2 / 6.0)
           + (1.0 - chi2) * (z1 - z2) / (2.0 * (1.0 + chi2) * zsq) * (math.log(z2 / z1) * math.log(z1 * z2) + 2.0 * li2(-z1 / z2))
           - z1 * z2 * (1.0 - chi2) / (2.0 * d12 * zsq)
           - 0.5 / (1.0 + chi2) * (1.0 + 3.0 * chi2 + 2.0 / zsq) * math.log(chi2)
           + _sym_TA2(z1, z2, chi) + _sym_TA2(z2, z1, chi))
    fB1 = (9.0 - 1.5 * math.pi ** 2 - 1.5 * math.log(z1 * z2 * R * R / chi2)
           + (1.0 - chi2) * (z1 * z2 - (z1 - z2) ** 2 * chi2 + z1 * z2 * chi4) / (4.0 * chi2 * d12 * zsq)
           - math.log(z1) * math.log(z2) - math.log(1.0 + chi2) * math.log((1.0 + chi2) / (z1 * z2))
           + _sym_TB1(z1, z2, chi) + _sym_TB1(z2, z1, chi) + rk)
    fB2 = (-7.5 + 1.5 * math.pi ** 2 + 1.5 * math.log(z1 * z2 * R * R)
           + (1.0 + chi2) * (z1 * z2 * (z2 - z1) ** 2 - (1.0 - 2.0 * z1 * z2) ** 2 * chi2 + z1 * z2 * chi4) / (4.0 * chi2 * d12 * zsq)
           - (1.0 + 0.5 / zsq) * math.log(chi2) + (1.0 - z1 * z2) / zsq * (math.pi ** 2 / 6.0)
           + (-2.0 + 3.0 * z1 * z2) / (2.0 * zsq) * math.log(z1 / z2) ** 2
           + _sym_TB2(z1, z2, chi) + _sym_TB2(z2, z1, chi))
    wA = (1.0 + chi2) ** 2 / (1.0 + chi4)
    wB = 2.0 * chi2 / (1.0 + chi4)
    if return_components:
        return wA * fA1 - wB * fB1, wA * fA2 - wB * fB2, fB1, fB2
    return wA * fA1 - wB * fB1, wA * fA2 - wB * fB2


def C_MS_dihadron_L(chi: float, z1: float, xc_over_xf: float = 1.0 / (math.e * C0 * C0)) -> float:
    """Exact MS-bar NLO coefficient function for longitudinal dihadron (arXiv:2405.19404 Eq. C_MS_L)."""
    f1, f2 = f1_f2_dijet_L(chi, z1, R=1.0, xc_over_xf=xc_over_xf)
    c_jet = 0.5 * NC * f1 + 0.5 / NC * f2
    return c_jet + CF * (-6.0 + 2.0 * math.pi ** 2 / 3.0)


def c_fid_2609(delta_eta: float) -> float:
    """Out-of-interval soft-radiation coefficient c_fid(Delta eta) at z=1/2 (arXiv:2609.02280 Eq. S12)."""
    e_m = math.exp(-delta_eta)
    return (1.0 / (2.0 * CF)) * (
        2.0 * (4.0 * CF - CA) * math.atanh(e_m)
        - CA * math.log(1.0 - math.exp(-2.0 * delta_eta))
        + CA * (2.0 * math.log(2.0) - delta_eta)
    )


# ---------------------------------------------------------------------------
# Sudakov factors (coordinate space r = |b|)
# ---------------------------------------------------------------------------
@lru_cache(maxsize=1024)
def build_sudakov_interp(
    P_T: float,
    chi: float,
    z1: float = 0.5,
    mode: str = "dijet",
    R_jet: float = 0.4,
    delta_eta: float = 3.0,
    c_scale: float = 1.0,
    alpha_mode: str = "1loop_nf3",
    alpha_max_over_pi: float = 0.24,
    b_max: float | None = 1.5,
    g_Lambda: float = 0.0,
    g2_np: float = 0.0,
    Q0_np2: float = 2.4,
    clamp_kernel: bool = False,
    r_cone_had: float = 0.0,
    zeta_pair: tuple[float, float] | None = None,
    pT_frag_sq: float = 0.0,
    c_np_2512: float = 0.0,
    g1_np_2609: float = 0.0,
    n_b: int = 220,
) -> Callable[[np.ndarray], np.ndarray]:
    """Build fast log-r interpolator for total Sudakov suppression S(r) in b-space.

    Modes:
    - "none": S(r) = 1 (LO baseline).
    - "dijet": arXiv:2308.00022 Eq. (14) (double log coeff Nc/2, s_L = -CF ln(z1 z2 R^2) + Nc ln(1+chi^2) - beta_0).
    - "fiducial": arXiv:2609.02280 Eq. (S11)-(S12) replacing -ln(z1 z2 R^2) by c_fid(Delta eta).
    - "dihadron": arXiv:2405.19404 Eqs. (CSS-TMD)+(Sudakov-WW) with double log coeff (Nc/2 + CF)
      and single log coeff Nc ln(1+chi^2) - CF ln(z1 z2) - (3/2) CF - beta_0.
      (Here beta_0 = (11 Nc - 2 nf)/12 follows 2308.00022, whereas 2405.19404, 2609.02280,
      and 2610.26004 consistently use the rescaled convention beta_0^{rescaled} = (11 Nc - 2 nf)/(12 Nc),
      so Nc * beta_0^{rescaled} = beta_0.)
    """
    if mode == "none":
        return lambda r: np.ones_like(np.asarray(r, dtype=np.float64))

    z2 = 1.0 - z1
    nf = 3 if alpha_mode == "1loop_nf3" else (4 if alpha_mode == "1loop_nf4" else 5)
    b0 = beta0_2308(nf)  # (11 Nc - 2 nf) / 12

    if mode == "dijet":
        A_coeff = NC  # multiplies (alpha_s / pi) * (1/2 ln(P_T^2/mu^2))
        B_coeff = -CF * math.log(z1 * z2 * R_jet * R_jet) + NC * math.log(1.0 + chi * chi) - b0
    elif mode == "fiducial":
        # Note: c_fid from 2609.02280 replaces c_0(R) ~ -ln(z1 z2 R^2)
        A_coeff = NC
        B_coeff = CF * c_fid_2609(delta_eta) + NC * math.log(1.0 + chi * chi) - b0
    elif mode == "dihadron":
        # Sum of WW Sudakov (2405.19404 Eq. Sudakov-WW) + 2 * quark TMD FF (Eq. CSS-TMD)
        # Double log: (alpha_s/pi) * [Nc/4 + CF/2] ln^2 = int dmu^2/mu^2 (alpha_s/pi) (Nc + 2 CF) * 1/2 ln(P_T^2/mu^2)
        # Single log: (alpha_s/pi) * [Nc ln(1+chi^2) - CF ln(z1 z2) - b0 - (3/2) CF] ln(P_T^2/mu^2)
        A_coeff = NC + 2.0 * CF
        B_coeff = NC * math.log(1.0 + chi * chi) - CF * math.log(z1 * z2) - 1.5 * CF - b0
    else:
        raise ValueError(f"Unknown Sudakov mode: {mode}")

    r_tab = np.geomspace(1e-4, 120.0, n_b)
    ln_P2 = math.log(P_T * P_T)
    S_pert = np.ones_like(r_tab)
    for i, rv in enumerate(r_tab):
        b_star = rv if b_max is None else (rv / math.sqrt(1.0 + (rv / b_max) ** 2))
        mu0 = C0 / b_star
        if mu0 >= P_T:
            S_pert[i] = 1.0
            continue

        def ig(ln_mu2):
            mu = math.exp(0.5 * ln_mu2)
            a_s = float(alpha_s_eval(c_scale * mu, mode=alpha_mode, alpha_max_over_pi=alpha_max_over_pi))
            ker = 0.5 * A_coeff * (ln_P2 - ln_mu2) + B_coeff
            if clamp_kernel and ker < 0.0:
                return 0.0
            return (a_s / math.pi) * ker

        # Split the log(mu^2) integral at the clamp boundary and at the
        # one-loop coupling freeze. A narrow positive interval next to the
        # first endpoint can otherwise be missed by adaptive quadrature.
        lower = math.log(mu0 * mu0)
        edges = [ln_P2 + 2.0 * B_coeff / A_coeff] if clamp_kernel else []
        if alpha_mode in ("1loop_nf3", "1loop_nf4") and alpha_max_over_pi:
            lam = 0.24 if alpha_mode == "1loop_nf3" else 0.20
            edges.append(2.0 * math.log(lam / c_scale) + 1.0 / (b0 * alpha_max_over_pi))
        edges = [x for x in edges if lower < x < ln_P2]
        val, _ = quad(ig, lower, ln_P2, points=edges or None, limit=80,
                      epsabs=1e-8, epsrel=1e-7)
        S_pert[i] = math.exp(-max(val, 0.0)) if clamp_kernel else math.exp(-val)

    # Non-perturbative factors in b-space
    np_exp = np.zeros_like(r_tab)
    if b_max is not None and g2_np > 0.0 and P_T * P_T > Q0_np2:
        b_star = r_tab / np.sqrt(1.0 + (r_tab / b_max) ** 2)
        np_exp += (CA / CF) * 0.5 * g2_np * math.log(P_T / math.sqrt(Q0_np2)) * np.log(r_tab / b_star)
    if mode == "dijet":
        # Jet hadronization/reconstruction NP term 2 g_Lambda b^2 + optional initial-state g1 (2609.02280 Eq. S13) + 1/R^2 cone sweep
        np_exp += (2.0 * g_Lambda + (CA / CF) * 0.5 * g1_np_2609) * r_tab * r_tab
        if r_cone_had > 0.0:
            # Soft particles swept out of cone R: delta pT ~ r_cone_had / R per jet (2 jets -> /4 * 2)
            np_exp += 0.5 * ((r_cone_had / max(R_jet, 0.1)) ** 2) * r_tab * r_tab
    elif mode == "fiducial":
        # Initial-state NP only (no final-state jet cones, matching 2609.02280 Eq. S6)
        np_exp += (CA / CF) * 0.106 * r_tab * r_tab * (1.0 if g_Lambda > 0 else 0.0)
    elif mode == "dihadron":
        if zeta_pair is not None and pT_frag_sq > 0.0:
            z_h1, z_h2 = zeta_pair
            np_exp += 0.25 * pT_frag_sq * (1.0 / (z_h1 * z_h1) + 1.0 / (z_h2 * z_h2)) * r_tab * r_tab
        if c_np_2512 > 0.0 and b_max is not None:
            # Optional 2512.21466 parameterization (g1=0.212, g2=0.84, Q0^2=2.4)
            b_star = r_tab / np.sqrt(1.0 + (r_tab / b_max) ** 2)
            cfac = (2.0 + CA / CF)
            lnQ = max(0.0, math.log(P_T / math.sqrt(Q0_np2)))
            np_exp += c_np_2512 * cfac * (0.5 * 0.212 * r_tab * r_tab + 0.5 * 0.84 * lnQ * np.log(r_tab / b_star))

    S_tot = S_pert * np.exp(-np.clip(np_exp, 0.0, 200.0))
    # Cap slightly above 1 only if unclamped negative kernel occurred? No, keep physical smoothness
    cs_logS = interp1d(np.log(r_tab), S_tot, kind="linear", bounds_error=False, fill_value=(float(S_tot[0]), 0.0))
    return lambda rs: cs_logS(np.log(np.maximum(np.asarray(rs, dtype=np.float64), 1e-12)))


# ---------------------------------------------------------------------------
# Cross section in q_perp & exact Delta phi mapping + width extractors
# ---------------------------------------------------------------------------
def compute_qt_spectrum(
    ww_fn: Callable[[np.ndarray], Tuple[np.ndarray, np.ndarray]],
    sud_fn: Callable[[np.ndarray], np.ndarray],
    q_grid: np.ndarray,
    knots0: np.ndarray,
    w0: np.ndarray,
    knots2: np.ndarray,
    w2: np.ndarray,
    sqrt_s: float,
    Q2: float,
    xB: float,
    P_T: float,
    z1: float = 0.5,
    R_jet: float = 0.4,
    mode: str = "dijet",
    alpha_mode: str = "1loop_nf3",
    c_scale: float = 1.0,
    xf_over_xg: float = 1.0,
    alpha_max_over_pi: float = 0.24,
    include_nlo_coeff: bool = True,
    include_h0: bool = True,
    radial_transform: Callable | None = None,
    clip_dN0: bool = True,
) -> dict:
    """Compute dN^(0)(q_T) and dN^(2)(q_T) per unit S_perp [GeV^-6].

    The default Hankel rule uses Ogata nodes. A supplied radial_transform(f, nu)
    evaluates int r dr J_nu(q r) f(r)/(2 pi) at the given q_grid instead.
    """
    z2 = 1.0 - z1
    s = sqrt_s * sqrt_s
    y = Q2 / (xB * s)
    Mqq2 = P_T * P_T / (z1 * z2)
    chi = math.sqrt(Q2 / Mqq2)
    Qbar2 = z1 * z2 * Q2
    mu_R = c_scale * P_T
    alpha_s_P = float(alpha_s_eval(mu_R, mode=alpha_mode, alpha_max_over_pi=alpha_max_over_pi))
    nf = 3 if alpha_mode == "1loop_nf3" else (4 if alpha_mode == "1loop_nf4" else 5)
    b0 = beta0_2308(nf)

    phi_L = ALPHA_EM / (math.pi * Q2 * xB) * (1.0 - y)
    phi_T = ALPHA_EM / (2.0 * math.pi * Q2 * xB) * (1.0 + (1.0 - y) ** 2)
    H0_L = ALPHA_EM * SUM_EF2_UDS * alpha_s_P * 8.0 * (z1 * z2) ** 3 * Q2 * P_T ** 2 / (P_T ** 2 + Qbar2) ** 4
    H0_T = ALPHA_EM * SUM_EF2_UDS * alpha_s_P * z1 * z2 * (z1 ** 2 + z2 ** 2) * (P_T ** 4 + Qbar2 ** 2) / (P_T ** 2 + Qbar2) ** 4

    xc_over_xf = 1.0 / (math.e * C0 * C0 * xf_over_xg)
    log_muR = (alpha_s_P / math.pi) * b0 * math.log(c_scale * c_scale)
    f1L = f2L = fB1T = fB2T = 0.0
    if include_nlo_coeff and mode in ("dijet", "fiducial"):
        R_eff = R_jet if mode == "dijet" else 0.8
        f1L, f2L = f1_f2_dijet_L(chi, z1, R_eff, xc_over_xf=xc_over_xf)
        f1T, f2T, fB1T, fB2T = f1_f2_dijet_T(chi, z1, R_eff, xc_over_xf=xc_over_xf, return_components=True)
        K_L = 1.0 + (alpha_s_P * NC / (2.0 * math.pi)) * f1L + (alpha_s_P / (2.0 * math.pi * NC)) * f2L + log_muR
        K_T = 1.0 + (alpha_s_P * NC / (2.0 * math.pi)) * f1T + (alpha_s_P / (2.0 * math.pi * NC)) * f2T + log_muR
    elif include_nlo_coeff and mode == "dihadron":
        cL = C_MS_dihadron_L(chi, z1, xc_over_xf=xc_over_xf)
        K_L = 1.0 + (alpha_s_P / math.pi) * cL + log_muR
        f1T, f2T = f1_f2_dijet_T(chi, z1, R=1.0, xc_over_xf=xc_over_xf)
        cT = 0.5 * NC * f1T + 0.5 / NC * f2T + CF * (-6.0 + 2.0 * math.pi ** 2 / 3.0)
        K_T = 1.0 + (alpha_s_P / math.pi) * cT + log_muR
    else:
        K_L = 1.0
        K_T = 1.0

    # Ensure perturbative K-factor stays positive at very low scales
    K_L = max(K_L, 0.05)
    K_T = max(K_T, 0.05)

    H_sum = (phi_L * H0_L * K_L + phi_T * H0_T * K_T) / alpha_s_P
    H_LO_sum = (phi_L * H0_L + phi_T * H0_T) / alpha_s_P
    h_LO_sum = (phi_L * H0_L + phi_T * H0_T * (-2.0 * chi ** 2 / (1.0 + chi ** 4))) / alpha_s_P

    # Evaluate both WW components together on the nonzero Ogata nodes.
    # This avoids many repeated spline calls in the slice scan. The direct
    # Bessel cross-check supplies a different quadrature via radial_transform.
    cache = {}
    def transform(index, nu):
        def integrand(r):
            return ww_fn(r)[index] * sud_fn(r)
        knots, weights = (knots0, w0) if nu == 0 else (knots2, w2)
        if radial_transform is not None:
            value = radial_transform(integrand, nu)
        elif hasattr(ww_fn, "support_max") and np.all(q_grid > 0):
            if nu not in cache:
                r = knots[None, :]/q_grid[:, None]
                keep = r <= ww_fn.support_max*(1.0+1e-14)
                rows, cols = np.nonzero(keep)
                r = r[keep]
                factors = weights[cols] * sud_fn(r)
                cache[nu] = tuple(np.bincount(rows, weights=factors*x, minlength=len(q_grid))
                                  / (2*math.pi*q_grid**2) for x in ww_fn(r))
            value = cache[nu][index]
        else:
            value = ogata_hankel(integrand, q_grid, knots, weights)
        return value / ((2.0 * math.pi) ** 2)

    G_q = transform(0, 0)
    dN0 = H_sum * G_q
    if include_h0:
        h_q = -transform(1, 2)
        if include_nlo_coeff and mode in ("dijet", "dihadron"):
            G_q2 = -transform(0, 2)
            if mode == "dijet":
                # 2308.00022 result_xsect_L/T (dN0) and result_xsect_2_L/result_xsect_2_T (dN2, with 1/2 from cos(2theta)/2)
                K2_L = max(1.0 + (alpha_s_P * NC / (2.0 * math.pi)) * (f1L - 1.25 - math.log(R_jet))
                           + (alpha_s_P / (2.0 * math.pi * NC)) * (f2L + 0.5 * math.log(z1 * z2 * R_jet * R_jet))
                           + log_muR, 0.05)
                K2_T = max(1.0 + (alpha_s_P * NC / (2.0 * math.pi)) * (fB1T - 1.25 - math.log(R_jet))
                           + (alpha_s_P / (2.0 * math.pi * NC)) * (fB2T + 0.5 * math.log(z1 * z2 * R_jet * R_jet))
                           + log_muR, 0.05)
                h_NLO_sum = (phi_L * H0_L * K2_L + phi_T * H0_T * (-2.0 * chi ** 2 / (1.0 + chi ** 4)) * K2_T) / alpha_s_P
                c_h_NLO = (alpha_s_P * NC / (2.0 * math.pi)) * (1.0 + math.log(R_jet ** 2)) - (alpha_s_P / (2.0 * math.pi * NC)) * math.log(z1 * z2 * R_jet ** 2)
                dN0 = dN0 + h_LO_sum * c_h_NLO * transform(1, 0)
                dN2 = 0.5 * h_NLO_sum * h_q + H_LO_sum * c_h_NLO * G_q2
            else:
                c_h_NLO = (alpha_s_P / (2.0 * math.pi * NC)) * (1.0 - math.log(z1 * z2))
                dN0 = dN0 + h_LO_sum * c_h_NLO * transform(1, 0)
                dN2 = 0.5 * h_LO_sum * h_q + H_LO_sum * c_h_NLO * G_q2
        else:
            dN2 = 0.5 * h_LO_sum * h_q
    else:
        dN2 = np.zeros_like(dN0)

    # Preserve the original slice convention. The integrated scan checks
    # positivity of the unmodified spectrum over its accepted angles.
    return {"q": q_grid, "dN0": np.maximum(dN0, 0.0) if clip_dN0 else dN0, "dN2": dN2, "K_L": K_L, "K_T": K_T, "alpha_s_P": alpha_s_P, "y": y, "chi": chi}


def dphi_from_qt_spectrum(
    q_tab: np.ndarray,
    dN0_tab: np.ndarray,
    dN2_tab: np.ndarray,
    P_T: float,
    dphi_grid: np.ndarray,
    P1_ratio: float = 1.0,
    P2_ratio: float = 1.0,
    sigma_phi_det: float = 0.0,
    use_harmonic: bool = True,
) -> np.ndarray:
    """Map (dN^(0)(q_T), dN^(2)(q_T)) to dN/d(Delta phi) at fixed parton magnitudes and fixed hard scale.

    For parton transverse momenta P_1 = P1_ratio * P_T, P_2 = P2_ratio * P_T:
      q_T(dphi) = sqrt(P_1^2 + P_2^2 + 2 P_1 P_2 cos(dphi))
      cos(phi)  = (P_1^2 - P_2^2) / (2 P_T q_T)  (at z1=z2=1/2).
    Here the denominator uses the nominal hard scale, an approximation for
    unequal magnitudes. At equal magnitudes P.q = 0 regardless of scale.
    This is a slice in pT, not the integral at fixed vector |P|.
    Applies optional Gaussian detector angular smearing sigma_phi_det [rad].
    """
    P1 = P1_ratio * P_T
    P2 = P2_ratio * P_T
    q_vals = np.sqrt(np.maximum(P1 * P1 + P2 * P2 + 2.0 * P1 * P2 * np.cos(dphi_grid), 1e-12))
    dN0 = np.interp(q_vals, q_tab, dN0_tab, left=dN0_tab[0], right=0.0)
    if use_harmonic:
        dN2 = np.interp(q_vals, q_tab, dN2_tab, left=0.0, right=0.0)
        # For P1=P2, z1=z2=1/2: P . q = 0 => phi = pi/2 => cos(2 phi) = -1
        cos_phi = np.clip((P1 * P1 - P2 * P2) / np.maximum(2.0 * P_T * q_vals, 1e-12), -1.0, 1.0)
        cos_2phi = 2.0 * cos_phi * cos_phi - 1.0
        spec = np.maximum(dN0 + 2.0 * cos_2phi * dN2, 0.0)
    else:
        spec = np.maximum(dN0, 0.0)

    if sigma_phi_det > 1e-6:
        # Circular Gaussian convolution on uniform dphi_grid spanning [0.5*pi, 1.5*pi] or [0.7*pi, 1.3*pi]
        # Pad symmetrically around pi with a wider internal grid for accuracy
        dd = dphi_grid[1] - dphi_grid[0]
        # Build kernel over [-5 sigma, +5 sigma]
        n_k = int(math.ceil(5.0 * sigma_phi_det / dd))
        offs = np.arange(-n_k, n_k + 1) * dd
        ker = np.exp(-0.5 * (offs / sigma_phi_det) ** 2)
        ker /= np.sum(ker)
        # Evaluate spectrum on extended grid
        ext_phi = np.concatenate([
            dphi_grid[0] + np.arange(-n_k, 0) * dd,
            dphi_grid,
            dphi_grid[-1] + np.arange(1, n_k + 1) * dd,
        ])
        ext_q = np.sqrt(np.maximum(P1 * P1 + P2 * P2 + 2.0 * P1 * P2 * np.cos(ext_phi), 1e-12))
        ext_0 = np.interp(ext_q, q_tab, dN0_tab, left=dN0_tab[0], right=0.0)
        if use_harmonic:
            ext_2 = np.interp(ext_q, q_tab, dN2_tab, left=0.0, right=0.0)
            cp = np.clip((P1 * P1 - P2 * P2) / np.maximum(2.0 * P_T * ext_q, 1e-12), -1.0, 1.0)
            ext_s = np.maximum(ext_0 + 2.0 * (2.0 * cp * cp - 1.0) * ext_2, 0.0)
        else:
            ext_s = np.maximum(ext_0, 0.0)
        spec = np.convolve(ext_s, ker, mode="valid")
    return spec


def _gauss_const(x, A, sigma, C):
    return A * np.exp(-0.5 * ((x - math.pi) / sigma) ** 2) + C


def _gauss_zero(x, A, sigma):
    return A * np.exp(-0.5 * ((x - math.pi) / sigma) ** 2)


def extract_away_side_metrics(dphi: np.ndarray, spec: np.ndarray, window: tuple[float, float] = (0.7 * math.pi, 1.3 * math.pi)) -> dict:
    """Compute RMS width, Gaussian+const width, pure-Gaussian width, FWHM-equiv, area, and shape peak."""
    mask = (dphi >= window[0] - 1e-9) & (dphi <= window[1] + 1e-9)
    x = dphi[mask]
    y = np.maximum(spec[mask], 0.0)
    area = float(np.trapezoid(y, x))
    if area <= 1e-30:
        return {"sigma_rms": 0.0, "sigma_g": 0.0, "sigma_g0": 0.0, "sigma_fwhm": 0.0, "area": 0.0, "peak": 0.0, "peak_norm": 0.0}
    y_norm = y / area
    mean_x = float(np.trapezoid(x * y_norm, x))
    var_x = float(np.trapezoid(((x - mean_x) ** 2) * y_norm, x))
    sigma_rms = math.sqrt(max(var_x, 0.0))
    peak = float(np.interp(math.pi, x, y))
    peak_norm = peak / area

    # Normalize y by peak so Levenberg-Marquardt tolerances apply regardless of overall cross-section scale (~1e-9)
    scale = max(float(np.max(y)), 1e-30)
    y_fit = y / scale
    peak_fit = peak / scale

    # Pure Gaussian fit
    try:
        p0 = [peak_fit, max(sigma_rms, 0.1)]
        popt0, _ = curve_fit(
            _gauss_zero, x, y_fit, p0=p0,
            bounds=([0.0, 0.01], [np.inf, 5.0]),
            ftol=1e-12, xtol=1e-12, gtol=1e-12, maxfev=8000,
        )
        sigma_g0 = float(popt0[1])
    except Exception:
        sigma_g0 = sigma_rms

    # Gaussian + constant pedestal fit (STAR / 2512.21466 convention)
    try:
        c0_guess = float(min(y_fit[0], y_fit[-1]))
        p0 = [max(peak_fit - c0_guess, peak_fit * 0.1), max(sigma_rms * 0.8, 0.05), max(c0_guess, 0.0)]
        popt, _ = curve_fit(
            _gauss_const, x, y_fit, p0=p0,
            bounds=([0.0, 0.01, 0.0], [np.inf, 5.0, np.inf]),
            ftol=1e-12, xtol=1e-12, gtol=1e-12, maxfev=10000,
        )
        sigma_g = float(popt[1])
    except Exception:
        sigma_g = sigma_g0

    # FWHM / (2 sqrt(2 ln 2)) — use pedestal-free half maximum; if curve doesn't drop to peak/2, cap at window
    half = 0.5 * peak
    right = x >= math.pi
    xr, yr = x[right], y[right]
    if np.min(yr) <= half and len(xr) >= 2:
        # linear interpolation of crossing (yr decreasing from pi)
        idx = int(np.argmax(yr <= half))
        if idx == 0:
            hwhm = 0.0
        else:
            x1, x2 = xr[idx - 1], xr[idx]
            y1, y2 = yr[idx - 1], yr[idx]
            xc = x1 + (half - y1) * (x2 - x1) / (y2 - y1) if abs(y2 - y1) > 1e-30 else x1
            hwhm = xc - math.pi
        sigma_fwhm = float(hwhm / math.sqrt(2.0 * math.log(2.0)))
    else:
        sigma_fwhm = float("nan")

    return {
        "sigma_rms": sigma_rms,
        "sigma_g": sigma_g,
        "sigma_g0": sigma_g0,
        "sigma_fwhm": sigma_fwhm,
        "area": area,
        "peak": peak,
        "peak_norm": peak_norm,
    }
