"""Scalar-induced gravitational waves (SIGWs) in the NANOGrav 15-yr band.

Computes Omega_GW(f_n) h^2 for:
  1. Log-normal Gaussian curvature spectrum (2306.17149 Eq. 2):
       P_zeta(k) = [A / (sqrt(2*pi)*Delta)] * exp(-ln^2(k/k_*) / (2*Delta^2))
     so int P_zeta(k) d ln k = A.
  2. Broken-power-law (BPL) spectrum (2609.29078 Eq. 33) for validation
     against Franciolini, Pritchard & Tada (2026).

Supports both:
  - Exact analytic radiation-domination (RD) kernel (Kohri & Terada 2018 Eq. 27)
    with thermal dilution factor c_g from the SM QCD background.
  - Tabulated QCD-crossover kernels from data/kernels_ng15.npz
    (Franciolini, Pritchard & Tada 2026, arXiv:2609.29078, LGPLv3).
"""
import os
import numpy as np
from qcd_background import QCDBackground, OMEGA_R0_H2

T_RESONANCE = np.sqrt(3.0) - 1.0
ETA_C_FACTOR = 400.0
ETA_F_DEFAULT = 0.5


def u_of(t, s):
    return 0.5 * (t + s + 1.0)


def v_of(t, s):
    return 0.5 * (t - s + 1.0)


def weight_ts(t, s):
    return (t * (2.0 + t) * (s**2 - 1.0) / ((1.0 - s + t) * (1.0 + s + t))) ** 2


def I2bar_rd_exact(t, s):
    """Exact RD oscillation-averaged kernel x^2 <I^2>(t, s) [KT 1804.08577 Eq. 27]."""
    t = np.asarray(t, dtype=float)
    s = np.asarray(s, dtype=float)
    A = -5.0 + s**2 + t * (2.0 + t)
    pref = 288.0 * A**2 / ((1.0 - s + t) ** 6 * (1.0 + s + t) ** 6)
    res = (np.pi**2 / 4.0) * A**2 * np.heaviside(t - T_RESONANCE, 0.5)
    log_arg = np.abs((-2.0 + t * (2.0 + t)) / (3.0 - s**2))
    with np.errstate(divide="ignore", invalid="ignore"):
        log_term = (-(1.0 - s + t) * (1.0 + s + t) + 0.5 * A * np.log(np.maximum(log_arg, 1e-300))) ** 2
    return pref * (res + log_term)


def omega_gw_rd_mono(k, kstar, A, bg, eta_f=ETA_F_DEFAULT):
    """Closed-form monochromatic RD limit for P_zeta(k) = A * delta(ln(k/k_*)).

    Derived directly from KT Eq. (17) + Eq. (27) with c_g = (a_c H_c / a_f H_f)^2
    evaluated at horizon crossing eta_c = 1/k.
    """
    k = np.atleast_1d(np.asarray(k, dtype=float))
    d = k / kstar
    out = np.zeros_like(d)
    mask = (d > 0.0) & (d < 2.0)
    dm = d[mask]
    t = 2.0 / dm - 1.0
    s = np.zeros_like(t)
    # In delta(ln(ku/k_*)) delta(ln(kv/k_*)) = u*v * delta(u-1/d) delta(v-1/d)
    # Jacobian |d(u,v)/d(t,s)| = 1/2 -> delta(u-1/d)delta(v-1/d) = 2 delta(t-(2/d-1)) delta(s)
    # With Ph = 2 int_0^inf dt int_{-1}^1 ds W I2bar Pz(ku) Pz(kv): 2 * 2 * (1/d^2) = 4/d^2
    Ph_over_A2 = 4.0 * (1.0 / dm**2) * weight_ts(t, s) * I2bar_rd_exact(t, s)
    ec = 1.0 / k[mask]
    ac = bg.a_of_eta(ec)
    Hc = bg.H_of_eta(ec)
    af = bg.a_of_eta(eta_f)
    Hf = bg.H_of_eta(eta_f)
    cg = (ac * Hc / (af * Hf)) ** 2
    out[mask] = OMEGA_R0_H2 * cg * (1.0 / 24.0) * (A**2) * Ph_over_A2
    return out


def trapz_weights(x):
    w = np.empty_like(x, dtype=float)
    w[1:-1] = 0.5 * (x[2:] - x[:-2])
    w[0] = 0.5 * (x[1] - x[0])
    w[-1] = 0.5 * (x[-1] - x[-2])
    return w


def make_t_grid(t_min=1e-3, t_max=3000.0, n_per_decade=25, n_seg_res=100, eps=1e-6):
    """Log-spaced t grid clustered around the resonance t = sqrt(3) - 1."""
    tr = T_RESONANCE
    w = min(0.2, 0.5 * (tr - t_min), 0.5 * (t_max - tr))
    segs = []
    if t_min < tr - w:
        n = max(int(np.log10((tr - w) / t_min) * n_per_decade), 4)
        segs.append(np.exp(np.linspace(np.log(t_min), np.log(tr - w), n)))
    segs.append(tr - np.exp(np.linspace(np.log(eps), np.log(w), n_seg_res)))
    segs.append(tr + np.exp(np.linspace(np.log(eps), np.log(w), n_seg_res)))
    if tr + w < t_max:
        n = max(int(np.log10(t_max / (tr + w)) * n_per_decade), 4)
        segs.append(np.exp(np.linspace(np.log(tr + w), np.log(t_max), n)))
    t_all = np.concatenate(segs)
    return np.sort(t_all)


def make_s_grid(n_s=14):
    return np.linspace(0.0, 1.0 - 1e-9, n_s)


class SIGWEngine:
    """Fast vectorized evaluator of Omega_GW(f_n) h^2 at the 14 NG15 bins."""

    def __init__(self, bg: QCDBackground, model="qcd", data_dir=None,
                 n_per_decade=25, n_seg_res=100, n_s=14, eta_f=ETA_F_DEFAULT):
        assert model in ("rd", "qcd")
        self.bg = bg
        self.model = model
        self.eta_f = eta_f
        if data_dir is None:
            data_dir = os.path.join(os.path.dirname(__file__), "data")

        af = float(bg.a_of_eta(eta_f))
        Hf = float(bg.H_of_eta(eta_f))

        if model == "qcd":
            d = np.load(os.path.join(data_dir, "kernels_ng15.npz"))
            self.t_g = np.asarray(d["t"], dtype=float)
            self.s_g = np.asarray(d["s"], dtype=float)
            self.k_bins = np.asarray(d["k"], dtype=float)
            self.f_Hz = np.asarray(d["f_Hz"], dtype=float)
            I2 = np.asarray(d["I2bar"], dtype=float)
            assert not np.isnan(I2).any()
            norms = np.empty(len(self.k_bins))
            for i, k in enumerate(self.k_bins):
                ec = ETA_C_FACTOR / k
                ac = float(bg.a_of_eta(ec))
                Hc = float(bg.H_of_eta(ec))
                cg = (ac * Hc / (af * Hf)) ** 2
                norms[i] = OMEGA_R0_H2 * cg * (1.0 / 24.0) / (Hc * ec) ** 2
        else:
            d = np.load(os.path.join(data_dir, "kernels_ng15.npz"))
            self.k_bins = np.asarray(d["k"], dtype=float)
            self.f_Hz = np.asarray(d["f_Hz"], dtype=float)
            self.t_g = make_t_grid(1e-3, 3000.0, n_per_decade, n_seg_res)
            self.s_g = make_s_grid(n_s)
            T, S = np.meshgrid(self.t_g, self.s_g, indexing="ij")
            I2_one = I2bar_rd_exact(T, S)
            I2 = np.repeat(I2_one[None], len(self.k_bins), axis=0)
            norms = np.empty(len(self.k_bins))
            for i, k in enumerate(self.k_bins):
                ec = 1.0 / k
                ac = float(bg.a_of_eta(ec))
                Hc = float(bg.H_of_eta(ec))
                cg = (ac * Hc / (af * Hf)) ** 2
                norms[i] = OMEGA_R0_H2 * cg * (1.0 / 24.0)

        T, S = np.meshgrid(self.t_g, self.s_g, indexing="ij")
        W = weight_ts(T, S)
        U, V = u_of(T, S), v_of(T, S)
        wt = trapz_weights(self.t_g)[:, None] * trapz_weights(self.s_g)[None, :]
        n_bins = len(self.k_bins)
        self.QW = np.empty((n_bins, T.size), dtype=np.float64)
        self.LNKU = np.empty((n_bins, T.size), dtype=np.float64)
        self.LNKV = np.empty((n_bins, T.size), dtype=np.float64)
        for i, k in enumerate(self.k_bins):
            self.QW[i] = (4.0 * norms[i] * wt * W * I2[i]).ravel()
            self.LNKU[i] = np.log(k * U).ravel()
            self.LNKV[i] = np.log(k * V).ravel()

    def omega_bpl(self, log10A, log10ks, alpha, beta, gamma=1.0):
        """Evaluate Omega_GW h^2 (14,) for a BPL spectrum."""
        lnA = np.asarray(log10A, dtype=float) * np.log(10.0)
        lnks = np.asarray(log10ks, dtype=float) * np.log(10.0)
        a = np.asarray(alpha, dtype=float)
        b = np.asarray(beta, dtype=float)
        g = float(gamma)
        C = lnA + g * np.log(a + b)
        Lu = self.LNKU - lnks
        Lv = self.LNKV - lnks
        lnpzu = C - g * np.logaddexp(np.log(b) - (a / g) * Lu, np.log(a) + (b / g) * Lu)
        lnpzv = C - g * np.logaddexp(np.log(b) - (a / g) * Lv, np.log(a) + (b / g) * Lv)
        return np.sum(self.QW * np.exp(lnpzu + lnpzv), axis=1)

    def omega_ln_unitA(self, log10ks_arr, delta):
        """Evaluate Omega_GW h^2 / A^2 for an array of log10(k_*/Mpc^-1) at fixed ln-width delta.

        Returns array of shape (len(log10ks_arr), 14).
        Uses natural-log Gaussian: P_zeta(k) = A / (sqrt(2*pi)*delta) * exp(-ln^2(k/k_*)/(2*delta^2)).
        """
        log10ks_arr = np.atleast_1d(np.asarray(log10ks_arr, dtype=float))
        lnks = log10ks_arr * np.log(10.0)
        norm = 1.0 / (2.0 * np.pi * delta**2)
        inv2d2 = -0.5 / (delta**2)
        out = np.empty((len(lnks), len(self.k_bins)), dtype=np.float64)
        for i in range(len(self.k_bins)):
            Lu = self.LNKU[i][None, :] - lnks[:, None]
            Lv = self.LNKV[i][None, :] - lnks[:, None]
            arg = inv2d2 * (Lu * Lu + Lv * Lv)
            # avoid underflow issues smoothly
            prod = np.where(arg > -700.0, np.exp(np.maximum(arg, -700.0)), 0.0)
            out[:, i] = norm * (prod @ self.QW[i])
        return out


def omega_ln_direct_rd(k_bins, kstar, A, delta, bg, n_t=800, n_s=120, n_sigma=8.0, eta_f=ETA_F_DEFAULT):
    """High-resolution adaptive-support RD quadrature for convergence/monochromatic checks."""
    af = float(bg.a_of_eta(eta_f))
    Hf = float(bg.H_of_eta(eta_f))
    ss = np.linspace(0.0, 1.0 - 1e-10, n_s)
    ws = trapz_weights(ss)
    out = np.empty(len(k_bins), dtype=float)
    norm_pz = A**2 / (2.0 * np.pi * delta**2)
    for i, k in enumerate(k_bins):
        centre = 2.0 * kstar / k
        t_lo = max(centre * np.exp(-n_sigma * delta) - 1.0, 1e-5)
        t_hi = max(centre * np.exp(+n_sigma * delta) - 1.0, t_lo * 1.01)
        tr = T_RESONANCE
        if t_lo < tr < t_hi:
            w = min(0.2, 0.5 * (tr - t_lo), 0.5 * (t_hi - tr))
            segs = []
            if t_lo < tr - w:
                segs.append(np.exp(np.linspace(np.log(t_lo), np.log(tr - w), n_t // 4)))
            segs.append(tr - np.exp(np.linspace(np.log(1e-7), np.log(w), n_t // 4)))
            segs.append(tr + np.exp(np.linspace(np.log(1e-7), np.log(w), n_t // 4)))
            if tr + w < t_hi:
                segs.append(np.exp(np.linspace(np.log(tr + w), np.log(t_hi), n_t // 4)))
            ts = np.sort(np.concatenate(segs))
        else:
            ts = np.exp(np.linspace(np.log(t_lo), np.log(t_hi), n_t))
        wt = trapz_weights(ts)
        T, S = np.meshgrid(ts, ss, indexing="ij")
        U, V = u_of(T, S), v_of(T, S)
        Lu = np.log(k * U / kstar)
        Lv = np.log(k * V / kstar)
        arg = -0.5 * (Lu**2 + Lv**2) / delta**2
        pz2 = norm_pz * np.where(arg > -700.0, np.exp(np.maximum(arg, -700.0)), 0.0)
        integrand = weight_ts(T, S) * I2bar_rd_exact(T, S) * pz2
        Ph = 4.0 * np.sum((wt[:, None] * ws[None, :]) * integrand)
        ec = 1.0 / k
        ac = float(bg.a_of_eta(ec))
        Hc = float(bg.H_of_eta(ec))
        cg = (ac * Hc / (af * Hf)) ** 2
        out[i] = OMEGA_R0_H2 * cg * (1.0 / 24.0) * Ph
    return out


class NG15Likelihood:
    """NANOGrav 15-yr 14-bin HD free-spectrum factorized KDE log-likelihood."""

    def __init__(self, path=None):
        if path is None:
            path = os.path.join(os.path.dirname(__file__), "data", "ng15_hd_14f_kde.npz")
        d = np.load(path)
        self.freqs_Hz = d["freqs_Hz"]
        self.grid = d["log10_oh2_grid"]
        self.log_lik = d["log_lik"]
        self.x0 = float(self.grid[0])
        self.dx = float(self.grid[1] - self.grid[0])
        self.nx = len(self.grid)
        self.bins = np.arange(14)

    def __call__(self, omega_h2):
        """omega_h2: shape (..., 14) -> log-likelihood shape (...,)."""
        om = np.asarray(omega_h2, dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            x = np.where(om > 0.0, np.log10(np.maximum(om, 1e-300)), self.x0)
        x = np.clip(x, self.grid[0], self.grid[-1])
        idx = np.clip((x - self.x0) / self.dx, 0.0, self.nx - 1.0 - 1e-9)
        i0 = idx.astype(np.int64)
        w = idx - i0
        ll = (1.0 - w) * self.log_lik[self.bins, i0] + w * self.log_lik[self.bins, i0 + 1]
        return np.sum(ll, axis=-1)
