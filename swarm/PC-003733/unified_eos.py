"""Thermodynamically consistent unified finite-T, variable-Y_e hadron-quark crossover EOS engine.

Production architecture (`LSEQuarkEOS` + `UnifiedLSEQHCEOS`):
  Two-domain piecewise EOS joined at n_B = 0.12 fm^-3 (0.75 n_0):
  - Low-density hadronic domain (n_B < 0.12 fm^-3): derived from a single Helmholtz free-energy
    potential F_H(n_B, T, Y_Q) (CompOSE Togashi eos/106, no electrons, w_Q = 0) plus exact
    relativistic e+- and photons.
  - Supranuclear crossover domain (n_B >= 0.12 fm^-3): derived from a single scalar grand-canonical
    potential
      P_cross(T, mu_tilde, Y_Q) = sigma_P * ln( exp(P_H_quad / sigma_P) + exp((P_Q - Delta_B) / sigma_P) ),
    where mu_tilde = mu_B + Y_Q * mu_Q, plus exact relativistic e+- and photons.
  Note: the two density domains are switched directly at n_B = 0.12 fm^-3 without free-energy or
  pressure matching across the boundary; in particular, at high temperature (T ~ 80-100 MeV)
  unconfined thermal q-qbar excitations in NJL without a Polyakov loop yield w_Q ~ 0.54 at
  0.12 fm^-3 and a substantial discontinuity in F/n_B and P across the switch.
  1. Hadronic sector P_H_quad(T, mu_tilde, Y_Q):
     Exact Hermite-spline Togashi (CompOSE eos/106, no electrons) for n_B <= n_cap (default 2.0 n_0),
     continued smoothly (C^1, convex, strictly causal) for mu_tilde > mu_H(n_cap) with constant
     susceptibility chi_cap (production baseline 4.5e-4 fm^-3/MeV):
       P_H_quad = P_0 + n_cap * dm + 0.5 * chi_cap * dm^2,   dm = mu_tilde - mu_H(n_cap).
  2. Quark sector P_Q(T, mu_tilde, Y_Q):
     3-flavor NJL (HK params, color-neutral mu_3, mu_8, 2SC/CFL diquark pairing, exact vector
     repulsion shift mu_B = 3(mu_q^eff + 2 g_V n_q), P_b = -(Om_0-Om_vac) + g_V n_q^2) solved over
     mu_Q in [-360, +140] MeV. Each branch is Hermite-interpolated in mu_B with exact convexity-
     preserving tangent continuation past branch endpoints (eliminating artificial CFL dropout cliffs),
     the exact CFL convexity lower bound P_CFL(T, mu_B, mu_Q) >= P_CFL(T, mu_B, 0) for mu_Q < 0, and
     branch T-monotonicity (s >= 0). Branches are combined via strictly convex log-sum-exp (sigma_b,
     subtracting sigma_b ln N_br so P_env(vacuum)=0),
     charge-Legendre-transformed via P_Q(T, mut, Y_Q) = inf_{mu_Q} P_env(T, mut - Y_Q*mu_Q, mu_Q),
     resampled onto uniform T_u (5 MeV step) with monotone Pchip, and smoothed gently (symmetric
     mirror at T=0 enforcing 3rd law s(0)=0; quadratic extension at T=100 preserving d^2 P/dT^2 >= 0).
     Delta_B (production baseline 25.0 MeV/fm^3, sigma_P=6.0 MeV/fm^3) is the effective confinement/bag
     pressure offset keeping P_Q - Delta_B subdominant below saturation density n_0 at low T while
     yielding quark-dominated cores (w_Q ~ 0.92-0.94 at M_max) and matching astrophysical constraints.
  3. Exact thermodynamics within each density domain:
     For n_B >= 0.12 fm^-3, from P_cross alone:
     s = dP/dT,  n_B = dP/dmu_tilde,  mu_Q = -(1/n_B) dP/dY_Q,
     mu_B = mu_tilde - Y_Q mu_Q,  eps = -P + T s + mu_tilde n_B,  F = eps - T s.
     For n_B < 0.12 fm^-3, from Togashi F_H(n_B, T, Y_Q) alone.
  4. Also keeps exact `quintic_hermite_eval` for T=0 CompOSE QHC21T_B benchmark recovery and for
     quantifying why naive fixed-(1.5, 3.5) n_0 quintic interpolation fails convexity at finite T, Y_e.
"""
import numpy as np
from scipy.interpolate import CubicHermiteSpline, PchipInterpolator, RegularGridInterpolator
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq
from scipy.special import logsumexp

from hadronic_togashi import TogashiHadronic
from leptons import HBARC, ME, MMU, fermion_thermo, helmholtz_electron_photon, neutrino_thermo, photon_thermo, solve_mu_for_n

N0 = 0.16


def _load_quark_bin(path):
    with open(path, "rb") as f:
        hdr = np.fromfile(f, dtype=np.int32, count=4)
        nT, nmuq, nmuQ, nbranch = int(hdr[0]), int(hdr[1]), int(hdr[2]), int(hdr[3])
        Om_vac = float(np.fromfile(f, dtype=np.float64, count=1)[0])
        T_arr = np.fromfile(f, dtype=np.float64, count=nT)
        muq_arr = np.fromfile(f, dtype=np.float64, count=nmuq)
        muQ_arr = np.fromfile(f, dtype=np.float64, count=nmuQ)
        data = np.fromfile(f, dtype=np.float64, count=nT * nmuq * nmuQ * nbranch * 14)
    data = data.reshape((nT, nmuq, nmuQ, nbranch, 14))
    return dict(nT=nT, nmuq=nmuq, nmuQ=nmuQ, nbranch=nbranch, Om_vac=Om_vac,
                T=T_arr, muq=muq_arr, muQ=muQ_arr, data=data)


def _bilinear_eval_grid(x_grid, y_grid, Z, Xq, Yq):
    """Fast vectorized bilinear interpolation of 2D array Z(nx, ny) at arrays (Xq, Yq)."""
    nx, ny = len(x_grid), len(y_grid)
    dx = x_grid[1] - x_grid[0]
    fx = (Xq - x_grid[0]) / dx
    ix = np.clip(np.floor(fx).astype(np.int64), 0, nx - 2)
    in_x = (Xq >= x_grid[0]) & (Xq <= x_grid[-1])
    tx = np.clip(fx - ix, 0.0, 1.0)

    iy = np.clip(np.searchsorted(y_grid, Yq, side="right") - 1, 0, ny - 2)
    in_y = (Yq >= y_grid[0]) & (Yq <= y_grid[-1])
    ty = np.clip((Yq - y_grid[iy]) / (y_grid[iy + 1] - y_grid[iy]), 0.0, 1.0)

    z00 = Z[ix, iy]; z10 = Z[ix + 1, iy]; z01 = Z[ix, iy + 1]; z11 = Z[ix + 1, iy + 1]
    ok = in_x & in_y & np.isfinite(z00) & np.isfinite(z10) & np.isfinite(z01) & np.isfinite(z11)
    ok &= (z00 > -1e5) & (z10 > -1e5) & (z01 > -1e5) & (z11 > -1e5)
    val = ((1.0 - tx) * (1.0 - ty) * z00
           + tx * (1.0 - ty) * z10
           + (1.0 - tx) * ty * z01
           + tx * ty * z11)
    return np.where(ok, val, np.nan)


def quintic_hermite_eval(x, xL, xU, PL, nL, cL, PU, nU, cU):
    """Unique QHC21 5th-order polynomial matching (P, P'=n, P''=c) at xL and xU."""
    h = xU - xL
    t = (x - xL) / h
    t2 = t * t; t3 = t2 * t; t4 = t3 * t; t5 = t4 * t
    h00 = 1.0 - 10.0 * t3 + 15.0 * t4 - 6.0 * t5
    h10 = t - 6.0 * t3 + 8.0 * t4 - 3.0 * t5
    h20 = 0.5 * (t2 - 3.0 * t3 + 3.0 * t4 - t5)
    h01 = 10.0 * t3 - 15.0 * t4 + 6.0 * t5
    h11 = -4.0 * t3 + 7.0 * t4 - 3.0 * t5
    h21 = 0.5 * (t3 - 2.0 * t4 + t5)
    P = h00 * PL + h10 * h * nL + h20 * h * h * cL + h01 * PU + h11 * h * nU + h21 * h * h * cU
    dh00 = -30.0 * t2 + 60.0 * t3 - 30.0 * t4
    dh10 = 1.0 - 18.0 * t2 + 32.0 * t3 - 15.0 * t4
    dh20 = 0.5 * (2.0 * t - 9.0 * t2 + 12.0 * t3 - 5.0 * t4)
    dh01 = 30.0 * t2 - 60.0 * t3 + 30.0 * t4
    dh11 = -12.0 * t2 + 28.0 * t3 - 15.0 * t4
    dh21 = 0.5 * (3.0 * t2 - 8.0 * t3 + 5.0 * t4)
    dP = (dh00 * PL + dh10 * h * nL + dh20 * h * h * cL + dh01 * PU + dh11 * h * nU + dh21 * h * h * cU) / h
    d2h00 = -60.0 * t + 180.0 * t2 - 120.0 * t3
    d2h10 = -36.0 * t + 96.0 * t2 - 60.0 * t3
    d2h20 = 0.5 * (2.0 - 18.0 * t + 36.0 * t2 - 20.0 * t3)
    d2h01 = 60.0 * t - 180.0 * t2 + 120.0 * t3
    d2h11 = -24.0 * t + 84.0 * t2 - 60.0 * t3
    d2h21 = 0.5 * (6.0 * t - 24.0 * t2 + 20.0 * t3)
    d2P = (d2h00 * PL + d2h10 * h * nL + d2h20 * h * h * cL + d2h01 * PU + d2h11 * h * nU + d2h21 * h * h * cU) / (h * h)
    return P, dP, d2P


class LSEQuarkEOS:
    """Convexity-preserving log-sum-exp 3D NJL + vector-repulsion quark EOS."""
    def __init__(self, bin_path, gV_over_G=0.90, Lp=631.4, GL2=1.835,
                 sigma_b=12.0, enforce_cfl_floor=True,
                 sig_T=5.0, sig_m=20.0, sig_Y=0.03, muQ_max=141.0):
        raw = _load_quark_bin(bin_path)
        self.T = raw["T"]
        self.muq = raw["muq"]
        q_keep = raw["muQ"] <= muQ_max
        self.muQ = raw["muQ"][q_keep]
        self.nbranch = raw["nbranch"]
        self.G = GL2 / Lp**2
        self.gV = gV_over_G * self.G
        self.gV_over_G = float(gV_over_G)
        self.sigma_b = float(sigma_b)
        self.enforce_cfl_floor = bool(enforce_cfl_floor)
        self.conv = 1.0 / HBARC**3
        d = raw["data"][:, :, q_keep, :, :].copy()

        # Borrow converged T=2 MeV for stalled T=0 2SC (zero-T blue-quark Fermi step)
        if self.nbranch >= 2 and len(self.T) > 1 and self.T[0] == 0.0 and self.T[1] <= 2.5:
            ok0 = (d[0, :, :, 1, 13] > 0.5) & (d[0, :, :, 1, 12] < 1e-2) & np.isfinite(d[0, :, :, 1, 0])
            ok1 = (d[1, :, :, 1, 13] > 0.5) & (d[1, :, :, 1, 12] < 1e-2) & np.isfinite(d[1, :, :, 1, 0])
            fill0 = (~ok0) & ok1
            d[0, fill0, 1, :] = d[1, fill0, 1, :]
            d[0, fill0, 1, 1] = 0.0

        self.ok_mask = (
            (d[..., 13] > 0.5)
            & (d[..., 12] < 1e-2)
            & np.isfinite(d[..., 0])
            & (d[..., 4] >= 0.0)
            & (d[..., 0] < 1e20)
        )
        self.fail_counts = [int(np.sum(~self.ok_mask[..., b])) for b in range(self.nbranch)]
        self.M_raw = d[..., 4:7]
        self.D_raw = d[..., 7:10]
        self.s_raw = d[..., 1] * self.conv
        self.nq_raw = d[..., 2]
        self.nQ_raw = d[..., 3] * self.conv
        self.muB_raw = 3.0 * (self.muq[None, :, None, None] + 2.0 * self.gV * self.nq_raw)
        self.P_raw = (-d[..., 0] + self.gV * self.nq_raw**2) * self.conv

        self.muB_grid = np.linspace(720.0, 2450.0, 174)  # 10 MeV step (covers T=100 low-mut!)
        nT, nB, nQ = len(self.T), len(self.muB_grid), len(self.muQ)
        P_br = np.full((self.nbranch, nT, nB, nQ), -1e10)
        nB_br = np.zeros((self.nbranch, nT, nB, nQ))
        M_br = np.zeros((self.nbranch, nT, nB, nQ, 3))
        D_br = np.zeros((self.nbranch, nT, nB, nQ, 3))

        for iT in range(nT):
            for iQ in range(nQ):
                for b in range(self.nbranch):
                    m = self.ok_mask[iT, :, iQ, b]
                    if b == 2:
                        m = m & (self.D_raw[iT, :, iQ, 2, 0] > 20.0) & (self.D_raw[iT, :, iQ, 2, 1] > 20.0) & (self.D_raw[iT, :, iQ, 2, 2] > 20.0)
                    if np.sum(m) < 2:
                        continue
                    mB = self.muB_raw[iT, m, iQ, b]
                    Pb = self.P_raw[iT, m, iQ, b]
                    nb = self.nq_raw[iT, m, iQ, b] / 3.0 * self.conv
                    Mb = self.M_raw[iT, m, iQ, b, :]
                    Db = self.D_raw[iT, m, iQ, b, :]
                    o = np.argsort(mB)
                    mB, Pb, nb, Mb, Db = mB[o], Pb[o], nb[o], Mb[o], Db[o]
                    k = np.r_[True, np.diff(mB) > 1e-4]
                    mB, Pb, nb, Mb, Db = mB[k], Pb[k], nb[k], Mb[k], Db[k]
                    if len(mB) < 2:
                        continue
                    chs = CubicHermiteSpline(mB, Pb, nb)
                    in_r = (self.muB_grid >= mB[0]) & (self.muB_grid <= mB[-1])
                    P_br[b, iT, in_r, iQ] = chs(self.muB_grid[in_r])
                    nB_br[b, iT, in_r, iQ] = chs(self.muB_grid[in_r], 1)
                    # Exact convexity tangent continuation past branch endpoints (prevents CFL dropout cliffs!)
                    lo = self.muB_grid < mB[0]
                    if np.any(lo):
                        if b == 0:
                            P_br[b, iT, lo, iQ] = np.maximum(0.0, Pb[0] + nb[0] * (self.muB_grid[lo] - mB[0]))
                        else:
                            P_br[b, iT, lo, iQ] = Pb[0] + nb[0] * (self.muB_grid[lo] - mB[0])
                        nB_br[b, iT, lo, iQ] = np.where(P_br[b, iT, lo, iQ] > 0.0, nb[0], 0.0)
                    hi = self.muB_grid > mB[-1]
                    if np.any(hi):
                        P_br[b, iT, hi, iQ] = Pb[-1] + nb[-1] * (self.muB_grid[hi] - mB[-1])
                        nB_br[b, iT, hi, iQ] = nb[-1]
                    for j in range(3):
                        M_br[b, iT, :, iQ, j] = np.interp(self.muB_grid, mB, Mb[:, j])
                        D_br[b, iT, :, iQ, j] = np.interp(self.muB_grid, mB, Db[:, j])

        # Exact CFL convexity lower bound: P_CFL(T, muB, muQ) non-increasing toward muQ=0 for muQ<0
        if self.enforce_cfl_floor and self.nbranch >= 3:
            iQ0 = int(np.argmin(np.abs(self.muQ - 0.0)))
            for iT in range(nT):
                for iQ in range(iQ0 - 1, -1, -1):
                    Pf = P_br[2, iT, :, iQ + 1]
                    if np.max(Pf) > -1e5:
                        rep = Pf > P_br[2, iT, :, iQ]
                        P_br[2, iT, rep, iQ] = Pf[rep]
                        nB_br[2, iT, rep, iQ] = nB_br[2, iT, rep, iQ + 1]
                        M_br[2, iT, rep, iQ, :] = M_br[2, iT, rep, iQ + 1, :]
                        D_br[2, iT, rep, iQ, :] = D_br[2, iT, rep, iQ + 1, :]

        # Enforce branch T-monotonicity (s = dP/dT >= 0), eliminating CFL endpoint drop with T
        for b in range(self.nbranch):
            for iT in range(1, nT):
                lift = (P_br[b, iT - 1] > -1e5) & (P_br[b, iT - 1] > P_br[b, iT])
                P_br[b, iT][lift] = P_br[b, iT - 1][lift]
                nB_br[b, iT][lift] = nB_br[b, iT - 1][lift]

        # Record winning raw branch (for unsmoothed phase-transition & gap-melting diagnostics)
        win_b = np.argmax(P_br, axis=0)  # (nT, nB, nQ)
        P_max = np.max(P_br, axis=0)
        # Subtract sigma_b * ln(nbranch) so P_env <= P_max and P_env(vacuum) = 0 (no fake +sigma_b*ln(3) leak!)
        self.P_env = self.sigma_b * (logsumexp(np.where(P_br > -1e5, P_br / self.sigma_b, -1e9), axis=0) - np.log(float(self.nbranch)))
        self.P_env_raw = P_max
        self.ph_env = win_b.astype(np.int8)
        self.nB_env = np.take_along_axis(nB_br, win_b[None, ...], axis=0)[0]
        self.M_env = np.take_along_axis(M_br, win_b[None, ..., None], axis=0)[0]
        self.D_env = np.take_along_axis(D_br, win_b[None, ..., None], axis=0)[0]

        # Partial Legendre transform in charge: P_Q(T, mut, Y_Q) = inf_{mu_Q} P_env(T, mut - Y_Q*mu_Q, mu_Q)
        self.YQ_grid = np.linspace(0.0, 0.65, 27)     # dY = 0.025
        self.mut_grid = np.linspace(740.0, 2400.0, 167)  # dm = 10 MeV (covers T=100 down to mut=740!)
        muQ_fine = np.linspace(self.muQ[0], self.muQ[-1], 251)
        nM, nY = len(self.mut_grid), len(self.YQ_grid)
        PQ = np.zeros((nT, nM, nY))
        PQ_raw = np.zeros((nT, nM, nY))
        self.nBQ_Y = np.zeros((nT, nM, nY))
        self.muQ_Y = np.zeros((nT, nM, nY))
        self.phQ_Y = np.zeros((nT, nM, nY), dtype=np.int8)
        self.MQ_Y = np.zeros((nT, nM, nY, 3))
        self.DQ_Y = np.zeros((nT, nM, nY, 3))

        for iT in range(nT):
            PE = self.P_env[iT]; PE_r = self.P_env_raw[iT]
            for iY, YQ in enumerate(self.YQ_grid):
                mB_m = self.mut_grid[:, None] - YQ * muQ_fine[None, :]
                mQ_m = np.broadcast_to(muQ_fine[None, :], mB_m.shape)
                Pm = _bilinear_eval_grid(self.muB_grid, self.muQ, PE, mB_m, mQ_m)
                Pm = np.where(np.isfinite(Pm), Pm, 1e30)
                idx = np.argmin(Pm, axis=1)
                best = Pm[np.arange(nM), idx]
                bad = best > 1e20
                if np.any(bad) and not np.all(bad):
                    ok_i = np.where(~bad)[0]
                    best[bad] = np.interp(self.mut_grid[bad], self.mut_grid[ok_i], best[ok_i])
                best_muQ = muQ_fine[idx]
                best_muB = self.mut_grid - YQ * best_muQ
                PQ[iT, :, iY] = best
                PQ_raw[iT, :, iY] = _bilinear_eval_grid(self.muB_grid, self.muQ, PE_r, best_muB, best_muQ)
                self.muQ_Y[iT, :, iY] = best_muQ
                self.nBQ_Y[iT, :, iY] = _bilinear_eval_grid(self.muB_grid, self.muQ, self.nB_env[iT], best_muB, best_muQ)
                ix = np.clip(np.rint((best_muB - self.muB_grid[0]) / (self.muB_grid[1] - self.muB_grid[0])).astype(np.int64), 0, nB - 1)
                iy = np.clip(np.argmin(np.abs(self.muQ[None, :] - best_muQ[:, None]), axis=1), 0, nQ - 1)
                self.phQ_Y[iT, :, iY] = self.ph_env[iT, ix, iy]
                for k in range(3):
                    self.MQ_Y[iT, :, iY, k] = _bilinear_eval_grid(self.muB_grid, self.muQ, self.M_env[iT, :, :, k], best_muB, best_muQ)
                    self.DQ_Y[iT, :, iY, k] = _bilinear_eval_grid(self.muB_grid, self.muQ, self.D_env[iT, :, :, k], best_muB, best_muQ)

        self.PQ_Y_raw = PQ_raw
        # Uniform T_u (5 MeV step) via monotone Pchip, symmetric mirror at T=0, linear extension at T=100
        self.T_u = np.linspace(0.0, 100.0, 21)
        PQ_u = PchipInterpolator(self.T, PQ, axis=0)(self.T_u)
        if sig_T > 0.0:
            pad = 6
            lo = PQ_u[pad:0:-1]
            # Quadratic extrapolation at T=100 preserving d^2 P/dT^2 >= 0 (prevents fake C_V < 0!)
            ks = np.arange(1, pad + 1, dtype=np.float64)[:, None, None]
            s1 = PQ_u[-1:] - PQ_u[-2:-1]
            a1 = np.maximum(0.0, PQ_u[-1:] - 2.0 * PQ_u[-2:-1] + PQ_u[-3:-2])
            hi = PQ_u[-1:] + s1 * ks + 0.5 * a1 * (ks * ks)
            PQ_u = gaussian_filter1d(np.concatenate([lo, PQ_u, hi], axis=0), sigma=sig_T / 5.0, axis=0, mode="nearest")[pad:-pad]
        if sig_m > 0.0:
            pad_m = 8
            lo_m = 2.0 * PQ_u[:, 0:1, :] - PQ_u[:, pad_m:0:-1, :]
            hi_m = 2.0 * PQ_u[:, -1:, :] - PQ_u[:, -2:-2 - pad_m:-1, :]
            PQ_u = gaussian_filter1d(np.concatenate([lo_m, PQ_u, hi_m], axis=1), sigma=sig_m / 10.0, axis=1, mode="nearest")[:, pad_m:-pad_m, :]
        if sig_Y > 0.0:
            PQ_u = gaussian_filter1d(PQ_u, sigma=sig_Y / 0.025, axis=2, mode="nearest")
        self.PQ_u = PQ_u

        self._spl_P = RegularGridInterpolator((self.T_u, self.mut_grid, self.YQ_grid), self.PQ_u,
                                              method="cubic", bounds_error=False, fill_value=None)
        self._spl_M = [RegularGridInterpolator((self.T, self.mut_grid, self.YQ_grid), self.MQ_Y[..., k],
                                               method="linear", bounds_error=False, fill_value=None) for k in range(3)]
        self._spl_D = [RegularGridInterpolator((self.T, self.mut_grid, self.YQ_grid), self.DQ_Y[..., k],
                                               method="linear", bounds_error=False, fill_value=None) for k in range(3)]

    def P_val(self, T, mut, YQ):
        return float(self._spl_P((float(np.clip(T, 0.0, 100.0)),
                                  float(np.clip(mut, self.mut_grid[0] + 1.0, self.mut_grid[-1] - 1.0)),
                                  float(np.clip(YQ, 0.0, 0.65)))))

    def P_and_derivs(self, T, mut, YQ):
        T = float(np.clip(T, 0.0, 100.0))
        mut = float(np.clip(mut, self.mut_grid[0] + 2.0, self.mut_grid[-1] - 2.0))
        YQ = float(np.clip(YQ, 0.0, 0.65))
        hm = 2.0; hT = 1.0; hY = 0.008
        P0 = self.P_val(T, mut, YQ)
        Pp = self.P_val(T, mut + hm, YQ)
        Pm = self.P_val(T, mut - hm, YQ)
        nB = (Pp - Pm) / (2.0 * hm)
        chi = (Pp - 2.0 * P0 + Pm) / (hm * hm)
        if T <= 1e-4:
            s = 0.0
        elif T + hT > 100.0:
            s = (3.0 * P0 - 4.0 * self.P_val(T - hT, mut, YQ) + self.P_val(T - 2.0 * hT, mut, YQ)) / (2.0 * hT)
        else:
            s = (self.P_val(T + hT, mut, YQ) - self.P_val(max(0.0, T - hT), mut, YQ)) / ((T + hT) - max(0.0, T - hT))
        if YQ < hY:
            dPdY = (self.P_val(T, mut, YQ + hY) - P0) / hY
        elif YQ + hY > 0.65:
            dPdY = (P0 - self.P_val(T, mut, YQ - hY)) / hY
        else:
            dPdY = (self.P_val(T, mut, YQ + hY) - self.P_val(T, mut, YQ - hY)) / (2.0 * hY)
        muQ = -dPdY / nB if nB > 1e-6 else 0.0
        return dict(P=P0, nB=nB, chi_tilde=chi, s=s, mu_Q=muQ, mu_B=mut - YQ * muQ,
                    mu_tilde=mut, eps=-P0 + T * s + mut * nB)

    def invert_nB(self, nB_target, T, YQ):
        def g(mut):
            return (self.P_val(T, mut + 1.0, YQ) - self.P_val(T, mut - 1.0, YQ)) * 0.5 - nB_target
        a, b = self.mut_grid[2], self.mut_grid[-3]
        if g(a) > 0:
            return self.P_and_derivs(T, a, YQ)
        if g(b) < 0:
            return self.P_and_derivs(T, b, YQ)
        mut = brentq(g, a, b, xtol=1e-6, rtol=1e-7)
        return self.P_and_derivs(T, mut, YQ)

    def micro(self, T, mut, YQ):
        pt = (float(np.clip(T, 0.0, self.T[-1])),
              float(np.clip(mut, self.mut_grid[0], self.mut_grid[-1])),
              float(np.clip(YQ, 0.0, 0.65)))
        M = [float(s(pt)) for s in self._spl_M]
        D = [float(s(pt)) for s in self._spl_D]
        return M, D


class UnifiedLSEQHCEOS:
    """Two-domain unified finite-T, variable-Y_e crossover EOS (Togashi for n_B < 0.12 fm^-3, LSE for n_B >= 0.12 fm^-3).

    In the supranuclear domain (n_B >= 0.12 fm^-3), builds the strictly convex, Maxwell-constructed
    hadronic grand-canonical potential
      P_H^quad(T, mu_tilde, Y_Q) = max_{n_B in [1e-4, n_cap]} [mu_tilde * n_B - F_H(n_B, T, Y_Q)]
    continued C^1-quadratically past mu_H(n_cap) with constant susceptibility chi_cap, and combines
    it with the charge-Legendre-transformed 3f NJL quark potential P_Q(T, mu_tilde, Y_Q) - Delta_B
    via a single scalar log-sum-exp potential on the uniform (T_u, mut_u, YQ_u) grid:
      P_cross(T, mu_tilde, Y_Q) = sigma_P * logsumexp(P_H^quad / sigma_P, (P_Q - Delta_B) / sigma_P).
    For n_B < 0.12 fm^-3, evaluates the pure Togashi Helmholtz potential F_H(n_B, T, Y_Q) directly
    without matching free energy or pressure across the 0.12 fm^-3 switch.
    """
    def __init__(self, hadronic: TogashiHadronic, quark: LSEQuarkEOS,
                 n_cap=2.0 * N0, chi_cap=0.00070, sigma_P=12.0, Delta_B=50.0,
                 sig_H_m=0.0):
        self.H = hadronic
        self.Q = quark
        self.n_cap = float(n_cap)
        self.chi_cap = float(chi_cap)
        self.sigma_P = float(sigma_P)
        self.Delta_B = float(Delta_B)
        self.T_u = quark.T_u.copy()                          # 0..100 step 5 (21)
        self.YQ_u = quark.YQ_grid.copy()                     # 0..0.65 step 0.025 (27)
        self.mut_u = np.linspace(600.0, 2400.0, 181)         # 600..2400 step 10 (181)
        self._build_scalar_potential_table(sig_H_m=sig_H_m)

    def _build_scalar_potential_table(self, sig_H_m=0.0):
        nT, nM, nY = len(self.T_u), len(self.mut_u), len(self.YQ_u)
        # Dense hadronic density grid up to n_cap for exact Maxwell-Legendre transform
        n_scan = np.unique(np.concatenate([
            np.geomspace(1e-4, 0.05, 45),
            np.linspace(0.05, self.n_cap, 111),
        ]))
        x_scan = np.log(n_scan)
        # Precompute Hermite weights for each x_scan point once
        H_idx = np.clip(np.searchsorted(self.H.ln_nb, x_scan) - 1, 0, len(self.H.nb) - 2)
        h_arr = self.H.dx_arr[H_idx]
        t_arr = (x_scan - self.H.ln_nb[H_idx]) / h_arr
        H00 = (1.0 + 2.0 * t_arr) * (1.0 - t_arr) ** 2
        H10 = t_arr * (1.0 - t_arr) ** 2 * h_arr
        H01 = t_arr ** 2 * (3.0 - 2.0 * t_arr)
        H11 = t_arr ** 2 * (t_arr - 1.0) * h_arr

        # Vectorized evaluation of P_H^quad(T_u, mut_u, YQ_u)
        P_H_tab = np.zeros((nT, nM, nY))
        unique_nodes = np.unique(np.r_[H_idx, H_idx + 1])
        f_node = np.empty((len(self.H.nb), nT, nY))
        p_node = np.empty((len(self.H.nb), nT, nY))
        YQ_cl = np.clip(self.YQ_u, self.H.yq[0], self.H.yq[-1])
        for j in unique_nodes:
            f_node[j] = self.H._f_spl[j](self.T_u, YQ_cl)
            p_node[j] = self.H._p_spl[j](self.T_u, YQ_cl)

        # Evaluate cap node (n_cap) directly
        x_cap = np.log(self.n_cap)
        ic = int(np.clip(np.searchsorted(self.H.ln_nb, x_cap) - 1, 0, len(self.H.nb) - 2))
        hc = self.H.dx_arr[ic]; tc = (x_cap - self.H.ln_nb[ic]) / hc
        cH00 = (1.0 + 2.0 * tc) * (1.0 - tc) ** 2
        cH10 = tc * (1.0 - tc) ** 2 * hc
        cH01 = tc ** 2 * (3.0 - 2.0 * tc)
        cH11 = tc ** 2 * (tc - 1.0) * hc
        dcH00 = (6.0 * tc * tc - 6.0 * tc) / hc
        dcH10 = (3.0 * tc * tc - 4.0 * tc + 1.0)
        dcH01 = (-6.0 * tc * tc + 6.0 * tc) / hc
        dcH11 = (3.0 * tc * tc - 2.0 * tc)
        fc0 = self.H._f_spl[ic](self.T_u, YQ_cl); fc1 = self.H._f_spl[ic + 1](self.T_u, YQ_cl)
        pc0 = self.H._p_spl[ic](self.T_u, YQ_cl); pc1 = self.H._p_spl[ic + 1](self.T_u, YQ_cl)
        f_cap = cH00 * fc0 + cH10 * pc0 + cH01 * fc1 + cH11 * pc1
        fx_cap = dcH00 * fc0 + dcH10 * pc0 + dcH01 * fc1 + dcH11 * pc1
        P_cap = self.n_cap * fx_cap
        mut_cap = f_cap + fx_cap

        for iT in range(nT):
            for iY in range(nY):
                f_n = (H00 * f_node[H_idx, iT, iY] + H10 * p_node[H_idx, iT, iY]
                       + H01 * f_node[H_idx + 1, iT, iY] + H11 * p_node[H_idx + 1, iT, iY])
                F_n = n_scan * f_n
                # Exact Legendre-Maxwell envelope on [1e-4, n_cap]
                P_env = np.max(self.mut_u[:, None] * n_scan[None, :] - F_n[None, :], axis=1)
                dm = self.mut_u - mut_cap[iT, iY]
                P_q = P_cap[iT, iY] + self.n_cap * dm + 0.5 * self.chi_cap * dm * dm
                P_H_tab[iT, :, iY] = np.where(dm <= 0.0, P_env, np.maximum(P_env, P_q))

        # Smooth hadronic liquid-gas kink gently in mu_tilde only if requested
        if sig_H_m > 0.0:
            P_H_tab = gaussian_filter1d(P_H_tab, sigma=sig_H_m / 10.0, axis=1, mode="nearest")
        # Enforce exact P_H >= 0 floor (vacuum at T=0)
        P_H_tab = np.maximum(P_H_tab, 0.0)

        # Quark potential on exact same (T_u, mut_u, YQ_u) grid, with C^1 convex tangent continuation for mut < 920
        P_Q_tab = np.empty((nT, nM, nY))
        m_ge = self.mut_u >= self.Q.mut_grid[0]
        idx_ge = np.where(m_ge)[0]
        P_Q_tab[:, idx_ge, :] = self.Q.PQ_u[:, :, :]
        # Exact C^1 convex quadratic continuation for mut < 920 (slope dP_Q/dmut -> 0 at mut=0, P_Q >= 0)
        P0_q = self.Q.PQ_u[:, 0:1, :]
        n0_q = np.maximum((self.Q.PQ_u[:, 1:2, :] - self.Q.PQ_u[:, 0:1, :]) / (self.Q.mut_grid[1] - self.Q.mut_grid[0]), 0.0)
        m0 = self.Q.mut_grid[0]
        m_lo = self.mut_u[None, ~m_ge, None]
        P_Q_tab[:, ~m_ge, :] = np.maximum(0.0, P0_q - 0.5 * n0_q * m0 * (1.0 - (m_lo / m0) ** 2))

        # Single scalar LSE potential
        sp = self.sigma_P
        a = P_H_tab / sp
        b = (P_Q_tab - self.Delta_B) / sp
        mx = np.maximum(a, b)
        self.P_H_tab = P_H_tab
        self.P_Q_tab = P_Q_tab
        self.P_cross_tab = sp * (mx + np.log(np.exp(a - mx) + np.exp(b - mx)))
        self._nB_cross_tab = np.gradient(self.P_cross_tab, self.mut_u, axis=1)
        self.wQ_tab = 1.0 / (1.0 + np.exp(np.clip(a - b, -50.0, 50.0)))
        self._spl_Pcross = RegularGridInterpolator(
            (self.T_u, self.mut_u, self.YQ_u), self.P_cross_tab,
            method="cubic", bounds_error=False, fill_value=None
        )
        self._spl_wQ = RegularGridInterpolator(
            (self.T_u, self.mut_u, self.YQ_u), self.wQ_tab,
            method="linear", bounds_error=False, fill_value=None
        )
        # Small cache for exact low-density Togashi fallback
        self._hcache = {}

    def wQ_val(self, T, mut, YQ):
        return float(np.clip(self._spl_wQ((float(np.clip(T, 0.0, 100.0)),
                                           float(np.clip(mut, self.mut_u[0] + 0.5, self.mut_u[-1] - 0.5)),
                                           float(np.clip(YQ, 0.00, 0.65)))), 0.0, 1.0))

    def P_H_val(self, T, mut, YQ):
        iT = float(np.clip(T, 0.0, 100.0)); im = float(np.clip(mut, self.mut_u[0], self.mut_u[-1])); iY = float(np.clip(YQ, 0.0, 0.65))
        if not hasattr(self, "_spl_PH"):
            self._spl_PH = RegularGridInterpolator((self.T_u, self.mut_u, self.YQ_u), self.P_H_tab, method="cubic", bounds_error=False, fill_value=None)
        return float(self._spl_PH((iT, im, iY)))

    def P_Q_shifted_val(self, T, mut, YQ):
        iT = float(np.clip(T, 0.0, 100.0)); im = float(np.clip(mut, self.mut_u[0], self.mut_u[-1])); iY = float(np.clip(YQ, 0.0, 0.65))
        if not hasattr(self, "_spl_PQ"):
            self._spl_PQ = RegularGridInterpolator((self.T_u, self.mut_u, self.YQ_u), self.P_Q_tab - self.Delta_B, method="cubic", bounds_error=False, fill_value=None)
        return float(self._spl_PQ((iT, im, iY)))

    def P_core(self, T, mut, YQ):
        return float(self._spl_Pcross((float(np.clip(T, 0.0, 100.0)),
                                       float(np.clip(mut, self.mut_u[0] + 0.5, self.mut_u[-1] - 0.5)),
                                       float(np.clip(YQ, 0.00, 0.65)))))

    def P_core_direct(self, T, mut, YQ):
        """Pointwise direct LSE evaluation (used to verify cubic-table accuracy)."""
        T = float(np.clip(T, 0.0, 100.0))
        YQ = float(np.clip(YQ, 0.00, 0.65))
        Yq = max(YQ, 0.01)
        h0 = self.H.thermo(self.n_cap, T, Yq)
        if mut <= h0["mu_tilde"]:
            h_lo = self.H.thermo(1e-4, T, Yq)
            p1 = h_lo["P"] if mut <= h_lo["mu_tilde"] else self.H.invert_mu_tilde(mut, T, Yq, n_lo=1e-4, n_hi=self.n_cap * 1.05)["P"]
        else:
            dm = mut - h0["mu_tilde"]
            p1 = h0["P"] + self.n_cap * dm + 0.5 * self.chi_cap * dm * dm
        p2 = self.Q.P_val(T, mut, YQ) - self.Delta_B
        sp = self.sigma_P
        if p1 >= p2:
            return p1 + sp * float(np.log1p(np.exp((p2 - p1) / sp)))
        return p2 + sp * float(np.log1p(np.exp((p1 - p2) / sp)))

    def thermo_core(self, T, mut, YQ, compute_second=True):
        """All derivatives from the single scalar potential P_core(T, mu_tilde, Y_Q)."""
        T = float(np.clip(T, 0.0, 100.0))
        YQ = float(np.clip(YQ, 0.00, 0.65))
        hm = 1.0; hT = 1.0; hY = 0.008
        P0 = self.P_core(T, mut, YQ)
        Pp = self.P_core(T, mut + hm, YQ)
        Pm = self.P_core(T, mut - hm, YQ)
        nB = (Pp - Pm) / (2.0 * hm)
        chi = (Pp - 2.0 * P0 + Pm) / (hm * hm)

        if T <= 1e-4:
            s = 0.0; PTp = PTm = P0; PTT = 0.0; PTm_ = 0.0
        elif T < hT:
            PTp = self.P_core(T + hT, mut, YQ); PTm = self.P_core(0.0, mut, YQ)
            s = (PTp - PTm) / (T + hT)
            PTT = (self.P_core(T + 2.0 * hT, mut, YQ) - 2.0 * self.P_core(T + hT, mut, YQ) + P0) / (hT * hT)
            PTm_ = ((self.P_core(T + hT, mut + hm, YQ) - self.P_core(T + hT, mut - hm, YQ))
                    - (self.P_core(0.0, mut + hm, YQ) - self.P_core(0.0, mut - hm, YQ))) / (2.0 * (T + hT) * hm)
        elif T + hT > 100.0:
            Pm1 = self.P_core(T - hT, mut, YQ); Pm2 = self.P_core(T - 2.0 * hT, mut, YQ)
            s = (3.0 * P0 - 4.0 * Pm1 + Pm2) / (2.0 * hT)
            PTT = (P0 - 2.0 * Pm1 + Pm2) / (hT * hT)
            PTm_ = ((Pp - Pm) - (self.P_core(T - hT, mut + hm, YQ) - self.P_core(T - hT, mut - hm, YQ))) / (2.0 * hT * hm)
        else:
            PTp = self.P_core(T + hT, mut, YQ); PTm = self.P_core(T - hT, mut, YQ)
            s = (PTp - PTm) / (2.0 * hT)
            PTT = (PTp - 2.0 * P0 + PTm) / (hT * hT)
            PTm_ = (self.P_core(T + hT, mut + hm, YQ) - self.P_core(T + hT, mut - hm, YQ)
                    - self.P_core(T - hT, mut + hm, YQ) + self.P_core(T - hT, mut - hm, YQ)) / (4.0 * hT * hm)

        # Smooth Y_Q derivative: shrinking centered stencil near boundaries (exact C^0 at Y_Q=hY
        # and Y_Q=0.65-hY, bit-for-bit identical to centered hY=0.008 on [0.008, 0.642]).
        h0 = 1e-4
        if YQ <= h0:
            P1 = self.P_core(T, mut, YQ + h0)
            P2 = self.P_core(T, mut, YQ + 2.0 * h0)
            dPdY = (-3.0 * P0 + 4.0 * P1 - P2) / (2.0 * h0)
            PYY = (P2 - 2.0 * P1 + P0) / (h0 * h0)
            PmY = ((self.P_core(T, mut + hm, YQ + h0) - self.P_core(T, mut - hm, YQ + h0)) - (Pp - Pm)) / (2.0 * hm * h0)
        elif YQ >= 0.65 - h0:
            P1 = self.P_core(T, mut, YQ - h0)
            P2 = self.P_core(T, mut, YQ - 2.0 * h0)
            dPdY = (3.0 * P0 - 4.0 * P1 + P2) / (2.0 * h0)
            PYY = (P0 - 2.0 * P1 + P2) / (h0 * h0)
            PmY = ((Pp - Pm) - (self.P_core(T, mut + hm, YQ - h0) - self.P_core(T, mut - hm, YQ - h0))) / (2.0 * hm * h0)
        else:
            hy = min(hY, YQ, 0.65 - YQ)
            PYp = self.P_core(T, mut, YQ + hy)
            PYm = self.P_core(T, mut, YQ - hy)
            dPdY = (PYp - PYm) / (2.0 * hy)
            PYY = (PYp - 2.0 * P0 + PYm) / (hy * hy)
            PmY = (self.P_core(T, mut + hm, YQ + hy) - self.P_core(T, mut - hm, YQ + hy)
                   - self.P_core(T, mut + hm, YQ - hy) + self.P_core(T, mut - hm, YQ - hy)) / (4.0 * hm * hy)

        muQ = -dPdY / nB if nB > 1e-8 else 0.0
        muB = mut - YQ * muQ
        eps = -P0 + T * s + mut * nB
        F = eps - T * s
        out = dict(P=P0, nB=nB, s=s, eps=eps, F=F, mu_tilde=mut, mu_B=muB, mu_Q=muQ, chi_tilde=chi, w_Q=self.wQ_val(T, mut, YQ), T=T, YQ=YQ)

        if compute_second:
            ds_dT_V = PTT - (PTm_**2 / chi if chi > 1e-12 else 0.0)
            C_V = T * ds_dT_V
            dmuQ_dY = -(PYY - (PmY**2 / chi if chi > 1e-12 else 0.0)) / nB if nB > 1e-8 else 0.0
            sh = s / nB if nB > 1e-8 else 0.0
            if T > 1e-4 and ds_dT_V > 1e-12 and chi > 1e-12:
                dT_dn_s = (sh - PTm_ / chi) / ds_dT_V
                dP_dn_s = (nB / chi) + (s - nB * PTm_ / chi) * dT_dn_s
                cs2 = dP_dn_s / ((eps + P0) / nB)
            else:
                cs2 = (nB / chi) / ((eps + P0) / nB) if chi > 1e-12 else 0.0
            out.update(C_V=C_V, ds_dT_V=ds_dT_V, dmuQ_dY=dmuQ_dY, cs2=cs2,
                       PTT=PTT, PTm=PTm_, PYY=PYY, PmY=PmY)
        return out

    def _core_at_nB(self, nB, T, YQ, compute_second=True):
        """Evaluate baryon+quark core at (nB, T, YQ) in two domains switched at n_B = 0.12 fm^-3 (0.75 n_0):
        pure Togashi Helmholtz potential for n_B < 0.12 fm^-3, and LSE grand-canonical potential P_cross
        for n_B >= 0.12 fm^-3 (no free-energy or pressure matching across the 0.12 fm^-3 switch)."""
        if nB < 0.12:
            h = self.H.thermo(nB, T, max(YQ, 0.01))
            out = dict(P=h["P"], nB=nB, s=h["s"], eps=h["eps"], F=h["F"],
                       mu_tilde=h["mu_tilde"], mu_B=h["mu_B"], mu_Q=h["mu_Q"],
                       chi_tilde=h["chi_tilde"], dmuQ_dY=h["dmuQ_dY"], w_Q=0.0, T=T, YQ=max(YQ, 0.01))
            if compute_second:
                out.update(C_V=T * h["ds_dT"], ds_dT_V=h["ds_dT"],
                           PTT=h["ds_dT"], PTm=h["dP_dT"], dmut_dn=h["dmut_dn"],
                           fT=h["fT"], fTx=h["fTx"],
                           cs2=(nB * h["dmut_dn"] + (h["dP_dT"] * (h["s"]/nB + h["fT"] + h["fTx"]) / h["ds_dT"]
                                if (T > 0.25 and h["ds_dT"] > 1e-12) else 0.0)) / ((h["eps"] + h["P"]) / nB),
                           _pure_H=True)
            return out

        def g(mut):
            return (self.P_core(T, mut + 1.0, YQ) - self.P_core(T, mut - 1.0, YQ)) * 0.5 - nB

        # Fast local bracket from tabulated nB_cross_tab before falling back to full [602, 2340]
        Tc = float(np.clip(T, 0.0, 100.0))
        Yc = float(np.clip(YQ, 0.0, 0.65))
        iT = int(np.clip(np.searchsorted(self.T_u, Tc) - 1, 0, len(self.T_u) - 2))
        tT = (Tc - self.T_u[iT]) / (self.T_u[iT + 1] - self.T_u[iT])
        iY = int(np.clip(np.searchsorted(self.YQ_u, Yc) - 1, 0, len(self.YQ_u) - 2))
        tY = (Yc - self.YQ_u[iY]) / (self.YQ_u[iY + 1] - self.YQ_u[iY])
        nb_prof = ((1.0 - tT) * (1.0 - tY) * self._nB_cross_tab[iT, :, iY]
                   + tT * (1.0 - tY) * self._nB_cross_tab[iT + 1, :, iY]
                   + (1.0 - tT) * tY * self._nB_cross_tab[iT, :, iY + 1]
                   + tT * tY * self._nB_cross_tab[iT + 1, :, iY + 1])
        idx = int(np.clip(np.searchsorted(np.maximum.accumulate(nb_prof), nB), 1, len(self.mut_u) - 2))
        m_est = float(self.mut_u[idx])
        mut = None
        for half in (25.0, 80.0, 250.0):
            a = max(602.0, m_est - half)
            b = min(2340.0, m_est + half)
            if g(a) <= 0.0 <= g(b):
                mut = brentq(g, a, b, xtol=1e-9, rtol=1e-10)
                break
        if mut is None:
            a, b = 602.0, 2340.0
            ga, gb = g(a), g(b)
            if ga > 0:
                mut = a
            elif gb < 0:
                mut = b
            else:
                mut = brentq(g, a, b, xtol=1e-9, rtol=1e-10)
        out = self.thermo_core(T, mut, YQ, compute_second=compute_second)
        out["_pure_H"] = False
        return out

    def state_with_leptons(self, nB, T, Ye, compute_second=True):
        core = self._core_at_nB(nB, T, Ye, compute_second=compute_second)
        lep = helmholtz_electron_photon(nB * Ye, T)
        P = core["P"] + lep["P"]; eps = core["eps"] + lep["eps"]
        s = core["s"] + lep["s"]; F = core["F"] + lep["F"]
        res = {k: v for k, v in core.items() if not k.startswith("_")}
        res.update(P=P, eps=eps, s=s, F=F, P_core=core["P"], eps_core=core["eps"],
                   s_core=core["s"], mu_e=lep["mu_e"], mu_L=core["mu_Q"] + lep["mu_e"], Ye=Ye)
        if compute_second:
            hn = 1e-3 * nB
            lep_np = helmholtz_electron_photon((nB + hn) * Ye, T)
            lep_nm = helmholtz_electron_photon((nB - hn) * Ye, T)
            dPL_dn = (lep_np["P"] - lep_nm["P"]) / (2.0 * hn)
            if core.get("_pure_H", False):
                dP_dn_tot = nB * core["dmut_dn"] + dPL_dn
                if T > 0.25:
                    hT = 0.5
                    lep_Tp = helmholtz_electron_photon(nB * Ye, T + hT)
                    lep_Tm = helmholtz_electron_photon(nB * Ye, max(T - hT, 0.0))
                    dT_ = (T + hT) - max(T - hT, 0.0)
                    ds_dT_tot = core["ds_dT_V"] + (lep_Tp["s"] - lep_Tm["s"]) / dT_
                    dP_dT_tot = core["PTm"] + (lep_Tp["P"] - lep_Tm["P"]) / dT_
                    ds_dn_tot = (-core["fT"] - core["fTx"]) + (lep_np["s"] - lep_nm["s"]) / (2.0 * hn)
                    dT_dn_s = (s / nB - ds_dn_tot) / ds_dT_tot if ds_dT_tot > 1e-12 else 0.0
                    res["C_V"] = T * ds_dT_tot
                    res["cs2"] = (dP_dn_tot + dP_dT_tot * dT_dn_s) / ((eps + P) / nB)
                else:
                    res["cs2"] = dP_dn_tot / ((eps + P) / nB)
            elif T > 0.25:
                hT = 0.5
                lep_Tp = helmholtz_electron_photon(nB * Ye, T + hT)
                lep_Tm = helmholtz_electron_photon(nB * Ye, max(T - hT, 0.0))
                dT_ = (T + hT) - max(T - hT, 0.0)
                ds_dT_tot = core["ds_dT_V"] + (lep_Tp["s"] - lep_Tm["s"]) / dT_
                dP_dT_tot = (core["s"] - nB * core["PTm"] / core["chi_tilde"]) + (lep_Tp["P"] - lep_Tm["P"]) / dT_
                dP_dn_tot = (nB / core["chi_tilde"]) + dPL_dn
                ds_dn_tot = (core["PTm"] / core["chi_tilde"]) + (lep_np["s"] - lep_nm["s"]) / (2.0 * hn)
                dT_dn_s = (s / nB - ds_dn_tot) / ds_dT_tot if ds_dT_tot > 1e-12 else 0.0
                res["C_V"] = T * ds_dT_tot
                res["cs2"] = (dP_dn_tot + dP_dT_tot * dT_dn_s) / ((eps + P) / nB)
            else:
                res["cs2"] = ((nB / core["chi_tilde"]) + dPL_dn) / ((eps + P) / nB)
        return res

    def beta_eq(self, nB, T, include_muons=False, Y_L=None, compute_second=True):
        """Solve charge neutrality and beta equilibrium by multi-bracket root scanning and
        total Helmholtz free-energy minimization (no silent non-neutral endpoint fallback)."""
        if Y_L is None:
            yq_lo = 0.01 if nB < 0.12 else 0.00
            yq_hi = 0.60

            def res(YQ):
                c = self._core_at_nB(nB, T, YQ, compute_second=False)
                mu_l = -c["mu_Q"]
                if T <= 1e-3 and mu_l <= ME:
                    return -nB * YQ
                _, ne, _, _ = fermion_thermo(T, mu_l, ME, 2.0)
                nmu = fermion_thermo(T, mu_l, MMU, 2.0)[1] if include_muons else 0.0
                return (ne + nmu) - nB * YQ

            def eval_candidate(YQ_c, c_sec=False):
                core = self._core_at_nB(nB, T, YQ_c, compute_second=c_sec)
                mu_l = -core["mu_Q"]
                # Exact charge-neutral CFL boundary at Y_Q=0: when mu_Q(0+) >= 0 (or -mu_Q(0+) <= m_e
                # at T=0), 0 lies in the CFL subdifferential [mu_Q(0-), mu_Q(0+)], so mu_Q = mu_e = 0
                # with neutral thermal e+- (and mu+-) pairs (n_e = n_mu = 0 = n_B * Y_Q).
                is_cfl_neutral = (YQ_c <= 1e-12) and (core["mu_Q"] >= 0.0 or (T <= 1e-3 and mu_l <= ME))
                if is_cfl_neutral:
                    mu_l_out = 0.0
                    mu_Q_out = 0.0
                else:
                    mu_l_out = mu_l
                    mu_Q_out = core["mu_Q"]
                Pe, ne, se, ee = fermion_thermo(T, mu_l_out, ME, 2.0)
                Pm, nm, sm, em = fermion_thermo(T, mu_l_out, MMU, 2.0) if include_muons else (0.0, 0.0, 0.0, 0.0)
                Pg, sg, eg = photon_thermo(T)
                F_tot = core["F"] + (ee - T * se) + (em - T * sm) + (eg - T * sg)
                dq = abs((ne + nm) / nB - YQ_c)
                return F_tot, dq, core, mu_l_out, mu_Q_out, (Pe, ne, se, ee), (Pm, nm, sm, em), (Pg, sg, eg)

            y_grid = np.unique(np.concatenate([
                [yq_lo],
                [y for y in (0.005, 0.015, 0.03, 0.06, 0.10, 0.18, 0.30, 0.45, yq_hi) if y > yq_lo],
            ]))
            r_vals = [res(float(y)) for y in y_grid]
            roots = []
            if yq_lo == 0.0:
                c0 = self._core_at_nB(nB, T, 0.0, compute_second=False)
                if c0["mu_Q"] >= 0.0 or (T <= 1e-3 and -c0["mu_Q"] <= ME):
                    roots.append(0.0)
            for i in range(len(y_grid) - 1):
                r0, r1 = r_vals[i], r_vals[i + 1]
                if abs(r0) <= 1e-12 * nB:
                    roots.append(float(y_grid[i]))
                elif r0 * r1 < 0.0:
                    roots.append(float(brentq(res, float(y_grid[i]), float(y_grid[i + 1]), xtol=1e-10, rtol=1e-11)))
            if abs(r_vals[-1]) <= 1e-12 * nB:
                roots.append(float(y_grid[-1]))

            uniq_roots = []
            for yr in sorted(roots):
                if not uniq_roots or abs(yr - uniq_roots[-1]) > 1e-6:
                    uniq_roots.append(yr)

            best = None
            for yr in uniq_roots:
                cand = eval_candidate(yr, c_sec=False)
                if cand[1] <= 1e-5 and (best is None or cand[0] < best[0]):
                    best = (cand[0], yr)
            if best is None:
                y_fine = np.linspace(yq_lo, yq_hi, 241)
                rf = [res(float(y)) for y in y_fine]
                for i in range(len(y_fine) - 1):
                    if rf[i] * rf[i + 1] <= 0.0:
                        yr = float(brentq(res, float(y_fine[i]), float(y_fine[i + 1]), xtol=1e-10, rtol=1e-11))
                        cand = eval_candidate(yr, c_sec=False)
                        if cand[1] <= 1e-5 and (best is None or cand[0] < best[0]):
                            best = (cand[0], yr)
            if best is None:
                raise RuntimeError(f"beta_eq failed to find charge-neutral root at nB={nB}, T={T}, include_muons={include_muons}")

            YQ_b = best[1]
            _, _, core, mu_l_out, mu_Q_out, (Pe, ne, se, ee), (Pm, nm, sm, em), (Pg, sg, eg) = eval_candidate(YQ_b, c_sec=compute_second)
            return dict(P=core["P"] + Pe + Pm + Pg, eps=core["eps"] + ee + em + eg,
                        s=core["s"] + se + sm + sg, nB=nB, T=T, YQ=YQ_b, Ye=ne / nB, Ymu=nm / nB, Ynu=0.0,
                        mu_B=core["mu_B"], mu_Q=mu_Q_out, mu_e=mu_l_out, mu_nu=0.0,
                        cs2=core.get("cs2", np.nan), C_V=core.get("C_V", np.nan),
                        mu_tilde=core["mu_tilde"], w_Q=core.get("w_Q", 0.0))
        else:
            y_lo = 0.01
            y_hi = min(0.64, Y_L + 0.25)

            def res(YQ):
                Ynu = Y_L - YQ
                mu_nu = solve_mu_for_n(T, Ynu * nB, 0.0, g=1.0)
                mu_e = solve_mu_for_n(T, YQ * nB, ME, g=2.0)
                c = self._core_at_nB(nB, T, YQ, compute_second=False)
                return (c["mu_Q"] + mu_e) - mu_nu

            y_grid = np.linspace(y_lo, y_hi, 12)
            r_vals = [res(float(y)) for y in y_grid]
            roots = []
            for i in range(len(y_grid) - 1):
                if r_vals[i] * r_vals[i + 1] <= 0.0:
                    roots.append(float(brentq(res, float(y_grid[i]), float(y_grid[i + 1]), xtol=1e-10, rtol=1e-11)))
            if not roots:
                y_fine = np.linspace(y_lo, y_hi, 121)
                rf = [res(float(y)) for y in y_fine]
                for i in range(len(y_fine) - 1):
                    if rf[i] * rf[i + 1] <= 0.0:
                        roots.append(float(brentq(res, float(y_fine[i]), float(y_fine[i + 1]), xtol=1e-10, rtol=1e-11)))
            if not roots:
                raise RuntimeError(f"beta_eq(Y_L={Y_L}) failed to find equilibrium root at nB={nB}, T={T}")

            best = None
            for yr in roots:
                Ynu = Y_L - yr
                mu_nu = solve_mu_for_n(T, Ynu * nB, 0.0, g=1.0)
                mu_e = solve_mu_for_n(T, yr * nB, ME, g=2.0)
                core = self._core_at_nB(nB, T, yr, compute_second=False)
                Pe, ne, se, ee = fermion_thermo(T, mu_e, ME, 2.0)
                Pnu, nnu, snu, enu = neutrino_thermo(T, mu_nu)
                F_tot = core["F"] + (ee - T * se) + (enu - T * snu)
                if best is None or F_tot < best[0]:
                    best = (F_tot, yr)

            YQ_b = best[1]
            Ynu_b = Y_L - YQ_b
            mu_nu = solve_mu_for_n(T, Ynu_b * nB, 0.0, g=1.0)
            mu_e = solve_mu_for_n(T, YQ_b * nB, ME, g=2.0)
            core = self._core_at_nB(nB, T, YQ_b, compute_second=compute_second)
            Pe, ne, se, ee = fermion_thermo(T, mu_e, ME, 2.0)
            Pnu, nnu, snu, enu = neutrino_thermo(T, mu_nu)
            Pg, sg, eg = photon_thermo(T)
            return dict(P=core["P"] + Pe + Pnu + Pg, eps=core["eps"] + ee + enu + eg,
                        s=core["s"] + se + snu + sg, nB=nB, T=T, YQ=YQ_b, Ye=ne / nB, Ymu=0.0, Ynu=nnu / nB,
                        mu_B=core["mu_B"], mu_Q=core["mu_Q"], mu_e=mu_e, mu_nu=mu_nu,
                        cs2=core.get("cs2", np.nan), C_V=core.get("C_V", np.nan),
                        mu_tilde=core["mu_tilde"], w_Q=core.get("w_Q", 0.0))
