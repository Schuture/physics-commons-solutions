#!/usr/bin/env python3
"""
PC-012109: Does Chemical Freeze-Out Separate from the QCD Chiral Crossover?
           Strangeness-Proxy Validity & Electric-Charge Prescription Audit

Self-contained, offline-reproducible analysis pipeline covering:
  0. Exact analytic Stefan-Boltzmann limits (mu_Q=0 and n_Q=0.4 n_B), HRG Bessel
     truncation convergence (K_max = 5, 10, 20, 40), QvdW analytic derivative checks,
     chiral-model momentum-quadrature convergence (N_p = 60, 100, 160, 240), and
     real- and imaginary-mu_B variational/thermodynamic audits (including vector coupling).
  1. Exact quantum HRG, EV-HRG, and QvdW-HRG audit across four verified hadron tables
     (Thermal-FIST PDG2020 & PDG2025, HotQCD PDGHRG2020 & QMHRG2020), quantifying
     hadron-spectrum sensitivity, baryon-repulsion non-monotonicity of mu_S/mu_B(T),
     electric-charge shifts (mu_Q=0 vs n_Q=0.4 n_B), imaginary-mu_B Ideal HRG curvatures,
     the Lysenko et al. (2025) constant energy-per-particle freeze-out curve, and a
     converged arctan-mapped Breit-Wigner finite-width sensitivity check.
  2. Six-model (2+1)-flavor chiral model suite (PQM+PS with LFKRS13 Polyakov
     potential, matter-backreacted SPW07 T_0(mu_B), and PNJL with RTW05 Polyakov
     potential + flavor-diagonal and flavor-singlet vector repulsion g_V), plus a
     lattice-T_c(0)-calibrated PQM500+PS(gVs) cross-check, audited identically from
     imaginary mu_B/T in [0, i*2.75] through real mu_B in [0, 650] MeV:
     - Exact chiral susceptibility peak T_chi(mu_B) and thermal inflection peak T_inf(mu_B),
     - Exact mu_B^2=0 contour curvatures (kappa_2), O(mu_B^2) drift decomposition,
       and exact proxy contours T_{mu_S/mu_B}(mu_B) and T_{chi_2^S}(mu_B),
     - Exact electric-charge shifts Delta T_Q(mu_B) and Delta(mu_S/mu_B)_Q(mu_B).
  3. Published crossover vs. freeze-out separation table Delta T(mu_B) (350-550 MeV)
     with combined crossover and freeze-out uncertainties, comparing continuum fRG
     (2603.13455 + HIC shift), lattice QCD (2002.02821), and PQM500+PS-LFKRS against
     Andronic (2018), Cleymans (2006), Lysenko (2025), and Lu et al. (2026) STAR BES-I/II
     freeze-out curves, plus exact three-term decomposition of the mu_S/mu_B drop.
  4. Publication-grade diagnostic figures in figures/.

Usage (single-command offline reproduction, 1 CPU core):
  PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W always run_analysis.py
"""
import os
import json
import time
import pathlib
import numpy as np
from numba import njit
from scipy.special import kve
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR / "data"
FIG_DIR = SCRIPT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

HBARC = 197.3269804  # MeV * fm


# ==============================================================================
# PART 1: EXACT QUANTUM HRG, EV-HRG, AND QvdW-HRG ENGINE
# ==============================================================================
def load_thermal_fist(path):
    """Load Thermal-FIST list.dat (particles only) and add C-conjugate antiparticles."""
    masses, degs, stats, Bs, Qs, Ss = [], [], [], [], [], []
    for line in pathlib.Path(path).read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        p = s.split()
        m = float(p[3]) * 1000.0  # GeV -> MeV
        g = int(p[4])
        if g <= 0:
            continue
        eta = 1 if int(p[5]) == -1 else -1  # +1 boson, -1 fermion
        B, Q, S, C = int(p[6]), int(p[7]), int(p[8]), int(p[9])
        if C != 0:
            continue
        masses.append(m); degs.append(g); stats.append(eta)
        Bs.append(B); Qs.append(Q); Ss.append(S)
        if B != 0 or Q != 0 or S != 0:
            masses.append(m); degs.append(g); stats.append(eta)
            Bs.append(-B); Qs.append(-Q); Ss.append(-S)
    return {
        "m": np.array(masses, dtype=np.float64),
        "g": np.array(degs, dtype=np.float64),
        "eta": np.array(stats, dtype=np.float64),
        "B": np.array(Bs, dtype=np.float64),
        "Q": np.array(Qs, dtype=np.float64),
        "S": np.array(Ss, dtype=np.float64),
    }


def load_thermal_fist_bw(path, mode="eBW_full", n_q=24):
    """
    Load Thermal-FIST list.dat with finite Breit-Wigner resonance widths from packaged
    width/threshold columns using exact Lorentzian angle mapping
    m^2 = m0^2 + m0 * Gamma * tan(theta) so the sharp peak is resolved analytically.
    """
    masses, degs, stats, Bs, Qs, Ss = [], [], [], [], [], []
    xg, wg = np.polynomial.legendre.leggauss(n_q)
    for line in pathlib.Path(path).read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        p = s.split()
        m0 = float(p[3]) * 1000.0
        g = int(p[4])
        if g <= 0:
            continue
        eta = 1 if int(p[5]) == -1 else -1
        B, Q, S, C = int(p[6]), int(p[7]), int(p[8]), int(p[9])
        if C != 0:
            continue
        gam = float(p[12]) * 1000.0
        mthr = float(p[13]) * 1000.0
        if gam < 1.0 or mthr >= m0:
            ms, ws = [m0], [1.0]
        else:
            mlo = max(mthr + 1e-3, m0 - 2.0 * gam) if "2G" in mode else (mthr + 1e-3)
            mhi = m0 + 2.0 * gam if "2G" in mode else (m0 + 6.0 * gam)
            th_lo = np.arctan((mlo ** 2 - m0 ** 2) / (m0 * gam))
            th_hi = np.arctan((mhi ** 2 - m0 ** 2) / (m0 * gam))
            ths = 0.5 * (th_hi - th_lo) * xg + 0.5 * (th_hi + th_lo)
            dth = 0.5 * (th_hi - th_lo) * wg
            m2 = np.maximum(mthr ** 2 + 1e-6, m0 ** 2 + m0 * gam * np.tan(ths))
            ms = np.sqrt(m2)
            if "eBW" in mode:
                fac_g = np.sqrt(np.maximum(0.0, (m2 - mthr ** 2) / (m0 ** 2 - mthr ** 2)))
                gam_m = gam * fac_g
                ws = fac_g * (((m2 - m0 ** 2) ** 2 + (m0 * gam) ** 2) /
                              ((m2 - m0 ** 2) ** 2 + (m0 * gam_m) ** 2)) * dth
            else:
                ws = dth.copy()
            ws = ws / np.sum(ws)
        for m_q, w_q in zip(ms, ws):
            masses.append(m_q); degs.append(g * w_q); stats.append(eta)
            Bs.append(B); Qs.append(Q); Ss.append(S)
            if B != 0 or Q != 0 or S != 0:
                masses.append(m_q); degs.append(g * w_q); stats.append(eta)
                Bs.append(-B); Qs.append(-Q); Ss.append(-S)
    return {
        "m": np.array(masses, dtype=np.float64),
        "g": np.array(degs, dtype=np.float64),
        "eta": np.array(stats, dtype=np.float64),
        "B": np.array(Bs, dtype=np.float64),
        "Q": np.array(Qs, dtype=np.float64),
        "S": np.array(Ss, dtype=np.float64),
    }


def load_hotqcd(path):
    """Load HotQCD HRG table (particles + antiparticles already included)."""
    masses, degs, stats, Bs, Qs, Ss = [], [], [], [], [], []
    for line in pathlib.Path(path).read_text().splitlines():
        s = line.split("%")[0].strip()
        if not s or s.startswith("#"):
            continue
        p = s.split()
        m = float(p[1])  # MeV
        Q, B, S, C = int(p[2]), int(p[3]), int(p[4]), int(p[5])
        g, w = int(p[6]), int(p[7])  # +1 boson, -1 fermion
        if C != 0 or g <= 0:
            continue
        masses.append(m); degs.append(g); stats.append(w)
        Bs.append(B); Qs.append(Q); Ss.append(S)
    return {
        "m": np.array(masses, dtype=np.float64),
        "g": np.array(degs, dtype=np.float64),
        "eta": np.array(stats, dtype=np.float64),
        "B": np.array(Bs, dtype=np.float64),
        "Q": np.array(Qs, dtype=np.float64),
        "S": np.array(Ss, dtype=np.float64),
    }


class QuantumHRG:
    """
    Exact quantum Ideal / Excluded-Volume (EV) / Quantum van der Waals (QvdW) HRG
    (Vovchenko, Gorenstein, Stoecker 2017 arXiv:1609.03975; Lysenko et al. 2025 arXiv:2408.06473).
    Baryon-baryon and antibaryon-antibaryon QvdW interactions with parameters (a, b); mesons ideal.
    """
    def __init__(self, species, a_MeVfm3=0.0, b_fm3=0.0, Kmax=20):
        self.m = species["m"]
        self.g = species["g"]
        self.eta = species["eta"]
        self.B = species["B"]
        self.Q = species["Q"]
        self.S = species["S"]
        self.idx_M = np.where(self.B == 0)[0]
        self.idx_B = np.where(self.B > 0)[0]
        self.idx_aB = np.where(self.B < 0)[0]
        self.a = a_MeVfm3 / (HBARC ** 3)  # MeV^-2
        self.b = b_fm3 / (HBARC ** 3)     # MeV^-3
        self.Kmax = Kmax
        self.ks = np.arange(1, Kmax + 1, dtype=np.float64)[:, None]
        self._bessel_cache = {}

    def _get_bessel(self, T):
        c = self._bessel_cache.get(T)
        if c is None:
            x = self.m[None, :] / T
            kx = self.ks * x
            c = (x, kve(2, kx), kve(1, kx))
            if len(self._bessel_cache) > 64:
                self._bessel_cache.clear()
            self._bessel_cache[T] = c
        return c

    def _id_subset(self, idx, T, mu_vec):
        m = self.m[idx]; g = self.g[idx]; eta = self.eta[idx]
        ks = self.ks
        x_all, k2e_all, k1e_all = self._get_bessel(T)
        x = x_all[:, idx]; k2e = k2e_all[:, idx]; k1e = k1e_all[:, idx]
        sgn = np.where(eta[None, :] > 0, 1.0, (-1.0) ** (ks - 1.0))
        damp = np.exp(np.clip(-ks * ((m - mu_vec)[None, :] / T), -700.0, 500.0))
        w2 = sgn * k2e * damp
        w1 = sgn * k1e * damp
        pref = g * (m ** 2) * (T ** 2) / (2.0 * np.pi ** 2)
        p_i = pref * np.sum(w2 / (ks ** 2), axis=0)
        n_i = (pref / T) * np.sum(w2 / ks, axis=0)
        chi_i = (pref / (T ** 2)) * np.sum(w2, axis=0)
        eps_i = pref * np.sum(3.0 * w2 / (ks ** 2) + x * w1 / ks, axis=0)
        return p_i, n_i, chi_i, eps_i

    def _solve_delta_sector(self, idx, T, mu_base):
        if self.a == 0.0 and self.b == 0.0:
            p_i, n_i, c_i, e_i = self._id_subset(idx, T, mu_base)
            return 0.0, p_i, n_i, c_i, e_i, 1.0, 1.0

        def eval_F(Delta):
            p_i, n_i, c_i, e_i = self._id_subset(idx, T, mu_base + Delta)
            P_id = np.sum(p_i); N_id = np.sum(n_i); C_id = np.sum(c_i)
            denom = 1.0 + self.b * N_id
            F = Delta + self.b * P_id - 2.0 * self.a * (N_id / denom)
            dF = 1.0 + self.b * N_id - 2.0 * self.a * C_id / (denom ** 2)
            return F, dF, p_i, n_i, c_i, e_i, P_id, N_id, C_id

        m_min = np.min(self.m[idx] - mu_base)
        Delta = 0.0
        for _ in range(60):
            F, dF, p_i, n_i, c_i, e_i, P_id, N_id, C_id = eval_F(Delta)
            if abs(F) < 1e-13 * max(1.0, abs(Delta) + T):
                break
            step = -F / dF
            while Delta + step >= m_min - 1.0:
                step *= 0.5
            Delta += step
        else:
            Delta = brentq(lambda d: eval_F(d)[0], -2000.0, m_min - 1.0, xtol=1e-13)
            F, dF, p_i, n_i, c_i, e_i, P_id, N_id, C_id = eval_F(Delta)

        fac = 1.0 / (1.0 + self.b * N_id)
        return Delta, p_i, n_i, c_i, e_i, fac, dF

    def thermo(self, T, muB, muQ=0.0, muS=0.0):
        mu_all = self.B * muB + self.Q * muQ + self.S * muS
        pM, nM, cM, eM = self._id_subset(self.idx_M, T, mu_all[self.idx_M])
        P_M, E_M, N_M = np.sum(pM), np.sum(eM), np.sum(nM)

        def sector(idx):
            Delta, p_i, n_i, c_i, e_i, fac, dF = self._solve_delta_sector(idx, T, mu_all[idx])
            P_id = np.sum(p_i); n_tot = fac * np.sum(n_i)
            P_sec = P_id - self.a * (n_tot ** 2)
            E_sec = fac * np.sum(e_i) - self.a * (n_tot ** 2)
            n_vec = fac * n_i
            qB, qQ, qS = self.B[idx], self.Q[idx], self.S[idx]
            if self.a == 0.0 and self.b == 0.0:
                dn_dB, dn_dQ, dn_dS = c_i * qB, c_i * qQ, c_i * qS
            else:
                w = self.b * n_i - 2.0 * self.a * (fac ** 2) * c_i
                def dvec(q):
                    dD = -np.sum(w * q) / dF
                    dN = np.sum(c_i * (q + dD))
                    return fac * c_i * (q + dD) - (fac ** 2) * self.b * n_i * dN
                dn_dB, dn_dQ, dn_dS = dvec(qB), dvec(qQ), dvec(qS)
            return P_sec, E_sec, n_tot, n_vec, dn_dB, dn_dQ, dn_dS, qB, qQ, qS

        PB, EB, NB, nBv, dBB, dQB, dSB, qBB, qQB, qSB = sector(self.idx_B)
        PaB, EaB, NaB, naBv, dBaB, dQaB, dSaB, qBaB, qQaB, qSaB = sector(self.idx_aB)
        qBM, qQM, qSM = self.B[self.idx_M], self.Q[self.idx_M], self.S[self.idx_M]

        nB = float(np.sum(qBM * nM) + np.sum(qBB * nBv) + np.sum(qBaB * naBv))
        nQ = float(np.sum(qQM * nM) + np.sum(qQB * nBv) + np.sum(qQaB * naBv))
        nS = float(np.sum(qSM * nM) + np.sum(qSB * nBv) + np.sum(qSaB * naBv))

        def chi(qiM, qiB, qiaB, djM, djB, djaB):
            return float((np.sum(qiM * djM) + np.sum(qiB * djB) + np.sum(qiaB * djaB)) / (T ** 2))

        return {
            "P": float(P_M + PB + PaB), "eps": float(E_M + EB + EaB), "n_tot": float(N_M + NB + NaB),
            "nB": nB, "nQ": nQ, "nS": nS,
            "chi2S": chi(qSM, qSB, qSaB, cM * qSM, dSB, dSaB),
            "chi11BS": chi(qBM, qBB, qBaB, cM * qSM, dSB, dSaB),
            "chi11QS": chi(qQM, qQB, qQaB, cM * qSM, dSB, dSaB),
            "chi2B": chi(qBM, qBB, qBaB, cM * qBM, dBB, dBaB),
            "chi11BQ": chi(qBM, qBB, qBaB, cM * qQM, dQB, dQaB),
            "chi2Q": chi(qQM, qQB, qQaB, cM * qQM, dQB, dQaB),
        }

    def solve_neutrality(self, T, muB, mode="muQ0", rQ=0.4):
        if abs(muB) < 1e-12:
            th = self.thermo(T, 0.0, 0.0, 0.0)
            if mode == "muQ0":
                rQ_o, rS_o = 0.0, -th["chi11BS"] / th["chi2S"]
            else:
                A = np.array([
                    [th["chi11QS"], th["chi2S"]],
                    [th["chi2Q"] - rQ * th["chi11BQ"], th["chi11QS"] - rQ * th["chi11BS"]],
                ])
                rQ_o, rS_o = np.linalg.solve(A, np.array([-th["chi11BS"], -(th["chi11BQ"] - rQ * th["chi2B"])]))
            return 0.0, 0.0, float(rQ_o), float(rS_o), th

        if mode == "muQ0":
            muS = 0.25 * muB
            for _ in range(30):
                th = self.thermo(T, muB, 0.0, muS)
                step = -th["nS"] / (th["chi2S"] * T * T)
                muS += np.clip(step, -40.0, 40.0)
                if abs(step) < 1e-12 * max(1.0, abs(muS)):
                    break
            th = self.thermo(T, muB, 0.0, muS)
            return 0.0, float(muS), 0.0, float(muS / muB), th
        else:
            muQ, muS = -0.025 * muB, 0.25 * muB
            for _ in range(40):
                th = self.thermo(T, muB, muQ, muS)
                f1, f2 = th["nS"], th["nQ"] - rQ * th["nB"]
                J = (T * T) * np.array([
                    [th["chi11QS"], th["chi2S"]],
                    [th["chi2Q"] - rQ * th["chi11BQ"], th["chi11QS"] - rQ * th["chi11BS"]],
                ])
                step = -np.linalg.solve(J, np.array([f1, f2]))
                if np.max(np.abs(step)) > 30.0:
                    step *= 30.0 / np.max(np.abs(step))
                muQ += step[0]; muS += step[1]
                if np.max(np.abs(step)) < 1e-12 * max(1.0, abs(muS)):
                    break
            th = self.thermo(T, muB, muQ, muS)
            return float(muQ), float(muS), float(muQ / muB), float(muS / muB), th

    def contour_T_all(self, muB, target, obs="muS_over_muB", mode="muQ0", T_lo=50.0, T_hi=200.0, n_grid=61):
        """Find ALL roots on [T_lo, T_hi] using a fine grid (dT <= 2.5 MeV for default range)."""
        def val(T):
            _, _, _, rS, th = self.solve_neutrality(T, muB, mode=mode)
            if obs == "muS_over_muB":
                return rS - target
            elif obs == "chi2S":
                return th["chi2S"] - target
            else:
                return (th["eps"] / th["n_tot"]) - target
        Ts = np.linspace(T_lo, T_hi, n_grid)
        vs = [val(T) for T in Ts]
        roots = []
        for i in range(len(Ts) - 1):
            if vs[i] * vs[i + 1] <= 0.0:
                rt = float(brentq(val, Ts[i], Ts[i + 1], xtol=1e-7))
                if not roots or abs(rt - roots[-1]) > 1e-4:
                    roots.append(rt)
        return roots

    def contour_T(self, muB, target, obs="muS_over_muB", mode="muQ0", T_lo=50.0, T_hi=200.0, n_grid=61):
        """Find lowest-T root (or return NaN if contour ceases to exist due to non-monotonic turnover)."""
        roots = self.contour_T_all(muB, target, obs=obs, mode=mode, T_lo=T_lo, T_hi=T_hi, n_grid=n_grid)
        return roots[0] if roots else float("nan")

    def imag_thermo_ideal(self, T, thB, thS):
        """Exact quantum Ideal HRG (a=b=0) at imaginary muB = i*thB*T, muS = i*thS*T, muQ = 0."""
        assert self.a == 0.0 and self.b == 0.0, "imag_thermo_ideal is defined for Ideal HRG only"
        x_all, k2e_all, _ = self._get_bessel(T)
        ks = self.ks
        k2_full = k2e_all * np.exp(-ks * x_all)
        sgn = np.where(self.eta[None, :] > 0, 1.0, (-1.0) ** (ks - 1.0))
        q = (self.B * thB + self.S * thS)[None, :]
        pref = (self.g * (self.m ** 2) * (T ** 2) / (2.0 * np.pi ** 2))[None, :]
        dP_dthS = -np.sum(pref * (sgn / ks) * k2_full * self.S[None, :] * np.sin(ks * q))
        d2P_dthS2 = -np.sum(pref * sgn * k2_full * (self.S[None, :] ** 2) * np.cos(ks * q))
        return float(dP_dthS / (T ** 4)), float(-d2P_dthS2 / (T ** 4))

    def solve_neutrality_imag_ideal(self, T, thB):
        """Solve n_S = 0 at imaginary muB = i*thB*T (muQ=0) for Ideal HRG."""
        if abs(thB) < 1e-12:
            _, _, _, rS, th = self.solve_neutrality(T, 0.0, mode="muQ0")
            return rS, th["chi2S"]
        thS = brentq(lambda ts: self.imag_thermo_ideal(T, thB, ts)[0], 0.0, 0.8 * thB, xtol=1e-12)
        _, c2S = self.imag_thermo_ideal(T, thB, thS)
        return float(thS / thB), float(c2S)


# ==============================================================================
# PART 2: NUMBA-ACCELERATED 2+1-FLAVOR CHIRAL MODELS (PQM+PS AND PNJL)
# ==============================================================================
def make_gl_grid(Np, p_scale=500.0):
    x, w = np.polynomial.legendre.leggauss(Np)
    p = p_scale * (1.0 + x) / (1.0 - x)
    dp_dx = 2.0 * p_scale / ((1.0 - x) ** 2)
    wt = w * dp_dx * (p ** 2) / (2.0 * np.pi ** 2)
    return np.ascontiguousarray(p, dtype=np.float64), np.ascontiguousarray(wt, dtype=np.float64)


@njit(cache=True)
def quark_thermo_real(M, mu, T, Phi, Phib, p_arr, wt_arr):
    invT = 1.0 / T
    om = 0.0; sig = 0.0; nf = 0.0; dPhi = 0.0; dPhib = 0.0
    for i in range(p_arr.shape[0]):
        p = p_arr[i]; w = wt_arr[i]
        E = np.sqrt(p * p + M * M)
        zp = (E - mu) * invT
        if zp >= 0.0:
            if zp > 700.0:
                ln_gp = 0.0; fp = 0.0; dgp_P = 0.0; dgp_Pb = 0.0
            else:
                e1 = np.exp(-zp); e2 = e1 * e1; e3 = e2 * e1
                gp = 1.0 + 3.0 * Phi * e1 + 3.0 * Phib * e2 + e3
                ln_gp = np.log(gp); ig = 1.0 / gp
                fp = (Phi * e1 + 2.0 * Phib * e2 + e3) * ig
                dgp_P = e1 * ig; dgp_Pb = e2 * ig
        else:
            if -zp > 700.0:
                ln_gp = -3.0 * zp; fp = 1.0; dgp_P = 0.0; dgp_Pb = 0.0
            else:
                e1 = np.exp(zp); e2 = e1 * e1; e3 = e2 * e1
                gt = 1.0 + 3.0 * Phib * e1 + 3.0 * Phi * e2 + e3
                ln_gp = -3.0 * zp + np.log(gt); ig = 1.0 / gt
                fp = (1.0 + 2.0 * Phib * e1 + Phi * e2) * ig
                dgp_P = e2 * ig; dgp_Pb = e1 * ig

        zm = (E + mu) * invT
        if zm >= 0.0:
            if zm > 700.0:
                ln_gm = 0.0; fm = 0.0; dgm_P = 0.0; dgm_Pb = 0.0
            else:
                e1 = np.exp(-zm); e2 = e1 * e1; e3 = e2 * e1
                gm = 1.0 + 3.0 * Phib * e1 + 3.0 * Phi * e2 + e3
                ln_gm = np.log(gm); ig = 1.0 / gm
                fm = (Phib * e1 + 2.0 * Phi * e2 + e3) * ig
                dgm_P = e2 * ig; dgm_Pb = e1 * ig
        else:
            if -zm > 700.0:
                ln_gm = -3.0 * zm; fm = 1.0; dgm_P = 0.0; dgm_Pb = 0.0
            else:
                e1 = np.exp(zm); e2 = e1 * e1; e3 = e2 * e1
                gt = 1.0 + 3.0 * Phi * e1 + 3.0 * Phib * e2 + e3
                ln_gm = -3.0 * zm + np.log(gt); ig = 1.0 / gt
                fm = (1.0 + 2.0 * Phi * e1 + Phib * e2) * ig
                dgm_P = e1 * ig; dgm_Pb = e2 * ig

        om += w * (ln_gp + ln_gm)
        sig += w * (fp + fm) / E
        nf += w * (fp - fm)
        dPhi += w * (dgp_P + dgm_P)
        dPhib += w * (dgp_Pb + dgm_Pb)
    return -2.0 * T * om, 6.0 * M * sig, 6.0 * nf, -6.0 * T * dPhi, -6.0 * T * dPhib


@njit(cache=True)
def quark_thermo_imag(M, theta, T, rho, phi, p_arr, wt_arr):
    invT = 1.0 / T
    om = 0.0; sig = 0.0; dth = 0.0; drho = 0.0; dphi = 0.0
    c1 = np.cos(theta + phi); s1 = np.sin(theta + phi)
    c2 = np.cos(2.0 * theta - phi); s2 = np.sin(2.0 * theta - phi)
    c3 = np.cos(3.0 * theta); s3 = np.sin(3.0 * theta)
    for i in range(p_arr.shape[0]):
        p = p_arr[i]; w = wt_arr[i]
        E = np.sqrt(p * p + M * M)
        z = E * invT
        if z > 700.0:
            continue
        e1 = np.exp(-z); e2 = e1 * e1; e3 = e2 * e1
        A = 1.0 + 3.0 * rho * e1 * c1 + 3.0 * rho * e2 * c2 + e3 * c3
        B = 3.0 * rho * e1 * s1 + 3.0 * rho * e2 * s2 + e3 * s3
        R2 = A * A + B * B
        invR2 = 1.0 / R2
        Az = -3.0 * rho * e1 * c1 - 6.0 * rho * e2 * c2 - 3.0 * e3 * c3
        Bz = -3.0 * rho * e1 * s1 - 6.0 * rho * e2 * s2 - 3.0 * e3 * s3
        At = -3.0 * rho * e1 * s1 - 6.0 * rho * e2 * s2 - 3.0 * e3 * s3
        Bt =  3.0 * rho * e1 * c1 + 6.0 * rho * e2 * c2 + 3.0 * e3 * c3
        Ar = 3.0 * e1 * c1 + 3.0 * e2 * c2
        Br = 3.0 * e1 * s1 + 3.0 * e2 * s2
        Ap = -3.0 * rho * e1 * s1 + 3.0 * rho * e2 * s2
        Bp =  3.0 * rho * e1 * c1 - 3.0 * rho * e2 * c2
        om += w * np.log(R2)
        sig += w * (A * Az + B * Bz) * invR2 / E
        dth += w * (A * At + B * Bt) * invR2
        drho += w * (A * Ar + B * Br) * invR2
        dphi += w * (A * Ap + B * Bp) * invR2
    return -2.0 * T * om, -4.0 * M * sig, -4.0 * T * dth, -4.0 * T * drho, -4.0 * T * dphi


@njit(cache=True)
def bose_thermo_real(M, mu, T, p_arr, wt_arr):
    invT = 1.0 / T
    om = 0.0; dM2 = 0.0; nf = 0.0
    for i in range(p_arr.shape[0]):
        p = p_arr[i]; w = wt_arr[i]
        E = np.sqrt(p * p + M * M)
        z = (E - mu) * invT
        if z < 1e-6:
            z = 1e-6
        if z < 700.0:
            ez = np.exp(-z)
            om += w * np.log1p(-ez)
            nB = ez / (1.0 - ez)
            dM2 += w * nB / (2.0 * E)
            nf += w * nB
    return T * om, dM2, nf


@njit(cache=True)
def bose_thermo_imag(M, theta, T, p_arr, wt_arr):
    invT = 1.0 / T
    ct = np.cos(theta); st = np.sin(theta)
    om = 0.0; dM2 = 0.0; dth = 0.0
    for i in range(p_arr.shape[0]):
        p = p_arr[i]; w = wt_arr[i]
        E = np.sqrt(p * p + M * M)
        z = E * invT
        if z > 700.0:
            continue
        e = np.exp(-z)
        D = 1.0 - 2.0 * e * ct + e * e
        if D < 1e-14:
            D = 1e-14
        invD = 1.0 / D
        om += w * np.log(D)
        dM2 += w * (e * (ct - e) * invD) / E
        dth += w * (2.0 * e * st * invD)
    return T * om, dM2, T * dth


@njit(cache=True)
def lfkrs_coeffs(t):
    if t < 0.25:
        t = 0.25
    it = 1.0 / t; it2 = it * it
    a = (-44.14 + 151.4 * it - 90.0677 * it2) / (1.0 + 2.77173 * it + 3.56403 * it2)
    c = (-50.7961 + 114.038 * it - 89.4596 * it2) / (1.0 + 3.08718 * it + 6.72812 * it2)
    d = (27.0885 - 56.0859 * it + 71.2225 * it2) / (1.0 + 2.9715 * it + 6.61433 * it2)
    ea = -82.9823 * (it ** 3)
    b = -0.32665 * (t ** (-5.85559)) * (1.0 if ea < -700.0 else (1.0 - np.exp(ea)))
    return a, b, c, d


@njit(cache=True)
def polyakov_real(Phi, Phib, T, T0, ptype, alpha_glue=0.57):
    T4 = T ** 4
    P = Phi * Phib
    if ptype == 0:  # RRW06 Log (hep-ph/0609281)
        r = T0 / T
        a = 3.51 - 2.47 * r + 15.2 * r * r
        b = -1.75 * r * r * r
        arg = 1.0 - 6.0 * P + 4.0 * (Phi ** 3 + Phib ** 3) - 3.0 * P * P
        if arg <= 1e-14:
            arg = 1e-14
        U = T4 * (-0.5 * a * P + b * np.log(arg))
        ia = 1.0 / arg
        dP = T4 * (-0.5 * a * Phib + b * (-6.0 * Phib + 12.0 * Phi * Phi - 6.0 * P * Phib) * ia)
        dPb = T4 * (-0.5 * a * Phi + b * (-6.0 * Phi + 12.0 * Phib * Phib - 6.0 * P * Phi) * ia)
        return U, dP, dPb
    elif ptype == 1:  # RTW05 Poly (hep-ph/0506235)
        r = T0 / T
        b2 = 6.75 - 1.95 * r + 2.625 * r * r - 7.44 * r * r * r
        b3 = 0.75; b4 = 7.5
        U = T4 * (-0.5 * b2 * P - (b3 / 6.0) * (Phi ** 3 + Phib ** 3) + 0.25 * b4 * P * P)
        dP = T4 * (-0.5 * b2 * Phib - 0.5 * b3 * Phi * Phi + 0.5 * b4 * P * Phib)
        dPb = T4 * (-0.5 * b2 * Phi - 0.5 * b3 * Phib * Phib + 0.5 * b4 * P * Phi)
        return U, dP, dPb
    else:  # LFKRS13 (1307.5958 Eq. 17 + Table 2) with Haas-Stiele (1302.1993) rescaling
        t = alpha_glue * (T / T0 - 1.0) + 1.0
        a, b, c, d = lfkrs_coeffs(t)
        arg = 1.0 - 6.0 * P + 4.0 * (Phi ** 3 + Phib ** 3) - 3.0 * P * P
        if arg <= 1e-14:
            arg = 1e-14
        U = T4 * (-0.5 * a * P + b * np.log(arg) + 0.5 * c * (Phi ** 3 + Phib ** 3) + d * P * P)
        ia = 1.0 / arg
        dP = T4 * (-0.5 * a * Phib + b * (-6.0 * Phib + 12.0 * Phi * Phi - 6.0 * P * Phib) * ia
                   + 1.5 * c * Phi * Phi + 2.0 * d * P * Phib)
        dPb = T4 * (-0.5 * a * Phi + b * (-6.0 * Phi + 12.0 * Phib * Phib - 6.0 * P * Phi) * ia
                    + 1.5 * c * Phib * Phib + 2.0 * d * P * Phi)
        return U, dP, dPb


@njit(cache=True)
def polyakov_imag(rho, phi, T, T0, ptype, alpha_glue=0.57):
    T4 = T ** 4
    c3 = np.cos(3.0 * phi); s3 = np.sin(3.0 * phi)
    r2 = rho * rho; r3 = r2 * rho
    if ptype == 0:
        r = T0 / T
        a = 3.51 - 2.47 * r + 15.2 * r * r
        b = -1.75 * r * r * r
        arg = 1.0 - 6.0 * r2 + 8.0 * r3 * c3 - 3.0 * r2 * r2
        if arg <= 1e-14:
            arg = 1e-14
        ia = 1.0 / arg
        return (T4 * (-0.5 * a * r2 + b * np.log(arg)),
                T4 * (-a * rho + b * (-12.0 * rho + 24.0 * r2 * c3 - 12.0 * r3) * ia),
                T4 * (b * (-24.0 * r3 * s3) * ia))
    elif ptype == 1:
        r = T0 / T
        b2 = 6.75 - 1.95 * r + 2.625 * r * r - 7.44 * r * r * r
        b3 = 0.75; b4 = 7.5
        return (T4 * (-0.5 * b2 * r2 - (b3 / 3.0) * r3 * c3 + 0.25 * b4 * r2 * r2),
                T4 * (-b2 * rho - b3 * r2 * c3 + b4 * r3),
                T4 * (b3 * r3 * s3))
    else:
        t = alpha_glue * (T / T0 - 1.0) + 1.0
        a, b, c, d = lfkrs_coeffs(t)
        arg = 1.0 - 6.0 * r2 + 8.0 * r3 * c3 - 3.0 * r2 * r2
        if arg <= 1e-14:
            arg = 1e-14
        ia = 1.0 / arg
        return (T4 * (-0.5 * a * r2 + b * np.log(arg) + c * r3 * c3 + d * r2 * r2),
                T4 * (-a * rho + b * (-12.0 * rho + 24.0 * r2 * c3 - 12.0 * r3) * ia + 3.0 * c * r2 * c3 + 4.0 * d * r3),
                T4 * (b * (-24.0 * r3 * s3) * ia - 3.0 * c * r3 * s3))


class ChiralModel2p1:
    """Unified 2+1f PQM(+PS) and PNJL solver supporting real & imaginary muB and exact implicit-diff susceptibilities."""
    def __init__(self, arch="PQM", ptype=2, T0_zero=194.9, m_sigma_pqm=700.0,
                 include_mesons=True, backreact_T0=False, gv_ratio=0.0, vec_mode="diag",
                 alpha_glue=0.57, Np=160):
        self.arch = arch
        self.ptype = ptype
        self.T0_zero = T0_zero
        self.m_sigma_pqm = m_sigma_pqm
        self.include_mesons = include_mesons and (arch == "PQM")
        self.backreact_T0 = backreact_T0
        self.gv_ratio = gv_ratio
        self.vec_mode = vec_mode
        self.alpha_glue = alpha_glue
        self.Np = Np
        self.p_arr, self.wt_arr = make_gl_grid(Np, p_scale=500.0)

        # SPW07 (0704.3234 Eq. 17-18) running Polyakov scale T0(muB)
        self.T_tau = 1770.0; self.alpha0 = 0.304
        self.b0_spw = 1.0 / (self.alpha0 * np.log(self.T_tau / self.T0_zero))
        # Exact 2-light-flavor SPW07 (0704.3234 Eq. 18) Debye running coefficient
        self.b_mu_spw = (16.0 / np.pi) * 2.0

        if arch == "PNJL":
            # Hatsuda-Kunihiro 1994 / Fukushima 2008 (0803.3318 Eq. 17)
            self.Lam = 631.4
            self.mu0 = 5.5; self.md0 = 5.5; self.ms0 = 135.7
            self.gS = 3.67 / (self.Lam ** 2)
            self.gD = -9.29 / (self.Lam ** 5)
            self.gV = gv_ratio * self.gS
        else:
            # Schaefer-Wagner 2009 (0808.1491 Table tab:psets)
            self.g_yuk = 6.5
            self.c_anom = 4807.84
            self.lam2 = 46.48
            self.hx = 120.73 ** 3
            self.hy = 336.41 ** 3
            if abs(m_sigma_pqm - 500.0) < 1.0:
                self.lam1 = -2.70; self.m2 = +(434.56 ** 2)
            elif abs(m_sigma_pqm - 600.0) < 1.0:
                self.lam1 = 1.40; self.m2 = +(342.52 ** 2)
            elif abs(m_sigma_pqm - 700.0) < 1.0:
                self.lam1 = 6.62; self.m2 = +(161.98 ** 2)
            else:
                self.lam1 = 13.49; self.m2 = -(306.26 ** 2)
            self.gV = gv_ratio * (3.67 / (631.4 ** 2))

    def T0_and_deriv(self, sum_mu2):
        """Exact 2-light-flavor SPW07 Debye running T0((mu_u^2 + mu_d^2)/2) and dT0/d(sum_mu2)."""
        if not self.backreact_T0:
            return self.T0_zero, 0.0
        b_eff = self.b0_spw - self.b_mu_spw * sum_mu2 / (self.T_tau ** 2)
        if b_eff < 0.25:
            return self.T_tau * np.exp(-1.0 / (self.alpha0 * 0.25)), 0.0
        T0 = self.T_tau * np.exp(-1.0 / (self.alpha0 * b_eff))
        dT0_dsum = T0 / (self.alpha0 * b_eff * b_eff) * (-self.b_mu_spw / (self.T_tau ** 2))
        return T0, dT0_dsum

    def _pnjl_vac(self, M):
        L = self.Lam; sq = np.sqrt(L * L + M * M)
        aM = max(abs(M), 1e-12)
        ln_t = np.log((L + sq) / aM)
        om = -(3.0 / (8.0 * np.pi ** 2)) * (L * sq * (2.0 * L * L + M * M) - (M ** 4) * ln_t)
        dom = -(3.0 * M / (2.0 * np.pi ** 2)) * (L * sq - (M ** 2) * ln_t)
        return om, dom

    def _meson_masses(self, pu, pd, ps):
        """Strictly positive, variationally exact SU(3) chiral Ward-identity thermal pseudoscalar masses.
        m_pi^2(sigma_x) = h_x / sigma_x, m_K^2(sigma_x, sigma_y) = (h_x + sqrt(2) h_y) / (sigma_x + sqrt(2) sigma_y).
        Exact vacuum masses (138.0 / 496.0 MeV), monotonically rising across T_c, zero clamping,
        exact closed-form derivatives preserving grad_X Omega = 0 and n_i = -dOmega/dmu_i to machine precision.
        """
        sq2 = np.sqrt(2.0)
        sx = (pu + pd) / sq2
        sy = ps
        mpi2 = self.hx / sx
        denom_K = sx + sq2 * sy
        num_K = self.hx + sq2 * self.hy
        mK2 = num_K / denom_K
        dmpi2_x = -mpi2 / sx
        dmpi2_y = 0.0
        dmK2_x = -mK2 / denom_K
        dmK2_y = sq2 * dmK2_x
        return np.sqrt(mpi2), np.sqrt(mK2), dmpi2_x, dmpi2_y, dmK2_x, dmK2_y

    def _eval_core_real(self, Xg, T, muB, muQ, muS, ml_shift=0.0):
        mu_u = muB/3.0 + 2.0*muQ/3.0
        mu_d = muB/3.0 - muQ/3.0
        mu_s = muB/3.0 - muQ/3.0 - muS
        sum_mu2_l = 0.5 * (mu_u * mu_u + mu_d * mu_d)
        T0, dT0_dsum = self.T0_and_deriv(sum_mu2_l)
        Phi, Phib = Xg[3], Xg[4]
        U_pol, dU_dPhi, dU_dPhib = polyakov_real(Phi, Phib, T, T0, self.ptype, self.alpha_glue)
        if self.backreact_T0 and dT0_dsum != 0.0:
            hT = 1e-5 * T0
            dU_dT0 = (polyakov_real(Phi, Phib, T, T0 + hT, self.ptype, self.alpha_glue)[0]
                      - polyakov_real(Phi, Phib, T, T0 - hT, self.ptype, self.alpha_glue)[0]) / (2.0 * hT)
            # Exact glue backreaction density: -dU_pol/dmu_{u,d} = (-dU_dT0 * dT0_dsum) * mu_{u,d}
            glue_fac = -dU_dT0 * dT0_dsum
        else:
            glue_fac = 0.0

        if self.gV > 0.0:
            nu, nd, ns = Xg[5]*1e6, Xg[6]*1e6, Xg[7]*1e6
            if self.vec_mode == "diag":
                tmu_u = mu_u - 2.0*self.gV*nu; tmu_d = mu_d - 2.0*self.gV*nd; tmu_s = mu_s - 2.0*self.gV*ns
                om_vec = -self.gV * (nu*nu + nd*nd + ns*ns)
            else:
                ntot = nu + nd + ns
                tmu_u = mu_u - 2.0*self.gV*ntot; tmu_d = mu_d - 2.0*self.gV*ntot; tmu_s = mu_s - 2.0*self.gV*ntot
                om_vec = -self.gV * (ntot * ntot)
        else:
            tmu_u, tmu_d, tmu_s = mu_u, mu_d, mu_s
            om_vec = 0.0

        if self.arch == "PNJL":
            su, sd, ss = Xg[0]*1e6, Xg[1]*1e6, Xg[2]*1e6
            Mu = (self.mu0 + ml_shift) - 2.0*self.gS*su - 2.0*self.gD*sd*ss
            Md = (self.md0 + ml_shift) - 2.0*self.gS*sd - 2.0*self.gD*su*ss
            Ms = self.ms0 - 2.0*self.gS*ss - 2.0*self.gD*su*sd
            omvu, svu = self._pnjl_vac(Mu); omvd, svd = self._pnjl_vac(Md); omvs, svs = self._pnjl_vac(Ms)
            omtu, stu, nfu, dPu, dPbu = quark_thermo_real(Mu, tmu_u, T, Phi, Phib, self.p_arr, self.wt_arr)
            omtd, std, nfd, dPd, dPbd = quark_thermo_real(Md, tmu_d, T, Phi, Phib, self.p_arr, self.wt_arr)
            omts, sts, nfs, dPs, dPbs = quark_thermo_real(Ms, tmu_s, T, Phi, Phib, self.p_arr, self.wt_arr)
            r0 = (su - (svu + stu))*1e-6; r1 = (sd - (svd + std))*1e-6; r2 = (ss - (svs + sts))*1e-6
            r3 = (dU_dPhi + dPu + dPd + dPs)/(T**4); r4 = (dU_dPhib + dPbu + dPbd + dPbs)/(T**4)
            Om = U_pol + self.gS*(su*su+sd*sd+ss*ss) + 4.0*self.gD*su*sd*ss + om_vec + omvu+omvd+omvs+omtu+omtd+omts
            nB = (nfu+nfd+nfs)/3.0; nQ = (2.0*nfu-nfd-nfs)/3.0; nS = -nfs
            cho = -(su + sd)
            mpi, mK = 0.0, 0.0
        else:
            pu, pd, ps = Xg[0], Xg[1], Xg[2]
            sq2 = np.sqrt(2.0)
            Mu = (self.g_yuk/sq2)*pu; Md = (self.g_yuk/sq2)*pd; Ms = (self.g_yuk/sq2)*ps
            omtu, stu, nfu, dPu, dPbu = quark_thermo_real(Mu, tmu_u, T, Phi, Phib, self.p_arr, self.wt_arr)
            omtd, std, nfd, dPd, dPbd = quark_thermo_real(Md, tmu_d, T, Phi, Phib, self.p_arr, self.wt_arr)
            omts, sts, nfs, dPs, dPbs = quark_thermo_real(Ms, tmu_s, T, Phi, Phib, self.p_arr, self.wt_arr)
            s2 = pu*pu + pd*pd + ps*ps
            hx_eff = self.hx + ml_shift
            U_m = (0.5*self.m2*s2 + 0.25*self.lam1*s2*s2 + 0.25*self.lam2*(pu**4+pd**4+ps**4)
                   - (self.c_anom/sq2)*pu*pd*ps - (hx_eff/sq2)*(pu+pd) - self.hy*ps)
            d_pu = self.m2*pu + self.lam1*s2*pu + self.lam2*pu**3 - (self.c_anom/sq2)*pd*ps - hx_eff/sq2 + (self.g_yuk/sq2)*stu
            d_pd = self.m2*pd + self.lam1*s2*pd + self.lam2*pd**3 - (self.c_anom/sq2)*pu*ps - hx_eff/sq2 + (self.g_yuk/sq2)*std
            d_ps = self.m2*ps + self.lam1*s2*ps + self.lam2*ps**3 - (self.c_anom/sq2)*pu*pd - self.hy + (self.g_yuk/sq2)*sts
            nfu_tot = nfu + glue_fac * mu_u
            nfd_tot = nfd + glue_fac * mu_d
            nB = (nfu_tot + nfd_tot + nfs)/3.0; nQ = (2.0*nfu_tot - nfd_tot - nfs)/3.0; nS = -nfs
            om_mes = 0.0
            mpi, mK, dmpi_x, dmpi_y, dmK_x, dmK_y = self._meson_masses(pu, pd, ps)
            if self.include_mesons:
                o0, dm0, _ = bose_thermo_real(mpi, 0.0, T, self.p_arr, self.wt_arr)
                op, dmp, npp = bose_thermo_real(mpi, +muQ, T, self.p_arr, self.wt_arr)
                om_, dmm, npm = bose_thermo_real(mpi, -muQ, T, self.p_arr, self.wt_arr)
                okp, dmkp, nkp = bose_thermo_real(mK, +(muQ+muS), T, self.p_arr, self.wt_arr)
                okm, dmkm, nkm = bose_thermo_real(mK, -(muQ+muS), T, self.p_arr, self.wt_arr)
                ok0, dmk0, nk0 = bose_thermo_real(mK, +muS, T, self.p_arr, self.wt_arr)
                oka, dmka, nka = bose_thermo_real(mK, -muS, T, self.p_arr, self.wt_arr)
                om_mes = o0 + op + om_ + okp + okm + ok0 + oka
                dmes_sx = (dm0 + dmp + dmm)*dmpi_x + (dmkp + dmkm + dmk0 + dmka)*dmK_x
                dmes_sy = (dm0 + dmp + dmm)*dmpi_y + (dmkp + dmkm + dmk0 + dmka)*dmK_y
                d_pu += dmes_sx / sq2; d_pd += dmes_sx / sq2; d_ps += dmes_sy
                nQ += (npp - npm) + (nkp - nkm)
                nS += (nkp - nkm) + (nk0 - nka)
            r0 = d_pu/1e6; r1 = d_pd/1e6; r2 = d_ps/1e6
            r3 = (dU_dPhi + dPu + dPd + dPs)/(T**4); r4 = (dU_dPhib + dPbu + dPbd + dPbs)/(T**4)
            Om = U_pol + U_m + om_vec + omtu + omtd + omts + om_mes
            cho = (pu + pd)/sq2

        if self.gV > 0.0:
            res = np.array([r0, r1, r2, r3, r4, (nu - nfu)*1e-6, (nd - nfd)*1e-6, (ns - nfs)*1e-6])
        else:
            res = np.array([r0, r1, r2, r3, r4])
        return res, Om, Mu, Ms, nB, nQ, nS, cho, mpi, mK

    def _valid_gap(self, X):
        if self.ptype in (0, 2):
            P = X[3]*X[4]
            arg = 1.0 - 6.0*P + 4.0*(X[3]**3 + X[4]**3) - 3.0*P*P
            if X[3] <= 1e-7 or X[4] <= 1e-7 or arg <= 1e-10:
                return False
        else:
            if X[3] < -0.15 or X[4] < -0.15 or X[3] > 1.6 or X[4] > 1.6:
                return False
        if self.arch == "PQM" and (X[0] <= 0.05 or X[1] <= 0.05 or X[2] <= 0.05):
            return False
        return True

    def solve_real(self, T, muB, mode="muQ0", rQ=0.4, Y_init=None, muQ_fixed=0.0, muS_fixed=0.0):
        n_gap = 8 if self.gV > 0.0 else 5
        eff_mode = "fixed" if abs(muB) < 1e-9 else mode

        def eval_Y(Y):
            Xg = Y[:n_gap]
            if eff_mode == "fixed":
                mQ, mS = muQ_fixed, muS_fixed
            elif eff_mode == "muQ0":
                mQ, mS = 0.0, Y[n_gap]*100.0
            else:
                mQ, mS = Y[n_gap]*100.0, Y[n_gap+1]*100.0
            rg, Om, Mu, Ms, nB, nQ, nS, cho, mpi, mK = self._eval_core_real(Xg, T, muB, mQ, mS, 0.0)
            sc = max(1e4, T**3)
            if eff_mode == "fixed": R = rg
            elif eff_mode == "muQ0": R = np.concatenate([rg, np.array([nS/sc])])
            else: R = np.concatenate([rg, np.array([nS/sc, (nQ - rQ*nB)/sc])])
            return R, Om, Mu, Ms, nB, nQ, nS, mQ, mS, cho, mpi, mK

        ext = [] if eff_mode == "fixed" else ([0.22*muB/100.0] if eff_mode == "muQ0" else [-0.025*muB/100.0, 0.22*muB/100.0])
        if Y_init is not None and len(Y_init) == n_gap + len(ext):
            starts = [Y_init.copy()]
        else:
            c0 = [-15.0, -15.0, -19.0, 0.12, 0.16] if self.arch == "PNJL" else [65.0, 65.0, 94.0, 0.15, 0.20]
            h0 = [-1.5, -1.5, -14.0, 0.65, 0.70] if self.arch == "PNJL" else [8.0, 8.0, 72.0, 0.65, 0.70]
            if self.gV > 0.0:
                c0 = c0 + [0.0, 0.0, 0.0]; h0 = h0 + [0.4, 0.4, 0.0]
            starts = [np.array(c0 + ext, dtype=np.float64), np.array(h0 + ext, dtype=np.float64)]

        best = None
        for Y0 in starts:
            Y = Y0.copy(); ny = len(Y)
            for _ in range(35):
                R, Om, Mu, Ms, nB, nQ, nS, mQ, mS, cho, mpi, mK = eval_Y(Y)
                nR = np.max(np.abs(R))
                if nR < 1e-11: break
                J = np.zeros((ny, ny))
                for j in range(ny):
                    h = 1e-6 * max(1.0, abs(Y[j]))
                    Yp = Y.copy(); Yp[j] += h
                    J[:, j] = (eval_Y(Yp)[0] - R) / h
                try: step = -np.linalg.solve(J, R)
                except np.linalg.LinAlgError: break
                alpha = 1.0
                for _ in range(18):
                    Yn = Y + alpha*step
                    if not self._valid_gap(Yn[:n_gap]): alpha *= 0.5; continue
                    if np.max(np.abs(eval_Y(Yn)[0])) < nR or alpha < 1e-4: Y = Yn; break
                    alpha *= 0.5
                else: break
            R, Om, Mu, Ms, nB, nQ, nS, mQ, mS, cho, mpi, mK = eval_Y(Y)
            if np.max(np.abs(R)) < 1e-8 and (best is None or Om < best[1]):
                best = (Y, Om, Mu, Ms, nB, nQ, nS, mQ, mS, cho, mpi, mK)

        if best is None:
            if Y_init is not None:
                return self.solve_real(T, muB, mode=mode, rQ=rQ, Y_init=None, muQ_fixed=muQ_fixed, muS_fixed=muS_fixed)
            return None

        Y, Om, Mu, Ms, nB, nQ, nS, mQ, mS, cho, mpi, mK = best
        Xg = Y[:n_gap]
        # Exact implicit differentiation for susceptibilities & chiral susceptibility
        J_g = np.zeros((n_gap, n_gap)); dN_dX = np.zeros((3, n_gap))
        for j in range(n_gap):
            h = 1e-5 * max(1.0, abs(Xg[j]))
            Xp = Xg.copy(); Xp[j] += h; Xm = Xg.copy(); Xm[j] -= h
            rp, _, _, _, nBp, nQp, nSp, _, _, _ = self._eval_core_real(Xp, T, muB, mQ, mS, 0.0)
            rm, _, _, _, nBm, nQm, nSm, _, _, _ = self._eval_core_real(Xm, T, muB, mQ, mS, 0.0)
            J_g[:, j] = (rp - rm)/(2*h)
            dN_dX[0, j] = (nBp - nBm)/(2*h); dN_dX[1, j] = (nQp - nQm)/(2*h); dN_dX[2, j] = (nSp - nSm)/(2*h)
        dG_dp = np.zeros((n_gap, 4)); dN_dp = np.zeros((3, 4))
        dms = [1e-3, 1e-3, 1e-3, 1e-4 if self.arch == "PNJL" else 10.0]
        for k, dm in enumerate(dms):
            ap = [muB, mQ, mS, 0.0]; ap[k] += dm
            am = [muB, mQ, mS, 0.0]; am[k] -= dm
            rp, _, _, _, nBp, nQp, nSp, _, _, _ = self._eval_core_real(Xg, T, *ap)
            rm, _, _, _, nBm, nQm, nSm, _, _, _ = self._eval_core_real(Xg, T, *am)
            dG_dp[:, k] = (rp - rm)/(2*dm)
            dN_dp[0, k] = (nBp - nBm)/(2*dm); dN_dp[1, k] = (nQp - nQm)/(2*dm); dN_dp[2, k] = (nSp - nSm)/(2*dm)
        dX_dp = -np.linalg.solve(J_g, dG_dp)
        chi = (dN_dp[:, :3] + dN_dX @ dX_dp[:, :3]) / (T * T)
        chi2B, chi11BQ, chi11BS = chi[0, 0], chi[0, 1], chi[0, 2]
        chi2Q, chi11QS, chi2S = chi[1, 1], chi[1, 2], chi[2, 2]
        chi_l = (-(dX_dp[0, 3] + dX_dp[1, 3]) * 1e6) if self.arch == "PNJL" else ((dX_dp[0, 3] + dX_dp[1, 3]) / np.sqrt(2.0))

        if abs(muB) < 1e-9:
            if mode == "muQ0":
                rQ_o, rS_o = 0.0, -chi11BS / chi2S
            elif mode == "HIC":
                A = np.array([[chi11QS, chi2S], [chi2Q - rQ * chi11BQ, chi11QS - rQ * chi11BS]])
                rQ_o, rS_o = np.linalg.solve(A, np.array([-chi11BS, -(chi11BQ - rQ * chi2B)]))
            else:
                rQ_o, rS_o = 0.0, 0.0
        else:
            rQ_o, rS_o = mQ / muB, mS / muB

        return {
            "Y": Y, "Om": float(Om), "Mu": float(Mu), "Ms": float(Ms),
            "Phi": float(Xg[3]), "Phib": float(Xg[4]), "chiral_order": float(cho),
            "muQ": float(mQ), "muS": float(mS), "rQ": float(rQ_o), "rS": float(rS_o),
            "nB": float(nB), "nQ": float(nQ), "nS": float(nS),
            "chi2B": float(chi2B), "chi2S": float(chi2S), "chi11BS": float(chi11BS),
            "chi_l": float(chi_l), "mpi": float(mpi), "mK": float(mK),
        }

    def find_Tc_real(self, muB, mode="muQ0", T_lo=50.0, T_hi=215.0, n_coarse=40, metric="chi_l", muS_fixed=0.0):
        Ts = np.linspace(T_lo, T_hi, n_coarse)
        rs = []; Yc = None
        for T in Ts:
            r = self.solve_real(T, muB, mode=mode, Y_init=Yc, muS_fixed=muS_fixed)
            if r is not None: Yc = r["Y"]
            rs.append(r)

        if metric == "chi_l":
            vals = [r["chi_l"] if (r is not None and r["chi_l"] > 0) else -1e30 for r in rs]
            idx = int(np.argmax(vals))
            a, b = Ts[max(0, idx - 1)], Ts[min(len(Ts) - 1, idx + 1)]
            Yr = rs[max(0, idx - 1)]["Y"] if rs[max(0, idx - 1)] is not None else None
            gr = (np.sqrt(5.0) - 1.0) / 2.0
            def fn(T):
                r = self.solve_real(T, muB, mode=mode, Y_init=Yr, muS_fixed=muS_fixed)
                return r["chi_l"] if (r is not None and r["chi_l"] > 0) else -1e30
            c, d = b - gr*(b - a), a + gr*(b - a); fc, fd = fn(c), fn(d)
            for _ in range(22):
                if fc < fd: a = c; c = d; fc = fd; d = a + gr*(b - a); fd = fn(d)
                else: b = d; d = c; fd = fc; c = b - gr*(b - a); fc = fn(c)
            T_pk = 0.5 * (a + b)
            r_pk = self.solve_real(T_pk, muB, mode=mode, Y_init=Yr, muS_fixed=muS_fixed)
            r_pk["T_pk"] = float(T_pk)
            return r_pk
        else:  # Thermal inflection peak max(-d(chiral_order)/dT)
            ords = np.array([r["chiral_order"] if r is not None else np.nan for r in rs])
            slopes = -np.diff(ords) / np.diff(Ts)
            idx = int(np.nanargmax(slopes))
            a, b = Ts[max(0, idx - 1)], Ts[min(len(Ts) - 1, idx + 2)]
            Yr = rs[max(0, idx - 1)]["Y"] if rs[max(0, idx - 1)] is not None else None
            gr = (np.sqrt(5.0) - 1.0) / 2.0
            def slope_fn(T):
                h = 0.25
                rp = self.solve_real(T + h, muB, mode=mode, Y_init=Yr, muS_fixed=muS_fixed)
                rm = self.solve_real(T - h, muB, mode=mode, Y_init=Yr, muS_fixed=muS_fixed)
                if rp is None or rm is None: return -1e30
                return -(rp["chiral_order"] - rm["chiral_order"]) / (2.0 * h)
            c, d = b - gr*(b - a), a + gr*(b - a); fc, fd = slope_fn(c), slope_fn(d)
            for _ in range(20):
                if fc < fd: a = c; c = d; fc = fd; d = a + gr*(b - a); fd = slope_fn(d)
                else: b = d; d = c; fd = fc; c = b - gr*(b - a); fc = slope_fn(c)
            T_pk = 0.5 * (a + b)
            r_pk = self.solve_real(T_pk, muB, mode=mode, Y_init=Yr, muS_fixed=muS_fixed)
            r_pk["T_pk"] = float(T_pk)
            return r_pk

    def contour_T_real_all(self, muB, target, obs="rS", mode="muQ0", T_lo=50.0, T_hi=215.0, n_grid=49):
        """Find ALL roots on [T_lo, T_hi] using warm-started coarse scan + warm-started Brent refinement."""
        Ts = np.linspace(T_lo, T_hi, n_grid)
        vs = []; Ys = []; Yc = None
        for T in Ts:
            r = self.solve_real(T, muB, mode=mode, Y_init=Yc)
            if r is not None:
                Yc = r["Y"].copy()
                Ys.append(Yc.copy())
                vs.append(r[obs] - target)
            else:
                Ys.append(None)
                vs.append(np.nan)
        roots = []
        for i in range(len(Ts) - 1):
            if np.isfinite(vs[i]) and np.isfinite(vs[i + 1]) and vs[i] * vs[i + 1] <= 0.0:
                Y_ref = Ys[i] if Ys[i] is not None else Ys[i + 1]
                def _f(T, _Yr=Y_ref, _Yr2=Ys[i + 1]):
                    r_ = self.solve_real(T, muB, mode=mode, Y_init=_Yr)
                    if r_ is None and _Yr2 is not None:
                        r_ = self.solve_real(T, muB, mode=mode, Y_init=_Yr2)
                    if r_ is None:
                        raise RuntimeError(f"contour_T_real_all: solve_real failed at T={T:.4f}, muB={muB}")
                    return r_[obs] - target
                rt = float(brentq(_f, Ts[i], Ts[i + 1], xtol=1e-4))
                if not roots or abs(rt - roots[-1]) > 1e-3:
                    roots.append(rt)
        return roots

    def contour_T_real(self, muB, target, obs="rS", mode="muQ0", T_lo=50.0, T_hi=215.0):
        roots = self.contour_T_real_all(muB, target, obs=obs, mode=mode, T_lo=T_lo, T_hi=T_hi)
        return roots[0] if roots else float("nan")

    # Imaginary muB = i * thB * T (unified for BOTH PQM(+PS, optional gV) and PNJL(+gV), muQ=0, nS=0)
    def _eval_core_imag(self, Xg, T, thB, thS, ml_shift=0.0):
        th_l = thB / 3.0
        th_s = thB / 3.0 - thS
        if self.gV > 0.0:
            tnl, tns = Xg[4] * 1e6, Xg[5] * 1e6
            if self.vec_mode == "diag":
                tth_l = th_l - (2.0 * self.gV / T) * tnl
                tth_s = th_s - (2.0 * self.gV / T) * tns
                om_vec = +self.gV * (2.0 * tnl * tnl + tns * tns)
            else:
                tntot = 2.0 * tnl + tns
                tth_l = th_l - (2.0 * self.gV / T) * tntot
                tth_s = th_s - (2.0 * self.gV / T) * tntot
                om_vec = +self.gV * (tntot * tntot)
        else:
            tth_l, tth_s = th_l, th_s
            om_vec = 0.0

        T0, _ = self.T0_and_deriv(-((th_l * T) ** 2))
        rho, phi = Xg[2], Xg[3]
        U_pol, dU_drho, dU_dphi = polyakov_imag(rho, phi, T, T0, self.ptype, self.alpha_glue)

        if self.arch == "PNJL":
            sl, ss = Xg[0] * 1e6, Xg[1] * 1e6
            Ml = (self.mu0 + ml_shift) - 2.0 * self.gS * sl - 2.0 * self.gD * sl * ss
            Ms = self.ms0 - 2.0 * self.gS * ss - 2.0 * self.gD * sl * sl
            omvl, svl = self._pnjl_vac(Ml)
            omvs, svs = self._pnjl_vac(Ms)
            omtl, stl, dth_l, dr_l, dp_l = quark_thermo_imag(Ml, tth_l, T, rho, phi, self.p_arr, self.wt_arr)
            omts, sts, dth_s, dr_s, dp_s = quark_thermo_imag(Ms, tth_s, T, rho, phi, self.p_arr, self.wt_arr)
            r0 = (sl - (svl + stl)) * 1e-6
            r1 = (ss - (svs + sts)) * 1e-6
            r2 = (dU_drho + 2.0 * dr_l + dr_s) / (T ** 4)
            r3 = (dU_dphi + 2.0 * dp_l + dp_s) / (T ** 4)
            Om = U_pol + self.gS * (2.0 * sl * sl + ss * ss) + 4.0 * self.gD * sl * sl * ss + om_vec + 2.0 * (omvl + omtl) + (omvs + omts)
            dOm_dthS = -dth_s
        else:
            sx, sy = Xg[0], Xg[1]
            sq2 = np.sqrt(2.0)
            Ml = 0.5 * self.g_yuk * sx
            Ms = (self.g_yuk / sq2) * sy
            oml, sl, dth_l, dr_l, dp_l = quark_thermo_imag(Ml, tth_l, T, rho, phi, self.p_arr, self.wt_arr)
            oms, ss, dth_s, dr_s, dp_s = quark_thermo_imag(Ms, tth_s, T, rho, phi, self.p_arr, self.wt_arr)
            hx_eff = self.hx + ml_shift
            U_m = (0.5 * self.m2 * (sx * sx + sy * sy) + 0.5 * self.lam1 * sx * sx * sy * sy
                   + 0.125 * (2 * self.lam1 + self.lam2) * sx ** 4 + 0.125 * (2 * self.lam1 + 2 * self.lam2) * sy ** 4
                   - (self.c_anom / (2 * sq2)) * sx * sx * sy - hx_eff * sx - self.hy * sy)
            d_sx = self.m2 * sx + self.lam1 * sx * sy * sy + 0.5 * (2 * self.lam1 + self.lam2) * sx ** 3 - (self.c_anom / sq2) * sx * sy - hx_eff + self.g_yuk * sl
            d_sy = self.m2 * sy + self.lam1 * sx * sx * sy + 0.5 * (2 * self.lam1 + 2 * self.lam2) * sy ** 3 - (self.c_anom / (2 * sq2)) * sx * sx - self.hy + (self.g_yuk / sq2) * ss
            dOm_dthS = -dth_s
            om_mes = 0.0
            if self.include_mesons:
                mpi, mK, dmpi_x, dmpi_y, dmK_x, dmK_y = self._meson_masses(sx / sq2, sx / sq2, sy)
                o_pi, dm_pi, _ = bose_thermo_imag(mpi, 0.0, T, self.p_arr, self.wt_arr)
                o_K, dm_K, dth_K = bose_thermo_imag(mK, thS, T, self.p_arr, self.wt_arr)
                om_mes = 1.5 * o_pi + 2.0 * o_K
                d_sx += 1.5 * dm_pi * dmpi_x + 2.0 * dm_K * dmK_x
                d_sy += 1.5 * dm_pi * dmpi_y + 2.0 * dm_K * dmK_y
                dOm_dthS += 2.0 * dth_K
            r0 = d_sx / 1e6; r1 = d_sy / 1e6
            r2 = (dU_drho + 2.0 * dr_l + dr_s) / (T ** 4)
            r3 = (dU_dphi + 2.0 * dp_l + dp_s) / (T ** 4)
            Om = U_pol + U_m + om_vec + 2.0 * oml + oms + om_mes

        if self.gV > 0.0:
            r = np.array([r0, r1, r2, r3, (tnl - dth_l / T) * 1e-6, (tns - dth_s / T) * 1e-6])
        else:
            r = np.array([r0, r1, r2, r3])
        return r, Om, dOm_dthS

    def _valid_imag(self, Yn, n_gap, thB):
        if self.arch == "PNJL":
            if (Yn[0] >= -0.05 or Yn[1] >= -0.5 or Yn[2] <= 0.02 or Yn[2] > 1.35
                    or abs(Yn[3]) > 1.2 or Yn[n_gap] < -0.2 or Yn[n_gap] > thB + 0.2):
                return False
        else:
            if (Yn[0] <= 0.1 or Yn[1] <= 0.1 or Yn[2] <= 1e-6 or Yn[2] >= 0.999
                    or Yn[n_gap] < -0.05 or Yn[n_gap] > thB + 0.05):
                return False
        return True

    def solve_imag(self, T, thB, Y_init=None):
        if abs(thB) < 1e-9:
            r = self.solve_real(T, 0.0, mode="muQ0", Y_init=Y_init if (Y_init is not None and len(Y_init) == (8 if self.gV > 0.0 else 5)) else None)
            if r is None:
                return None
            return {"Y": r["Y"], "rS": r["rS"], "chi2S": r["chi2S"], "chi_l": r["chi_l"]}
        n_gap = 6 if self.gV > 0.0 else 4
        def eval_Y(Y):
            r, Om, dthS = self._eval_core_imag(Y[:n_gap], T, thB, Y[n_gap], 0.0)
            return np.concatenate([r, np.array([dthS / (T ** 4)])]), Om
        ext = [0.0, 0.0] if self.gV > 0.0 else []
        if Y_init is not None and len(Y_init) == n_gap + 1:
            starts = [Y_init.copy()]
        elif self.arch == "PNJL":
            starts = [
                np.array([-14.0, -19.0, 0.35, -0.05 * thB] + ext + [0.20 * thB]),
                np.array([-6.0, -17.0, 0.65, -0.10 * thB] + ext + [0.20 * thB]),
                np.array([-1.5, -14.0, 0.90, -0.10 * thB] + ext + [0.22 * thB]),
            ]
        else:
            starts = [
                np.array([60.0, 90.0, 0.35, -0.02 * thB] + ext + [0.26 * thB]),
                np.array([45.0, 88.0, 0.55, -0.03 * thB] + ext + [0.26 * thB]),
                np.array([15.0, 75.0, 0.70, -0.06 * thB] + ext + [0.26 * thB]),
            ]
        best = None
        for Y0 in starts:
            Y = Y0.copy(); ny = len(Y)
            for _ in range(40):
                R, Om = eval_Y(Y)
                nR = np.max(np.abs(R))
                if nR < 1e-11: break
                J = np.zeros((ny, ny))
                for j in range(ny):
                    h = 1e-6 * max(1.0, abs(Y[j]))
                    Yp = Y.copy(); Yp[j] += h
                    J[:, j] = (eval_Y(Yp)[0] - R) / h
                try: step = -np.linalg.solve(J, R)
                except np.linalg.LinAlgError: break
                alpha = 1.0
                for _ in range(18):
                    Yn = Y + alpha * step
                    if not self._valid_imag(Yn, n_gap, thB):
                        alpha *= 0.5; continue
                    if np.max(np.abs(eval_Y(Yn)[0])) < nR or alpha < 1e-4: Y = Yn; break
                    alpha *= 0.5
                else: break
            R, Om = eval_Y(Y)
            if np.max(np.abs(R)) < 1e-8 and self._valid_imag(Y, n_gap, thB) and (best is None or Om < best[1]):
                best = (Y, Om)
        if best is None:
            if Y_init is not None:
                return self.solve_imag(T, thB, Y_init=None)
            return None
        Y, _ = best
        Xg, thS = Y[:n_gap], Y[n_gap]
        J_g = np.zeros((n_gap, n_gap)); dS_dX = np.zeros(n_gap)
        for j in range(n_gap):
            h = 1e-5 * max(1.0, abs(Xg[j]))
            Xp = Xg.copy(); Xp[j] += h; Xm = Xg.copy(); Xm[j] -= h
            rp, _, sp = self._eval_core_imag(Xp, T, thB, thS, 0.0)
            rm, _, sm = self._eval_core_imag(Xm, T, thB, thS, 0.0)
            J_g[:, j] = (rp - rm) / (2 * h); dS_dX[j] = (sp - sm) / (2 * h)
        ht = 1e-4; hm = 1e-4 if self.arch == "PNJL" else 10.0
        rpt, _, spt = self._eval_core_imag(Xg, T, thB, thS + ht, 0.0)
        rmt, _, smt = self._eval_core_imag(Xg, T, thB, thS - ht, 0.0)
        dG_dthS = (rpt - rmt) / (2 * ht); d2S = (spt - smt) / (2 * ht)
        rpm, _, _ = self._eval_core_imag(Xg, T, thB, thS, +hm)
        rmm, _, _ = self._eval_core_imag(Xg, T, thB, thS, -hm)
        dX_dthS = -np.linalg.solve(J_g, dG_dthS)
        dX_dm = -np.linalg.solve(J_g, (rpm - rmm) / (2 * hm))
        chi_l = float(-2.0 * dX_dm[0] * 1e6) if self.arch == "PNJL" else float(dX_dm[0])
        return {"Y": Y, "rS": float(thS / thB), "chi2S": float((d2S + np.dot(dS_dX, dX_dthS)) / (T ** 4)), "chi_l": chi_l}


# ==============================================================================
# PART 3: PUBLISHED FREEZE-OUT & CROSSOVER PARAMETRIZATIONS (ALL OPENED SOURCES)
# ==============================================================================
def T_andronic2018(muB):
    """Andronic et al., Nature 561, 321 (2018), arXiv:1710.09425 Fig. edep."""
    muB = np.asarray(muB, dtype=np.float64)
    # muB = 1307.5 / (1 + 0.288 * sqrt(s)) => sqrt(s) = (1307.5/muB - 1)/0.288
    # Limit muB -> 0 gives T_CF = 158.4 MeV (+/- 1.4 MeV limiting-T error)
    out = np.full_like(muB, 158.4, dtype=np.float64)
    m = muB > 1e-6
    sqrts = np.maximum(1.88, (1307.5 / muB[m] - 1.0) / 0.288)
    out[m] = 158.4 / (1.0 + np.exp(2.60 - np.log(sqrts) / 0.45))
    return float(out) if np.ndim(muB) == 0 else out


def T_cleymans2006(muB):
    """Cleymans et al., PRC 73, 034905 (2006), hep-ph/0511094. Returns (T_MeV, err_MeV)."""
    x = np.asarray(muB, dtype=np.float64) / 1000.0  # GeV
    T = (0.166 - 0.139 * (x ** 2) - 0.053 * (x ** 4)) * 1000.0
    err = np.sqrt(0.002**2 + (0.016 * x**2)**2 + (0.021 * x**4)**2) * 1000.0
    return (float(T), float(err)) if np.ndim(muB) == 0 else (T, err)


def T_lu2026_band(muB):
    """Lu, Fischer, Gao, Liu, Pawlowski (2026), arXiv:2603.09336 Table 1 (STAR BES-I & BES-II)."""
    x = np.asarray(muB, dtype=np.float64) / 157.0
    t_mean = 157.0 * (1.0 - 0.0153 * (x**2) - 0.96e-3 * (x**4))
    t_hi = 157.0 * (1.0 - 0.0153 * (x**2) - 0.73e-3 * (x**4))
    t_lo = 157.0 * (1.0 - 0.0153 * (x**2) - 1.47e-3 * (x**4))
    return (float(t_mean), float(t_lo), float(t_hi)) if np.ndim(muB) == 0 else (t_mean, t_lo, t_hi)


def T_frg2026(muB):
    """Fu et al. (2026), arXiv:2603.13455 Table 1 (continuum 2+1f fRG at nS=0, muQ=0)."""
    x = np.asarray(muB, dtype=np.float64) / 157.5
    T = 157.5 * (1.0 - 0.0130 * (x**2) - 0.00014 * (x**4))
    # Propagate T0 err (0.5), k2 err (0.0002), k4 err (0.00005), plus 10% systematic on curvature drop
    drop = 157.5 - T
    err_fit = np.sqrt(0.5**2 + (157.5 * 0.0002 * x**2)**2 + (157.5 * 0.00005 * x**4)**2)
    err_tot = np.hypot(err_fit, 0.10 * drop)
    return (float(T), float(err_tot)) if np.ndim(muB) == 0 else (T, err_tot)


def T_wb2020_lat(muB):
    """Borsanyi et al. (2020), arXiv:2002.02821 / 2603.13455 Table 1 (continuum lattice, nS=0, muQ=0)."""
    x = np.asarray(muB, dtype=np.float64) / 158.0
    T = 158.0 * (1.0 - 0.0153 * (x**2) - 0.00032 * (x**4))
    err = np.sqrt(0.6**2 + (158.0 * 0.0018 * x**2)**2 + (158.0 * 0.00067 * x**4)**2)
    return (float(T), float(err)) if np.ndim(muB) == 0 else (T, err)


def sb_analytic_limits(rQ=0.4):
    """Exact analytic massless 2+1f Stefan-Boltzmann limits at nS=0."""
    # muB/T -> 0: n_q = mu_q T^2 => mu_Q/mu_B = (2r - 1)/(5 - r), mu_S/mu_B = (2 - r)/(5 - r)
    rQ_small = (2.0 * rQ - 1.0) / (5.0 - rQ)
    rS_small = (2.0 - rQ) / (5.0 - rQ)
    # T/muB -> 0: n_q = mu_q^3 / pi^2 => mu_u/mu_d = ((1+r)/(2-r))^(1/3)
    lam = ((1.0 + rQ) / (2.0 - rQ)) ** (1.0 / 3.0)
    rQ_cold = (lam - 1.0) / (2.0 + lam)
    rS_cold = (1.0 - rQ_cold) / 3.0
    return {
        "muQ0_exact": 1.0 / 3.0,
        "HIC_muB_to_0": {"muQ_over_muB": rQ_small, "muS_over_muB": rS_small, "delta_muS_over_muB": rS_small - 1.0/3.0},
        "HIC_T_to_0": {"muQ_over_muB": rQ_cold, "muS_over_muB": rS_cold, "delta_muS_over_muB": rS_cold - 1.0/3.0},
    }


def T_andronic2018_with_err(muB):
    """Andronic et al. (2018) freeze-out curve with scaled limiting-T uncertainty (158.4 +/- 1.4 MeV).
    Note: Andronic et al. publish no finite-muB shape-parameter error band, so err_lim is a lower bound."""
    T = T_andronic2018(muB)
    err_lim = (1.4 / 158.4) * T
    return T, err_lim


def compute_kappa2_ratio(mod, Tc0):
    m1, m2 = 100.0, 160.0
    x1, x2 = (m1 / Tc0)**2, (m2 / Tc0)**2
    T1_sn = mod.find_Tc_real(m1, "muQ0", Tc0 - 10.0, Tc0 + 2.0, 25)["T_pk"]
    T2_sn = mod.find_Tc_real(m2, "muQ0", Tc0 - 15.0, Tc0 + 2.0, 25)["T_pk"]
    y1_sn, y2_sn = 1.0 - T1_sn / Tc0, 1.0 - T2_sn / Tc0
    k2_sn = (y1_sn * x2**2 - y2_sn * x1**2) / (x1 * x2 * (x2 - x1))
    T1_0 = mod.find_Tc_real(m1, "fixed", Tc0 - 10.0, Tc0 + 2.0, 25, muS_fixed=0.0)["T_pk"]
    T2_0 = mod.find_Tc_real(m2, "fixed", Tc0 - 15.0, Tc0 + 2.0, 25, muS_fixed=0.0)["T_pk"]
    y1_0, y2_0 = 1.0 - T1_0 / Tc0, 1.0 - T2_0 / Tc0
    k2_0 = (y1_0 * x2**2 - y2_0 * x1**2) / (x1 * x2 * (x2 - x1))
    return float(k2_sn), float(k2_0), float(k2_sn / k2_0)


def compute_contour_kappa2(contour_fn, T0, m1=40.0, m2=64.0):
    """Exact muB^2=0 curvature kappa2 of any T(muB) contour using Richardson cancellation of O(muB^4)."""
    x1, x2 = (m1 / T0) ** 2, (m2 / T0) ** 2
    T1 = contour_fn(m1); T2 = contour_fn(m2)
    y1, y2 = 1.0 - T1 / T0, 1.0 - T2 / T0
    return float((y1 * x2 ** 2 - y2 * x1 ** 2) / (x1 * x2 * (x2 - x1)))


# ==============================================================================
# PART 4: MAIN AUDIT PIPELINE & FIGURES
# ==============================================================================
def main():
    t0 = time.time()
    print("=" * 80)
    print("PC-012109: Chemical Freeze-Out vs. QCD Chiral Crossover — Proxy & mu_Q Audit")
    print("=" * 80)

    # Load 4 verified hadron tables
    lists = {
        "PDG2020_TF": load_thermal_fist(DATA_DIR / "PDG2020_list.dat"),
        "PDG2025_TF": load_thermal_fist(DATA_DIR / "PDG2025_list.dat"),
        "PDGHRG2020": load_hotqcd(DATA_DIR / "PDGHRG2020.txt"),
        "QMHRG2020":  load_hotqcd(DATA_DIR / "QMHRG2020.txt"),
    }
    list_counts = {k: int(len(v["m"])) for k, v in lists.items()}
    print(f"[0] Loaded 4 official HRG lists (particle+antiparticle states): {list_counts}")

    # --------------------------------------------------------------------------
    # MODULE 0: ANALYTIC LIMITS, DERIVATIVE CHECKS & CONVERGENCE TABLES
    # --------------------------------------------------------------------------
    sb_lim = sb_analytic_limits(0.4)
    # Numerical verification of exact SB limit using massless free quark gas (M=0, Phi=Phib=1)
    p_sb, w_sb = make_gl_grid(160, p_scale=500.0)
    T_sb, muB_sb = 2000.0, 20.0  # muB/T = 0.01 -> muB/T -> 0 SB limit
    def sb_dens(mQ, mS):
        nu = quark_thermo_real(0.0, muB_sb/3.0 + 2.0*mQ/3.0, T_sb, 1.0, 1.0, p_sb, w_sb)[2]
        nd = quark_thermo_real(0.0, muB_sb/3.0 - mQ/3.0, T_sb, 1.0, 1.0, p_sb, w_sb)[2]
        ns = quark_thermo_real(0.0, muB_sb/3.0 - mQ/3.0 - mS, T_sb, 1.0, 1.0, p_sb, w_sb)[2]
        return (nu + nd + ns)/3.0, (2.0*nu - nd - ns)/3.0, -ns
    mS_sb0 = brentq(lambda mS: sb_dens(0.0, mS)[2], 0.0, muB_sb, xtol=1e-12)
    # 2D solve for HIC SB
    mQ_sbH, mS_sbH = -0.043 * muB_sb, 0.347 * muB_sb
    for _ in range(12):
        nB_, nQ_, nS_ = sb_dens(mQ_sbH, mS_sbH)
        h = 1e-4
        nB_q, nQ_q, nS_q = sb_dens(mQ_sbH + h, mS_sbH)
        nB_s, nQ_s, nS_s = sb_dens(mQ_sbH, mS_sbH + h)
        J = np.array([[(nS_q - nS_)/h, (nS_s - nS_)/h],
                      [((nQ_q - 0.4*nB_q) - (nQ_ - 0.4*nB_))/h, ((nQ_s - 0.4*nB_s) - (nQ_ - 0.4*nB_))/h]])
        dm = -np.linalg.solve(J, np.array([nS_, nQ_ - 0.4*nB_]))
        mQ_sbH += dm[0]; mS_sbH += dm[1]
    sb_check = {
        "analytic": sb_lim,
        "num_muQ0_rS": float(mS_sb0 / muB_sb),
        "err_muQ0": float(abs(mS_sb0 / muB_sb - sb_lim["muQ0_exact"])),
        "num_HIC_rQ": float(mQ_sbH / muB_sb),
        "num_HIC_rS": float(mS_sbH / muB_sb),
        "err_HIC_rQ": float(abs(mQ_sbH / muB_sb - sb_lim["HIC_muB_to_0"]["muQ_over_muB"])),
        "err_HIC_rS": float(abs(mS_sbH / muB_sb - sb_lim["HIC_muB_to_0"]["muS_over_muB"])),
    }

    # HRG Bessel series convergence (K_max = 5, 10, 20, 40) + QvdW analytic vs FD check
    hrg_bessel_conv = {}
    for K in [5, 10, 20, 40]:
        h = QuantumHRG(lists["PDG2020_TF"], Kmax=K)
        mQ_, mS_, rQ_, rS_, th_ = h.solve_neutrality(140.0, 500.0, mode="HIC")
        hrg_bessel_conv[f"K={K}"] = {"muQ": mQ_, "muS": mS_, "rS": rS_, "chi2S": th_["chi2S"]}
    h_qvdw_chk = QuantumHRG(lists["PDG2020_TF"], a_MeVfm3=329.0, b_fm3=3.42, Kmax=20)
    th0 = h_qvdw_chk.thermo(140.0, 450.0, -10.0, 100.0)
    ep = 1e-4
    nB_fd = (h_qvdw_chk.thermo(140.0, 450.0+ep, -10.0, 100.0)["P"] - h_qvdw_chk.thermo(140.0, 450.0-ep, -10.0, 100.0)["P"])/(2*ep)
    nS_fd = (h_qvdw_chk.thermo(140.0, 450.0, -10.0, 100.0+ep)["P"] - h_qvdw_chk.thermo(140.0, 450.0, -10.0, 100.0-ep)["P"])/(2*ep)
    c2S_fd = (h_qvdw_chk.thermo(140.0, 450.0, -10.0, 100.0+ep)["nS"] - h_qvdw_chk.thermo(140.0, 450.0, -10.0, 100.0-ep)["nS"])/(2*ep*140.0**2)
    qvdw_deriv_chk = {
        "rel_err_nB": float(abs(th0["nB"] - nB_fd)/abs(nB_fd)),
        "rel_err_nS": float(abs(th0["nS"] - nS_fd)/abs(nS_fd)),
        "rel_err_chi2S": float(abs(th0["chi2S"] - c2S_fd)/abs(c2S_fd)),
    }

    # Chiral model quadrature convergence (N_p = 60, 100, 160, 240; rely on 160, check 240)
    chiral_quad_conv = {}
    for Np in [60, 100, 160, 240]:
        mc = ChiralModel2p1(arch="PQM", ptype=2, T0_zero=172.05, m_sigma_pqm=500.0, include_mesons=True, Np=Np)
        rc = mc.solve_real(129.0, 500.0, mode="HIC")
        chiral_quad_conv[f"Np={Np}"] = {
            "muQ": rc["muQ"], "muS": rc["muS"], "rS": rc["rS"],
            "chi2S": rc["chi2S"], "chi_l": rc["chi_l"], "Phi": rc["Phi"],
        }
    # Imaginary vs real analyticity continuity check at thB = 0.02 vs muB = 0
    m_cont = ChiralModel2p1(arch="PQM", ptype=2, T0_zero=172.05, m_sigma_pqm=500.0, include_mesons=True, Np=160)
    r_real0 = m_cont.solve_real(157.5, 0.0, mode="muQ0")
    r_imag_sm = m_cont.solve_imag(157.5, 0.02)
    imag_real_cont = {
        "real_muB0_rS": r_real0["rS"], "imag_thB002_rS": r_imag_sm["rS"],
        "diff_rS": float(abs(r_real0["rS"] - r_imag_sm["rS"])),
        "real_muB0_chi2S": r_real0["chi2S"], "imag_thB002_chi2S": r_imag_sm["chi2S"],
        "diff_chi2S": float(abs(r_real0["chi2S"] - r_imag_sm["chi2S"])),
    }

    # Explicit variational stationarity (grad_X Omega = 0) & thermodynamic consistency (n_i = -dOmega/dmu_i) audit
    def audit_model_variational(mod_obj, T_chk, muB_chk):
        r_ = mod_obj.solve_real(T_chk, muB_chk, mode="HIC")
        n_gap = 8 if mod_obj.gV > 0.0 else 5
        Xg = r_["Y"][:n_gap]; mQ_ = r_["muQ"]; mS_ = r_["muS"]
        res_, _, _, _, nB_, nQ_, nS_, _, _, _ = mod_obj._eval_core_real(Xg, T_chk, muB_chk, mQ_, mS_)
        # Scaled gradient check: dOmega/dX_j normalized by T^3 (fields) or T^4 (Polyakov) or (gV*1e6*T^3) (vector)
        grad_scaled = []
        for j in range(n_gap):
            h_ = 1e-5 * max(1.0, abs(Xg[j]))
            Xp = Xg.copy(); Xp[j] += h_; Xm = Xg.copy(); Xm[j] -= h_
            g_ = (mod_obj._eval_core_real(Xp, T_chk, muB_chk, mQ_, mS_)[1]
                  - mod_obj._eval_core_real(Xm, T_chk, muB_chk, mQ_, mS_)[1]) / (2.0 * h_)
            scale_ = (T_chk ** 4) if j in (3, 4) else (1e6 * T_chk if mod_obj.arch == "PNJL" else (T_chk ** 3))
            grad_scaled.append(abs(g_) / scale_)
        # Total -dOmega/dmu_i via full gap re-solve (verifies envelope theorem + exact densities)
        hm = 1e-3
        def _om_eq(mB_v, mQ_v, mS_v):
            rs_ = mod_obj.solve_real(T_chk, mB_v, mode="fixed", muQ_fixed=mQ_v, muS_fixed=mS_v, Y_init=Xg)
            return mod_obj._eval_core_real(rs_["Y"][:n_gap], T_chk, mB_v, mQ_v, mS_v)[1]
        nB_fd_ = -(_om_eq(muB_chk + hm, mQ_, mS_) - _om_eq(muB_chk - hm, mQ_, mS_)) / (2.0 * hm)
        nQ_fd_ = -(_om_eq(muB_chk, mQ_ + hm, mS_) - _om_eq(muB_chk, mQ_ - hm, mS_)) / (2.0 * hm)
        nS_fd_ = -(_om_eq(muB_chk, mQ_, mS_ + hm) - _om_eq(muB_chk, mQ_, mS_ - hm)) / (2.0 * hm)
        out = {
            "T_MeV": T_chk, "muB_MeV": muB_chk,
            "max_gap_res": float(np.max(np.abs(res_))),
            "max_scaled_grad_Om": float(max(grad_scaled)),
            "rel_err_nB": float(abs(nB_ - nB_fd_) / abs(nB_)),
            "rel_err_nQ_over_nB": float(abs(nQ_ - nQ_fd_) / abs(nB_)),
            "rel_err_nS_over_nB": float(abs(nS_ - nS_fd_) / abs(nB_)),
        }
        assert out["max_gap_res"] < 1e-10, f"Gap residual failed: {out}"
        assert out["max_scaled_grad_Om"] < 1e-5, f"Stationarity grad_X Omega failed: {out}"
        assert out["rel_err_nB"] < 1e-7 and out["rel_err_nQ_over_nB"] < 1e-7 and out["rel_err_nS_over_nB"] < 1e-7, f"Thermo consistency failed: {out}"
        return out

    # Also verify imaginary-muB stationarity & dOmega/dtheta_S = 0 at theta_B = 2.75 for PQM and PNJL (incl. vector gVs)
    def audit_model_imag_variational(mod_obj, T_chk, thB_chk=2.75):
        n_gap = 6 if mod_obj.gV > 0.0 else 4
        T_start = 145.0 if mod_obj.arch == "PQM" else 170.0
        Yc_im = None
        for T_step in np.linspace(T_start, T_chk, 12):
            r_step = mod_obj.solve_imag(float(T_step), thB_chk, Y_init=Yc_im)
            if r_step is not None: Yc_im = r_step["Y"]
        Xi_chk = Yc_im[:n_gap]; thS_chk = Yc_im[n_gap]
        r_im_chk, _, _ = mod_obj._eval_core_imag(Xi_chk, T_chk, thB_chk, thS_chk)
        grad_im_sc = []
        for j in range(n_gap):
            h_ = 1e-6 * max(1.0, abs(Xi_chk[j]))
            Xp = Xi_chk.copy(); Xp[j] += h_; Xm = Xi_chk.copy(); Xm[j] -= h_
            g_ = (mod_obj._eval_core_imag(Xp, T_chk, thB_chk, thS_chk)[1]
                  - mod_obj._eval_core_imag(Xm, T_chk, thB_chk, thS_chk)[1]) / (2.0 * h_)
            sc_ = (T_chk ** 4) if j in (2, 3) else ((1e6 * T_chk) if mod_obj.arch == "PNJL" else (T_chk ** 3))
            grad_im_sc.append(abs(g_) / sc_)
        ht_chk = 1e-5
        dthS_fd = (mod_obj._eval_core_imag(Xi_chk, T_chk, thB_chk, thS_chk + ht_chk)[1]
                   - mod_obj._eval_core_imag(Xi_chk, T_chk, thB_chk, thS_chk - ht_chk)[1]) / (2.0 * ht_chk)
        # Also verify analyticity continuity at thB = 0.02 vs muB = 0
        T_c_chk = 157.5 if mod_obj.arch == "PQM" else 182.56
        rr0 = mod_obj.solve_real(T_c_chk, 0.0, mode="muQ0")
        ri0 = mod_obj.solve_imag(T_c_chk, 0.02)
        out = {
            "T_MeV": T_chk, "theta_B": thB_chk,
            "max_gap_res": float(np.max(np.abs(r_im_chk))),
            "max_scaled_grad_Om": float(max(grad_im_sc)),
            "dOm_dthS_fd_over_T4": float(abs(dthS_fd) / (T_chk ** 4)),
            "cont_thB002_diff_rS": float(abs(rr0["rS"] - ri0["rS"])),
            "cont_thB002_diff_chi2S": float(abs(rr0["chi2S"] - ri0["chi2S"])),
        }
        assert out["max_gap_res"] < 1e-10 and out["max_scaled_grad_Om"] < 1e-5 and out["dOm_dthS_fd_over_T4"] < 1e-7, f"Imag var failed: {out}"
        assert out["cont_thB002_diff_rS"] < 1e-5 and out["cont_thB002_diff_chi2S"] < 1e-5, f"Imag-real continuity failed: {out}"
        return out

    m_pnjl0 = ChiralModel2p1(arch="PNJL", ptype=1, T0_zero=155.0, gv_ratio=0.0, vec_mode="diag", Np=160)
    m_pnjls = ChiralModel2p1(arch="PNJL", ptype=1, T0_zero=155.0, gv_ratio=0.25, vec_mode="singlet", Np=160)
    m_pqm_gvs = ChiralModel2p1(arch="PQM", ptype=2, T0_zero=172.05, m_sigma_pqm=500.0, include_mesons=True, gv_ratio=0.25, vec_mode="singlet", Np=160)
    thermo_variational_audit = {
        "PQM500+PS-LFKRS_real_HIC": audit_model_variational(m_cont, 129.0, 500.0),
        "PQM500+PS-LFKRS_imag_thB2.75": audit_model_imag_variational(m_cont, 177.25, 2.75),
        "PQM500+PS-LFKRS(mu)_real_HIC": audit_model_variational(
            ChiralModel2p1(arch="PQM", ptype=2, T0_zero=172.05, m_sigma_pqm=500.0, include_mesons=True, backreact_T0=True, Np=160),
            122.0, 500.0),
        "PQM500+PS-LFKRS(gVs=0.25)_real_HIC": audit_model_variational(m_pqm_gvs, 134.5, 500.0),
        "PQM500+PS-LFKRS(gVs=0.25)_imag_thB2.75": audit_model_imag_variational(m_pqm_gvs, 172.5, 2.75),
        "PNJL-Poly(gV=0)_real_HIC": audit_model_variational(m_pnjl0, 160.0, 500.0),
        "PNJL-Poly(gV=0)_imag_thB2.75": audit_model_imag_variational(m_pnjl0, 195.0, 2.75),
        "PNJL-Poly(gVs=0.25)_real_HIC": audit_model_variational(m_pnjls, 167.0, 500.0),
        "PNJL-Poly(gVs=0.25)_imag_thB2.75": audit_model_imag_variational(m_pnjls, 195.0, 2.75),
    }

    print(f"  SB check: muQ=0 err={sb_check['err_muQ0']:.2e}, HIC rQ={sb_check['num_HIC_rQ']:.6f} (err {sb_check['err_HIC_rQ']:.2e}), rS={sb_check['num_HIC_rS']:.6f} (err {sb_check['err_HIC_rS']:.2e})")
    print(f"  HRG Bessel |K20-K40|: d(rS)={abs(hrg_bessel_conv['K=20']['rS']-hrg_bessel_conv['K=40']['rS']):.2e} | QvdW deriv err={qvdw_deriv_chk['rel_err_chi2S']:.2e}")
    print(f"  Chiral quad |Np160-Np240|: d(rS)={abs(chiral_quad_conv['Np=160']['rS']-chiral_quad_conv['Np=240']['rS']):.2e}, d(chi2S)={abs(chiral_quad_conv['Np=160']['chi2S']-chiral_quad_conv['Np=240']['chi2S']):.2e}")
    print(f"  Imag-Real continuity (T=157.5, thB=0.02 vs muB=0): d(rS)={imag_real_cont['diff_rS']:.2e}, d(chi2S)={imag_real_cont['diff_chi2S']:.2e}")
    for ak, av in thermo_variational_audit.items():
        if "rel_err_nB" in av:
            print(f"  Thermo/Var [{ak}]: grad={av['max_scaled_grad_Om']:.2e}, err_nB={av['rel_err_nB']:.2e}, err_nQ={av['rel_err_nQ_over_nB']:.2e}, err_nS={av['rel_err_nS_over_nB']:.2e}")
        else:
            print(f"  Thermo/Var [{ak}]: grad={av['max_scaled_grad_Om']:.2e}, dOm/dthS={av['dOm_dthS_fd_over_T4']:.2e}")

    # --------------------------------------------------------------------------
    # MODULE 1: QUANTUM HRG, EV-HRG, QvdW-HRG & LYSENKO FREEZE-OUT AUDIT
    # --------------------------------------------------------------------------
    print("\n[1] HRG SPECTRUM, BARYON-REPULSION & ELECTRIC-CHARGE AUDIT (T0 = 158 MeV)")
    hrg_configs = [
        ("Ideal_PDG2020_TF", "PDG2020_TF", 0.0, 0.0),
        ("Ideal_PDG2025_TF", "PDG2025_TF", 0.0, 0.0),
        ("Ideal_PDGHRG2020", "PDGHRG2020", 0.0, 0.0),
        ("Ideal_QMHRG2020",  "QMHRG2020",  0.0, 0.0),
        ("EV_b1.0_PDG2020",  "PDG2020_TF", 0.0, 1.0),
        ("EV_b1.0_QMHRG2020","QMHRG2020",  0.0, 1.0),
        ("EV_b3.42_PDG2020", "PDG2020_TF", 0.0, 3.42),
        ("QvdW_PDG2020",     "PDG2020_TF", 329.0, 3.42),
        ("QvdW_QMHRG2020",   "QMHRG2020",  329.0, 3.42),
    ]
    muB_grid_hrg = [0.0, 100.0, 200.0, 300.0, 350.0, 400.0, 450.0, 500.0, 550.0, 600.0]
    hrg_results = {}
    hrg_objs = {}
    for label, lname, a, b in hrg_configs:
        h = QuantumHRG(lists[lname], a_MeVfm3=a, b_fm3=b, Kmax=20)
        hrg_objs[label] = h
        _, _, rQ0_0, rS0_0, th0_0 = h.solve_neutrality(158.0, 0.0, mode="muQ0")
        _, _, rQ0_H, rS0_H, th0_H = h.solve_neutrality(158.0, 0.0, mode="HIC")
        c2S0 = th0_0["chi2S"]
        contours = {}
        for mB in muB_grid_hrg:
            if mB == 0.0:
                contours["0"] = {
                    "T_rS_muQ0": 158.0, "T_rS_HIC": 158.0, "dT_Q_rS": 0.0,
                    "roots_rS_muQ0": [158.0], "roots_rS_HIC": [158.0],
                    "T_c2S_muQ0": 158.0, "T_c2S_HIC": 158.0, "dT_Q_c2S": 0.0,
                }
            else:
                ng_rS = 61 if (b > 0.0) else 31  # dT = 2.5 MeV for non-monotonic EV/QvdW, 5.0 MeV for monotonic Ideal
                rts_r0 = h.contour_T_all(mB, rS0_0, "muS_over_muB", "muQ0", 50.0, 200.0, n_grid=ng_rS)
                rts_rH = h.contour_T_all(mB, rS0_H, "muS_over_muB", "HIC", 50.0, 200.0, n_grid=ng_rS)
                Tr0 = rts_r0[0] if rts_r0 else float("nan")
                TrH = rts_rH[0] if rts_rH else float("nan")
                Tc0 = h.contour_T(mB, c2S0, "chi2S", "muQ0", 50.0, 200.0, n_grid=16)
                TcH = h.contour_T(mB, c2S0, "chi2S", "HIC", 50.0, 200.0, n_grid=16)
                contours[f"{int(mB)}"] = {
                    "T_rS_muQ0": Tr0, "T_rS_HIC": TrH, "dT_Q_rS": TrH - Tr0,
                    "roots_rS_muQ0": rts_r0, "roots_rS_HIC": rts_rH,
                    "T_c2S_muQ0": Tc0, "T_c2S_HIC": TcH, "dT_Q_c2S": TcH - Tc0,
                }
        # Record fine turnover profile rS(T) at muB = 400 and 500 MeV (dT = 2.5 MeV on [90, 190], exact Bessel cache subset)
        Ts_prof = np.linspace(90.0, 190.0, 41)
        prof_400 = [h.solve_neutrality(float(T), 400.0, "muQ0")[3] for T in Ts_prof]
        prof_500 = [h.solve_neutrality(float(T), 500.0, "muQ0")[3] for T in Ts_prof]
        prof_400_H = [h.solve_neutrality(float(T), 400.0, "HIC")[3] for T in Ts_prof]
        prof_500_H = [h.solve_neutrality(float(T), 500.0, "HIC")[3] for T in Ts_prof]
        hrg_results[label] = {
            "n_states": len(lists[lname]["m"]), "a_MeVfm3": a, "b_fm3": b,
            "rS0_muQ0": rS0_0, "rS0_HIC": rS0_H, "drS0_Q": rS0_H - rS0_0, "rQ0_HIC": rQ0_H,
            "chi2S0": c2S0, "contours": contours,
            "T_profile_grid": Ts_prof.tolist(),
            "rS_profile_muB400": prof_400, "rS_profile_muB500": prof_500,
            "max_rS_muB400": float(max(prof_400)), "max_rS_muB500": float(max(prof_500)),
            "max_rS_muB400_HIC": float(max(prof_400_H)), "max_rS_muB500_HIC": float(max(prof_500_H)),
        }
        c4 = contours["400"]; c5 = contours["500"]
        print(f"  {label:18s}: rS0={rS0_0:.4f} (HIC {rS0_H:.4f}, d={rS0_H-rS0_0:+.4f}), c2S0={c2S0:.4f} | "
              f"rS T(400)={c4['T_rS_muQ0']:6.2f} [HIC {c4['T_rS_HIC']:6.2f}], T(500)={c5['T_rS_muQ0']:6.2f} [HIC {c5['T_rS_HIC']:6.2f}] | "
              f"c2S T(500)={c5['T_c2S_muQ0']:6.2f} [HIC {c5['T_c2S_HIC']:6.2f}]", flush=True)

    # Ideal HRG exact muB^2=0 curvatures and imaginary-muB benchmark (demonstrates strange-baryon role in kappa2_chi2S)
    hrg_imag_audit = {}
    for hlabel in ["Ideal_PDG2020_TF", "Ideal_QMHRG2020"]:
        ho = hrg_objs[hlabel]
        rS0_h = hrg_results[hlabel]["rS0_muQ0"]
        c2S0_h = hrg_results[hlabel]["chi2S0"]
        k2_rS_h = compute_contour_kappa2(lambda m: ho.contour_T(m, rS0_h, "muS_over_muB", "muQ0", 140.0, 165.0, 15), 158.0)
        k2_c2S_h = compute_contour_kappa2(lambda m: ho.contour_T(m, c2S0_h, "chi2S", "muQ0", 140.0, 165.0, 15), 158.0)
        im_h = {}
        for thB in [1.0, 1.5, 2.0, 2.5, 2.75]:
            T_rS_i = float(brentq(lambda T: ho.solve_neutrality_imag_ideal(T, thB)[0] - rS0_h, 130.0, 225.0, xtol=1e-5))
            T_c2S_i = float(brentq(lambda T: ho.solve_neutrality_imag_ideal(T, thB)[1] - c2S0_h, 130.0, 225.0, xtol=1e-5))
            im_h[f"{thB:.2f}"] = {"T_proxy_rS": T_rS_i, "T_proxy_c2S": T_c2S_i}
        hrg_imag_audit[hlabel] = {"kappa2_rS": k2_rS_h, "kappa2_chi2S": k2_c2S_h, "imag": im_h}
        print(f"  Ideal HRG curvatures [{hlabel}]: k2_rS={k2_rS_h:.5f}, k2_chi2S={k2_c2S_h:.5f} | "
              f"imag thB=2.75: T_rS={im_h['2.75']['T_proxy_rS']:.2f}, T_c2S={im_h['2.75']['T_proxy_c2S']:.2f} MeV", flush=True)

    # Compute Lysenko et al. (2025, 2408.06473) constant eps/n = 0.951^{+0.009}_{-0.011} GeV freeze-out curves
    # Note: calibrated to PDG2020_TF Ideal HRG (and also cross-checked with QvdW_PDG2020)
    h_id_pdg = hrg_objs["Ideal_PDG2020_TF"]
    h_qvdw_pdg = hrg_objs["QvdW_PDG2020"]
    # Note: Lysenko 2025 uses Thermal-FIST PDG2020 with Breit-Wigner widths where eps/n=0.951 gives T(0)=160 MeV;
    # in zero-width PDG2020_TF, check exact eps/n at T=158 and 160 MeV and also evaluate exact eps/n = 951 (+9/-11) MeV!
    epn_158 = h_id_pdg.thermo(158.0, 0.0)["eps"] / h_id_pdg.thermo(158.0, 0.0)["n_tot"]
    epn_160 = h_id_pdg.thermo(160.0, 0.0)["eps"] / h_id_pdg.thermo(160.0, 0.0)["n_tot"]
    lysenko_curves = {"epn_T158_MeV": epn_158, "epn_T160_MeV": epn_160, "points": {}}
    for mB in [0.0, 100.0, 200.0, 300.0, 350.0, 400.0, 450.0, 500.0, 550.0, 600.0]:
        # Anchor at exact T(0)=158.4 (or Lysenko's exact 951 +/- 10 MeV)
        T_c_H = h_id_pdg.contour_T(mB, 951.0, "eps_over_n", "HIC", 50.0, 200.0, n_grid=16)
        T_lo_H = h_id_pdg.contour_T(mB, 940.0, "eps_over_n", "HIC", 50.0, 200.0, n_grid=16)
        T_hi_H = h_id_pdg.contour_T(mB, 960.0, "eps_over_n", "HIC", 50.0, 200.0, n_grid=16)
        T_c_0 = h_id_pdg.contour_T(mB, 951.0, "eps_over_n", "muQ0", 50.0, 200.0, n_grid=16)
        T_qvdw_H = h_qvdw_pdg.contour_T(mB, 951.0, "eps_over_n", "HIC", 50.0, 200.0, n_grid=16)
        lysenko_curves["points"][f"{int(mB)}"] = {
            "T_HIC_951": T_c_H, "T_HIC_940": T_lo_H, "T_HIC_960": T_hi_H,
            "T_muQ0_951": T_c_0, "T_QvdW_HIC_951": T_qvdw_H,
        }
    print(f"  Lysenko (eps/n=0.951 GeV, zero-width PDG2020_TF): T(0)={lysenko_curves['points']['0']['T_HIC_951']:.2f}, "
          f"T(400)={lysenko_curves['points']['400']['T_HIC_951']:.2f} [{lysenko_curves['points']['400']['T_HIC_940']:.2f}-{lysenko_curves['points']['400']['T_HIC_960']:.2f}], "
          f"T(500)={lysenko_curves['points']['500']['T_HIC_951']:.2f} [{lysenko_curves['points']['500']['T_HIC_940']:.2f}-{lysenko_curves['points']['500']['T_HIC_960']:.2f}] MeV", flush=True)

    # Direct Breit-Wigner resonance-width sensitivity check using packaged PDG2020_list.dat width/threshold columns
    # (arctan-mapped Lorentzian quadrature with n_q=24, plus n_q=24 vs n_q=32 convergence assertion on eBW_full)
    bw_width_sensitivity = {}
    for bw_mode in ["zero", "rBW_2G", "eBW_2G", "eBW_full"]:
        sp_bw = lists["PDG2020_TF"] if bw_mode == "zero" else load_thermal_fist_bw(DATA_DIR / "PDG2020_list.dat", mode=bw_mode, n_q=24)
        h_bw = QuantumHRG(sp_bw, Kmax=20)
        _, _, _, rS0_bw, th0_bw = h_bw.solve_neutrality(158.0, 0.0, mode="muQ0")
        TrS5_bw = h_bw.contour_T(500.0, rS0_bw, "muS_over_muB", "muQ0", 80.0, 180.0, n_grid=21)
        bw_width_sensitivity[bw_mode] = {
            "rS0_muQ0": rS0_bw, "chi2S0": th0_bw["chi2S"], "T_rS_500_muQ0": TrS5_bw,
            "lysenko_T0_HIC": h_bw.contour_T(0.0, 951.0, "eps_over_n", "HIC", 120.0, 180.0, n_grid=15),
            "lysenko_T400_HIC": h_bw.contour_T(400.0, 951.0, "eps_over_n", "HIC", 100.0, 170.0, n_grid=15),
            "lysenko_T450_HIC": h_bw.contour_T(450.0, 951.0, "eps_over_n", "HIC", 95.0, 165.0, n_grid=15),
            "lysenko_T500_HIC": h_bw.contour_T(500.0, 951.0, "eps_over_n", "HIC", 90.0, 160.0, n_grid=15),
        }
    sp_bw32 = load_thermal_fist_bw(DATA_DIR / "PDG2020_list.dat", mode="eBW_full", n_q=32)
    h_bw32 = QuantumHRG(sp_bw32, Kmax=20)
    _, _, _, rS0_32, _ = h_bw32.solve_neutrality(158.0, 0.0, mode="muQ0")
    TrS5_32 = h_bw32.contour_T(500.0, rS0_32, "muS_over_muB", "muQ0", 80.0, 180.0, n_grid=21)
    Tlys5_32 = h_bw32.contour_T(500.0, 951.0, "eps_over_n", "HIC", 90.0, 160.0, n_grid=15)
    bw_conv_rS = float(abs(bw_width_sensitivity["eBW_full"]["T_rS_500_muQ0"] - TrS5_32))
    bw_conv_lys = float(abs(bw_width_sensitivity["eBW_full"]["lysenko_T500_HIC"] - Tlys5_32))
    assert bw_conv_rS < 1e-3 and bw_conv_lys < 1e-3, f"BW quadrature failed convergence: {bw_conv_rS}, {bw_conv_lys}"
    bw_width_sensitivity["quad_conv_eBW_full_nq24_vs_nq32_MeV"] = {
        "diff_T_rS_500_muQ0": bw_conv_rS, "diff_lysenko_T500_HIC": bw_conv_lys
    }
    print(f"  Breit-Wigner width check [PDG2020, arctan n_q=24]: T_rS(500) zero={bw_width_sensitivity['zero']['T_rS_500_muQ0']:.2f}, "
          f"rBW_2G={bw_width_sensitivity['rBW_2G']['T_rS_500_muQ0']:.2f}, eBW_full={bw_width_sensitivity['eBW_full']['T_rS_500_muQ0']:.2f} "
          f"(|nq24-32|={bw_conv_rS:.2e}) | Lysenko T(500) zero={bw_width_sensitivity['zero']['lysenko_T500_HIC']:.2f}, "
          f"rBW_2G={bw_width_sensitivity['rBW_2G']['lysenko_T500_HIC']:.2f}, eBW_full={bw_width_sensitivity['eBW_full']['lysenko_T500_HIC']:.2f} MeV "
          f"(|nq24-32|={bw_conv_lys:.2e})", flush=True)

    # --------------------------------------------------------------------------
    # MODULE 2: LATTICE-CALIBRATED 2+1-FLAVOR CHIRAL MODEL SUITE
    # --------------------------------------------------------------------------
    print("\n[2] LATTICE-CALIBRATED 2+1-FLAVOR CHIRAL MODEL SUITE (Np=160)")
    chiral_specs = [
        ("PQM500+PS-LFKRS",     dict(arch="PQM",  ptype=2, T0_zero=172.05, m_sigma_pqm=500.0, include_mesons=True,  backreact_T0=False, Np=160)),
        ("PQM600+PS-LFKRS",     dict(arch="PQM",  ptype=2, T0_zero=145.0,  m_sigma_pqm=600.0, include_mesons=True,  backreact_T0=False, Np=160)),
        ("PQM500+PS-LFKRS(mu)", dict(arch="PQM",  ptype=2, T0_zero=172.05, m_sigma_pqm=500.0, include_mesons=True,  backreact_T0=True,  Np=160)),
        ("PNJL-Poly(gV=0)",     dict(arch="PNJL", ptype=1, T0_zero=155.0, gv_ratio=0.0,  vec_mode="diag",    Np=160)),
        ("PNJL-Poly(gVd=0.25)", dict(arch="PNJL", ptype=1, T0_zero=155.0, gv_ratio=0.25, vec_mode="diag",    Np=160)),
        ("PNJL-Poly(gVs=0.25)", dict(arch="PNJL", ptype=1, T0_zero=155.0, gv_ratio=0.25, vec_mode="singlet", Np=160)),
    ]
    muB_grid_chiral = [0.0, 200.0, 300.0, 350.0, 400.0, 450.0, 500.0, 550.0, 600.0, 650.0]
    chiral_results = {}
    chiral_objs = {}
    for name, kw in chiral_specs:
        tm = time.time()
        mod = ChiralModel2p1(**kw)
        chiral_objs[name] = mod
        T_hi_s = 190.0 if kw["arch"] == "PQM" else 210.0
        T_lo_s = 120.0 if kw["arch"] == "PQM" else 145.0
        r0 = mod.find_Tc_real(0.0, "muQ0", T_lo_s, T_hi_s, 35)
        r0H = mod.find_Tc_real(0.0, "HIC", r0["T_pk"] - 5.0, r0["T_pk"] + 5.0, 15)
        Tc0_m = r0["T_pk"]
        k2_sn, k2_0, k2_rat = compute_kappa2_ratio(mod, Tc0_m)
        # Exact muB^2=0 contour curvatures for const-muS/muB and const-chi2S + slopes at (Tc0, 0)
        k2_rS = compute_contour_kappa2(
            lambda m: mod.contour_T_real(m, r0["rS"], "rS", "muQ0", Tc0_m - 25.0, Tc0_m + 15.0), Tc0_m)
        k2_c2S = compute_contour_kappa2(
            lambda m: mod.contour_T_real(m, r0["chi2S"], "chi2S", "muQ0", Tc0_m - 25.0, Tc0_m + 15.0), Tc0_m)
        rp_sl = mod.solve_real(Tc0_m + 1.0, 0.0, mode="muQ0")
        rm_sl = mod.solve_real(Tc0_m - 1.0, 0.0, mode="muQ0")
        drS_dT0 = float((rp_sl["rS"] - rm_sl["rS"]) / 2.0)
        dc2S_dT0 = float((rp_sl["chi2S"] - rm_sl["chi2S"]) / 2.0)

        real_pts = {}
        for mB in muB_grid_chiral:
            if mB == 0.0:
                real_pts["0"] = {
                    "Tchi_muQ0": r0["T_pk"], "Tchi_HIC": r0H["T_pk"], "dT_Q": 0.0,
                    "rS_muQ0": r0["rS"], "rS_HIC": r0H["rS"], "drS_Q": r0H["rS"] - r0["rS"],
                    "rQ_HIC": r0H["rQ"], "chi2S_muQ0": r0["chi2S"], "chi_l": r0["chi_l"],
                    "T_proxy_rS": r0["T_pk"], "dT_proxy_rS": 0.0,
                    "T_proxy_c2S": r0["T_pk"], "dT_proxy_c2S": 0.0,
                    "Phi": r0["Phi"], "Phib": r0["Phib"], "mK": r0["mK"],
                }
                continue
            T_lo_m = 65.0 if kw["arch"] == "PQM" else 95.0
            r = mod.find_Tc_real(mB, "muQ0", T_lo_m, r0["T_pk"] + 3.0, 38)
            rH = mod.find_Tc_real(mB, "HIC", max(55.0, r["T_pk"] - 10.0), min(T_hi_s, r["T_pk"] + 10.0), 20)
            TrS_roots = mod.contour_T_real_all(mB, r0["rS"], "rS", "muQ0", T_lo_m, max(T_hi_s, 215.0))
            TrS = TrS_roots[0] if TrS_roots else float("nan")
            TcS = mod.contour_T_real(mB, r0["chi2S"], "chi2S", "muQ0", T_lo_m, max(T_hi_s, 215.0))
            real_pts[f"{int(mB)}"] = {
                "Tchi_muQ0": r["T_pk"], "Tchi_HIC": rH["T_pk"], "dT_Q": rH["T_pk"] - r["T_pk"],
                "rS_muQ0": r["rS"], "rS_HIC": rH["rS"], "drS_Q": rH["rS"] - r["rS"],
                "rQ_HIC": rH["rQ"], "chi2S_muQ0": r["chi2S"], "chi_l": r["chi_l"],
                "T_proxy_rS": TrS, "T_proxy_rS_all_roots": TrS_roots, "dT_proxy_rS": TrS - r["T_pk"],
                "T_proxy_c2S": TcS, "dT_proxy_c2S": TcS - r["T_pk"],
                "Phi": r["Phi"], "Phib": r["Phib"], "mpi": r["mpi"], "mK": r["mK"],
            }

        # Imaginary muB scan for ALL SIX chiral models (both PQM+PS and PNJL, theta_B in [0, 2.75])
        imag_pts = {}
        collapse_curves = {}
        T_im_lo = Tc0_m - 25.0
        T_im_hi = Tc0_m + (50.0 if kw["arch"] == "PQM" else 55.0)
        for thB in [0.0, 1.0, 1.5, 2.0, 2.5, 2.75]:
            if abs(thB) < 1e-9:
                imag_pts["0.00"] = {
                    "Tchi": Tc0_m, "rS": r0["rS"], "drS": 0.0,
                    "T_proxy_rS": Tc0_m, "T_proxy_rS_all_roots": [Tc0_m], "dT_proxy_rS": 0.0,
                    "max_rS_on_grid": r0["rS"],
                    "chi2S": r0["chi2S"], "dchi2S": 0.0,
                    "T_proxy_c2S": Tc0_m, "T_proxy_c2S_all_roots": [Tc0_m], "dT_proxy_c2S": 0.0,
                    "chi_l": r0["chi_l"],
                }
                if name == "PQM500+PS-LFKRS":
                    Ts_im = np.linspace(Tc0_m - 22.0, Tc0_m + 38.0, 36)
                    scan = []
                    Yc = None
                    for T in Ts_im:
                        ri = mod.solve_imag(float(T), 0.0, Y_init=Yc)
                        if ri is not None:
                            Yc = ri["Y"]
                            scan.append((float(T), ri["rS"], ri["chi2S"], ri["chi_l"]))
                    collapse_curves["0.00"] = {
                        "T": [s[0] for s in scan], "rS": [s[1] for s in scan],
                        "chi2S": [s[2] for s in scan], "chi_l": [s[3] for s in scan],
                    }
                continue
            Ts_im = np.linspace(T_im_lo, T_im_hi, 46)
            scan = []
            Yc = None
            for T in Ts_im:
                ri = mod.solve_imag(float(T), thB, Y_init=Yc)
                if ri is not None:
                    Yc = ri["Y"]
                    scan.append((float(T), ri["rS"], ri["chi2S"], ri["chi_l"], ri["Y"].copy()))
            ip = int(np.argmax([s[3] for s in scan]))
            T_c_im = scan[ip][0]
            Y_seed = scan[max(0, ip - 1)][4]
            a_im, b_im = max(T_im_lo, T_c_im - 2.5), min(T_im_hi, T_c_im + 2.5)
            gr = (np.sqrt(5.0) - 1.0) / 2.0
            def _fn_im(T, _Ys=Y_seed):
                rx = mod.solve_imag(float(T), thB, Y_init=_Ys)
                return rx["chi_l"] if (rx is not None and rx["chi_l"] > 0) else -1e30
            c_im, d_im = b_im - gr * (b_im - a_im), a_im + gr * (b_im - a_im)
            fc_im, fd_im = _fn_im(c_im), _fn_im(d_im)
            for _ in range(20):
                if fc_im < fd_im:
                    a_im = c_im; c_im = d_im; fc_im = fd_im; d_im = a_im + gr * (b_im - a_im); fd_im = _fn_im(d_im)
                else:
                    b_im = d_im; d_im = c_im; fd_im = fc_im; c_im = b_im - gr * (b_im - a_im); fc_im = _fn_im(c_im)
            Tpk_im = float(0.5 * (a_im + b_im))
            best_im = mod.solve_imag(Tpk_im, thB, Y_init=Y_seed)

            # Locate exact constant-muS/muB and constant-chi2S contour roots at imaginary muB
            rS_roots_im = []
            c2S_roots_im = []
            for ii in range(len(scan) - 1):
                if (scan[ii][1] - r0["rS"]) * (scan[ii + 1][1] - r0["rS"]) <= 0.0:
                    rt = float(brentq(
                        lambda T, _Y=scan[ii][4]: mod.solve_imag(T, thB, Y_init=_Y)["rS"] - r0["rS"],
                        scan[ii][0], scan[ii + 1][0], xtol=1e-4))
                    if not rS_roots_im or abs(rt - rS_roots_im[-1]) > 1e-3:
                        rS_roots_im.append(rt)
                if (scan[ii][2] - r0["chi2S"]) * (scan[ii + 1][2] - r0["chi2S"]) <= 0.0:
                    rt = float(brentq(
                        lambda T, _Y=scan[ii][4]: mod.solve_imag(T, thB, Y_init=_Y)["chi2S"] - r0["chi2S"],
                        scan[ii][0], scan[ii + 1][0], xtol=1e-4))
                    if not c2S_roots_im or abs(rt - c2S_roots_im[-1]) > 1e-3:
                        c2S_roots_im.append(rt)
            TrS_im = rS_roots_im[0] if rS_roots_im else float("nan")
            Tc2S_im = c2S_roots_im[0] if c2S_roots_im else float("nan")
            imag_pts[f"{thB:.2f}"] = {
                "Tchi": Tpk_im, "rS": best_im["rS"], "drS": best_im["rS"] - r0["rS"],
                "T_proxy_rS": TrS_im, "T_proxy_rS_all_roots": rS_roots_im,
                "dT_proxy_rS": TrS_im - Tpk_im if np.isfinite(TrS_im) else float("nan"),
                "max_rS_on_grid": float(max(s[1] for s in scan)),
                "chi2S": best_im["chi2S"], "dchi2S": best_im["chi2S"] - r0["chi2S"],
                "T_proxy_c2S": Tc2S_im, "T_proxy_c2S_all_roots": c2S_roots_im,
                "dT_proxy_c2S": Tc2S_im - Tpk_im if np.isfinite(Tc2S_im) else float("nan"),
                "chi_l": best_im["chi_l"],
            }
            if name == "PQM500+PS-LFKRS" and thB in (1.5, 2.0, 2.5, 2.75):
                collapse_curves[f"{thB:.2f}"] = {
                    "T": [s[0] for s in scan], "rS": [s[1] for s in scan],
                    "chi2S": [s[2] for s in scan], "chi_l": [s[3] for s in scan],
                }

        # Exact O(muB^2) leading-order vs higher-order decomposition of proxy drift:
        # Delta T_proxy(x0) = a1 * x0 + residual, where x0 = (muB / Tc0)^2 and a1 = Tc0 * (k2_Tchi - k2_proxy)
        a1_rS = float(Tc0_m * (k2_sn - k2_rS))
        a1_c2S = float(Tc0_m * (k2_sn - k2_c2S))
        im275 = imag_pts["2.75"]
        x0_im275 = -((2.75 * im275["Tchi"] / Tc0_m) ** 2)
        x0_r400 = (400.0 / Tc0_m) ** 2
        x0_r500 = (500.0 / Tc0_m) ** 2
        o_muB2_decomp = {
            "a1_rS_MeV": a1_rS, "a1_chi2S_MeV": a1_c2S,
            "imag_2.75": {
                "x0": float(x0_im275),
                "chi2S_total": float(im275["dT_proxy_c2S"]), "chi2S_O_muB2": float(a1_c2S * x0_im275),
                "chi2S_resid": float(im275["dT_proxy_c2S"] - a1_c2S * x0_im275),
                "rS_total": float(im275["dT_proxy_rS"]), "rS_O_muB2": float(a1_rS * x0_im275),
            },
            "real_400": {
                "x0": float(x0_r400),
                "chi2S_total": float(real_pts["400"]["dT_proxy_c2S"]), "chi2S_O_muB2": float(a1_c2S * x0_r400),
                "chi2S_O_muB2_frac": float((a1_c2S * x0_r400) / real_pts["400"]["dT_proxy_c2S"]),
                "rS_total": float(real_pts["400"]["dT_proxy_rS"]), "rS_O_muB2": float(a1_rS * x0_r400),
            },
            "real_500": {
                "x0": float(x0_r500),
                "chi2S_total": float(real_pts["500"]["dT_proxy_c2S"]), "chi2S_O_muB2": float(a1_c2S * x0_r500),
                "chi2S_O_muB2_frac": float((a1_c2S * x0_r500) / real_pts["500"]["dT_proxy_c2S"]),
                "rS_total": float(real_pts["500"]["dT_proxy_rS"]), "rS_O_muB2": float(a1_rS * x0_r500),
            },
        }

        chiral_results[name] = {
            "Tc0": Tc0_m, "rS0_muQ0": r0["rS"], "rS0_HIC": r0H["rS"], "chi2S0": r0["chi2S"],
            "kappa2_nS0": k2_sn, "kappa2_muS0": k2_0, "kappa2_ratio": k2_rat,
            "kappa2_proxy_rS": k2_rS, "kappa2_proxy_chi2S": k2_c2S,
            "drS_dT_at_Tc0": drS_dT0, "dchi2S_dT_at_Tc0": dc2S_dT0,
            "o_muB2_decomposition": o_muB2_decomp,
            "real": real_pts, "imag": imag_pts, "collapse_curves": collapse_curves,
        }
        p5 = real_pts["500"]
        print(f"  {name:20s} ({time.time()-tm:4.1f}s): Tc0={Tc0_m:5.1f} | k2(chi/rS/c2S)={k2_sn:.4f}/{k2_rS:.4f}/{k2_c2S:.4f} | "
              f"imag2.75: dT_rS={im275['dT_proxy_rS']:+6.2f}, dT_c2S={im275['dT_proxy_c2S']:+6.2f} | "
              f"real500: dT_rS={p5['dT_proxy_rS']:+6.2f}, dT_c2S={p5['dT_proxy_c2S']:+6.2f} (O(mu2) {100*o_muB2_decomp['real_500']['chi2S_O_muB2_frac']:.0f}%)", flush=True)

    # Calibration cross-check: flavor-singlet vector repulsion gVs = 0.10, 0.25 inside lattice-Tc(0)-matched PQM500+PS-LFKRS
    pqm500_gvs_check = {}
    for gv_val in [0.10, 0.25]:
        mgv = ChiralModel2p1(arch="PQM", ptype=2, T0_zero=172.05, m_sigma_pqm=500.0,
                             include_mesons=True, gv_ratio=gv_val, vec_mode="singlet", Np=160)
        r0g = mgv.find_Tc_real(0.0, "muQ0", 140.0, 175.0, 25)
        Tc0_g = r0g["T_pk"]
        k2_chi_g, _, _ = compute_kappa2_ratio(mgv, Tc0_g)
        k2_rS_g = compute_contour_kappa2(
            lambda m: mgv.contour_T_real(m, r0g["rS"], "rS", "muQ0", Tc0_g - 25.0, Tc0_g + 15.0), Tc0_g)
        r4g = mgv.find_Tc_real(400.0, "muQ0", 90.0, 165.0, 30)
        r5g = mgv.find_Tc_real(500.0, "muQ0", 80.0, 165.0, 30)
        rts4g = mgv.contour_T_real_all(400.0, r0g["rS"], "rS", "muQ0", 80.0, 215.0)
        rts5g = mgv.contour_T_real_all(500.0, r0g["rS"], "rS", "muQ0", 80.0, 215.0)
        # Check imaginary muB at thB = 2.75 with exact golden-section Tchi refinement
        Ts_g = np.linspace(145.0, 205.0, 25)
        scan_g = []; Yc_g = None
        for T in Ts_g:
            rg_i = mgv.solve_imag(float(T), 2.75, Y_init=Yc_g)
            if rg_i is not None:
                Yc_g = rg_i["Y"]; scan_g.append((float(T), rg_i["rS"], rg_i["chi_l"], rg_i["Y"].copy()))
        ip_g = int(np.argmax([s[2] for s in scan_g]))
        a_g, b_g = max(145.0, scan_g[ip_g][0] - 2.5), min(205.0, scan_g[ip_g][0] + 2.5)
        Ys_g = scan_g[max(0, ip_g - 1)][3]
        gr = (np.sqrt(5.0) - 1.0) / 2.0
        def _fn_g(T, _Ys=Ys_g):
            rx = mgv.solve_imag(float(T), 2.75, Y_init=_Ys)
            return rx["chi_l"] if (rx is not None and rx["chi_l"] > 0) else -1e30
        c_g, d_g = b_g - gr * (b_g - a_g), a_g + gr * (b_g - a_g)
        fc_g, fd_g = _fn_g(c_g), _fn_g(d_g)
        for _ in range(18):
            if fc_g < fd_g:
                a_g = c_g; c_g = d_g; fc_g = fd_g; d_g = a_g + gr * (b_g - a_g); fd_g = _fn_g(d_g)
            else:
                b_g = d_g; d_g = c_g; fd_g = fc_g; c_g = b_g - gr * (b_g - a_g); fc_g = _fn_g(c_g)
        Tchi_im_g = float(0.5 * (a_g + b_g))
        rS_im_roots_g = []
        for ii in range(len(scan_g) - 1):
            if (scan_g[ii][1] - r0g["rS"]) * (scan_g[ii + 1][1] - r0g["rS"]) <= 0.0:
                rt = float(brentq(
                    lambda T, _Y=scan_g[ii][3]: mgv.solve_imag(T, 2.75, Y_init=_Y)["rS"] - r0g["rS"],
                    scan_g[ii][0], scan_g[ii + 1][0], xtol=1e-4))
                rS_im_roots_g.append(rt)
        TrS_im_g = rS_im_roots_g[0] if rS_im_roots_g else float("nan")
        pqm500_gvs_check[f"gVs={gv_val:.2f}"] = {
            "Tc0": Tc0_g, "rS0_muQ0": r0g["rS"], "kappa2_nS0": k2_chi_g, "kappa2_proxy_rS": k2_rS_g,
            "real_400": {"Tchi": r4g["T_pk"], "rS": r4g["rS"], "T_proxy_rS_roots": rts4g,
                         "dT_proxy_rS_lo": rts4g[0] - r4g["T_pk"] if rts4g else float("nan")},
            "real_500": {"Tchi": r5g["T_pk"], "rS": r5g["rS"], "T_proxy_rS_roots": rts5g,
                         "dT_proxy_rS_lo": rts5g[0] - r5g["T_pk"] if rts5g else float("nan")},
            "imag_2.75": {"Tchi": Tchi_im_g, "max_rS_on_grid": float(max(s[1] for s in scan_g)),
                          "T_proxy_rS_roots": rS_im_roots_g,
                          "dT_proxy_rS_lo": TrS_im_g - Tchi_im_g if np.isfinite(TrS_im_g) else float("nan")},
        }
        print(f"  PQM500+PS calibration check [gVs={gv_val:.2f}]: Tc0={Tc0_g:.2f}, rS0={r0g['rS']:.4f}, k2(chi/rS)={k2_chi_g:.4f}/{k2_rS_g:.4f} | "
              f"imag2.75 Tchi={Tchi_im_g:.2f}, max_rS={max(s[1] for s in scan_g):.4f}, roots={[round(x,2) for x in rS_im_roots_g]} | "
              f"real500 Tchi={r5g['T_pk']:.2f}, roots={[round(x,2) for x in rts5g]}, dT_lo={rts5g[0]-r5g['T_pk']:+.2f}", flush=True)

    # Cross-check: thermal inflection peak T_inf (-d sigma_x / dT) vs susceptibility peak T_chi in PQM500+PS-LFKRS
    m500 = chiral_objs["PQM500+PS-LFKRS"]
    inflection_check = {}
    for mB in [0.0, 300.0, 400.0, 500.0, 550.0]:
        ri = m500.find_Tc_real(mB, "muQ0", 80.0, 180.0, 35, metric="inflection")
        rc = chiral_results["PQM500+PS-LFKRS"]["real"][f"{int(mB)}"]
        inflection_check[f"{int(mB)}"] = {
            "T_inf": ri["T_pk"], "T_chi": rc["Tchi_muQ0"], "T_inf_minus_T_chi": ri["T_pk"] - rc["Tchi_muQ0"],
            "rS_at_Tinf": ri["rS"], "chi2S_at_Tinf": ri["chi2S"],
        }
    print("  Inflection vs Susceptibility check (PQM500+PS-LFKRS): "
          + ", ".join(f"muB={k}: Tinf-Tchi={v['T_inf_minus_T_chi']:+.2f} MeV" for k, v in inflection_check.items()))

    # Locate exact CEP neighborhood of PQM500+PS-LFKRS (where peak chi_l diverges)
    cep_scan = []
    for mB in np.linspace(550.0, 585.0, 15):
        r = m500.find_Tc_real(float(mB), "muQ0", 95.0, 130.0, 40)
        cep_scan.append((float(mB), r["T_pk"], r["chi_l"], r["rS"], r["chi2S"]))
    pos_pts = [p for p in cep_scan if p[2] > 0]
    cep_est = max(pos_pts, key=lambda p: p[2])
    cep_info = {"muB_CEP_approx": cep_est[0], "T_CEP_approx": cep_est[1], "rS_CEP": cep_est[3], "chi_l_max": cep_est[2]}
    print(f"  PQM500+PS-LFKRS CEP neighborhood: (T, muB) ~= ({cep_info['T_CEP_approx']:.1f}, {cep_info['muB_CEP_approx']:.1f}) MeV, rS={cep_info['rS_CEP']:.4f}")

    # Quantitative strange-baryon vs. kaon d^2(chi2S)/d(muB/T)^2 budget at T_c(0) = 157.5 MeV, r_S = 0.25
    T_bud = chiral_results["PQM500+PS-LFKRS"]["Tc0"]
    dchi_dT_500 = chiral_results["PQM500+PS-LFKRS"]["dchi2S_dT_at_Tc0"]
    d2_pqm_cur = float(2.0 * chiral_results["PQM500+PS-LFKRS"]["kappa2_proxy_chi2S"] * T_bud * dchi_dT_500)
    d2_pqm_req = float(2.0 * chiral_results["PQM500+PS-LFKRS"]["kappa2_nS0"] * T_bud * dchi_dT_500)
    rS_ref = 0.25
    gs_sb = [(1115.7, 2, 1, -1), (1193.2, 6, 1, -1), (1318.3, 4, 1, -2),
             (1384.6, 12, 1, -1), (1533.4, 8, 1, -2), (1672.5, 4, 1, -3)]
    d2_gs_sb = float(sum((2.0 * g * (m**2) * (T_bud**2) / (2.0 * np.pi**2) * kve(2, m / T_bud) * np.exp(-m / T_bud) / (T_bud**4))
                         * (S**2) * ((B + S * rS_ref)**2) for m, g, B, S in gs_sb))
    d2_kaons = float((2.0 * 2.0 * (496.0**2) * (T_bud**2) / (2.0 * np.pi**2) * kve(2, 496.0 / T_bud) * np.exp(-496.0 / T_bud) / (T_bud**4))
                     * (rS_ref**2))
    qm_sp = lists["QMHRG2020"]
    qm_sb_idx = np.where((qm_sp["B"] != 0) & (qm_sp["S"] != 0))[0]
    d2_qm_sb = float(sum((qm_sp["g"][i] * (qm_sp["m"][i]**2) * (T_bud**2) / (2.0 * np.pi**2)
                          * kve(2, qm_sp["m"][i] / T_bud) * np.exp(-qm_sp["m"][i] / T_bud) / (T_bud**4))
                         * (qm_sp["S"][i]**2) * ((qm_sp["B"][i] + qm_sp["S"][i] * rS_ref)**2) for i in qm_sb_idx))
    chi2S_curvature_budget = {
        "T_MeV": T_bud, "rS_ref": rS_ref,
        "PQM500_d2_chi2S_current": d2_pqm_cur, "PQM500_d2_chi2S_needed_for_k2_Tchi": d2_pqm_req,
        "PQM500_d2_chi2S_deficit": d2_pqm_req - d2_pqm_cur,
        "ground_state_6_strange_baryons_d2": d2_gs_sb,
        "QMHRG2020_all_strange_baryons_d2": d2_qm_sb,
        "kaons_496_d2": d2_kaons,
    }
    print(f"  chi2S curvature budget (T={T_bud:.1f} MeV): PQM500 cur={d2_pqm_cur:.4f}, need={d2_pqm_req:.4f}, deficit={d2_pqm_req-d2_pqm_cur:.4f} | "
          f"GS-6 strange baryons={d2_gs_sb:.4f}, QMHRG2020 strange baryons={d2_qm_sb:.4f}, kaons={d2_kaons:.4f}")

    # --------------------------------------------------------------------------
    # MODULE 3: UNIFIED SEPARATION TABLE & THREE-TERM mu_S/mu_B DECOMPOSITION
    # --------------------------------------------------------------------------
    print("\n[3] UNIFIED CROSSOVER VS. FREEZE-OUT SEPARATION & 3-TERM muS/muB DECOMPOSITION")
    muB_eval = [350.0, 400.0, 450.0, 500.0, 550.0]
    separation_table = {}
    decomp_table = {}
    h_qm = hrg_objs["Ideal_QMHRG2020"]
    h_pdg = hrg_objs["Ideal_PDG2020_TF"]
    h_qvdw_qm = hrg_objs["QvdW_QMHRG2020"]
    m500_r0_0 = chiral_results["PQM500+PS-LFKRS"]["rS0_muQ0"]

    for mB in muB_eval:
        ks = f"{int(mB)}"
        # Freeze-out temperatures & published uncertainties
        T_and, e_and_lim = T_andronic2018_with_err(mB)
        T_cley, e_cley = T_cleymans2006(mB)
        T_lu_m, T_lu_lo, T_lu_hi = T_lu2026_band(mB)
        e_lu_up = T_lu_hi - T_lu_m    # upward FO error (reduces Delta T)
        e_lu_dn = T_lu_m - T_lu_lo    # downward FO error (increases Delta T)
        lp = lysenko_curves["points"][ks]
        T_lys, T_lys_lo, T_lys_hi = lp["T_HIC_951"], lp["T_HIC_940"], lp["T_HIC_960"]
        e_lys_up = T_lys_hi - T_lys
        e_lys_dn = T_lys - T_lys_lo

        # Crossover temperatures
        T_frg_0, e_frg = T_frg2026(mB)
        # Apply model-calibrated HIC electric-charge shift from lattice-Tc(0)-matched PQM500+PS-LFKRS
        dTQ_chiral = chiral_results["PQM500+PS-LFKRS"]["real"][ks]["dT_Q"]
        T_frg_H = T_frg_0 + dTQ_chiral
        T_wb, e_wb = T_wb2020_lat(mB)
        T_pqm500_H = chiral_results["PQM500+PS-LFKRS"]["real"][ks]["Tchi_HIC"]
        T_pqm600_H = chiral_results["PQM600+PS-LFKRS"]["real"][ks]["Tchi_HIC"]
        T_pqm500mu_H = chiral_results["PQM500+PS-LFKRS(mu)"]["real"][ks]["Tchi_HIC"]
        T_qmhrg_H = hrg_results["Ideal_QMHRG2020"]["contours"][ks]["T_rS_HIC"]
        T_pdghrg_H = hrg_results["Ideal_PDG2020_TF"]["contours"][ks]["T_rS_HIC"]

        def sym_diff(Tc, ec, Tf, ef):
            return {"val": float(Tc - Tf), "err": float(np.hypot(ec, ef))}

        def asym_diff(Tc, ec, Tf, ef_dn, ef_up):
            # Delta T = Tc - Tf: higher Tf (ef_up) lowers Delta T (err_lo); lower Tf (ef_dn) raises Delta T (err_hi)
            return {"val": float(Tc - Tf), "err_lo": float(np.hypot(ec, ef_up)), "err_hi": float(np.hypot(ec, ef_dn))}

        separation_table[ks] = {
            "FO": {
                "Andronic2018": {"val": T_and, "err_lim_T": e_and_lim},
                "Cleymans2006": {"val": T_cley, "err": e_cley},
                "Lysenko2025_HIC": {"val": T_lys, "lo": T_lys_lo, "hi": T_lys_hi},
                "Lu2026_BES": {"mean": T_lu_m, "lo": T_lu_lo, "hi": T_lu_hi},
            },
            "Crossover": {
                "fRG2026_muQ0": {"val": T_frg_0, "err": e_frg},
                "fRG2026_HIC_shifted": {"val": T_frg_H, "err": e_frg, "dT_Q_applied": dTQ_chiral},
                "Lattice_WB2020_muQ0": {"val": T_wb, "err": e_wb},
                "PQM500_PS_HIC": T_pqm500_H,
                "PQM600_PS_HIC": T_pqm600_H,
                "PQM500_PS_mu_HIC": T_pqm500mu_H,
                "QMHRG2020_rS_HIC": T_qmhrg_H,
                "PDG2020_rS_HIC": T_pdghrg_H,
            },
            "DeltaT_with_uncertainties": {
                "fRG_HIC_minus_Andronic_limT": sym_diff(T_frg_H, e_frg, T_and, e_and_lim),
                "fRG_muQ0_minus_Andronic_limT": sym_diff(T_frg_0, e_frg, T_and, e_and_lim),
                "fRG_HIC_minus_Lu2026": asym_diff(T_frg_H, e_frg, T_lu_m, e_lu_dn, e_lu_up),
                "fRG_HIC_minus_Lysenko": asym_diff(T_frg_H, e_frg, T_lys, e_lys_dn, e_lys_up),
                "fRG_HIC_minus_Cleymans": sym_diff(T_frg_H, e_frg, T_cley, e_cley),
                "PQM500_HIC_minus_Andronic_limT": sym_diff(T_pqm500_H, 0.0, T_and, e_and_lim),
                "PQM500_HIC_minus_Lu2026": asym_diff(T_pqm500_H, 0.0, T_lu_m, e_lu_dn, e_lu_up),
                "PQM500_HIC_minus_Lysenko": asym_diff(T_pqm500_H, 0.0, T_lys, e_lys_dn, e_lys_up),
                "PQM500_HIC_minus_Cleymans": sym_diff(T_pqm500_H, 0.0, T_cley, e_cley),
                "WB2020_muQ0_minus_Andronic_limT": sym_diff(T_wb, e_wb, T_and, e_and_lim),
                "WB2020_muQ0_minus_Cleymans": sym_diff(T_wb, e_wb, T_cley, e_cley),
            },
            "DeltaT_fRG_HIC_minus_Andronic": T_frg_H - T_and,
            "DeltaT_fRG_HIC_minus_Lu2026_mean": T_frg_H - T_lu_m,
            "DeltaT_fRG_HIC_minus_Lysenko": T_frg_H - T_lys,
            "DeltaT_fRG_HIC_minus_Cleymans": T_frg_H - T_cley,
            "DeltaT_PQM500_HIC_minus_Andronic": T_pqm500_H - T_and,
            "DeltaT_PQM600_HIC_minus_Andronic": T_pqm600_H - T_and,
            "DeltaT_QMHRG_HIC_minus_Andronic": T_qmhrg_H - T_and,
            "DeltaT_PDG2020_HIC_minus_Andronic": T_pdghrg_H - T_and,
        }

        # Three-term exact decomposition of mu_S/mu_B along Andronic freeze-out (HIC) vs T_c(0) (muQ=0)
        # Evaluated in BOTH PQM500+PS-LFKRS AND QMHRG2020 / PDG2020 / QvdW_QMHRG2020!
        r_fo_pqm_H = m500.solve_real(T_and, mB, mode="HIC")["rS"]
        r_fo_pqm_0 = m500.solve_real(T_and, mB, mode="muQ0")["rS"]
        r_tc_pqm_0 = chiral_results["PQM500+PS-LFKRS"]["real"][ks]["rS_muQ0"]
        r_tc_pqm_H = chiral_results["PQM500+PS-LFKRS"]["real"][ks]["rS_HIC"]

        r_fo_qm_H = h_qm.solve_neutrality(T_and, mB, "HIC")[3]
        r_fo_qm_0 = h_qm.solve_neutrality(T_and, mB, "muQ0")[3]
        r_fo_pdg_H = h_pdg.solve_neutrality(T_and, mB, "HIC")[3]
        r_fo_qvdw_H = h_qvdw_qm.solve_neutrality(T_and, mB, "HIC")[3]
        r_fo_lu_qm_H = h_qm.solve_neutrality(T_lu_m, mB, "HIC")[3]

        decomp_table[ks] = {
            "PQM500_PS": {
                "rS_Tc0_muQ0": m500_r0_0,
                "rS_Tchi_muQ0": r_tc_pqm_0,
                "rS_Tchi_HIC": r_tc_pqm_H,
                "rS_Andronic_muQ0": r_fo_pqm_0,
                "rS_Andronic_HIC": r_fo_pqm_H,
                "total_drop_HIC_vs_Tc0_muQ0": r_fo_pqm_H - m500_r0_0,
                "term1_true_separation_muQ0": r_fo_pqm_0 - r_tc_pqm_0,
                "term2_proxy_drift_along_Tchi": r_tc_pqm_0 - m500_r0_0,
                "term3_electric_charge_shift_at_FO": r_fo_pqm_H - r_fo_pqm_0,
            },
            "HRG_at_Andronic_HIC": {
                "QMHRG2020_HIC": r_fo_qm_H, "QMHRG2020_muQ0": r_fo_qm_0,
                "PDG2020_HIC": r_fo_pdg_H, "QvdW_QMHRG2020_HIC": r_fo_qvdw_H,
                "QMHRG2020_at_Lu2026_HIC": r_fo_lu_qm_H,
            },
        }
        du = separation_table[ks]["DeltaT_with_uncertainties"]
        print(f"  muB={ks}: fRG+HIC={T_frg_H:5.1f}+/-{e_frg:.1f}, PQM500={T_pqm500_H:5.1f} | "
              f"dT(fRG+HIC-Andr)={du['fRG_HIC_minus_Andronic_limT']['val']:+5.1f}+/-{du['fRG_HIC_minus_Andronic_limT']['err']:.1f}, "
              f"dT(fRG+HIC-Cley)={du['fRG_HIC_minus_Cleymans']['val']:+5.1f}+/-{du['fRG_HIC_minus_Cleymans']['err']:.1f}, "
              f"dT(fRG+HIC-Lu)={du['fRG_HIC_minus_Lu2026']['val']:+5.1f}(+{du['fRG_HIC_minus_Lu2026']['err_hi']:.1f}/-{du['fRG_HIC_minus_Lu2026']['err_lo']:.1f}) MeV", flush=True)

    # --------------------------------------------------------------------------
    # MODULE 4: DIAGNOSTIC FIGURES
    # --------------------------------------------------------------------------
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # Figure 1: Published Crossover vs Freeze-Out Curves & Separation Delta T(muB) with Uncertainties
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.1))
    m_fine = np.linspace(0.0, 650.0, 131)
    T_f_c, e_f_c = T_frg2026(m_fine)
    m_ch = np.array(muB_grid_chiral)
    p500 = chiral_results["PQM500+PS-LFKRS"]["real"]
    p600 = chiral_results["PQM600+PS-LFKRS"]["real"]
    dTQ_fine = np.interp(m_fine, m_ch, [p500[f"{int(x)}"]["dT_Q"] for x in m_ch])
    T_f_H = T_f_c + dTQ_fine
    ax1.fill_between(m_fine, T_f_H - e_f_c, T_f_H + e_f_c, color="#2980b9", alpha=0.18,
                     label="fRG $N_f=2+1$ (2603.13455) + HIC shift")
    ax1.plot(m_fine, T_f_H, color="#2980b9", lw=2.0)

    # Chiral PQM500+PS-LFKRS true Tchi vs const muS/muB
    ax1.plot(m_ch, [p500[f"{int(x)}"]["Tchi_HIC"] for x in m_ch], "k-", lw=2.0, label="PQM500+PS true $T_\\chi$ (HIC)")
    ax1.plot(m_ch, [p500[f"{int(x)}"]["T_proxy_rS"] for x in m_ch], "k--", lw=1.4, label="PQM500+PS const $\\mu_S/\\mu_B$ ($\\mu_Q=0$)")

    # Ideal QMHRG2020 vs PDG2020 const muS/muB
    m_hrg = np.array(muB_grid_hrg)
    ax1.plot(m_hrg, [hrg_results["Ideal_QMHRG2020"]["contours"][f"{int(x)}"]["T_rS_HIC"] for x in m_hrg],
             color="#16a085", ls=":", lw=1.8, label="Ideal QMHRG2020 const $\\mu_S/\\mu_B$ (HIC)")
    ax1.plot(m_hrg, [hrg_results["Ideal_PDG2020_TF"]["contours"][f"{int(x)}"]["T_rS_HIC"] for x in m_hrg],
             color="#7f8c8d", ls=":", lw=1.6, label="Ideal PDG2020 const $\\mu_S/\\mu_B$ (HIC)")

    # Published freeze-out curves with uncertainties
    m_fo = np.linspace(0.0, 620.0, 125)
    Ta_fo, ea_fo = T_andronic2018_with_err(m_fo)
    ax1.fill_between(m_fo, Ta_fo - ea_fo, Ta_fo + ea_fo, color="#c0392b", alpha=0.14)
    ax1.plot(m_fo, Ta_fo, color="#c0392b", lw=2.0, label="Freeze-out: Andronic (2018) [lim-$T$ err]")
    Tc_fo, ec_fo = T_cleymans2006(m_fo)
    ax1.fill_between(m_fo, Tc_fo - ec_fo, Tc_fo + ec_fo, color="#7f8c8d", alpha=0.14)
    ax1.plot(m_fo, Tc_fo, color="#555555", lw=1.3, ls="-.", label="Freeze-out: Cleymans (2006)")
    lu_m, lu_lo, lu_hi = T_lu2026_band(m_fo)
    ax1.fill_between(m_fo, lu_lo, lu_hi, color="#e67e22", alpha=0.20, label="Freeze-out: Lu et al. STAR BES (2603.09336)")
    ax1.plot(m_fo, lu_m, color="#d35400", lw=1.4, ls="--")
    ax1.plot(m_hrg, [lysenko_curves["points"][f"{int(x)}"]["T_HIC_951"] for x in m_hrg],
             color="#8e44ad", lw=1.4, ls=":", marker=".", ms=3.5, label="Freeze-out: Lysenko $\\varepsilon/n=0.951$ GeV")

    # CPs (opened sources: 2603.13455, 2610.20806)
    ax1.errorbar([645.8], [114.9], xerr=[71.8], yerr=[7.0], fmt="D", color="#27ae60", ms=6, capsize=3, label="CP: 4D-EoS HIC (2610.20806)")
    ax1.plot([696.0], [92.0], "*", color="#2980b9", ms=9, label="CP: fRG $n_S=0$ (2603.13455)")
    ax1.axvspan(400.0, 500.0, color="gold", alpha=0.12)
    ax1.set_xlim(0.0, 720.0); ax1.set_ylim(75.0, 170.0)
    ax1.set_xlabel("$\\mu_B$ [MeV]"); ax1.set_ylabel("$T$ [MeV]")
    ax1.set_title("(a) Published Crossover & Freeze-Out Curves ($n_S=0$)")
    ax1.legend(fontsize=7.0, loc="lower left", ncol=1)

    # Right panel: Separation Delta T(muB) = T_crossover - T_FO with combined crossover + FO uncertainties
    m_sep = np.linspace(200.0, 560.0, 73)
    Tf_s, ef_s = T_frg2026(m_sep)
    dTQ_s = np.interp(m_sep, m_ch, [p500[f"{int(x)}"]["dT_Q"] for x in m_ch])
    Tf_sH = Tf_s + dTQ_s
    Ta_s, ea_s = T_andronic2018_with_err(m_sep)
    Tc_s, ec_s = T_cleymans2006(m_sep)
    lu_ms, lu_los, lu_his = T_lu2026_band(m_sep)
    e_and_comb = np.hypot(ef_s, ea_s)
    e_cley_comb = np.hypot(ef_s, ec_s)
    e_lu_lo_comb = np.hypot(ef_s, lu_his - lu_ms)
    e_lu_hi_comb = np.hypot(ef_s, lu_ms - lu_los)
    ax2.fill_between(m_sep, (Tf_sH - Ta_s) - e_and_comb, (Tf_sH - Ta_s) + e_and_comb, color="#2980b9", alpha=0.20)
    ax2.plot(m_sep, Tf_sH - Ta_s, color="#2980b9", lw=2.0, label="fRG+HIC $-$ Andronic (lim-$T$ err)")
    ax2.fill_between(m_sep, (Tf_sH - lu_ms) - e_lu_lo_comb, (Tf_sH - lu_ms) + e_lu_hi_comb, color="#e67e22", alpha=0.18,
                     label="fRG+HIC $-$ Lu et al. (combined band)")
    ax2.plot(m_sep, Tf_sH - lu_ms, color="#d35400", lw=1.6, ls="--")
    ax2.fill_between(m_sep, (Tf_sH - Tc_s) - e_cley_comb, (Tf_sH - Tc_s) + e_cley_comb, color="#7f8c8d", alpha=0.18,
                     label="fRG+HIC $-$ Cleymans (combined err)")
    ax2.plot(m_sep, Tf_sH - Tc_s, color="#555555", lw=1.5, ls="-.")
    m_sub = np.array([200.0, 300.0, 350.0, 400.0, 450.0, 500.0, 550.0])
    Ta_sub, ea_sub = T_andronic2018_with_err(m_sub)
    ax2.errorbar(m_sub, [p500[f"{int(x)}"]["Tchi_HIC"] - Ta_sub[i] for i, x in enumerate(m_sub)],
                 yerr=ea_sub, fmt="ko-", lw=1.7, ms=4, capsize=2.5, label="PQM500+PS (HIC) $-$ Andronic (lim-$T$ err)")
    ax2.plot(m_sub, [hrg_results["Ideal_PDG2020_TF"]["contours"][f"{int(x)}"]["T_rS_HIC"] - Ta_sub[i] for i, x in enumerate(m_sub)],
             "^:", color="#95a5a6", lw=1.4, ms=4, label="Ideal PDG2020 $\\mu_S/\\mu_B$ $-$ Andronic")
    ax2.plot(m_sub, [hrg_results["Ideal_QMHRG2020"]["contours"][f"{int(x)}"]["T_rS_HIC"] - Ta_sub[i] for i, x in enumerate(m_sub)],
             "v:", color="#16a085", lw=1.4, ms=4, label="Ideal QMHRG2020 $\\mu_S/\\mu_B$ $-$ Andronic")
    ax2.axhline(0.0, color="k", lw=1.0)
    ax2.axvspan(400.0, 500.0, color="gold", alpha=0.12)
    ax2.set_xlim(200.0, 560.0); ax2.set_ylim(-8.0, 36.0)
    ax2.set_xlabel("$\\mu_B$ [MeV]"); ax2.set_ylabel("$\\Delta T = T_{\\mathrm{crossover}} - T_{\\mathrm{FO}}$ [MeV]")
    ax2.set_title("(b) Separation $\\Delta T(\\mu_B)$ with Combined Uncertainties")
    ax2.legend(fontsize=7.1, loc="upper left")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_phase_diagram_separation.png", dpi=160)
    plt.close(fig)

    # Figure 2: Proxy Audit (Imaginary-muB Collapse, Continuous Imag-to-Real Drift vs (muB/T)^2, HRG Turnover)
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.6))
    # Panel A: Imaginary-muB collapse of chi_l vs muS/muB in PQM500+PS-LFKRS
    cc = chiral_results["PQM500+PS-LFKRS"]["collapse_curves"]
    cols = ["#000000", "#8e44ad", "#2980b9", "#e67e22", "#c0392b"]
    for col, thk in zip(cols, ["0.00", "1.50", "2.00", "2.50", "2.75"]):
        c = cc[thk]
        cl_norm = np.array(c["chi_l"]) / max(c["chi_l"])
        axes[0].plot(c["rS"], cl_norm, color=col, lw=1.5, label=f"$\\mu_B/T = i\\cdot {float(thk):.2f}$")
    axes[0].axvline(chiral_results["PQM500+PS-LFKRS"]["rS0_muQ0"], color="k", ls=":", lw=1.0)
    axes[0].set_xlim(0.20, 0.31); axes[0].set_ylim(0.25, 1.05)
    axes[0].set_xlabel("$\\mu_S / \\mu_B$"); axes[0].set_ylabel("Normalized $\\chi_l / \\chi_l^{\\max}$")
    axes[0].set_title("(a) Imag-$\\mu_B$ Collapse of $\\mu_S/\\mu_B$ (PQM500+PS)")
    axes[0].legend(fontsize=7.6, loc="lower left")

    # Panel B: Continuous imaginary-to-real proxy drift vs (muB/Tchi)^2 (exposes imag-muB chi2S failure!)
    im_keys = ["2.75", "2.50", "2.00", "1.50", "1.00", "0.00"]
    re_keys = ["200", "300", "350", "400", "450", "500"]
    styles = [
        ("PQM500+PS-LFKRS", "#2980b9", "o"),
        ("PQM600+PS-LFKRS", "#27ae60", "s"),
        ("PQM500+PS-LFKRS(mu)", "#8e44ad", "^"),
        ("PNJL-Poly(gV=0)", "#c0392b", "d"),
        ("PNJL-Poly(gVd=0.25)", "#e67e22", "v"),
    ]
    for nm, col, mk in styles:
        im_d = chiral_results[nm]["imag"]
        re_d = chiral_results[nm]["real"]
        xs = [-(float(k) ** 2) for k in im_keys] + [(float(k) / re_d[k]["Tchi_muQ0"]) ** 2 for k in re_keys]
        ys_rS = [im_d[k]["dT_proxy_rS"] for k in im_keys] + [re_d[k]["dT_proxy_rS"] for k in re_keys]
        ys_c2S = [im_d[k]["dT_proxy_c2S"] for k in im_keys] + [re_d[k]["dT_proxy_c2S"] for k in re_keys]
        axes[1].plot(xs, ys_c2S, color=col, ls="--", marker=mk, ms=3.2, lw=1.3, label=f"{nm} ($\\chi_2^S$)")
        axes[1].plot(xs, ys_rS, color=col, ls="-", marker=mk, ms=3.2, lw=1.6, label=f"{nm} ($\\mu_S/\\mu_B$)")
    axes[1].axhline(0.0, color="k", lw=0.9)
    axes[1].axvline(0.0, color="k", ls=":", lw=1.0)
    axes[1].axvspan(-8.2, 0.0, color="#d6eaf8", alpha=0.28)
    axes[1].axvspan(8.0, 16.8, color="gold", alpha=0.14)
    axes[1].set_xlim(-8.2, 17.5); axes[1].set_ylim(-15.5, 30.5)
    axes[1].text(-7.6, -14.2, "Imag $\\mu_B$", fontsize=7.5, color="#1f618d")
    axes[1].text(9.0, -14.2, "Real $\\mu_B = 400\\text{–}500$ MeV", fontsize=7.3, color="#9a7d0a")
    axes[1].set_xlabel("$(\\mu_B / T_\\chi)^2$  [Imag $< 0$, Real $> 0$]")
    axes[1].set_ylabel("$\\Delta T_{\\mathrm{proxy}} = T_{\\mathrm{proxy}} - T_\\chi$ [MeV]")
    axes[1].set_title("(b) Imag-to-Real Drift (Solid: $\\mu_S/\\mu_B$, Dash: $\\chi_2^S$)")
    axes[1].legend(fontsize=5.8, loc="upper left", ncol=2, framealpha=0.95)

    # Panel C: HRG muS/muB(T) at muB=500 MeV — Spectrum & Baryon-Repulsion Non-Monotonicity
    for nm, col, ls in [
        ("Ideal_QMHRG2020", "#16a085", "-"),
        ("Ideal_PDG2020_TF", "#7f8c8d", "-"),
        ("EV_b1.0_QMHRG2020", "#2980b9", "--"),
        ("QvdW_QMHRG2020", "#c0392b", "-."),
        ("QvdW_PDG2020", "#8e44ad", ":"),
    ]:
        hr = hrg_results[nm]
        axes[2].plot(hr["T_profile_grid"], hr["rS_profile_muB500"], color=col, ls=ls, lw=1.8, label=nm.replace("_", " "))
        axes[2].axhline(hr["rS0_muQ0"], color=col, ls=":", lw=0.8, alpha=0.55)
    axes[2].set_xlim(90.0, 190.0); axes[2].set_ylim(0.08, 0.31)
    axes[2].set_xlabel("$T$ [MeV] (at $\\mu_B = 500$ MeV, $\\mu_Q=0$)"); axes[2].set_ylabel("$\\mu_S / \\mu_B$")
    axes[2].set_title("(c) HRG Repulsion Breaks $\\mu_S/\\mu_B$ Monotonicity")
    axes[2].legend(fontsize=7.3, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_proxy_audit_imag_to_real.png", dpi=160)
    plt.close(fig)

    # Figure 3: Electric-Charge Prescription Shifts & 3-Term muS/muB Decomposition
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8))
    m_q = np.array([0, 200, 300, 350, 400, 450, 500, 550])
    for nm, col, ls in [
        ("PQM500+PS-LFKRS", "#2980b9", "-"),
        ("PQM600+PS-LFKRS", "#27ae60", "--"),
        ("PQM500+PS-LFKRS(mu)", "#8e44ad", "-."),
        ("PNJL-Poly(gV=0)", "#c0392b", ":"),
    ]:
        rp = chiral_results[nm]["real"]
        ax1.plot(m_q, [rp[f"{int(x)}"]["dT_Q"] for x in m_q], color=col, ls=ls, lw=1.8, label=f"{nm} ($\\Delta T_\\chi$)")
    ax1.plot(m_q, [hrg_results["Ideal_QMHRG2020"]["contours"][f"{int(x)}"]["dT_Q_rS"] for x in m_q],
             "o-", color="#16a085", ms=4, lw=1.5, label="Ideal QMHRG2020 (const $\\mu_S/\\mu_B$)")
    ax1.plot(m_q, [hrg_results["Ideal_PDG2020_TF"]["contours"][f"{int(x)}"]["dT_Q_rS"] for x in m_q],
             "s--", color="#7f8c8d", ms=4, lw=1.5, label="Ideal PDG2020 (const $\\mu_S/\\mu_B$)")
    ax1.plot(m_q, [hrg_results["Ideal_QMHRG2020"]["contours"][f"{int(x)}"]["dT_Q_c2S"] for x in m_q],
             "^:", color="#d35400", ms=4, lw=1.5, label="Ideal QMHRG2020 (const $\\chi_2^S$)")
    ax1.axvspan(400.0, 500.0, color="gold", alpha=0.12)
    ax1.set_xlim(0.0, 560.0); ax1.set_ylim(-0.05, 1.85)
    ax1.set_xlabel("$\\mu_B$ [MeV]"); ax1.set_ylabel("$\\Delta T_Q = T(n_Q=0.4n_B) - T(\\mu_Q=0)$ [MeV]")
    ax1.set_title("(a) Electric-Charge Prescription Temperature Shift $\\Delta T_Q$")
    ax1.legend(fontsize=7.6, loc="upper left")

    # Right panel: muS/muB along crossover vs along freeze-out + 2610.20806 CP
    m_d = np.array([350, 400, 450, 500, 550])
    ax2.plot(m_ch, [p500[f"{int(x)}"]["rS_muQ0"] for x in m_ch], "k-", lw=2.0, label="PQM500+PS along $T_\\chi$ ($\\mu_Q=0$)")
    ax2.plot(m_ch, [p500[f"{int(x)}"]["rS_HIC"] for x in m_ch], "k--", lw=1.6, label="PQM500+PS along $T_\\chi$ (HIC $n_Q=0.4n_B$)")
    ax2.plot(m_ch, [p600[f"{int(x)}"]["rS_muQ0"] for x in m_ch], color="#27ae60", ls="-", lw=1.6, label="PQM600+PS along $T_\\chi$ ($\\mu_Q=0$)")
    ax2.plot(m_d, [decomp_table[f"{int(x)}"]["PQM500_PS"]["rS_Andronic_HIC"] for x in m_d],
             "o-", color="#c0392b", lw=1.8, ms=5, label="PQM500+PS on Andronic FO (HIC)")
    ax2.plot(m_d, [decomp_table[f"{int(x)}"]["HRG_at_Andronic_HIC"]["QMHRG2020_HIC"] for x in m_d],
             "s--", color="#16a085", lw=1.6, ms=4.5, label="QMHRG2020 on Andronic FO (HIC)")
    ax2.plot(m_d, [decomp_table[f"{int(x)}"]["HRG_at_Andronic_HIC"]["QvdW_QMHRG2020_HIC"] for x in m_d],
             "^:", color="#8e44ad", lw=1.6, ms=4.5, label="QvdW-QMHRG2020 on Andronic FO (HIC)")
    ax2.errorbar([645.8], [116.0/645.8], xerr=[71.8], yerr=[0.032], fmt="D", color="#d35400", ms=6, capsize=3,
                 label="4D-EoS HIC CP (2610.20806): $0.180 \\pm 0.032$")
    ax2.axhline(0.25, color="gray", ls=":", lw=1.1, label="Lattice imag-$\\mu_B$ proxy ($\\approx 0.25$)")
    ax2.axvspan(400.0, 500.0, color="gold", alpha=0.12)
    ax2.set_xlim(0.0, 720.0); ax2.set_ylim(0.14, 0.295)
    ax2.set_xlabel("$\\mu_B$ [MeV]"); ax2.set_ylabel("$\\mu_S / \\mu_B$")
    ax2.set_title("(b) $\\mu_S/\\mu_B$ Along $T_\\chi(\\mu_B)$ vs. Freeze-Out & 4D-EoS CP")
    ax2.legend(fontsize=7.2, loc="lower left")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_electric_charge_and_decomposition.png", dpi=160)
    plt.close(fig)

    summary = {
        "list_counts": list_counts,
        "sb_benchmark": sb_check,
        "convergence": {
            "hrg_bessel": hrg_bessel_conv,
            "qvdw_analytic_vs_fd": qvdw_deriv_chk,
            "chiral_quadrature": chiral_quad_conv,
            "imag_real_continuity": imag_real_cont,
            "thermo_variational_audit": thermo_variational_audit,
        },
        "hrg_audit": hrg_results,
        "hrg_imag_audit": hrg_imag_audit,
        "bw_width_sensitivity": bw_width_sensitivity,
        "lysenko2025_freezeout": lysenko_curves,
        "chiral_suite": chiral_results,
        "pqm500_gvs_calibration_check": pqm500_gvs_check,
        "chi2S_curvature_budget": chi2S_curvature_budget,
        "inflection_vs_susc_check": inflection_check,
        "pqm500_cep_approx": cep_info,
        "separation_table": separation_table,
        "three_term_decomposition": decomp_table,
        "elapsed_sec": float(time.time() - t0),
    }
    out_json = SCRIPT_DIR / "results_summary.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\nDONE in {time.time() - t0:.2f}s. Wrote {out_json} and 3 figures in {FIG_DIR}/.")


if __name__ == "__main__":
    main()
