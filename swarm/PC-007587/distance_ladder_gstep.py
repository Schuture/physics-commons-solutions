#!/usr/bin/env python3
"""Full-covariance SH0ES R22 + 4 TRGB datasets (F19, A22, L24, F25) evaluation of
a temporal (universal-past) G-step at distance d_T with fractional step
delta_G = (G_past - G_0)/G_0, plus Mira & SBF predictions.

Data source: Högås, Mörtsell, Desmond & Riess (2026), arXiv:2512.14814
(https://github.com/marcushogas/Distance-Ladder-Fifth-Force/tree/main/data).
The small files (q_R22.txt, y_R22.txt, L_R22.txt, TRGB_*.txt) are bundled in
data/. The 90 MB covariance matrix C_R22.txt is loaded from
$TMPDIR/C_R22.npy (or .tmp/PC-007587/C_R22.npy), or downloaded
to TMPDIR with SHA-256 verification if absent.

Run single-threaded:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-007587 python3 distance_ladder_gstep.py
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import urllib.request
from pathlib import Path

import numpy as np
from scipy.linalg import cho_solve
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "data"
REPO_ROOT = HERE.parent
TMP_DIR = Path(os.environ.get("TMPDIR", str(REPO_ROOT / ".tmp" / "PC-007587")))
OUT_PATH = HERE / "distance_ladder_results.json"

C_R22_URL = "https://raw.githubusercontent.com/marcushogas/Distance-Ladder-Fifth-Force/main/data/C_R22.txt"
C_R22_SHA256 = "46799993ec9c2b57651e92751c3b25caf5ff15ab7353c369660c28e256915d1d"

# Table II of arXiv:2512.14814 (reproduced from Sakstein, Desmond & Jain 2019, 1907.03775)
MASS_GRID = np.array([5., 6., 7., 8., 9., 10., 11., 12., 13.])
B2_GRID = np.array([4.21, 4.52, 4.45, 4.34, 4.18, 4.00, 3.81, 3.67, 3.58])
B3_GRID = np.array([3.67, 3.61, 3.79, 3.58, 3.46, 3.48, 3.58, 3.92, 3.95])
A_CEPH = 1.3  # Core/period term in Eq. (6) of 2512.14814

# TRGB luminosity shift from Desmond & Sakstein 2020 (2003.12876) & 2512.14814 Eq. (7)
def delta_mu_trgb_true_minus_inf(delta_G: float) -> float:
    """Delta mu_i = mu_true - mu_TRGB_inf = (5/2) log10((1 - 0.04663*(1+dG)^8.389)/(1-0.04663)).
    Negative for delta_G > 0 (TRGB becomes dimmer -> GR overestimates distance)."""
    if delta_G == 0.0:
        return 0.0
    num = 1.0 - 0.04663 * (1.0 + delta_G)**8.389
    den = 1.0 - 0.04663
    if num <= 0.0:
        return -np.inf
    return 2.5 * math.log10(num / den)


def load_covariance() -> np.ndarray:
    npy_candidates = [
        DATA_DIR / "C_R22.npy",
        TMP_DIR / "C_R22.npy",
        TMP_DIR / "PC-007587" / "C_R22.npy",
        REPO_ROOT / ".tmp" / "PC-007587" / "C_R22.npy",
        REPO_ROOT / ".tmp" / "C_R22.npy",
    ]
    for p in npy_candidates:
        if p.exists():
            return np.load(p)
    txt_candidates = [
        DATA_DIR / "C_R22.txt",
        TMP_DIR / "hogas_data" / "C_R22.txt",
        TMP_DIR / "PC-007587" / "C_R22.txt",
        REPO_ROOT / ".tmp" / "PC-007587" / "hogas_data" / "C_R22.txt",
        REPO_ROOT / ".tmp" / "PC-007587" / "C_R22.txt",
        TMP_DIR / "C_R22.txt",
    ]
    for p in txt_candidates:
        if p.exists():
            sha = hashlib.sha256(p.read_bytes()).hexdigest()
            assert sha == C_R22_SHA256, f"SHA-256 mismatch for {p}: {sha}"
            C = np.loadtxt(p)
            return C
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    dst = TMP_DIR / "C_R22.txt"
    print(f"Downloading C_R22.txt to {dst} ...")
    urllib.request.urlretrieve(C_R22_URL, dst)
    sha = hashlib.sha256(dst.read_bytes()).hexdigest()
    assert sha == C_R22_SHA256, f"SHA-256 mismatch: {sha}"
    C = np.loadtxt(dst)
    np.save(TMP_DIR / "C_R22.npy", C)
    return C


def load_shoes_data():
    q_names = [line.strip() for line in (DATA_DIR / "q_R22.txt").read_text().splitlines() if line.strip()]
    y_lines = [line.strip().split() for line in (DATA_DIR / "y_R22.txt").read_text().splitlines() if line.strip()][1:]
    labels = [r[0] for r in y_lines]
    y = np.array([float(r[-1]) for r in y_lines], dtype=float)
    L = np.loadtxt(DATA_DIR / "L_R22.txt", dtype=float)
    C = load_covariance()
    return q_names, labels, y, L, C


def load_trgb_datasets():
    """Load the 4 TRGB catalogs from 2512.14814 GitHub data.
    Returns dict name -> dict(anchor, rows=[(galaxy, mu, sigma)]).
    Note: TRGB_F19 uses LMC anchor; A22, L24, F24 (F25) use N4258 anchor.
    """
    out = {}
    # TRGB_F19
    rows = []
    for line in (DATA_DIR / "TRGB_F19.txt").read_text().splitlines()[3:]:
        parts = line.split()
        if len(parts) >= 4:
            rows.append((parts[1], float(parts[2]), float(parts[3])))
    out["F19"] = {"anchor": "mu_LMC", "rows": rows}
    # TRGB_A22
    rows = []
    for line in (DATA_DIR / "TRGB_A22.txt").read_text().splitlines()[3:]:
        parts = line.split()
        if len(parts) >= 3:
            rows.append((parts[0], float(parts[1]), float(parts[2])))
    out["A22"] = {"anchor": "mu_N4258", "rows": rows}
    # TRGB_L24: columns Galaxy, mu_TRGB, sigma, sigma_sys
    rows = []
    rows_sys = []
    for line in (DATA_DIR / "TRGB_L24.txt").read_text().splitlines()[3:]:
        parts = line.split()
        if len(parts) >= 4:
            sig = float(parts[2])
            sig_sys = float(parts[3])
            rows.append((parts[0], float(parts[1]), sig))
            rows_sys.append((parts[0], float(parts[1]), math.hypot(sig, sig_sys)))
    out["L24"] = {"anchor": "mu_N4258", "rows": rows, "rows_with_sys": rows_sys}
    # TRGB_F24 (Freedman et al. 2025, arXiv:2408.06153)
    rows = []
    for line in (DATA_DIR / "TRGB_F24.txt").read_text().splitlines()[3:]:
        parts = line.split()
        if len(parts) >= 3:
            rows.append((parts[0], float(parts[1]), float(parts[2])))
    out["F25"] = {"anchor": "mu_N4258", "rows": rows}
    return out


class DistanceLadderModel:
    def __init__(self, q_names, labels, y, L, C, Cinv_base: np.ndarray, trgb_info=None,
                 free_trgb_zp: bool = False, host_d_ref: np.ndarray | None = None):
        self.q_names = q_names
        self.labels = labels
        self.ny_base = len(y)
        self.nq_base = len(q_names)
        self.trgb_info = trgb_info
        self.free_trgb_zp = free_trgb_zp

        if trgb_info is not None:
            rows = trgb_info["rows"]
            nt = len(rows)
            y_ext = np.zeros(nt)
            cinv_ext = np.zeros(nt)
            L_ext = np.zeros((nt, self.nq_base + (1 if free_trgb_zp else 0)))
            self.trgb_hosts = []
            for k, (gal, mu_t, sig_t) in enumerate(rows):
                idx = q_names.index("mu_" + gal)
                y_ext[k] = mu_t
                cinv_ext[k] = 1.0 / (sig_t**2)
                L_ext[k, idx] = 1.0
                if free_trgb_zp:
                    L_ext[k, self.nq_base] = 1.0
                self.trgb_hosts.append(gal)
            self.y = np.concatenate([y, y_ext])
            L_pad = np.zeros((self.ny_base, L_ext.shape[1]))
            L_pad[:, :self.nq_base] = L
            self.L = np.vstack([L_pad, L_ext])
            self.Cinv_base = Cinv_base
            self.cinv_ext = cinv_ext
            # Block-diagonal exact Cinv (without allocating a second 98MB C matrix!)
            Cinv_L = np.vstack([Cinv_base @ L_pad, cinv_ext[:, None] * L_ext])
            self.ntrgb = nt
        else:
            self.y = y
            self.L = L
            self.Cinv_base = Cinv_base
            self.cinv_ext = np.empty(0)
            Cinv_L = Cinv_base @ L
            self.ntrgb = 0
            self.trgb_hosts = []

        self.Cinv_L = Cinv_L
        self.Sig = np.linalg.inv(self.L.T @ Cinv_L)
        self.W = self.Sig @ Cinv_L.T  # (nq, ny): q_hat = W @ y_eff
        self.P_full = None  # built lazily only if Ising requested
        self.P_diag = None
        # Compute P_diag and P @ y fast via low-rank formula without storing multiple full matrices!
        self.q0, self.chi2_0 = self._gls(self.y)
        self.iH = q_names.index("5logH0")
        self.iM = q_names.index("MB")
        self.ib = q_names.index("bW")

        # Host baseline distances (Mpc) — fixed to common SH0ES baseline if supplied!
        self.host_names = [q_names[i].replace("mu_", "") for i in range(37)]
        if host_d_ref is not None:
            self.host_d_Mpc = np.array(host_d_ref, dtype=float)
        else:
            self.host_d_Mpc = np.array([10.0**((self.q0[i] - 25.0) / 5.0) for i in range(37)])
        self.ceph_host_idx = np.full(3130, -1, dtype=int)
        for j in range(37):
            mask = self.L[:3130, j] != 0
            self.ceph_host_idx[mask] = j
        self.ceph_P_log = self.L[:3130, self.ib]
        logM = 0.7705 + 0.2754 * self.ceph_P_log
        M = np.clip(10.0**logM, MASS_GRID[0], MASS_GRID[-1])
        B2 = np.interp(M, MASS_GRID, B2_GRID)
        B3 = np.interp(M, MASS_GRID, B3_GRID)
        self.B_mean = 0.5 * (B2 + B3)
        self.B_diff = 0.5 * (B2 - B3)
        self.B2 = B2
        self.B3 = B3

        self.cal_sn_host_idx = np.zeros(77, dtype=int)
        for k in range(77):
            self.cal_sn_host_idx[k] = int(np.argmax(self.L[3130 + k, :37]))

    def _Cinv_mv(self, v: np.ndarray) -> np.ndarray:
        if self.ntrgb == 0:
            return self.Cinv_base @ v
        out = np.empty_like(v)
        out[:self.ny_base] = self.Cinv_base @ v[:self.ny_base]
        out[self.ny_base:] = self.cinv_ext * v[self.ny_base:]
        return out

    def _P_mv(self, v: np.ndarray) -> np.ndarray:
        # Exact Schur complement projector: P v = C^-1 v - (C^-1 L) (Sigma L^T C^-1 v)
        return self._Cinv_mv(v) - self.Cinv_L @ (self.W @ v)

    def _gls(self, y_eff: np.ndarray):
        q = self.W @ y_eff
        res = y_eff - self.L @ q
        chi2 = float(res @ self._Cinv_mv(res))
        return q, chi2

    def _ensure_P_diag(self):
        if self.P_diag is None:
            # P_ii = Cinv_ii - sum_a (Cinv_L)_ia * (Cinv_L @ Sig)_ia  (O(ny * nq^2), instant!)
            c_diag = np.diag(self.Cinv_base)
            if self.ntrgb > 0:
                c_diag = np.concatenate([c_diag, self.cinv_ext])
            self.P_diag = c_diag - np.sum(self.Cinv_L * (self.Cinv_L @ self.Sig), axis=1)

    def build_shift(self, delta_G: float, d_T_Mpc: float, gamma_SN: float = 1.46,
                    ceph_mode: str = "mean", use_trgb_shift: bool = True,
                    out_host_override: np.ndarray | None = None):
        """Return deterministic shift vector Delta and crossing-uncertainty vector D."""
        Delta = np.zeros_like(self.y)
        D_vec = np.zeros_like(self.y)
        if delta_G == 0.0:
            return Delta, D_vec
        log_f = math.log10(1.0 + delta_G)
        # Host mask: d_i > d_T
        out_host = (self.host_d_Mpc > d_T_Mpc) if out_host_override is None else np.asarray(out_host_override, dtype=bool)
        # Anchor N4258 at 7.53 Mpc (only if d_T < 7.53 Mpc)
        n4258_out = 10.0**((self.q0[self.q_names.index("mu_N4258")] - 25.0) / 5.0) > d_T_Mpc
        # Cepheids in hosts beyond d_T
        ceph_out = np.zeros(3130, dtype=bool)
        valid_h = self.ceph_host_idx >= 0
        ceph_out[valid_h] = out_host[self.ceph_host_idx[valid_h]]
        if n4258_out:
            ceph_out[self.L[:3130, self.q_names.index("mu_N4258")] != 0] = True

        if ceph_mode == "mean":
            B_sel = self.B_mean
        elif ceph_mode == "2nd":
            B_sel = self.B2
        elif ceph_mode == "3rd":
            B_sel = self.B3
        elif ceph_mode == "fixed_4.0":
            B_sel = np.full(3130, 4.0)
        elif ceph_mode == "none":
            B_sel = None
        else:
            raise ValueError(ceph_mode)

        if B_sel is not None:
            Delta[:3130][ceph_out] = -2.5 * (0.5 * A_CEPH + B_sel[ceph_out]) * log_f
            if ceph_mode == "mean":
                D_vec[:3130][ceph_out] = 2.5 * self.B_diff[ceph_out] * log_f

        # Calibrator SNe in hosts beyond d_T
        cal_out = out_host[self.cal_sn_host_idx]
        Delta[3130:3207][cal_out] = -2.5 * gamma_SN * log_f
        # Hubble-flow SNe (all z > 0.023, i.e. d > 95 Mpc)
        if d_T_Mpc < 95.0:
            Delta[3207:3484] = -2.5 * gamma_SN * log_f

        # TRGB observed distance moduli beyond d_T: mu_TRGB_th = mu_i - Delta_mu_TRGB
        if self.ntrgb > 0 and use_trgb_shift:
            dmu_t = delta_mu_trgb_true_minus_inf(delta_G)
            if not math.isfinite(dmu_t):
                return None, None
            for k, gal in enumerate(self.trgb_hosts):
                j = self.host_names.index(gal)
                if out_host[j]:
                    Delta[self.ny_base + k] = -dmu_t
        return Delta, D_vec

    def evaluate(self, delta_G: float, d_T_Mpc: float, gamma_SN: float = 1.46,
                 ceph_mode: str = "mean", use_ising: bool = False,
                 out_host_override: np.ndarray | None = None):
        Delta, D_vec = self.build_shift(delta_G, d_T_Mpc, gamma_SN=gamma_SN, ceph_mode=ceph_mode,
                                        out_host_override=out_host_override)
        if Delta is None:
            return {"chi2": np.inf, "dchi2": np.inf, "H0": np.nan, "sigH0": np.nan}
        y_eff = self.y - Delta
        q, chi2 = self._gls(y_eff)
        # Ising paramagnetic marginalization over s_i = +/- 1 (2512.14814 Eq. B14)
        ising_corr = 0.0
        if use_ising and np.any(D_vec != 0.0):
            self._ensure_P_diag()
            y_bar = y_eff
            h = -D_vec * self._P_mv(y_bar)
            trJ = -np.sum((D_vec**2) * self.P_diag)
            # -2 ln L = y^T P y - Tr J - 2 sum ln(cosh h_i)  (subtracting N ln 2 so delta_G=0 gives 0)
            log_cosh = np.where(np.abs(h) > 20.0, np.abs(h) - math.log(2.0), np.log(np.cosh(h)))
            ising_corr = float(-trJ - 2.0 * np.sum(log_cosh))
        chi2_eff = chi2 + ising_corr
        H0 = 10.0**(q[self.iH] / 5.0)
        sigH0 = H0 * math.log(10.0) / 5.0 * math.sqrt(self.Sig[self.iH, self.iH])
        return {
            "delta_G": float(delta_G),
            "d_T_Mpc": float(d_T_Mpc),
            "gamma_SN": float(gamma_SN),
            "ceph_mode": ceph_mode,
            "use_ising": use_ising,
            "chi2": float(chi2),
            "ising_corr": float(ising_corr),
            "chi2_eff": float(chi2_eff),
            "dchi2": float(chi2_eff - self.chi2_0),
            "H0": float(H0),
            "sigH0": float(sigH0),
            "MB": float(q[self.iM]),
            "bW": float(q[self.ib]),
        }

    def mc_ising_check(self, delta_G: float, d_T_Mpc: float, gamma_SN: float = 1.46, n_mc: int = 20000, seed: int = 42):
        """Compare Ising paramagnetic approximation to direct Monte Carlo importance check
        of -2 ln E_s[ exp(0.5 s^T J s + s^T h) ] using exact P_full!"""
        self._ensure_P_diag()
        Delta, D_vec = self.build_shift(delta_G, d_T_Mpc, gamma_SN=gamma_SN, ceph_mode="mean")
        y_bar = self.y - Delta
        idx = np.where(D_vec != 0.0)[0]
        d = D_vec[idx]
        # Compute P_sub = P[idx, idx] directly without materializing full 3490x3490 P matrix!
        assert np.all(idx < self.ny_base)
        P_sub = self.Cinv_base[np.ix_(idx, idx)] - (self.Cinv_L[idx, :] @ self.Sig) @ self.Cinv_L[idx, :].T
        J = -np.outer(d, d) * P_sub
        h = -d * self._P_mv(y_bar)[idx]
        # Paramagnetic approx
        trJ = np.trace(J)
        logZ_para = 0.5 * trJ + np.sum(np.log(np.cosh(h)))  # relative to 2^N
        # Sample s_i independently from tilted measure P(s_i = +1) = sigma(2 h_i) (exact under para!)
        p_plus = 1.0 / (1.0 + np.exp(-2.0 * np.clip(h, -30, 30)))
        rng = np.random.default_rng(seed)
        J_off = J.copy()
        np.fill_diagonal(J_off, 0.0)
        # Compute E_{q}[ exp(0.5 s^T J_off s) ] by chunks
        vals = []
        chunk = 500
        for start in range(0, n_mc, chunk):
            m = min(chunk, n_mc - start)
            s = np.where(rng.random((m, len(idx))) < p_plus[None, :], 1.0, -1.0)
            quad = 0.5 * np.sum((s @ J_off) * s, axis=1)
            vals.append(quad)
        quad_all = np.concatenate(vals)
        mx = float(np.max(quad_all))
        log_ratio = mx + math.log(float(np.mean(np.exp(quad_all - mx))))
        logZ_mc = logZ_para + log_ratio
        # Also mean-field variance E_q[quad] and std
        return {
            "n_active_ceph": int(len(idx)),
            "n_mc": n_mc,
            "ising_corr_para": float(-2.0 * logZ_para),
            "ising_corr_mc": float(-2.0 * logZ_mc),
            "diff_dchi2_para_minus_mc": float(-2.0 * (logZ_para - logZ_mc)),
            "quad_mean": float(np.mean(quad_all)),
            "quad_std": float(np.std(quad_all)),
        }


class FastHostMaskEvaluator:
    """Exact precomputed evaluator for a fixed out_host mask and ceph_mode.
    Because Delta(dG, gamma_SN) = log10(1+dG) * (u_C + gamma_SN * u_S) + (-dmu_T(dG)) * u_T
    and D_vec(dG) = log10(1+dG) * d_C, precomputing P @ (y, u_C, u_S, u_T) once per host mask
    reproduces DistanceLadderModel.evaluate() (including Ising marginalization) to <1e-9."""

    def __init__(self, mod: DistanceLadderModel, d_T_Mpc: float, ceph_mode: str = "mean",
                 out_host_override: np.ndarray | None = None):
        self.mod = mod
        self.d_T_Mpc = float(d_T_Mpc)
        self.ceph_mode = ceph_mode
        mod._ensure_P_diag()
        out_host = (mod.host_d_Mpc > d_T_Mpc) if out_host_override is None else np.asarray(out_host_override, dtype=bool)
        n4258_out = 10.0**((mod.q0[mod.q_names.index("mu_N4258")] - 25.0) / 5.0) > d_T_Mpc
        ceph_out = np.zeros(3130, dtype=bool)
        valid_h = mod.ceph_host_idx >= 0
        ceph_out[valid_h] = out_host[mod.ceph_host_idx[valid_h]]
        if n4258_out:
            ceph_out[mod.L[:3130, mod.q_names.index("mu_N4258")] != 0] = True

        B_sel = {"mean": mod.B_mean, "2nd": mod.B2, "3rd": mod.B3, "fixed_4.0": np.full(3130, 4.0)}[ceph_mode]
        uC = np.zeros_like(mod.y)
        dC = np.zeros_like(mod.y)
        uC[:3130][ceph_out] = -2.5 * (0.5 * A_CEPH + B_sel[ceph_out])
        if ceph_mode == "mean":
            dC[:3130][ceph_out] = 2.5 * mod.B_diff[ceph_out]

        uS = np.zeros_like(mod.y)
        uS[3130:3207][out_host[mod.cal_sn_host_idx]] = -2.5
        if d_T_Mpc < 95.0:
            uS[3207:3484] = -2.5

        uT = np.zeros_like(mod.y)
        if mod.ntrgb > 0:
            for k, gal in enumerate(mod.trgb_hosts):
                if out_host[mod.host_names.index(gal)]:
                    uT[mod.ny_base + k] = 1.0

        self.Py0 = mod._P_mv(mod.y)
        self.PuC = mod._P_mv(uC)
        self.PuS = mod._P_mv(uS)
        self.PuT = mod._P_mv(uT) if np.any(uT != 0.0) else np.zeros_like(mod.y)

        self.yPuC = float(mod.y @ self.PuC)
        self.yPuS = float(mod.y @ self.PuS)
        self.yPuT = float(mod.y @ self.PuT)
        self.CC = float(uC @ self.PuC)
        self.CS = float(uC @ self.PuS)
        self.CT = float(uC @ self.PuT)
        self.SS = float(uS @ self.PuS)
        self.ST = float(uS @ self.PuT)
        self.TT = float(uT @ self.PuT)

        wH = mod.W[mod.iH]
        self.qH0 = float(mod.q0[mod.iH])
        self.wC = float(wH @ uC)
        self.wS = float(wH @ uS)
        self.wT = float(wH @ uT)

        idx = np.where(dC != 0.0)[0]
        self.idx = idx
        self.dC_a = dC[idx]
        self.dC2_Pdiag_sum = float(np.sum((self.dC_a**2) * mod.P_diag[idx]))
        self.Py0_a = self.Py0[idx]
        self.PuC_a = self.PuC[idx]
        self.PuS_a = self.PuS[idx]
        self.PuT_a = self.PuT[idx]

    def eval_fast(self, delta_G: float, gamma_SN: float, use_ising: bool = True) -> tuple[float, float]:
        if delta_G <= -1.0:
            return np.inf, np.nan
        lf = math.log10(1.0 + delta_G)
        if self.mod.ntrgb > 0:
            dmu_t = delta_mu_trgb_true_minus_inf(delta_G)
            if not math.isfinite(dmu_t):
                return np.inf, np.nan
            c = -dmu_t
        else:
            c = 0.0
        a = lf
        b = lf * gamma_SN
        dchi2_det = (
            -2.0 * (a * self.yPuC + b * self.yPuS + c * self.yPuT)
            + a * a * self.CC + b * b * self.SS + c * c * self.TT
            + 2.0 * (a * b * self.CS + a * c * self.CT + b * c * self.ST)
        )
        ising_corr = 0.0
        if use_ising and len(self.idx) > 0 and lf != 0.0:
            h = -(lf * self.dC_a) * (self.Py0_a - a * self.PuC_a - b * self.PuS_a - c * self.PuT_a)
            trJ = -(lf * lf) * self.dC2_Pdiag_sum
            abs_h = np.abs(h)
            log_cosh = np.where(abs_h > 20.0, abs_h - math.log(2.0), np.log(np.cosh(h)))
            ising_corr = float(-trJ - 2.0 * np.sum(log_cosh))
        qH = self.qH0 - a * self.wC - b * self.wS - c * self.wT
        return float(dchi2_det + ising_corr), float(10.0**(qH / 5.0))

    def solve_dG_for_H0(self, gamma_SN: float, target_H0: float = 67.4) -> float | None:
        """Exact closed-form root for H0_true(delta_G) = target_H0 in SH0ES (wT = 0)."""
        slope = -(self.wC + gamma_SN * self.wS)
        if abs(slope) < 1e-12:
            return None
        lf = (5.0 * math.log10(target_H0) - self.qH0) / slope
        if lf < -2.0 or lf > 2.0:
            return None
        return float(10.0**lf - 1.0)


def compute_mira_sbf_predictions() -> dict:
    """Predictions for Mira (Bhardwaj et al. 2025, 2507.10658) and IR SBF (Jensen et al. 2025, 2502.15935)."""
    # Miras: H0 = 73.06 +/- 2.67 km/s/Mpc; anchors: LMC, N4258, MW GCs (all < 8 Mpc);
    # calibrator hosts: M101 (6.8 Mpc) and NGC 1559 (19.6 Mpc) — both INSIDE 22.4 Mpc and 44 Mpc!
    # Therefore for d_T >= 20 Mpc, Mira-calibrated SN Ia shifts ONLY via the HF SNe:
    #   5 log10(H0_true / H0_obs) = -2.5 * gamma_SN * log10(1 + delta_G).
    H0_mira, sig_mira = 73.06, 2.67
    H0_sbf, sig_sbf = 73.8, math.hypot(0.7, 2.3)  # Jensen et al. 2025 (2502.15935)
    H0_planck, sig_planck = 67.4, 0.5
    rows = []
    for label, dG, dT, g_sn in [
        ("EGSM_WL", 0.04, 22.4, 1.46),
        ("OGSM_WL", 0.11, 44.0, 1.46),
        ("MP21_Ch", -0.10, 44.0, -1.50),
    ]:
        # Mira: M101 & NGC 1559 both inside d_T
        mira_shift = 10.0**(-0.5 * g_sn * math.log10(1.0 + dG))
        H0_mira_true = H0_mira * mira_shift
        z_mira_planck = (H0_mira_true - H0_planck) / math.hypot(sig_mira * mira_shift, sig_planck)
        # SBF (calibrated in Virgo 16.5 Mpc and Fornax 20 Mpc -> both inside 22.4 Mpc and 44 Mpc;
        # distant sample of 61 early-type galaxies spans ~20-100 Mpc, median ~60 Mpc > 44 Mpc, Coma ~101 Mpc):
        # SBF measures L_bar = <L^2>/<L> dominated by RGB/AGB giants (core-mass/luminosity scaling).
        # Evaluate sensitivity across effective exponent gamma_SBF in {-0.5, 0.0, +1.0, +2.0, +4.0}
        # (noting Banik et al. 2025 notes SBF depends on giant/MS average luminosity; Sakstein et al. 2019 RGB tip is negative!).
        sbf_sens = {}
        for g_sbf in [-0.5, 0.0, 1.0, 2.0, 4.0]:
            s_fac = 10.0**(-0.5 * g_sbf * math.log10(1.0 + dG))
            h_true = H0_sbf * s_fac
            sbf_sens[f"gamma_{g_sbf:+.1f}"] = {
                "H0_SBF_true": h_true,
                "sigma_vs_Planck": (h_true - H0_planck) / math.hypot(sig_sbf * s_fac, sig_planck),
            }
        # Exact gamma_SBF needed for SBF to match Planck (assuming all 61 distant hosts > d_T):
        g_sbf_need = -2.0 * math.log10(H0_planck / H0_sbf) / math.log10(1.0 + dG)
        rows.append({
            "benchmark": label,
            "delta_G": dG,
            "d_T_Mpc": dT,
            "gamma_SN": g_sn,
            "H0_Mira_true": H0_mira_true,
            "Mira_sigma_vs_Planck": z_mira_planck,
            "gamma_SBF_needed_for_Planck": g_sbf_need,
            "SBF_sensitivity": sbf_sens,
        })
    return {"benchmarks": rows}


def main() -> None:
    q_names, labels, y, L, C = load_shoes_data()
    trgb_all = load_trgb_datasets()
    # Invert base covariance once via Cholesky for exact, fast block-diagonal GLS
    cf_base = np.linalg.cholesky(C)
    Cinv_base = np.linalg.solve(cf_base.T, np.linalg.solve(cf_base, np.eye(len(y))))
    Cinv_base = 0.5 * (Cinv_base + Cinv_base.T)

    shoes = DistanceLadderModel(q_names, labels, y, L, C, Cinv_base)
    # Cross-check Cinv_base GLS against direct Cholesky GLS
    q_chk = np.linalg.solve(cf_base.T, np.linalg.solve(cf_base, y - L @ shoes.q0))
    chi2_chk = float((y - L @ shoes.q0) @ q_chk)
    assert abs(chi2_chk - shoes.chi2_0) < 1e-8, f"GLS mismatch: {chi2_chk} vs {shoes.chi2_0}"
    print(f"Baseline SH0ES R22: H0 = {10**(shoes.q0[shoes.iH]/5):.3f} +/- "
          f"{10**(shoes.q0[shoes.iH]/5)*math.log(10)/5*math.sqrt(shoes.Sig[shoes.iH,shoes.iH]):.3f}, "
          f"chi2 = {shoes.chi2_0:.2f} (dof={len(y)-len(q_names)})")

    joint_models = {}
    joint_freezp = {}
    for tname, tinfo in trgb_all.items():
        jm = DistanceLadderModel(q_names, labels, y, L, C, Cinv_base, trgb_info=tinfo,
                                 free_trgb_zp=False, host_d_ref=shoes.host_d_Mpc)
        jf = DistanceLadderModel(q_names, labels, y, L, C, Cinv_base, trgb_info=tinfo,
                                 free_trgb_zp=True, host_d_ref=shoes.host_d_Mpc)
        joint_models[tname] = jm
        joint_freezp[tname] = jf
        print(f"Baseline SH0ES+{tname}: N_trgb={jm.ntrgb}, chi2_0={jm.chi2_0:.2f}, H0={10**(jm.q0[jm.iH]/5):.3f}, "
              f"freeZP chi2_0={jf.chi2_0:.2f}")

    # List host overlaps with d > 22.4 Mpc and d > 44 Mpc
    host_overlaps = {}
    for tname, tinfo in trgb_all.items():
        ds = [(gal, float(shoes.host_d_Mpc[shoes.host_names.index(gal)]), mu_t,
               float(shoes.q0[shoes.host_names.index(gal)]),
               float(mu_t - shoes.q0[shoes.host_names.index(gal)]),
               float(math.hypot(sig_t, math.sqrt(shoes.Sig[shoes.host_names.index(gal), shoes.host_names.index(gal)]))))
              for gal, mu_t, sig_t in tinfo["rows"]]
        ds.sort(key=lambda x: x[1])
        host_overlaps[tname] = [
            {"galaxy": g, "d_Mpc": d, "mu_TRGB": mt, "mu_Ceph": mc, "diff_T_minus_C": df, "sig_diag": sg}
            for g, d, mt, mc, df, sg in ds
        ]

    # Benchmark evaluations
    benchmarks_spec = [
        ("Null", 0.0, 22.4, 1.46),
        ("EGSM_22.4_dG004_WL", 0.04, 22.4, 1.46),
        ("OGSM_44.0_dG011_WL", 0.11, 44.0, 1.46),
        ("R22out_80.0_dG011_WL", 0.11, 80.0, 1.46),
        ("MP21_44.0_dG-010_Ch", -0.10, 44.0, -1.50),
        ("MP21_80.0_dG-010_Ch", -0.10, 80.0, -1.50),
    ]
    benchmark_results = []
    for bname, dG, dT, gsn in benchmarks_spec:
        row = {"name": bname, "delta_G": dG, "d_T_Mpc": dT, "gamma_SN": gsn}
        row["SH0ES_mean"] = shoes.evaluate(dG, dT, gamma_SN=gsn, ceph_mode="mean", use_ising=False)
        row["SH0ES_ising"] = shoes.evaluate(dG, dT, gamma_SN=gsn, ceph_mode="mean", use_ising=True)
        row["SH0ES_2nd"] = shoes.evaluate(dG, dT, gamma_SN=gsn, ceph_mode="2nd", use_ising=False)
        row["SH0ES_3rd"] = shoes.evaluate(dG, dT, gamma_SN=gsn, ceph_mode="3rd", use_ising=False)
        # Joint SH0ES + TRGB (fixed anchor ZP and free TRGB ZP!)
        row["joint_fixedZP"] = {}
        row["joint_freeZP"] = {}
        for tname in trgb_all:
            jm = joint_models[tname]
            jf = joint_freezp[tname]
            # Use fixed-mean for speed and consistency across datasets, plus Ising for L24/F19!
            ev_f = jm.evaluate(dG, dT, gamma_SN=gsn, ceph_mode="mean", use_ising=True)
            ev_z = jf.evaluate(dG, dT, gamma_SN=gsn, ceph_mode="mean", use_ising=True)
            # Incremental TRGB penalty = dchi2_joint - dchi2_SH0ES
            ev_f["dchi2_trgb_incr"] = ev_f["dchi2"] - row["SH0ES_ising"]["dchi2"]
            ev_z["dchi2_trgb_incr"] = ev_z["dchi2"] - row["SH0ES_ising"]["dchi2"]
            row["joint_fixedZP"][tname] = ev_f
            row["joint_freeZP"][tname] = ev_z
        # Also note: for negative delta_G (MP21), TRGB formula 2003.12876 stays well-behaved (1-0.04663*0.9^8.389)
        benchmark_results.append(row)

    # Check exact best-fit delta_G and H0_true = 67.4 step size across d_T in [10, 80] Mpc
    # (WL gamma_SN = +1.46) under SH0ES-only and ALL FOUR separate TRGB catalogs (L24, F19, F25, A22)
    scan_dT = [10.0, 15.0, 20.0, 22.4, 23.2, 24.0, 25.0, 28.0, 32.0, 35.0, 40.0, 44.0, 50.0, 80.0]
    scan_results = []
    for dT in scan_dT:
        # Profile delta_G in [-0.08, 0.20] for SH0ES alone, and find delta_G achieving H0_true = 67.4
        res_s = minimize_scalar(lambda x: shoes.evaluate(x, dT, 1.46, "mean", False)["chi2"],
                                bounds=(-0.08, 0.20), method="bounded")
        ev_s = shoes.evaluate(float(res_s.x), dT, 1.46, "mean", False)
        # Solve H0_true(delta_G) = 67.4
        res_h = minimize_scalar(lambda x: (shoes.evaluate(x, dT, 1.46, "mean", False)["H0"] - 67.4)**2,
                                bounds=(0.0, 0.25), method="bounded")
        dG_planck = float(res_h.x)
        ev_p_s = shoes.evaluate(dG_planck, dT, 1.46, "mean", True)
        ev_p_l24 = joint_freezp["L24"].evaluate(dG_planck, dT, 1.46, "mean", True)
        ev_p_f19 = joint_freezp["F19"].evaluate(dG_planck, dT, 1.46, "mean", True)
        ev_p_f25 = joint_freezp["F25"].evaluate(dG_planck, dT, 1.46, "mean", True)
        ev_p_a22 = joint_freezp["A22"].evaluate(dG_planck, dT, 1.46, "mean", True)
        nets = {
            "L24": ev_p_l24["dchi2"],
            "F19": ev_p_f19["dchi2"],
            "F25": ev_p_f25["dchi2"],
            "A22": ev_p_a22["dchi2"],
        }
        min_cat = min(nets, key=nets.get)
        max_cat = max(nets, key=nets.get)
        scan_results.append({
            "d_T_Mpc": dT,
            "n_out_SH0ES": int(np.sum(shoes.host_d_Mpc > dT)),
            "best_dG_SH0ES": float(res_s.x),
            "best_dchi2_SH0ES": ev_s["dchi2"],
            "best_H0_SH0ES": ev_s["H0"],
            "dG_for_H0_67p4": dG_planck,
            "dchi2_SH0ES_at_67p4": ev_p_s["dchi2"],
            "dchi2_L24_freeZP_incr_at_67p4": ev_p_l24["dchi2"] - ev_p_s["dchi2"],
            "dchi2_F19_freeZP_incr_at_67p4": ev_p_f19["dchi2"] - ev_p_s["dchi2"],
            "dchi2_F25_freeZP_incr_at_67p4": ev_p_f25["dchi2"] - ev_p_s["dchi2"],
            "dchi2_A22_freeZP_incr_at_67p4": ev_p_a22["dchi2"] - ev_p_s["dchi2"],
            "dchi2_L24_freeZP_net_at_67p4": ev_p_l24["dchi2"],
            "dchi2_F19_freeZP_net_at_67p4": ev_p_f19["dchi2"],
            "dchi2_F25_freeZP_net_at_67p4": ev_p_f25["dchi2"],
            "dchi2_A22_freeZP_net_at_67p4": ev_p_a22["dchi2"],
            "min_net_dchi2_at_67p4": float(nets[min_cat]),
            "min_net_catalog": min_cat,
            "max_net_dchi2_at_67p4": float(nets[max_cat]),
            "max_net_catalog": max_cat,
        })

    # Exhaustive check of EVERY distinct host-count interval between adjacent SH0ES hosts in [6.8, 85] Mpc
    ds_sorted = np.sort(shoes.host_d_Mpc)
    interval_scan = []
    for i in range(len(ds_sorted)):
        lo = float(ds_sorted[i])
        hi = float(ds_sorted[i + 1]) if i + 1 < len(ds_sorted) else 85.0
        mid = 0.5 * (lo + hi)
        if mid < 8.0:
            continue
        res_h = minimize_scalar(lambda x: (shoes.evaluate(x, mid, 1.46, "mean", False)["H0"] - 67.4)**2,
                                bounds=(0.0, 0.25), method="bounded")
        dG_p = float(res_h.x)
        ev_s = shoes.evaluate(dG_p, mid, 1.46, "mean", True)["dchi2"]
        nets_i = {tn: joint_freezp[tn].evaluate(dG_p, mid, 1.46, "mean", True)["dchi2"]
                  for tn in ["L24", "F19", "F25", "A22"]}
        interval_scan.append({
            "d_lo_Mpc": lo,
            "d_hi_Mpc": hi,
            "n_out_SH0ES": int(np.sum(shoes.host_d_Mpc > mid)),
            "dG_for_H0_67p4": dG_p,
            "dchi2_SH0ES": float(ev_s),
            "net_L24": float(nets_i["L24"]),
            "net_F19": float(nets_i["F19"]),
            "net_F25": float(nets_i["F25"]),
            "net_A22": float(nets_i["A22"]),
            "min_net": float(min(nets_i.values())),
        })

    # Also test Ruchika et al. (2024) 2306.05450 claim: at d_T = 22.4 Mpc, profile over gamma_SN in [-3, +4]
    # at delta_G = +0.04 (both with SH0ES alone and with L24)!
    res_g = minimize_scalar(lambda g: shoes.evaluate(0.04, 22.4, g, "mean", False)["chi2"],
                            bounds=(-5.0, 6.0), method="bounded")
    ruchika_check = {
        "d_T_Mpc": 22.4,
        "delta_G": 0.04,
        "best_gamma_SN_SH0ES": float(res_g.x),
        "best_n_Mch_SH0ES": float(-2.0 * res_g.x / 3.0),
        "SH0ES_at_best_gamma": shoes.evaluate(0.04, 22.4, float(res_g.x), "mean", True),
        "SH0ES_at_WL_1p46": shoes.evaluate(0.04, 22.4, 1.46, "mean", True),
        "SH0ES_at_Ch_-1p50": shoes.evaluate(0.04, 22.4, -1.50, "mean", True),
    }

    # Test TRGB+Cepheid cross-calibration WITHOUT any G-shift on SNe (i.e. pure spatial/local Cepheid+TRGB test)
    # and MC convergence check on the Ising paramagnetic approximation!
    ising_mc_egsm = shoes.mc_ising_check(0.04, 22.4, 1.46, n_mc=20000, seed=42)
    ising_mc_egsm_40k = shoes.mc_ising_check(0.04, 22.4, 1.46, n_mc=40000, seed=123)
    ising_mc_l24 = joint_freezp["L24"].mc_ising_check(0.04, 22.4, 1.46, n_mc=20000, seed=42)

    # Also evaluate exact Cepheid-only delta_G upper bound at d_T = 22.4 Mpc (marginalized over gamma_SN? No, fixed WL and fixed free TRGB ZP)
    # via fine grid convergence check (50, 100, 200 grid points for dG in [0, 0.10] using L24 freeZP)
    grid_conv = []
    for ng in [50, 100, 200, 400]:
        dg_grid = np.linspace(-0.02, 0.10, ng)
        dchi2_arr = np.array([joint_freezp["L24"].evaluate(float(x), 22.4, 1.46, "mean", True)["dchi2"] for x in dg_grid])
        idx_min = int(np.argmin(dchi2_arr))
        # Find 2-sigma (dchi2 = 4.0) upper bound relative to minimum
        mask_hi = (dg_grid > dg_grid[idx_min]) & (dchi2_arr - dchi2_arr[idx_min] >= 4.0)
        dG_95 = float(dg_grid[mask_hi][0]) if np.any(mask_hi) else np.nan
        grid_conv.append({
            "n_grid": ng,
            "best_dG": float(dg_grid[idx_min]),
            "dchi2_min": float(dchi2_arr[idx_min]),
            "dG_upper_dchi2_4": dG_95,
        })

    # Compute exact chi2 of pure L24 & F19 differential step for dG=+0.04 at d_T=22.4 Mpc
    # using host-level mu_TRGB - mu_Ceph diagonal check as sanity check against full covariance!
    def diag_trgb_check(tname: str, dG: float, dT: float):
        rows = host_overlaps[tname]
        # Weighted offset inside vs outside dT
        in_d, in_w, out_d, out_w = [], [], [], []
        for r in rows:
            if r["d_Mpc"] <= dT:
                in_d.append(r["diff_T_minus_C"]); in_w.append(1.0 / r["sig_diag"]**2)
            else:
                out_d.append(r["diff_T_minus_C"]); out_w.append(1.0 / r["sig_diag"]**2)
        if not in_d or not out_d:
            return None
        mu_in = np.sum(np.array(in_d) * np.array(in_w)) / np.sum(in_w)
        mu_out = np.sum(np.array(out_d) * np.array(out_w)) / np.sum(out_w)
        sig_diff = math.sqrt(1.0 / np.sum(in_w) + 1.0 / np.sum(out_w))
        obs_step = mu_out - mu_in
        pred_step = 2.5 * (0.5 * A_CEPH + float(np.mean(shoes.B_mean))) * math.log10(1.0 + dG) - delta_mu_trgb_true_minus_inf(dG)
        return {
            "n_in": len(in_d), "n_out": len(out_d),
            "mean_in_T_minus_C": float(mu_in), "mean_out_T_minus_C": float(mu_out),
            "obs_step_out_minus_in": float(obs_step), "sig_step_diag": float(sig_diff),
            "pred_step_out_minus_in": float(pred_step),
            "tension_sigma_diag": float((pred_step - obs_step) / sig_diff),
        }

    diag_checks = {
        "L24_EGSM_22.4": diag_trgb_check("L24", 0.04, 22.4),
        "F19_EGSM_22.4": diag_trgb_check("F19", 0.04, 22.4),
        "F25_EGSM_22.4": diag_trgb_check("F25", 0.04, 22.4),
        "A22_dT_14.0": diag_trgb_check("A22", 0.0392, 14.0),
        "A22_dT_15.0": diag_trgb_check("A22", 0.0401, 15.0),
        "A22_dT_20.0": diag_trgb_check("A22", 0.0453, 20.0),
        "F19_dT_28": diag_trgb_check("F19", 0.04, 28.0),
    }

    # Sensitivity checks at EGSM (delta_G=0.04): L24 with tabulated sigma_sys added in quadrature,
    # and F25 with borderline host N4639 (22.78 Mpc) classified inside (d_T = 22.8 Mpc)
    l24_sys_info = {"anchor": trgb_all["L24"]["anchor"], "rows": trgb_all["L24"]["rows_with_sys"]}
    jf_l24_sys = DistanceLadderModel(q_names, labels, y, L, C, Cinv_base, trgb_info=l24_sys_info,
                                     free_trgb_zp=True, host_d_ref=shoes.host_d_Mpc)
    ev_egsm_s = shoes.evaluate(0.04, 22.4, 1.46, "mean", True)
    ev_egsm_l24_sys = jf_l24_sys.evaluate(0.04, 22.4, 1.46, "mean", True)
    ev_s_228 = shoes.evaluate(0.04, 22.8, 1.46, "mean", True)
    ev_f25_228 = joint_freezp["F25"].evaluate(0.04, 22.8, 1.46, "mean", True)
    # Pure 37x37 host check for L24 with sigma_sys in quadrature
    host_sig_37 = shoes.Sig[:37, :37]
    def pure_trgb_host_dchi2(rows, dG, dT):
        idxs = [shoes.host_names.index(g) for g, _, _ in rows]
        diff_vec = np.array([mt - shoes.q0[i] for (g, mt, _), i in zip(rows, idxs)])
        cov_d = host_sig_37[np.ix_(idxs, idxs)] + np.diag([sg**2 for _, _, sg in rows])
        cinv_d = np.linalg.inv(cov_d)
        one = np.ones(len(rows))
        pred = np.zeros(len(rows))
        dmu_t = delta_mu_trgb_true_minus_inf(dG)
        dmu_c = 2.5 * (0.5 * A_CEPH + float(np.mean(shoes.B_mean))) * math.log10(1.0 + dG)
        for k, i in enumerate(idxs):
            if shoes.host_d_Mpc[i] > dT:
                pred[k] = dmu_c - dmu_t
        zp0 = float((one @ cinv_d @ diff_vec) / (one @ cinv_d @ one))
        r0 = diff_vec - zp0 * one
        c0 = float(r0 @ cinv_d @ r0)
        dv = diff_vec - pred
        zp1 = float((one @ cinv_d @ dv) / (one @ cinv_d @ one))
        r1 = dv - zp1 * one
        c1 = float(r1 @ cinv_d @ r1)
        return c1 - c0

    egsm_sensitivity_checks = {
        "L24_with_sigma_sys_freeZP_incr": float(ev_egsm_l24_sys["dchi2"] - ev_egsm_s["dchi2"]),
        "L24_with_sigma_sys_freeZP_net": float(ev_egsm_l24_sys["dchi2"]),
        "L24_with_sigma_sys_pure37x37": float(pure_trgb_host_dchi2(l24_sys_info["rows"], 0.04, 22.4)),
        "F25_dT22p8_SH0ES_dchi2": float(ev_s_228["dchi2"]),
        "F25_dT22p8_freeZP_incr": float(ev_f25_228["dchi2"] - ev_s_228["dchi2"]),
        "F25_dT22p8_freeZP_net": float(ev_f25_228["dchi2"]),
    }

    mira_sbf = compute_mira_sbf_predictions()

    # Self-consistent true-distance check: iterate out_host = (d_true > d_T) on SH0ES for EGSM/OGSM
    sc_checks = []
    for label, dG, dT, gsn in [("EGSM_22.4_dG004_WL", 0.04, 22.4, 1.46), ("OGSM_44.0_dG011_WL", 0.11, 44.0, 1.46)]:
        out_h = shoes.host_d_Mpc > dT
        for it in range(10):
            D_sc, _ = shoes.build_shift(dG, dT, gamma_SN=gsn, ceph_mode="mean", out_host_override=out_h)
            q_sc, _ = shoes._gls(shoes.y - D_sc)
            d_true = np.array([10.0**((q_sc[i] - 25.0) / 5.0) for i in range(37)])
            new_out = d_true > dT
            if np.array_equal(new_out, out_h):
                break
            out_h = new_out
        ev_s = shoes.evaluate(dG, dT, gamma_SN=gsn, ceph_mode="mean", use_ising=True, out_host_override=out_h)
        row_sc = {"name": label, "n_out": int(np.sum(out_h)), "iters": it + 1, "SH0ES_ising": ev_s, "joint_freeZP_incr": {}}
        for tn in ["F19", "A22", "L24", "F25"]:
            ev_t = joint_freezp[tn].evaluate(dG, dT, gamma_SN=gsn, ceph_mode="mean", use_ising=True, out_host_override=out_h)
            row_sc["joint_freeZP_incr"][tn] = float(ev_t["dchi2"] - ev_s["dchi2"])
        sc_checks.append(row_sc)

    # Self-consistent maximal d_true > d_T bistable fixed-point check at H0 = 67.4
    bistable_checks = []
    for dT in [22.4, 24.0, 25.0, 26.0, 28.0, 35.0, 44.0]:
        out_max = np.ones(37, dtype=bool)
        dG_max = 0.05
        for _ in range(15):
            res_m = minimize_scalar(lambda x: (shoes.evaluate(x, dT, 1.46, "mean", False, out_host_override=out_max)["H0"] - 67.4)**2,
                                    bounds=(0.0, 0.25), method="bounded")
            dG_max = float(res_m.x)
            D_sc, _ = shoes.build_shift(dG_max, dT, 1.46, "mean", out_host_override=out_max)
            q_sc, _ = shoes._gls(shoes.y - D_sc)
            d_true = np.array([10.0**((q_sc[i] - 25.0) / 5.0) for i in range(37)])
            new_out = d_true > dT
            if np.array_equal(new_out, out_max):
                break
            out_max = new_out
        ev_s = shoes.evaluate(dG_max, dT, 1.46, "mean", True, out_host_override=out_max)
        bistable_checks.append({
            "d_T_Mpc": dT,
            "n_out_maxFP": int(np.sum(out_max)),
            "dG_for_H0_67p4": dG_max,
            "dchi2_SH0ES_maxFP": float(ev_s["dchi2"]),
            "net_A22_maxFP": float(joint_freezp["A22"].evaluate(dG_max, dT, 1.46, "mean", True, out_host_override=out_max)["dchi2"]),
            "net_L24_maxFP": float(joint_freezp["L24"].evaluate(dG_max, dT, 1.46, "mean", True, out_host_override=out_max)["dchi2"]),
        })

    # Exact joint SH0ES + TRGB + Planck H0 prior (67.4 +/- 0.5) profiled delta_G scan across d_T
    # By exact Schur complement for a single Gaussian prior on 5*log10(H0):
    #   chi2_joint_min(dG) = chi2_ladder(dG) + (5*log10(H0_ladder(dG)) - y_P)^2 / (Sig[iH,iH] + sig_P^2).
    y_P = 5.0 * math.log10(67.4)
    sig_P = 5.0 / math.log(10.0) * (0.5 / 67.4)
    planck_models = {"SH0ES": shoes, "L24": joint_freezp["L24"], "F19": joint_freezp["F19"],
                     "F25": joint_freezp["F25"], "A22": joint_freezp["A22"]}
    planck_null_tension = {}
    for pname, pmod in planck_models.items():
        chi2_p0 = float((pmod.q0[pmod.iH] - y_P)**2 / (pmod.Sig[pmod.iH, pmod.iH] + sig_P**2))
        planck_null_tension[pname] = {"H0_null": float(10.0**(pmod.q0[pmod.iH] / 5.0)),
                                      "chi2_Planck_null": chi2_p0, "sigma_null": math.sqrt(chi2_p0)}
    planck_profiled_scan = []
    for dT in scan_dT:
        row_p = {"d_T_Mpc": dT}
        for pname, pmod in planck_models.items():
            var_tot = pmod.Sig[pmod.iH, pmod.iH] + sig_P**2
            def obj_p(dg):
                ev = pmod.evaluate(dg, dT, 1.46, "mean", True)
                q_iH = 5.0 * math.log10(ev["H0"])
                return ev["dchi2"] + (q_iH - y_P)**2 / var_tot
            res_p = minimize_scalar(obj_p, bounds=(-0.05, 0.20), method="bounded")
            dg_p = float(res_p.x)
            ev_p = pmod.evaluate(dg_p, dT, 1.46, "mean", True)
            p_pen = float((5.0 * math.log10(ev_p["H0"]) - y_P)**2 / var_tot)
            row_p[pname] = {
                "best_dG": dg_p,
                "H0_ladder": float(ev_p["H0"]),
                "dchi2_ladder": float(ev_p["dchi2"]),
                "chi2_Planck_resid": p_pen,
                "dchi2_total_resid": float(ev_p["dchi2"] + p_pen),
            }
        planck_profiled_scan.append(row_p)

    # Diagnostic for NGC 5584 (the 23.61 Mpc boundary host causing the SH0ES jump from -5.40 to +9.27)
    i_n5584 = shoes.host_names.index("N5584")
    sn_mask_5584 = (shoes.cal_sn_host_idx == i_n5584)
    n5584_diag = {
        "d_Mpc": float(shoes.host_d_Mpc[i_n5584]),
        "n_cepheids": int(np.sum(shoes.ceph_host_idx == i_n5584)),
        "n_cal_sn": int(np.sum(sn_mask_5584)),
        "cal_sn_residuals_mag": [float(v) for v in (shoes.y[3130:3207][sn_mask_5584] - shoes.q0[i_n5584] - shoes.q0[shoes.iM])],
    }

    # Pure 37x37 host-level Cepheid-vs-TRGB cross-check (independent of SN Ia / H0 / dchi2_SH0ES)
    trgb_only_checks = {}
    for tn, tinfo in trgb_all.items():
        rows = tinfo["rows"]
        idxs = [shoes.host_names.index(g) for g, _, _ in rows]
        trgb_only_checks[tn] = {
            "dchi2_EGSM_22.4": pure_trgb_host_dchi2(rows, 0.04, 22.4),
            "dchi2_OGSM_44.0": pure_trgb_host_dchi2(rows, 0.11, 44.0),
            "n_out_22.4": int(sum(shoes.host_d_Mpc[i] > 22.4 for i in idxs)),
            "n_out_44.0": int(sum(shoes.host_d_Mpc[i] > 44.0 for i in idxs)),
        }

    # Cepheid crossing-mode robustness check across 22.4-50 Mpc (H0_true = 67.4, gamma_SN = +1.46)
    crossing_mode_robustness = []
    for dT in [22.4, 23.2, 24.0, 25.0, 35.0, 44.0, 50.0]:
        row_cm = {"d_T_Mpc": dT}
        for lbl, mode, use_is in [("2nd", "2nd", False), ("3rd", "3rd", False), ("mean", "mean", False), ("ising", "mean", True)]:
            res_cm = minimize_scalar(lambda x: (shoes.evaluate(x, dT, 1.46, mode, False)["H0"] - 67.4)**2,
                                     bounds=(0.0, 0.25), method="bounded")
            dg_cm = float(res_cm.x)
            ev_cm = shoes.evaluate(dg_cm, dT, 1.46, mode, use_is)
            row_cm[lbl] = {"dG_for_H0_67p4": dg_cm, "dchi2_SH0ES": float(ev_cm["dchi2"])}
        crossing_mode_robustness.append(row_cm)

    # Negative-delta_G MP21 branch (gamma_SN = -1.50, naive Chandrasekhar L_SN ~ G^-3/2) across 10-80 Mpc
    mp21_scan = []
    for dT in [10.0, 15.0, 20.0, 22.4, 24.0, 25.0, 30.0, 35.0, 44.0, 50.0, 80.0]:
        res_mp = minimize_scalar(lambda x: (shoes.evaluate(x, dT, -1.50, "mean", False)["H0"] - 67.4)**2,
                                 bounds=(-0.45, 0.0), method="bounded")
        dg_mp = float(res_mp.x)
        ev_mp = shoes.evaluate(dg_mp, dT, -1.50, "mean", True)
        nets_mp = {tn: float(joint_freezp[tn].evaluate(dg_mp, dT, -1.50, "mean", True)["dchi2"])
                   for tn in ["L24", "F19", "F25", "A22"]}
        mp21_scan.append({
            "d_T_Mpc": dT,
            "n_out_SH0ES": int(np.sum(shoes.host_d_Mpc > dT)),
            "best_dG_in_neg045_0": dg_mp,
            "H0_achieved": float(ev_mp["H0"]),
            "reaches_H0_67p4": abs(float(ev_mp["H0"]) - 67.4) < 0.05,
            "dchi2_SH0ES": float(ev_mp["dchi2"]),
            "net_L24": nets_mp["L24"],
            "net_F19": nets_mp["F19"],
            "net_F25": nets_mp["F25"],
            "net_A22": nets_mp["A22"],
        })

    # Finite transition-width sensitivity check: smooth tanh((d - d_T)/w) for w = 1.5 Mpc (tau ~ 5 Myr)
    # and w = 4.6 Mpc (tau ~ 15 Myr), matching the physical transition widths of Section 3.2.
    def eval_smooth_step(mod: DistanceLadderModel, dG: float, dT: float, w_Mpc: float, gsn: float = 1.46):
        f_host = 0.5 * (1.0 + np.tanh((mod.host_d_Mpc - dT) / w_Mpc))
        d_n4258 = 10.0**((mod.q0[mod.q_names.index("mu_N4258")] - 25.0) / 5.0)
        f_n4258 = 0.5 * (1.0 + math.tanh((d_n4258 - dT) / w_Mpc))
        lg = math.log10(1.0 + dG)
        Delta = np.zeros_like(mod.y)
        D_vec = np.zeros_like(mod.y)
        f_ceph = np.zeros(3130)
        valid = mod.ceph_host_idx >= 0
        f_ceph[valid] = f_host[mod.ceph_host_idx[valid]]
        f_ceph[mod.L[:3130, mod.q_names.index("mu_N4258")] != 0] = f_n4258
        Delta[:3130] = -2.5 * f_ceph * (0.5 * A_CEPH + mod.B_mean) * lg
        D_vec[:3130] = -2.5 * f_ceph * mod.B_diff * lg
        Delta[3130:3207] = -2.5 * f_host[mod.cal_sn_host_idx] * gsn * lg
        Delta[3207:3484] = -2.5 * gsn * lg
        if mod.ntrgb > 0:
            for k, gal in enumerate(mod.trgb_hosts):
                hi = mod.host_names.index(gal)
                Delta[mod.ny_base + k] = -delta_mu_trgb_true_minus_inf(float(f_host[hi]) * dG)
        q, chi2_det = mod._gls(mod.y - Delta)
        mod._ensure_P_diag()
        res = (mod.y - Delta) - mod.L @ q
        h_vec = D_vec * mod._Cinv_mv(res)
        diag_term = 0.5 * (D_vec**2) * mod.P_diag
        mask = np.abs(D_vec) > 0
        ising_corr = float(-2.0 * np.sum(np.log(np.cosh(h_vec[mask])) - diag_term[mask]))
        return {"H0": float(10.0**(q[mod.iH] / 5.0)), "dchi2": float((chi2_det + ising_corr) - mod.chi2_0)}

    smooth_width_scan = []
    for w_Mpc in [1.5, 4.6]:
        for dT in [22.4, 24.0, 25.0, 28.0, 35.0, 44.0, 50.0]:
            res_sm = minimize_scalar(lambda x: (eval_smooth_step(shoes, x, dT, w_Mpc)["H0"] - 67.4)**2,
                                     bounds=(0.0, 0.25), method="bounded")
            dg_sm = float(res_sm.x)
            ev_sm = eval_smooth_step(shoes, dg_sm, dT, w_Mpc)
            nets_sm = {tn: eval_smooth_step(joint_freezp[tn], dg_sm, dT, w_Mpc)["dchi2"]
                       for tn in ["L24", "F19", "F25", "A22"]}
            smooth_width_scan.append({
                "w_Mpc": w_Mpc,
                "d_T_Mpc": dT,
                "dG_for_H0_67p4": dg_sm,
                "dchi2_SH0ES": ev_sm["dchi2"],
                "net_L24": nets_sm["L24"],
                "net_F19": nets_sm["F19"],
                "net_F25": nets_sm["F25"],
                "net_A22": nets_sm["A22"],
                "min_net": float(min(nets_sm.values())),
            })

    # Exact 37-host leave-one-host-out jackknife on SH0ES R22 (mean B, H0_true = 67.4, gamma_SN = +1.46):
    # marginalizing over a free SN offset for host k tests single-host sensitivity across 24-50 Mpc.
    jackknife_summary = []
    _L_base = shoes.L
    _Cinv_Lb = shoes.Cinv_L
    _y_base = shoes.y
    for dT in [24.0, 25.0, 28.0, 35.0, 44.0, 50.0]:
        _vals = []
        for k_drop in range(37):
            _col = np.zeros((len(_y_base), 1))
            _col[3130:3207, 0] = (shoes.cal_sn_host_idx == k_drop).astype(float)
            _La = np.hstack([_L_base, _col])
            _Cinv_La = np.hstack([_Cinv_Lb, shoes.Cinv_base @ _col])
            _Siga = np.linalg.inv(_La.T @ _Cinv_La)
            _Wa = _Siga @ _Cinv_La.T
            _qa0 = _Wa @ _y_base
            _r0 = _y_base - _La @ _qa0
            _c0 = float(_r0 @ (shoes.Cinv_base @ _r0))
            def _eval_jk(dG):
                _D, _ = shoes.build_shift(dG, dT, 1.46, "mean")
                _yt = _y_base - _D
                _qa = _Wa @ _yt
                _ra = _yt - _La @ _qa
                return float(10.0**(_qa[shoes.iH] / 5.0)), float(_ra @ (shoes.Cinv_base @ _ra)) - _c0
            _res_jk = minimize_scalar(lambda x: (_eval_jk(x)[0] - 67.4)**2, bounds=(0.0, 0.25), method="bounded")
            _dg_jk = float(_res_jk.x)
            _, _dx_jk = _eval_jk(_dg_jk)
            _vals.append((_dx_jk, shoes.host_names[k_drop], float(shoes.host_d_Mpc[k_drop]), _dg_jk))
        _vals.sort(key=lambda t: t[0])
        jackknife_summary.append({
            "d_T_Mpc": dT,
            "min_dchi2_SH0ES_meanB": _vals[0][0],
            "min_dropped_host": _vals[0][1],
            "min_dropped_host_d_Mpc": _vals[0][2],
            "second_min_dchi2": _vals[1][0],
            "second_min_dropped_host": _vals[1][1],
            "median_dchi2": _vals[18][0],
            "max_dchi2": _vals[-1][0],
        })

    # === Supernova exponent gamma_SN dependence analysis (L_std ~ G^gamma_SN ~ M_Ch^(-2*gamma_SN/3)) ===
    # Cross-check FastHostMaskEvaluator against direct DistanceLadderModel.evaluate()
    max_fe_err_chi2 = 0.0
    max_fe_err_H0 = 0.0
    for dT_chk in [22.4, 24.0, 35.0, 44.0]:
        for mod_chk in [shoes, joint_freezp["L24"], joint_freezp["A22"]]:
            fe_chk = FastHostMaskEvaluator(mod_chk, dT_chk, "mean")
            for dG_chk, g_chk in [(0.04, 1.46), (0.06, 2.52), (-0.10, -1.50), (0.036, 4.61)]:
                dc_f, h0_f = fe_chk.eval_fast(dG_chk, g_chk, True)
                ev_ex = mod_chk.evaluate(dG_chk, dT_chk, g_chk, "mean", True)
                max_fe_err_chi2 = max(max_fe_err_chi2, abs(dc_f - ev_ex["dchi2"]))
                max_fe_err_H0 = max(max_fe_err_H0, abs(h0_f - ev_ex["H0"]))
    assert max_fe_err_chi2 < 1e-8 and max_fe_err_H0 < 1e-10, (
        f"FastHostMaskEvaluator mismatch: dchi2={max_fe_err_chi2}, H0={max_fe_err_H0}"
    )

    # Precompute fast evaluators for all 22 distinct host-count intervals in (23.61, 51.14) Mpc
    # and for the 13 Table 5 thresholds in [10, 50] Mpc
    intervals_22 = []
    for i in range(len(ds_sorted) - 1):
        lo_i, hi_i = float(ds_sorted[i]), float(ds_sorted[i + 1])
        mid_i = 0.5 * (lo_i + hi_i)
        if 23.61 < mid_i < 51.14:
            intervals_22.append((lo_i, hi_i, mid_i, int(np.sum(shoes.host_d_Mpc > mid_i))))

    fe_22 = {}
    for lo_i, hi_i, mid_i, nout_i in intervals_22:
        fe_22[mid_i] = {
            "SH0ES": FastHostMaskEvaluator(shoes, mid_i, "mean"),
            "SH0ES_2nd": FastHostMaskEvaluator(shoes, mid_i, "2nd"),
            "SH0ES_3rd": FastHostMaskEvaluator(shoes, mid_i, "3rd"),
            "SH0ES_fix4": FastHostMaskEvaluator(shoes, mid_i, "fixed_4.0"),
            "L24": FastHostMaskEvaluator(joint_freezp["L24"], mid_i, "mean"),
            "F19": FastHostMaskEvaluator(joint_freezp["F19"], mid_i, "mean"),
            "F25": FastHostMaskEvaluator(joint_freezp["F25"], mid_i, "mean"),
            "A22": FastHostMaskEvaluator(joint_freezp["A22"], mid_i, "mean"),
            "L24_fix": FastHostMaskEvaluator(joint_models["L24"], mid_i, "mean"),
            "F19_fix": FastHostMaskEvaluator(joint_models["F19"], mid_i, "mean"),
            "F25_fix": FastHostMaskEvaluator(joint_models["F25"], mid_i, "mean"),
            "A22_fix": FastHostMaskEvaluator(joint_models["A22"], mid_i, "mean"),
        }

    dT_grid_gamma = [10.0, 15.0, 20.0, 22.4, 23.2, 24.0, 25.0, 28.0, 32.0, 35.0, 40.0, 44.0, 50.0]
    dT_24_50 = [24.0, 25.0, 28.0, 32.0, 35.0, 40.0, 44.0, 50.0]
    fe_grid = {
        dT: {
            "SH0ES": FastHostMaskEvaluator(shoes, dT, "mean"),
            "L24": FastHostMaskEvaluator(joint_freezp["L24"], dT, "mean"),
            "F19": FastHostMaskEvaluator(joint_freezp["F19"], dT, "mean"),
            "F25": FastHostMaskEvaluator(joint_freezp["F25"], dT, "mean"),
            "A22": FastHostMaskEvaluator(joint_freezp["A22"], dT, "mean"),
        }
        for dT in dT_grid_gamma
    }

    gamma_scan_values = [-1.50, 0.00, 1.00, 1.46, 1.50, 1.80, 2.00, 2.50, 2.52, 3.00, 3.54, 4.00, 4.61]
    gamma_sn_table5b = []
    for gsn in gamma_scan_values:
        per_dT = []
        for dT in dT_grid_gamma:
            fe_s = fe_grid[dT]["SH0ES"]
            dG_p = fe_s.solve_dG_for_H0(gsn, 67.4)
            if dG_p is None or dG_p <= -0.99 or dG_p > 5.0:
                per_dT.append({
                    "d_T_Mpc": dT,
                    "dG_for_H0_67p4": None,
                    "dchi2_SH0ES": None,
                    "net_L24": None, "net_F19": None, "net_F25": None, "net_A22": None,
                    "min_net": None, "min_cat": None,
                })
                continue
            dc_s, _ = fe_s.eval_fast(dG_p, gsn, True)
            nets_g = {}
            for tn in ["L24", "F19", "F25", "A22"]:
                dc_t, _ = fe_grid[dT][tn].eval_fast(dG_p, gsn, True)
                nets_g[tn] = float(dc_t) if math.isfinite(dc_t) else None
            fin_nets = {k: v for k, v in nets_g.items() if v is not None}
            mc = min(fin_nets, key=fin_nets.get) if fin_nets else None
            per_dT.append({
                "d_T_Mpc": dT,
                "dG_for_H0_67p4": float(dG_p),
                "dchi2_SH0ES": float(dc_s),
                "net_L24": nets_g["L24"],
                "net_F19": nets_g["F19"],
                "net_F25": nets_g["F25"],
                "net_A22": nets_g["A22"],
                "min_net": float(fin_nets[mc]) if mc else None,
                "min_cat": mc,
            })

        # Summary across ALL 22 distinct host-count intervals in (23.61, 51.14) Mpc
        sh22, n422, dg22 = [], [], []
        n_ge9, n_ge6, n_ge4 = 0, 0, 0
        for lo_i, hi_i, mid_i, nout_i in intervals_22:
            dG_i = fe_22[mid_i]["SH0ES"].solve_dG_for_H0(gsn, 67.4)
            if dG_i is None or dG_i <= -0.99 or dG_i > 5.0:
                n_ge9 += 1; n_ge6 += 1; n_ge4 += 1
                continue
            dc_s, _ = fe_22[mid_i]["SH0ES"].eval_fast(dG_i, gsn, True)
            sh22.append((dc_s, lo_i, hi_i, nout_i))
            dg22.append(dG_i)
            if dc_s >= 9.0:
                n_ge9 += 1
            if dc_s >= 6.0:
                n_ge6 += 1
            if dc_s >= 4.0:
                n_ge4 += 1
            if dG_i < 0.435:
                nets_i = {tn: fe_22[mid_i][tn].eval_fast(dG_i, gsn, True)[0] for tn in ["L24", "F19", "F25", "A22"]}
                mc_i = min(nets_i, key=nets_i.get)
                n422.append((nets_i[mc_i], mc_i, lo_i, hi_i, nout_i))
        mn_sh = min(sh22, key=lambda x: x[0])
        mx_sh = max(sh22, key=lambda x: x[0])
        mn_n4 = min(n422, key=lambda x: x[0]) if n422 else (None, None, None, None, None)
        mx_n4 = max(n422, key=lambda x: x[0]) if n422 else (None, None, None, None, None)
        gamma_sn_table5b.append({
            "gamma_SN": float(gsn),
            "n_Mch": float(-2.0 * gsn / 3.0),
            "per_dT": per_dT,
            "summary_22_intervals_23p6_51p1": {
                "min_dchi2_SH0ES": float(mn_sh[0]),
                "min_SH0ES_interval_Mpc": [mn_sh[1], mn_sh[2]],
                "min_SH0ES_n_out": mn_sh[3],
                "max_dchi2_SH0ES": float(mx_sh[0]),
                "min_net_4cat": float(mn_n4[0]) if mn_n4[0] is not None else None,
                "min_net_4cat_catalog": mn_n4[1],
                "min_net_4cat_interval_Mpc": [mn_n4[2], mn_n4[3]] if mn_n4[2] is not None else None,
                "max_net_4cat": float(mx_n4[0]) if mx_n4[0] is not None else None,
                "n_intervals_SH0ES_ge9": int(n_ge9),
                "n_intervals_SH0ES_ge6": int(n_ge6),
                "n_intervals_SH0ES_ge4": int(n_ge4),
                "dG_min_22": float(min(dg22)),
                "dG_max_22": float(max(dg22)),
            },
        })

    # Exact root-solved gamma_SN exclusion boundaries across ALL 22 intervals in (23.61, 51.14) Mpc
    def _min_22_sh(gsn: float, key: str = "SH0ES", use_is: bool = True) -> float:
        best = 1e12
        for lo_i, hi_i, mid_i, _ in intervals_22:
            fe_k = fe_22[mid_i][key]
            dG_i = fe_k.solve_dG_for_H0(gsn, 67.4)
            if dG_i is None or dG_i <= -0.99 or dG_i > 10.0:
                continue
            v, _ = fe_k.eval_fast(dG_i, gsn, use_is)
            if v < best:
                best = v
        return best

    def _min_22_trgb(gsn: float, fixed_zp: bool = False) -> float:
        best = 1e12
        suffix = "_fix" if fixed_zp else ""
        for lo_i, hi_i, mid_i, _ in intervals_22:
            dG_i = fe_22[mid_i]["SH0ES"].solve_dG_for_H0(gsn, 67.4)
            if dG_i is None or dG_i <= -0.99 or dG_i > 0.435:
                continue
            v = min(fe_22[mid_i][tn + suffix].eval_fast(dG_i, gsn, True)[0] for tn in ["L24", "F19", "F25", "A22"])
            if v < best:
                best = v
        return best

    def _max_22_sh(gsn: float) -> float:
        return max(
            fe_22[mid_i]["SH0ES"].eval_fast(fe_22[mid_i]["SH0ES"].solve_dG_for_H0(gsn, 67.4), gsn, True)[0]
            for _, _, mid_i, _ in intervals_22
        )

    def _max_22_trgb(gsn: float) -> float:
        return max(
            min(fe_22[mid_i][tn].eval_fast(fe_22[mid_i]["SH0ES"].solve_dG_for_H0(gsn, 67.4), gsn, True)[0]
                for tn in ["L24", "F19", "F25", "A22"])
            for _, _, mid_i, _ in intervals_22
        )

    def _min_22_trgb_ownH0(gsn: float) -> float:
        best = 1e12
        for lo_i, hi_i, mid_i, _ in intervals_22:
            for tn in ["L24", "F19", "F25", "A22"]:
                fe_t = fe_22[mid_i][tn]
                f_lo = fe_t.eval_fast(-0.35, gsn, False)[1] - 67.4
                f_hi = fe_t.eval_fast(+0.35, gsn, False)[1] - 67.4
                if not (math.isfinite(f_lo) and math.isfinite(f_hi)) or f_lo * f_hi > 0.0:
                    continue
                dG_own = float(brentq(lambda x: fe_t.eval_fast(x, gsn, False)[1] - 67.4, -0.35, 0.35, xtol=1e-6))
                v, _ = fe_t.eval_fast(dG_own, gsn, True)
                if v < best:
                    best = v
        return best

    all22_bounds = {}
    for thresh in [9.0, 6.0, 4.0, 0.0]:
        key_t = f"dchi2_ge_{int(thresh)}"
        lo_sh = float(brentq(lambda g: _min_22_sh(g, "SH0ES", True) - thresh, -50.0, -0.5, xtol=1e-7))
        hi_sh = float(brentq(lambda g: _min_22_sh(g, "SH0ES", True) - thresh, 0.5, 4.5, xtol=1e-7))
        lo_f4 = float(brentq(lambda g: _min_22_trgb(g, False) - thresh, -50.0, -0.5, xtol=1e-7))
        hi_f4 = float(brentq(lambda g: _min_22_trgb(g, False) - thresh, 0.5, 4.5, xtol=1e-7))
        lo_x4 = float(brentq(lambda g: _min_22_trgb(g, True) - thresh, -50.0, -0.5, xtol=1e-7))
        hi_x4 = float(brentq(lambda g: _min_22_trgb(g, True) - thresh, 0.5, 4.5, xtol=1e-7))
        all22_bounds[key_t] = {
            "SH0ES_Ising": [lo_sh, hi_sh],
            "SH0ES_Ising_n_Mch": [-2.0 * hi_sh / 3.0, -2.0 * lo_sh / 3.0],
            "min4_TRGB_freeZP": [lo_f4, hi_f4],
            "min4_TRGB_fixedZP": [lo_x4, hi_x4],
            "min4_TRGB_freeZP_ownH0_upper": float(brentq(lambda g: _min_22_trgb_ownH0(g) - thresh, 0.5, 4.5, xtol=1e-5)),
            "SH0ES_mean_upper": float(brentq(lambda g: _min_22_sh(g, "SH0ES", False) - thresh, 0.5, 4.5, xtol=1e-7)),
            "SH0ES_2nd_upper": float(brentq(lambda g: _min_22_sh(g, "SH0ES_2nd", False) - thresh, 0.5, 4.5, xtol=1e-7)),
            "SH0ES_3rd_upper": float(brentq(lambda g: _min_22_sh(g, "SH0ES_3rd", False) - thresh, 0.5, 4.5, xtol=1e-7)),
            "SH0ES_fixed4p0_upper": float(brentq(lambda g: _min_22_sh(g, "SH0ES_fix4", False) - thresh, 0.5, 4.5, xtol=1e-7)),
        }

    # Convergence check for brentq xtol=1e-4 vs 1e-7 on the dchi2 >= 9.0 SH0ES upper root
    hi_sh_9_1e4 = float(brentq(lambda g: _min_22_sh(g, "SH0ES", True) - 9.0, 0.5, 4.5, xtol=1e-4))
    brentq_err = abs(hi_sh_9_1e4 - all22_bounds["dchi2_ge_9"]["SH0ES_Ising"][1])

    no_interval_reaches = {}
    for thresh in [9.0, 6.0, 4.0]:
        lo_sh = float(brentq(lambda g: _max_22_sh(g) - thresh, 1.5, 4.5, xtol=1e-7))
        hi_sh = float(brentq(lambda g: _max_22_sh(g) - thresh, 4.5, 20.0, xtol=1e-7))
        lo_m4 = float(brentq(lambda g: _max_22_trgb(g) - thresh, 1.5, 4.5, xtol=1e-7))
        hi_m4 = float(brentq(lambda g: _max_22_trgb(g) - thresh, 4.5, 20.0, xtol=1e-7))
        no_interval_reaches[f"all_22_lt_{int(thresh)}"] = {
            "SH0ES_Ising_gamma_gt": lo_sh,
            "SH0ES_Ising_gamma_window": [lo_sh, hi_sh],
            "min4_TRGB_freeZP_gamma_gt": lo_m4,
            "min4_TRGB_freeZP_gamma_window": [lo_m4, hi_m4],
        }

    # Exact gamma_SN crossings for inner thresholds 22.4 and 23.2 Mpc (SH0ES alone)
    inner_22p4_23p2_crossings = {}
    for dT_in in [22.4, 23.2]:
        fe_in = fe_grid[dT_in]["SH0ES"]
        inner_22p4_23p2_crossings[f"dT_{dT_in:.1f}"] = {
            f"dchi2_eq_{int(th)}": float(brentq(
                lambda g: fe_in.eval_fast(fe_in.solve_dG_for_H0(g, 67.4), g, True)[0] - th,
                -1.0, 1.5, xtol=1e-6
            )) for th in [9.0, 4.0, 0.0]
        }

    per_dT_gamma_bounds = []
    analytic_cancellation = []
    for dT in dT_24_50:
        fe_s = fe_grid[dT]["SH0ES"]
        w_out_eff = 1.0 - fe_s.wS / 2.5
        g_ceph_eff = fe_s.wC / (2.5 * w_out_eff)
        g_quad_cancel = -fe_s.CS / fe_s.SS
        analytic_cancellation.append({
            "d_T_Mpc": dT,
            "w_out_eff": float(w_out_eff),
            "gamma_Ceph_eff": float(g_ceph_eff),
            "gamma_quad_cancel": float(g_quad_cancel),
        })
        row_b = {"d_T_Mpc": dT}
        for thresh in [9.0, 6.0, 4.0]:
            gs_hi = float(brentq(lambda g: fe_s.eval_fast(fe_s.solve_dG_for_H0(g, 67.4), g, True)[0] - thresh, 0.5, 4.5, xtol=1e-6))
            gn_hi = float(brentq(
                lambda g: min(fe_grid[dT][tn].eval_fast(fe_s.solve_dG_for_H0(g, 67.4), g, True)[0] for tn in ["L24", "F19", "F25", "A22"]) - thresh,
                0.5, 4.5, xtol=1e-6
            ))
            row_b[f"ge_{int(thresh)}_SH0ES"] = gs_hi
            row_b[f"ge_{int(thresh)}_min4"] = gn_hi
        per_dT_gamma_bounds.append(row_b)

    # Asymptotic pure-SN-step limit |gamma_SN| -> infinity across 22 intervals,
    # plus fine connectedness check on [-10, +10] and extreme-pole diagnostics (gamma=0 at 50 Mpc, gamma=-1.5 near 33.1 Mpc)
    asymp_neg = min(fe_22[mid_i]["SH0ES"].eval_fast(fe_22[mid_i]["SH0ES"].solve_dG_for_H0(-1000.0, 67.4), -1000.0, True)[0]
                    for _, _, mid_i, _ in intervals_22)
    asymp_pos = min(fe_22[mid_i]["SH0ES"].eval_fast(fe_22[mid_i]["SH0ES"].solve_dG_for_H0(+1000.0, 67.4), +1000.0, True)[0]
                    for _, _, mid_i, _ in intervals_22)
    gs_conn = np.round(np.arange(-10.0, 10.05, 0.05), 3)
    mins_conn = np.array([_min_22_sh(float(g), "SH0ES", True) for g in gs_conn])
    conn_runs = {}
    for thresh in [9.0, 6.0, 4.0, 0.0]:
        msk = mins_conn >= thresh
        ch = np.diff(msk.astype(int))
        st = list(np.where(ch == 1)[0] + 1)
        en = list(np.where(ch == -1)[0])
        if msk[0]: st = [0] + st
        if msk[-1]: en = en + [len(msk) - 1]
        conn_runs[f"dchi2_ge_{int(thresh)}"] = [[float(gs_conn[a]), float(gs_conn[b])] for a, b in zip(st, en)]
        assert len(st) == 1, f"Non-connected region at thresh {thresh}: {conn_runs}"
    dG_g0_50 = fe_grid[50.0]["SH0ES"].solve_dG_for_H0(0.0, 67.4)
    dc_g0_50 = fe_grid[50.0]["SH0ES"].eval_fast(dG_g0_50, 0.0, True)[0]
    pole_mid = [mid_i for lo_i, hi_i, mid_i, _ in intervals_22 if 32.8 < mid_i < 33.4][0]
    dG_gm15_pole = fe_22[pole_mid]["SH0ES"].solve_dG_for_H0(-1.5, 67.4)
    dc_gm15_pole = fe_22[pole_mid]["SH0ES"].eval_fast(dG_gm15_pole, -1.5, True)[0]

    gamma_sn_exclusion_boundaries = {
        "all_22_intervals_23p6_51p1": all22_bounds,
        "no_interval_reaches": no_interval_reaches,
        "inner_22p4_23p2_crossings": inner_22p4_23p2_crossings,
        "per_dT_upper_bounds_24_50": per_dT_gamma_bounds,
        "analytic_cancellation_24_50": analytic_cancellation,
        "asymptotic_pure_SN_step_min_SH0ES": {"gamma_neg1000": float(asymp_neg), "gamma_pos1000": float(asymp_pos)},
        "connectedness_check_neg10_pos10_step0p05": conn_runs,
        "extreme_pole_diagnostics": {
            "gamma0_dT50": {"dG": float(dG_g0_50), "dchi2_SH0ES": float(dc_g0_50)},
            "gamma_neg1p5_32p8_33p4": {"dG": float(dG_gm15_pole), "dchi2_SH0ES": float(dc_gm15_pole)},
        },
    }

    # Planck-prior-profiled (67.4 +/- 0.5) scan across gamma_SN for d_T in [24, 50] Mpc
    gamma_sn_planck_profiled = []
    for gsn in [1.46, 1.80, 2.00, 2.50, 2.52, 3.00, 3.54, 4.61]:
        per_dT_p = []
        for dT in dT_24_50:
            res_p = {}
            for nm, mod in [("SH0ES", shoes), ("L24", joint_freezp["L24"]), ("F19", joint_freezp["F19"]),
                            ("F25", joint_freezp["F25"]), ("A22", joint_freezp["A22"])]:
                fe_m = fe_grid[dT][nm]
                var_tot = mod.Sig[mod.iH, mod.iH] + sig_P**2
                def _obj_gp(dg):
                    dc, h0 = fe_m.eval_fast(dg, gsn, True)
                    if not math.isfinite(dc) or h0 <= 0.0:
                        return 1e9
                    return dc + (5.0 * math.log10(h0) - y_P)**2 / var_tot
                opt = minimize_scalar(_obj_gp, bounds=(-0.15, 0.30), method="bounded")
                res_p[nm] = float(opt.fun)
            min4_p = min(res_p[tn] for tn in ["L24", "F19", "F25", "A22"])
            per_dT_p.append({
                "d_T_Mpc": dT,
                "SH0ES": res_p["SH0ES"],
                "L24": res_p["L24"], "F19": res_p["F19"], "F25": res_p["F25"], "A22": res_p["A22"],
                "min4": float(min4_p),
            })
        gamma_sn_planck_profiled.append({
            "gamma_SN": float(gsn),
            "per_dT": per_dT_p,
            "SH0ES_min_24_50": float(min(r["SH0ES"] for r in per_dT_p)),
            "SH0ES_max_24_50": float(max(r["SH0ES"] for r in per_dT_p)),
            "min4_min_24_50": float(min(r["min4"] for r in per_dT_p)),
            "min4_max_24_50": float(max(r["min4"] for r in per_dT_p)),
        })

    # Exact Planck-prior-profiled (67.4 +/- 0.5) gamma_SN exclusion bounds across all 22 intervals
    _var_tot_map = {"SH0ES": shoes.Sig[shoes.iH, shoes.iH] + sig_P**2}
    for _tn in ["L24", "F19", "F25", "A22"]:
        _var_tot_map[_tn] = joint_freezp[_tn].Sig[joint_freezp[_tn].iH, joint_freezp[_tn].iH] + sig_P**2

    def _planck_prof_int(mid_i: float, nm: str, gsn: float) -> float:
        fe_m = fe_22[mid_i][nm]
        vt = _var_tot_map[nm]
        def _obj(dg):
            dc, h0 = fe_m.eval_fast(dg, gsn, True)
            if not math.isfinite(dc) or h0 <= 0.0:
                return 1e9
            return dc + (5.0 * math.log10(h0) - y_P)**2 / vt
        return float(minimize_scalar(_obj, bounds=(-0.15, 0.35), method="bounded").fun)

    def _min22_pl_sh(gsn: float) -> float:
        return min(_planck_prof_int(mid_i, "SH0ES", gsn) for _, _, mid_i, _ in intervals_22)

    def _min22_pl_m4(gsn: float) -> float:
        return min(min(_planck_prof_int(mid_i, tn, gsn) for tn in ["L24", "F19", "F25", "A22"])
                   for _, _, mid_i, _ in intervals_22)

    def _max22_pl_sh(gsn: float) -> float:
        return max(_planck_prof_int(mid_i, "SH0ES", gsn) for _, _, mid_i, _ in intervals_22)

    def _max22_pl_m4(gsn: float) -> float:
        return max(min(_planck_prof_int(mid_i, tn, gsn) for tn in ["L24", "F19", "F25", "A22"])
                   for _, _, mid_i, _ in intervals_22)

    planck_prof_all22 = {}
    for thresh in [9.0, 6.0, 4.0, 0.0]:
        planck_prof_all22[f"dchi2_ge_{int(thresh)}"] = {
            "SH0ES_Ising": [
                float(brentq(lambda g: _min22_pl_sh(g) - thresh, -6.0, 0.0, xtol=1e-4)),
                float(brentq(lambda g: _min22_pl_sh(g) - thresh, -0.5, 4.0, xtol=1e-4)),
            ],
            "min4_TRGB_freeZP": [
                float(brentq(lambda g: _min22_pl_m4(g) - thresh, -6.0, 0.0, xtol=1e-4)),
                float(brentq(lambda g: _min22_pl_m4(g) - thresh, -0.5, 4.0, xtol=1e-4)),
            ],
        }
    planck_prof_no_int = {}
    for thresh in [9.0, 6.0, 4.0]:
        planck_prof_no_int[f"all_22_lt_{int(thresh)}"] = {
            "SH0ES_Ising_gamma_window": [
                float(brentq(lambda g: _max22_pl_sh(g) - thresh, 1.5, 4.5, xtol=1e-4)),
                float(brentq(lambda g: _max22_pl_sh(g) - thresh, 4.5, 18.0, xtol=1e-4)),
            ],
            "min4_TRGB_freeZP_gamma_window": [
                float(brentq(lambda g: _max22_pl_m4(g) - thresh, 1.5, 4.5, xtol=1e-4)),
                float(brentq(lambda g: _max22_pl_m4(g) - thresh, 4.5, 18.0, xtol=1e-4)),
            ],
        }
    gamma_sn_planck_profiled_boundaries = {
        "all_22_intervals_23p6_51p1": planck_prof_all22,
        "no_interval_reaches": planck_prof_no_int,
    }

    # High-gamma_SN robustness checks (Ising MC, smooth finite width, bistable max-FP, jackknife)
    # and Class I.c DEF white-dwarf self-screening confrontation across gamma_SN
    ising_mc_high_gamma = []
    for dT_mc in [24.0, 35.0, 40.0, 44.0]:
        fe_mc = fe_grid[dT_mc]["SH0ES"]
        for gsn_mc in [2.50, 3.00]:
            dG_mc = fe_mc.solve_dG_for_H0(gsn_mc, 67.4)
            mc_r = shoes.mc_ising_check(dG_mc, dT_mc, gsn_mc, n_mc=20000, seed=42)
            ising_mc_high_gamma.append({
                "d_T_Mpc": dT_mc,
                "gamma_SN": gsn_mc,
                "dG_for_H0_67p4": float(dG_mc),
                **mc_r,
            })

    def _eval_smooth_at_67p4(dT_sm: float, w_sm: float, gsn_sm: float) -> float:
        h0_0_sm = eval_smooth_step(shoes, 0.0, dT_sm, w_sm, gsn_sm)["H0"]
        dG_r = 10.0**0.01 - 1.0
        h0_1_sm = eval_smooth_step(shoes, dG_r, dT_sm, w_sm, gsn_sm)["H0"]
        sl_sm = (5.0 * math.log10(h0_1_sm) - 5.0 * math.log10(h0_0_sm)) / 0.01
        dG_p = 10.0**((5.0 * math.log10(67.4) - 5.0 * math.log10(h0_0_sm)) / sl_sm) - 1.0
        return float(eval_smooth_step(shoes, dG_p, dT_sm, w_sm, gsn_sm)["dchi2"])

    smooth_width_vs_gamma = []
    for w_sm in [1.5, 4.6]:
        grid_sm = []
        for gsn_sm in [1.46, 1.80, 2.00, 2.50, 3.00]:
            by_dT_sm = {str(dT_sm): _eval_smooth_at_67p4(dT_sm, w_sm, gsn_sm)
                        for dT_sm in [24.0, 25.0, 28.0, 35.0, 40.0, 44.0, 50.0]}
            grid_sm.append({
                "gamma_SN": gsn_sm,
                "dchi2_SH0ES_by_dT": by_dT_sm,
                "min_25_50": float(min(by_dT_sm[str(x)] for x in [25.0, 28.0, 35.0, 40.0, 44.0, 50.0])),
            })
        u4 = float(brentq(lambda g: min(_eval_smooth_at_67p4(x, w_sm, g) for x in [25.0, 28.0, 35.0, 40.0, 44.0, 50.0]) - 4.0,
                          0.0, 3.0, xtol=1e-4))
        u6 = float(brentq(lambda g: min(_eval_smooth_at_67p4(x, w_sm, g) for x in [25.0, 28.0, 35.0, 40.0, 44.0, 50.0]) - 6.0,
                          0.0, 3.0, xtol=1e-4))
        smooth_width_vs_gamma.append({
            "w_Mpc": w_sm,
            "upper_gamma_min_25_50_ge_4": u4,
            "upper_gamma_min_25_50_ge_6": u6,
            "scan": grid_sm,
        })

    bistable_vs_gamma = []
    for gsn_b in [1.46, 1.80, 2.00, 2.50, 2.52, 3.00]:
        by_dT_b = []
        for dT_b in [24.0, 25.0, 26.0, 28.0, 35.0, 40.0, 44.0, 50.0]:
            mask_b = np.ones(37, dtype=bool)
            dG_b = 0.05
            for _ in range(15):
                D_r, _ = shoes.build_shift(10.0**0.01 - 1.0, dT_b, gsn_b, "mean", out_host_override=mask_b)
                q1_b, _ = shoes._gls(shoes.y - D_r)
                sl_b = (q1_b[shoes.iH] - shoes.q0[shoes.iH]) / 0.01
                dG_b = 10.0**((5.0 * math.log10(67.4) - shoes.q0[shoes.iH]) / sl_b) - 1.0
                D_s, _ = shoes.build_shift(dG_b, dT_b, gsn_b, "mean", out_host_override=mask_b)
                q_s, _ = shoes._gls(shoes.y - D_s)
                d_tr = np.array([10.0**((q_s[i] - 25.0) / 5.0) for i in range(37)])
                new_m = d_tr > dT_b
                if np.array_equal(new_m, mask_b):
                    break
                mask_b = new_m
            ev_b = shoes.evaluate(dG_b, dT_b, gsn_b, "mean", True, out_host_override=mask_b)
            by_dT_b.append({
                "d_T_Mpc": dT_b,
                "n_out_base": int(np.sum(shoes.host_d_Mpc > dT_b)),
                "n_out_maxFP": int(np.sum(mask_b)),
                "dG_for_H0_67p4": float(dG_b),
                "dchi2_SH0ES_maxFP": float(ev_b["dchi2"]),
            })
        bistable_vs_gamma.append({"gamma_SN": gsn_b, "by_dT": by_dT_b})

    # Fast 37-host jackknife vs gamma_SN (reusing augmented GLS matrices across thresholds & gamma_SN)
    _jk_pre = []
    for k_drop in range(37):
        _col = np.zeros((len(_y_base), 1))
        _col[3130:3207, 0] = (shoes.cal_sn_host_idx == k_drop).astype(float)
        _La = np.hstack([_L_base, _col])
        _Cinv_La = np.hstack([_Cinv_Lb, shoes.Cinv_base @ _col])
        _Siga = np.linalg.inv(_La.T @ _Cinv_La)
        _Wa = _Siga @ _Cinv_La.T
        _qa0 = _Wa @ _y_base
        _r0 = _y_base - _La @ _qa0
        _c0 = float(_r0 @ (shoes.Cinv_base @ _r0))
        _jk_pre.append((_La, _Wa, _qa0, _c0))

    jackknife_vs_gamma = []
    for gsn_j in [1.80, 2.00, 2.50]:
        per_dT_j = []
        for dT_j in [24.0, 28.0, 35.0, 40.0, 44.0, 50.0]:
            D_ref_j, _ = shoes.build_shift(10.0**0.01 - 1.0, dT_j, gsn_j, "mean")
            u_j = D_ref_j / 0.01
            vals_j = []
            for k_drop, (_La, _Wa, _qa0, _c0) in enumerate(_jk_pre):
                du_q = _Wa @ u_j
                lf_j = (5.0 * math.log10(67.4) - _qa0[shoes.iH]) / (-du_q[shoes.iH])
                ra_j = (_y_base - lf_j * u_j) - _La @ (_qa0 - lf_j * du_q)
                dc_j = float(ra_j @ (shoes.Cinv_base @ ra_j)) - _c0
                vals_j.append((dc_j, shoes.host_names[k_drop]))
            vals_j.sort()
            per_dT_j.append({
                "d_T_Mpc": dT_j,
                "min_dchi2": float(vals_j[0][0]),
                "min_dropped_host": vals_j[0][1],
                "second_min_dchi2": float(vals_j[1][0]),
                "second_dropped_host": vals_j[1][1],
                "median_dchi2": float(vals_j[18][0]),
            })
        jackknife_vs_gamma.append({"gamma_SN": gsn_j, "per_dT": per_dT_j})

    # Class I.c DEF white-dwarf self-screening vs high gamma_SN (exact nonlinear log10(1 + r_WD * dG))
    _def_ratios_default = {
        ("WD_3000km", 100): 0.4857977678500658,
        ("WD_3000km", 300): 0.1908155650656329,
        ("WD_3000km", 1000): 0.037600018803207735,
        ("WD_5000km", 1000): 0.07979041880263882,
    }
    _mr_path = Path(__file__).resolve().parent / "model_results.json"
    if _mr_path.exists():
        _mr_data = json.loads(_mr_path.read_text())
        for _rec in _mr_data.get("part2_hidden_def", {}).get("coupled_nonlinear_def_wd", []):
            _key = (_rec["wd_model"], int(_rec["beta_2"]))
            if _key in _def_ratios_default:
                _def_ratios_default[_key] = float(_rec["suppression_dG_WD_over_dG_ext"])
    _h0_base = float(10.0**(shoes.q0[shoes.iH] / 5.0))

    def _def_eval_fe(fe_d: FastHostMaskEvaluator, r_wd: float, g_micro: float) -> tuple[float, float, float]:
        def _h0_err(dg: float) -> float:
            if abs(dg) < 1e-12:
                return _h0_base - 67.4
            ge = g_micro * math.log10(1.0 + r_wd * dg) / math.log10(1.0 + dg)
            return fe_d.eval_fast(dg, ge, False)[1] - 67.4
        hi_dg = 0.5
        while _h0_err(hi_dg) > 0.0 and hi_dg < 100.0:
            hi_dg *= 2.0
        dg_sol = float(brentq(_h0_err, 0.0, hi_dg, xtol=1e-9))
        ge_sol = g_micro * math.log10(1.0 + r_wd * dg_sol) / math.log10(1.0 + dg_sol)
        dc_sol, _ = fe_d.eval_fast(dg_sol, ge_sol, True)
        return float(dc_sol), dg_sol, float(ge_sol)

    def_wd_vs_gamma = []
    for (wd_lbl, b2_val), r_wd in sorted(_def_ratios_default.items()):
        def _min22_def(gm: float) -> float:
            return min(_def_eval_fe(fe_22[mid_i]["SH0ES"], r_wd, gm)[0] for _, _, mid_i, _ in intervals_22)
        g_max_9 = float(brentq(lambda g: _min22_def(g) - 9.0, 1.0, 60.0, xtol=1e-4))
        g_max_4 = float(brentq(lambda g: _min22_def(g) - 4.0, 1.0, 80.0, xtol=1e-4))
        bench_d = []
        for gm in [1.46, 2.52, 3.00, 3.54]:
            all22_d = [_def_eval_fe(fe_22[mid_i]["SH0ES"], r_wd, gm) for _, _, mid_i, _ in intervals_22]
            m22_dc, m22_dg, m22_ge = min(all22_d, key=lambda t: t[0])
            dc_224, _, _ = _def_eval_fe(fe_grid[22.4]["SH0ES"], r_wd, gm)
            dc_232, _, _ = _def_eval_fe(fe_grid[23.2]["SH0ES"], r_wd, gm)
            bench_d.append({
                "gamma_SN_micro": gm,
                "min22_dchi2_SH0ES": m22_dc,
                "min22_dG": m22_dg,
                "min22_gamma_SN_eff": m22_ge,
                "dT_22p4_dchi2_SH0ES": dc_224,
                "dT_23p2_dchi2_SH0ES": dc_232,
            })
        def_wd_vs_gamma.append({
            "wd_model": wd_lbl,
            "beta_2": b2_val,
            "suppression_r_WD": r_wd,
            "max_gamma_SN_micro_all22_ge_9": g_max_9,
            "max_gamma_SN_micro_all22_ge_4": g_max_4,
            "benchmarks": bench_d,
        })

    gamma_sn_robustness_and_def_checks = {
        "ising_mc_high_gamma": ising_mc_high_gamma,
        "smooth_width_vs_gamma_sn": smooth_width_vs_gamma,
        "bistable_maxFP_vs_gamma_sn": bistable_vs_gamma,
        "jackknife_vs_gamma_sn": jackknife_vs_gamma,
        "def_self_screened_wd_vs_gamma_sn": def_wd_vs_gamma,
    }

    # Profile over BOTH delta_G (at H0_true = 67.4) and gamma_SN (free, and with Ruchika prior 2.52 +/- 1.02)
    gamma_sn_profiled_both = []
    for dT in [22.4] + dT_24_50:
        fe_s = fe_grid[dT]["SH0ES"]
        def _sh_of_g(g):
            dG_g = fe_s.solve_dG_for_H0(g, 67.4)
            if dG_g is None or dG_g <= -0.9 or dG_g > 0.43:
                return 1e9
            return fe_s.eval_fast(dG_g, g, True)[0]
        opt_u = minimize_scalar(_sh_of_g, bounds=(0.5, 8.0), method="bounded")
        opt_r = minimize_scalar(lambda g: _sh_of_g(g) + ((g - 2.52) / 1.02)**2, bounds=(0.5, 8.0), method="bounded")
        gu = float(opt_u.x)
        dgu = fe_s.solve_dG_for_H0(gu, 67.4)
        gr = float(opt_r.x)
        dgr = fe_s.solve_dG_for_H0(gr, 67.4)
        gamma_sn_profiled_both.append({
            "d_T_Mpc": dT,
            "free_best_gamma_SN": gu,
            "free_dG": dgu,
            "free_dchi2_SH0ES": float(opt_u.fun),
            "free_nets": {tn: float(fe_grid[dT][tn].eval_fast(dgu, gu, True)[0]) for tn in ["L24", "F19", "F25", "A22"]},
            "ruchika_prior_gamma_SN": gr,
            "ruchika_prior_dG": dgr,
            "ruchika_prior_dchi2_tot": float(opt_r.fun),
        })

    # EGSM fixed delta_G = +0.04 across gamma_SN, and non-ladder observables at higher gamma_SN
    egsm_gamma_sn = []
    for gsn in [1.46, 2.071, 2.50, 2.52, 3.00, 3.54, 4.61]:
        dc_s, h0_s = fe_grid[22.4]["SH0ES"].eval_fast(0.04, gsn, True)
        nets_e = {tn: float(fe_grid[22.4][tn].eval_fast(0.04, gsn, True)[0]) for tn in ["L24", "F19", "F25", "A22"]}
        egsm_gamma_sn.append({
            "gamma_SN": float(gsn),
            "H0_true": float(h0_s),
            "dchi2_SH0ES": float(dc_s),
            **{f"net_{tn}": nets_e[tn] for tn in ["L24", "F19", "F25", "A22"]},
        })

    non_ladder_at_higher_gamma = []
    for dT in [24.0, 35.0, 40.0, 44.0, 50.0]:
        fe_s = fe_grid[dT]["SH0ES"]
        for gsn in [1.46, 2.52, 3.00, 4.61]:
            dG_p = fe_s.solve_dG_for_H0(gsn, 67.4)
            dF4 = 238.0 * ((1.0 + dG_p)**(-6.0) - 1.0)
            dF56 = 238.0 * ((1.0 + dG_p)**(-7.6) - 1.0)
            dP_pct = ((1.0 + dG_p)**2 - 1.0) * 100.0
            z_gcos = ((1.0 + dG_p) - 1.011) / 0.018
            mira_fac = 10.0**(-0.5 * gsn * math.log10(1.0 + dG_p))
            H0_mira = 73.06 * mira_fac
            z_mira = (H0_mira - 67.4) / math.hypot(2.67 * mira_fac, 0.5)
            g_sbf_need = -2.0 * math.log10(67.4 / 73.8) / math.log10(1.0 + dG_p)
            non_ladder_at_higher_gamma.append({
                "d_T_Mpc": dT,
                "gamma_SN": float(gsn),
                "dG_for_H0_67p4": float(dG_p),
                "solar_dF_gamma4_Wm2": float(dF4),
                "solar_dF_gamma5p6_Wm2": float(dF56),
                "kepler_dP_pct": float(dP_pct),
                "G_cosmo_sigma": float(z_gcos),
                "H0_Mira_true": float(H0_mira),
                "Mira_sigma_vs_Planck": float(z_mira),
                "gamma_SBF_needed_for_Planck": float(g_sbf_need),
            })

    # Direct cho_solve cross-check of FastHostMaskEvaluator across negative, intermediate, and high gamma_SN
    # (completely independent of Cinv_base) plus SH0ES nuisance-parameter shift audit across gamma_SN
    _Cinv_L_cho = cho_solve((cf_base, True), L)
    _F_cho = L.T @ _Cinv_L_cho
    _q0_cho = np.linalg.solve(_F_cho, L.T @ cho_solve((cf_base, True), y))
    _r0_cho = y - L @ _q0_cho
    _chi2_0_cho = float(_r0_cho @ cho_solve((cf_base, True), _r0_cho))
    _max_cho_err_chi2 = 0.0
    _max_cho_err_h0 = 0.0
    for _dT_c in [22.4, 24.0, 40.0, 50.0]:
        _fe_c = fe_grid[_dT_c]["SH0ES"]
        for _g_c in [-1.50, 1.46, 2.50, 3.00, 4.61]:
            _dG_c = _fe_c.solve_dG_for_H0(_g_c, 67.4)
            _dc_fe, _h0_fe = _fe_c.eval_fast(_dG_c, _g_c, False)
            _Dv_c, _ = shoes.build_shift(_dG_c, _dT_c, _g_c, "mean")
            _yt_c = y - _Dv_c
            _q_c = np.linalg.solve(_F_cho, L.T @ cho_solve((cf_base, True), _yt_c))
            _r_c = _yt_c - L @ _q_c
            _dc_c = float(_r_c @ cho_solve((cf_base, True), _r_c)) - _chi2_0_cho
            _h0_c = float(10.0**(_q_c[shoes.iH] / 5.0))
            _max_cho_err_chi2 = max(_max_cho_err_chi2, abs(_dc_fe - _dc_c))
            _max_cho_err_h0 = max(_max_cho_err_h0, abs(_h0_fe - _h0_c))
    assert _max_cho_err_chi2 < 1e-8 and _max_cho_err_h0 < 1e-8, (
        f"Direct cho_solve mismatch: dchi2={_max_cho_err_chi2:.2e}, H0={_max_cho_err_h0:.2e}"
    )

    _nuis_names = ["MHW1", "bW", "ZW", "Delta_zp", "MB"]
    _nuis_sig0 = {nm: math.sqrt(shoes.Sig[q_names.index(nm), q_names.index(nm)]) for nm in _nuis_names}
    nuisance_shifts_vs_gamma = []
    for _dT_n in [24.0, 35.0, 40.0, 50.0]:
        _fe_n = fe_grid[_dT_n]["SH0ES"]
        for _g_n in [1.46, 2.50, 3.00, 4.61]:
            _dG_n = _fe_n.solve_dG_for_H0(_g_n, 67.4)
            _Dv_n, _ = shoes.build_shift(_dG_n, _dT_n, _g_n, "mean")
            _q_n, _ = shoes._gls(y - _Dv_n)
            _sh_n = {nm: float((_q_n[q_names.index(nm)] - shoes.q0[q_names.index(nm)]) / _nuis_sig0[nm])
                     for nm in _nuis_names}
            nuisance_shifts_vs_gamma.append({
                "d_T_Mpc": _dT_n,
                "gamma_SN": _g_n,
                "dG_for_H0_67p4": float(_dG_n),
                "shifts_sigma": _sh_n,
            })
    gamma_sn_robustness_and_def_checks["nuisance_shifts_vs_gamma_sn"] = {
        "max_abs_ceph_nuis_sigma_gamma_ge_2p5": float(max(
            abs(r["shifts_sigma"][nm])
            for r in nuisance_shifts_vs_gamma if r["gamma_SN"] >= 2.5
            for nm in ["MHW1", "bW", "ZW", "Delta_zp"]
        )),
        "rows": nuisance_shifts_vs_gamma,
    }

    # TRGB G-scaling sensitivity (zero TRGB shift vs Sakstein+19 eq. 7) & L24+sigma_sys at higher gamma_SN
    trgb_sens_high_gamma = []
    for _dT_t in [22.4, 24.0, 25.0, 28.0]:
        _fe_t = fe_grid[_dT_t]["SH0ES"]
        for _g_t in [1.46, 2.50, 3.00, 4.61]:
            _dG_t = _fe_t.solve_dG_for_H0(_g_t, 67.4)
            _row_t = {"d_T_Mpc": _dT_t, "gamma_SN": _g_t, "dG_for_H0_67p4": float(_dG_t)}
            for _lbl_t, _m_t in [("L24", joint_freezp["L24"]), ("L24_sys", jf_l24_sys), ("F19", joint_freezp["F19"])]:
                _ev_full = float(_m_t.evaluate(_dG_t, _dT_t, _g_t, "mean", True)["dchi2"])
                _D_t, _Dv_t = _m_t.build_shift(_dG_t, _dT_t, _g_t, "mean")
                _D_t[_m_t.ny_base:] = 0.0
                _q_t, _cd_t = _m_t._gls(_m_t.y - _D_t)
                _m_t._ensure_P_diag()
                _rv_t = (_m_t.y - _D_t) - _m_t.L @ _q_t
                _hv_t = _Dv_t * _m_t._Cinv_mv(_rv_t)
                _dt_t = 0.5 * (_Dv_t**2) * _m_t.P_diag
                _mk_t = np.abs(_Dv_t) > 0
                _ic_t = float(-2.0 * np.sum(np.log(np.cosh(_hv_t[_mk_t])) - _dt_t[_mk_t]))
                _row_t[f"{_lbl_t}_full"] = _ev_full
                _row_t[f"{_lbl_t}_noTRGBshift"] = float(_cd_t + _ic_t - _m_t.chi2_0)
            trgb_sens_high_gamma.append(_row_t)
    gamma_sn_robustness_and_def_checks["trgb_gscaling_and_l24sys_high_gamma"] = trgb_sens_high_gamma

    # Individual per-catalog all-22-interval upper gamma_SN bounds & alternative H0_true targets
    per_cat_all22 = {}
    for _nm_c in ["SH0ES", "L24", "F19", "F25", "A22"]:
        def _min22_c(g, nm=_nm_c):
            best = 1e12
            for _, _, mid_i, _ in intervals_22:
                dG_i = fe_22[mid_i]["SH0ES"].solve_dG_for_H0(g, 67.4)
                if dG_i is None or dG_i <= -0.99 or dG_i > 0.435:
                    continue
                v = fe_22[mid_i][nm].eval_fast(dG_i, g, True)[0]
                if v < best:
                    best = v
            return best
        per_cat_all22[_nm_c] = {
            f"dchi2_ge_{int(th)}": float(brentq(lambda g: _min22_c(g) - th, 0.5, 4.0, xtol=1e-6))
            for th in [9.0, 6.0, 4.0, 0.0]
        }
    alt_h0_bounds = []
    for _h0_t in [66.9, 67.4, 67.9, 68.5]:
        def _min22_h(g, h0t=_h0_t):
            best = 1e12
            for _, _, mid_i, _ in intervals_22:
                dG_i = fe_22[mid_i]["SH0ES"].solve_dG_for_H0(g, h0t)
                if dG_i is None or dG_i <= -0.99 or dG_i > 10.0:
                    continue
                v = fe_22[mid_i]["SH0ES"].eval_fast(dG_i, g, True)[0]
                if v < best:
                    best = v
            return best
        alt_h0_bounds.append({
            "H0_target": _h0_t,
            "dchi2_ge_9": [
                float(brentq(lambda g: _min22_h(g) - 9.0, -5.0, 0.0, xtol=1e-5)),
                float(brentq(lambda g: _min22_h(g) - 9.0, 0.0, 4.0, xtol=1e-5)),
            ],
            "dchi2_ge_4": [
                float(brentq(lambda g: _min22_h(g) - 4.0, -5.0, 0.0, xtol=1e-5)),
                float(brentq(lambda g: _min22_h(g) - 4.0, 0.0, 4.0, xtol=1e-5)),
            ],
            "min22_at_gamma2p50": float(_min22_h(2.50)),
        })
    gamma_sn_exclusion_boundaries["per_catalog_all22_upper_bounds"] = per_cat_all22
    gamma_sn_exclusion_boundaries["alt_H0_target_all22_bounds"] = alt_h0_bounds

    fast_evaluator_crosscheck = {
        "max_abs_err_dchi2_vs_evaluate": float(max_fe_err_chi2),
        "max_abs_err_H0_vs_evaluate": float(max_fe_err_H0),
        "max_abs_err_dchi2_vs_cho_solve": float(_max_cho_err_chi2),
        "max_abs_err_H0_vs_cho_solve": float(_max_cho_err_h0),
        "fisher_condition_number": float(np.linalg.cond(_F_cho)),
        "brentq_xtol_1e-4_vs_1e-7_err": float(brentq_err),
    }

    out = {
        "baseline_SH0ES": {
            "H0": float(10.0**(shoes.q0[shoes.iH] / 5.0)),
            "sigH0": float(10.0**(shoes.q0[shoes.iH] / 5.0) * math.log(10.0) / 5.0 * math.sqrt(shoes.Sig[shoes.iH, shoes.iH])),
            "MB": float(shoes.q0[shoes.iM]),
            "bW": float(shoes.q0[shoes.ib]),
            "chi2": float(shoes.chi2_0),
            "dof": int(len(y) - len(q_names)),
        },
        "host_overlaps": host_overlaps,
        "benchmarks": benchmark_results,
        "egsm_sensitivity_checks": egsm_sensitivity_checks,
        "self_consistent_dtrue_checks": sc_checks,
        "bistable_maxFP_H0_67p4_checks": bistable_checks,
        "pure_host_trgb_minus_ceph_checks": trgb_only_checks,
        "scan_dT": scan_results,
        "all_host_intervals_scan": interval_scan,
        "crossing_mode_robustness_scan": crossing_mode_robustness,
        "mp21_negative_dG_scan": mp21_scan,
        "smooth_transition_width_scan": smooth_width_scan,
        "leave_one_host_out_jackknife": jackknife_summary,
        "planck_null_tension": planck_null_tension,
        "planck_prior_profiled_scan": planck_profiled_scan,
        "n5584_boundary_diagnostic": n5584_diag,
        "ruchika_2306_check": ruchika_check,
        "gamma_sn_table5b_scan": gamma_sn_table5b,
        "gamma_sn_exclusion_boundaries": gamma_sn_exclusion_boundaries,
        "gamma_sn_planck_profiled_scan": gamma_sn_planck_profiled,
        "gamma_sn_planck_profiled_boundaries": gamma_sn_planck_profiled_boundaries,
        "gamma_sn_profiled_both": gamma_sn_profiled_both,
        "gamma_sn_robustness_and_def_checks": gamma_sn_robustness_and_def_checks,
        "gamma_sn_egsm_and_astrophysics": {
            "egsm_fixed_dG_0p04": egsm_gamma_sn,
            "non_ladder_at_higher_gamma": non_ladder_at_higher_gamma,
        },
        "fast_evaluator_crosscheck": fast_evaluator_crosscheck,
        "ising_mc_checks": {
            "EGSM_SH0ES_20k": ising_mc_egsm,
            "EGSM_SH0ES_40k": ising_mc_egsm_40k,
            "EGSM_L24_freeZP_20k": ising_mc_l24,
        },
        "grid_convergence_L24_freeZP": grid_conv,
        "diag_trgb_step_checks": diag_checks,
        "mira_sbf_predictions": mira_sbf,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"Wrote {OUT_PATH}\n")

    print("=== BENCHMARKS (full 3490x3490 covariance + TRGB) ===")
    for r in benchmark_results:
        s = r["SH0ES_ising"]
        print(f"  {r['name']:22s}: H0={s['H0']:.2f}+/-{s['sigH0']:.2f}, dchi2_SH0ES={s['dchi2']:+.2f} (noIsing {r['SH0ES_mean']['dchi2']:+.2f})")
        for tn in ["F19", "A22", "L24", "F25"]:
            zf = r["joint_fixedZP"][tn]["dchi2_trgb_incr"]
            zz = r["joint_freeZP"][tn]["dchi2_trgb_incr"]
            nf = r["joint_fixedZP"][tn]["dchi2"]
            nz = r["joint_freeZP"][tn]["dchi2"]
            print(f"     +{tn}: incr(fix={zf:+.2f}, free={zz:+.2f}) | net(fix={nf:+.2f}, free={nz:+.2f})")

    print("\n=== EGSM SENSITIVITY CHECKS (dG=0.04) ===")
    for k, v in egsm_sensitivity_checks.items():
        print(f"  {k:34s}: {v:+.2f}")

    print("\n=== RUCHIKA 2306.05450 CHECK (dG=0.04, dT=22.4 Mpc) ===")
    rc = ruchika_check
    print(f"  best gamma_SN = {rc['best_gamma_SN_SH0ES']:.3f} (n_Mch = {rc['best_n_Mch_SH0ES']:.3f}), "
          f"dchi2={rc['SH0ES_at_best_gamma']['dchi2']:+.2f}, H0={rc['SH0ES_at_best_gamma']['H0']:.2f}")
    print(f"  WL (gamma=+1.46): dchi2={rc['SH0ES_at_WL_1p46']['dchi2']:+.2f}, H0={rc['SH0ES_at_WL_1p46']['H0']:.2f}")
    print(f"  Ch (gamma=-1.50): dchi2={rc['SH0ES_at_Ch_-1p50']['dchi2']:+.2f}, H0={rc['SH0ES_at_Ch_-1p50']['H0']:.2f}")

    print("\n=== SCAN d_T (delta_G giving H0_true = 67.4; incr / net) ===")
    for r in scan_results:
        print(f"  dT={r['d_T_Mpc']:4.1f} (nout={r['n_out_SH0ES']:2d}) dG={r['dG_for_H0_67p4']:.4f}: "
              f"SH0ES={r['dchi2_SH0ES_at_67p4']:+6.2f} | "
              f"L24={r['dchi2_L24_freeZP_incr_at_67p4']:+6.2f}({r['dchi2_L24_freeZP_net_at_67p4']:+6.2f}) "
              f"F19={r['dchi2_F19_freeZP_incr_at_67p4']:+6.2f}({r['dchi2_F19_freeZP_net_at_67p4']:+6.2f}) "
              f"F25={r['dchi2_F25_freeZP_incr_at_67p4']:+6.2f}({r['dchi2_F25_freeZP_net_at_67p4']:+6.2f}) "
              f"A22={r['dchi2_A22_freeZP_incr_at_67p4']:+6.2f}({r['dchi2_A22_freeZP_net_at_67p4']:+6.2f}) | "
              f"min={r['min_net_dchi2_at_67p4']:+6.2f}({r['min_net_catalog']})")

    print("\n=== DIAG TRGB STEP CHECKS ===")
    for k, v in diag_checks.items():
        if v:
            print(f"  {k:16s}: n_in={v['n_in']} n_out={v['n_out']} obs={v['obs_step_out_minus_in']:+.3f}+/-{v['sig_step_diag']:.3f} pred={v['pred_step_out_minus_in']:+.3f} => {v['tension_sigma_diag']:+.2f} sigma")

    print("\n=== ISING MC CHECKS ===")
    for k, v in out["ising_mc_checks"].items():
        print(f"  {k:22s}: para={v['ising_corr_para']:+.4f} mc={v['ising_corr_mc']:+.4f} diff={v['diff_dchi2_para_minus_mc']:+.4f} (quad_std={v['quad_std']:.4f})")

    print("\n=== MIRA & SBF PREDICTIONS ===")
    for r in mira_sbf["benchmarks"]:
        print(f"  {r['benchmark']:10s}: H0_Mira_true={r['H0_Mira_true']:.2f} ({r['Mira_sigma_vs_Planck']:+.2f} sig vs Planck); "
              f"gamma_SBF_needed={r['gamma_SBF_needed_for_Planck']:+.2f}")

    print("\n=== SELF-CONSISTENT d_true > d_T CHECKS ===")
    for r in sc_checks:
        s = r["SH0ES_ising"]
        print(f"  {r['name']:20s}: n_out={r['n_out']} (iters={r['iters']}) H0={s['H0']:.2f} dchi2_SH0ES={s['dchi2']:+.2f} incr={r['joint_freeZP_incr']}")

    print("\n=== PURE 37x37 HOST TRGB-CEPH CHECKS (free ZP) ===")
    for tn, v in trgb_only_checks.items():
        print(f"  {tn}: n_out(22.4)={v['n_out_22.4']} dchi2_EGSM={v['dchi2_EGSM_22.4']:+.2f}, dchi2_OGSM={v['dchi2_OGSM_44.0']:+.2f}")

    print("\n=== CEPHEID CROSSING-MODE ROBUSTNESS (H0=67.4, gamma_SN=+1.46) ===")
    for r in crossing_mode_robustness:
        print(f"  dT={r['d_T_Mpc']:4.1f}: 2nd={r['2nd']['dchi2_SH0ES']:+6.2f} 3rd={r['3rd']['dchi2_SH0ES']:+6.2f} "
              f"mean={r['mean']['dchi2_SH0ES']:+6.2f} ising={r['ising']['dchi2_SH0ES']:+6.2f}")

    print("\n=== MP21 NEGATIVE-delta_G BRANCH (gamma_SN=-1.50, H0=67.4) ===")
    for r in mp21_scan:
        print(f"  dT={r['d_T_Mpc']:4.1f}: dG={r['best_dG_in_neg045_0']:+.4f} H0={r['H0_achieved']:5.2f} "
              f"SH0ES={r['dchi2_SH0ES']:+7.2f} (reaches={r['reaches_H0_67p4']})")

    print("\n=== GAMMA_SN DEPENDENCE ACROSS ALL 22 INTERVALS IN (23.61, 51.14) Mpc (H0=67.4) ===")
    print(f"  FastHostMaskEvaluator cross-check: max|err dchi2|={max_fe_err_chi2:.2e}, max|err H0|={max_fe_err_H0:.2e}")
    for r in gamma_sn_table5b:
        s22 = r["summary_22_intervals_23p6_51p1"]
        vals_8 = [x["dchi2_SH0ES"] for x in r["per_dT"] if x["d_T_Mpc"] >= 24.0]
        v_str = " ".join(f"{v:+6.2f}" if v is not None else "   N/A" for v in vals_8)
        mn4 = f"{s22['min_net_4cat']:+6.2f}({s22['min_net_4cat_catalog']})" if s22["min_net_4cat"] is not None else "   N/A"
        print(f"  g={r['gamma_SN']:+5.2f} (n={r['n_Mch']:+5.2f}): 24..50=[{v_str}] | min22_SH0ES={s22['min_dchi2_SH0ES']:+6.2f}, min22_4cat={mn4} (>=9:{s22['n_intervals_SH0ES_ge9']:2d}/22, >=4:{s22['n_intervals_SH0ES_ge4']:2d}/22)")
    print("  Exact gamma_SN bounds for ALL 22 intervals:")
    for k, v in all22_bounds.items():
        print(f"    {k}: SH0ES=[{v['SH0ES_Ising'][0]:+.3f}, {v['SH0ES_Ising'][1]:+.3f}] | min4_freeZP=[{v['min4_TRGB_freeZP'][0]:+.3f}, {v['min4_TRGB_freeZP'][1]:+.3f}] | min4_fixZP=[{v['min4_TRGB_fixedZP'][0]:+.3f}, {v['min4_TRGB_fixedZP'][1]:+.3f}]")
    print("  No interval in (23.61, 51.14) Mpc reaches threshold inside window:")
    for k, v in no_interval_reaches.items():
        ws = v["SH0ES_Ising_gamma_window"]
        wm = v["min4_TRGB_freeZP_gamma_window"]
        print(f"    {k}: SH0ES ({ws[0]:.3f}, {ws[1]:.3f}) | min4 ({wm[0]:.3f}, {wm[1]:.3f})")
    print("  Planck-prior-profiled (67.4+/-0.5) gamma_SN bounds across ALL 22 intervals:")
    for k, v in planck_prof_all22.items():
        print(f"    {k}: SH0ES=[{v['SH0ES_Ising'][0]:+.3f}, {v['SH0ES_Ising'][1]:+.3f}] | min4=[{v['min4_TRGB_freeZP'][0]:+.3f}, {v['min4_TRGB_freeZP'][1]:+.3f}]")
    print("  Class I.c DEF self-screened WD vs gamma_SN:")
    for rec in def_wd_vs_gamma:
        b252 = [b for b in rec["benchmarks"] if abs(b["gamma_SN_micro"] - 2.52) < 1e-6][0]
        print(f"    {rec['wd_model']} b2={rec['beta_2']:4d} (r={rec['suppression_r_WD']:.4f}): "
              f">=9 up to g<={rec['max_gamma_SN_micro_all22_ge_9']:.2f} | "
              f"at g=2.52: min22={b252['min22_dchi2_SH0ES']:+.2f}, 22.4={b252['dT_22p4_dchi2_SH0ES']:+.2f}")


if __name__ == "__main__":
    main()
