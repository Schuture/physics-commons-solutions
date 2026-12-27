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
from scipy.optimize import minimize_scalar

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


if __name__ == "__main__":
    main()
