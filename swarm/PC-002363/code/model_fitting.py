#!/usr/bin/env python3
"""
Modular coupled-channel fitting engine for PC-002363 (BESIII radiative J/psi -> gamma pi0 pi0,
gamma K_S K_S + JPAC SINN pi-pi scattering).

Uses exact isospin-0 unitarity normalization:
  I_{pi0 pi0} = (1/3) * p_pi * |a_0^{iso}|^2,
  I_{Ks Ks}   = (1/4) * p_K  * |a_1^{iso}|^2,
so T^{iso}_{ij} is the physical I=0 scattering matrix and |g_{R,KK}^{iso}/g_{R,pipi}^{iso}|^2
directly equals the physical phase-space-stripped decay ratio R_{K/pi}^{phys}
(with flavor-blind SU(3)-singlet prediction R_{K/pi}^{phys} = 4/3).
"""
import os
import sys
import json
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data"))
sys.path.insert(0, SCRIPT_DIR)

from amplitudes import (
    M_PI0, M_KS, M_ETA, M_RHO, M_JPSI,
    cm_loop_real_array, rhoN_val, omega_array,
    eval_K_matrix, eval_D_complex_cdd, _inv_small,
    eval_T_and_a_kmatrix, eval_T_and_a_cdd, eval_bonn_gatchina_hybrid,
    check_unitarity, count_first_sheet_poles, find_poles_and_residues,
    pipi_scattering_observables,
)
from numba import njit


@njit(cache=True)
def _eval_br_ch_kmat(ss, I_loop, w_arr, g, m2, c0, c1, c2, n_bg, a_num, Egam, p_ch, ch_idx):
    npts = len(ss)
    nch = g.shape[1]
    n_num = a_num.shape[0]
    n_ord = a_num.shape[1]
    acc = 0.0
    for idx in range(npts):
        s = complex(ss[idx], 0.0)
        K = eval_K_matrix(s, g, m2, c0, c1, c2, n_bg)
        A = np.eye(nch, dtype=np.complex128)
        for i in range(nch):
            for j in range(nch):
                A[i, j] -= K[i, j] * I_loop[j, idx]
        Ainv = _inv_small(A)
        Tc = np.zeros(nch, dtype=np.complex128)
        for i in range(nch):
            for k in range(nch):
                Tc[i] += Ainv[i, k] * K[k, ch_idx]
        w = w_arr[idx]
        Tch = np.empty(n_ord, dtype=np.float64)
        Tch[0] = 1.0
        if n_ord > 1:
            Tch[1] = w
        for k in range(2, n_ord):
            Tch[k] = 2.0 * w * Tch[k - 1] - Tch[k - 2]
        v = 0.0 + 0.0j
        for c in range(n_num):
            nc = 0.0
            for k in range(n_ord):
                nc += a_num[c, k] * Tch[k]
            v += nc * Tc[c]
        ac = Egam[idx] * v
        acc += p_ch[idx] * (ac.real * ac.real + ac.imag * ac.imag)
    return acc / 1.311e9 * 1e5


@njit(cache=True)
def _eval_br_ch_cdd(ss, I_loop, w_arr, g, m2, C0, L1, a_num, Egam, p_ch, ch_idx):
    npts = len(ss)
    nch = g.shape[1]
    npol = g.shape[0]
    n_num = a_num.shape[0]
    n_ord = a_num.shape[1]
    C1 = np.zeros((nch, nch), dtype=np.float64)
    for i in range(nch):
        for j in range(nch):
            s0 = 0.0
            for k in range(nch):
                s0 += L1[i, k] * L1[j, k]
            C1[i, j] = s0
    acc = 0.0
    for idx in range(npts):
        s = ss[idx]
        D = np.empty((nch, nch), dtype=np.complex128)
        for i in range(nch):
            for j in range(nch):
                D[i, j] = C0[i, j] - C1[i, j] * s
            D[i, i] -= I_loop[i, idx]
        for r in range(npol):
            denom = m2[r] - s
            if abs(denom) < 1e-13:
                denom = 1e-13
            for i in range(nch):
                gi = g[r, i]
                for j in range(nch):
                    D[i, j] -= gi * g[r, j] / denom
        T = _inv_small(D)
        w = w_arr[idx]
        Tch = np.empty(n_ord, dtype=np.float64)
        Tch[0] = 1.0
        if n_ord > 1:
            Tch[1] = w
        for k in range(2, n_ord):
            Tch[k] = 2.0 * w * Tch[k - 1] - Tch[k - 2]
        v = 0.0 + 0.0j
        for c in range(n_num):
            nc = 0.0
            for k in range(n_ord):
                nc += a_num[c, k] * Tch[k]
            v += nc * T[c, ch_idx]
        ac = Egam[idx] * v
        acc += p_ch[idx] * (ac.real * ac.real + ac.imag * ac.imag)
    return acc / 1.311e9 * 1e5


def eval_br_channel_full(mod, theta, ch_idx=2):
    """Evaluate integrated full-amplitude radiative yield BR(J/psi -> gamma [ch_idx]_S) x 1e5 on [1.0, 2.5] GeV."""
    p = mod.unpack(theta)
    p_ch = 0.5 * np.sqrt(np.maximum(mod.s_arr - 4.0 * mod.masses[ch_idx] ** 2, 0.0))
    if mod.model_type == "cdd":
        return float(_eval_br_ch_cdd(
            mod.s_arr, mod.I_loop_S, mod.w_arr,
            p["gS"], p["m2S"], p["L0S"], p["L1S"], p["aS"], mod.Egam, p_ch, ch_idx
        ))
    return float(_eval_br_ch_kmat(
        mod.s_arr, mod.I_loop_S, mod.w_arr,
        p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], mod.n_bg, p["aS"], mod.Egam, p_ch, ch_idx
    ))

N_JPSI = 1.311e9
BIN_DM = 0.015


def load_datasets(branch="bb", bounded_scale=1.0):
    """Load verified CSV datasets from data/."""
    pi_file = "besiii_pipi_nominal.csv" if branch == "bb" else "besiii_pipi_ambiguous.csv"
    df_pi = pd.read_csv(os.path.join(DATA_DIR, pi_file))
    df_kk = pd.read_csv(os.path.join(DATA_DIR, "besiii_ksks_nominal.csv"))
    df_sc = pd.read_csv(os.path.join(DATA_DIR, "pipi_sinn_scattering.csv"))

    if bounded_scale != 1.0:
        df_kk = df_kk.copy()
        mS = df_kk["E_S_src"] == "bounded_marker"
        mD = df_kk["E_D_src"] == "bounded_marker"
        df_kk.loc[mS, "E_S"] *= bounded_scale
        df_kk.loc[mD, "E_D"] *= bounded_scale

    return df_pi, df_kk, df_sc


def get_channel_masses(nch):
    if nch == 2:
        return np.array([M_PI0, M_KS], dtype=np.float64)
    elif nch == 3:
        return np.array([M_PI0, M_KS, M_RHO], dtype=np.float64)
    elif nch == 4:
        return np.array([M_PI0, M_KS, M_ETA, M_RHO], dtype=np.float64)
    raise ValueError(f"Unsupported nch={nch}")


def bg_pairs(nch):
    """Independent symmetric background entries: (0,0), (0,1), (1,1), plus diagonal for unseen channels."""
    pairs = [(0, 0), (0, 1), (1, 1)]
    for k in range(2, nch):
        pairs.append((k, k))
    return pairs


class CoupledChannelModel:
    """
    Unified parameter packing/unpacking, fast residual evaluation, unitarity/causality checks,
    and pole-residue extraction for K-matrix, CDD, and Bonn-Gatchina-hybrid models.
    """
    def __init__(self, df_pi, df_kk, df_sc=None,
                 nch=3, np_S=3, np_D=3, n_bg=1, n_ord=4,
                 sL=0.6, w_mode="scaled", fit_D_and_phase=True,
                 model_type="kmatrix", n_bw=0,
                 use_scattering=False, scat_D=False, scat_m_min=1.00,
                 n_num_S=2, m3_S=None):
        self.df_pi = df_pi
        self.df_kk = df_kk
        self.df_sc = df_sc
        self.nch = nch
        self.np_S = np_S
        self.np_D = np_D
        self.n_bg = n_bg
        self.n_ord = n_ord
        self.sL = sL
        self.w_mode = w_mode
        self.fit_D_and_phase = fit_D_and_phase
        self.model_type = model_type  # "kmatrix", "cdd", "bg_hybrid"
        self.n_bw = n_bw
        self.use_scattering = use_scattering
        self.scat_D = scat_D and fit_D_and_phase
        self.scat_m_min = scat_m_min
        self.n_num_S = min(n_num_S, nch)
        self.m3_S = m3_S

        self.masses_D = get_channel_masses(nch)
        self.masses = self.masses_D.copy()
        if m3_S is not None and nch >= 3:
            self.masses[-1] = float(m3_S)
        self.Js_S = tuple([0] * nch)
        self.Js_D = tuple([2, 2] + [0] * (nch - 2))
        self.bg_p = bg_pairs(nch)

        # Precompute kinematics on BESIII grid (both pipi and ksks share identical 101 mass centers)
        self.m_arr = df_pi["mass_GeV"].to_numpy(dtype=np.float64)
        self.s_arr = self.m_arr ** 2
        self.n_bins = len(self.m_arr)
        self.w_arr = omega_array(self.s_arr, w_mode)
        self.Egam = (M_JPSI ** 2 - self.s_arr) / (2.0 * self.m_arr)
        self.p_bar = np.vstack([
            0.5 * np.sqrt(np.maximum(self.s_arr - 4.0 * M_PI0 ** 2, 0.0)),
            0.5 * np.sqrt(np.maximum(self.s_arr - 4.0 * M_KS ** 2, 0.0)),
        ])
        self.I_loop_S = np.array([cm_loop_real_array(self.s_arr, self.masses[k], self.Js_S[k], sL) for k in range(nch)])
        self.I_loop_D = np.array([cm_loop_real_array(self.s_arr, self.masses_D[k], self.Js_D[k], sL) for k in range(nch)])

        # Observed BESIII arrays
        self.pi_IS = df_pi["I_S"].to_numpy(dtype=np.float64)
        self.pi_ES = df_pi["E_S"].to_numpy(dtype=np.float64)
        self.pi_ID = df_pi["I_D"].to_numpy(dtype=np.float64)
        self.pi_ED = df_pi["E_D"].to_numpy(dtype=np.float64)
        self.pi_Ph = df_pi["Ph_SD_rad"].to_numpy(dtype=np.float64)
        self.pi_EPh = df_pi["E_Ph_SD_rad"].to_numpy(dtype=np.float64)

        self.kk_IS = df_kk["I_S"].to_numpy(dtype=np.float64)
        self.kk_ES = df_kk["E_S"].to_numpy(dtype=np.float64)
        self.kk_ID = df_kk["I_D"].to_numpy(dtype=np.float64)
        self.kk_ED = df_kk["E_D"].to_numpy(dtype=np.float64)
        self.kk_Ph = df_kk["Ph_SD_rad"].to_numpy(dtype=np.float64)
        self.kk_EPh = df_kk["E_Ph_SD_rad"].to_numpy(dtype=np.float64)

        # Precompute scattering subgrid (3x denser for smooth phase unwrapping!)
        if self.use_scattering and df_sc is not None:
            sub = df_sc[df_sc["mass_GeV"] >= scat_m_min - 1e-6].reset_index(drop=True)
            self.sc_m = sub["mass_GeV"].to_numpy(dtype=np.float64)
            self.sc_S_ph = sub["S0_phase_deg"].to_numpy(dtype=np.float64)
            self.sc_S_eph = sub["S0_phase_err_deg"].to_numpy(dtype=np.float64)
            self.sc_S_eta = sub["S0_eta"].to_numpy(dtype=np.float64)
            self.sc_S_eeta = sub["S0_eta_err"].to_numpy(dtype=np.float64)
            self.sc_D_ph = sub["D0_phase_deg"].to_numpy(dtype=np.float64)
            self.sc_D_eph = sub["D0_phase_err_deg"].to_numpy(dtype=np.float64)
            self.sc_D_eta = sub["D0_eta"].to_numpy(dtype=np.float64)
            self.sc_D_eeta = sub["D0_eta_err"].to_numpy(dtype=np.float64)

            n_sc = len(self.sc_m)
            self.sc_m_fine = np.linspace(self.sc_m[0], self.sc_m[-1], 3 * (n_sc - 1) + 1)
            self.sc_s_fine = self.sc_m_fine ** 2
            self.sc_w_fine = omega_array(self.sc_s_fine, w_mode)
            self.sc_Egam_fine = (M_JPSI ** 2 - self.sc_s_fine) / (2.0 * self.sc_m_fine)
            self.sc_pbar_fine = np.vstack([
                0.5 * np.sqrt(np.maximum(self.sc_s_fine - 4.0 * M_PI0 ** 2, 0.0)),
                0.5 * np.sqrt(np.maximum(self.sc_s_fine - 4.0 * M_KS ** 2, 0.0)),
            ])
            self.sc_I_S = np.array([cm_loop_real_array(self.sc_s_fine, self.masses[k], self.Js_S[k], sL) for k in range(nch)])
            self.sc_I_D = np.array([cm_loop_real_array(self.sc_s_fine, self.masses_D[k], self.Js_D[k], sL) for k in range(nch)])
            self.sc_rho_S = np.array([rhoN_val(float(s), M_PI0, 0, sL) for s in self.sc_s_fine])
            self.sc_rho_D = np.array([rhoN_val(float(s), M_PI0, 2, sL) for s in self.sc_s_fine])
            self.n_sc = n_sc
        else:
            self.n_sc = 0

        # Compute exact parameter layout & counts
        self._build_layout()

    def _build_layout(self):
        self.slices = {}
        idx = 0
        # S-wave
        self.slices["mS"] = slice(idx, idx + self.np_S); idx += self.np_S
        self.slices["gS"] = slice(idx, idx + self.np_S * self.nch); idx += self.np_S * self.nch
        if self.model_type == "cdd":
            # Lower triangular Cholesky L0, L1 (nch*(nch+1)//2 each)
            ntri = self.nch * (self.nch + 1) // 2
            self.slices["L0S"] = slice(idx, idx + ntri); idx += ntri
            self.slices["L1S"] = slice(idx, idx + ntri); idx += ntri
        else:
            nbg_p = len(self.bg_p) * (self.n_bg + 1)
            self.slices["cS"] = slice(idx, idx + nbg_p); idx += nbg_p
        self.slices["aS"] = slice(idx, idx + self.n_num_S * self.n_ord); idx += self.n_num_S * self.n_ord

        if self.model_type == "bg_hybrid" and self.n_bw > 0:
            self.slices["bw_M"] = slice(idx, idx + self.n_bw); idx += self.n_bw
            self.slices["bw_G"] = slice(idx, idx + self.n_bw); idx += self.n_bw
            self.slices["bw_re"] = slice(idx, idx + 2 * self.n_bw); idx += 2 * self.n_bw
            self.slices["bw_im"] = slice(idx, idx + 2 * self.n_bw); idx += 2 * self.n_bw

        # D-wave (standard K-matrix when fit_D_and_phase=True)
        if self.fit_D_and_phase:
            self.slices["mD"] = slice(idx, idx + self.np_D); idx += self.np_D
            self.slices["gD"] = slice(idx, idx + self.np_D * self.nch); idx += self.np_D * self.nch
            nbg_d = len(self.bg_p) * (self.n_bg + 1)
            self.slices["cD"] = slice(idx, idx + nbg_d); idx += nbg_d
            self.slices["aD"] = slice(idx, idx + 2 * self.n_ord); idx += 2 * self.n_ord

        self.n_params = idx
        self.n_data = (6 * self.n_bins if self.fit_D_and_phase else 2 * self.n_bins)
        if self.use_scattering:
            self.n_data += 2 * self.n_sc + (2 * self.n_sc if self.scat_D else 0)
        self.dof = self.n_data - self.n_params

    def _unpack_bg(self, vec):
        c0 = np.zeros((self.nch, self.nch), dtype=np.float64)
        c1 = np.zeros((self.nch, self.nch), dtype=np.float64)
        c2 = np.zeros((self.nch, self.nch), dtype=np.float64)
        mats = [c0, c1, c2]
        np_p = len(self.bg_p)
        k = 0
        for ord_n in range(self.n_bg + 1):
            for (i, j) in self.bg_p:
                mats[ord_n][i, j] = mats[ord_n][j, i] = vec[k]
                k += 1
        return c0, c1, c2

    def _unpack_tril(self, vec):
        L = np.zeros((self.nch, self.nch), dtype=np.float64)
        k = 0
        for i in range(self.nch):
            for j in range(i + 1):
                L[i, j] = vec[k]
                k += 1
        return L

    def _unpack_sym(self, vec):
        M = np.zeros((self.nch, self.nch), dtype=np.float64)
        k = 0
        for i in range(self.nch):
            for j in range(i + 1):
                M[i, j] = M[j, i] = vec[k]
                k += 1
        return M

    def unpack(self, theta):
        mS = theta[self.slices["mS"]]
        m2S = mS * mS
        gS = theta[self.slices["gS"]].reshape((self.np_S, self.nch))
        aS = theta[self.slices["aS"]].reshape((self.n_num_S, self.n_ord))
        out = {"mS": mS, "m2S": m2S, "gS": gS, "aS": aS}
        if self.model_type == "cdd":
            # Herglotz theorem: C0 is arbitrary real symmetric; C1 = L1 @ L1^T is PSD
            out["L0S"] = self._unpack_sym(theta[self.slices["L0S"]])
            out["L1S"] = self._unpack_tril(theta[self.slices["L1S"]])
            out["c0S"] = out["c1S"] = out["c2S"] = np.zeros((self.nch, self.nch))
        else:
            out["c0S"], out["c1S"], out["c2S"] = self._unpack_bg(theta[self.slices["cS"]])
            out["L0S"] = out["L1S"] = None

        if self.model_type == "bg_hybrid" and self.n_bw > 0:
            out["bw_M"] = theta[self.slices["bw_M"]]
            out["bw_G"] = theta[self.slices["bw_G"]]
            out["bw_re"] = theta[self.slices["bw_re"]].reshape((self.n_bw, 2))
            out["bw_im"] = theta[self.slices["bw_im"]].reshape((self.n_bw, 2))

        if self.fit_D_and_phase:
            mD = theta[self.slices["mD"]]
            out["mD"] = mD
            out["m2D"] = mD * mD
            out["gD"] = theta[self.slices["gD"]].reshape((self.np_D, self.nch))
            out["c0D"], out["c1D"], out["c2D"] = self._unpack_bg(theta[self.slices["cD"]])
            out["aD"] = theta[self.slices["aD"]].reshape((2, self.n_ord))
        return out

    def get_bounds(self):
        lo = np.full(self.n_params, -np.inf, dtype=np.float64)
        hi = np.full(self.n_params,  np.inf, dtype=np.float64)
        # Bare S-wave masses
        if self.model_type == "bg_hybrid":
            lo[self.slices["mS"]] = 0.85
            hi[self.slices["mS"]] = 1.92
            lo[self.slices["bw_M"]] = 1.88
            hi[self.slices["bw_M"]] = 2.55
            lo[self.slices["bw_G"]] = 0.04
            hi[self.slices["bw_G"]] = 0.55
        elif self.model_type == "cdd":
            lo[self.slices["mS"]] = 0.45
            hi[self.slices["mS"]] = 3.50
        else:
            lo[self.slices["mS"]] = 0.50 if self.use_scattering else 0.85
            hi[self.slices["mS"]] = 3.80
        lo[self.slices["gS"]] = -20.0
        hi[self.slices["gS"]] =  20.0
        lo[self.slices["aS"]] = -5000.0
        hi[self.slices["aS"]] =  5000.0

        if self.fit_D_and_phase:
            lo[self.slices["mD"]] = 1.00
            hi[self.slices["mD"]] = 4.50
            lo[self.slices["gD"]] = -20.0
            hi[self.slices["gD"]] =  20.0
            lo[self.slices["aD"]] = -5000.0
            hi[self.slices["aD"]] =  5000.0
        return lo, hi

    def eval_observables(self, theta):
        p = self.unpack(theta)
        if self.model_type == "cdd":
            aS, T00_S = eval_T_and_a_cdd(
                self.s_arr, self.I_loop_S, self.w_arr,
                p["gS"], p["m2S"], p["L0S"], p["L1S"], p["aS"], self.Egam
            )
        elif self.model_type == "bg_hybrid":
            aS, T00_S = eval_bonn_gatchina_hybrid(
                self.s_arr, self.I_loop_S, self.w_arr,
                p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], self.n_bg,
                p["aS"], self.Egam, p["bw_M"], p["bw_G"], p["bw_re"], p["bw_im"]
            )
        else:
            aS, T00_S = eval_T_and_a_kmatrix(
                self.s_arr, self.I_loop_S, self.w_arr,
                p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], self.n_bg,
                p["aS"], self.Egam, self.p_bar, 0
            )

        # Exact I=0 physical normalization: I_{pi0pi0} = (1/3) p_pi |a_0|^2, I_{KsKs} = (1/4) p_K |a_1|^2
        IS_pi = (1.0 / 3.0) * self.p_bar[0] * (np.abs(aS[0]) ** 2)
        IS_kk = (1.0 / 4.0) * self.p_bar[1] * (np.abs(aS[1]) ** 2)
        out = {"IS_pi": IS_pi, "IS_kk": IS_kk, "aS": aS}

        if self.fit_D_and_phase:
            aD, _ = eval_T_and_a_kmatrix(
                self.s_arr, self.I_loop_D, self.w_arr,
                p["gD"], p["m2D"], p["c0D"], p["c1D"], p["c2D"], self.n_bg,
                p["aD"], self.Egam, self.p_bar, 2
            )
            ID_pi = (1.0 / 3.0) * self.p_bar[0] * (np.abs(aD[0]) ** 2)
            ID_kk = (1.0 / 4.0) * self.p_bar[1] * (np.abs(aD[1]) ** 2)
            Ph_pi = np.angle(aS[0] * np.conj(aD[0]))
            Ph_kk = np.angle(aS[1] * np.conj(aD[1]))
            out.update({"ID_pi": ID_pi, "ID_kk": ID_kk, "Ph_pi": Ph_pi, "Ph_kk": Ph_kk, "aD": aD})

        if self.use_scattering:
            if self.model_type == "cdd":
                _, T00_S_sc = eval_T_and_a_cdd(
                    self.sc_s_fine, self.sc_I_S, self.sc_w_fine,
                    p["gS"], p["m2S"], p["L0S"], p["L1S"], p["aS"], self.sc_Egam_fine
                )
            else:
                _, T00_S_sc = eval_T_and_a_kmatrix(
                    self.sc_s_fine, self.sc_I_S, self.sc_w_fine,
                    p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], self.n_bg,
                    p["aS"], self.sc_Egam_fine, self.sc_pbar_fine, 0
                )
            S00_S = 1.0 + 2j * self.sc_rho_S * T00_S_sc
            eta_S = np.abs(S00_S)[::3]
            dS_fine = np.degrees(0.5 * np.unwrap(np.angle(S00_S)))
            dS = dS_fine[::3]
            dS = dS + 180.0 * np.round((self.sc_S_ph[0] - dS[0]) / 180.0)
            out.update({"sc_S_ph": dS, "sc_S_eta": eta_S})

            if self.scat_D:
                _, T00_D_sc = eval_T_and_a_kmatrix(
                    self.sc_s_fine, self.sc_I_D, self.sc_w_fine,
                    p["gD"], p["m2D"], p["c0D"], p["c1D"], p["c2D"], self.n_bg,
                    p["aD"], self.sc_Egam_fine, self.sc_pbar_fine, 2
                )
                S00_D = 1.0 + 2j * self.sc_rho_D * T00_D_sc
                eta_D = np.abs(S00_D)[::3]
                dD_fine = np.degrees(0.5 * np.unwrap(np.angle(S00_D)))
                dD = dD_fine[::3]
                dD = dD + 180.0 * np.round((self.sc_D_ph[0] - dD[0]) / 180.0)
                out.update({"sc_D_ph": dD, "sc_D_eta": eta_D})
        return out

    def residuals(self, theta, pi_IS=None, pi_ID=None, pi_Ph=None, kk_IS=None, kk_ID=None, kk_Ph=None,
                  sc_S_ph=None, sc_S_eta=None, sc_D_ph=None, sc_D_eta=None):
        obs = self.eval_observables(theta)
        _pi_IS = self.pi_IS if pi_IS is None else pi_IS
        _kk_IS = self.kk_IS if kk_IS is None else kk_IS
        parts = [
            (obs["IS_pi"] - _pi_IS) / self.pi_ES,
            (obs["IS_kk"] - _kk_IS) / self.kk_ES,
        ]
        if self.fit_D_and_phase:
            _pi_ID = self.pi_ID if pi_ID is None else pi_ID
            _kk_ID = self.kk_ID if kk_ID is None else kk_ID
            _pi_Ph = self.pi_Ph if pi_Ph is None else pi_Ph
            _kk_Ph = self.kk_Ph if kk_Ph is None else kk_Ph
            dph_pi = np.arctan2(np.sin(obs["Ph_pi"] - _pi_Ph), np.cos(obs["Ph_pi"] - _pi_Ph))
            dph_kk = np.arctan2(np.sin(obs["Ph_kk"] - _kk_Ph), np.cos(obs["Ph_kk"] - _kk_Ph))
            parts.extend([
                (obs["ID_pi"] - _pi_ID) / self.pi_ED,
                (obs["ID_kk"] - _kk_ID) / self.kk_ED,
                dph_pi / self.pi_EPh,
                dph_kk / self.kk_EPh,
            ])
        if self.use_scattering:
            _sSp = self.sc_S_ph if sc_S_ph is None else sc_S_ph
            _sSe = self.sc_S_eta if sc_S_eta is None else sc_S_eta
            # Smooth mod-180 deg phase difference: 0.5 * atan2(sin(2*d), cos(2*d)) -- zero round() jumps!
            d2S = np.radians(2.0 * (obs["sc_S_ph"] - _sSp))
            ddS_deg = np.degrees(0.5 * np.arctan2(np.sin(d2S), np.cos(d2S)))
            parts.extend([
                ddS_deg / self.sc_S_eph,
                (obs["sc_S_eta"] - _sSe) / self.sc_S_eeta,
            ])
            if self.scat_D:
                _sDp = self.sc_D_ph if sc_D_ph is None else sc_D_ph
                _sDe = self.sc_D_eta if sc_D_eta is None else sc_D_eta
                d2D = np.radians(2.0 * (obs["sc_D_ph"] - _sDp))
                ddD_deg = np.degrees(0.5 * np.arctan2(np.sin(d2D), np.cos(d2D)))
                parts.extend([
                    ddD_deg / self.sc_D_eph,
                    (obs["sc_D_eta"] - _sDe) / self.sc_D_eeta,
                ])
        return np.concatenate(parts)

    def chi2_breakdown(self, theta):
        obs = self.eval_observables(theta)
        out = {
            "piS": float(np.sum(((obs["IS_pi"] - self.pi_IS) / self.pi_ES) ** 2)),
            "KS":  float(np.sum(((obs["IS_kk"] - self.kk_IS) / self.kk_ES) ** 2)),
        }
        if self.fit_D_and_phase:
            dph_pi = np.arctan2(np.sin(obs["Ph_pi"] - self.pi_Ph), np.cos(obs["Ph_pi"] - self.pi_Ph))
            dph_kk = np.arctan2(np.sin(obs["Ph_kk"] - self.kk_Ph), np.cos(obs["Ph_kk"] - self.kk_Ph))
            out["piD"]  = float(np.sum(((obs["ID_pi"] - self.pi_ID) / self.pi_ED) ** 2))
            out["KD"]   = float(np.sum(((obs["ID_kk"] - self.kk_ID) / self.kk_ED) ** 2))
            out["piPh"] = float(np.sum((dph_pi / self.pi_EPh) ** 2))
            out["KPh"]  = float(np.sum((dph_kk / self.kk_EPh) ** 2))
        if self.use_scattering:
            d2S = np.radians(2.0 * (obs["sc_S_ph"] - self.sc_S_ph))
            ddS_deg = np.degrees(0.5 * np.arctan2(np.sin(d2S), np.cos(d2S)))
            out["sc_S_ph"]  = float(np.sum((ddS_deg / self.sc_S_eph) ** 2))
            out["sc_S_eta"] = float(np.sum(((obs["sc_S_eta"] - self.sc_S_eta) / self.sc_S_eeta) ** 2))
            if self.scat_D:
                d2D = np.radians(2.0 * (obs["sc_D_ph"] - self.sc_D_ph))
                ddD_deg = np.degrees(0.5 * np.arctan2(np.sin(d2D), np.cos(d2D)))
                out["sc_D_ph"]  = float(np.sum((ddD_deg / self.sc_D_eph) ** 2))
                out["sc_D_eta"] = float(np.sum(((obs["sc_D_eta"] - self.sc_D_eta) / self.sc_D_eeta) ** 2))
        out["total"] = float(sum(out.values()))
        out["besiii_total"] = float(sum(v for k, v in out.items() if k in ("piS", "KS", "piD", "KD", "piPh", "KPh")))
        return out

    def check_physics(self, theta, check_wide_S=True):
        p = self.unpack(theta)
        if self.model_type == "cdd":
            # Verify S-matrix unitarity directly for CDD (C0 symmetric, C1 = L1 @ L1^T PSD)
            max_err = 0.0
            C0 = p["L0S"]
            C1 = p["L1S"] @ p["L1S"].T
            for idx, s in enumerate(self.s_arr):
                D = C0 - C1 * s - np.diag(self.I_loop_S[:, idx])
                for r in range(self.np_S):
                    denom = p["m2S"][r] - s
                    if abs(denom) < 1e-13:
                        denom = 1e-13
                    D = D - np.outer(p["gS"][r], p["gS"][r]) / denom
                T = np.linalg.inv(D)
                op = [k for k in range(self.nch) if s > 4.0 * self.masses[k] ** 2]
                rvec = np.array([np.sqrt(rhoN_val(float(s), self.masses[k], 0, self.sL)) for k in op])
                S_op = np.eye(len(op)) + 2j * np.outer(rvec, rvec) * T[np.ix_(op, op)]
                max_err = max(max_err, float(np.max(np.abs(S_op.conj().T @ S_op - np.eye(len(op))))))
            unit_S = max_err
            wind_S = count_first_sheet_poles(
                self.masses, self.Js_S, self.sL, p["gS"], p["m2S"],
                None, None, None, 0, is_cdd=True, L0=p["L0S"], L1=p["L1S"]
            )
            wind_S_wide = count_first_sheet_poles(
                self.masses, self.Js_S, self.sL, p["gS"], p["m2S"],
                None, None, None, 0, re_range=(0.3, 3.2), im_range=(0.005, 1.50), n_edge=180,
                is_cdd=True, L0=p["L0S"], L1=p["L1S"]
            ) if check_wide_S else wind_S
        else:
            unit_S = check_unitarity(
                self.s_arr, self.masses, self.Js_S, self.sL,
                p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], self.n_bg
            )
            wind_S = count_first_sheet_poles(
                self.masses, self.Js_S, self.sL,
                p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], self.n_bg
            )
            wind_S_wide = count_first_sheet_poles(
                self.masses, self.Js_S, self.sL,
                p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], self.n_bg,
                re_range=(0.3, 3.2), im_range=(0.005, 1.50), n_edge=180
            ) if (check_wide_S and self.model_type != "bg_hybrid") else None
        wind_D = 0.0
        unit_D = 0.0
        if self.fit_D_and_phase:
            unit_D = check_unitarity(
                self.s_arr, self.masses_D, self.Js_D, self.sL,
                p["gD"], p["m2D"], p["c0D"], p["c1D"], p["c2D"], self.n_bg
            )
            wind_D = count_first_sheet_poles(
                self.masses_D, self.Js_D, self.sL,
                p["gD"], p["m2D"], p["c0D"], p["c1D"], p["c2D"], self.n_bg
            )
        return {
            "unitarity_S": unit_S, "unitarity_D": unit_D,
            "first_sheet_winding_S": wind_S,
            "first_sheet_winding_S_wide": wind_S_wide,
            "first_sheet_winding_D": wind_D,
        }

    def extract_S_poles(self, theta, re_grid=None, im_grid=None):
        p = self.unpack(theta)
        is_cdd = (self.model_type == "cdd")
        poles = find_poles_and_residues(
            self.masses, self.Js_S, self.sL,
            p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], self.n_bg,
            p["aS"], self.w_mode, re_grid=re_grid, im_grid=im_grid,
            is_cdd=is_cdd, L0=p["L0S"], L1=p["L1S"], J_power=0
        )
        # Enrich with exact I=0 branching fractions & coupling ratios
        out = []
        for pl in poles:
            sp = pl["w"] ** 2
            M = pl["M_MeV"] / 1000.0
            G = pl["Gamma_MeV"] / 1000.0
            Ra = pl["p_rad"]  # in exact I=0 basis: I_{pi pi} = p_pi |a_0|^2, I_{K Kbar} = p_K |a_1|^2
            brs = []
            brs_nw = []
            for i, mh in enumerate((M_PI0, M_KS)):
                m_lo = max(1.0, 2.0 * mh + 1e-6)
                ms = np.linspace(m_lo, 2.5, 1200)
                ss = ms * ms
                ps = 0.5 * np.sqrt(np.maximum(ss - 4.0 * mh * mh, 0.0))
                n_ev = np.trapezoid(ps * (np.abs(Ra[i]) ** 2) / (np.abs(sp - ss) ** 2), ms) / BIN_DM
                brs.append(float(n_ev / N_JPSI * 1e5))
                pM = 0.5 * np.sqrt(max(M * M - 4.0 * mh * mh, 0.0))
                n_nw = (np.pi * pM * (np.abs(Ra[i]) ** 2)) / (2.0 * M * M * G * BIN_DM)
                brs_nw.append(float(n_nw / N_JPSI * 1e5))
            r_Kpi_sq = float((abs(pl["g_had"][1]) / abs(pl["g_had"][0])) ** 2) if abs(pl["g_had"][0]) > 1e-12 else np.nan
            # Exact J/psi-rest-frame photon momentum k_gamma = (M_Jpsi^2 - M^2) / (2 M_Jpsi) for E1 Gamma propto k_gamma^3
            k_gam = (M_JPSI ** 2 - M * M) / (2.0 * M_JPSI)
            out.append({
                "M_MeV": pl["M_MeV"],
                "Gamma_MeV": pl["Gamma_MeV"],
                "sheets": list(pl["sheets"]),
                "R_K_over_pi_phys": r_Kpi_sq,
                "abs_gK_over_gpi_iso": float(np.sqrt(r_Kpi_sq)) if np.isfinite(r_Kpi_sq) else np.nan,
                "abs_g_gamma": float(abs(pl["g_gamma"])),
                "abs_p_pipi": float(abs(Ra[0])),
                "abs_p_KK": float(abs(Ra[1])),
                "BR_pipi_1e5": brs[0],
                "BR_KK_1e5": brs[1],
                "BR_2body_1e5": brs[0] + brs[1],
                "BR_2body_nw_1e5": brs_nw[0] + brs_nw[1],
                "k_gam_GeV": float(k_gam),
                "W_reduced_E1": float((brs[0] + brs[1]) / (k_gam ** 3)) if k_gam > 0.1 else 0.0,
                "W_ggam_E1": float(((M * M + self.sL) / M) * (abs(pl["g_gamma"]) ** 2) / (k_gam ** 3)) if k_gam > 0.1 else 0.0,
                "rank1_err": pl["rank1_err"],
                "factorization_err": pl["factorization_err"],
            })

        # Add explicit Breit-Wigner poles for bg_hybrid
        if self.model_type == "bg_hybrid" and self.n_bw > 0:
            for b in range(self.n_bw):
                M = float(p["bw_M"][b])
                G = float(p["bw_G"][b])
                sp = complex(M * M, -M * G)
                # Amplitude evaluation uses JPAC's Egam(s) = (M_Jpsi^2 - s)/(2 sqrt(s)), while E1 phase-space stripping uses k_gam
                Egam_amp = (M_JPSI ** 2 - M * M) / (2.0 * M)
                k_gam = (M_JPSI ** 2 - M * M) / (2.0 * M_JPSI)
                Ra = np.array([
                    Egam_amp * complex(p["bw_re"][b, 0], p["bw_im"][b, 0]),
                    Egam_amp * complex(p["bw_re"][b, 1], p["bw_im"][b, 1]),
                ])
                brs = []
                for i, mh in enumerate((M_PI0, M_KS)):
                    m_lo = max(1.0, 2.0 * mh + 1e-6)
                    ms = np.linspace(m_lo, 2.5, 1200)
                    ss = ms * ms
                    ps = 0.5 * np.sqrt(np.maximum(ss - 4.0 * mh * mh, 0.0))
                    n_ev = np.trapezoid(ps * (np.abs(Ra[i]) ** 2) / (np.abs(sp - ss) ** 2), ms) / BIN_DM
                    brs.append(float(n_ev / N_JPSI * 1e5))
                r_Kpi_sq = float((abs(Ra[1]) / abs(Ra[0])) ** 2) if abs(Ra[0]) > 1e-12 else np.nan
                out.append({
                    "M_MeV": M * 1000.0, "Gamma_MeV": G * 1000.0,
                    "sheets": ["BW_nonunitary"],
                    "R_K_over_pi_phys": r_Kpi_sq,
                    "abs_gK_over_gpi_iso": float(np.sqrt(r_Kpi_sq)) if np.isfinite(r_Kpi_sq) else np.nan,
                    "abs_g_gamma": np.nan,
                    "abs_p_pipi": float(abs(Ra[0])), "abs_p_KK": float(abs(Ra[1])),
                    "BR_pipi_1e5": brs[0], "BR_KK_1e5": brs[1],
                    "BR_2body_1e5": brs[0] + brs[1], "BR_2body_nw_1e5": brs[0] + brs[1],
                    "k_gam_GeV": float(k_gam),
                    "W_reduced_E1": float((brs[0] + brs[1]) / (k_gam ** 3)) if k_gam > 0.1 else 0.0,
                    "W_ggam_E1": np.nan,
                    "rank1_err": 0.0, "factorization_err": 0.0,
                })
        out.sort(key=lambda x: x["M_MeV"])
        return out

    def make_init_from_jpac(self, jpac_md, rng, jitter=0.0, pole_seed_masses=None):
        """Construct an initial theta vector (warm-started from JPAC with controlled jitter)."""
        lo, hi = self.get_bounds()
        th = np.zeros(self.n_params, dtype=np.float64)

        # S-wave masses
        if pole_seed_masses is not None:
            mS_init = np.array(pole_seed_masses[:self.np_S], dtype=np.float64)
        elif self.model_type == "bg_hybrid":
            base = [1.37, 1.50, 1.71, 1.77, 1.00, 1.85]
            mS_init = np.array(base[:self.np_S], dtype=np.float64)
        elif self.model_type == "cdd":
            base = [1.35, 1.68, 2.05, 1.15, 2.35]
            mS_init = np.array(base[:self.np_S], dtype=np.float64)
        else:
            jp_mS = np.sqrt(np.maximum(np.array(jpac_md["S"]["m2"]), 0.8))
            if self.np_S == 3:
                mS_init = jp_mS.copy()
            elif self.np_S == 4:
                mS_init = np.array([1.37, jp_mS[2], jp_mS[1], jp_mS[0]])
            elif self.np_S == 5:
                mS_init = np.array([1.37, 1.50, 1.71, 1.78, 2.08])
            else:
                mS_init = np.array([0.99, 1.37, 1.50, 1.71, 1.78, 2.10])[:self.np_S]

        th[self.slices["mS"]] = mS_init + rng.normal(0.0, 0.08 * jitter, self.np_S)

        # S-wave couplings
        jp_g = np.array(jpac_md["S"]["g"])
        gS_init = rng.normal(0.0, 0.5, (self.np_S, self.nch))
        if self.model_type == "kmatrix":
            if self.np_S == 3 and self.nch == 3:
                gS_init = jp_g * (1.0 + rng.normal(0.0, 0.25 * jitter, jp_g.shape))
            else:
                # Place JPAC's 3 poles into last 3 slots (preserving extra low/split poles as small perturbations!)
                r_copy = min(3, self.np_S)
                offset = self.np_S - r_copy
                gS_init = rng.normal(0.0, 0.35 * max(jitter, 0.2), (self.np_S, self.nch))
                gS_init[offset:offset + r_copy, :2] = jp_g[:r_copy, :2] * (1.0 + rng.normal(0.0, 0.2 * jitter, (r_copy, 2)))
                if self.nch >= 3:
                    gS_init[offset:offset + r_copy, -1] = jp_g[:r_copy, 2] * (1.0 + rng.normal(0.0, 0.2 * jitter, r_copy))
        elif self.model_type == "bg_hybrid":
            gS_init = rng.normal(0.0, 0.6, (self.np_S, self.nch))
        th[self.slices["gS"]] = gS_init.ravel()

        # Background / CDD
        if self.model_type == "cdd":
            ntri = self.nch * (self.nch + 1) // 2
            # Herglotz theorem: C0 is arbitrary real symmetric (can be indefinite!); C1 = L1 L1^T PSD
            th[self.slices["L0S"]] = rng.normal(0.0, 2.0, ntri)
            L1 = np.eye(self.nch) * 0.35 + rng.normal(0.0, 0.20, (self.nch, self.nch))
            th[self.slices["L1S"]] = [L1[i, j] for i in range(self.nch) for j in range(i + 1)]
        else:
            cS_vec = []
            jp_cs = [np.array(jpac_md["S"]["c0"]), np.array(jpac_md["S"]["c1"]), np.array(jpac_md["S"]["c2"])]
            for ord_n in range(self.n_bg + 1):
                for (i, j) in self.bg_p:
                    if i < 2 and j < 2 and ord_n <= 1:
                        base_v = jp_cs[ord_n][i, j]
                    elif i == j == self.nch - 1 and self.nch >= 3 and ord_n <= 1:
                        base_v = jp_cs[ord_n][2, 2]
                    else:
                        base_v = 0.0
                    cS_vec.append(base_v + rng.normal(0.0, 0.35 * jitter))
            th[self.slices["cS"]] = cS_vec

        # S-wave numerator (uniform 1.85 scaling preserves JPAC cancellation!)
        jp_aS = np.array(jpac_md["S"]["a_num"])
        aS_init = np.zeros((self.n_num_S, self.n_ord))
        nc = min(jp_aS.shape[1], self.n_ord)
        aS_init[:2, :nc] = jp_aS[:2, :nc] * 1.85
        aS_init += rng.normal(0.0, 20.0 * max(jitter, 0.25 if self.n_num_S > 2 else 0.0), aS_init.shape)
        th[self.slices["aS"]] = aS_init.ravel()

        if self.model_type == "bg_hybrid" and self.n_bw > 0:
            bw_M_base = [2.02, 2.12, 2.34, 2.20][:self.n_bw]
            bw_G_base = [0.30, 0.24, 0.20, 0.16][:self.n_bw]
            th[self.slices["bw_M"]] = np.array(bw_M_base) + rng.normal(0.0, 0.04 * max(jitter, 0.2), self.n_bw)
            th[self.slices["bw_G"]] = np.array(bw_G_base) + rng.normal(0.0, 0.04 * max(jitter, 0.2), self.n_bw)
            th[self.slices["bw_re"]] = rng.normal(0.0, 40.0, 2 * self.n_bw)
            th[self.slices["bw_im"]] = rng.normal(0.0, 40.0, 2 * self.n_bw)

        if self.fit_D_and_phase:
            jp_mD = np.sqrt(np.maximum(np.array(jpac_md["D"]["m2"]), 1.1))
            th[self.slices["mD"]] = jp_mD[:self.np_D] + rng.normal(0.0, 0.05 * jitter, self.np_D)
            jp_gD = np.array(jpac_md["D"]["g"])
            gD_init = rng.normal(0.0, 0.4 * max(jitter, 0.1), (self.np_D, self.nch))
            gD_init[:min(3, self.np_D), :2] = jp_gD[:min(3, self.np_D), :2] * (1.0 + rng.normal(0.0, 0.15 * jitter, (min(3, self.np_D), 2)))
            if self.nch >= 3:
                gD_init[:min(3, self.np_D), -1] = jp_gD[:min(3, self.np_D), 2] * (1.0 + rng.normal(0.0, 0.15 * jitter, min(3, self.np_D)))
            th[self.slices["gD"]] = gD_init.ravel()
            cD_vec = []
            jp_cD = [np.array(jpac_md["D"]["c0"]), np.array(jpac_md["D"]["c1"]), np.array(jpac_md["D"]["c2"])]
            for ord_n in range(self.n_bg + 1):
                for (i, j) in self.bg_p:
                    if i < 2 and j < 2 and ord_n <= 1:
                        bv = jp_cD[ord_n][i, j]
                    elif i == j == self.nch - 1 and self.nch >= 3 and ord_n <= 1:
                        bv = jp_cD[ord_n][2, 2]
                    else:
                        bv = 0.0
                    cD_vec.append(bv + rng.normal(0.0, 0.4 * jitter))
            th[self.slices["cD"]] = cD_vec
            jp_aD = np.array(jpac_md["D"]["a_num"])
            aD_init = np.zeros((2, self.n_ord))
            nc = min(jp_aD.shape[1], self.n_ord)
            aD_init[:, :nc] = jp_aD[:, :nc] * 1.85
            aD_init += rng.normal(0.0, 30.0 * jitter, aD_init.shape)
            th[self.slices["aD"]] = aD_init.ravel()

        return np.clip(th, lo + 1e-4, hi - 1e-4)

    def fit_multistart(self, jpac_models_list, n_starts=32, n_extra_global=12, seed=2026, max_nfev=140,
                       pole_seed_list=None, require_causal=True, require_wide_causal_S=True,
                       extra_init_thetas=None, n_polish=6, deep_polish_nfev=1500, deep_polish_rounds=2):
        """
        Run multi-start TRF (x_scale='jac') across:
          1. Supplied nested/cross-model/homotopy starting points (extra_init_thetas),
          2. Canonical JPAC-anchored multi-start sequence (n_starts, preserving exact original RNG),
          3. Additional broad global randomized starts (n_extra_global, independent RNG).
        Deduplicates distinct local basins, polishes top n_polish candidates (max_nfev=260),
        then performs deep multi-round convergence polishing (ftol=xtol=gtol=1e-12) on the
        best wide-box-causal (and best standard-causal if different) candidate.
        """
        if isinstance(jpac_models_list, dict):
            jpac_models_list = [jpac_models_list]
        rng = np.random.default_rng(seed)
        rng_ext = np.random.default_rng(seed + 50000)
        lo, hi = self.get_bounds()
        candidates = []

        starts = []
        if extra_init_thetas:
            for t0 in extra_init_thetas:
                starts.append(np.clip(np.asarray(t0, dtype=np.float64), lo + 1e-4, hi - 1e-4))
        # Preserve exact canonical jitter schedule for first n_starts
        for k in range(n_starts):
            jmd = jpac_models_list[k % len(jpac_models_list)]
            pseed = pole_seed_list[k % len(pole_seed_list)] if pole_seed_list else None
            if k < len(jpac_models_list):
                jitter = 0.0
            elif k < n_starts // 3:
                jitter = 0.15
            elif k < 2 * n_starts // 3:
                jitter = 0.45
            else:
                jitter = 1.10
            starts.append(self.make_init_from_jpac(jmd, rng, jitter=jitter, pole_seed_masses=pseed))
        # Extra wide global starts from independent RNG
        for k in range(n_extra_global):
            jmd = jpac_models_list[k % len(jpac_models_list)]
            pseed = pole_seed_list[k % len(pole_seed_list)] if pole_seed_list else None
            th = self.make_init_from_jpac(jmd, rng_ext, jitter=1.6, pole_seed_masses=pseed)
            if self.model_type != "bg_hybrid":
                m_lo = 0.85 if self.use_scattering else 1.02
                th[self.slices["mS"]] = np.sort(rng_ext.uniform(m_lo, 2.50, self.np_S))
                th[self.slices["gS"]] = rng_ext.normal(0.0, 1.1, self.np_S * self.nch)
                if self.model_type == "kmatrix":
                    th[self.slices["cS"]] = rng_ext.normal(0.0, 1.0, len(th[self.slices["cS"]]))
                th = np.clip(th, lo + 1e-4, hi - 1e-4)
            starts.append(th)

        for k, th0 in enumerate(starts):
            try:
                res = least_squares(
                    self.residuals, th0, bounds=(lo, hi),
                    method="trf", x_scale="jac",
                    ftol=1e-6, xtol=1e-6, gtol=1e-6, max_nfev=max_nfev
                )
                chi2 = float(2.0 * res.cost)
                if np.isfinite(chi2):
                    candidates.append((chi2, res.x.copy(), k))
            except Exception:
                continue

        candidates.sort(key=lambda x: x[0])

        # Deduplicate distinct local basins so polishing explores genuinely different minima
        distinct = []
        for chi2_0, x0, k in candidates:
            is_dup = False
            for chi2_d, xd, _ in distinct:
                if abs(chi2_0 - chi2_d) < 0.30 and np.linalg.norm(x0 - xd) / (np.linalg.norm(xd) + 1e-8) < 1e-2:
                    is_dup = True
                    break
            if not is_dup:
                distinct.append((chi2_0, x0, k))
            if len(distinct) >= n_polish:
                break

        def _eval_causality(x_vec):
            phys = self.check_physics(x_vec, check_wide_S=True)
            std_ok = (abs(phys["first_sheet_winding_S"]) < 0.08 and abs(phys["first_sheet_winding_D"]) < 0.08)
            w_wide = phys.get("first_sheet_winding_S_wide")
            wide_ok = std_ok and (w_wide is None or abs(w_wide) < 0.08)
            if self.use_scattering:
                obs_c = self.eval_observables(x_vec)
                unw_err = float(np.max(np.abs((obs_c["sc_S_ph"] - obs_c["sc_S_ph"][0]) - (self.sc_S_ph - self.sc_S_ph[0]))))
                phys["max_sc_S_unwrapped_err_deg"] = unw_err
                if unw_err > 65.0:
                    std_ok = False
                    wide_ok = False
            return phys, std_ok, wide_ok

        # Stage 2: medium polish on top distinct basins (fast: max_nfev=220)
        polished = []
        for chi2_0, x0, k in distinct:
            try:
                res = least_squares(
                    self.residuals, x0, bounds=(lo, hi),
                    method="trf", x_scale="jac",
                    ftol=1e-9, xtol=1e-9, gtol=1e-9, max_nfev=220
                )
                chi2 = float(2.0 * res.cost)
                phys, std_ok, wide_ok = _eval_causality(res.x)
                polished.append((chi2, res.x.copy(), phys, std_ok, wide_ok, k, int(res.status), int(res.nfev)))
            except Exception:
                continue

        polished.sort(key=lambda x: x[0])

        # Stage 3: deep convergence polish ONLY on the single best preferred causal candidate
        use_wide = (require_causal and require_wide_causal_S and self.model_type != "bg_hybrid")
        pref_pool = [p for p in polished if (p[4] if use_wide else (p[3] if require_causal else True))]
        if not pref_pool and require_causal:
            pref_pool = [p for p in polished if p[3]]
        if not pref_pool:
            pref_pool = polished
        deep_targets = list(pref_pool[:1])

        final_pool = list(polished)
        for item in deep_targets:
            x_cur = item[1].copy()
            c_prev = item[0]
            k_orig = item[5]
            tot_nfev = item[7]
            st_cur = item[6]
            for rnd in range(deep_polish_rounds):
                try:
                    res = least_squares(
                        self.residuals, x_cur, bounds=(lo, hi),
                        method="trf", x_scale="jac",
                        ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=deep_polish_nfev
                    )
                    x_cur = res.x.copy()
                    c_now = float(2.0 * res.cost)
                    tot_nfev += int(res.nfev)
                    st_cur = int(res.status)
                    if st_cur > 0 or (c_prev - c_now) < 0.75:
                        break
                    c_prev = c_now
                except Exception:
                    break
            chi2_d = float(np.sum(self.residuals(x_cur) ** 2))
            phys_d, std_d, wide_d = _eval_causality(x_cur)
            final_pool.append((chi2_d, x_cur, phys_d, std_d, wide_d, k_orig, st_cur, tot_nfev))

        final_pool.sort(key=lambda x: x[0])
        wide_causal_list = [p for p in final_pool if p[4]]
        std_causal_list = [p for p in final_pool if p[3]]
        n_rejected_noncausal = sum(1 for p in polished if not (p[4] if use_wide else p[3]))

        if use_wide and wide_causal_list:
            best = wide_causal_list[0]
            ranked_list = wide_causal_list
        elif require_causal and std_causal_list:
            best = std_causal_list[0]
            ranked_list = std_causal_list
        elif final_pool:
            best = final_pool[0]
            ranked_list = final_pool
        else:
            raise RuntimeError("No converged fits!")

        best_chi2, best_x, best_phys, best_std_causal, best_wide_causal, best_k, best_status, best_nfev = best
        top5_chi2 = []
        for p_item in ranked_list:
            if all(abs(p_item[0] - v) > 1e-4 for v in top5_chi2):
                top5_chi2.append(float(p_item[0]))
            if len(top5_chi2) >= 5:
                break
        all_chi2 = [c[0] for c in candidates]
        bd = self.chi2_breakdown(best_x)
        aic = best_chi2 + 2.0 * self.n_params
        bic = best_chi2 + self.n_params * np.log(self.n_data)

        return {
            "theta": best_x,
            "chi2": best_chi2,
            "chi2_dof": best_chi2 / max(self.dof, 1),
            "n_params": self.n_params,
            "n_data": self.n_data,
            "dof": self.dof,
            "AIC": float(aic),
            "BIC": float(bic),
            "breakdown": bd,
            "physics": best_phys,
            "is_causal": best_std_causal,
            "is_wide_causal_S": best_wide_causal,
            "polish_status": best_status,
            "polish_nfev": best_nfev,
            "n_starts": len(starts),
            "n_converged": len(candidates),
            "n_polished_noncausal": n_rejected_noncausal,
            "top5_chi2": top5_chi2,
            "median_start_chi2": float(np.median(all_chi2)) if all_chi2 else np.nan,
            "poles_S": self.extract_S_poles(best_x),
        }
