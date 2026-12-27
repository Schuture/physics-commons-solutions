#!/usr/bin/env python3
"""
Converged 1D Multi-Generation Atmospheric Cascade Equations (CE) + Hybrid MC-CE
Air-Shower Solver for PC-005324.

Computes <X_max>, sigma(X_max), <N_mu>, Delta <X_max>, Delta ln<N_mu>, and the
muon amplification factor g_mod = Delta ln<N_mu> / Delta ln<alpha_had> at
E_0 = 10^18.7 eV, theta = 55 deg using real chromo 0.11.0 p-Air, pi+-Air, and
K+-Air interaction kernels tabulated across 8 energy decades (10^2 - 10^9.7 GeV).

Solves the coupled energy-weighted Boltzmann cascade transport equations on
uniform logarithmic energy grids N_E in {100, 200, 400} and slant-depth steps
dX in {2.0, 1.0, 0.5} g/cm^2 with exact machine-precision energy conservation,
Greisen EM sub-shower superposition, and both:
  (1) Continuous multi-generation logarithmic-ramp deformations above
      E_thr in {10^14, 10^15, 10^16} eV (following Blazek et al. 2601.12422), and
  (2) First-interaction-only deformations (testing Auger's continuity assumption).
"""
import argparse
import json
import os
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# Physical constants
E0_GEV = 10.0 ** (18.7 - 9.0)         # 5.01187e9 GeV
THETA_DEG = 55.0
COS_THETA = np.cos(np.deg2rad(THETA_DEG))
X_GROUND = 875.0 / COS_THETA          # Auger Malargue (1400 m, X_vert = 875 g/cm^2) -> 1525.5 g/cm^2
M_AIR_G = (0.78 * 14.007 + 0.22 * 15.999) / 6.02214076e23  # g per air nucleus
MB_TO_G_CM2 = M_AIR_G / 1e-27         # lambda [g/cm^2] = MB_TO_G_CM2 / sigma [mb] ~ 23987 / sigma
LAMBDA_R = 36.7                       # air radiation length [g/cm^2]
XI_CE = 0.084                         # electron critical energy in air [GeV]
H_ATM_CM = 6.40e5                     # effective stratospheric scale height [cm]

# Decay critical energies epsilon_h(theta) = m_h * H_atm / (c*tau_h * cos(theta)) [GeV]
# Species tracked: 0=Nucleons(p,n,Lambda), 1=pi+-, 2=K+-, 3=K_L, 4=K_S
EPS_DEC = np.array([
    0.0,                                     # Nucleons: stable on shower scales
    0.13957 * H_ATM_CM / (780.45 * COS_THETA),   # pi+- : ~199.5 GeV at 55 deg
    0.49368 * H_ATM_CM / (371.10 * COS_THETA),   # K+-  : ~1484 GeV at 55 deg
    0.49761 * H_ATM_CM / (1534.0 * COS_THETA),   # K_L  : ~362 GeV at 55 deg
    0.49761 * H_ATM_CM / (2.6844 * COS_THETA),   # K_S  : ~2.07e5 GeV at 55 deg
], dtype=np.float64)

EPS_MU = 0.10566 * H_ATM_CM / (6.5865e4 * COS_THETA)  # ~1.79 GeV at 55 deg
DEDX_MU = 2.2e-3                                      # GeV / (g/cm^2)

EM_PIDS = np.array([22, 11, -11, 111, 221], dtype=np.int64)
NU_PIDS = np.array([12, -12, 14, -14, 16, -16], dtype=np.int64)

ANCHOR_LOG10_E = np.array([2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.7], dtype=np.float64)

MODEL_NAMES = ["EposLHCR", "EposLHC", "QGSJetIII", "QGSJetII04", "Sibyll23e", "Sibyll23d"]


def _get_chromo_model_map():
    import chromo
    return chromo, {
        "EposLHCR": chromo.models.EposLHCR,
        "EposLHC": chromo.models.EposLHC,
        "QGSJetIII": chromo.models.QGSJetIII,
        "QGSJetII04": chromo.models.QGSJetII04,
        "Sibyll23e": chromo.models.Sibyll23e,
        "Sibyll23d": chromo.models.Sibyll23d,
    }


def get_model_sigma(gen, model_name: str, default_mb: float) -> float:
    """
    Return the model's exact air-shower transport cross section in mb:
      - EPOS (EposLHC, EposLHCR) generates events from .inelastic (ionudi=1, all diffraction
        included; CORSIKA 7.8050 corsika.F NEXINI/NEXSIG, chromo/models/epos.py L242-249).
      - SIBYLL (Sibyll23d/e) and QGSJET (QGSJetII04/III) sample particle-producing p-A / h-A
        events from .prod (excluding coherent/quasi-elastic nuclear breakup).
    """
    order = ("inelastic", "prod", "total") if model_name.startswith("Epos") else ("prod", "inelastic", "total")
    try:
        cs = gen.cross_section()
        for attr in order:
            val = getattr(cs, attr, np.nan)
            if np.isfinite(val) and val > 0.0:
                return float(val)
    except Exception:
        pass
    return float(default_mb)


def pid_to_species(pids: np.ndarray) -> np.ndarray:
    """
    Map PDG ids to 6 species:
      0=Nucleon/Baryon, 1=pi+-, 2=K+-, 3=K_L, 4=K_S, 5=EM (pi0, eta, gamma, e+-), -1=ignore
    """
    sp = np.full(len(pids), -1, dtype=np.int32)
    ap = np.abs(pids)
    sp[np.isin(pids, EM_PIDS)] = 5
    sp[ap == 211] = 1
    sp[ap == 321] = 2
    sp[ap == 130] = 3
    sp[ap == 310] = 4
    # Remaining hadrons (p, n, Lambda, Sigma, Xi, etc., excluding nuclear fragments, nu, mu)
    rem = (sp == -1) & (ap < 100000000) & (~np.isin(pids, NU_PIDS)) & (ap != 13)
    sp[rem] = 0
    return sp


def tabulate_model_kernels(model_name: str, nev_per_anchor: int, seed: int, out_path: str, anchor_bank_path: str = None):
    """
    Tabulate real chromo inclusive energy-transfer spectra M_{proj -> sp}(E_anch, log_x_bin)
    and inelastic cross sections sigma_{proj-Air}(E_anch) for proj in {proton, pi+, K+}
    across ANCHOR_LOG10_E. Also stores per-anchor diffractive vs ND spectra so physical
    deformations (M1, M2, M3) can be applied consistently at every generation!
    """
    chromo, model_map = _get_chromo_model_map()
    air = chromo.util.CompositeTarget([("N", 0.78), ("O", 0.22)])
    cls = model_map[model_name]

    # Fine log10(x) grid in [-8.0, 0.0] (160 bins, width 0.05 dex) for universal kernel storage
    n_x = 160
    logx_edges = np.linspace(-8.0, 0.0, n_x + 1)

    projs = ["proton", "pi+", "K+"]
    n_p = len(projs)
    n_e = len(ANCHOR_LOG10_E)

    # Store separated ND and Diff energy-fraction matrices so (M1) diffraction and (M2) ND hardening
    # can be evaluated cleanly at every energy without re-running chromo!
    sigma_mb = np.zeros((n_p, n_e), dtype=np.float64)
    f_diff = np.zeros((n_p, n_e), dtype=np.float64)
    # Energy fraction into species s in log10(x) bin b per event (mean over class)
    # Shapes: (n_p, n_e, 6, n_x)
    M_all = np.zeros((n_p, n_e, 6, n_x), dtype=np.float64)
    M_diff = np.zeros((n_p, n_e, 6, n_x), dtype=np.float64)
    M_nd = np.zeros((n_p, n_e, 6, n_x), dtype=np.float64)
    # Also store mean ND deformed matrices for gamma_nd and delta_lead anchor values
    gamma_grid = np.array([1.0, 1.05, 1.10, 1.15, 1.25, 1.35, 1.45, 1.60, 1.75], dtype=np.float64)
    dlead_grid = np.array([0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.45, 0.55], dtype=np.float64)
    M_nd_gamma = np.zeros((n_p, n_e, len(gamma_grid), 6, n_x), dtype=np.float64)
    M_nd_dlead = np.zeros((n_p, n_e, len(dlead_grid), 6, n_x), dtype=np.float64)

    # Initialize generator once at highest proton energy, then update kinematics (Fortran-safe!)
    kin0 = chromo.kinematics.FixedTarget(10.0 ** ANCHOR_LOG10_E[-1], "proton", air)
    gen = cls(kin0, seed=seed)
    if hasattr(gen, "_activate_decay_handler") and getattr(gen, "_decay_handler", None) is not None:
        try:
            gen._activate_decay_handler(on=False)
            gen._activate_decay_handler(on=True, seed=seed)
        except Exception:
            pass
    try:
        gen.set_stable(111, True)
    except Exception:
        pass

    t0 = time.time()
    for ip, proj in enumerate(projs):
        for ie, l10e in enumerate(ANCHOR_LOG10_E):
            e_lab = 10.0 ** l10e
            kin = chromo.kinematics.FixedTarget(e_lab, proj, air)
            try:
                gen.kinematics = kin
            except Exception:
                # Fallback if projectile K+ unsupported by a model (e.g., QGSJet uses pi+ for K+)
                if proj == "K+":
                    sigma_mb[ip, ie] = sigma_mb[1, ie] * 0.88
                    f_diff[ip, ie] = f_diff[1, ie]
                    M_all[ip, ie] = M_all[1, ie]
                    M_diff[ip, ie] = M_diff[1, ie]
                    M_nd[ip, ie] = M_nd[1, ie]
                    M_nd_gamma[ip, ie] = M_nd_gamma[1, ie]
                    M_nd_dlead[ip, ie] = M_nd_dlead[1, ie]
                    continue
                raise

            sigma_mb[ip, ie] = get_model_sigma(gen, model_name, 500.0 if ip == 0 else 380.0)

            n_use = nev_per_anchor if ip < 2 else max(200, nev_per_anchor // 2)
            cnt_all = 0
            cnt_diff = 0
            cnt_nd = 0

            def accum(mat, x_arr, sp_arr):
                l10x = np.log10(np.maximum(x_arr, 1e-12))
                bidx = np.clip(np.searchsorted(logx_edges, l10x, side="right") - 1, 0, n_x - 1)
                for s_id in range(6):
                    m = sp_arr == s_id
                    if np.any(m):
                        np.add.at(mat[s_id], bidx[m], x_arr[m])

            # If a high-statistics saved p-Air bank (with pid) is provided for the top primary anchor
            # (ip == 0, ie == n_e - 1, E_0 = 10^18.7 eV), populate directly from all N=2500+ bank events
            # to eliminate finite-sample statistical flukes in alpha_had_g1 and M_diff!
            use_bank = (ip == 0 and ie == n_e - 1 and anchor_bank_path and os.path.exists(anchor_bank_path))
            if use_bank:
                with np.load(anchor_bank_path) as bd:
                    if "pid" in bd:
                        bx = bd["x"].astype(np.float64)
                        bpid = bd["pid"].astype(np.int64)
                        boff = bd["offsets"].astype(np.int64)
                        bdgap = bd["dgap"].astype(np.float64)
                        bkel = bd["kel"].astype(np.float64)
                        nb_ev = len(boff) - 1
                        gap_cut = min(4.0, 0.35 * np.log(2.0 * e_lab / 0.938))
                        for iev in range(nb_ev):
                            s0, s1 = boff[iev], boff[iev + 1]
                            x = bx[s0:s1]
                            sp = pid_to_species(bpid[s0:s1])
                            valid = (sp >= 0) & (x > 0.0)
                            if not np.any(valid):
                                continue
                            x = x[valid]
                            sp = sp[valid]
                            x = x / float(np.sum(x))
                            is_d = (bkel[iev] > 0.90) or (bdgap[iev] > gap_cut)
                            accum(M_all[ip, ie], x, sp)
                            cnt_all += 1
                            if is_d:
                                accum(M_diff[ip, ie], x, sp)
                                cnt_diff += 1
                            else:
                                accum(M_nd[ip, ie], x, sp)
                                cnt_nd += 1
                                lnx = np.log(np.maximum(x, 1e-300))
                                mx = np.max(lnx)
                                for ig, gval in enumerate(gamma_grid):
                                    if abs(gval - 1.0) < 1e-12:
                                        accum(M_nd_gamma[ip, ie, ig], x, sp)
                                    else:
                                        w = np.exp(gval * (lnx - mx))
                                        w /= np.sum(w)
                                        accum(M_nd_gamma[ip, ie, ig], w, sp)
                                ilead = int(np.argmax(x))
                                lead_had = sp[ilead] != 5
                                for idl, dl in enumerate(dlead_grid):
                                    if (not lead_had) or abs(dl) < 1e-12:
                                        accum(M_nd_dlead[ip, ie, idl], x, sp)
                                    else:
                                        xw = (1.0 - dl) * x
                                        xw[ilead] += dl
                                        accum(M_nd_dlead[ip, ie, idl], xw, sp)
                        print(f"  [kernel {model_name}] top p-Air anchor populated from {cnt_all} bank events ({anchor_bank_path})")
                    else:
                        use_bank = False

            if not use_bank:
              for ev in gen(n_use):
                fs = ev.final_state()
                sp = pid_to_species(fs.pid)
                valid = (sp >= 0) & (fs.en > 0.0)
                if not np.any(valid):
                    continue
                sp = sp[valid]
                en = fs.en[valid]
                eta = fs.eta[valid]
                x = en / e_lab
                sx = float(np.sum(x))
                if sx <= 0:
                    continue
                x = x / sx  # exact simplex normalization

                kel = float(np.max(x))
                fin = np.isfinite(eta) & (en > 0.5)
                dgap = float(np.max(np.diff(np.sort(eta[fin])))) if np.sum(fin) >= 2 else 0.0
                # Scale gap cut mildly with beam rapidity so low-E anchors keep physical diffraction
                gap_cut = min(4.0, 0.35 * np.log(2.0 * e_lab / 0.938))
                is_d = (kel > 0.90) or (dgap > gap_cut)

                accum(M_all[ip, ie], x, sp)
                cnt_all += 1
                if is_d:
                    accum(M_diff[ip, ie], x, sp)
                    cnt_diff += 1
                else:
                    accum(M_nd[ip, ie], x, sp)
                    cnt_nd += 1
                    # Tabulate ND power-law & leading-hadron boost directly at each anchor
                    lnx = np.log(np.maximum(x, 1e-300))
                    mx = np.max(lnx)
                    for ig, gval in enumerate(gamma_grid):
                        if abs(gval - 1.0) < 1e-12:
                            accum(M_nd_gamma[ip, ie, ig], x, sp)
                        else:
                            w = np.exp(gval * (lnx - mx))
                            w /= np.sum(w)
                            accum(M_nd_gamma[ip, ie, ig], w, sp)
                    ilead = int(np.argmax(x))
                    lead_had = sp[ilead] != 5
                    for idl, dl in enumerate(dlead_grid):
                        if (not lead_had) or abs(dl) < 1e-12:
                            accum(M_nd_dlead[ip, ie, idl], x, sp)
                        else:
                            xw = (1.0 - dl) * x
                            xw[ilead] += dl
                            accum(M_nd_dlead[ip, ie, idl], xw, sp)

            if cnt_all > 0:
                M_all[ip, ie] /= cnt_all
                f_diff[ip, ie] = cnt_diff / cnt_all
            if cnt_diff > 0:
                M_diff[ip, ie] /= cnt_diff
            else:
                M_diff[ip, ie] = M_all[ip, ie]
            if cnt_nd > 0:
                M_nd[ip, ie] /= cnt_nd
                M_nd_gamma[ip, ie] /= cnt_nd
                M_nd_dlead[ip, ie] /= cnt_nd
            else:
                M_nd[ip, ie] = M_all[ip, ie]

    dt = time.time() - t0
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    np.savez_compressed(
        out_path,
        model=model_name,
        anchor_log10_e=ANCHOR_LOG10_E,
        logx_edges=logx_edges,
        gamma_grid=gamma_grid,
        dlead_grid=dlead_grid,
        sigma_mb=sigma_mb,
        f_diff=f_diff,
        M_all=M_all,
        M_diff=M_diff,
        M_nd=M_nd,
        M_nd_gamma=M_nd_gamma,
        M_nd_dlead=M_nd_dlead,
    )
    print(f"[kernel {model_name}] tabulated in {dt:.1f}s -> {out_path} | sigma_pAir(97TeV)={sigma_mb[0,-1]:.1f} mb, sigma_piAir(97TeV)={sigma_mb[1,-1]:.1f} mb")


def ramp_factor(e_gev: np.ndarray, e_thr_ev: float) -> np.ndarray:
    """Logarithmic energy ramp F(E) from Blazek et al. 2601.12422 Eqs. (1)-(2), F(E0)=1."""
    if e_thr_ev <= 0.0:
        return np.ones_like(e_gev, dtype=np.float64)
    e_thr_gev = e_thr_ev * 1e-9
    val = np.log10(np.maximum(e_gev, e_thr_gev) / e_thr_gev) / np.log10(E0_GEV / e_thr_gev)
    return np.where(e_gev > e_thr_gev, np.clip(val, 0.0, 1.2), 0.0)


class CascadeSolver1D:
    """
    Deterministic energy-conserving 1D atmospheric hadronic-EM cascade ODE solver.
    Uses exact exponential-integrator treatment of stiff decay+interaction losses
    and Greisen EM sub-shower superposition for X_max.
    """

    def __init__(self, kernel_npz: str, n_e: int = 200, dx: float = 1.0):
        with np.load(kernel_npz) as k:
            self.model = str(k["model"])
            self.anch = k["anchor_log10_e"].astype(np.float64)
            self.logx_edges = k["logx_edges"].astype(np.float64)
            self.logx_centers = 0.5 * (self.logx_edges[:-1] + self.logx_edges[1:])
            self.gamma_grid = k["gamma_grid"].astype(np.float64)
            self.dlead_grid = k["dlead_grid"].astype(np.float64)
            self.sigma_mb = k["sigma_mb"].astype(np.float64)
            self.f_diff = k["f_diff"].astype(np.float64)
            self.M_all = k["M_all"].astype(np.float64)
            self.M_diff = k["M_diff"].astype(np.float64)
            self.M_nd = k["M_nd"].astype(np.float64)
            self.M_nd_gamma = k["M_nd_gamma"].astype(np.float64)
            self.M_nd_dlead = k["M_nd_dlead"].astype(np.float64)

        self.n_e = n_e
        self.dx = dx
        self.l10e_min = -0.5  # 0.316 GeV (covers CONEX 0.3 GeV muon threshold cleanly)
        self.l10e_max = 9.7   # 10^18.7 eV
        self.l10e_grid = np.linspace(self.l10e_min, self.l10e_max, n_e)
        self.e_grid = 10.0 ** self.l10e_grid
        self.dl10e = float(self.l10e_grid[1] - self.l10e_grid[0])

        # Depth grid X in [0, X_GROUND] (Auger theta=55 deg ground = 1525.5 g/cm^2)
        self.x_max_depth = X_GROUND
        self.n_x = int(round(self.x_max_depth / dx)) + 1
        self.x_grid = np.linspace(0.0, self.x_max_depth, self.n_x)
        self.dx = float(self.x_grid[1] - self.x_grid[0])

        # Map 5 tracked hadronic species -> 3 tabulated projectile types:
        # 0(N)->0(p), 1(pi+-)->1(pi+), 2(K+-)->2(K+), 3(K_L)->2(K+), 4(K_S)->2(K+)
        self.sp_to_proj = [0, 1, 2, 2, 2]

    def _build_transfer_matrices(
        self,
        df_diff: float = 0.0,
        gamma_nd: float = 1.0,
        delta_lead: float = 0.0,
        eps_swap: float = 0.0,
        eps_swap_pi: float = 0.0,
        e_thr_ev: float = 1e15,
        e_thr_pi_ev: float = 1e12,
        first_only: bool = False,
        only_protons: bool = False,
    ):
        """
        Build interpolated energy-transfer matrices T[sp_in, sp_out, j_in, i_out]
        on the N_E log-energy grid, conserving sum_{sp_out, i_out} T = 1 to <1e-14.
        """
        n_e = self.n_e
        # Interpolate cross sections sigma_mb(proj, E) -> lambda(sp, E) [g/cm^2]
        lam = np.zeros((5, n_e), dtype=np.float64)
        for sp in range(5):
            ip = self.sp_to_proj[sp]
            sig = np.interp(self.l10e_grid, self.anch, self.sigma_mb[ip])
            lam[sp] = MB_TO_G_CM2 / np.maximum(sig, 1.0)

        # Ramp strength at every grid energy
        if first_only:
            r_vec = np.zeros(n_e, dtype=np.float64)
            r_vec[-1] = 1.0  # ONLY primary bin E_0
        else:
            r_vec = ramp_factor(self.e_grid, e_thr_ev)

        # Interpolate anchor spectra M(proj, anchor_e, sp_out, logx_bin) -> grid
        # T[proj, sp_out, j_in, i_out]
        T_proj = np.zeros((3, 6, n_e, n_e), dtype=np.float64)

        for ip in range(3):
            for j in range(n_e):
                l10ej = self.l10e_grid[j]
                # Linear interpolation weight between anchors
                if l10ej <= self.anch[0]:
                    ia0, ia1, wa = 0, 0, 0.0
                elif l10ej >= self.anch[-1]:
                    ia0, ia1, wa = len(self.anch) - 1, len(self.anch) - 1, 0.0
                else:
                    ia1 = int(np.searchsorted(self.anch, l10ej))
                    ia0 = ia1 - 1
                    wa = float((l10ej - self.anch[ia0]) / (self.anch[ia1] - self.anch[ia0]))

                def interp_anch(arr):
                    return (1.0 - wa) * arr[ip, ia0] + wa * arr[ip, ia1]

                rf = float(r_vec[j]) if (not only_protons or ip == 0) else 0.0
                fd0 = float((1.0 - wa) * self.f_diff[ip, ia0] + wa * self.f_diff[ip, ia1])
                fd_eff = np.clip(fd0 + rf * df_diff, 0.0, 0.95)

                md = interp_anch(self.M_diff)
                # Choose ND kernel (either baseline, gamma-hardened, or delta_lead-boosted)
                gam_eff = 1.0 + rf * (gamma_nd - 1.0)
                dl_eff = rf * delta_lead

                if abs(gam_eff - 1.0) > 1e-12:
                    g_cl = np.clip(gam_eff, self.gamma_grid[0], self.gamma_grid[-1])
                    ig1 = int(np.searchsorted(self.gamma_grid, g_cl))
                    ig1 = min(max(ig1, 1), len(self.gamma_grid) - 1)
                    ig0 = ig1 - 1
                    wg = float((g_cl - self.gamma_grid[ig0]) / (self.gamma_grid[ig1] - self.gamma_grid[ig0]))
                    mnd = (1.0 - wg) * interp_anch(self.M_nd_gamma[:, :, ig0]) + wg * interp_anch(self.M_nd_gamma[:, :, ig1])
                elif abs(dl_eff) > 1e-12:
                    d_cl = np.clip(dl_eff, self.dlead_grid[0], self.dlead_grid[-1])
                    id1 = int(np.searchsorted(self.dlead_grid, d_cl))
                    id1 = min(max(id1, 1), len(self.dlead_grid) - 1)
                    id0 = id1 - 1
                    wd = float((d_cl - self.dlead_grid[id0]) / (self.dlead_grid[id1] - self.dlead_grid[id0]))
                    mnd = (1.0 - wd) * interp_anch(self.M_nd_dlead[:, :, id0]) + wd * interp_anch(self.M_nd_dlead[:, :, id1])
                else:
                    mnd = interp_anch(self.M_nd)

                # Combine Diff and ND
                M_x = fd_eff * md + (1.0 - fd_eff) * mnd  # shape (6, n_x)

                # Apply EM -> pi+- swap (M3): global eps_swap (all projectiles) + pi/K-Air specific eps_swap_pi
                es_eff = rf * eps_swap
                if ip in (1, 2) and eps_swap_pi > 1e-12:
                    rf_pi = float(ramp_factor(np.array([self.e_grid[j]]), e_thr_pi_ev)[0])
                    es_eff = min(0.95, es_eff + rf_pi * eps_swap_pi)
                if es_eff > 1e-12:
                    d_em = es_eff * M_x[5]
                    M_x = M_x.copy()
                    M_x[5] -= d_em
                    M_x[1] += d_em

                # Rebin from log10(x) centers -> target energy bins i <= j (l10e_i = l10ej + log10(x))
                l10_out = l10ej + self.logx_centers
                # Exact linear deposition onto grid bins (conserving total energy!)
                pos = (l10_out - self.l10e_min) / self.dl10e
                i_lo = np.floor(pos).astype(np.int64)
                frac = pos - i_lo
                # Particles below l10e_min deposited into bin 0 (energy accounting), above j into j
                for s_out in range(6):
                    vals = M_x[s_out]
                    nz = vals > 0.0
                    if not np.any(nz):
                        continue
                    v = vals[nz]
                    il = i_lo[nz]
                    fr = frac[nz]
                    # Clamp to [0, j]
                    il_c = np.clip(il, 0, j)
                    ih_c = np.clip(il + 1, 0, j)
                    np.add.at(T_proj[ip, s_out, j], il_c, v * (1.0 - fr))
                    np.add.at(T_proj[ip, s_out, j], ih_c, v * fr)

                # Normalize exact sum_{s_out, i} = 1.0 (handles any sub-0.01% rounding)
                tot_j = float(np.sum(T_proj[ip, :, j, :]))
                if tot_j > 0.0:
                    T_proj[ip, :, j, :] /= tot_j

        return lam, T_proj

    def solve(
        self,
        df_diff: float = 0.0,
        gamma_nd: float = 1.0,
        delta_lead: float = 0.0,
        eps_swap: float = 0.0,
        eps_swap_pi: float = 0.0,
        e_thr_ev: float = 1e15,
        e_thr_pi_ev: float = 1e12,
        first_only: bool = False,
        only_protons: bool = False,
    ):
        """
        Integrate 1D coupled cascade equations from X = 0 to X_GROUND = 1525.5 g/cm^2
        for a single primary proton of energy E_0 = 10^18.7 eV at theta = 55 deg.
        Returns X_max, N_mu(ground, E_mu > 0.35 / 1.0 GeV), alpha_had(g=1), energy conservation error,
        and full longitudinal profile N_e(X).
        """
        lam, T_proj = self._build_transfer_matrices(
            df_diff=df_diff, gamma_nd=gamma_nd, delta_lead=delta_lead,
            eps_swap=eps_swap, eps_swap_pi=eps_swap_pi, e_thr_ev=e_thr_ev,
            e_thr_pi_ev=e_thr_pi_ev, first_only=first_only, only_protons=only_protons,
        )
        n_e = self.n_e
        dx = self.dx

        # State W[sp, i]: energy [GeV] in hadronic species sp in energy bin i
        W = np.zeros((5, n_e), dtype=np.float64)
        W[0, -1] = E0_GEV  # 1 primary proton at E_0

        # Muon energy-weighted spectrum W_mu[i] [GeV] tracked for muon decay + dE/dX loss
        W_mu = np.zeros(n_e, dtype=np.float64)
        # EM energy injection S_EM[ix, i] [GeV deposited in step ix at parent pi0/EM energy bin i]
        S_EM = np.zeros((self.n_x, n_e), dtype=np.float64)

        # First-generation alpha_had from exact primary bin T_proj[0]
        alpha_had_g1 = float(np.sum(T_proj[0, :5, -1, :]))

        e_decayed_non_mu = 0.0
        e_em_total = 0.0

        # Step through slant depth using midpoint / exponential integrator for stiff decay+interaction
        for ix in range(self.n_x - 1):
            x_mid = self.x_grid[ix] + 0.5 * dx
            # Interaction + decay rates [1 / (g/cm^2)]
            rate_int = 1.0 / lam  # (5, n_e)
            rate_dec = np.zeros((5, n_e), dtype=np.float64)
            for sp in range(1, 5):
                rate_dec[sp] = EPS_DEC[sp] / (self.e_grid * max(x_mid, 0.25 * dx))
            rate_tot = rate_int + rate_dec

            # Exact fraction lost from each bin during step dx: 1 - exp(-rate_tot * dx)
            # Split cleanly into interaction fraction and decay fraction
            f_surv = np.exp(-rate_tot * dx)
            f_loss = 1.0 - f_surv
            safe_rt = np.where(rate_tot > 0.0, rate_tot, 1.0)
            w_int = W * f_loss * (rate_int / safe_rt)   # energy undergoing hadronic interaction
            w_dec = W * f_loss * (rate_dec / safe_rt)   # energy undergoing weak decay

            # Remaining untransformed energy
            W_next = W * f_surv

            # Secondary production from hadronic interactions (matrix-vector product)
            for sp_in in range(5):
                ip = self.sp_to_proj[sp_in]
                wi = w_int[sp_in]
                if np.sum(wi) <= 0.0:
                    continue
                # Hadronic secondaries
                for sp_out in range(5):
                    W_next[sp_out] += wi @ T_proj[ip, sp_out]
                # EM secondaries
                em_dep = wi @ T_proj[ip, 5]
                S_EM[ix] += em_dep
                e_em_total += float(np.sum(em_dep))

            # Weak decays of pi+-, K+-, K_L, K_S:
            # 1) pi+- -> mu nu (100% BR; <E_mu/E_pi> = 0.787 -> shift down by log10(0.787) = -0.104)
            # 2) K+- -> mu nu (63.5%, <E_mu/E_K>=0.52) + pi+- pi0 (20.7%) + 3pi (7.3%) + semileptonic (8.5%)
            # 3) K_L -> pi e nu (40.5%), pi mu nu (27.0%), 3pi0 (19.5%), pi+ pi- pi0 (12.5%)
            # 4) K_S -> pi+ pi- (69.2%), pi0 pi0 (30.7%)
            def deposit_shifted(target_arr, src_w, shift_l10, weight_frac):
                if np.sum(src_w) <= 0.0:
                    return
                pos = (self.l10e_grid + shift_l10 - self.l10e_min) / self.dl10e
                il = np.clip(np.floor(pos).astype(np.int64), 0, n_e - 1)
                ih = np.clip(il + 1, 0, n_e - 1)
                # Guard pos < 0 so sub-threshold decay products deposit cleanly into bin 0 (no fr > 0 leakage into bin 1)
                fr = np.where(pos < 0.0, 0.0, np.clip(pos - np.floor(pos), 0.0, 1.0))
                v = src_w * weight_frac
                np.add.at(target_arr, il, v * (1.0 - fr))
                np.add.at(target_arr, ih, v * fr)

            # pi+- decays -> mu + nu
            deposit_shifted(W_mu, w_dec[1], np.log10(0.787), 0.787)
            e_decayed_non_mu += float(np.sum(w_dec[1])) * (1.0 - 0.787)

            # K+- decays
            deposit_shifted(W_mu, w_dec[2], np.log10(0.52), 0.635 * 0.52 + 0.034 * 0.35)
            deposit_shifted(W_next[1], w_dec[2], np.log10(0.48), 0.207 * 0.50 + 0.056 * 0.90)
            deposit_shifted(S_EM[ix], w_dec[2], np.log10(0.48), 0.207 * 0.50 + 0.017 * 0.65)
            e_em_total += float(np.sum(w_dec[2])) * (0.207 * 0.50 + 0.017 * 0.65)
            e_decayed_non_mu += float(np.sum(w_dec[2])) * (1.0 - (0.635 * 0.52 + 0.034 * 0.35 + 0.207 + 0.056 * 0.90 + 0.017 * 0.65))

            # K_L decays
            deposit_shifted(W_mu, w_dec[3], np.log10(0.35), 0.270 * 0.35)
            deposit_shifted(W_next[1], w_dec[3], np.log10(0.35), 0.270 * 0.35 + 0.405 * 0.35 + 0.125 * 0.67)
            deposit_shifted(S_EM[ix], w_dec[3], np.log10(0.33), 0.195 + 0.125 * 0.33 + 0.405 * 0.33)
            e_em_total += float(np.sum(w_dec[3])) * (0.195 + 0.125 * 0.33 + 0.405 * 0.33)
            e_decayed_non_mu += float(np.sum(w_dec[3])) * (1.0 - (0.270 * 0.70 + 0.405 * 0.68 + 0.125 + 0.195))

            # K_S decays -> 69.2% pi+pi- + 30.7% pi0pi0
            deposit_shifted(W_next[1], w_dec[4], np.log10(0.50), 0.692)
            deposit_shifted(S_EM[ix], w_dec[4], np.log10(0.50), 0.307)
            e_em_total += float(np.sum(w_dec[4])) * 0.307
            e_decayed_non_mu += float(np.sum(w_dec[4])) * 0.001

            # Muon survival against weak decay + continuous ionization loss dE/dX along step dx
            mu_surv = np.exp(-EPS_MU * dx / (self.e_grid * max(x_mid, 0.25 * dx)))
            e_decayed_non_mu += float(np.sum(W_mu * (1.0 - mu_surv)))
            W_mu_surv = W_mu * mu_surv
            # Continuous energy loss: E -> E_new = E - DEDX_MU * dx; conserve muon number N_i = W_i / E_i
            e_new = self.e_grid - DEDX_MU * dx
            alive = (e_new > 10.0 ** self.l10e_min) & (W_mu_surv > 0.0)
            W_mu_next = np.zeros_like(W_mu)
            if np.any(alive):
                n_alive = W_mu_surv[alive] / self.e_grid[alive]
                w_after = n_alive * e_new[alive]
                e_decayed_non_mu += float(np.sum(W_mu_surv[alive] - w_after))
                pos_m = (np.log10(e_new[alive]) - self.l10e_min) / self.dl10e
                il_m = np.clip(np.floor(pos_m).astype(np.int64), 0, n_e - 1)
                ih_m = np.clip(il_m + 1, 0, n_e - 1)
                fr_m = np.clip(pos_m - np.floor(pos_m), 0.0, 1.0)
                np.add.at(W_mu_next, il_m, w_after * (1.0 - fr_m))
                np.add.at(W_mu_next, ih_m, w_after * fr_m)
            e_decayed_non_mu += float(np.sum(W_mu_surv[~alive]))
            W_mu = W_mu_next

            W = W_next

        # Total energy accounting check
        e_final_tot = float(np.sum(W) + np.sum(W_mu) + e_em_total + e_decayed_non_mu)
        e_cons_rel_err = abs(e_final_tot - E0_GEV) / E0_GEV

        # Ground muon count at exact X_GROUND = 1525.5 g/cm^2 (CONEX 0.3 GeV and 1.0 GeV thresholds)
        mask_mu = self.e_grid >= 0.35
        n_mu_ground = float(np.sum(W_mu[mask_mu] / self.e_grid[mask_mu]))
        mask_mu_1gev = self.e_grid >= 1.0
        n_mu_1gev = float(np.sum(W_mu[mask_mu_1gev] / self.e_grid[mask_mu_1gev]))

        # Compute full longitudinal EM profile N_e(X) via exact Greisen superposition
        x_eval = np.arange(550.0, 1050.0 + 1e-9, 2.0)  # 2 g/cm^2 evaluation mesh covering all proton X_max
        n_e_prof = np.zeros_like(x_eval)

        # Vectorize over energy bins E_i > 2*XI_CE
        valid_e = self.e_grid > 0.5
        e_phot = 0.5 * self.e_grid[valid_e]
        beta0 = np.log(e_phot / XI_CE)  # shape (n_ev,)
        # Number of photons injected at (ix, i): 2 * S_EM / E_i
        n_phot_mat = 2.0 * S_EM[:, valid_e] / self.e_grid[valid_e][None, :]  # (n_x, n_ev)

        # Evaluate Greisen kernel on (ix_eval, ix_src) with coarse source binning (every 5 g/cm^2 -> exact to <0.02 g/cm^2)
        # Actually use exact source depths aggregated in steps of max(dx, 2.0) g/cm^2
        stride = max(1, int(round(2.0 / dx)))
        n_src = (self.n_x - 1) // stride
        n_phot_b = n_phot_mat[: n_src * stride].reshape(n_src, stride, -1).sum(axis=1)
        x_src = self.x_grid[: n_src * stride].reshape(n_src, stride).mean(axis=1) + 0.5 * dx

        for k_eval, xv in enumerate(x_eval):
            dt_vec = (xv - x_src) / LAMBDA_R
            m_pos = dt_vec > 0.05
            if not np.any(m_pos):
                continue
            t = dt_vec[m_pos][:, None]            # (ns, 1)
            b = beta0[None, :]                    # (1, nv)
            s_age = 3.0 * t / (t + 2.0 * b)
            # Greisen formula: valid for s_age > 0
            log_ne = t * (1.0 - 1.5 * np.log(s_age))
            # Clip overflow/underflow
            ne_kern = (0.31 / np.sqrt(b)) * np.exp(np.clip(log_ne, -60.0, 60.0))
            n_e_prof[k_eval] = float(np.sum(n_phot_b[m_pos] * ne_kern))

        # Parabolic sub-grid interpolation for exact X_max
        ipk = int(np.argmax(n_e_prof))
        if 0 < ipk < len(x_eval) - 1:
            y0, y1, y2 = n_e_prof[ipk - 1], n_e_prof[ipk], n_e_prof[ipk + 1]
            denom = (y0 - 2.0 * y1 + y2)
            shift = 0.5 * (y0 - y2) / denom if abs(denom) > 0 else 0.0
            xmax = float(x_eval[ipk] + shift * (x_eval[1] - x_eval[0]))
        else:
            xmax = float(x_eval[ipk])

        return {
            "Xmax": xmax,
            "N_mu": n_mu_ground,
            "ln_Nmu": float(np.log(max(n_mu_ground, 1.0))),
            "ln_Nmu_1GeV": float(np.log(max(n_mu_1gev, 1.0))),
            "alpha_had_g1": alpha_had_g1,
            "e_cons_rel_err": e_cons_rel_err,
            "N_e_max": float(n_e_prof[ipk]),
        }


def run_all_cascade_studies(kernel_dir: str, def_json_path: str, out_json: str):
    """Run baseline calibration, grid/step convergence, and deformation propagation."""
    res = {"baselines": {}, "convergence": {}, "deformations": {}}

    # 1. Baseline calibration across all available tabulated models (N_E=200, dx=1.0)
    auger_ref = {
        "EposLHCR":   (807.27, 16.7068),
        "EposLHC":    (789.69, 16.5577),
        "QGSJetIII":  (787.11, 16.4865),
        "QGSJetII04": (775.32, 16.4828),
        "Sibyll23e":  (800.07, 16.5332),
        "Sibyll23d":  (799.45, 16.5522),
    }
    print("=== 1D Cascade Baseline Calibration (N_E=200, dX=1.0 g/cm^2) ===")
    required_models = ["EposLHCR", "EposLHC", "QGSJetII04", "Sibyll23e", "Sibyll23d"]
    for m in required_models:
        kp = os.path.join(kernel_dir, f"kernel_{m}.npz")
        if not os.path.exists(kp):
            raise FileNotFoundError(f"Required cascade kernel not found: {kp}")
        sol = CascadeSolver1D(kp, n_e=200, dx=1.0).solve()
        ref_x, ref_mu = auger_ref[m]
        sol["auger_Xmax"] = ref_x
        sol["auger_ln_Nmu"] = ref_mu
        sol["diff_Xmax"] = sol["Xmax"] - ref_x
        sol["diff_ln_Nmu"] = sol["ln_Nmu"] - ref_mu
        res["baselines"][m] = sol
        print(
            f"  {m:12s}: CE Xmax={sol['Xmax']:6.2f} (Auger {ref_x:6.2f}, diff={sol['diff_Xmax']:+5.2f}) | "
            f"CE lnNmu={sol['ln_Nmu']:6.3f} (Auger {ref_mu:6.3f}, diff={sol['diff_ln_Nmu']:+5.3f}) | "
            f"e_err={sol['e_cons_rel_err']:.2e}"
        )

    # 2. Explicit Grid & Depth-Step Convergence Table on Sibyll23d (N_E in {100, 200, 400}, dX in {2.0, 1.0, 0.5})
    kp_sib = os.path.join(kernel_dir, "kernel_Sibyll23d.npz")
    if os.path.exists(kp_sib):
        print("\n=== 1D Cascade Numerical Convergence (Sibyll23d: N_E and dX) ===")
        conv_rows = []
        for n_e, dx in [(100, 1.0), (200, 1.0), (400, 1.0), (200, 2.0), (200, 0.5)]:
            s0 = CascadeSolver1D(kp_sib, n_e=n_e, dx=dx).solve()
            s1 = CascadeSolver1D(kp_sib, n_e=n_e, dx=dx).solve(df_diff=0.20, delta_lead=0.15, e_thr_ev=1e15)
            dX = s1["Xmax"] - s0["Xmax"]
            dlnN = s1["ln_Nmu"] - s0["ln_Nmu"]
            dlna = np.log(s1["alpha_had_g1"] / s0["alpha_had_g1"])
            gmod = dlnN / dlna if abs(dlna) > 1e-9 else float("nan")
            row = {
                "N_E": n_e, "dX": dx,
                "Xmax_base": s0["Xmax"], "lnNmu_base": s0["ln_Nmu"],
                "dXmax_def": dX, "dlnNmu_def": dlnN, "g_mod_def": gmod,
                "e_cons_err": s0["e_cons_rel_err"],
            }
            conv_rows.append(row)
            print(
                f"  N_E={n_e:3d}, dX={dx:3.1f}: Xmax={s0['Xmax']:7.3f}, lnNmu={s0['ln_Nmu']:7.4f} | "
                f"Def dXmax={dX:+6.3f}, dlnNmu={dlnN:+7.4f}, g_mod={gmod:5.2f} | err={s0['e_cons_rel_err']:.2e}"
            )
        res["convergence"]["Sibyll23d"] = conv_rows

    # 3. Propagate Auger-best-fit deformations through multi-generation cascade on Sibyll23d, QGSJetII04, EposLHC
    if not os.path.exists(def_json_path):
        raise FileNotFoundError(f"Required deformations summary not found: {def_json_path}")
    with open(def_json_path) as f:
        def_data = json.load(f)
    for m in ["Sibyll23d", "QGSJetII04", "EposLHC"]:
        kp = os.path.join(kernel_dir, f"kernel_{m}.npz")
        if not os.path.exists(kp):
            raise FileNotFoundError(f"Required cascade kernel not found: {kp}")
        solver = CascadeSolver1D(kp, n_e=200, dx=1.0)
        b0 = solver.solve()
        m_out = {"base": b0, "scenarios": {}}

        # Pull best-fit parameters from deformations_summary.json
        md = def_data["models"][m]
        pm = md["pure_mechanisms"]
        jm = md["joint_mechanisms"]
        p_diff = pm["M1a_pure_diff"]["best_corr_sc"]["param"]
        p_gam_raw = pm["M2a_pure_ND_gamma"]["best_corr_sc"]["param"]
        # Use exact best-fit gamma_nd whenever > 1.01 (EposLHC 1.108, QGSJetII04 1.566);
        # for Sibyll23d where pure best-fit is 1.000, evaluate gamma=1.15 as an illustrative probe.
        p_gam_use = p_gam_raw if p_gam_raw > 1.01 else 1.15
        p_dl = pm["M2b_pure_ND_lead"]["best_corr_sc"]["param"]
        j2a = jm["M1a_plus_M2a"]["best_params"]
        j2b = jm["M1a_plus_M2b"]["best_params"]

        scenarios = [
            ("M1_diff_ramp1e15",         dict(df_diff=p_diff, e_thr_ev=1e15)),
            ("M1_diff_ramp1e14",         dict(df_diff=p_diff, e_thr_ev=1e14)),
            ("M1_diff_ramp1e16",         dict(df_diff=p_diff, e_thr_ev=1e16)),
            ("M1_diff_scaleinv",         dict(df_diff=p_diff, e_thr_ev=0.0)),
            ("M1_diff_g1_only",          dict(df_diff=p_diff, first_only=True)),
            ("M1_diff_piM3_20pct",       dict(df_diff=p_diff, eps_swap_pi=0.20, e_thr_ev=1e15, e_thr_pi_ev=1e12)),
            ("M1_diff_piM3_25pct",       dict(df_diff=p_diff, eps_swap_pi=0.25, e_thr_ev=1e15, e_thr_pi_ev=1e12)),
            ("M2a_ND_gamma_ramp1e15",    dict(gamma_nd=p_gam_use, e_thr_ev=1e15)),
            ("M2b_ND_lead_ramp1e15",     dict(delta_lead=p_dl, e_thr_ev=1e15)),
            ("M2b_ND_lead_ramp1e14",     dict(delta_lead=p_dl, e_thr_ev=1e14)),
            ("M2b_ND_lead_ramp1e16",     dict(delta_lead=p_dl, e_thr_ev=1e16)),
            ("M2b_ND_lead_g1_only",      dict(delta_lead=p_dl, first_only=True)),
            ("M3_swap15_ramp1e15",       dict(eps_swap=0.15, e_thr_ev=1e15)),
            ("Joint_M1_M2a_ramp1e15",    dict(df_diff=j2a["df_diff"], gamma_nd=j2a["gamma_nd"], e_thr_ev=1e15)),
            ("Joint_M1_M2a_ramp1e14",    dict(df_diff=j2a["df_diff"], gamma_nd=j2a["gamma_nd"], e_thr_ev=1e14)),
            ("Joint_M1_M2a_ramp1e16",    dict(df_diff=j2a["df_diff"], gamma_nd=j2a["gamma_nd"], e_thr_ev=1e16)),
            ("Joint_M1_M2a_scaleinv",    dict(df_diff=j2a["df_diff"], gamma_nd=j2a["gamma_nd"], e_thr_ev=0.0)),
            ("Joint_M1_M2a_g1_only",     dict(df_diff=j2a["df_diff"], gamma_nd=j2a["gamma_nd"], first_only=True)),
            ("Joint_M1_M2a_M3_15pct",    dict(df_diff=j2a["df_diff"], gamma_nd=j2a["gamma_nd"], eps_swap=0.15, e_thr_ev=1e15)),
            ("Joint_M1_M2a_piM3_20pct",  dict(df_diff=j2a["df_diff"], gamma_nd=j2a["gamma_nd"], eps_swap_pi=0.20, e_thr_ev=1e15, e_thr_pi_ev=1e12)),
            ("Joint_M1_M2a_piM3_25pct",  dict(df_diff=j2a["df_diff"], gamma_nd=j2a["gamma_nd"], eps_swap_pi=0.25, e_thr_ev=1e15, e_thr_pi_ev=1e12)),
            ("Joint_M1_M2b_ramp1e15",    dict(df_diff=j2b["df_diff"], delta_lead=j2b["delta_lead"], e_thr_ev=1e15)),
            ("Joint_M1_M2b_g1_only",     dict(df_diff=j2b["df_diff"], delta_lead=j2b["delta_lead"], first_only=True)),
        ]
        print(f"\n=== 1D Cascade Deformation Propagation: {m} ===")
        for sname, kw in scenarios:
            s1 = solver.solve(**kw)
            dX = s1["Xmax"] - b0["Xmax"]
            dlnN = s1["ln_Nmu"] - b0["ln_Nmu"]
            rmu_pct = 100.0 * (np.exp(dlnN) - 1.0)
            dlna = float(np.log(s1["alpha_had_g1"] / b0["alpha_had_g1"]))
            gmod = float(dlnN / dlna) if abs(dlna) > 1e-6 else float("nan")
            m_out["scenarios"][sname] = {
                "params": kw,
                "dXmax": dX,
                "dlnNmu": dlnN,
                "Rmu_pct": rmu_pct,
                "dln_ahad_g1": dlna,
                "g_mod": gmod,
            }
            print(f"  {sname:26s}: dXmax={dX:+6.2f} g/cm2 | R_mu={rmu_pct:+5.1f}% | dln(a_had)={dlna:+.4f} | g_mod={gmod:5.2f}")
        res["deformations"][m] = m_out

    os.makedirs(os.path.dirname(out_json), exist_ok=True)
    with open(out_json, "w") as f:
        json.dump(res, f, indent=2, allow_nan=False)
    print(f"\nSaved {out_json}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tabulate-model", choices=MODEL_NAMES, default=None)
    ap.add_argument("--nev", type=int, default=600)
    ap.add_argument("--seed", type=int, default=201)
    ap.add_argument("--anchor-bank", default=None, help="Optional high-stat p-Air .npz bank (with pid) for top 10^9.7 GeV anchor")
    ap.add_argument("--kernel-dir", default=os.path.join(HERE, "data", "kernels"))
    ap.add_argument("--run-solve", action="store_true")
    ap.add_argument("--def-json", default=os.path.join(HERE, "data", "deformations_summary.json"))
    ap.add_argument("--out-json", default=os.path.join(HERE, "data", "cascade_1d_summary.json"))
    args = ap.parse_args()

    if args.tabulate_model:
        out_p = os.path.join(args.kernel_dir, f"kernel_{args.tabulate_model}.npz")
        tabulate_model_kernels(args.tabulate_model, args.nev, args.seed, out_p, anchor_bank_path=args.anchor_bank)
    if args.run_solve:
        run_all_cascade_studies(args.kernel_dir, args.def_json, args.out_json)


if __name__ == "__main__":
    main()
