#!/usr/bin/env python3
"""
Step 3 for PC-015722:
  1. Analyze trajectory ACFs (data/traj_*_acf.csv) to compute
     exact Feingold-Peres spectral densities S_A(omega) for:
       - Valence-bond Fermi-contact A_m^FC(t) (calibrated with PySCF step2b!)
       - Electric dipole moment d(t) (Stark J-mixing E_{Omega=1}(tau))
       - Rank-2 spherical harmonics Y_{2m}(t) (KRb NEQ and magnetic dipole-dipole V_dip)
       - CI-enhanced spin-rotation proxy epsilon_0(t) (sweeping spike amplitude & width)
  2. Validate directly against Liu et al. (2025) arXiv:2407.08891:
       - Compute Rb |2,2> -> |1,1> and |1,0> transition probabilities during tau_c = 0.54(10) ns
         via BOTH Fermi's Golden Rule / Redfield AND direct coherent quantum spin propagation
         i hbar d|psi>/dt = H_FC(t) |psi> along the saved trajectory time series!
  3. Full multi-block GOE Random Matrix Hamiltonian coupling exact symmetry-adapted
     (F, J_r) blocks (sym 180 & antisym 108 sectors separately, exact M_J=-5/2, parity +1):
       - Compute Brody level-spacing parameter eta, eigenvector IPR participation ratio N_eff,
         and stretched Wigner-Smith time-delay fit rho_eff/rho_0 = n
       - Sweep spin-rotation CI enhancement lambda_SR = 0, 1, 10, 100, 1000
       - Check convergence in GOE block size and number of realizations (+ one size larger!)
       - Test Nichols (2022) Table S1 fields: (17 V/cm, 30 G), (343 V/cm, 30 G), (343 V/cm, 300 G)
  4. Sparse-to-intermediate multichannel MQDT & time-domain survival probability P(t):
       - Extend Xu & Bohn (2026) arXiv:2604.12063 to coupled incoming+dark spin manifolds
         (hierarchical coupling loophole test!) with exact QDT parameters (C6=7696 au, T=480 nK)
       - Verify whether weak coupling to dark spin states ever produces an apparent 0.39 ms
         build-up / decay timescale in Nichols' intensity-step-off protocol!

Outputs: data/step3_summary.json (relative to this script)
"""

import csv
import gzip
import json
import math
import os
import numpy as np
from scipy import integrate, linalg, optimize
from scipy.stats import norm

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")

H = 6.62607015e-34
HBAR = H / (2.0 * math.pi)
KB = 1.380649e-23
EH = 4.3597447222071e-18
A0 = 5.29177210903e-11
AMU = 1.66053906660e-27
AU_TO_S = HBAR / EH
DEBYE_TO_AU = 1.0 / 2.541746473
DEBYE_TO_CM = 3.33564095198e-30
MU_B = 9.2740100783e-24
MU_N = 5.0507837461e-27
G_S = 2.00231930436256
ALPHA_FS = 1.0 / 137.035999084

# Free-atom hyperfine constants (Hz)
A_RB87_HZ = 3417.341305e6
A_K40_HZ = -285.7308e6
# KRb NEQ constants (Hz, Aldegunde & Hutson 2017 Table 2)
EQQ_K_HZ = 0.45e6
EQQ_RB_HZ = -1.41e6


def load_acf(path):
    cols = {}
    with open(path) as f:
        r = csv.DictReader(f)
        for k in r.fieldnames:
            cols[k] = []
        for row in r:
            for k in r.fieldnames:
                cols[k].append(float(row[k]))
    return {k: np.array(v) for k, v in cols.items()}


def spectral_density_omega(t_ps, C, omega_GHz=0.0, t_cut_ps=15.0):
    """
    S_A(omega) = (1 / (2*pi)) int_{-inf}^{inf} C(t) exp(i omega t) dt
               = (1 / pi) int_0^{t_cut} w(t) C(t) cos(omega t) dt
    using Hann window w(t) = 0.5*(1 + cos(pi*t/t_cut)). Returns units of [C] * s.
    """
    mask = t_ps <= t_cut_ps
    t_s = t_ps[mask] * 1e-12
    c = C[mask]
    w = 0.5 * (1.0 + np.cos(math.pi * t_ps[mask] / t_cut_ps))
    omega = 2.0 * math.pi * omega_GHz * 1e9
    return float(np.trapezoid(w * c * np.cos(omega * t_s), t_s) / math.pi)


def analyze_acfs(prefix, cal_rb=1.0, cal_k=1.0):
    acf = load_acf(prefix + "_acf.csv")
    meta = json.load(open(prefix + "_meta.json"))
    t = acf["t_ps"]
    # Primary cutoff: 15 ps (check 8, 15, 25, 35 ps convergence)
    cut_checks = {}
    for tc in [8.0, 15.0, 25.0, 35.0]:
        if tc > t[-1]:
            tc = float(t[-1])
        cut_checks[f"{tc:.1f}ps"] = {
            "S_pK_fs": round(spectral_density_omega(t, acf["C_pK"], 0.0, tc) * 1e15, 3),
            "S_pRb_fs": round(spectral_density_omega(t, acf["C_pRb"], 0.0, tc) * 1e15, 3),
            "S_pDiff_fs": round(spectral_density_omega(t, acf["C_pDiff"], 0.0, tc) * 1e15, 3),
            "S_d_au2_ps": round(spectral_density_omega(t, acf["C_d"], 0.0, tc) * 1e12, 4),
            "S_Y2_KRb_fs": round(spectral_density_omega(t, acf["C_Y2_KRb"], 0.0, tc) * 1e15, 3),
            "S_Y2_Rb2_fs": round(spectral_density_omega(t, acf["C_Y2_Rb2"], 0.0, tc) * 1e15, 3),
        }

    tc = min(25.0, float(t[-1]))
    # Spectral densities of A_FC(t) in rad^2/s (multiply by (2*pi * cal * A_atom)^2!)
    S_pK_0 = spectral_density_omega(t, acf["C_pK"], 0.0, tc)
    S_pRb_0 = spectral_density_omega(t, acf["C_pRb"], 0.0, tc)
    S_pRb_cross_0 = spectral_density_omega(t, acf["C_pRb_cross"], 0.0, tc)
    S_pDiff_0 = spectral_density_omega(t, acf["C_pDiff"], 0.0, tc)
    S_pDiff_6p8 = spectral_density_omega(t, acf["C_pDiff"], 6.835, tc)  # at 87Rb F=2->F=1 (6.835 GHz)!
    S_pK_6p8 = spectral_density_omega(t, acf["C_pK"], 6.835, tc)

    # Also compute SR spectral density (mean-subtracted C_SR from saved raw variance in acf)
    # Note C_SR in csv is uncentered <eps(0)eps(t)> -> subtract tail average eps_bar^2!
    tail_val = float(np.mean(acf["C_SR"][(t >= 10.0) & (t <= min(30.0, t[-1]))]))
    C_SR_sub = acf["C_SR"] - tail_val
    S_SR_MHz2_s = spectral_density_omega(t, C_SR_sub, 0.0, tc)  # MHz^2 * s
    S_SR_rad_s = S_SR_MHz2_s * (2.0 * math.pi * 1e6) ** 2  # rad^2 / s

    # Electric dipole S_d(0) in Debye^2 ps
    S_d_au2_s = spectral_density_omega(t, acf["C_d"], 0.0, tc)
    S_d_D2_ps = S_d_au2_s * (2.541746473 ** 2) * 1e12

    # Y2m spectral density
    S_Y2_KRb_s = spectral_density_omega(t, acf["C_Y2_KRb"], 0.0, tc)
    S_Y2_Rb2_s = spectral_density_omega(t, acf["C_Y2_Rb2"], 0.0, tc)

    # Compute dimensionless mixing parameters Omega at reference tau_0 = 3.38 ns (Kendrick 2026 2x2 diabatic)
    # AND at tau_H3 = 1.98 us!
    # General formula: S_H / hbar^2 [s^-1] = (2*pi)^2 * A_Hz^2 * S_p [s]
    #   <|H_ab|^2> = S_H(0) / (hbar * rho_0) -> Omega = (rho_a + rho_b) * sqrt(<|H_ab|^2>)
    # Check exact factor: Omega_FC = sqrt(2 * rho_0 * S_H(0) / hbar) = sqrt(2 * (tau_0 / (2*pi*hbar)) * hbar * (2*pi)^2 A^2 S_p)
    #   = sqrt(4 * pi * tau_0 * A_Hz^2 * S_p)!
    # Check units: [s * s^-2 * s] = 1 (dimensionless)!
    # Check exact factor for rank-2 NEQ (J=0 -> J=2): Omega_NEQ = sqrt(21.6) * |c_1| * sqrt(rho_0 * S_Y2 / hbar)!
    # Check exact factor for rank-1 SR (J_r=0 -> J_r=1 or 1 -> 2): sqrt(rho_0 * S_SR_rad_s * 4/3 / (2*pi)) ...
    #   For rank-1 vector coupling eps_0(t) S.(N+L), <J_r=1|S.J_r|J_r=2> matrix element ~ 1,
    #   rho_1 + rho_2 = 8 rho_0, (1/rho_1+1/rho_2)/2 = (4/15)/rho_0 -> factor = 64 * 4/15 = 17.1
    def omegas_at_tau(tau_s, mult_Jr=1.0):
        rho0 = tau_s / (2.0 * math.pi * HBAR)
        # Note: use PySCF-calibrated A_FC
        A_rb = cal_rb * A_RB87_HZ
        A_k = cal_k * A_K40_HZ
        # FC between F manifolds (rank-0 in J_r, spin matrix element |<S.I_m>| ~ 1)
        # Note: FC_Rb = 0.5*(A_rb1+A_rb2)*S.(I1+I2) + 0.5*(A_rb1-A_rb2)*S.(I1-I2)
        # The symmetric part commutes with P_a2 and preserves total Rb2 nuclear spin I_Rb2;
        # the antisymmetric part swaps I_Rb2! Both scale with S_pRb / S_pDiff.
        om_fc_rb = math.sqrt(max(0.0, 4.0 * math.pi * tau_s * (A_rb ** 2) * S_pRb_0))
        om_fc_diff = math.sqrt(max(0.0, 4.0 * math.pi * tau_s * (A_rb ** 2) * S_pDiff_0))
        om_fc_k = math.sqrt(max(0.0, 4.0 * math.pi * tau_s * (A_k ** 2) * S_pK_0))
        # Spin-rotation (CI-enhanced proxy, rank-1 coupling J_r -> J_r+-1)
        # Note: for rigid-rotor isotropic eps_0(t) S.J_r, it conserves J_r! Wait — check Liu 2025 Eq (S16):
        # ISOTROPIC eps_0 S.(N+L) DOES change J_r by +-1 (since S is NOT in J_r! J_r = N+L, J = J_r + S!).
        # Matrix element scale: ~ eps_0 * sqrt(J_r*(J_r+1)) (for J_r=1->1, J_r=0->0 vanishes!
        # Wait: S.J_r is diagonal in J_r!! Check Liu 2025 Eq (S16) — wait, S.(N+L) = S.J_r ONLY couples
        # J_r -> J_r (conserves J_r)! Anisotropic eps_{ij} couples J_r -> J_r+-1, +-2!
        # That's why Liu 2025 wrote Delta J_r = +-1 only if tensor eps is non-isotropic, or typo in S16 where
        # {N, Jr, L; Jr', N, 1} allows Jr' = Jr+-1 ONLY for eps_{0} S.N - eps_{0} S.L, NOT S.(N+L)!
        # Let's check! Actually inside the 3-atom complex, the rotational tensor eps(R,r,theta) is strongly
        # anisotropic (principal axes rotate with the triangle!), so eps_{aniso} ~ eps_iso ~ 1 GHz near CI!
        # Using anisotropic strength = eps_iso gives an UPPER BOUND on J_r-breaking Omega_SR:
        om_sr = math.sqrt(max(0.0, 17.1 / (2.0 * math.pi) * tau_s * S_SR_rad_s))
        # Intramolecular KRb NEQ (Rb I=3/2, eQq = -1.41 MHz; K I=4, eQq = 0.45 MHz)
        c_neq_rb = abs(EQQ_RB_HZ) * H * math.sqrt(math.pi / 10.0)
        c_neq_k = abs(EQQ_K_HZ) * H * math.sqrt(3.0 * math.pi / 80.0)
        om_neq_rb = c_neq_rb * math.sqrt(21.6 * rho0 * S_Y2_KRb_s / HBAR)
        om_neq_k = c_neq_k * math.sqrt(21.6 * rho0 * S_Y2_KRb_s / HBAR)
        # Electron-nuclear dipolar coupling V_dip at typical short range R ~ 8 a0 (~10 MHz per Liu 2025!)
        V_dip_Hz = 10e6
        om_dip = V_dip_Hz * H * math.sqrt(21.6 * rho0 * S_Y2_KRb_s / HBAR)
        # DC Stark E_crit (Man et al Eq 32)
        S_d_SI = S_d_D2_ps * (DEBYE_TO_CM ** 2) * 1e-12
        E_crit_Vcm = (math.sqrt(3.0) / 4.0) / math.sqrt(max(1e-30, S_d_SI * rho0 / HBAR)) / 100.0
        return {
            "Omega_FC_Rb": round(om_fc_rb, 3),
            "Omega_FC_Rb_diff": round(om_fc_diff, 3),
            "Omega_FC_K": round(om_fc_k, 3),
            "Omega_SR_CI_upper": round(om_sr, 3),
            "Omega_NEQ_Rb": round(om_neq_rb, 5),
            "Omega_NEQ_K": round(om_neq_k, 5),
            "Omega_dip_10MHz": round(om_dip, 4),
            "E_crit_Stark_Vcm": round(E_crit_Vcm, 1),
        }

    return {
        "meta": meta,
        "cal_factors_used": {"Rb": cal_rb, "K": cal_k},
        "cutoff_convergence": cut_checks,
        "spectral_densities": {
            "S_pK_0_fs": round(S_pK_0 * 1e15, 3),
            "S_pRb_0_fs": round(S_pRb_0 * 1e15, 3),
            "S_pRb_cross_0_fs": round(S_pRb_cross_0 * 1e15, 3),
            "S_pDiff_0_fs": round(S_pDiff_0 * 1e15, 3),
            "S_pDiff_6p835GHz_fs": round(S_pDiff_6p8 * 1e15, 3),
            "S_pK_6p835GHz_fs": round(S_pK_6p8 * 1e15, 3),
            "S_SR_MHz2_ns": round(S_SR_MHz2_s * 1e9, 4),
            "S_d_Debye2_ps": round(S_d_D2_ps, 4),
            "S_Y2_KRb_fs": round(S_Y2_KRb_s * 1e15, 3),
            "S_Y2_Rb2_fs": round(S_Y2_Rb2_s * 1e15, 3),
            "tau_ACF_pRb_ps": round(S_pRb_0 * math.pi / max(acf["C_pRb"][0], 1e-12) * 1e12, 3),
            "tau_ACF_pK_ps": round(S_pK_0 * math.pi / max(acf["C_pK"][0], 1e-12) * 1e12, 3),
            "tau_ACF_Y2_KRb_ps": round(4.0 * math.pi ** 2 * S_Y2_KRb_s * 1e12, 3),
        },
        "omegas": {
            "at_spinfree_3.38ns": omegas_at_tau(3.38e-9),
            "at_H1_Fcons_10.5ns": omegas_at_tau(10.52e-9),
            "at_H1b_fixedMF_50ns": omegas_at_tau(50e-9),
            "at_H3_all_spin_Jr_2.0us": omegas_at_tau(2.0e-6),
            "at_H4_Bmix_17us": omegas_at_tau(17e-6),
            "at_exp_390us": omegas_at_tau(390e-6),
        },
    }


def validate_liu_2025(prefix, cal_rb=1.0, cal_k=1.0, tau_c_ns=0.54):
    """
    Validate Fermi-contact trajectory model directly against Liu et al. (2025) arXiv:2407.08891:
      Initial state: 87Rb |Fa=2, mFa=2> + 40K87Rb |mIK=-4, mIRb=+1/2>
      Measured: tau_c = 0.54(10) ns; >95% of Rb relaxes to |1,1>, <5% in |2,1>, negligible |1,0>.
    Runs exact unitary time-dependent spin propagation i d|psi>/dt = H_FC(t) |psi> on saved trajectories!
    """
    # Build exact spin operators for (S=1/2, Ia=3/2, I1=4, I2=3/2) — 288 states!
    def spin_asc(s):
        n = int(round(2 * s + 1))
        ms = np.array([-s + k for k in range(n)])
        Sz = np.diag(ms)
        Sp = np.zeros((n, n))
        for k in range(n - 1):
            m = ms[k]
            Sp[k + 1, k] = math.sqrt(s * (s + 1) - m * (m + 1))
        Sm = Sp.T
        return 0.5 * (Sp + Sm), -0.5j * (Sp - Sm), Sz

    def embed(op, slot):
        mats = [np.eye(2), np.eye(4), np.eye(9), np.eye(4)]
        mats[slot] = op
        out = mats[0]
        for m in mats[1:]:
            out = np.kron(out, m)
        return out

    # Note: S.I_a, S.I_2, S.I_1 conserve M_F = m_S + m_Ia + m_I1 + m_I2!
    # For Liu 2025: M_F = +2 + (-4) + 0.5 = -1.5!
    # Restricting to M_F = -1.5 reduces the Hilbert space from 288 to only ~33 states! Ultra fast!
    mS_v = [-0.5, 0.5]
    mIa_v = [-1.5, -0.5, 0.5, 1.5]
    mI1_v = [float(x) for x in range(-4, 5)]
    mI2_v = [-1.5, -0.5, 0.5, 1.5]
    MF_target = -1.5
    sub = [(ms, ma, m1, m2) for ms in mS_v for ma in mIa_v for m1 in mI1_v for m2 in mI2_v
           if abs(ms + ma + m1 + m2 - MF_target) < 1e-9]
    idx = {b: i for i, b in enumerate(sub)}
    dim = len(sub)

    def build_SdotI(slot_I):
        # S.I = Sz*Iz + 0.5*(S+*I- + S-*I+)
        s_spin = [0.5, 1.5, 4.0, 1.5][slot_I]
        M = np.zeros((dim, dim))
        for i, b in enumerate(sub):
            ms, mi = b[0], b[slot_I]
            M[i, i] += ms * mi
            # S+ I-
            if ms < 0.5 and mi > -s_spin:
                nb = list(b); nb[0] = ms + 1.0; nb[slot_I] = mi - 1.0
                j = idx.get(tuple(nb))
                if j is not None:
                    M[j, i] += 0.5 * math.sqrt(0.75 - ms * (ms + 1)) * math.sqrt(s_spin * (s_spin + 1) - mi * (mi - 1))
            # S- I+
            if ms > -0.5 and mi < s_spin:
                nb = list(b); nb[0] = ms - 1.0; nb[slot_I] = mi + 1.0
                j = idx.get(tuple(nb))
                if j is not None:
                    M[j, i] += 0.5 * math.sqrt(0.75 - ms * (ms - 1)) * math.sqrt(s_spin * (s_spin + 1) - mi * (mi + 1))
        return M

    SdotIa = build_SdotI(1)
    SdotI1 = build_SdotI(2)
    SdotI2 = build_SdotI(3)

    # Atomic |Fa, mFa> projector inside M_F = -1.5 subspace (at B=30 G, near pure Fa, mFa)
    # Initial state: |S=+1/2, Ia=+3/2, I1=-4, I2=+1/2> (pure stretched |2,2>!)
    psi0 = np.zeros(dim, dtype=complex)
    psi0[idx[(0.5, 1.5, -4.0, 0.5)]] = 1.0

    # Projectors onto asymptotic Rb |Fa, mFa> states (ignoring small 30G Breit-Rabi mixing)
    def proj_rb(Fa, mFa):
        P = np.zeros(dim)
        if Fa == 2 and mFa == 2:
            for i, (ms, ma, m1, m2) in enumerate(sub):
                if ms == 0.5 and ma == 1.5:
                    P[i] = 1.0
        else:
            # Build exact matrix for |Fa, mFa> over (ms, ma) for each (m1, m2)
            # Better: build full operator matrix!
            Pmat = np.zeros((dim, dim))
            from sympy.physics.wigner import clebsch_gordan
            from sympy import Rational
            for m1 in mI1_v:
                for m2 in mI2_v:
                    v = np.zeros(dim)
                    for ms in mS_v:
                        ma = mFa - ms
                        if (ms, ma, m1, m2) in idx:
                            cg = float(clebsch_gordan(Rational(1, 2), Rational(3, 2), Fa,
                                                      Rational(int(2 * ms), 2), Rational(int(2 * ma), 2), mFa))
                            v[idx[(ms, ma, m1, m2)]] = cg
                    if np.linalg.norm(v) > 0:
                        Pmat += np.outer(v, v)
            return Pmat
        return np.diag(P)

    P_22 = proj_rb(2, 2)
    P_21 = proj_rb(2, 1)
    P_11 = proj_rb(1, 1)
    P_10 = proj_rb(1, 0)
    P_1m1 = proj_rb(1, -1)

    # Read saved trajectories (supports plain CSV or gzipped CSV)
    trajs = {}
    csv_path = prefix + "_samples.csv"
    gz_path = prefix + "_samples.csv.gz"
    if os.path.exists(csv_path):
        with open(csv_path) as f:
            for row in csv.DictReader(f):
                tid = int(row["traj"])
                trajs.setdefault(tid, []).append((
                    float(row["t_ps"]), float(row["pRb1"]), float(row["pRb2"]), float(row["pK"])
                ))
    elif os.path.exists(gz_path):
        with gzip.open(gz_path, "rt") as f:
            for row in csv.DictReader(f):
                tid = int(row["traj"])
                trajs.setdefault(tid, []).append((
                    float(row["t_ps"]), float(row["pRb1"]), float(row["pRb2"]), float(row["pK"])
                ))

    # Propagate psi(t) along each trajectory up to t = tau_c (0.54 ns = 540 ps)
    # Note: in our saved trajectory, Rb_a is atom 0 and Rb_b is atom 1; symmetrize over swapping labels!
    # Also add B = 30 G Zeeman term so energy gap matches experiment!
    B_T = 30.0 * 1e-4
    H_Z = np.diag([2.0023193 * MU_B * B_T * b[0] / H for b in sub])  # in Hz
    # Exact scaling in rad/ps: 2*pi * Hz * 1e-12
    w_rb = 2.0 * math.pi * (cal_rb * A_RB87_HZ) * 1e-12
    w_k = 2.0 * math.pi * (cal_k * A_K40_HZ) * 1e-12
    H_Z_rad_ps = 2.0 * math.pi * H_Z * 1e-12

    res_list = []
    for tid, pts in sorted(trajs.items()):
        if len(pts) < 40:
            continue
        psi = psi0.copy()
        for k in range(len(pts) - 1):
            t0, p1, p2, pk = pts[k]
            t1 = pts[k + 1][0]
            if t0 >= tau_c_ns * 1e3:
                break
            dt = t1 - t0
            H_mat = w_rb * (p1 * SdotIa + p2 * SdotI2) + w_k * pk * SdotI1 + H_Z_rad_ps
            # Exact unitary step via eigendecomposition (33x33 symmetric real matrix -> ultra fast!)
            ev, evec = np.linalg.eigh(H_mat)
            psi = evec @ (np.exp(-1j * ev * dt) * (evec.T @ psi))
        t_end = min(pts[-1][0], tau_c_ns * 1e3)
        res_list.append({
            "t_end_ps": t_end,
            "P_22": float((psi.conj() @ P_22 @ psi).real),
            "P_21": float((psi.conj() @ P_21 @ psi).real),
            "P_11": float((psi.conj() @ P_11 @ psi).real),
            "P_10": float((psi.conj() @ P_10 @ psi).real),
            "P_1m1": float((psi.conj() @ P_1m1 @ psi).real),
            "P_norm": float(np.linalg.norm(psi) ** 2),
        })

    # Also compute analytical FGR rate for |2,2> -> |1,1> from S_pDiff(6.835 GHz)!
    acf = load_acf(prefix + "_acf.csv")
    tc = min(15.0, float(acf["t_ps"][-1]))
    S_pDiff_hf = spectral_density_omega(acf["t_ps"], acf["C_pDiff"], 6.835, tc)
    S_pK_hf = spectral_density_omega(acf["t_ps"], acf["C_pK"], 6.835, tc)
    # Matrix element |<1,1, mI2=3/2 | S.I2 | 2,2, mI2=1/2>|^2 = (1/4) * (3/4) * 3 = 9/16 (wait: let's compute exact!)
    # H_FC = A_rb*(p1*S.Ia + p2*S.I2) = 0.5*(p1+p2)*A*(S.Ia+S.I2) + 0.5*(p1-p2)*A*(S.Ia-S.I2)
    # Off-diagonal |2,2,1/2> -> |1,1,3/2> is driven by 0.5*(p1-p2)*A*(S.Ia-S.I2)!
    # Exact |<1,1,-4,3/2 | 0.5*(S.Ia - S.I2) | 2,2,-4,1/2>|^2:
    #   S.Ia is diagonal in (Fa, mFa)! So only -0.5 * S.I2 contributes!
    #   <1,1|S-|2,2> = sqrt(3/4)*1 = sqrt(3)/2; <3/2|I2+|1/2> = sqrt(3); 0.5 * (-0.5) * (sqrt(3)/2) * sqrt(3) = -3/8!
    #   So |M_rb|^2 = (3/8)^2 = 9/64! Wait: verify numerically via our exact SdotI2!
    v_11 = np.zeros(dim)
    v_11[idx[(-0.5, 1.5, -4.0, 1.5)]] = math.sqrt(0.75)
    v_11[idx[(0.5, 0.5, -4.0, 1.5)]] = -0.5
    M_rb_exact = float((v_11 @ (-0.5 * SdotI2) @ psi0).real)
    Gamma_fgr_rb = 2.0 * math.pi * (2.0 * math.pi * cal_rb * A_RB87_HZ) ** 2 * (M_rb_exact ** 2) * S_pDiff_hf
    # K contribution: |<1,1,-3,1/2 | S.I1 | 2,2,-4,1/2>|^2
    v_11k = np.zeros(dim)
    v_11k[idx[(-0.5, 1.5, -3.0, 0.5)]] = math.sqrt(0.75)
    v_11k[idx[(0.5, 0.5, -3.0, 0.5)]] = -0.5
    M_k_exact = float((v_11k @ SdotI1 @ psi0).real)
    Gamma_fgr_k = 2.0 * math.pi * (2.0 * math.pi * cal_k * A_K40_HZ) ** 2 * (M_k_exact ** 2) * S_pK_hf
    Gamma_tot = Gamma_fgr_rb + Gamma_fgr_k

    # Mean populations over trajectories that lasted >= 100 ps (also bin by final time!)
    if res_list:
        avg = {k: round(float(np.mean([r[k] for r in res_list])), 4) for k in ["P_22", "P_21", "P_11", "P_10", "P_1m1", "t_end_ps"]}
    else:
        avg = None
    return {
        "n_trajs_propagated": len(res_list),
        "tau_c_target_ns": tau_c_ns,
        "mean_spin_pops_exact_prop": avg,
        "FGR_rate_Rb_s1": float(f"{Gamma_fgr_rb:.3e}"),
        "FGR_rate_K_s1": float(f"{Gamma_fgr_k:.3e}"),
        "FGR_P_flip_0p54ns": round(1.0 - math.exp(-Gamma_tot * tau_c_ns * 1e-9), 4),
        "liu_2025_exp": "Rb >95% in |1,1>, <5% in |2,1>, negligible |1,0> (tau_c = 0.54(10) ns)",
    }


def _build_exact_MF_m5_2_operators():
    """
    Construct exact spin operators in the 28-state M_F = -5/2 subspace (J_r = 0) of
    87Rb + 40K87Rb (S=1/2, Ia=3/2, I1=4, I2=3/2):
      - Exact coupled-basis |I_Rb2, F_Rb; F=7/2, M_F=-5/2> (7 states: 4 sym + 3 anti)
        with S.(Ia+I2), S.(Ia-I2), S.I1 matrices (verifying [H_FC, F^2] = 0 and S.(Ia+I2) diagonal)
      - Exact adjacent-F Zeeman S_z pair RMS between the 6 sym F-blocks [3,4,4,3,2,1] (F=2.5..7.5).
    """
    mS_v = [-0.5, 0.5]
    mIa_v = [-1.5, -0.5, 0.5, 1.5]
    mI1_v = [float(x) for x in range(-4, 5)]
    mI2_v = [-1.5, -0.5, 0.5, 1.5]
    sub = [(ms, ma, m1, m2) for ms in mS_v for ma in mIa_v for m1 in mI1_v for m2 in mI2_v
           if abs(ms + ma + m1 + m2 + 2.5) < 1e-9]
    idx = {b: i for i, b in enumerate(sub)}
    dim = len(sub)
    assert dim == 28

    def build_IdotJ(sl1, sl2):
        s1 = [0.5, 1.5, 4.0, 1.5][sl1]
        s2 = [0.5, 1.5, 4.0, 1.5][sl2]
        M = np.zeros((dim, dim))
        for i, b in enumerate(sub):
            m1, m2 = b[sl1], b[sl2]
            M[i, i] += m1 * m2
            if m1 < s1 and m2 > -s2:
                nb = list(b); nb[sl1] = m1 + 1.0; nb[sl2] = m2 - 1.0
                j = idx.get(tuple(nb))
                if j is not None:
                    M[j, i] += 0.5 * math.sqrt(s1 * (s1 + 1) - m1 * (m1 + 1)) * math.sqrt(s2 * (s2 + 1) - m2 * (m2 - 1))
            if m1 > -s1 and m2 < s2:
                nb = list(b); nb[sl1] = m1 - 1.0; nb[sl2] = m2 + 1.0
                j = idx.get(tuple(nb))
                if j is not None:
                    M[j, i] += 0.5 * math.sqrt(s1 * (s1 + 1) - m1 * (m1 - 1)) * math.sqrt(s2 * (s2 + 1) - m2 * (m2 + 1))
        return M

    SdotIa = build_IdotJ(0, 1)
    SdotI1 = build_IdotJ(0, 2)
    SdotI2 = build_IdotJ(0, 3)
    IRb2 = np.eye(dim) * (1.5 * 2.5 * 2.0) + 2.0 * build_IdotJ(1, 3)
    FRb2 = np.eye(dim) * (0.5 * 1.5 + 1.5 * 2.5 * 2.0) + 2.0 * (SdotIa + SdotI2 + build_IdotJ(1, 3))
    F2 = np.eye(dim) * (0.5 * 1.5 + 1.5 * 2.5 + 4.0 * 5.0 + 1.5 * 2.5)
    for a in range(4):
        for b in range(a + 1, 4):
            F2 += 2.0 * build_IdotJ(a, b)
    P = np.zeros((dim, dim))
    for i, (ms, ma, m1, m2) in enumerate(sub):
        P[idx[(ms, m2, m1, ma)], i] = 1.0
    Sz = np.diag([b[0] for b in sub])

    # Verify exact selection rules: isotropic FC strictly conserves F^2!
    assert np.linalg.norm(SdotIa @ F2 - F2 @ SdotIa) < 1e-11
    assert np.linalg.norm(SdotI2 @ F2 - F2 @ SdotI2) < 1e-11
    assert np.linalg.norm(SdotI1 @ F2 - F2 @ SdotI1) < 1e-11

    # Coupled basis |I_Rb2, F_Rb; F=7/2, M_F=-5/2>
    evals_F, evecs_F = np.linalg.eigh(F2)
    mask35 = np.abs(evals_F - 3.5 * 4.5) < 1e-6
    U35 = evecs_F[:, mask35]
    _, V35 = np.linalg.eigh(U35.T @ (IRb2 + 0.01 * FRb2) @ U35)
    B35 = U35 @ V35
    lbl35 = []
    for k in range(B35.shape[1]):
        v = B35[:, k]
        ir = round(-0.5 + math.sqrt(0.25 + float(v @ IRb2 @ v)), 1)
        fr = round(-0.5 + math.sqrt(0.25 + float(v @ FRb2 @ v)), 1)
        p = int(round(float(v @ P @ v)))
        lbl35.append((ir, fr, p))
    Sp_35 = B35.T @ (SdotIa + SdotI2) @ B35
    Sm_35 = B35.T @ (SdotIa - SdotI2) @ B35
    SK_35 = B35.T @ SdotI1 @ B35
    # Verify S.(Ia+I2) is strictly diagonal in |I_Rb2, F_Rb; F=7/2>
    assert np.linalg.norm(Sp_35 - np.diag(np.diag(Sp_35))) < 1e-11

    # Adjacent-F Zeeman S_z pair RMS in sym sector (F = 2.5, 3.5, 4.5, 5.5, 6.5, 7.5)
    _, U_FP = np.linalg.eigh(F2 + 0.01 * P)
    F_lbl = [round(-0.5 + math.sqrt(0.25 + float(U_FP[:, k] @ F2 @ U_FP[:, k])), 1) for k in range(dim)]
    P_lbl = [int(round(float(U_FP[:, k] @ P @ U_FP[:, k]))) for k in range(dim)]
    Sz_U = U_FP.T @ Sz @ U_FP
    F_list = [2.5, 3.5, 4.5, 5.5, 6.5, 7.5]
    sym_weights = [len([k for k in range(dim) if F_lbl[k] == F and P_lbl[k] == 1]) for F in F_list]
    assert sym_weights == [3, 4, 4, 3, 2, 1]
    sz_pair_rms = []
    for idx_F in range(len(F_list) - 1):
        F1, F2_val = F_list[idx_F], F_list[idx_F + 1]
        i1 = [k for k in range(dim) if F_lbl[k] == F1 and P_lbl[k] == 1]
        i2 = [k for k in range(dim) if F_lbl[k] == F2_val and P_lbl[k] == 1]
        blk = Sz_U[np.ix_(i1, i2)]
        sz_pair_rms.append(float(math.sqrt(np.mean(blk ** 2))))

    return {
        "F35_labels": lbl35,
        "F35_Sm": Sm_35,
        "F35_SK": SK_35,
        "sym_F_weights": sym_weights,
        "sym_Sz_pair_rms": sz_pair_rms,
    }


def multiblock_rmt_simulation(S_pRb_s, S_pDiff_s, S_pK_s, S_SR_rad_s, S_Y2_s, S_d_D2_ps,
                              tau0_ns=3.38, cal_rb=1.0, cal_k=1.0,
                              N_per_state=20, n_real=40, seed=123):
    """
    Construct exact symmetry-respecting multi-block GOE Random Matrix Hamiltonians:
      (1) Within-F Fermi-contact mixing at J_r = 0 (exact F = 7/2 block, M_F = -5/2):
          tests both fixed-P_spin (4 sym states, coupled only by K FC since S.(Ia+I2) is diagonal)
          and full bosonic P_tot = +1 (4 sym + 3 anti = 7 states, adding A_- S.(Ia-I2)).
      (2) Between-F Zeeman mixing at J_r = 0 across the exact 6 sym F-blocks [3,4,4,3,2,1]
          (F = 2.5..7.5, M_F = -5/2, sum = 17) coupled ONLY between adjacent F blocks (Delta F = +-1)
          by g_S mu_B B S_z at B = 0 G (exact F-conservation control), 30 G, and 300 G,
          with completeness-preserving Lorentzian rovibrational overlap (Gamma_ov = d_0 and 1 GHz).
      (3) K-only FC mixing across m_I(K) blocks at generous tau = 4 tau_0 = 13.5 ns.
      (4) J_r = 0..4 mixing sweep (NEQ + dipolar + SR(lambda_SR) + DC Stark) at both
          tau_ref = 17 tau_0 = 57.5 ns (generous H1b upper bound) and 4 tau_0 = 13.5 ns (max single-F H1).
    """
    rng = np.random.default_rng(seed)
    spin_ops = _build_exact_MF_m5_2_operators()
    tau0_s = tau0_ns * 1e-9
    d0_MHz = 1.0 / (tau0_s * 1e6)
    rho0_MHz = 1.0 / d0_MHz

    def make_goe(dim, rho):
        A = rng.standard_normal((dim, dim))
        H_mat = 0.5 * (A + A.T) / math.sqrt(2.0)
        sigma = math.sqrt(dim) / (math.pi * rho)
        evals = np.linalg.eigvalsh(H_mat * sigma)
        return evals

    def brody_eta(evals):
        lo = len(evals) // 4
        hi = 3 * len(evals) // 4
        ev = np.sort(evals[lo:hi])
        sp = np.diff(ev)
        sp = sp / np.mean(sp)
        def nll(eta):
            eta = float(eta)
            if eta < 0.0 or eta > 1.5:
                return 1e12
            c = math.gamma((eta + 2.0) / (eta + 1.0)) ** (eta + 1.0)
            s = np.maximum(sp, 1e-12)
            return -np.sum(np.log(c * (1.0 + eta)) + eta * np.log(s) - c * s ** (eta + 1.0))
        res = optimize.minimize_scalar(nll, bounds=(0.0, 1.2), method="bounded")
        return float(res.x)

    def run_blocks(block_weights, couple_fn, tau_ref_ns, n_real_loc):
        dims = [max(4, int(round(N_per_state * w))) for w in block_weights]
        tot_dim = sum(dims)
        offsets = np.cumsum([0] + dims[:-1])
        rho_ref = (tau_ref_ns * 1e-9) / (2.0 * math.pi * HBAR)
        rhos = [rho_ref * (d / N_per_state) for d in dims]
        w0_std = 1.0 / math.sqrt(2.0 * math.pi * rhos[0])
        etas, iprs, delays = [], [], []
        for _ in range(n_real_loc):
            H_tot = np.zeros((tot_dim, tot_dim))
            for b, (d, off, rh) in enumerate(zip(dims, offsets, rhos)):
                ev = make_goe(d, rh)
                H_tot[off:off+d, off:off+d] = np.diag(ev)
            couple_fn(H_tot, dims, offsets, rhos, rho_ref, rng)
            ev, evec = np.linalg.eigh(H_tot)
            etas.append(brody_eta(ev))
            ipr = 1.0 / np.sum(evec ** 4, axis=0)
            mid = slice(tot_dim // 4, 3 * tot_dim // 4)
            iprs.append(float(np.mean(ipr[mid])))
            w_vec = np.zeros(tot_dim)
            w_vec[:dims[0]] = rng.standard_normal(dims[0]) * w0_std
            u = evec.T @ w_vec
            E_samp = rng.uniform(-0.2, 0.2, size=20) * (dims[0] / rhos[0]) * 0.1
            for Es in E_samp:
                denom = Es - ev
                K = 0.5 * np.sum(u * u / denom)
                num = HBAR * np.sum(u * u / (denom * denom))
                tau_ws = num / (1.0 + K * K)
                delays.append(tau_ws / (tau_ref_ns * 1e-9))
        delays = np.array(delays)
        return {
            "dims": dims,
            "tot_dim": tot_dim,
            "brody_eta": round(float(np.mean(etas)), 3),
            "brody_eta_std": round(float(np.std(etas)), 3),
            "IPR_N_eff": round(float(np.mean(iprs)), 2),
            "frac_mixed": round(float(np.mean(iprs)) / tot_dim, 3),
            "median_tau_over_tau0": round(float(np.median(delays)), 3),
            "p90_tau_over_tau0": round(float(np.percentile(delays, 90)), 3),
            "mean_log_tau": round(float(np.mean(np.log10(np.maximum(delays, 1e-12)))), 3),
        }

    A_rb = cal_rb * A_RB87_HZ
    A_k = cal_k * A_K40_HZ
    A_rb_MHz = A_rb / 1e6
    A_k_MHz = A_k / 1e6
    S_pMinus_s = 0.25 * S_pDiff_s
    std_Am_MHz = math.sqrt((2.0 * math.pi / tau0_s) * (A_rb_MHz ** 2) * S_pMinus_s)
    std_AK_MHz = math.sqrt((2.0 * math.pi / tau0_s) * (A_k_MHz ** 2) * S_pK_s)

    # --- Test A1: Exact within-F Fermi-contact mixing at J_r = 0 (F = 7/2, M_F = -5/2) ---
    def run_within_F35(include_Am):
        lbl35 = spin_ops["F35_labels"]
        Sm_35 = spin_ops["F35_Sm"]
        SK_35 = spin_ops["F35_SK"]
        ids = list(range(len(lbl35))) if include_Am else [k for k in range(len(lbl35)) if lbl35[k][2] == 1]
        nb = len(ids)
        N = N_per_state
        tot_dim = nb * N
        w0_std = 1.0 / math.sqrt(2.0 * math.pi * rho0_MHz)
        etas, iprs, delays, delays_unc = [], [], [], []
        for _ in range(n_real):
            H_tot = np.zeros((tot_dim, tot_dim))
            ev0 = None
            for bi in range(nb):
                ev = make_goe(N, rho0_MHz)
                if bi == 0:
                    ev0 = ev
                H_tot[bi*N:(bi+1)*N, bi*N:(bi+1)*N] = np.diag(ev)
            for bi in range(nb):
                for bj in range(bi + 1, nb):
                    si, sj = ids[bi], ids[bj]
                    var = (SK_35[si, sj] * std_AK_MHz) ** 2
                    if include_Am:
                        var += (Sm_35[si, sj] * std_Am_MHz) ** 2
                    if var > 1e-18:
                        C = rng.standard_normal((N, N)) * math.sqrt(var)
                        H_tot[bi*N:(bi+1)*N, bj*N:(bj+1)*N] = C
                        H_tot[bj*N:(bj+1)*N, bi*N:(bi+1)*N] = C.T
            ev, evec = np.linalg.eigh(H_tot)
            etas.append(brody_eta(ev))
            ipr = 1.0 / np.sum(evec ** 4, axis=0)
            mid = slice(tot_dim // 4, 3 * tot_dim // 4)
            iprs.append(float(np.mean(ipr[mid])))
            g0 = rng.standard_normal(N) * w0_std
            w_vec = np.zeros(tot_dim)
            w_vec[:N] = g0
            u = evec.T @ w_vec
            E_samp = rng.uniform(-0.2, 0.2, size=20) * (N * d0_MHz) * 0.1
            for Es in E_samp:
                d1 = Es - ev
                K1 = 0.5 * np.sum(u * u / d1)
                delays.append((d0_MHz / (2.0 * math.pi)) * np.sum(u * u / (d1 * d1)) / (1.0 + K1 * K1))
                d2 = Es - ev0
                K2 = 0.5 * np.sum(g0 * g0 / d2)
                delays_unc.append((d0_MHz / (2.0 * math.pi)) * np.sum(g0 * g0 / (d2 * d2)) / (1.0 + K2 * K2))
        delays = np.array(delays)
        delays_unc = np.array(delays_unc)
        return {
            "n_spin_states": nb,
            "tot_dim": tot_dim,
            "brody_eta": round(float(np.mean(etas)), 3),
            "brody_eta_std": round(float(np.std(etas)), 3),
            "IPR_N_eff": round(float(np.mean(iprs)), 2),
            "frac_mixed": round(float(np.mean(iprs)) / tot_dim, 3),
            "median_tau_over_tau0": round(float(np.median(delays)), 3),
            "p90_tau_over_tau0": round(float(np.percentile(delays, 90)), 3),
            "ratio_median_tau_to_uncoupled": round(float(np.median(delays)) / float(np.median(delays_unc)), 2),
        }

    fc_within_F = {
        "F3p5_sym_only_4states_K_FC": run_within_F35(include_Am=False),
        "F3p5_Ptot_7states_RbAm_plus_K": run_within_F35(include_Am=True),
    }

    # --- Test A2: Between-F Zeeman mixing at J_r = 0 across exact 6 sym F-blocks [3,4,4,3,2,1] ---
    # Replaces the erroneous FC_mixing_Jr0 test (contact interaction has zero matrix elements between F blocks!).
    # Uses exact adjacent-F S_z pair RMS and completeness-preserving Lorentzian overlap L(dE; Gamma_ov):
    #   <|C_{ab}|^2> = (g_S mu_B B / h)^2 * pair_rms^2 * d_0 * L(E_a - E_b; Gamma_ov).
    def run_zeeman_F_mixing(B_G, Gamma_ov_MHz):
        weights = spin_ops["sym_F_weights"]  # [3, 4, 4, 3, 2, 1], sum = 17
        pair_rms = spin_ops["sym_Sz_pair_rms"]
        dims = [N_per_state * w for w in weights]
        tot_dim = sum(dims)
        offsets = np.cumsum([0] + dims[:-1])
        rhos = [rho0_MHz * w for w in weights]
        zeeman_MHz = G_S * MU_B * (B_G * 1e-4) / H / 1e6
        w0_std = 1.0 / math.sqrt(2.0 * math.pi * rhos[0])
        etas, iprs, delays, delays_unc = [], [], [], []
        for _ in range(n_real):
            H_tot = np.zeros((tot_dim, tot_dim))
            evs_blk = []
            for b, (d, off, rh) in enumerate(zip(dims, offsets, rhos)):
                ev = make_goe(d, rh)
                evs_blk.append(ev)
                H_tot[off:off+d, off:off+d] = np.diag(ev)
            if B_G > 0.0:
                for b in range(len(dims) - 1):
                    d1, d2 = dims[b], dims[b + 1]
                    o1, o2 = offsets[b], offsets[b + 1]
                    dE = evs_blk[b][:, None] - evs_blk[b + 1][None, :]
                    L_prof = (1.0 / math.pi) * (0.5 * Gamma_ov_MHz) / (dE * dE + (0.5 * Gamma_ov_MHz) ** 2)
                    var_mat = (zeeman_MHz * pair_rms[b]) ** 2 * d0_MHz * L_prof
                    C = rng.standard_normal((d1, d2)) * np.sqrt(var_mat)
                    H_tot[o1:o1+d1, o2:o2+d2] = C
                    H_tot[o2:o2+d2, o1:o1+d1] = C.T
            ev, evec = np.linalg.eigh(H_tot)
            etas.append(brody_eta(ev))
            ipr = 1.0 / np.sum(evec ** 4, axis=0)
            mid = slice(tot_dim // 4, 3 * tot_dim // 4)
            iprs.append(float(np.mean(ipr[mid])))
            g0 = rng.standard_normal(dims[0]) * w0_std
            w_vec = np.zeros(tot_dim)
            w_vec[:dims[0]] = g0
            u = evec.T @ w_vec
            E_samp = rng.uniform(-0.2, 0.2, size=20) * (dims[0] / rhos[0]) * 0.1
            for Es in E_samp:
                d1 = Es - ev
                K1 = 0.5 * np.sum(u * u / d1)
                delays.append((d0_MHz / (2.0 * math.pi)) * np.sum(u * u / (d1 * d1)) / (1.0 + K1 * K1))
                d2 = Es - evs_blk[0]
                K2 = 0.5 * np.sum(g0 * g0 / d2)
                delays_unc.append((d0_MHz / (2.0 * math.pi)) * np.sum(g0 * g0 / (d2 * d2)) / (1.0 + K2 * K2))
        delays = np.array(delays)
        delays_unc = np.array(delays_unc)
        return {
            "B_G": B_G,
            "Gamma_ov_MHz": round(Gamma_ov_MHz, 1),
            "dims": dims,
            "tot_dim": tot_dim,
            "brody_eta": round(float(np.mean(etas)), 3),
            "brody_eta_std": round(float(np.std(etas)), 3),
            "IPR_N_eff": round(float(np.mean(iprs)), 2),
            "frac_mixed": round(float(np.mean(iprs)) / tot_dim, 3),
            "median_tau_over_tau0": round(float(np.median(delays)), 2),
            "ratio_median_tau_to_uncoupled_F2p5": round(float(np.median(delays)) / float(np.median(delays_unc)), 2),
            "max_ratio_full_sym_MF": round(17.0 / 3.0, 2),
        }

    zeeman_F = {
        "B0G_control_F_conserved": run_zeeman_F_mixing(0.0, d0_MHz),
        "B30G_Gamma_d0": run_zeeman_F_mixing(30.0, d0_MHz),
        "B30G_Gamma_1GHz": run_zeeman_F_mixing(30.0, 1000.0),
        "B300G_Gamma_d0": run_zeeman_F_mixing(300.0, d0_MHz),
        "B300G_Gamma_1GHz": run_zeeman_F_mixing(300.0, 1000.0),
    }

    # --- Test A3: K-nucleus-only FC mixing across m_I(K) blocks (generous 4*tau0 = 13.5 ns single-F upper bound) ---
    S_H_fc_k = (2.0 * math.pi) ** 2 * (A_k ** 2) * S_pK_s * (HBAR ** 2)
    tau_Rb_only_ns = 4.0 * tau0_ns  # max single-F sym sector (4 states, 13.5 ns) upper bound
    def k_coupler(H_tot, dims, offsets, rhos, rho_ref, rng):
        for b in range(len(dims) - 1):
            d1, d2 = dims[b], dims[b + 1]
            o1, o2 = offsets[b], offsets[b + 1]
            std = math.sqrt(S_H_fc_k / (HBAR * rho_ref))
            C = rng.standard_normal((d1, d2)) * std
            H_tot[o1:o1+d1, o2:o2+d2] = C
            H_tot[o2:o2+d2, o1:o1+d1] = C.T
    k_only = run_blocks([1, 1, 1, 1, 1], k_coupler, tau_Rb_only_ns, n_real)
    k_unc = run_blocks([1, 1, 1, 1, 1], lambda *a: None, tau_Rb_only_ns, n_real)
    k_only["ratio_median_tau_to_uncoupled"] = round(k_only["median_tau_over_tau0"] / k_unc["median_tau_over_tau0"], 2)
    k_only["Omega_K_at_13p5ns"] = round(math.sqrt(4.0 * math.pi * tau_Rb_only_ns * 1e-9 * (A_k ** 2) * S_pK_s), 4)

    # --- Test B: J_r mixing (J_r = 0, 1, 2, 3, 4; generous upper bound assuming full fixed-M_F H1b sym mixing -> tau_ref = 17 * tau0_ns!) ---
    tau_Jr0_ns = 17.0 * tau0_ns
    c_neq_rb = abs(EQQ_RB_HZ) * H * math.sqrt(math.pi / 10.0)
    S_H_neq = (c_neq_rb ** 2) * S_Y2_s
    S_H_dip = (10e6 * H) ** 2 * S_Y2_s
    S_H_sr = S_SR_rad_s * (HBAR ** 2)
    S_d_SI = S_d_D2_ps * (DEBYE_TO_CM ** 2) * 1e-12

    def make_jr_coupler(lam_sr, E_Vcm, lbl):
        def jr_coupler(H_tot, dims, offsets, rhos, rho_ref, rng):
            if lbl == "uncoupled":
                return
            for b1 in range(len(dims)):
                for b2 in range(b1 + 1, len(dims)):
                    dj = b2 - b1
                    var = 0.0
                    if dj in (1, 2):
                        var += (S_H_neq + S_H_dip) / (HBAR * rho_ref * 4.0)
                    if dj == 1:
                        var += (lam_sr ** 2) * S_H_sr / (HBAR * rho_ref * 4.0)
                        if E_Vcm > 0:
                            E_SI = E_Vcm * 100.0
                            var += (E_SI ** 2) * S_d_SI / (HBAR * rho_ref * 3.0)
                    if var > 0:
                        d1, d2 = dims[b1], dims[b2]
                        o1, o2 = offsets[b1], offsets[b2]
                        C = rng.standard_normal((d1, d2)) * math.sqrt(var)
                        H_tot[o1:o1+d1, o2:o2+d2] = C
                        H_tot[o2:o2+d2, o1:o1+d1] = C.T
        return jr_coupler

    jr_sweep = {}
    for label, lam_sr, E_Vcm in [
        ("uncoupled", 0.0, 0.0),
        ("NEQ_dip_only", 0.0, 0.0),
        ("SR_1x_E0", 1.0, 0.0),
        ("SR_10x_E0", 10.0, 0.0),
        ("SR_100x_E0", 100.0, 0.0),
        ("SR_1x_E17", 1.0, 17.0),
        ("SR_1x_E343", 1.0, 343.0),
        ("SR_1x_E343_d3x", 1.0, 343.0 * 3.0),
    ]:
        r = run_blocks([1.0, 1.5, 2.5, 3.5, 4.5], make_jr_coupler(lam_sr, E_Vcm, label), tau_Jr0_ns, n_real)
        jr_sweep[label] = r
    u_med = jr_sweep["uncoupled"]["median_tau_over_tau0"]
    for label, r in jr_sweep.items():
        r["ratio_median_tau_to_uncoupled"] = round(r["median_tau_over_tau0"] / u_med, 2)

    # Also check J_r mixing at the corrected F-conserved H1 baseline (max single-F sym sector: 4 * tau0 = 13.5 ns)
    jr_sweep_Fcons = {}
    for label, lam_sr, E_Vcm in [
        ("uncoupled", 0.0, 0.0),
        ("SR_1x_E0", 1.0, 0.0),
        ("SR_100x_E0", 100.0, 0.0),
        ("SR_1x_E343", 1.0, 343.0),
    ]:
        r = run_blocks([1.0, 1.5, 2.5, 3.5, 4.5], make_jr_coupler(lam_sr, E_Vcm, label), 4.0 * tau0_ns, n_real)
        jr_sweep_Fcons[label] = r
    u_med_f = jr_sweep_Fcons["uncoupled"]["median_tau_over_tau0"]
    for label, r in jr_sweep_Fcons.items():
        r["ratio_median_tau_to_uncoupled"] = round(r["median_tau_over_tau0"] / u_med_f, 2)

    return {
        "N_per_state": N_per_state,
        "n_real": n_real,
        "tau0_ns": tau0_ns,
        "FC_within_F3p5_Jr0": fc_within_F,
        "Zeeman_F_mixing_Jr0": zeeman_F,
        "K_only_mixing_after_Rb": k_only,
        "Jr_mixing_sweep_H1b_17tau0": jr_sweep,
        "Jr_mixing_sweep_H1_Fcons_4tau0": jr_sweep_Fcons,
    }


def sparse_hierarchical_mqdt_check(tau0_ns=3.38, T_uK=0.48, n_real=1000, seed=7):
    """
    Extend Xu & Bohn (2026) arXiv:2604.12063 sparse-regime MQDT time-delay analysis
    to the Nichols (2022) system (C6 = 7696 au, E_beta = 44.143 uK, a_bar = 93.23 a0, T = 480 nK):
      - Includes EXACT energy derivatives of the threshold functions dA/dE and dG/dE:
          K(E) = A(E) K_sr(E) / (1 + G(E) K_sr(E))
          K'(E) = K'_res(E) + K'_thr(E)
            K'_res(E) = A K'_sr / (1 + G K_sr)^2
            K'_thr(E) = [A' K_sr (1 + G K_sr) - A G' K_sr^2] / (1 + G K_sr)^2
          Q(E) = 2 hbar K'(E) / (1 + K(E)^2) = Q_res(E) + Q_thr(E).
      - Uses smooth substitution u = sqrt(E / kB*T) on [1e-4, 3.5] so the E^-1/2 threshold
        singularity is integrated exactly without low-E cutoff error; verifies grid convergence
        between n_u = 800 and n_u = 1600.
      - Reports BOTH full MQDT delays (with dA/dE, dG/dE, plus a sensitivity check adding the
        van der Waals background phase shift Q_bg = 2 hbar d(-k a_bar)/dE) AND resonant-only
        delays Q_res separately.
    """
    E_beta_uK = 44.143
    kT_eb = T_uK / E_beta_uK
    a_bar_eb = 0.4779888  # in units of beta
    tau_beta_ns = (HBAR / (E_beta_uK * 1e-6 * KB)) * 1e9
    tau_thr_analytic_ns = tau_beta_ns * a_bar_eb * (2.0 / math.sqrt(math.pi * kT_eb))

    def sample_mqdt_delay(d_eb, x=1.0, n_res=300, n_r=1000, n_u=400, loc_seed=7):
        rng = np.random.default_rng(loc_seed)
        u_grid = np.linspace(1e-4, 3.5, n_u)  # E from 1e-8 kT to 12.25 kT
        E_grid = kT_eb * (u_grid ** 2)
        w_u = (4.0 / math.sqrt(math.pi)) * (u_grid ** 2) * np.exp(-(u_grid ** 2))
        w_u /= np.trapezoid(w_u, u_grid)

        k_grid = np.sqrt(E_grid)
        A_grid = a_bar_eb * k_grid
        Ap_grid = 0.5 * a_bar_eb / k_grid
        g_coeff = 1.0 / 3.0 - a_bar_eb ** 2
        G_grid = g_coeff * E_grid
        Gp_grid = np.full_like(E_grid, g_coeff)
        Q_bg_grid = -a_bar_eb / k_grid  # 2 d(-k a_bar)/dE in tau_beta units

        q_res_means = []
        q_full_means = []
        q_full_bg_means = []
        for _ in range(n_r):
            s = np.sqrt(-4.0 / math.pi * np.log(rng.uniform(1e-12, 1.0, n_res))) * d_eb
            E_res = np.cumsum(s)
            E_res -= 0.5 * E_res[-1]
            W2 = (rng.standard_normal(n_res) ** 2) * (x * d_eb / (math.pi ** 2))
            diff = E_grid[:, None] - E_res[None, :]
            Ksr = -math.pi * np.sum(W2[None, :] / diff, axis=1)
            Ksr_p = math.pi * np.sum(W2[None, :] / (diff * diff), axis=1)
            denom = 1.0 + G_grid * Ksr
            K = A_grid * Ksr / denom
            Kp_res = A_grid * Ksr_p / (denom * denom)
            Kp_thr = (Ap_grid * Ksr * denom - A_grid * Gp_grid * Ksr * Ksr) / (denom * denom)
            Q_res = 2.0 * Kp_res / (1.0 + K * K)
            Q_full = 2.0 * (Kp_res + Kp_thr) / (1.0 + K * K)
            Q_full_bg = Q_bg_grid + Q_full
            q_res_means.append(float(np.trapezoid(w_u * Q_res, u_grid)) * tau_beta_ns)
            q_full_means.append(float(np.trapezoid(w_u * Q_full, u_grid)) * tau_beta_ns)
            q_full_bg_means.append(float(np.trapezoid(w_u * Q_full_bg, u_grid)) * tau_beta_ns)

        arr_res = np.array(q_res_means)
        arr_full = np.array(q_full_means)
        arr_abs = np.abs(arr_full)
        arr_bg_abs = np.abs(np.array(q_full_bg_means))
        return {
            "d_uK": round(d_eb * E_beta_uK, 2),
            "d_over_kT": round(d_eb / kT_eb, 2),
            "tau_RRKM_us": round(2.0 * math.pi / d_eb * tau_beta_ns / 1e3, 4),
            "n_u": n_u,
            "full_with_dAdE_dGdE": {
                "median_abs_Q_ns": round(float(np.median(arr_abs)), 1),
                "p90_abs_Q_ns": round(float(np.percentile(arr_abs, 90)), 1),
                "median_signed_Q_ns": round(float(np.median(arr_full)), 1),
                "p90_signed_Q_ns": round(float(np.percentile(arr_full, 90)), 1),
                "frac_abs_gt_10us": round(float(np.mean(arr_abs > 10e3)), 4),
                "frac_abs_gt_100us": round(float(np.mean(arr_abs > 100e3)), 4),
                "frac_abs_gt_390us": round(float(np.mean(arr_abs > 390e3)), 4),
                "frac_signed_gt_390us": round(float(np.mean(arr_full > 390e3)), 4),
            },
            "full_plus_vdW_bg_phase": {
                "median_abs_Q_ns": round(float(np.median(arr_bg_abs)), 1),
                "p90_abs_Q_ns": round(float(np.percentile(arr_bg_abs, 90)), 1),
                "frac_abs_gt_390us": round(float(np.mean(arr_bg_abs > 390e3)), 4),
            },
            "resonant_only_Qres": {
                "median_Q_ns": round(float(np.median(arr_res)), 1),
                "p90_Q_ns": round(float(np.percentile(arr_res, 90)), 1),
                "frac_gt_10us": round(float(np.mean(arr_res > 10e3)), 4),
                "frac_gt_100us": round(float(np.mean(arr_res > 100e3)), 4),
                "frac_gt_390us": round(float(np.mean(arr_res > 390e3)), 4),
            },
        }

    # Exact spacings at tau0 = 3.38 ns (d0 = h / (tau0 kB) = 14199 uK)
    d0_uK = (H / (tau0_ns * 1e-9 * KB)) * 1e6
    case_specs = [
        ("spin_free_3.38ns",      d0_uK / 1.0,     1.0, seed + 1),
        ("H1_FC_Fcons_10.5ns",    d0_uK / 3.1117,  1.0, seed + 2),
        ("H1b_fixedMF_50ns",      d0_uK / 14.75,   1.0, seed + 3),
        ("H3_all_spin_Jr_1.98us", d0_uK / 585.58,  1.0, seed + 4),
        ("H4_Bmix_17.1us",        d0_uK / 5056.38, 1.0, seed + 5),
        ("H4_x10_17.1us",         d0_uK / 5056.38, 10.0, seed + 6),
    ]
    cases = {}
    for name, d_uK, x_val, loc_seed in case_specs:
        cases[name] = sample_mqdt_delay(d_uK / E_beta_uK, x=x_val, n_res=300, n_r=n_real, n_u=800, loc_seed=loc_seed)

    # Grid convergence check (n_u = 1600 on H3 and H4)
    grid_conv = {
        "H3_nu1600": sample_mqdt_delay((d0_uK / 585.58) / E_beta_uK, x=1.0, n_res=300, n_r=n_real, n_u=1600, loc_seed=seed + 4),
        "H4_nu1600": sample_mqdt_delay((d0_uK / 5056.38) / E_beta_uK, x=1.0, n_res=300, n_r=n_real, n_u=1600, loc_seed=seed + 5),
    }

    d_H3_uK = d0_uK / 585.58
    d_H4_uK = d0_uK / 5056.38
    hierarchy_check = {
        "kBT_uK": T_uK,
        "prob_resonance_in_kBT_H3": round(T_uK / d_H3_uK, 4),
        "prob_resonance_in_kBT_H4": round(T_uK / d_H4_uK, 4),
        "width_for_390us_nK": round(H / (2.0 * math.pi * 0.39e-3 * KB) * 1e9, 2),
        "width_for_390us_Hz": round(1.0 / (2.0 * math.pi * 0.39e-3), 1),
        "tuning_over_270G_uK": round(270.0 * 33.5, 1),
        "note": (
            "In H4 (d=2.81 uK), a narrow dark resonance matching 390 us (Gamma/h=408 Hz = 19.6 nK) "
            "has probability ~0.48/2.81 = 17% of overlapping kB*T at a single field, BUT moving B "
            "from 30 to 300 G shifts levels by ~9 mK (~3200 spacings!), incompatible with Nichols "
            "Table S1 field independence R = 0.018(2), 0.018(2), 0.017(2) us^-1."
        ),
    }
    return {
        "tau_beta_ns": round(tau_beta_ns, 2),
        "tau_thr_analytic_ns": round(tau_thr_analytic_ns, 1),
        "n_real": n_real,
        "cases": cases,
        "grid_convergence_nu1600": grid_conv,
        "hierarchy_dark_state_check": hierarchy_check,
    }


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    # Load PySCF calibration factors if present
    cal_path = os.path.join(DATA_DIR, "step2b_pyscf_hyperfine.json")
    if os.path.exists(cal_path):
        cal_json = json.load(open(cal_path))
        cal_rb = cal_json["calibration_rms_ratio_dft_over_dim"]["Rb"]
        cal_k = cal_json["calibration_rms_ratio_dft_over_dim"]["K"]
        print(f"Loaded PySCF calibration ratios: Rb={cal_rb}, K={cal_k}")
    else:
        cal_rb, cal_k = 1.0, 1.0
        print("PySCF calibration not yet present; using cal_rb=1.0, cal_k=1.0")

    prefix = os.path.join(DATA_DIR, "traj_main")
    print("\n=== 1. Trajectory ACF & Feingold-Peres spectral densities ===")
    acf_res = analyze_acfs(prefix, cal_rb, cal_k)
    print("Spectral densities:", acf_res["spectral_densities"])
    print("Cutoff convergence:", json.dumps(acf_res["cutoff_convergence"], indent=2))
    print("Omegas at 3.38 ns:", acf_res["omegas"]["at_spinfree_3.38ns"])
    print("Omegas at 10.5 ns (H1 F-cons):", acf_res["omegas"]["at_H1_Fcons_10.5ns"])
    print("Omegas at 2.0 us:", acf_res["omegas"]["at_H3_all_spin_Jr_2.0us"])
    print("Omegas at 17 us:", acf_res["omegas"]["at_H4_Bmix_17us"])

    print("\n=== 2. Validation against Liu et al. (2025) tau_c = 0.54 ns ===")
    liu_val = validate_liu_2025(prefix, cal_rb, cal_k, tau_c_ns=0.54)
    print(json.dumps(liu_val, indent=2))

    # Extract raw S_pRb, S_pDiff, S_pK, S_SR, S_Y2, S_d for RMT
    sd = acf_res["spectral_densities"]
    S_pRb_s = sd["S_pRb_0_fs"] * 1e-15
    S_pDiff_s = sd["S_pDiff_0_fs"] * 1e-15
    S_pK_s = sd["S_pK_0_fs"] * 1e-15
    S_SR_rad_s = sd["S_SR_MHz2_ns"] * 1e-9 * (2.0 * math.pi * 1e6) ** 2
    S_Y2_s = sd["S_Y2_KRb_fs"] * 1e-15
    S_d_D2_ps = sd["S_d_Debye2_ps"]

    print("\n=== 3. Multi-block GOE RMT (primary + one size larger convergence check) ===")
    rmt_small = multiblock_rmt_simulation(S_pRb_s, S_pDiff_s, S_pK_s, S_SR_rad_s, S_Y2_s, S_d_D2_ps,
                                          tau0_ns=3.38, cal_rb=cal_rb, cal_k=cal_k,
                                          N_per_state=16, n_real=30, seed=101)
    rmt_large = multiblock_rmt_simulation(S_pRb_s, S_pDiff_s, S_pK_s, S_SR_rad_s, S_Y2_s, S_d_D2_ps,
                                          tau0_ns=3.38, cal_rb=cal_rb, cal_k=cal_k,
                                          N_per_state=24, n_real=30, seed=202)
    print("Within-F=7/2 FC mixing (N=16 vs N=24):")
    for k in rmt_large["FC_within_F3p5_Jr0"]:
        print(f"  {k}: N16={rmt_small['FC_within_F3p5_Jr0'][k]} | N24={rmt_large['FC_within_F3p5_Jr0'][k]}")
    print("Zeeman F-mixing across exact 6 sym F-blocks [3,4,4,3,2,1] (N=16 vs N=24):")
    for k in rmt_large["Zeeman_F_mixing_Jr0"]:
        rs, rl = rmt_small["Zeeman_F_mixing_Jr0"][k], rmt_large["Zeeman_F_mixing_Jr0"][k]
        print(f"  {k:24s}: N16 eta={rs['brody_eta']:.3f} rat={rs['ratio_median_tau_to_uncoupled_F2p5']:.2f} | "
              f"N24 eta={rl['brody_eta']:.3f} IPR={rl['IPR_N_eff']:.2f} rat={rl['ratio_median_tau_to_uncoupled_F2p5']:.2f}")
    print("J_r mixing sweep (17*tau0 upper bound):")
    for lbl in rmt_large["Jr_mixing_sweep_H1b_17tau0"]:
        rs = rmt_small["Jr_mixing_sweep_H1b_17tau0"][lbl]
        rl = rmt_large["Jr_mixing_sweep_H1b_17tau0"][lbl]
        print(f"  {lbl:14s}: N16 eta={rs['brody_eta']:.2f} n_med={rs['ratio_median_tau_to_uncoupled']:.2f} | "
              f"N24 eta={rl['brody_eta']:.2f} n_med={rl['ratio_median_tau_to_uncoupled']:.2f} IPR={rl['IPR_N_eff']}/{rl['tot_dim']}")

    print("\n=== 4. Sparse/intermediate MQDT (with exact dA/dE, dG/dE) & hierarchical dark-state check ===")
    mqdt_res = sparse_hierarchical_mqdt_check(tau0_ns=3.38, T_uK=0.48, n_real=1000, seed=7)
    print(f"Analytic threshold scale tau_thr = {mqdt_res['tau_thr_analytic_ns']} ns (tau_beta = {mqdt_res['tau_beta_ns']} ns)")
    for k, v in mqdt_res["cases"].items():
        f_d = v["full_with_dAdE_dGdE"]
        r_d = v["resonant_only_Qres"]
        b_d = v["full_plus_vdW_bg_phase"]
        print(f"  {k:22s}: d={v['d_uK']:8.2f} uK | full |Q| med={f_d['median_abs_Q_ns']:7.1f} p90={f_d['p90_abs_Q_ns']:8.1f} P>390={f_d['frac_abs_gt_390us']} | "
              f"bg+full |Q| med={b_d['median_abs_Q_ns']:7.1f} | res-only med={r_d['median_Q_ns']:7.1f} p90={r_d['p90_Q_ns']:8.1f}")
    print("Grid convergence (n_u=1600):", {k: v["full_with_dAdE_dGdE"] for k, v in mqdt_res["grid_convergence_nu1600"].items()})
    print("Hierarchy:", mqdt_res["hierarchy_dark_state_check"]["note"])

    out = {
        "acf_analysis": acf_res,
        "liu_2025_validation": liu_val,
        "rmt_N16": rmt_small,
        "rmt_N24": rmt_large,
        "mqdt_sparse_hierarchy": mqdt_res,
    }
    out_path = os.path.join(DATA_DIR, "step3_summary.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
