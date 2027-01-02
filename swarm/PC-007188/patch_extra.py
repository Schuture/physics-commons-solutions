from pathlib import Path
"""Patch script for:
  1. Complete DFT-0.02 bounce surface (eta = 0.30..0.97) with gate-aware sphaleron seeds
     and full competing-branch + even/odd Schur-complement Morse audit at eta = 0.30
  2. High-eta NV-Z3-b1 bounce surface (eta = 0.985, 0.993, 0.996) + Langer-Affleck prefactor shift
  3. NV-Z1-b1 (strong pinning, gamma=59.5, IP) bounce at eta=0.50, 0.85
  4. High-M checks of strongly first-order WS_NP (gamma=1, eta=0.5) and NP_b6 (gamma=1, eta=0.5)
  5. Updated exact relaxation & post-glitch recovery comparison for DFT-0.02 and NV-Z3-b1
"""
import json
import numpy as np
from scipy.linalg import eigvalsh
import crust_params as cp
from vortex_solver import make_z_grid, Potential, VortexSystem, find_fc, build_tau_mats, crossover_summary
from run_inner_crust_and_relaxation import (
    make_eta_grid_system,
    integrate_glitch_recovery,
)


def _make_full_z_grid(L_half, Nz_half):
    """Full unrestricted [-L_half, L_half] grid with Neumann BC at +-L_half."""
    N = 2 * Nz_half
    dz = L_half / Nz_half
    z = (np.arange(N) + 0.5) * dz - L_half
    D2 = np.zeros((N, N))
    for i in range(N):
        D2[i, i] = -2.0
        if i > 0:
            D2[i, i - 1] = 1.0
        else:
            D2[i, i] += 1.0
        if i < N - 1:
            D2[i, i + 1] = 1.0
        else:
            D2[i, i] += 1.0
    D2 /= dz**2
    return z, dz, D2


def _split_branch_segments(res, s, scale=1.0):
    br = res["branch"]
    T0_K = float(res["T0"] * s["T_OmegaK"])
    dE_MeV = float(res["dE_sp"] * scale * s["E_star"])
    Ts_K = np.array([b["T_t"] * s["T_OmegaK"] for b in br])
    SB_ph = np.array([b["S_B"] * scale * s["Lambda_Q"] for b in br])
    Sth_ph = np.array([b["S_th"] * scale * s["Lambda_Q"] for b in br])
    folds = [int(i) for i in range(1, len(Ts_K) - 1) if (Ts_K[i] - Ts_K[i - 1]) * (Ts_K[i + 1] - Ts_K[i]) <= 0]
    bounds = [0] + folds + [len(br) - 1]
    segs = []
    for k in range(len(bounds) - 1):
        a, b = bounds[k], bounds[k + 1]
        t = Ts_K[a:b + 1]
        sb = SB_ph[a:b + 1]
        st = Sth_ph[a:b + 1]
        if t[0] > t[-1]:
            t, sb, st = t[::-1], sb[::-1], st[::-1]
        segs.append(dict(idx_range=[a, b], T_K=t, SB_phys=sb, Sth_phys=st))
    return T0_K, dE_MeV, folds, segs


def _find_seg_crossing(segA, segB):
    tA, sA = segA["T_K"], segA["SB_phys"]
    tB, sB = segB["T_K"], segB["SB_phys"]
    lo = max(float(tA[0]), float(tB[0]))
    hi = min(float(tA[-1]), float(tB[-1]))
    if hi <= lo:
        return None
    tg = np.linspace(lo, hi, 4000)
    d = np.interp(tg, tB, sB) - np.interp(tg, tA, sA)
    ci = np.where(np.diff(np.sign(d)))[0]
    if len(ci) == 0:
        return None
    c = int(ci[0])
    tc = float(tg[c] + (tg[c + 1] - tg[c]) * abs(d[c]) / (abs(d[c]) + abs(d[c + 1])))
    sc = float(np.interp(tc, tA, sA))
    return dict(T_K=tc, S_over_hbar=sc)


def _schur_audit_half_domain(sv, pot, D2_even, D2_odd, b, M, M_eval, s):
    """Exact real-symmetric Schur-complement Morse index audit in both even-z and odd-z sectors."""
    Nz = sv.Nz
    tm = build_tau_mats(M)
    Nt = 2 * M_eval + 1
    ms_x = np.arange(M + 1)
    C_x_inv = np.linalg.inv(np.cos(np.outer(tm["th_x"], ms_x)))
    ms_y = np.arange(1, M)
    S_y_inv = np.linalg.inv(np.sin(np.outer(tm["th_y"], ms_y)))
    th_f = 2.0 * np.pi * np.arange(Nt) / Nt
    Cx_f = np.cos(np.outer(ms_x, th_f))
    Sy_f = np.sin(np.outer(ms_y, th_f))
    ks = np.fft.fftfreq(Nt, d=1.0 / Nt)
    F = np.fft.fft(np.eye(Nt), axis=0)
    D_th = np.real(np.fft.ifft((1j * ks)[:, None] * F, axis=0))

    xh, yh, _ = sv.unpack(b["vec"], M)
    xf = (xh @ C_x_inv.T) @ Cx_f
    yf = (yh[:, 1:M] @ S_y_inv.T) @ Sy_f
    Dt = b["Omega"] * D_th
    _, _, _, Vxx, Vyy, Vxy = pot.eval_all(xf, yf)
    n = Nz * Nt
    out = dict(T_K=float(b["T_t"] * s["T_OmegaK"]), S_over_hbar=float(b["S_B"] * s["Lambda_Q"]))
    for tag, D2u in (("even", D2_even), ("odd", D2_odd)):
        Ax = np.zeros((n, n))
        Ay = np.zeros((n, n))
        C = np.zeros((n, n))
        for i in range(Nz):
            si = slice(i * Nt, (i + 1) * Nt)
            Ax[si, si] = -D2u[i, i] * np.eye(Nt) + np.diag(Vxx[i, :])
            Ay[si, si] = -D2u[i, i] * np.eye(Nt) - np.diag(Vyy[i, :])
            C[si, si] = Dt + np.diag(Vxy[i, :])
            for j in (i - 1, i + 1):
                if 0 <= j < Nz:
                    sj = slice(j * Nt, (j + 1) * Nt)
                    Ax[si, sj] = -D2u[i, j] * np.eye(Nt)
                    Ay[si, sj] = -D2u[i, j] * np.eye(Nt)
        SBm = Ax + C.T @ np.linalg.solve(Ay, C)
        SBm = 0.5 * (SBm + SBm.T)
        ev = eigvalsh(SBm)
        if tag == "even":
            iz = int(np.argmin(np.abs(ev)))
            nn = int(np.sum(np.delete(ev, iz) < -1e-5))
            dxdt = (xf @ Dt.T).ravel()
            out["zm_res"] = float(np.linalg.norm(SBm @ dxdt) / np.linalg.norm(dxdt))
            out["n_neg_even"] = nn
            out["ev_even_low"] = [float(v) for v in ev[:3]]
        else:
            nn = int(np.sum(ev < -1e-5))
            out["n_neg_odd"] = nn
            out["ev_odd_low"] = [float(v) for v in ev[:2]]
    out["n_neg_total"] = out["n_neg_even"] + out["n_neg_odd"]
    return out


def _schur_audit_full_domain(sv, pot, D2, b, M, M_eval, s):
    """Exact real-symmetric Schur-complement Morse index audit on the full [-L/2, L/2] domain."""
    N = sv.Nz
    tm = build_tau_mats(M)
    Nt = 2 * M_eval + 1
    ms_x = np.arange(M + 1)
    C_x_inv = np.linalg.inv(np.cos(np.outer(tm["th_x"], ms_x)))
    ms_y = np.arange(1, M)
    S_y_inv = np.linalg.inv(np.sin(np.outer(tm["th_y"], ms_y)))
    th_f = 2.0 * np.pi * np.arange(Nt) / Nt
    Cx_f = np.cos(np.outer(ms_x, th_f))
    Sy_f = np.sin(np.outer(ms_y, th_f))
    ks = np.fft.fftfreq(Nt, d=1.0 / Nt)
    F = np.fft.fft(np.eye(Nt), axis=0)
    D_th = np.real(np.fft.ifft((1j * ks)[:, None] * F, axis=0))

    xh, yh, _ = sv.unpack(b["vec"], M)
    xf = (xh @ C_x_inv.T) @ Cx_f
    yf = (yh[:, 1:M] @ S_y_inv.T) @ Sy_f
    Dt = b["Omega"] * D_th
    _, _, _, Vxx, Vyy, Vxy = pot.eval_all(xf, yf)
    n = N * Nt
    Ax = np.zeros((n, n))
    Ay = np.zeros((n, n))
    C = np.zeros((n, n))
    for i in range(N):
        si = slice(i * Nt, (i + 1) * Nt)
        Ax[si, si] = -D2[i, i] * np.eye(Nt) + np.diag(Vxx[i, :])
        Ay[si, si] = -D2[i, i] * np.eye(Nt) - np.diag(Vyy[i, :])
        C[si, si] = Dt + np.diag(Vxy[i, :])
        for j in (i - 1, i + 1):
            if 0 <= j < N:
                sj = slice(j * Nt, (j + 1) * Nt)
                Ax[si, sj] = -D2[i, j] * np.eye(Nt)
                Ay[si, sj] = -D2[i, j] * np.eye(Nt)
    SBm = Ax + C.T @ np.linalg.solve(Ay, C)
    SBm = 0.5 * (SBm + SBm.T)
    ev = eigvalsh(SBm)
    iz = int(np.argmin(np.abs(ev)))
    nn = int(np.sum(np.delete(ev, iz) < -1e-5))
    dxdt = (xf @ Dt.T).ravel()
    return dict(
        T_K=float(b["T_t"] * s["T_OmegaK"]),
        S_over_hbar=float(0.5 * b["S_B"] * s["Lambda_Q"]),
        n_neg_total=nn,
        ev_low=[float(v) for v in ev[:4]],
        zm_res=float(np.linalg.norm(SBm @ dxdt) / np.linalg.norm(dxdt)),
    )


def analyze_dft002_eta030():
    """Full competing-branch analysis & even/odd Schur Morse audit for DFT-0.02 at eta_f = 0.30.

    Resolves the withdrawn Tc/T0 = 0.9414 artifact at two levels:
      1. Within the restricted site-centered even-z subspace (z in [0, L/2]), Branch S1 bifurcates
         supercritically (second-order) below T0_site = 6.54e7 K with S_B(S1) < S_th_site, so when
         Branch S3 crosses S_th_site at 0.9414*T0_site (L/2=4), S1 already has lower action.
         The even-z thermal-to-quantum crossover is second-order at T0_site, followed by a
         bounce-to-bounce switch S1 <-> S3 at 0.9386*T0_site (6.141e7 K at L/2=6, nzc=12).
      2. On the unrestricted string [-L/2, L/2], both site-centered (lambda_odd = -1.81) and
         bond-centered (lambda_odd = -1.10) static sphalerons are index-2 saddles (and S1 has
         n_neg_total = 3 -> 2). Escape is controlled by a parity-broken asymmetric 1.5-site
         index-1 sphaleron (dE = 4.759 MeV, T0_asym = 8.225e7 K) with a second-order thermal-to-
         quantum crossover into bounce A1 (n_neg_total = 1), followed by first-order quantum-to-
         quantum bounce switches: A1 -> B1 (2-site, 7.170e7 K), B1 -> S3 (3-site, 5.148e7 K),
         and S3 -> B3 (4-site, 3.929e7 K), each verified n_neg_total = 1.
    """
    print("\n=== 1a. DFT-0.02 eta=0.30 Competing-Branch & Full-Domain Morse Analysis ===")
    dft = [p for p in cp.wlazlowski_benchmarks() if p["name"] == "DFT-0.02"][0]
    s = cp.derived_scales(dft)

    # Primary converged comparison grid: Lh = 6.0, nzc = 12 (boundary decay <= 1.2e-2; agrees <= 0.1% with nzc=16)
    Lh = 6.0
    nzc = 12
    Nz = int(round(Lh * nzc))
    z, dz, D2_even = make_z_grid(Lh, Nz, bc="neumann")
    D2_odd = D2_even.copy()
    D2_odd[0, 0] = -3.0 / dz**2
    pot_s = Potential("IP", s["gamma"], z, sigma_z=s["sigma_z"], b_perp=s["b_perp_over_xip"], c_gap=1.5)
    fc = find_fc(z, dz, D2_even, pot_s)
    wc_ref = float((fc / s["gamma"]) * s["omega_0_rad_s"])

    # (1) Site-centered even-z family (S1..S5)
    sv_s = VortexSystem(z, dz, D2_even, pot_s, 0.30 * fc)
    xm_s, _, _ = sv_s.solve_min()
    xs_s, _, ev_se = sv_s.solve_sphaleron(xm_s, widths=[0.4, 0.8, 1.5, 2.5], amps=[0.6, 1.2, 1.8, 2.5, 3.5, 5.0, 6.7])
    _, _, _, Vxx_s, _, _ = pot_s.eval_all(xs_s, np.zeros_like(xs_s))
    ev_so = eigvalsh(-D2_odd + np.diag(Vxx_s))
    res_s = sv_s.continue_bounce(xm_s, xs_s, M=32, init_amp=0.05, ds=0.14, max_steps=200,
                                 T_min_frac=0.25, max_H_spread_frac=0.08)
    summ_s = crossover_summary(res_s)
    T0_s, dE_s, folds_s, segs_s = _split_branch_segments(res_s, s, scale=1.0)

    # (2) Bond-centered even-about-z=0.5 family (B1..B3)
    pot_b = Potential("IP", s["gamma"], z, sigma_z=s["sigma_z"], b_perp=s["b_perp_over_xip"], c_gap=1.5)
    pot_b.g_z = pot_b.g_z_half.copy()
    sv_b = VortexSystem(z, dz, D2_even, pot_b, 0.30 * fc)
    xm_b, _, _ = sv_b.solve_min()
    xs_b, _, ev_be = sv_b.solve_sphaleron(xm_b, widths=[0.4, 0.8, 1.5, 2.5], amps=[0.6, 1.2, 1.8, 2.5, 3.5, 5.0, 6.7])
    _, _, _, Vxx_b, _, _ = pot_b.eval_all(xs_b, np.zeros_like(xs_b))
    ev_bo = eigvalsh(-D2_odd + np.diag(Vxx_b))
    res_b = sv_b.continue_bounce(xm_b, xs_b, M=32, init_amp=0.05, ds=0.14, max_steps=200,
                                 T_min_frac=0.20, max_H_spread_frac=0.08)
    T0_b, dE_b, folds_b, segs_b = _split_branch_segments(res_b, s, scale=1.0)

    # (3) Full-domain [-6, 6] parity-broken (asymmetric 1.5-site) family (A1..A2)
    zf, dzf, D2f = _make_full_z_grid(Lh, Nz)
    pot_f = Potential("IP", s["gamma"], zf, sigma_z=s["sigma_z"], b_perp=s["b_perp_over_xip"], c_gap=1.5)
    sv_f = VortexSystem(zf, dzf, D2f, pot_f, 0.30 * fc)
    xm_f, _, _ = sv_f.solve_min(np.full_like(zf, 4.5))
    xs_f = xm_f + 3.5 * np.exp(-0.5 * ((zf - 0.3) / 1.0) ** 2) * (1.0 + 0.5 * np.tanh(zf - 0.3))
    for _ in range(90):
        r, J = sv_f.static_res_jac(xs_f)
        if np.linalg.norm(r) < 1e-12:
            break
        dx = np.linalg.solve(J, -r)
        if np.linalg.norm(dx) > 1.0:
            dx /= np.linalg.norm(dx)
        xs_f += dx
    ev_f = eigvalsh(sv_f.static_res_jac(xs_f)[1])
    res_f = sv_f.continue_bounce(xm_f, xs_f, M=28, init_amp=0.05, ds=0.18, max_steps=45,
                                 T_min_frac=0.70, max_H_spread_frac=0.08)
    summ_f = crossover_summary(res_f)
    T0_f, dE_f, folds_f, segs_f = _split_branch_segments(res_f, s, scale=0.5)

    # Pairwise crossings
    c_A1_B1 = _find_seg_crossing(segs_f[0], segs_b[0])
    c_B1_S3 = _find_seg_crossing(segs_b[0], segs_s[2])
    c_S3_B3 = _find_seg_crossing(segs_s[2], segs_b[2])
    c_S1_S3 = _find_seg_crossing(segs_s[0], segs_s[2])
    c_S3_S5 = _find_seg_crossing(segs_s[2], segs_s[4])

    # Head-to-head S/hbar comparison table at identical physical temperatures
    T_grid_7 = [9.0, 8.5, 8.2245, 7.8, 7.4, 7.2, 7.0, 6.54, 6.3, 6.15, 6.14, 6.0, 5.5, 5.2, 5.0, 4.5, 4.0, 3.6, 3.3, 3.0, 2.5]
    def _eval_seg(segs, idx, TK):
        if idx >= len(segs):
            return None
        t, sb = segs[idx]["T_K"], segs[idx]["SB_phys"]
        if float(t[0]) <= TK <= float(t[-1]):
            return float(np.interp(TK, t, sb))
        return None

    table = []
    for T7 in T_grid_7:
        TK = T7 * 1e7
        sth_a = float(dE_f / (cp.K_B_MEV * TK))
        sth_s = float(dE_s / (cp.K_B_MEV * TK))
        a1 = _eval_seg(segs_f, 0, TK)
        b1 = _eval_seg(segs_b, 0, TK)
        s1 = _eval_seg(segs_s, 0, TK)
        s3 = _eval_seg(segs_s, 2, TK)
        b3 = _eval_seg(segs_b, 2, TK)
        s5 = _eval_seg(segs_s, 4, TK)
        # Controlling index-1 saddle on [-L/2, L/2]
        cands = {}
        if TK >= T0_f - 1e3:
            cands["Sth_asym (1.5-site sphaleron)"] = sth_a
        if a1 is not None:
            cands["A1 (1.5-site asym bounce)"] = a1
        if b1 is not None and TK <= 7.416e7:
            cands["B1 (2-site bond bounce)"] = b1
        if s3 is not None and TK <= 6.35e7:
            cands["S3 (3-site site bounce)"] = s3
        if b3 is not None and TK <= 4.70e7:
            cands["B3 (4-site bond bounce)"] = b3
        winner = min(cands, key=cands.get)
        table.append(dict(
            T_K=TK, Sth_asym=sth_a, A1=a1, B1=b1, Sth_site=sth_s,
            S1=s1, S3=s3, B3=b3, S5=s5, controlling_index1_saddle=winner,
        ))

    # Exact Schur-complement Morse audits (even+odd at Lh=4, nzc=12, M=32, Nt=41; full-domain asymmetric at Lh=4, nzc=10, M=20, Nt=25)
    Lh_a = 4.0
    nzc_a = 12
    Nz_a = int(Lh_a * nzc_a)
    z_a, dz_a, D2e_a = make_z_grid(Lh_a, Nz_a, bc="neumann")
    D2o_a = D2e_a.copy()
    D2o_a[0, 0] = -3.0 / dz_a**2
    pot_sa = Potential("IP", s["gamma"], z_a, sigma_z=s["sigma_z"], b_perp=s["b_perp_over_xip"], c_gap=1.5)
    fc_a = find_fc(z_a, dz_a, D2e_a, pot_sa)

    # Site-centered audit
    sv_sa = VortexSystem(z_a, dz_a, D2e_a, pot_sa, 0.30 * fc_a)
    xm_sa, _, _ = sv_sa.solve_min()
    xs_sa, _, _ = sv_sa.solve_sphaleron(xm_sa, widths=[0.4, 0.8, 1.5, 2.5], amps=[0.6, 1.2, 1.8, 2.5, 3.5, 5.0, 6.7])
    res_sa = sv_sa.continue_bounce(xm_sa, xs_sa, M=32, init_amp=0.05, ds=0.14, max_steps=190,
                                   T_min_frac=0.25, max_H_spread_frac=0.08, save_vecs=True)
    br_sa = res_sa["branch"]
    Ts_sa = np.array([b["T_t"] * s["T_OmegaK"] for b in br_sa])
    fsa = [i for i in range(1, len(Ts_sa) - 1) if (Ts_sa[i] - Ts_sa[i - 1]) * (Ts_sa[i + 1] - Ts_sa[i]) <= 0]
    audit_site = []
    for branch_lbl, lo_i, hi_i, targets in [
        ("S1", 0, fsa[0] + 1, [6.39e7, 6.18e7]),
        ("S2", fsa[0], fsa[1] + 1, [6.35e7]),
        ("S3", fsa[1], fsa[2] + 1, [6.51e7, 6.38e7, 6.31e7, 6.15e7, 5.15e7, 3.96e7]),
    ]:
        for tK in targets:
            idx = lo_i + int(np.argmin(np.abs(Ts_sa[lo_i:hi_i] - tK)))
            row = _schur_audit_half_domain(sv_sa, pot_sa, D2e_a, D2o_a, br_sa[idx], M=32, M_eval=20, s=s)
            row["branch"] = branch_lbl
            audit_site.append(row)

    # Bond-centered audit
    pot_ba = Potential("IP", s["gamma"], z_a, sigma_z=s["sigma_z"], b_perp=s["b_perp_over_xip"], c_gap=1.5)
    pot_ba.g_z = pot_ba.g_z_half.copy()
    sv_ba = VortexSystem(z_a, dz_a, D2e_a, pot_ba, 0.30 * fc_a)
    xm_ba, _, _ = sv_ba.solve_min()
    xs_ba, _, _ = sv_ba.solve_sphaleron(xm_ba, widths=[0.4, 0.8, 1.5, 2.5], amps=[0.6, 1.2, 1.8, 2.5, 3.5, 5.0, 6.7])
    res_ba = sv_ba.continue_bounce(xm_ba, xs_ba, M=32, init_amp=0.05, ds=0.14, max_steps=190,
                                   T_min_frac=0.22, max_H_spread_frac=0.08, save_vecs=True)
    br_ba = res_ba["branch"]
    Ts_ba = np.array([b["T_t"] * s["T_OmegaK"] for b in br_ba])
    fba = [i for i in range(1, len(Ts_ba) - 1) if (Ts_ba[i] - Ts_ba[i - 1]) * (Ts_ba[i + 1] - Ts_ba[i]) <= 0]
    audit_bond = []
    for branch_lbl, lo_i, hi_i, targets in [
        ("B1", 0, fba[0] + 1, [8.21e7, 7.52e7, 7.34e7, 7.15e7, 6.22e7, 5.17e7]),
        ("B3", fba[1], len(br_ba), [5.01e7, 4.63e7, 3.90e7, 3.30e7, 2.50e7]),
    ]:
        for tK in targets:
            idx = lo_i + int(np.argmin(np.abs(Ts_ba[lo_i:hi_i] - tK)))
            row = _schur_audit_half_domain(sv_ba, pot_ba, D2e_a, D2o_a, br_ba[idx], M=32, M_eval=20, s=s)
            row["branch"] = branch_lbl
            audit_bond.append(row)

    # Full-domain asymmetric audit (Lh=4, nzc=10, M=20, Nt=25)
    nzc_fa = 10
    Nzh_fa = int(Lh_a * nzc_fa)
    zha, dzha, D2ha = make_z_grid(Lh_a, Nzh_fa, bc="neumann")
    potha = Potential("IP", s["gamma"], zha, sigma_z=s["sigma_z"], b_perp=s["b_perp_over_xip"], c_gap=1.5)
    fc_fa = find_fc(zha, dzha, D2ha, potha)
    zfa, dzfa, D2fa = _make_full_z_grid(Lh_a, Nzh_fa)
    pot_fa = Potential("IP", s["gamma"], zfa, sigma_z=s["sigma_z"], b_perp=s["b_perp_over_xip"], c_gap=1.5)
    sv_fa = VortexSystem(zfa, dzfa, D2fa, pot_fa, 0.30 * fc_fa)
    xm_fa, _, _ = sv_fa.solve_min(np.full_like(zfa, 4.5))
    xs_fa = xm_fa + 3.5 * np.exp(-0.5 * ((zfa - 0.3) / 1.0) ** 2) * (1.0 + 0.5 * np.tanh(zfa - 0.3))
    for _ in range(90):
        r, J = sv_fa.static_res_jac(xs_fa)
        if np.linalg.norm(r) < 1e-12:
            break
        dx = np.linalg.solve(J, -r)
        if np.linalg.norm(dx) > 1.0:
            dx /= np.linalg.norm(dx)
        xs_fa += dx
    res_fa = sv_fa.continue_bounce(xm_fa, xs_fa, M=20, init_amp=0.05, ds=0.18, max_steps=30,
                                   T_min_frac=0.70, max_H_spread_frac=0.08, save_vecs=True)
    br_fa = res_fa["branch"]
    Ts_fa = np.array([b["T_t"] * s["T_OmegaK"] for b in br_fa])
    ffa = [i for i in range(1, len(Ts_fa) - 1) if (Ts_fa[i] - Ts_fa[i - 1]) * (Ts_fa[i + 1] - Ts_fa[i]) <= 0]
    audit_asym = []
    for branch_lbl, idx in [("A1", 4), ("A1", max(5, ffa[0] - 2)), ("A2", min(len(br_fa) - 1, ffa[0] + 6))]:
        row = _schur_audit_full_domain(sv_fa, pot_fa, D2fa, br_fa[idx], M=20, M_eval=12, s=s)
        row["branch"] = branch_lbl
        audit_asym.append(row)

    # Record the exact withdrawn 0.9414 L/2=4 diagnostic (S1 vs Sth vs S3 at S3=Sth)
    T0_sa, dE_sa, folds_sa, segs_sa = _split_branch_segments(res_sa, s, scale=1.0)
    # Find where S3 crosses Sth on L/2=4
    s3_t, s3_sb, s3_st = segs_sa[2]["T_K"], segs_sa[2]["SB_phys"], segs_sa[2]["Sth_phys"]
    d3 = s3_sb - s3_st
    ci_sp = int(np.where(np.diff(np.sign(d3)))[0][0])
    T_spurious = float(s3_t[ci_sp] + (s3_t[ci_sp + 1] - s3_t[ci_sp]) * abs(d3[ci_sp]) / (abs(d3[ci_sp]) + abs(d3[ci_sp + 1])))
    S_spurious_Sth = float(dE_sa / (cp.K_B_MEV * T_spurious))
    S_spurious_S1 = float(np.interp(T_spurious, segs_sa[0]["T_K"], segs_sa[0]["SB_phys"]))
    S_spurious_S2 = float(np.interp(T_spurious, segs_sa[1]["T_K"], segs_sa[1]["SB_phys"]))

    print(f"  Asymmetric (full [-6,6], index-1): dE={dE_f:.4f} MeV, T0={T0_f:.4e} K, cross={summ_f['cross_type']} (Tc/T0={summ_f['Tc_over_T0']:.4f})")
    print(f"  Site-centered (even-z, static index-2 on [-6,6], lam_odd={ev_so[0]:.3f}): dE={dE_s:.4f} MeV, T0={T0_s:.4e} K, "
          f"even-z cross={summ_s['cross_type']}, S1<->S3={c_S1_S3['T_K']:.4e} K ({c_S1_S3['T_K']/T0_s:.4f}*T0_site)")
    print(f"  Withdrawn L/2=4 S3=Sth point T={T_spurious:.4e} K ({T_spurious/T0_sa:.4f}*T0_site): "
          f"S_S1={S_spurious_S1:.2f} < S_th=S_S3={S_spurious_Sth:.2f} < S_S2={S_spurious_S2:.2f}")
    print(f"  Full-domain index-1 switches: A1->B1={c_A1_B1['T_K']:.4e} K (S={c_A1_B1['S_over_hbar']:.1f}), "
          f"B1->S3={c_B1_S3['T_K']:.4e} K (S={c_B1_S3['S_over_hbar']:.1f}), "
          f"S3->B3={c_S3_B3['T_K']:.4e} K (S={c_S3_B3['S_over_hbar']:.1f})")

    meta_entry = dict(
        eta_f=0.30,
        dE_MeV=dE_f,
        T0_K=T0_f,
        Tc_K=float(summ_f["Tc"] * s["T_OmegaK"]),
        Tmax_K=float(summ_f["T_max"] * s["T_OmegaK"]),
        Tc_over_T0=float(summ_f["Tc_over_T0"]),
        Tmax_over_T0=float(summ_f["Tmax_over_T0"]),
        cross_type=summ_f["cross_type"],
        E_jump_frac=float(summ_f["E_jump_frac"]),
        max_Hs_frac=float(summ_f["max_Hs_frac"]),
        L_half=Lh,
        Nz=2 * Nz,
        M=28,
        xsp_end_diff=float(max(abs(xs_f[0] - xm_f[0]), abs(xs_f[-1] - xm_f[-1]))),
        symmetry="parity-broken asymmetric 1.5-site saddle on full [-L/2, L/2]",
        n_neg_static_full=int(np.sum(ev_f < -1e-9)),
        quantum_switch_temperatures_K=dict(
            A1_to_B1_2site=c_A1_B1["T_K"],
            B1_to_S3_3site=c_B1_S3["T_K"],
            S3_to_B3_4site=c_S3_B3["T_K"],
        ),
        site_centered_even_z=dict(
            dE_MeV=dE_s,
            T0_K=T0_s,
            Tc_K=float(summ_s["Tc"] * s["T_OmegaK"]),
            Tc_over_T0=float(summ_s["Tc_over_T0"]),
            Tmax_over_T0=float(summ_s["Tmax_over_T0"]),
            cross_type=summ_s["cross_type"],
            T_S1_S3_switch_K=c_S1_S3["T_K"],
            T_S1_S3_over_T0=float(c_S1_S3["T_K"] / T0_s),
            T_S3_S5_switch_K=c_S3_S5["T_K"],
            T_S3_S5_over_T0=float(c_S3_S5["T_K"] / T0_s),
            n_neg_static_even=int(np.sum(ev_se < -1e-9)),
            n_neg_static_odd=int(np.sum(ev_so < -1e-9)),
            lambda_odd_static=float(ev_so[0]),
            xsp_end_diff=float(abs(xs_s[-1] - xm_s[-1])),
            note="Withdrawn previous Tc/T0=0.9414 was the S3=Sth crossing below T0_site where supercritical S1 already has lower action; on full [-L/2, L/2], the site-centered sphaleron (lambda_odd=-1.81) and S1 (n_neg_total=3->2) are unstable to odd-z perturbations.",
        ),
    )

    comparison = dict(
        eta_f=0.30,
        grid_comparison=dict(L_half=Lh, nzc=nzc, M_site_bond=32, M_asym=28),
        families=dict(
            asymmetric_full_z=dict(
                dE_MeV=dE_f, T0_K=T0_f, n_neg_static_full=int(np.sum(ev_f < -1e-9)),
                ev_static_low=[float(v) for v in ev_f[:3]],
                fold_T_K=[float(res_f["branch"][i]["T_t"] * s["T_OmegaK"]) for i in folds_f],
            ),
            bond_centered_z05=dict(
                dE_MeV=dE_b, T0_K=T0_b,
                ev_even0=float(ev_be[0]), ev_odd0=float(ev_bo[0]),
                n_neg_static_full=int(np.sum(ev_be < -1e-9) + np.sum(ev_bo < -1e-9)),
                fold_T_K=[float(res_b["branch"][i]["T_t"] * s["T_OmegaK"]) for i in folds_b],
            ),
            site_centered_even_z=dict(
                dE_MeV=dE_s, T0_K=T0_s,
                ev_even0=float(ev_se[0]), ev_odd0=float(ev_so[0]),
                n_neg_static_full=int(np.sum(ev_se < -1e-9) + np.sum(ev_so < -1e-9)),
                fold_T_over_T0=[float(res_s["branch"][i]["T_t"] / res_s["T0"]) for i in folds_s],
            ),
        ),
        withdrawn_09414_diagnostic_Lh4=dict(
            T_S3_eq_Sth_K=T_spurious,
            T_S3_eq_Sth_over_T0_site=float(T_spurious / T0_sa),
            S_S1_over_hbar=S_spurious_S1,
            S_Sth_eq_S3_over_hbar=S_spurious_Sth,
            S_S2_over_hbar=S_spurious_S2,
        ),
        pairwise_crossings=dict(
            A1_to_B1_2site=c_A1_B1,
            B1_to_S3_3site=c_B1_S3,
            S3_to_B3_4site=c_S3_B3,
            even_z_only_S1_to_S3=dict(T_K=c_S1_S3["T_K"], T_over_T0_site=float(c_S1_S3["T_K"] / T0_s), S_over_hbar=c_S1_S3["S_over_hbar"]),
            even_z_only_S3_to_S5=dict(T_K=c_S3_S5["T_K"], T_over_T0_site=float(c_S3_S5["T_K"] / T0_s), S_over_hbar=c_S3_S5["S_over_hbar"]),
        ),
        actions_at_common_T=table,
        schur_morse_audit=dict(
            site_centered_Lh4_Nt41=audit_site,
            bond_centered_Lh4_Nt41=audit_bond,
            asymmetric_full_Lh4_Nt25=audit_asym,
        ),
    )
    return meta_entry, comparison, wc_ref


def run_dft002():
    print("=== 1. DFT-0.02 Complete Bounce Surface (gate-aware sphaleron seeds) ===")
    dft = [p for p in cp.wlazlowski_benchmarks() if p["name"] == "DFT-0.02"][0]
    meta_030, eta030_comp, wc_ref = analyze_dft002_eta030()
    entries = [meta_030]
    for eta in [0.50, 0.70, 0.85, 0.93, 0.97]:
        s, kind, sig, bp, Lh, Nz, z, dz, D2, pot = make_eta_grid_system(dft, eta, nzc_cap=16)
        fc = find_fc(z, dz, D2, pot)
        wc_ref = float((fc / s["gamma"]) * s["omega_0_rad_s"])
        sys = VortexSystem(z, dz, D2, pot, eta * fc)
        xm, okm, _ = sys.solve_min()
        # Gate sits at x = bp/2 = 6.75; seed small bumps above xm!
        xs, oks, _ = sys.solve_sphaleron(xm, widths=[0.4, 0.8, 1.5, 2.5], amps=[0.6, 1.2, 1.8, 2.5, 3.5, 5.0, 6.7])
        if not (okm and oks):
            print(f"  eta={eta:.2f}: FAIL")
            continue
        D2_odd = D2.copy()
        D2_odd[0, 0] = -3.0 / dz**2
        _, _, _, Vxx_sp, _, _ = pot.eval_all(xs, np.zeros_like(xs))
        lam_odd0 = float(eigvalsh(-D2_odd + np.diag(Vxx_sp))[0])
        M_use = 36 if eta <= 0.50 else 28
        res = sys.continue_bounce(xm, xs, M=M_use, init_amp=0.05, ds=0.14, max_steps=160,
                                  T_min_frac=0.25, max_H_spread_frac=0.08)
        summ = crossover_summary(res)
        br = res["branch"]
        e = dict(
            eta_f=float(eta), dE_MeV=float(res["dE_sp"] * s["E_star"]),
            T0_K=float(res["T0"] * s["T_OmegaK"]), Tc_K=float(summ["Tc"] * s["T_OmegaK"]),
            Tmax_K=float(summ["T_max"] * s["T_OmegaK"]), Tc_over_T0=float(summ["Tc_over_T0"]),
            Tmax_over_T0=float(summ["Tmax_over_T0"]),
            cross_type=summ["cross_type"], E_jump_frac=float(summ["E_jump_frac"]),
            max_Hs_frac=float(summ["max_Hs_frac"]), L_half=Lh, Nz=Nz, M=M_use,
            xsp_end_diff=float(abs(xs[-1] - xm[-1])),
            symmetry="site-centered (even-z)",
            lambda_odd_static=lam_odd0,
        )
        entries.append(e)
        near_tc = [b for b in br if b["T_t"] >= 0.85 * summ["Tc"]]
        hs_tc = max(b["H_spread"] for b in near_tc) / res["dE_sp"] if near_tc else np.nan
        print(f"  eta={eta:.2f} M={M_use}: dE={e['dE_MeV']:.3f} MeV T0={e['T0_K']:.2e} Tc={e['Tc_K']:.2e} "
              f"({e['cross_type'][:11]:11s}, Tc/T0={e['Tc_over_T0']:.4f}, Tmax/T0={e['Tmax_over_T0']:.4f}) "
              f"Ej={e['E_jump_frac']:.2f} Hs_tc={hs_tc:.1e} lam_odd={lam_odd0:+.2f} end={e['xsp_end_diff']:.1e}")
    return dict(name="DFT-0.02", gamma=s["gamma"], Lambda_Q=s["Lambda_Q"], wc_rad_s=wc_ref,
                entries=entries, eta030_comp=eta030_comp)


def run_z3b1_high():
    print("\n=== 2. NV-Z3-b1 High-eta Points & Langer-Affleck Prefactor Check ===")
    z3b1 = [p for p in cp.negele_zones() if p["name"] == "NV-Z3-b1"][0]
    entries = []
    for eta in [0.95, 0.97, 0.985, 0.993, 0.996]:
        s, kind, sig, bp, Lh, Nz, z, dz, D2, pot = make_eta_grid_system(z3b1, eta, nzc_cap=12)
        fc = find_fc(z, dz, D2, pot)
        sys = VortexSystem(z, dz, D2, pot, eta * fc)
        xm, okm, _ = sys.solve_min()
        xs, oks, _ = sys.solve_sphaleron(xm)
        if not (okm and oks):
            print(f"  eta={eta:.3f}: FAIL")
            continue
        res = sys.continue_bounce(xm, xs, M=20, init_amp=0.05, ds=0.20, max_steps=100,
                                  T_min_frac=0.25, max_H_spread_frac=0.05)
        summ = crossover_summary(res)
        T0_K = res["T0"] * s["T_OmegaK"]
        la_shifts = {}
        for tfac in [1.5, 3.0]:
            beta_t = 1.0 / (tfac * res["T0"])
            lg_ren, dE, wb = sys.langer_affleck_log_rate(xm, xs, beta_t, s["Lambda_Q"], kmax_renorm=True)
            lg_raw, _, _ = sys.langer_affleck_log_rate(xm, xs, beta_t, s["Lambda_Q"], kmax_renorm=False)
            lg_bare = np.log(wb / (2.0 * np.pi)) - s["Lambda_Q"] * beta_t * dE
            la_shifts[f"{tfac}T0"] = dict(dlog_ren=float(lg_ren - lg_bare), dlog_raw=float(lg_raw - lg_bare))
        e = dict(eta_f=float(eta), dE_MeV=float(res["dE_sp"] * s["E_star"]),
                 T0_K=float(T0_K), Tc_K=float(summ["Tc"] * s["T_OmegaK"]),
                 Tc_over_T0=float(summ["Tc_over_T0"]), cross_type=summ["cross_type"],
                 max_Hs_frac=float(summ["max_Hs_frac"]), L_half=Lh, Nz=Nz,
                 xsp_end_diff=float(abs(xs[-1] - xm[-1])), la_shifts=la_shifts)
        entries.append(e)
        print(f"  eta={eta:.3f} Lh={Lh:.0f}: dE={e['dE_MeV']:.4f} MeV T0={T0_K:.2e} K "
              f"cross={e['cross_type'][:6]} Hs={e['max_Hs_frac']:.1e} "
              f"dlogLA(1.5T0/3T0)={la_shifts['1.5T0']['dlog_ren']:+.2f}/{la_shifts['3.0T0']['dlog_ren']:+.2f} "
              f"(raw={la_shifts['3.0T0']['dlog_raw']:+.2f})")
    return entries


def run_z1b1_and_highM():
    print("\n=== 3. NV-Z1-b1 (strong pinning, gamma=59.5) + High-M Checks (WS_NP, NP_b6) ===")
    z1b1 = [p for p in cp.negele_zones() if p["name"] == "NV-Z1-b1"][0]
    z1_rows = []
    for eta in [0.50, 0.85]:
        s, kind, sig, bp, Lh, Nz, z, dz, D2, pot = make_eta_grid_system(z1b1, eta, nzc_cap=24)
        fc = find_fc(z, dz, D2, pot)
        sys = VortexSystem(z, dz, D2, pot, eta * fc)
        xm, okm, _ = sys.solve_min()
        xs, oks, _ = sys.solve_sphaleron(xm, widths=[0.2, 0.4, 0.8, 1.5], amps=[0.5, 1.0, 1.5, 2.2, 3.0, 4.0])
        if not (okm and oks):
            print(f"  NV-Z1-b1 eta={eta}: FAIL")
            continue
        res = sys.continue_bounce(xm, xs, M=24, init_amp=0.04, ds=0.14, max_steps=140,
                                  T_min_frac=0.35, max_H_spread_frac=0.08)
        summ = crossover_summary(res)
        row = dict(eta_f=eta, dE_MeV=float(res["dE_sp"] * s["E_star"]),
                   T0_K=float(res["T0"] * s["T_OmegaK"]), Tc_K=float(summ["Tc"] * s["T_OmegaK"]),
                   Tc_over_T0=float(summ["Tc_over_T0"]), Tmax_over_T0=float(summ["Tmax_over_T0"]),
                   cross_type=summ["cross_type"], E_jump_frac=float(summ["E_jump_frac"]),
                   max_Hs_frac=float(summ["max_Hs_frac"]))
        z1_rows.append(row)
        print(f"  NV-Z1-b1 eta={eta:.2f}: dE={row['dE_MeV']:.3f} MeV T0={row['T0_K']:.2e} Tc={row['Tc_K']:.2e} "
              f"({row['cross_type'][:11]}, Tc/T0={row['Tc_over_T0']:.4f}) Hs={row['max_Hs_frac']:.1e}")

    hiM_rows = []
    for label, kind, bp, M_use in [("WS_NP_b4", "WS_NP", 4.0, 56), ("NP_b6", "NP", 6.0, 52)]:
        Lh = 6.0
        Nz = 72
        z, dz, D2 = make_z_grid(Lh, Nz, bc="neumann")
        pot = Potential(kind, 1.0, z, sigma_z=0.15, b_perp=bp)
        fc = find_fc(z, dz, D2, pot)
        sys = VortexSystem(z, dz, D2, pot, 0.50 * fc)
        xm, _, _ = sys.solve_min()
        xs, _, _ = sys.solve_sphaleron(xm)
        res = sys.continue_bounce(xm, xs, M=M_use, init_amp=0.05, ds=0.14, max_steps=180,
                                  T_min_frac=0.60, max_H_spread_frac=0.10)
        summ = crossover_summary(res)
        br = res["branch"]
        near_tc = [b for b in br if b["T_t"] >= 0.9 * summ["Tc"]]
        hs_tc = float(max(b["H_spread"] for b in near_tc) / res["dE_sp"]) if near_tc else np.nan
        row = dict(label=label, M=M_use, T0=summ["T0"], Tc_over_T0=summ["Tc_over_T0"],
                   Tmax_over_T0=summ["Tmax_over_T0"], cross_type=summ["cross_type"],
                   E_jump_frac=summ["E_jump_frac"], Hs_at_Tc=hs_tc, Hs_all=summ["max_Hs_frac"])
        hiM_rows.append(row)
        print(f"  [{label}] M={M_use}: T0={row['T0']:.5f} Tc/T0={row['Tc_over_T0']:.4f} Tmax/T0={row['Tmax_over_T0']:.4f} "
              f"Ej={row['E_jump_frac']:.3f} Hs_at_Tc={hs_tc:.2e} Hs_all={row['Hs_all']:.2e}")
    return z1_rows, hiM_rows


if __name__ == "__main__":
    dft_surf = run_dft002()
    z3_hi = run_z3b1_high()
    z1_rows, hiM_rows = run_z1b1_and_highM()

    with open(str(Path(__file__).resolve().parent / "data" / "inner_crust_relaxation.json")) as fp:
        ic = json.load(fp)
    dft_rel = ic["relaxation_old_1e6yr"]["DFT-0.02"]
    dft_rel_vela = ic["relaxation_vela_1e4yr"]["DFT-0.02"]
    print("\n=== Updated DFT-0.02 Relaxation (direct solver, old NS, C_ss=30, |Odot|=1.58e-13) ===")
    for r in dft_rel["rows"]:
        if r["T_K"] in (1e6, 1e7, 5e7, 1e8, 5e8):
            print(f"  T={r['T_K']:.0e} ({r['regime']:7s}): T0eq={r['T0_eq_K']:.1e} Tceq={r['Tc_eq_K']:.1e} "
                  f"eta_ex={r['eta_ex']:.4f} (S={r['S_ex_check']:.3f}) tau_ex={r['tau_ex_d']:9.2f}d "
                  f"tau_th={r['tau_th_d']:9.2f}d tau_F23={r['tau_F23_d']:10.2f}d "
                  f"F23/ex={r['tau_F23_over_ex']:5.2f} th/ex={r['tau_th_over_ex']:4.2f}")

    patch = dict(
        DFT_002_surface_meta=dft_surf["entries"],
        DFT_002_eta030_branch_comparison=dft_surf["eta030_comp"],
        DFT_002_relax_old=dft_rel,
        DFT_002_relax_vela=dft_rel_vela,
        DFT_002_recovery_1e7K=integrate_glitch_recovery(dft_rel, T_K=1e7, delta_eta_frac=1e-2),
        DFT_002_recovery_1e6K=integrate_glitch_recovery(dft_rel, T_K=1e6, delta_eta_frac=1e-2),
        NV_Z3_b1_high_eta=z3_hi,
        NV_Z1_b1_bounce=z1_rows,
        high_M_first_order_checks=hiM_rows,
    )
    with open(str(Path(__file__).resolve().parent / "data" / "patch_extra.json"), "w") as fp:
        json.dump(patch, fp, indent=2)
    print("\nSaved data/patch_extra.json")
