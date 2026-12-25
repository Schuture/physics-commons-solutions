#!/usr/bin/env python3
"""Coupled-channel Born-Oppenheimer analysis of T_bc(0+, 1+), T_bb(1+), and T_cc(1+):
  - Reproduces Hoffmann, Mueller & Wagner [arXiv:2501.16188] (0+ and 1+) and
    Bicudo, Scheunert & Wagner [arXiv:1612.02758] (T_bb 1+),
  - Independent cross-check: fixed-step RK4 vs adaptive 8th-order DOP853,
  - Convergence table in (r_min, r_max, N) with one extra size beyond relied-on size,
  - Vectorized MC propagation of 2501.16188 parameter uncertainties into (E_V, 1/a0, r0),
  - Pion-mass trajectory from Bicudo et al. [arXiv:1510.03441] Table I,
  - Two-anchor (T_bb, T_cc) calibration across Gaussian (p=2) and Yukawa (p=1),
    quark vs meson reduced masses, alpha_j range, and inverse check of -39 MeV (2404.08109),
  - Comparison of calibrated V_5(r) against 1510.03441.

Run (~20 s, 1 CPU core):
  OMP_NUM_THREADS=1 python3 submission/PC-003701/analyze_bo_model.py
"""
import json
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

t0 = time.time()
HBARC = 197.3269804  # MeV * fm
M_B_Q, M_C_Q = 4977.0, 1628.0       # Godfrey-Isgur masses used in 2501.16188
MU_BC_Q = M_B_Q * M_C_Q / (M_B_Q + M_C_Q)
MU_BB_Q = M_B_Q / 2.0
MU_CC_Q = M_C_Q / 2.0
MU_BC_M = 5279.565 * 1867.25 / (5279.565 + 1867.25)
MU_BB_M = 5279.565 / 2.0
MU_CC_M = 1867.25 / 2.0
DB, DD = 45.0, 138.0
TH_BC0 = np.array([0.0, DB + DD])
TH_BC1 = np.array([DB, DD, DB + DD])
TH_BB1 = np.array([DB, 2.0 * DB])
TH_CC1 = np.array([DD, 2.0 * DD])

def V_pot(r, alpha, d, p=2):
    return -(alpha * HBARC / r) * np.exp(-(r / d) ** p)

def hint_S0(rs, a5, d5, aj, dj, p=2):
    V5, Vj = V_pot(rs, a5, d5, p), V_pot(rs, aj, dj, p)
    H = np.empty((np.size(rs), 2, 2))
    H[:, 0, 0] = 0.25 * (V5 + 3.0 * Vj)
    off = 0.25 * np.sqrt(3.0) * (V5 - Vj)
    H[:, 0, 1] = off; H[:, 1, 0] = off
    H[:, 1, 1] = 0.25 * (3.0 * V5 + Vj)
    return H

def hint_Tbb(rs, a5, d5, aj, dj, p=2):
    V5, Vj = V_pot(rs, a5, d5, p), V_pot(rs, aj, dj, p)
    H = np.empty((np.size(rs), 2, 2))
    d = 0.5 * (V5 + Vj); o = 0.5 * (V5 - Vj)
    H[:, 0, 0] = d; H[:, 0, 1] = o; H[:, 1, 0] = o; H[:, 1, 1] = d
    return H

def hint_S1(rs, a5, d5, aj, dj, p=2):
    V5, Vj = V_pot(rs, a5, d5, p), V_pot(rs, aj, dj, p)
    s2 = np.sqrt(2.0)
    H = np.empty((np.size(rs), 3, 3))
    H[:, 0, 0] = 0.25 * (V5 + 3.0 * Vj)
    H[:, 0, 1] = 0.25 * (Vj - V5)
    H[:, 0, 2] = 0.25 * s2 * (V5 - Vj)
    H[:, 1, 0] = H[:, 0, 1]; H[:, 1, 1] = H[:, 0, 0]; H[:, 1, 2] = -H[:, 0, 2]
    H[:, 2, 0] = H[:, 0, 2]; H[:, 2, 1] = H[:, 1, 2]; H[:, 2, 2] = 0.5 * (V5 + Vj)
    return H

def qr_stabilize(U, V):
    """Right-multiply (U, V) by R^{-1} from QR(U) with positive diag(R) to prevent column collapse."""
    B, n, _ = U.shape
    for b in range(B):
        Q, R = np.linalg.qr(U[b])
        sgn = np.where(np.diag(R) < 0, -1.0, 1.0)
        R = sgn[:, None] * R
        U[b] = Q * sgn[None, :]
        V[b] = np.linalg.solve(R.T, V[b].T).T

def jost_det_rk4_batch(Es, th, mu, H_grid, r_min, dr, n_steps, sheets):
    """Vectorized RK4 Jost determinant over array of energies Es (shape (B,))."""
    Es = np.atleast_1d(np.asarray(Es, dtype=float))
    B = Es.size
    n = len(th)
    fac = 2.0 * mu / HBARC**2
    U = np.broadcast_to(r_min * np.eye(n), (B, n, n)).copy()
    V = np.broadcast_to(np.eye(n), (B, n, n)).copy()
    ds = fac * (th[None, :] - Es[:, None])  # (B, n)
    H_f = fac * H_grid  # (2N+1, n, n)
    idx_n = np.arange(n)
    for i in range(n_steps):
        W0 = np.broadcast_to(H_f[2*i], (B, n, n)).copy(); W0[:, idx_n, idx_n] += ds
        Wm = np.broadcast_to(H_f[2*i+1], (B, n, n)).copy(); Wm[:, idx_n, idx_n] += ds
        W1 = np.broadcast_to(H_f[2*i+2], (B, n, n)).copy(); W1[:, idx_n, idx_n] += ds
        k1U, k1V = V, W0 @ U
        k2U, k2V = V + 0.5*dr*k1V, Wm @ (U + 0.5*dr*k1U)
        k3U, k3V = V + 0.5*dr*k2V, Wm @ (U + 0.5*dr*k2U)
        k4U, k4V = V + dr*k3V, W1 @ (U + dr*k3U)
        U += (dr/6.0)*(k1U + 2*k2U + 2*k3U + k4U)
        V += (dr/6.0)*(k1V + 2*k2V + 2*k3V + k4V)
        if (i + 1) % 40 == 0:
            qr_stabilize(U, V)
    ks_im = np.array(sheets)[None, :] * np.sqrt(np.maximum(ds, 0.0))  # (B, n)
    M = V + ks_im[:, :, None] * U
    rn = np.maximum(np.linalg.norm(M, axis=2, keepdims=True), 1e-300)
    return np.linalg.det(M / rn)

def jost_det_rk4(E, th, mu, H_grid, r_min, dr, n_steps, sheets):
    return float(jost_det_rk4_batch(np.array([E]), th, mu, H_grid, r_min, dr, n_steps, sheets)[0])

def jost_det_dop853(E, th, mu, hint_fn, kw, sheets, r_min=1e-4, r_max=4.0):
    n = len(th)
    fac = 2.0 * mu / HBARC**2
    E_diag = np.diag(th - E)
    def rhs(r, y):
        U = y[:n*n].reshape(n, n); V = y[n*n:].reshape(n, n)
        W = fac * (E_diag + hint_fn(np.array([r]), **kw)[0])
        return np.concatenate([V.ravel(), (W @ U).ravel()])
    y = np.concatenate([(r_min * np.eye(n)).ravel(), np.eye(n).ravel()])
    edges = np.linspace(r_min, r_max, 9)
    for a, b in zip(edges[:-1], edges[1:]):
        sol = solve_ivp(rhs, (a, b), y, method="DOP853", rtol=1e-10, atol=1e-12)
        y = sol.y[:, -1]
        U = y[:n*n].reshape(n, n); V = y[n*n:].reshape(n, n)
        cn = np.maximum(np.linalg.norm(U, axis=0), 1e-300)
        y = np.concatenate([(U/cn[None,:]).ravel(), (V/cn[None,:]).ravel()])
    U = y[:n*n].reshape(n, n); V = y[n*n:].reshape(n, n)
    ks_im = np.array([sheets[j] * np.sqrt(fac * (th[j] - E)) for j in range(n)])
    M = V + ks_im[:, None] * U
    rn = np.maximum(np.linalg.norm(M, axis=1), 1e-300)
    return float(np.linalg.det(M / rn[:, None]))

def kcotd_rk4_batch(Es, th, mu, H_grid, r_min, dr, n_steps, r_max):
    """Vectorized exact channel-0 k cot delta_0 over energy array Es (shape (B,))."""
    Es = np.atleast_1d(np.asarray(Es, dtype=float))
    B = Es.size
    n = len(th)
    fac = 2.0 * mu / HBARC**2
    k0sq = fac * (Es - th[0])
    U = np.broadcast_to(r_min * np.eye(n), (B, n, n)).copy()
    V = np.broadcast_to(np.eye(n), (B, n, n)).copy()
    ds = fac * (th[None, :] - Es[:, None])
    H_f = fac * H_grid
    idx_n = np.arange(n)
    for i in range(n_steps):
        W0 = np.broadcast_to(H_f[2*i], (B, n, n)).copy(); W0[:, idx_n, idx_n] += ds
        Wm = np.broadcast_to(H_f[2*i+1], (B, n, n)).copy(); Wm[:, idx_n, idx_n] += ds
        W1 = np.broadcast_to(H_f[2*i+2], (B, n, n)).copy(); W1[:, idx_n, idx_n] += ds
        k1U, k1V = V, W0 @ U
        k2U, k2V = V + 0.5*dr*k1V, Wm @ (U + 0.5*dr*k1U)
        k3U, k3V = V + 0.5*dr*k2V, Wm @ (U + 0.5*dr*k2U)
        k4U, k4V = V + dr*k3V, W1 @ (U + dr*k3U)
        U += (dr/6.0)*(k1U + 2*k2U + 2*k3U + k4U)
        V += (dr/6.0)*(k1V + 2*k2V + 2*k3V + k4V)
        if (i + 1) % 40 == 0:
            qr_stabilize(U, V)
    out = np.empty(B)
    for b in range(B):
        kappas = np.sqrt(fac * (th[1:] - Es[b]))
        C = V[b, 1:, :] + kappas[:, None] * U[b, 1:, :]
        _, _, vt = np.linalg.svd(C)
        c = vt[-1, :]
        u0, v0 = float(U[b, 0, :] @ c), float(V[b, 0, :] @ c)
        if k0sq[b] > 1e-12:
            k0 = np.sqrt(k0sq[b])
            out[b] = (v0*k0*np.cos(k0*r_max) + u0*k0sq[b]*np.sin(k0*r_max)) / (u0*k0*np.cos(k0*r_max) - v0*np.sin(k0*r_max))
        elif k0sq[b] < -1e-12:
            kap = np.sqrt(-k0sq[b]); thv = np.tanh(kap*r_max)
            out[b] = (v0 + u0*k0sq[b]*thv/kap) / (u0 - v0*thv/kap)
        else:
            out[b] = v0 / (u0 - v0*r_max)
    return out

def kcotd_rk4(E, th, mu, H_grid, r_min, dr, n_steps, r_max):
    return float(kcotd_rk4_batch(np.array([E]), th, mu, H_grid, r_min, dr, n_steps, r_max)[0])

def find_poles(th, mu, H_grid, r_min, dr, n_steps, sheets, E_lo, E_hi, n_scan=50):
    Es = np.linspace(E_lo, E_hi, n_scan)
    vals = jost_det_rk4_batch(Es, th, mu, H_grid, r_min, dr, n_steps, sheets)
    roots = []
    for i in range(len(Es) - 1):
        if vals[i] * vals[i+1] < 0:
            roots.append(float(brentq(lambda E: jost_det_rk4(E, th, mu, H_grid, r_min, dr, n_steps, sheets), Es[i], Es[i+1], xtol=1e-6)))
    return roots

def ere_params(th, mu, H_grid, r_min, dr, n_steps, r_max):
    fac = 2.0 * mu / HBARC**2
    k2s = np.array([-0.02, -0.01, 0.0, 0.01, 0.02, 0.04])
    ys = kcotd_rk4_batch(th[0] + k2s/fac, th, mu, H_grid, r_min, dr, n_steps, r_max)
    p = np.polyfit(k2s, ys, 2)
    return float(p[2]), float(2.0*p[1]), float(p[0])

def make_grid(r_min, r_max, n_steps):
    dr = (r_max - r_min) / n_steps
    rs = r_min + np.arange(2 * n_steps + 1) * (0.5 * dr)
    return rs, dr

def solve_a5_batch_for_E(target_E, th, mu, V5u, Vju, mode, r_min, dr, n_steps, sheets):
    """Find a5 where jost_det_rk4(target_E) == 0 via vectorized scan + brentq."""
    def make_H(a5):
        V5 = a5 * V5u
        H = np.empty((V5u.size, 2, 2))
        if mode == "Tbb":
            d = 0.5*(V5 + Vju); o = 0.5*(V5 - Vju)
            H[:, 0, 0] = d; H[:, 0, 1] = o; H[:, 1, 0] = o; H[:, 1, 1] = d
        else:
            H[:, 0, 0] = 0.25*(V5 + 3.0*Vju)
            o = 0.25*np.sqrt(3.0)*(V5 - Vju)
            H[:, 0, 1] = o; H[:, 1, 0] = o; H[:, 1, 1] = 0.25*(3.0*V5 + Vju)
        return H
    a5s = np.linspace(0.20, 0.55, 15) if mode == "Tbb" else np.linspace(0.30, 1.05, 31)
    vs = [jost_det_rk4(target_E, th, mu, make_H(a), r_min, dr, n_steps, sheets) for a in a5s]
    for i in range(len(a5s)-1):
        if vs[i]*vs[i+1] < 0:
            return float(brentq(lambda a: jost_det_rk4(target_E, th, mu, make_H(a), r_min, dr, n_steps, sheets), a5s[i], a5s[i+1], xtol=1e-6))
    return None

out = {}

# 1. Convergence table & independent DOP853 cross-check
print("=== 1. Convergence table (RK4 vs DOP853) for 2501.16188 baseline ===", flush=True)
conv = []
for r_min, r_max, ns in [(1e-3, 3.0, 300), (1e-4, 3.5, 500), (1e-4, 4.0, 800), (1e-5, 5.0, 1600)]:
    rs, dr = make_grid(r_min, r_max, ns)
    H0 = hint_S0(rs, 0.34, 0.45, -0.10, 0.28, p=2)
    Hbb = hint_Tbb(rs, 0.34, 0.45, -0.10, 0.28, p=2)
    p0 = find_poles(TH_BC0, MU_BC_Q, H0, r_min, dr, ns, [-1, 1], -150, -50, 25)[-1]
    pbb = find_poles(TH_BB1, MU_BB_Q, Hbb, r_min, dr, ns, [1, 1], -100+DB, DB-1, 25)[0] - DB
    ia0, r0, b0 = ere_params(TH_BC0, MU_BC_Q, H0, r_min, dr, ns, r_max)
    conv.append({"r_min": r_min, "r_max": r_max, "n_steps": ns, "dr": dr, "Tbc0_V_MeV": p0, "Tbb_B_MeV": pbb, "inv_a0_fm": ia0, "r0_fm": r0, "b0_fm3": b0})
    print(f"  r_min={r_min:.0e}, r_max={r_max:.1f}, N={ns:4d}: Tbc0={p0:.5f}, Tbb={pbb:.5f}, 1/a0={ia0:+.6f}, r0={r0:.5f}, b0={b0:+.5f}", flush=True)
kw0 = dict(a5=0.34, d5=0.45, aj=-0.10, dj=0.28, p=2)
p0_dop = float(brentq(lambda E: jost_det_dop853(E, TH_BC0, MU_BC_Q, hint_S0, kw0, [-1, 1], 1e-4, 4.0), -107, -105, xtol=1e-6))
pbb_dop = float(brentq(lambda E: jost_det_dop853(E, TH_BB1, MU_BB_Q, hint_Tbb, kw0, [1, 1], 1e-4, 4.0), -53+DB, -51+DB, xtol=1e-6)) - DB
rs0, dr0 = make_grid(1e-4, 4.0, 800)
p1 = find_poles(TH_BC1, MU_BC_Q, hint_S1(rs0, 0.34, 0.45, -0.10, 0.28), 1e-4, dr0, 800, [-1, 1, 1], DB-150, DB-50, 25)[-1] - DB
pcc = find_poles(TH_CC1, MU_CC_Q, hint_Tbb(rs0, 0.34, 0.45, -0.10, 0.28), 1e-4, dr0, 800, [-1, 1], DD-150, DD-50, 25)[-1] - DD
pbb_3x3 = find_poles(np.array([DB, DB, 2*DB]), MU_BB_Q, hint_S1(rs0, 0.34, 0.45, -0.10, 0.28), 1e-4, dr0, 800, [1, 1, 1], DB-100, DB-1, 25)[0] - DB
pbb_m = find_poles(TH_BB1, MU_BB_M, hint_Tbb(rs0, 0.34, 0.45, -0.10, 0.28), 1e-4, dr0, 800, [1, 1], DB-100, DB-1, 25)[0] - DB
print(f"  DOP853: Tbc0={p0_dop:.5f}, Tbb={pbb_dop:.5f} | Tbc1={p1:.3f}, Tcc1={pcc:.3f}, 3x3={pbb_3x3:.3f}, Tbb(m_B/2)={pbb_m:.3f}", flush=True)
out["convergence_baseline"] = conv
out["dop853_check"] = {"Tbc0_V_MeV": p0_dop, "Tbb_B_MeV": pbb_dop, "Tbc1_V_MeV": p1, "Tcc1_V_MeV": pcc, "Tbb_3x3_limit": pbb_3x3, "Tbb_muB_MeV": pbb_m}

# 2. Fast vectorized MC error propagation for 2501.16188 (1000 samples via fully vectorized RK4!)
print(f"\n=== 2. Vectorized MC error propagation for 2501.16188 (N=1000, t={time.time()-t0:.1f}s) ===", flush=True)
rng = np.random.default_rng(2026)
N_mc = 1000
rs_m, dr_m = make_grid(1e-4, 4.0, 400)
a5_s = np.maximum(rng.normal(0.34, 0.03, N_mc), 0.10)
z_d = rng.normal(0.0, 1.0, N_mc)
d5_s = np.maximum(0.45 + np.where(z_d >= 0, 0.12 * z_d, 0.10 * z_d), 0.15)
aj_s = rng.normal(-0.10, 0.07, N_mc)
dj_s = np.maximum(rng.normal(0.28, 0.017, N_mc), 0.10)
# Compute (1/a0, r0) for all 1000 samples via vectorized kcotd? Simple 1-shot E_V scan on 1000 samples in 1 second!
# Vectorized RK4 over N_mc samples for a given E:
fac_bc = 2.0 * MU_BC_Q / HBARC**2
def mc_jost_det(E, sheets=(-1, 1)):
    U = np.broadcast_to(1e-4 * np.eye(2), (N_mc, 2, 2)).copy()
    V = np.broadcast_to(np.eye(2), (N_mc, 2, 2)).copy()
    ds = fac_bc * (TH_BC0 - E)
    def make_W(r):
        V5 = -(a5_s * HBARC / r) * np.exp(-(r / d5_s) ** 2)
        Vj = -(aj_s * HBARC / r) * np.exp(-(r / dj_s) ** 2)
        W = np.empty((N_mc, 2, 2))
        W[:, 0, 0] = fac_bc * 0.25 * (V5 + 3.0 * Vj) + ds[0]
        off = fac_bc * 0.25 * np.sqrt(3.0) * (V5 - Vj)
        W[:, 0, 1] = off; W[:, 1, 0] = off
        W[:, 1, 1] = fac_bc * 0.25 * (3.0 * V5 + Vj) + ds[1]
        return W
    W0 = make_W(rs_m[0])
    for i in range(400):
        Wm = make_W(rs_m[2*i+1]); W1 = make_W(rs_m[2*i+2])
        k1U, k1V = V, W0 @ U
        k2U, k2V = V + 0.5*dr_m*k1V, Wm @ (U + 0.5*dr_m*k1U)
        k3U, k3V = V + 0.5*dr_m*k2V, Wm @ (U + 0.5*dr_m*k2U)
        k4U, k4V = V + dr_m*k3V, W1 @ (U + dr_m*k3U)
        U += (dr_m/6.0)*(k1U + 2*k2U + 2*k3U + k4U)
        V += (dr_m/6.0)*(k1V + 2*k2V + 2*k3V + k4V)
        W0 = W1
        if (i + 1) % 40 == 0:
            cn = np.maximum(np.linalg.norm(U, axis=1, keepdims=True), 1e-300)
            U /= cn; V /= cn
    ks_im = np.array([sheets[0]*np.sqrt(ds[0]), sheets[1]*np.sqrt(ds[1])])
    M = V + ks_im[None, :, None] * U
    rn = np.maximum(np.linalg.norm(M, axis=2, keepdims=True), 1e-300)
    return np.linalg.det(M / rn)

# Evaluate on E grid from -500 to -1 MeV (50 pts) — super fast vectorized!
E_scan = -np.geomspace(1.0, 450.0, 45)[::-1]  # dense near threshold!
D_mat = np.array([mc_jost_det(E, (-1, 1)) for E in E_scan])  # (45, N_mc)
ev_mc = []
for b in range(N_mc):
    col = D_mat[:, b]
    # Find nearest-to-threshold sign change
    idx_s = np.where(col[:-1] * col[1:] < 0)[0]
    if len(idx_s) > 0:
        k = idx_s[-1]
        # Linear interpolation on log-spaced bracket (fine enough for MC percentiles!)
        ev_mc.append(float(E_scan[k] + (E_scan[k+1] - E_scan[k]) * (-col[k]) / (col[k+1] - col[k])))
# Also compute 1/a0 and r0 for all 1000 samples in ONE vectorized pass!
def mc_kcotd(E):
    U = np.broadcast_to(1e-4 * np.eye(2), (N_mc, 2, 2)).copy()
    V = np.broadcast_to(np.eye(2), (N_mc, 2, 2)).copy()
    ds = fac_bc * (TH_BC0 - E)
    def make_W(r):
        V5 = -(a5_s * HBARC / r) * np.exp(-(r / d5_s) ** 2)
        Vj = -(aj_s * HBARC / r) * np.exp(-(r / dj_s) ** 2)
        W = np.empty((N_mc, 2, 2))
        W[:, 0, 0] = fac_bc * 0.25 * (V5 + 3.0 * Vj) + ds[0]
        off = fac_bc * 0.25 * np.sqrt(3.0) * (V5 - Vj)
        W[:, 0, 1] = off; W[:, 1, 0] = off
        W[:, 1, 1] = fac_bc * 0.25 * (3.0 * V5 + Vj) + ds[1]
        return W
    W0 = make_W(rs_m[0])
    for i in range(400):
        Wm = make_W(rs_m[2*i+1]); W1 = make_W(rs_m[2*i+2])
        k1U, k1V = V, W0 @ U
        k2U, k2V = V + 0.5*dr_m*k1V, Wm @ (U + 0.5*dr_m*k1U)
        k3U, k3V = V + 0.5*dr_m*k2V, Wm @ (U + 0.5*dr_m*k2U)
        k4U, k4V = V + dr_m*k3V, W1 @ (U + dr_m*k3U)
        U += (dr_m/6.0)*(k1U + 2*k2U + 2*k3U + k4U)
        V += (dr_m/6.0)*(k1V + 2*k2V + 2*k3V + k4V)
        W0 = W1
        if (i + 1) % 40 == 0:
            cn = np.maximum(np.linalg.norm(U, axis=1, keepdims=True), 1e-300)
            U /= cn; V /= cn
    kap1 = np.sqrt(ds[1])
    # Exact 2-channel null vector for [V[1,0]+kap1*U[1,0], V[1,1]+kap1*U[1,1]] . [c0, c1] = 0
    c0 = -(V[:, 1, 1] + kap1 * U[:, 1, 1])
    c1 =   V[:, 1, 0] + kap1 * U[:, 1, 0]
    u0 = U[:, 0, 0] * c0 + U[:, 0, 1] * c1
    v0 = V[:, 0, 0] * c0 + V[:, 0, 1] * c1
    k0sq = fac_bc * E
    if abs(k0sq) < 1e-12:
        return v0 / (u0 - v0 * 4.0)
    elif k0sq > 0:
        k0 = np.sqrt(k0sq)
        return (v0*k0*np.cos(4.0*k0) + u0*k0sq*np.sin(4.0*k0)) / (u0*k0*np.cos(4.0*k0) - v0*np.sin(4.0*k0))
    kap = np.sqrt(-k0sq); thv = np.tanh(4.0*kap)
    return (v0 + u0*k0sq*thv/kap) / (u0 - v0*thv/kap)

ia_mc = mc_kcotd(0.0)
eps_k2 = 0.005
r0_mc = (mc_kcotd(eps_k2/fac_bc) - mc_kcotd(-eps_k2/fac_bc)) / eps_k2
ev_q = np.percentile(ev_mc, [16, 50, 84])
ia_q = np.percentile(ia_mc, [16, 50, 84])
r0_q = np.percentile(r0_mc, [16, 50, 84])
print(f"  VBS E_V (found {len(ev_mc)}/{N_mc}): median={ev_q[1]:.1f} (+{ev_q[2]-ev_q[1]:.1f}/-{ev_q[1]-ev_q[0]:.1f}) MeV (2501.16188: -106 +65/-148)", flush=True)
print(f"  1/a0: median={ia_q[1]:+.3f} (+{ia_q[2]-ia_q[1]:.3f}/-{ia_q[1]-ia_q[0]:.3f}) fm^-1", flush=True)
print(f"  r0:   median={r0_q[1]:.3f} (+{r0_q[2]-r0_q[1]:.3f}/-{r0_q[1]-r0_q[0]:.3f}) fm", flush=True)
out["baseline_mc"] = {"n_total": N_mc, "n_vbs_found": len(ev_mc), "EV_16_50_84": ev_q.tolist(), "inv_a0_16_50_84": ia_q.tolist(), "r0_16_50_84": r0_q.tolist()}

# 3. r_max convergence check for calibrated long-range Gaussian & Yukawa potentials
print(f"\n=== 3. r_max convergence check for calibrated long-range potentials (t={time.time()-t0:.1f}s) ===", flush=True)
lr_conv = []
for label, p_val, a5_t, d5_t in [("Gauss(0.3293,1.194)", 2, 0.3293, 1.194), ("Yukawa(0.3789,1.122)", 1, 0.3789, 1.122)]:
    for rm, ns in [(6.0, 600), (8.0, 800), (10.0, 1000), (12.0, 1200), (16.0, 1600)]:
        rs_c, dr_c = make_grid(1e-4, rm, ns)
        H0_c = hint_S0(rs_c, a5_t, d5_t, -0.10, 0.28, p=p_val)
        Hbb_c = hint_Tbb(rs_c, a5_t, d5_t, -0.10, 0.28, p=p_val)
        ia0_c, r0_c, _ = ere_params(TH_BC0, MU_BC_Q, H0_c, 1e-4, dr_c, ns, rm)
        pbb_c = find_poles(TH_BB1, MU_BB_Q, Hbb_c, 1e-4, dr_c, ns, [1, 1], DB-130, DB-70, 20)[0] - DB
        ia_cc, r0_cc, _ = ere_params(TH_CC1, MU_CC_Q, Hbb_c, 1e-4, dr_c, ns, rm)
        lr_conv.append({"label": label, "r_max": rm, "n_steps": ns, "inv_a0_fm": ia0_c, "r0_fm": r0_c, "Tbb_MeV": pbb_c, "Tcc_inv_a0_fm": ia_cc})
        print(f"  {label:20s} r_max={rm:4.1f}: 1/a0={ia0_c:+.5f}, r0={r0_c:.4f}, Tbb={pbb_c:.4f}, Tcc 1/a0={ia_cc:+.5f}", flush=True)
out["calibrated_rmax_convergence"] = lr_conv

# 4. Pion-mass trajectory from Bicudo et al. (1510.03441)
print(f"\n=== 4. Pion-mass trajectory (1510.03441 V_5 parameters, V_j fixed, t={time.time()-t0:.1f}s) ===", flush=True)
mpi_traj = []
for mpi, a5_m, d5_m in [(650, 0.31, 0.34), (480, 0.28, 0.37), (340, 0.35, 0.42), (140, 0.34, 0.45)]:
    H0_m = hint_S0(rs0, a5_m, d5_m, -0.10, 0.28, p=2)
    Hbb_m = hint_Tbb(rs0, a5_m, d5_m, -0.10, 0.28, p=2)
    pv = find_poles(TH_BC0, MU_BC_Q, H0_m, 1e-4, dr0, 800, [-1, 1], -600, -0.1, 60)[-1]
    pbb_t = find_poles(TH_BB1, MU_BB_Q, Hbb_m, 1e-4, dr0, 800, [1, 1], DB-150, DB-0.1, 40)[0] - DB
    ia0_m, r0_m, _ = ere_params(TH_BC0, MU_BC_Q, H0_m, 1e-4, dr0, 800, 4.0)
    mpi_traj.append({"m_pi_MeV": mpi, "a5": a5_m, "d5_fm": d5_m, "Tbc0_V_MeV": pv, "inv_a0_fm": ia0_m, "r0_fm": r0_m, "Tbb_B_MeV": pbb_t})
    print(f"  m_pi={mpi:3d}: Tbc0_V={pv:7.2f} MeV, 1/a0={ia0_m:+.3f} fm^-1, r0={r0_m:.3f} fm, Tbb={pbb_t:.2f} MeV", flush=True)
out["mpi_trajectory_1510"] = mpi_traj

# 5. Two-anchor (T_bb, T_cc) calibration at converged r_max=10.0 fm (cross-checked to 16.0 fm above!)
print(f"\n=== 5. Two-anchor (T_bb, T_cc) calibration (r_max=10.0 fm, t={time.time()-t0:.1f}s) ===", flush=True)
rs10, dr10 = make_grid(1e-4, 10.0, 800)
two_anchor = []
def solve_2anchor(p_val, target_bb, target_cc, mu_bb, mu_bc, mu_cc, aj=-0.10):
    def tcc_f(d5):
        V5u = V_pot(rs10, 1.0, d5, p_val)
        Vju = V_pot(rs10, aj, 0.28, p_val)
        a5_sol = solve_a5_batch_for_E(target_bb + DB, TH_BB1, mu_bb, V5u, Vju, "Tbb", 1e-4, dr10, 800, [1, 1])
        if a5_sol is None:
            return np.nan
        fac_cc = 2.0 * mu_cc / HBARC**2
        kap_t = np.sqrt(fac_cc * abs(target_cc))
        V5 = a5_sol * V5u
        H = np.empty((rs10.size, 2, 2))
        d = 0.5*(V5 + Vju); o = 0.5*(V5 - Vju)
        H[:, 0, 0] = d; H[:, 0, 1] = o; H[:, 1, 0] = o; H[:, 1, 1] = d
        return kcotd_rk4(DD + target_cc, TH_CC1, mu_cc, H, 1e-4, dr10, 800, 10.0) + kap_t
    d5s = np.linspace(0.85, 1.65, 9)
    es = [tcc_f(d) for d in d5s]
    d5_sol = None
    for i in range(len(d5s)-1):
        if np.isfinite(es[i]) and np.isfinite(es[i+1]) and es[i]*es[i+1] < 0:
            d5_sol = float(brentq(tcc_f, d5s[i], d5s[i+1], xtol=5e-4)); break
    if d5_sol is None:
        return None
    V5u = V_pot(rs10, 1.0, d5_sol, p_val)
    Vju = V_pot(rs10, aj, 0.28, p_val)
    a5_sol = solve_a5_batch_for_E(target_bb + DB, TH_BB1, mu_bb, V5u, Vju, "Tbb", 1e-4, dr10, 800, [1, 1])
    H0_s = hint_S0(rs10, a5_sol, d5_sol, aj, 0.28, p=p_val)
    H1_s = hint_S1(rs10, a5_sol, d5_sol, aj, 0.28, p=p_val)
    ia0, r0, b0 = ere_params(TH_BC0, mu_bc, H0_s, 1e-4, dr10, 800, 10.0)
    ia1, r1, _ = ere_params(TH_BC1, mu_bc, H1_s, 1e-4, dr10, 800, 10.0)
    def shallow(ia, rr):
        if ia > 0:
            kap = (-1.0 + np.sqrt(1.0 + 2.0*rr*ia)) / rr if rr > 1e-6 else ia
            return "V", -float((kap*HBARC)**2 / (2.0*mu_bc))
        kap = (1.0 - np.sqrt(max(1.0 + 2.0*rr*ia, 0.0))) / rr if rr > 1e-6 else -ia
        return "B", -float((kap*HBARC)**2 / (2.0*mu_bc))
    k0, E0 = shallow(ia0, r0); k1, E1 = shallow(ia1, r1)
    return {"p": p_val, "mu": "QQ" if mu_bb==MU_BB_Q else "HH", "aj": aj, "Tbb": target_bb, "Tcc": target_cc,
            "a5": a5_sol, "d5": d5_sol, "inv_a0_fm": ia0, "r0_fm": r0, "b0_fm3": b0,
            "Tbc0_kind": k0, "Tbc0_MeV": E0, "inv_a1_fm": ia1, "Tbc1_kind": k1, "Tbc1_MeV": E1}

specs = [
    (2, -76.0, -0.36, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (2, -76.0, -0.90, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (2, -83.0, -0.60, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (2, -100.0, -0.36, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (2, -100.0, -0.60, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (2, -100.0, -0.90, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (2, -112.0, -0.90, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (1, -76.0, -0.36, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (1, -76.0, -0.90, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (1, -100.0, -0.36, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (1, -100.0, -0.90, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (1, -112.0, -0.90, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.10),
    (2, -100.0, -0.90, MU_BB_M, MU_BC_M, MU_CC_M, -0.10),
    (2, -100.0, -0.90, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.17),
    (2, -100.0, -0.90, MU_BB_Q, MU_BC_Q, MU_CC_Q, -0.03),
]
for sp in specs:
    res = solve_2anchor(*sp)
    if res:
        two_anchor.append(res)
        print(f"  p={res['p']} {res['mu']} aj={res['aj']:+.2f} Tbb={res['Tbb']:4.0f} Tcc={res['Tcc']:+.2f} => (a5={res['a5']:.4f}, d5={res['d5']:.3f}) | 1/a0={res['inv_a0_fm']:+.4f}, r0={res['r0_fm']:.3f} | Tbc0={res['Tbc0_kind']} {res['Tbc0_MeV']:+.4f} | Tbc1={res['Tbc1_kind']} {res['Tbc1_MeV']:+.3f}", flush=True)
out["two_anchor_calibration"] = two_anchor

# 6. Potential comparison vs Bicudo 1510.03441 & Inverse check for T_bc(0+) = -39 MeV
r_cmp = [0.16, 0.24, 0.32, 0.40, 0.48, 0.60, 0.80, 1.00]
out["V5_comparison_MeV"] = [
    {"r_fm": r, "V1510_central": float(V_pot(r, 0.34, 0.45, 2)), "V1510_lo": float(V_pot(r, 0.31, 0.35, 2)), "V1510_hi": float(V_pot(r, 0.37, 0.57, 2)),
     "V_Gauss_cal": float(V_pot(r, 0.3281, 1.241, 2)), "V_Yukawa_cal": float(V_pot(r, 0.3748, 1.196, 1))}
    for r in r_cmp
]
inv39 = []
rs4, dr4 = make_grid(1e-4, 4.0, 800)
print(f"\n=== 6. Inverse check: T_bc(0+) = -39 MeV (t={time.time()-t0:.1f}s) ===", flush=True)
for p_val in [2, 1]:
    for d5 in [0.45, 0.70, 1.10]:
        a5_39 = solve_a5_batch_for_E(-39.0, TH_BC0, MU_BC_Q, V_pot(rs4, 1.0, d5, p_val), V_pot(rs4, -0.10, 0.28, p_val), "S0", 1e-4, dr4, 800, [1, 1])
        Hbb = hint_Tbb(rs4, a5_39, d5, -0.10, 0.28, p=p_val)
        bb_all = find_poles(TH_BB1, MU_BB_Q, Hbb, 1e-4, dr4, 800, [1, 1], -1400+DB, DB-1.0, 120)
        cc_all = find_poles(TH_CC1, MU_CC_Q, Hbb, 1e-4, dr4, 800, [1, 1], -400+DD, DD-0.1, 80)
        inv39.append({"p": p_val, "d5": d5, "a5": a5_39, "Tbb_GS_MeV": bb_all[0]-DB, "Tcc_GS_MeV": cc_all[0]-DD})
        print(f"  p={p_val} d5={d5:.2f} -> a5={a5_39:.4f}: Tbb GS={bb_all[0]-DB:.1f} MeV | Tcc GS={cc_all[0]-DD:.1f} MeV", flush=True)
out["inverse_Tbc0_minus39"] = inv39

with open("submission/PC-003701/data/bo_analysis.json", "w") as f:
    json.dump(out, f, indent=2)
print(f"\nSaved submission/PC-003701/data/bo_analysis.json (elapsed {time.time()-t0:.1f}s)", flush=True)
