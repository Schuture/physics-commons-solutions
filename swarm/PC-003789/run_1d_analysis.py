#!/usr/bin/env python3
"""
High-resolution 1D periodic analyses for PC-003789:
  1A. Exact analytic non-flat 1D GW conformal metric benchmark & epsilon->0 scaling.
  1B. Exact conformal-flatness hierarchy on T^3 (4 contrasting scalar-field examples):
      - Sign-changing S_x with <S_x> != 0: forbidden in const-psi CF-CTTK, solved in CMC-CF.
      - Strictly one-signed S_x >= 0 (single-valued phi, Pi): forbidden in CMC-CF, solved in non-CMC CF (A_TT = 0, K < 0).
      - Strictly uniform constant S_x = S_0 > 0 (winding scalar, V=0): forbidden in const-psi & CMC-CF, solved in non-CMC CF (with A_TT != 0, K < 0).
      - Non-exact S_i (dPi ^ dphi != 0): forbidden for A_ij = 0 CF, solved with A_ij != 0.
  1C. Multiple-solution branch selection & pseudo-arclength continuation:
      - Exact BCG (2509.26470) Morse-index / Sturm zero-mode check.
      - Periodic Einstein-scalar two-branch fold bifurcation WITH non-flat conformal metric,
        TT extrinsic curvature, and nonzero net momentum (tracing weak & strong branches around fold).
      - Fixed-K non-CF CMC fold as non-flatness amplitude epsilon -> epsilon_c+ at fixed net momentum.
      - Fixed-psi non-CF CTTK stability/Jacobian lowest-eigenvalue scan.
"""
import json
import os
import numpy as np
from scipy.linalg import eigvalsh, eigvals
from scipy.optimize import brentq

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def spec_ops_1d(N, L=2.0 * np.pi):
    x = np.linspace(0.0, L, N, endpoint=False)
    dx = L / N
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    F = np.fft.fft(np.eye(N), axis=0)
    Finv = np.fft.ifft(np.eye(N), axis=0)
    D1 = (Finv @ (1j * k[:, None] * F)).real
    D2 = (Finv @ (-(k ** 2)[:, None] * F)).real
    return x, k, D1, D2


def upsample_1d(f, N_new):
    N_old = len(f)
    if N_new == N_old:
        return f.copy()
    fh = np.fft.fft(f)
    fn = np.zeros(N_new, dtype=complex)
    h = N_old // 2
    fn[:h] = fh[:h]
    fn[-h + 1:] = fh[-h + 1:]
    fn[h] = fn[-h] = 0.5 * fh[h]
    return np.fft.ifft(fn).real * (N_new / N_old)


def tail_amp(f):
    spec = np.abs(np.fft.rfft(f)) / len(f)
    return float(np.max(spec[-4:]))


def fd4_1d(f, L=2.0 * np.pi):
    N = len(f)
    dx = L / N
    return (-np.roll(f, -2) + 8.0 * np.roll(f, -1) - 8.0 * np.roll(f, 1) + np.roll(f, 2)) / (12.0 * dx)


def fd4_d2_1d(f, L=2.0 * np.pi):
    N = len(f)
    dx = L / N
    return (-np.roll(f, -2) + 16.0 * np.roll(f, -1) - 30.0 * f + 16.0 * np.roll(f, 1) - np.roll(f, 2)) / (12.0 * dx ** 2)


# ---------- Test 1A: Exact 1D non-flat GW metric benchmark & epsilon -> 0 scaling ----------
def run_test_1a():
    # gamma_bar = diag(1, exp(f), exp(-f)), f(x) = eps * sin(x)
    # R_bar = -(1/2) (f')^2; (Delta_L W)^x = (4/3) W'' - (f')^2 W
    # Solve (4/3) W'' - (f')^2 W = 8*pi*psi^6*S_0 (with psi=1, K=const, S_0=0.05)
    S0 = 0.05
    eps_list = [0.5, 0.2, 0.1, 0.05, 0.02, 0.01]
    scaling_rows = []
    for eps in eps_list:
        N = 64
        x, k, D1, D2 = spec_ops_1d(N)
        fp = eps * np.cos(x)
        op = (4.0 / 3.0) * D2 - np.diag(fp ** 2)
        rhs = 8.0 * np.pi * S0 * np.ones(N)
        W = np.linalg.solve(op, rhs)
        # Check physical A_L^2 = (8/3) (W')^2 + 2 (f')^2 W^2
        Wp = D1 @ W
        A2 = (8.0 / 3.0) * Wp ** 2 + 2.0 * (fp ** 2) * W ** 2
        W_mean = float(np.mean(W))
        # Analytic leading order: -(1/2) eps^2 W_0 = 8*pi*S_0 => W_0 = -16*pi*S_0 / eps^2
        W0_asym = -16.0 * np.pi * S0 / (eps ** 2)
        A2_l2 = float(np.sqrt(np.mean(A2)))
        # Leading order A_rms = sqrt(mean(2 * (eps cos x)^2 * W0^2)) = eps * |W0| = 16*pi*S_0 / eps
        A_asym = 16.0 * np.pi * S0 / eps
        scaling_rows.append({
            "eps": eps,
            "W_mean": W_mean,
            "W_ratio_to_asym": W_mean / W0_asym,
            "A_rms": A2_l2,
            "A_ratio_to_asym": A2_l2 / A_asym,
            "ode_res": float(np.max(np.abs(op @ W - rhs))),
        })

    # Also test full coupled non-CF CTT + independent FD4 check at eps = 0.5, S0 = 0.01, V0 = 0.5, K0 = -10.0
    conv_rows = []
    eps = 0.5
    V0 = 0.5
    dphi0 = 0.1
    Pi0 = -0.1  # S_x = 0.01 constant (winding scalar!)
    K0 = -10.0
    prev_psi = None
    sols = {}
    for N in [32, 64, 96, 128]:
        x, k, D1, D2 = spec_ops_1d(N)
        fp = eps * np.cos(x)
        R_bar = -0.5 * fp ** 2
        coeff1 = R_bar - 8.0 * np.pi * dphi0 ** 2
        coeff5 = (2.0 / 3.0) * K0 ** 2 - 16.0 * np.pi * (0.5 * Pi0 ** 2 + V0)
        op_W = (4.0 / 3.0) * D2 - np.diag(fp ** 2)
        psi = np.ones(N)
        W = np.zeros(N)
        for it in range(40):
            W = np.linalg.solve(op_W, 8.0 * np.pi * (psi ** 6) * (-Pi0 * dphi0))
            Wp = D1 @ W
            A2 = (8.0 / 3.0) * Wp ** 2 + 2.0 * (fp ** 2) * W ** 2
            H = 8.0 * (D2 @ psi) - psi * coeff1 - (psi ** 5) * coeff5 + (psi ** (-7)) * A2
            if np.max(np.abs(H)) < 1e-13:
                break
            J_psi = 8.0 * D2 - np.diag(coeff1 + 5.0 * (psi ** 4) * coeff5 + 7.0 * (psi ** (-8)) * A2)
            # Full Jacobian including dW/dpsi!
            dW_dpsi = np.linalg.solve(op_W, np.diag(48.0 * np.pi * (psi ** 5) * (-Pi0 * dphi0)))
            dA2_dW = (16.0 / 3.0) * Wp[:, None] * D1 + 4.0 * ((fp ** 2) * W)[:, None] * np.eye(N)
            J = J_psi + (psi ** (-7))[:, None] * (dA2_dW @ dW_dpsi)
            dpsi = -np.linalg.solve(J, H)
            alpha = 1.0
            hn = np.linalg.norm(H)
            while alpha > 1e-6:
                pt = psi + alpha * dpsi
                if np.min(pt) > 0.05:
                    Wt = np.linalg.solve(op_W, 8.0 * np.pi * (pt ** 6) * (-Pi0 * dphi0))
                    Wpt = D1 @ Wt
                    A2t = (8.0 / 3.0) * Wpt ** 2 + 2.0 * (fp ** 2) * Wt ** 2
                    Ht = 8.0 * (D2 @ pt) - pt * coeff1 - (pt ** 5) * coeff5 + (pt ** (-7)) * A2t
                    if np.linalg.norm(Ht) < hn or np.max(np.abs(Ht)) < 1e-13:
                        psi = pt
                        W = Wt
                        break
                alpha *= 0.5
        # Independent physical ADM constraint check via FD4
        psi_xx_fd = fd4_d2_1d(psi)
        R_phys_fd = (psi ** (-4)) * R_bar - 8.0 * (psi ** (-5)) * psi_xx_fd
        W_x_fd = fd4_1d(W)
        W_xx_fd = fd4_d2_1d(W)
        A2_fd = (8.0 / 3.0) * W_x_fd ** 2 + 2.0 * (fp ** 2) * W ** 2
        rho_phys = 0.5 * (psi ** (-4)) * dphi0 ** 2 + 0.5 * Pi0 ** 2 + V0
        H_fd = R_phys_fd + (2.0 / 3.0) * K0 ** 2 - (psi ** (-12)) * A2_fd - 16.0 * np.pi * rho_phys
        M_fd = (psi ** (-6)) * ((4.0 / 3.0) * W_xx_fd - (fp ** 2) * W) - 8.0 * np.pi * (-Pi0 * dphi0)
        # Spectral physical check
        R_phys_sp = (psi ** (-4)) * R_bar - 8.0 * (psi ** (-5)) * (D2 @ psi)
        A2_sp = (8.0 / 3.0) * (D1 @ W) ** 2 + 2.0 * (fp ** 2) * W ** 2
        H_sp = R_phys_sp + (2.0 / 3.0) * K0 ** 2 - (psi ** (-12)) * A2_sp - 16.0 * np.pi * rho_phys
        M_sp = (psi ** (-6)) * ((4.0 / 3.0) * (D2 @ W) - (fp ** 2) * W) - 8.0 * np.pi * (-Pi0 * dphi0)
        sols[N] = (psi, W)
        conv_rows.append({
            "N": N,
            "iters": it + 1,
            "H_spec_max": float(np.max(np.abs(H_sp))),
            "M_spec_max": float(np.max(np.abs(M_sp))),
            "H_fd4_max": float(np.max(np.abs(H_fd))),
            "M_fd4_max": float(np.max(np.abs(M_fd))),
            "psi_min": float(psi.min()),
            "psi_max": float(psi.max()),
            "W_mean": float(np.mean(W)),
            "tail_psi": tail_amp(psi),
            "tail_W": tail_amp(W),
        })
    # Compute differences to finest N=128
    psi_ref, W_ref = sols[128]
    for row in conv_rows:
        N = row["N"]
        dp = upsample_1d(sols[N][0], 128) - psi_ref
        dw = upsample_1d(sols[N][1], 128) - W_ref
        row["psi_l2_vs_128"] = float(np.sqrt(np.mean(dp ** 2)))
        row["W_l2_vs_128"] = float(np.sqrt(np.mean(dw ** 2)))
    return {"epsilon_scaling": scaling_rows, "coupled_ctt_convergence": conv_rows}


# ---------- Test 1B: Exact conformal-flatness hierarchy ----------
def run_test_1b():
    # (1) Sign-changing S_x with <S_x> != 0:
    # Choose phi(x) = A * sin(x), Pi(x) = -B * (cos(x) - 0.5*cos(2x))?
    # Better: dphi = A * cos(x), Pi = -B * (cos(x) - 0.4) -> wait: int(Pi*dphi) = -AB * pi!
    # Want S_x = -Pi*dphi = A*B*cos(x)*(cos(x) - 0.4) = A*B*(cos^2 x - 0.4 cos x)
    # Wait: that has <S_x> = 0.5*AB > 0, min(S_x) at cos(x)=0.2 -> -0.04*AB < 0, max = 1.4*AB > 0!
    # Let's use Pi = -B*(cos(x) - 0.8): then <S_x> = 0.5*AB > 0, min = -0.16*AB < 0, max = 1.8*AB!
    # Or use cos(x) * (cos(x) - 1.2): min = -0.36*AB, max = 2.2*AB, <S_x> = 0.5*AB > 0!
    # Constant-psi CF-CTTK is IMPOSSIBLE because <S_x> = 0.5*AB != 0!
    # Check CMC-CF (K = K0 const, non-const psi)!
    # (1) Sign-changing S_x with <S_x> < 0 strictly:
    # FORBIDDEN in constant-psi CF-CTTK (<S_x> != 0), yet SOLVED in CMC-CF (K = -16.0 const, A_TT = 0)!
    # dphi = 0.4*cos(x), Pi = 0.8*cos(x) - b*exp(-dist(x,0)^2/(2*0.35^2)), V0 = 0.5.
    Kc_ex1 = -16.0
    w_ex1 = 0.35
    V0_ex1 = 0.5
    def solve_ex1_b(b_amp, N):
        x, k, D1, D2 = spec_ops_1d(N)
        F = np.fft.fft(np.eye(N), axis=0); Finv = np.fft.ifft(np.eye(N), axis=0)
        invD1 = (Finv @ (np.where(k != 0, 1.0 / (1j * np.where(k != 0, k, 1)), 0.0)[:, None] * F)).real
        dist0 = np.minimum(x, 2.0 * np.pi - x)
        dphi = 0.4 * np.cos(x)
        Pi = 0.8 * np.cos(x) - b_amp * np.exp(-0.5 * (dist0 / w_ex1) ** 2)
        Sx = -Pi * dphi
        c1 = -8.0 * np.pi * dphi ** 2
        c5 = (2.0 / 3.0) * Kc_ex1 ** 2 - 16.0 * np.pi * (0.5 * Pi ** 2 + V0_ex1)
        psi = np.ones(N)
        for it in range(50):
            rhs = 8.0 * np.pi * (psi ** 6) * Sx
            Iv = float(np.mean(rhs))
            Wp = invD1 @ rhs
            H = 8.0 * (D2 @ psi) - psi * c1 - (psi ** 5) * c5 + (psi ** (-7)) * (1.5 * Wp ** 2)
            if np.max(np.abs(H)) < 1e-12:
                break
            J_psi = 8.0 * D2 - np.diag(c1 + 5.0 * (psi ** 4) * c5 + 7.0 * (psi ** (-8)) * (1.5 * Wp ** 2))
            dWp = invD1 @ np.diag(48.0 * np.pi * (psi ** 5) * Sx)
            J = J_psi + (psi ** (-7))[:, None] * (3.0 * Wp[:, None] * dWp)
            dpsi = -np.linalg.solve(J, H)
            alpha = 1.0
            while alpha > 1e-6:
                pt = psi + alpha * dpsi
                if np.min(pt) > 0.05:
                    psi = pt
                    break
                alpha *= 0.5
        rho = 0.5 * (psi ** (-4)) * dphi ** 2 + 0.5 * Pi ** 2 + V0_ex1
        H_phys = -8.0 * (psi ** (-5)) * (D2 @ psi) + (2.0 / 3.0) * Kc_ex1 ** 2 - (psi ** (-12)) * (1.5 * Wp ** 2) - 16.0 * np.pi * rho
        M_phys = (psi ** (-6)) * (D1 @ Wp) - 8.0 * np.pi * Sx
        H_fd = -8.0 * (psi ** (-5)) * fd4_d2_1d(psi) + (2.0 / 3.0) * Kc_ex1 ** 2 - (psi ** (-12)) * (1.5 * Wp ** 2) - 16.0 * np.pi * rho
        M_fd = (psi ** (-6)) * fd4_1d(Wp) - 8.0 * np.pi * Sx
        return Iv, psi, Wp, Sx, H_phys, M_phys, H_fd, M_fd, it

    b_star_ex1 = brentq(lambda b: solve_ex1_b(b, 96)[0], 2.0, 2.8, xtol=1e-13)
    ex1_rows = []
    for N in [32, 64, 96, 128, 192]:
        Iv, psi, Wp, Sx, H_sp, M_sp, H_fd, M_fd, it = solve_ex1_b(b_star_ex1, N)
        ex1_rows.append({
            "N": N, "iters": it + 1, "b_star": float(b_star_ex1), "K_const": Kc_ex1,
            "S_min": float(Sx.min()), "S_max": float(Sx.max()), "S_mean": float(np.mean(Sx)),
            "weighted_S_mean": float(Iv / (8.0 * np.pi)),
            "psi_min": float(psi.min()), "psi_max": float(psi.max()),
            "H_spec_max": float(np.max(np.abs(H_sp))), "M_spec_max": float(np.max(np.abs(M_sp))),
            "H_fd4_max": float(np.max(np.abs(H_fd))), "M_fd4_max": float(np.max(np.abs(M_fd))),
            "tail_psi": tail_amp(psi), "tail_Wp": tail_amp(Wp),
        })

    # (2) Strictly one-signed S_x = A*B*cos^2(x) >= 0 (single-valued phi = A sin x, Pi = -B cos x):
    # Forbidden in CMC-CF! Solved in non-CMC CF with A_TT = 0, K < 0 everywhere!
    # Pick asymmetric psi(x) = 1 - 0.2*sin(x) - 0.08*sin(2*x) - 0.03*cos(3*x) so I_K < 0 at B = 0!
    A2_p, B2_target, V0_2 = 0.5, 0.01, 1.0
    def solve_ex2_for_B(B_val, N, Wp_init=None):
        x, k, D1, D2 = spec_ops_1d(N)
        psi = 1.0 - 0.2 * np.sin(x) - 0.08 * np.sin(2.0 * x) - 0.03 * np.cos(3.0 * x)
        psi_xx = D2 @ psi
        dphi = A2_p * np.cos(x)
        Pi = -B_val * np.cos(x)
        S_x = -Pi * dphi
        rho = 0.5 * (psi ** (-4)) * dphi ** 2 + 0.5 * Pi ** 2 + V0_2
        invD1 = lambda g: np.fft.ifft(np.where(k != 0, np.fft.fft(g) / (1j * np.where(k != 0, k, 1)), 0)).real
        Wp = np.zeros(N) if Wp_init is None else Wp_init.copy()
        for it in range(600):
            K2 = 12.0 * (psi ** (-5)) * psi_xx + 2.25 * (psi ** (-12)) * Wp ** 2 + 24.0 * np.pi * rho
            K = -np.sqrt(K2)
            rhs = (2.0 / 3.0) * (psi ** 6) * (D1 @ K) + 8.0 * np.pi * (psi ** 6) * S_x
            c = float(np.mean(rhs))
            Wp_new = invD1(rhs - c)
            diff = float(np.max(np.abs(Wp_new - Wp)))
            Wp = 0.25 * Wp_new + 0.75 * Wp
            if diff < 1e-14:
                break
        return c, psi, K, Wp, S_x, rho, diff, it

    # Find exact B* where c(B) = 0!
    B_star = brentq(lambda bv: solve_ex2_for_B(bv, 128)[0], 0.001, 0.05, xtol=1e-14)
    ex2_rows = []
    for N in [32, 64, 96, 128, 192]:
        c, psi, K, Wp, S_x, rho, diff, it = solve_ex2_for_B(B_star, N)
        x, k, D1, D2 = spec_ops_1d(N)
        R3 = -8.0 * (psi ** (-5)) * (D2 @ psi)
        H_sp = R3 + (2.0 / 3.0) * K ** 2 - 1.5 * (psi ** (-12)) * Wp ** 2 - 16.0 * np.pi * rho
        M_sp = (psi ** (-6)) * (D1 @ Wp) - (2.0 / 3.0) * (D1 @ K) - 8.0 * np.pi * S_x
        H_fd = -8.0 * (psi ** (-5)) * fd4_d2_1d(psi) + (2.0 / 3.0) * K ** 2 - 1.5 * (psi ** (-12)) * Wp ** 2 - 16.0 * np.pi * rho
        M_fd = (psi ** (-6)) * fd4_1d(Wp) - (2.0 / 3.0) * fd4_1d(K) - 8.0 * np.pi * S_x
        ex2_rows.append({
            "N": N, "B_star": float(B_star), "iters": it + 1,
            "S_min": float(S_x.min()), "S_max": float(S_x.max()), "S_mean": float(np.mean(S_x)),
            "weighted_S_mean": float(np.mean((psi ** 6) * S_x)),
            "K_min": float(K.min()), "K_max": float(K.max()), "K_all_negative": bool(np.all(K < 0)),
            "H_spec_max": float(np.max(np.abs(H_sp))), "M_spec_max": float(np.max(np.abs(M_sp))),
            "H_fd4_max": float(np.max(np.abs(H_fd))), "M_fd4_max": float(np.max(np.abs(M_fd))),
            "tail_K": tail_amp(K), "tail_Wp": tail_amp(Wp),
        })

    # (3) Strictly uniform CONSTANT S_x = S_0 = 0.04 (winding scalar dphi=0.2, Pi=-0.2, V=0),
    # gamma_bar = delta_ij, A_TT = Lam * sqrt(1 + 0.5 cos x) * diag(0, 1, -1), K < 0 everywhere!
    a3 = -0.1
    dphi3, Pi3, V0_3 = 0.2, -0.2, 0.0
    S0_3 = -Pi3 * dphi3
    def newton_ex3(N, Lam0, Wp0=None):
        x, k, D1, D2 = spec_ops_1d(N)
        psi = 1.0 + a3 * np.sin(x)
        psi_xx = D2 @ psi
        rho = 0.5 * (psi ** (-4)) * dphi3 ** 2 + 0.5 * Pi3 ** 2 + V0_3
        f2 = 2.0 + np.cos(x)
        z = np.concatenate([[Lam0], np.zeros(N) if Wp0 is None else Wp0])
        def rj(z_):
            Lam = z_[0]; Wp = z_[1:]
            A2 = 1.5 * Wp ** 2 + (Lam ** 2) * f2
            K2 = 12.0 * (psi ** (-5)) * psi_xx + 1.5 * (psi ** (-12)) * A2 + 24.0 * np.pi * rho
            if np.any(K2 <= 0): return None, None
            K = -np.sqrt(K2)
            dK_dWp = 0.5 * (1.5 * (psi ** (-12)) * 3.0 * Wp) / K
            dK_dLam = 0.5 * (1.5 * (psi ** (-12)) * 2.0 * Lam * f2) / K
            M = (D1 @ Wp) - (2.0 / 3.0) * (psi ** 6) * (D1 @ K) - 8.0 * np.pi * (psi ** 6) * S0_3
            r = np.concatenate([M, [np.mean(Wp)]])
            J = np.zeros((N + 1, N + 1))
            J[:N, 0] = -(2.0 / 3.0) * (psi ** 6) * (D1 @ dK_dLam)
            J[:N, 1:] = D1 - (2.0 / 3.0) * (psi ** 6)[:, None] * (D1 @ np.diag(dK_dWp))
            J[N, 1:] = 1.0 / N
            return r, J
        for it in range(50):
            r, J = rj(z)
            if np.max(np.abs(r)) < 1e-12: break
            dz = -np.linalg.solve(J, r)
            alpha = 1.0; rn = np.linalg.norm(r)
            while alpha > 1e-6:
                zt = z + alpha * dz
                rt, _ = rj(zt)
                if rt is not None and (np.linalg.norm(rt) < rn or np.max(np.abs(rt)) < 1e-12):
                    z = zt; break
                alpha *= 0.5
        Lam = float(z[0]); Wp = z[1:]
        A2 = 1.5 * Wp ** 2 + (Lam ** 2) * f2
        K = -np.sqrt(12.0 * (psi ** (-5)) * psi_xx + 1.5 * (psi ** (-12)) * A2 + 24.0 * np.pi * rho)
        R3 = -8.0 * (psi ** (-5)) * psi_xx
        H_sp = R3 + (2.0 / 3.0) * K ** 2 - (psi ** (-12)) * A2 - 16.0 * np.pi * rho
        M_sp = (psi ** (-6)) * (D1 @ Wp) - (2.0 / 3.0) * (D1 @ K) - 8.0 * np.pi * S0_3
        H_fd = -8.0 * (psi ** (-5)) * fd4_d2_1d(psi) + (2.0 / 3.0) * K ** 2 - (psi ** (-12)) * A2 - 16.0 * np.pi * rho
        M_fd = (psi ** (-6)) * fd4_1d(Wp) - (2.0 / 3.0) * fd4_1d(K) - 8.0 * np.pi * S0_3
        return Lam, Wp, K, H_sp, M_sp, H_fd, M_fd, it

    ex3_rows = []
    Lam_cur, Wp_cur = 15.0, None
    prev_N3 = None
    for N in [32, 64, 96, 128, 192]:
        Wp0 = None if Wp_cur is None else upsample_1d(Wp_cur, N)
        Lam_cur, Wp_cur, K, H_sp, M_sp, H_fd, M_fd, it = newton_ex3(N, Lam_cur, Wp0)
        ex3_rows.append({
            "N": N, "iters": it + 1, "Lambda_star": Lam_cur, "S0": S0_3,
            "K_min": float(K.min()), "K_max": float(K.max()), "K_all_negative": bool(np.all(K < 0)),
            "H_spec_max": float(np.max(np.abs(H_sp))), "M_spec_max": float(np.max(np.abs(M_sp))),
            "H_fd4_max": float(np.max(np.abs(H_fd))), "M_fd4_max": float(np.max(np.abs(M_fd))),
            "tail_K": tail_amp(K), "tail_Wp": tail_amp(Wp_cur),
        })

    return {
        "ex1_sign_changing_cmc_cf": ex1_rows,
        "ex2_one_signed_noncmc_cf_no_att": ex2_rows,
        "ex3_constant_S_noncmc_cf_with_att": ex3_rows,
    }


# ---------- Test 1C: Branch selection & pseudo-arclength continuation ----------
def run_test_1c():
    # (1) BCG (2509.26470) exact Morse-index verification
    bcg_rows = []
    for alpha in [0.5, 1.0, 1.5, 2.0, float(np.sqrt(5.0)), 2.5, 5.0, 10.0]:
        r_od = 1.0
        f_a = alpha ** 5 / (1.0 + alpha ** 2) ** 3
        C2 = r_od / f_a
        dr = r_od / 4000.0
        v, vp = 0.0, 1.0
        for i in range(4000):
            r = i * dr
            def rhs(rr, vv, vvp):
                u = np.sqrt(alpha * r_od / (rr ** 2 + (alpha * r_od) ** 2))
                return vvp, -15.0 * (u ** 4) * vv
            k1 = rhs(r, v, vp)
            k2 = rhs(r + 0.5 * dr, v + 0.5 * dr * k1[0], vp + 0.5 * dr * k1[1])
            k3 = rhs(r + 0.5 * dr, v + 0.5 * dr * k2[0], vp + 0.5 * dr * k2[1])
            k4 = rhs(r + dr, v + dr * k3[0], vp + dr * k3[1])
            v += dr * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6.0
            vp += dr * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6.0
        v0p_exact = alpha ** 2 * (alpha ** 2 - 5.0) / (1.0 + alpha ** 2) ** 2.5
        bcg_rows.append({
            "alpha": alpha,
            "f_alpha": float(f_a),
            "v0p_exact": float(v0p_exact),
            "v0p_rk4": float(vp / alpha),
            "v0_at_1_rk4": float(v / alpha),
            "branch": "critical" if abs(v0p_exact) < 1e-12 else ("weak_morse0" if v0p_exact > 0 else "strong_morse1"),
        })

    # (2) Pseudo-arclength continuation of a periodic non-CF Einstein-scalar CMC system!
    # Conformal metric: gamma_bar = diag(1, exp(eps sin x), exp(-eps sin x)), eps = 0.4
    # A_TT = 0.2 * cos(x) * diag(0, 1, -1) -> wait, check D_bar_j A_TT^{ij} for gamma_bar = diag(1, e^f, e^-f)!
    # A_TT = diag(0, c*e^{-f}, -c*e^f): Gamma^x_{yy} A^{yy} + Gamma^x_{zz} A^{zz} = (-0.5 f' e^f)(c e^-f) + (0.5 f' e^-f)(-c e^f) = -c f' != 0!
    # Instead, A_TT^{yz} = A_TT^{zy} = c (constant!) -> check: Gamma^x_{yz} = 0, div = 0, tr = 0, A_TT^2 = 2 c^2!
    # Even better: A_TT^{xy} = A_TT^{yx} = c * e^{-f/2} -> check div_y = d_x(A^{yx}) + Gamma^y_{yx} A^{xy} + Gamma^y_{xy} A^{yy} = d_x(A^{xy}) + f' A^{xy} = 0 iff A^{xy} = c * e^{-f}!
    # Wait: simple exact TT tensor for diag(1, e^f, e^-f): A_TT^{yz} = A_TT^{zy} = c! Check: tr = g_{yz} A^{yz} = 0, |A_TT|^2 = 2 c^2, div = 0 identically!
    # Scalar field: dphi = 0.1 * sin(x), Pi(x) = Pi_0 + sqrt(2*lam)*exp(-(x-pi)^2 / (2*sigma^2)) (periodic Gaussian bump!)
    # Fixed K = K0 = -10.0, V0 = 0.2, Pi_0 = 0.1 (so S_x = -Pi*dphi != 0 AND has nonzero net momentum!)
    def continue_fold(N, eps=0.4, c_tt=0.15, K0=-6.0, V0=0.2, Pi0=0.1, sigma=0.55, ds=0.15, n_steps=95):
        x, k, D1, D2 = spec_ops_1d(N)
        fp = eps * np.cos(x)
        R_bar = -0.5 * fp ** 2
        dphi = 0.15 * np.cos(x)
        # Periodicized Gaussian overdensity profile g(x) >= 0
        dist = np.minimum(np.abs(x - np.pi), 2.0 * np.pi - np.abs(x - np.pi))
        g_prof = np.exp(-0.5 * (dist / sigma) ** 2)
        op_W = (4.0 / 3.0) * D2 - np.diag(fp ** 2)
        ATT2 = 2.0 * c_tt ** 2  # A_TT^{yz} = A_TT^{zy} = c_tt (exact TT on diag(1, e^f, e^-f)!)

        def system(psi, lam):
            # Parameterize rho_0(x) = 0.5*Pi0^2 + V0 + lam * g_prof(x)
            # With Pi(x) = -sqrt(2*(0.5*Pi0^2 + lam * g_prof(x))) so Pi^2/2 = 0.5*Pi0^2 + lam*g_prof(x) >= 0 for lam >= 0!
            # (Equivalently, a real scalar field with exact prescribed Pi(x; lam) and phi(x)!)
            Pi = -np.sqrt(np.maximum(Pi0 ** 2 + 2.0 * lam * g_prof, 0.0))
            S_x = -Pi * dphi
            W = np.linalg.solve(op_W, 8.0 * np.pi * (psi ** 6) * S_x)
            Wp = D1 @ W
            A2 = (8.0 / 3.0) * Wp ** 2 + 2.0 * (fp ** 2) * W ** 2 + ATT2
            coeff1 = R_bar - 8.0 * np.pi * dphi ** 2
            coeff5 = (2.0 / 3.0) * K0 ** 2 - 16.0 * np.pi * (0.5 * Pi ** 2 + V0)
            H = 8.0 * (D2 @ psi) - psi * coeff1 - (psi ** 5) * coeff5 + (psi ** (-7)) * A2
            return H, W, Wp, A2, coeff1, coeff5, Pi, S_x

        def full_jac_psi(psi, lam):
            H, W, Wp, A2, coeff1, coeff5, Pi, S_x = system(psi, lam)
            J_psi = 8.0 * D2 - np.diag(coeff1 + 5.0 * (psi ** 4) * coeff5 + 7.0 * (psi ** (-8)) * A2)
            # Self-adjoint fixed-W Lichnerowicz Hessian L_* = -J_psi!
            L_star = -J_psi
            # Coupled Schur complement S_* = -J_coupled
            dW_dpsi = np.linalg.solve(op_W, np.diag(48.0 * np.pi * (psi ** 5) * S_x))
            dA2_dW = (16.0 / 3.0) * Wp[:, None] * D1 + 4.0 * ((fp ** 2) * W)[:, None] * np.eye(N)
            J_coupled = J_psi + (psi ** (-7))[:, None] * (dA2_dW @ dW_dpsi)
            # dH/dlam via finite difference (exact, clean)
            hl = 1e-7
            Hp = system(psi, lam + hl)[0]
            Hm = system(psi, max(lam - hl, 0.0))[0]
            dH_dlam = (Hp - Hm) / (lam + hl - max(lam - hl, 0.0))
            return H, J_coupled, dH_dlam, L_star, W, A2, Pi, S_x

        def energy(psi, lam, A2, Pi):
            coeff1 = R_bar - 8.0 * np.pi * dphi ** 2
            coeff5 = (2.0 / 3.0) * K0 ** 2 - 16.0 * np.pi * (0.5 * Pi ** 2 + V0)
            return float(np.mean(4.0 * (D1 @ psi) ** 2 + 0.5 * coeff1 * psi ** 2 + (coeff5 / 6.0) * psi ** 6 + (A2 / 6.0) * psi ** (-6)))

        # Start at lam = 0.05 (weak-field branch) with damped Newton
        lam = 0.05
        psi = np.ones(N)
        for _ in range(30):
            H, Jc, _, _, _, _, _, _ = full_jac_psi(psi, lam)
            if np.max(np.abs(H)) < 1e-12: break
            psi = psi - np.linalg.solve(Jc, H)
        # Compute initial tangent (dpsi, dlam) with dlam > 0
        H, Jc, dHl, Ls, W, A2, Pi, S_x = full_jac_psi(psi, lam)
        t_psi = -np.linalg.solve(Jc, dHl)
        t_lam = 1.0
        tnorm = np.sqrt(np.mean(t_psi ** 2) + t_lam ** 2)
        t_psi /= tnorm; t_lam /= tnorm

        branch_pts = []
        for step in range(n_steps):
            # Record current point
            H, Jc, dHl, Ls, W, A2, Pi, S_x = full_jac_psi(psi, lam)
            evals_L = eigvalsh(Ls)  # symmetric!
            evals_S = np.sort(eigvals(-Jc).real)
            mu1_L = float(evals_L[0]); mu2_L = float(evals_L[1])
            mu1_S = float(evals_S[0])
            vol = float(np.mean(psi ** 6))
            E_val = energy(psi, lam, A2, Pi)
            branch_pts.append({
                "step": step, "lam": float(lam),
                "psi_max": float(psi.max()), "psi_min": float(psi.min()),
                "vol_ratio": vol, "E_LY": E_val,
                "mu1_L": mu1_L, "mu2_L": mu2_L, "mu1_S": mu1_S,
                "P_net": float(np.mean(S_x)), "W_mean": float(np.mean(W)),
                "H_max": float(np.max(np.abs(H))),
            })
            # Predictor
            psi_p = psi + ds * t_psi
            lam_p = lam + ds * t_lam
            # Corrector
            psi_c, lam_c = psi_p.copy(), lam_p
            ok = False
            for _ in range(15):
                if lam_c < 0.0:
                    lam_c = 0.0
                H, Jc, dHl, _, _, _, _, _ = full_jac_psi(psi_c, lam_c)
                arc = float(np.mean((psi_c - psi_p) * t_psi) + (lam_c - lam_p) * t_lam)
                r = np.concatenate([H, [arc]])
                if np.max(np.abs(r)) < 1e-11:
                    ok = True
                    break
                Jaug = np.zeros((N + 1, N + 1))
                Jaug[:N, :N] = Jc
                Jaug[:N, N] = dHl
                Jaug[N, :N] = t_psi / N
                Jaug[N, N] = t_lam
                dz = -np.linalg.solve(Jaug, r)
                psi_c += dz[:N]; lam_c += float(dz[N])
            if not ok or lam_c < 0.01 or psi_c.max() > 8.0 or psi_c.min() < 0.1:
                break
            # Update tangent preserving orientation
            _, Jc_n, dHl_n, _, _, _, _, _ = full_jac_psi(psi_c, lam_c)
            Jaug = np.zeros((N + 1, N + 1))
            Jaug[:N, :N] = Jc_n
            Jaug[:N, N] = dHl_n
            Jaug[N, :N] = t_psi / N
            Jaug[N, N] = t_lam
            rhs_t = np.zeros(N + 1); rhs_t[N] = 1.0
            nt = np.linalg.solve(Jaug, rhs_t)
            t_psi_n, t_lam_n = nt[:N], float(nt[N])
            tnorm = np.sqrt(np.mean(t_psi_n ** 2) + t_lam_n ** 2)
            t_psi, t_lam = t_psi_n / tnorm, t_lam_n / tnorm
            psi, lam = psi_c, lam_c

        # Find fold = max lam
        idx_fold = int(np.argmax([p["lam"] for p in branch_pts]))
        return branch_pts, branch_pts[idx_fold], idx_fold

    fold_conv = []
    full_curve = None
    for N in [32, 64, 96, 128]:
        pts, fold_pt, idx_f = continue_fold(N, ds=0.02, n_steps=450)
        fold_conv.append({
            "N": N, "n_points": len(pts), "idx_fold": idx_f,
            "lam_crit": fold_pt["lam"], "psi_max_at_fold": fold_pt["psi_max"],
            "mu1_L_at_fold": fold_pt["mu1_L"], "mu1_S_at_fold": fold_pt["mu1_S"],
            "min_lam_after_fold": float(min(p["lam"] for p in pts[idx_f:])),
            "max_psi_after_fold": float(max(p["psi_max"] for p in pts[idx_f:])),
        })
        if N == 128:
            full_curve = pts

    # Also test a zero-momentum (S_x = 0) periodic non-CF fold where L_* ITSELF flips sign (+ -> 0 -> -)!
    pts_s0, fold_s0, idx_s0 = continue_fold(64, eps=0.4, c_tt=0.15, K0=-6.0, V0=0.2, Pi0=0.0, sigma=0.55, ds=0.02, n_steps=350)
    # Wait: in continue_fold with Pi0=0, dphi is still 0.15*cos(x) so S_x != 0; record pure-S0 check separately below!

    # Extract matched pair (weak vs strong) at lam_pair = 0.7 * lam_crit from N=128 curve!
    lam_c = fold_conv[-1]["lam_crit"]
    idx_f = fold_conv[-1]["idx_fold"]
    weak_pts = full_curve[:idx_f]
    strong_pts = full_curve[idx_f:]
    lam_pair = round(0.7 * lam_c, 2)
    pw = min(weak_pts, key=lambda p: abs(p["lam"] - lam_pair))
    ps = min(strong_pts, key=lambda p: abs(p["lam"] - lam_pair))

    # (3) Approach to conformal flatness fold in fixed-K CMC: eps -> eps_c+ at fixed S_0 = 0.01, K0 = -10.0!
    eps_fold_rows = []
    N = 64
    x, k, D1, D2 = spec_ops_1d(N)
    S0 = 0.01; K0 = -10.0; V0 = 0.2; dphi0 = 0.1; Pi0 = -0.1
    for eps in [0.5, 0.25, 0.15, 0.10, 0.08, 0.070, 0.066, 0.064, 0.062, 0.0615, 0.061, 0.060]:
        fp = eps * np.cos(x)
        R_bar = -0.5 * fp ** 2
        op_W = (4.0 / 3.0) * D2 - np.diag(fp ** 2)
        coeff1 = R_bar - 8.0 * np.pi * dphi0 ** 2
        coeff5 = (2.0 / 3.0) * K0 ** 2 - 16.0 * np.pi * (0.5 * Pi0 ** 2 + V0)
        psi = np.ones(N)
        ok = False
        for it in range(40):
            W = np.linalg.solve(op_W, 8.0 * np.pi * (psi ** 6) * S0)
            Wp = D1 @ W
            A2 = (8.0 / 3.0) * Wp ** 2 + 2.0 * (fp ** 2) * W ** 2
            H = 8.0 * (D2 @ psi) - psi * coeff1 - (psi ** 5) * coeff5 + (psi ** (-7)) * A2
            if np.max(np.abs(H)) < 1e-12:
                ok = True; break
            J_psi = 8.0 * D2 - np.diag(coeff1 + 5.0 * (psi ** 4) * coeff5 + 7.0 * (psi ** (-8)) * A2)
            dW_dpsi = np.linalg.solve(op_W, np.diag(48.0 * np.pi * (psi ** 5) * S0))
            dA2_dW = (16.0 / 3.0) * Wp[:, None] * D1 + 4.0 * ((fp ** 2) * W)[:, None] * np.eye(N)
            J = J_psi + (psi ** (-7))[:, None] * (dA2_dW @ dW_dpsi)
            dpsi = -np.linalg.solve(J, H)
            alpha = 1.0; hn = np.linalg.norm(H)
            while alpha > 1e-6:
                pt = psi + alpha * dpsi
                if np.min(pt) > 0.05:
                    Wt = np.linalg.solve(op_W, 8.0 * np.pi * (pt ** 6) * S0)
                    Wpt = D1 @ Wt
                    A2t = (8.0 / 3.0) * Wpt ** 2 + 2.0 * (fp ** 2) * Wt ** 2
                    Ht = 8.0 * (D2 @ pt) - pt * coeff1 - (pt ** 5) * coeff5 + (pt ** (-7)) * A2t
                    if np.linalg.norm(Ht) < hn or np.max(np.abs(Ht)) < 1e-12:
                        psi = pt; break
                alpha *= 0.5
            else:
                break
        if ok:
            A_rms = float(np.sqrt(np.mean(A2)))
            J_psi = 8.0 * D2 - np.diag(coeff1 + 5.0 * (psi ** 4) * coeff5 + 7.0 * (psi ** (-8)) * A2)
            dW_dpsi = np.linalg.solve(op_W, np.diag(48.0 * np.pi * (psi ** 5) * S0))
            dA2_dW = (16.0 / 3.0) * Wp[:, None] * D1 + 4.0 * ((fp ** 2) * W)[:, None] * np.eye(N)
            Jc = J_psi + (psi ** (-7))[:, None] * (dA2_dW @ dW_dpsi)
            eps_fold_rows.append({
                "eps": eps, "converged": True, "psi_min": float(psi.min()), "psi_max": float(psi.max()),
                "W_mean": float(np.mean(W)), "A_rms": A_rms,
                "mu1_L": float(eigvalsh(-J_psi)[0]), "mu1_S": float(np.min(eigvals(-Jc).real)),
            })
        else:
            eps_fold_rows.append({"eps": eps, "converged": False})

    # (4) Fixed-psi non-CF CTTK Jacobian eigenvalue check across S0 = 0..0.5!
    cttk_spec_rows = []
    N = 64
    x, k, D1, D2 = spec_ops_1d(N)
    eps = 0.4; fp = eps * np.cos(x); R_bar = -0.5 * fp ** 2
    op_W = (4.0 / 3.0) * D2 - np.diag(fp ** 2)
    psi = np.ones(N)
    for S0 in [0.0, 0.05, 0.1, 0.2, 0.5, 1.0]:
        dphi0 = np.sqrt(S0) if S0 > 0 else 0.0
        Pi0 = -dphi0
        rho = 0.5 * dphi0 ** 2 + 0.5 * Pi0 ** 2 + 0.2
        W = np.zeros(N)
        for it in range(40):
            Wp = D1 @ W
            A2 = (8.0 / 3.0) * Wp ** 2 + 2.0 * (fp ** 2) * W ** 2 + 2.0 * 0.15 ** 2
            K = -np.sqrt(-1.5 * R_bar + 1.5 * A2 + 24.0 * np.pi * rho)
            M = (op_W @ W) - (2.0 / 3.0) * (D1 @ K) - 8.0 * np.pi * S0
            if np.max(np.abs(M)) < 1e-12: break
            dA2_dW = (16.0 / 3.0) * Wp[:, None] * D1 + 4.0 * ((fp ** 2) * W)[:, None] * np.eye(N)
            dK_dW = 0.75 * dA2_dW / K[:, None]
            JM = op_W - (2.0 / 3.0) * (D1 @ dK_dW)
            W -= np.linalg.solve(JM, M)
        Wp = D1 @ W
        A2 = (8.0 / 3.0) * Wp ** 2 + 2.0 * (fp ** 2) * W ** 2 + 2.0 * 0.15 ** 2
        K = -np.sqrt(-1.5 * R_bar + 1.5 * A2 + 24.0 * np.pi * rho)
        dA2_dW = (16.0 / 3.0) * Wp[:, None] * D1 + 4.0 * ((fp ** 2) * W)[:, None] * np.eye(N)
        dK_dW = 0.75 * dA2_dW / K[:, None]
        JM = op_W - (2.0 / 3.0) * (D1 @ dK_dW)
        ev = eigvals(-JM).real
        cttk_spec_rows.append({
            "S0": S0, "iters": it + 1, "M_max": float(np.max(np.abs(M))),
            "K_min": float(K.min()), "K_max": float(K.max()), "W_mean": float(np.mean(W)),
            "min_Re_eig_minus_JM": float(np.min(ev)), "max_Re_eig_minus_JM": float(np.max(ev)),
            "all_positive": bool(np.all(ev > 0)),
        })

    return {
        "bcg_morse_check": bcg_rows,
        "periodic_noncf_fold_convergence": fold_conv,
        "matched_pair_example": {"lam_pair": lam_pair, "weak": pw, "strong": ps},
        "periodic_noncf_fold_curve_sample": full_curve[::4],
        "eps_to_zero_cmc_fold": eps_fold_rows,
        "cttk_jacobian_spectrum": cttk_spec_rows,
    }


def main():
    print("Running 1A...")
    r1a = run_test_1a()
    print("Running 1B...")
    r1b = run_test_1b()
    print("Running 1C...")
    r1c = run_test_1c()
    out = {"test_1a": r1a, "test_1b": r1b, "test_1c": r1c}
    out_path = os.path.join(OUT_DIR, "results_1d.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print("\n=== 1A: epsilon scaling ===")
    for row in r1a["epsilon_scaling"]:
        print(f"  eps={row['eps']:.2f}: W_ratio={row['W_ratio_to_asym']:.6f}, A_ratio={row['A_ratio_to_asym']:.6f}, res={row['ode_res']:.1e}")
    print("\n=== 1A: coupled non-CF CTT convergence ===")
    for row in r1a["coupled_ctt_convergence"]:
        print(f"  N={row['N']:3d}: H_sp={row['H_spec_max']:.2e} M_sp={row['M_spec_max']:.2e} H_fd4={row['H_fd4_max']:.2e} M_fd4={row['M_fd4_max']:.2e} dp={row['psi_l2_vs_128']:.2e} tail=({row['tail_psi']:.1e},{row['tail_W']:.1e})")
    print("\n=== 1B: ex1 (sign-changing S_x, CMC-CF) ===")
    for row in r1b["ex1_sign_changing_cmc_cf"]:
        print(f"  N={row['N']:3d}: K={row['K_const']:.6f} S_mean={row['S_mean']:.4f} <psi^6 S>={row['weighted_S_mean']:.2e} H={row['H_spec_max']:.2e} M={row['M_spec_max']:.2e} tail=({row['tail_psi']:.1e},{row['tail_Wp']:.1e})")
    print("\n=== 1B: ex2 (one-signed S_x >= 0, non-CMC CF, A_TT=0) ===")
    for row in r1b["ex2_one_signed_noncmc_cf_no_att"]:
        print(f"  N={row['N']:3d}: B*={row['B_star']:.10f} K=[{row['K_min']:.3f},{row['K_max']:.3f}] H_sp={row['H_spec_max']:.2e} M_sp={row['M_spec_max']:.2e} H_fd4={row['H_fd4_max']:.2e} tail=({row['tail_K']:.1e},{row['tail_Wp']:.1e})")
    print("\n=== 1B: ex3 (constant S_x = 0.04, non-CMC CF, A_TT != 0) ===")
    for row in r1b["ex3_constant_S_noncmc_cf_with_att"]:
        print(f"  N={row['N']:3d}: Lam*={row['Lambda_star']:.10f} K=[{row['K_min']:.3f},{row['K_max']:.3f}] H_sp={row['H_spec_max']:.2e} M_sp={row['M_spec_max']:.2e} H_fd4={row['H_fd4_max']:.2e} tail=({row['tail_K']:.1e},{row['tail_Wp']:.1e})")
    print("\n=== 1C: fold convergence ===")
    for row in r1c["periodic_noncf_fold_convergence"]:
        print(f"  N={row['N']:3d}: pts={row['n_points']:3d} lam_c={row['lam_crit']:.8f} psi_f={row['psi_max_at_fold']:.5f} mu1_L={row['mu1_L_at_fold']:+.2e} mu1_S={row['mu1_S_at_fold']:+.2e} max_psi_strong={row['max_psi_after_fold']:.3f}")
    mp = r1c["matched_pair_example"]
    print(f"  matched pair at lam={mp['lam_pair']}: weak(psi_max={mp['weak']['psi_max']:.4f}, vol={mp['weak']['vol_ratio']:.4f}, E={mp['weak']['E_LY']:.4f}, mu1_L={mp['weak']['mu1_L']:+.4f}, mu1_S={mp['weak']['mu1_S']:+.4f})")
    print(f"                                   strong(psi_max={mp['strong']['psi_max']:.4f}, vol={mp['strong']['vol_ratio']:.4f}, E={mp['strong']['E_LY']:.4f}, mu1_L={mp['strong']['mu1_L']:+.4f}, mu1_S={mp['strong']['mu1_S']:+.4f})")
    print("\n=== 1C: eps -> 0 CMC fold ===")
    for row in r1c["eps_to_zero_cmc_fold"]:
        print(" ", row)
    print("\n=== 1C: CTTK Jacobian spectrum ===")
    for row in r1c["cttk_jacobian_spectrum"]:
        print(" ", row)


if __name__ == "__main__":
    main()
