#!/usr/bin/env python3
"""
Fast batched PyTorch (complex128, exact autograd) 2D periodic RCWA inverse design
of lossless dielectric layers (h < lambda_0, p < lambda_min, 1 <= n(x,z) <= n_max)
maximizing excess delay-bandwidth product (tau_av - h/c) * Delta_omega
under |t|^2 >= 0.80 and |tau - tau_av| <= 0.10 * tau_av.

Uses:
  - Hermitian eigh() for TE (and P^{1/2} Q P^{1/2} Hermitian eigh() for TM!)
  - Stage 1: target linear-phase complex transmission matching |t(w) - exp(i*(phi0 + tau_t*(w-w0)))|^2
             (smooth, immune to phase-unwrapping failures and Fano traps!)
  - Stage 2: direct exact constraint polishing (|t|^2 >= 0.815, |tau - tau_av|/tau_av <= 0.095)
             maximizing (tau_av - h) * dw using exact phase-difference tau = arg(t_{k+1}/t_{k-1})/(2*dw)
  - Optional tanh binarization continuation to exact binary {1, n_max^2}
  - Final strict validation via independent numpy rcwa2d.py!
"""
import json
import time
import numpy as np
import torch
torch.set_num_threads(1)

import sys
sys.path.insert(0, "submission/PC-012845")
from rcwa2d import solve_rcwa, sweep_spectrum, evaluate_band_metrics


def toeplitz_torch(vals, M):
    """Build (2M+1)x(2M+1) Toeplitz matrix from real/complex grid vals (Nx,)."""
    Nx = vals.shape[0]
    fft = torch.fft.fft(vals.to(torch.complex128)) / Nx
    idx = torch.arange(2 * M + 1, device=vals.device)
    diff = (idx[:, None] - idx[None, :]) % Nx
    return fft[diff]


def rcwa_te_batched_torch(eps_layers, d_layers, p, M, omegas, kx0=0.0):
    """
    Batched 2D TE RCWA in PyTorch complex128 for real lossless eps_layers (L, Nx).
    All lengths in units of lam0 = 1, c = 1, time exp(-i*omega*t).
    Returns specular transmission t (nw,) and reflection r1 (nw,).
    """
    nw = omegas.shape[0]
    N = 2 * M + 1
    ms = torch.arange(-M, M + 1, dtype=torch.float64)
    kx = kx0 + ms * (2.0 * np.pi / p)  # (N,)
    # Air kz0: (nw, N)
    kz0_2 = omegas[:, None]**2 - kx[None, :]**2
    kz0 = torch.where(kz0_2 >= 0, torch.sqrt(torch.clamp(kz0_2, min=0.0)).to(torch.complex128),
                      1j * torch.sqrt(torch.clamp(-kz0_2, min=0.0)).to(torch.complex128))
    v0 = kz0 / omegas[:, None]  # (nw, N)
    v0_inv = 1.0 / v0

    I = torch.eye(N, dtype=torch.complex128).unsqueeze(0).expand(nw, N, N)
    Z = torch.zeros((nw, N, N), dtype=torch.complex128)
    S11, S12, S21, S22 = Z, I, I, Z

    L = eps_layers.shape[0]
    kx_n2 = (kx[None, :] / omegas[:, None])**2  # (nw, N)

    for l in range(L):
        E = toeplitz_torch(eps_layers[l], M)  # (N, N) Hermitian!
        Q = E.unsqueeze(0) - torch.diag_embed(kx_n2).to(torch.complex128)  # (nw, N, N) Hermitian!
        # Enforce exact Hermitian symmetry numerically
        Q = 0.5 * (Q + Q.conj().transpose(-1, -2))
        jit = (1e-11 * torch.linspace(-1.0, 1.0, N, dtype=torch.float64)).to(torch.complex128)
        Q = Q + torch.diag(jit).unsqueeze(0)
        evals, W = torch.linalg.eigh(Q)  # evals real (nw, N), W unitary (nw, N, N)
        e_pos = torch.clamp(evals, min=1e-10)
        e_neg = torch.clamp(-evals, min=1e-10)
        lam = torch.where(evals >= 0, torch.sqrt(e_pos).to(torch.complex128),
                          1j * torch.sqrt(e_neg).to(torch.complex128))
        # V = Q W lam^{-1} = W diag(lam)
        V = W * lam.unsqueeze(-2)
        V0inv_V = v0_inv.unsqueeze(-1) * V
        Al = W + V0inv_V
        Bl = W - V0inv_V
        x = torch.exp(1j * omegas[:, None] * lam * d_layers[l])  # (nw, N)
        Ainv_B = torch.linalg.solve(Al, Bl)
        X_Ainv_B_X = x.unsqueeze(-1) * (Ainv_B * x.unsqueeze(-2))
        Ml = Al - Bl @ X_Ainv_B_X
        T1 = Bl - Al @ X_Ainv_B_X
        T2 = (Al - Bl @ Ainv_B) * x.unsqueeze(-2)
        # Solve L11 @ Ml = T1  =>  Ml^T @ L11^T = T1^T
        MlT = Ml.transpose(-1, -2)
        L11 = torch.linalg.solve(MlT, T1.transpose(-1, -2)).transpose(-1, -2)
        L21 = torch.linalg.solve(MlT, T2.transpose(-1, -2)).transpose(-1, -2)
        # Redheffer star: S = S * L (L is symmetric: L12=L21, L22=L11)
        if l == 0:
            S11, S12, S21, S22 = L11, L21, L21, L11
        else:
            D = torch.linalg.solve(I - L11 @ S22, I)
            F = torch.linalg.solve(I - S22 @ L11, I)
            nS11 = S11 + S12 @ D @ L11 @ S21
            nS12 = S12 @ D @ L21
            nS21 = L21 @ F @ S21
            nS22 = L11 + L21 @ F @ S22 @ L21
            S11, S12, S21, S22 = nS11, nS12, nS21, nS22

    return S21[:, M, M], S11[:, M, M]


def rcwa_tm_batched_torch(eps_layers, d_layers, p, M, omegas, kx0=0.0):
    """
    Batched 2D TM RCWA (Li's inverse rule) in PyTorch complex128 using Hermitian eigh
    on P^{1/2} Q P^{1/2}!
    """
    nw = omegas.shape[0]
    N = 2 * M + 1
    ms = torch.arange(-M, M + 1, dtype=torch.float64)
    kx = kx0 + ms * (2.0 * np.pi / p)
    kz0_2 = omegas[:, None]**2 - kx[None, :]**2
    kz0 = torch.where(kz0_2 >= 0, torch.sqrt(torch.clamp(kz0_2, min=0.0)).to(torch.complex128),
                      1j * torch.sqrt(torch.clamp(-kz0_2, min=0.0)).to(torch.complex128))
    v0 = kz0 / omegas[:, None]
    v0_inv = 1.0 / v0

    I1 = torch.eye(N, dtype=torch.complex128)
    I = I1.unsqueeze(0).expand(nw, N, N)
    L = eps_layers.shape[0]
    kx_n = (kx[None, :] / omegas[:, None]).to(torch.complex128)  # (nw, N)

    for l in range(L):
        E = toeplitz_torch(eps_layers[l], M)
        A = toeplitz_torch(1.0 / eps_layers[l], M)
        E = 0.5 * (E + E.conj().transpose(-1, -2))
        A = 0.5 * (A + A.conj().transpose(-1, -2))
        # A is Hermitian PD => A = U diag(a) U^H => P = A^{-1}, P^{1/2} = U diag(a^{-1/2}) U^H
        a_eval, a_U = torch.linalg.eigh(A)
        a_eval = torch.clamp(a_eval, min=1e-12)
        P_half = (a_U * (1.0 / torch.sqrt(a_eval)).unsqueeze(-2)) @ a_U.conj().transpose(-1, -2)
        Einv = torch.linalg.solve(E, I1)
        # Q(w) = I - Kx/w Einv Kx/w
        Q = I - kx_n.unsqueeze(-1) * Einv.unsqueeze(0) * kx_n.unsqueeze(-2)
        Q = 0.5 * (Q + Q.conj().transpose(-1, -2))
        H = P_half.unsqueeze(0) @ Q @ P_half.unsqueeze(0)
        H = 0.5 * (H + H.conj().transpose(-1, -2))
        jit = (1e-11 * torch.linspace(-1.0, 1.0, N, dtype=torch.float64)).to(torch.complex128)
        H = H + torch.diag(jit).unsqueeze(0)
        evals, Y = torch.linalg.eigh(H)  # P Q (P^{1/2} Y) = (P^{1/2} Y) diag(evals)
        W = P_half.unsqueeze(0) @ Y
        e_pos = torch.clamp(evals, min=1e-10)
        e_neg = torch.clamp(-evals, min=1e-10)
        lam = torch.where(evals >= 0, torch.sqrt(e_pos).to(torch.complex128),
                          1j * torch.sqrt(e_neg).to(torch.complex128))
        V = (Q @ W) / lam.unsqueeze(-2)
        V0inv_V = v0_inv.unsqueeze(-1) * V
        Al = W + V0inv_V
        Bl = W - V0inv_V
        x = torch.exp(1j * omegas[:, None] * lam * d_layers[l])
        Ainv_B = torch.linalg.solve(Al, Bl)
        X_Ainv_B_X = x.unsqueeze(-1) * (Ainv_B * x.unsqueeze(-2))
        Ml = Al - Bl @ X_Ainv_B_X
        T1 = Bl - Al @ X_Ainv_B_X
        T2 = (Al - Bl @ Ainv_B) * x.unsqueeze(-2)
        MlT = Ml.transpose(-1, -2)
        L11 = torch.linalg.solve(MlT, T1.transpose(-1, -2)).transpose(-1, -2)
        L21 = torch.linalg.solve(MlT, T2.transpose(-1, -2)).transpose(-1, -2)
        if l == 0:
            S11, S12, S21, S22 = L11, L21, L21, L11
        else:
            D = torch.linalg.solve(I - L11 @ S22, I)
            F = torch.linalg.solve(I - S22 @ L11, I)
            nS11 = S11 + S12 @ D @ L11 @ S21
            nS12 = S12 @ D @ L21
            nS21 = L21 @ F @ S21
            nS22 = L11 + L21 @ F @ S22 @ L21
            S11, S12, S21, S22 = nS11, nS12, nS21, nS22

    return S21[:, M, M], S11[:, M, M]


def verify_torch_vs_numpy():
    rng = np.random.default_rng(7)
    eps_np = 1.0 + 11.25 * rng.uniform(0, 1, (3, 32))
    d_np = np.array([0.21, 0.33, 0.19])
    p = 0.68
    ws_np = np.linspace(5.5, 7.1, 17)
    M = 6
    lays = [{"d": float(d_np[l]), "eps_grid": eps_np[l].tolist()} for l in range(3)]
    for pol, fn in [("TE", rcwa_te_batched_torch), ("TM", rcwa_tm_batched_torch)]:
        eps_t = torch.tensor(eps_np, dtype=torch.float64, requires_grad=True)
        d_t = torch.tensor(d_np, dtype=torch.float64, requires_grad=True)
        p_t = torch.tensor(p, dtype=torch.float64, requires_grad=True)
        ws_t = torch.tensor(ws_np, dtype=torch.float64)
        t_th, r_th = fn(eps_t, d_t, p_t, M, ws_t)
        spec = sweep_spectrum(lays, p, M, ws_np, pol=pol)
        err_t = np.max(np.abs(t_th.detach().numpy() - spec["t"]))
        err_r = np.max(np.abs(r_th.detach().numpy() - spec["r1"]))
        # quick grad check
        loss = (t_th.abs()**2).sum()
        loss.backward()
        assert torch.isfinite(eps_t.grad).all() and torch.isfinite(d_t.grad).all() and torch.isfinite(p_t.grad).all()
        print(f"  torch vs numpy ({pol}): max|dt|={err_t:.2e}, max|dr|={err_r:.2e}, grad_norm={eps_t.grad.norm().item():.3e}")
        assert err_t < 1e-11 and err_r < 1e-11


def optimize_target_dbp(h, n_max, pol, bw_frac, target_dbp, L=3, Nx=48, z_sym=False,
                        M_opt=7, n_f=65, steps1=160, steps2=140, binarize=False,
                        fixed_phi0=None, seed=0, lr=0.12):
    """
    Inverse design a lossless dielectric layer of total thickness h, period p < 0.96/f2,
    eps(x,z) in [1, n_max^2] matching target excess DBP = target_dbp over f in [1-bw/2, 1+bw/2].
    """
    torch.manual_seed(seed)
    np.random.seed(seed)
    f1, f2 = 1.0 - 0.5 * bw_frac, 1.0 + 0.5 * bw_frac
    p_max = 0.96 / f2
    p_min = max(0.45, 0.72 * p_max)
    ws_np = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, n_f)
    dw_step = float(ws_np[1] - ws_np[0])
    dw_tot = float(ws_np[-1] - ws_np[0])
    w0 = 2.0 * np.pi
    ws_t = torch.tensor(ws_np, dtype=torch.float64)
    tau_target = h + target_dbp / dw_tot
    eps_hi = n_max**2

    L_ind = (L + 1) // 2 if z_sym else L
    # Parameterize logits for eps, optional layer thicknesses, period p, and free phase offset phi0
    logits = (0.8 * torch.randn(L_ind, Nx, dtype=torch.float64) + 0.3).requires_grad_(True)
    p_logit = torch.tensor(1.0, dtype=torch.float64, requires_grad=True)  # start near p_max (high DOS!)
    d_logits = torch.zeros(L_ind, dtype=torch.float64, requires_grad=True)
    if fixed_phi0 is None:
        phi0 = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
        params = [logits, p_logit, d_logits, phi0]
    else:
        phi0 = torch.tensor(float(fixed_phi0), dtype=torch.float64, requires_grad=False)
        params = [logits, p_logit, d_logits]

    fn = rcwa_te_batched_torch if pol == "TE" else rcwa_tm_batched_torch

    def get_geom(beta=None):
        if beta is None:
            rho_x = torch.sigmoid(logits)
        else:
            # Smooth tanh projection centered at 0.5
            s = torch.sigmoid(logits)
            rho_x = 0.5 * (torch.tanh(beta * (s - 0.5)) / np.tanh(0.5 * beta) + 1.0)
        # Optional tiny spatial smoothing filter (Fourier cutoff) so structure is clean & RCWA-converged
        rho_f = torch.fft.rfft(rho_x, dim=-1)
        kmax = min(10, rho_f.shape[-1])
        rho_f_clean = rho_f.clone()
        rho_f_clean[:, kmax:] = 0.0
        if beta is not None and beta > 12.0:
            # Apply projection AFTER smoothing for crisp binary!
            rho_s = torch.fft.irfft(rho_f_clean, n=Nx, dim=-1)
            rho_x = 0.5 * (torch.tanh(beta * (rho_s - 0.5)) / np.tanh(0.5 * beta) + 1.0)
        else:
            rho_x = torch.clamp(torch.fft.irfft(rho_f_clean, n=Nx, dim=-1), 0.0, 1.0)
        eps_ind = 1.0 + (eps_hi - 1.0) * rho_x
        wd = torch.softmax(d_logits, dim=0)
        if z_sym:
            if L % 2 == 1:
                eps_full = torch.cat([eps_ind[:-1], eps_ind[-1:], eps_ind[:-1].flip(0)], dim=0)
                w_full = torch.cat([wd[:-1], wd[-1:], wd[:-1].flip(0)], dim=0)
            else:
                eps_full = torch.cat([eps_ind, eps_ind.flip(0)], dim=0)
                w_full = torch.cat([wd, wd.flip(0)], dim=0)
        else:
            eps_full = eps_ind
            w_full = wd
        d_full = h * w_full / w_full.sum()
        p_val = p_min + (p_max - p_min) * torch.sigmoid(p_logit)
        return eps_full, d_full, p_val

    # Stage 1: match target complex transmission amplitude exp(i*(phi0 + tau_target*(w - w0)))
    # (allows |t| slightly below 1 later; stage 1 drives poles into the right positions!)
    opt = torch.optim.Adam(params, lr=lr)
    target_t = lambda: torch.exp(1j * (phi0 + tau_target * (ws_t - w0)))
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps1, eta_min=lr * 0.15)
    for it in range(steps1):
        opt.zero_grad()
        eps_full, d_full, p_val = get_geom(beta=None)
        t_pred, _ = fn(eps_full, d_full, p_val, M_opt, ws_t)
        diff = t_pred - target_t()
        e2 = diff.real**2 + diff.imag**2
        loss = e2.mean() + 0.4 * e2.max()
        loss.backward()
        opt.step()
        sched.step()

    # Stage 2: exact constraint loss (T >= 0.815, |tau - tau_av|/tau_av <= 0.095) + maximize DBP!
    opt2 = torch.optim.Adam(params, lr=lr * 0.4)
    sched2 = torch.optim.lr_scheduler.CosineAnnealingLR(opt2, T_max=steps2, eta_min=lr * 0.04)
    for it in range(steps2):
        opt2.zero_grad()
        beta = None
        if binarize:
            frac = it / max(1, steps2 - 1)
            beta = float(2.0 * (32.0 ** frac))
        eps_full, d_full, p_val = get_geom(beta=beta)
        t_pred, _ = fn(eps_full, d_full, p_val, M_opt, ws_t)
        T = t_pred.real**2 + t_pred.imag**2
        # Unwrap-free exact group delay from adjacent ratios!
        # tau_mid[k] = angle(t[k+1] / t[k]) / dw_step (length nw-1)
        ratio = t_pred[1:] * t_pred[:-1].conj()
        dtau_phi = torch.atan2(ratio.imag, ratio.real)  # in (-pi, pi]
        tau_mid = dtau_phi / dw_step
        tav = tau_mid.mean()
        t_viol = torch.relu(0.815 - T)
        r_arr = torch.abs(tau_mid - tav) / torch.clamp(tav, min=0.1)
        r_viol = torch.relu(r_arr - 0.094)
        # Keep tav close to or above tau_target (do not collapse to 0!)
        dbp_now = (tav - h) * dw_tot
        if fixed_phi0 is not None:
            t_mid = t_pred[n_f // 2]
            ph_err = 1.0 - torch.cos(torch.atan2(t_mid.imag, t_mid.real) - phi0)
            loss_ph = 4.0 * ph_err
            loss_d = 3.0 * ((dbp_now - target_dbp) / max(1.0, target_dbp))**2
        else:
            loss_ph = 0.0
            loss_d = -0.04 * dbp_now + 0.5 * torch.relu(target_dbp - dbp_now)**2 / max(1.0, target_dbp**2)
        loss = (loss_d + loss_ph +
                40.0 * (t_viol**2).mean() + 60.0 * (t_viol.max()**2) +
                25.0 * (r_viol**2).mean() + 40.0 * (r_viol.max()**2))
        loss.backward()
        opt2.step()
        sched2.step()

    with torch.no_grad():
        beta_f = 64.0 if binarize else None
        eps_full, d_full, p_val = get_geom(beta=beta_f)
        eps_np = eps_full.numpy()
        d_np = d_full.numpy()
        p_np = float(p_val.item())

    if binarize:
        # Hard threshold to exact binary {1, n_max^2}
        eps_np = np.where(eps_np >= 0.5 * (1.0 + eps_hi), eps_hi, 1.0)

    # Independent numpy verification on dense grid at higher M!
    layers = [{"d": float(d_np[l]), "eps_grid": eps_np[l].tolist()} for l in range(L)]
    M_v = M_opt + 5
    ws_v = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, 401)
    spec = sweep_spectrum(layers, p_np, M_v, ws_v, pol=pol)
    band = evaluate_band_metrics(spec, h, T_min=0.80, rho=0.10)
    full_tav = float((spec["phi"][-1] - spec["phi"][0]) / (ws_v[-1] - ws_v[0]))
    full_rip = float(np.max(np.abs(spec["tau"] - full_tav)) / full_tav)
    return {
        "h": h, "n_max": n_max, "pol": pol, "L": L, "z_sym": z_sym, "binarize": binarize,
        "bw_target": bw_frac, "target_dbp": target_dbp, "p": p_np,
        "full_dbp": float((full_tav - h) * (ws_v[-1] - ws_v[0])),
        "full_Tmin": float(np.min(spec["T"])),
        "full_rip": full_rip,
        "full_feas": bool(np.min(spec["T"]) >= 0.80 and full_rip <= 0.10),
        "best_subband": band,
        "layers": layers,
        "M_ver": M_v,
        "seed": seed,
    }


def main():
    t0 = time.time()
    print("=== Verifying PyTorch RCWA vs NumPy RCWA2D ===")
    verify_torch_vs_numpy()

    # Main discovery sweep: Si (n=3.5), h=0.8 lam0, TE!
    print("\n=== Inverse Design Discovery Sweep (n_max=3.5, h=0.8 lam0, TE) ===")
    tucker = 2.0 * np.pi * 0.8 * 2.5
    miller = (np.pi / np.sqrt(3.0)) * 0.8 * (3.5**2 - 1.0)
    print(f"  Refs at h=0.8, n=3.5: bare_slab=0.789, 2pi=6.283, Tucker={tucker:.3f}, Miller={miller:.3f}")

    results = []
    configs = [
        # (arch_label, h, n_max, pol, bw, L, z_sym, binarize, target_dbps, seeds)
        ("1L_cont",   0.8, 3.5, "TE", 0.25, 1, True,  False, [4.0, 8.0, 12.0, 16.0], [1, 2]),
        ("1L_bin",    0.8, 3.5, "TE", 0.25, 1, True,  True,  [4.0, 8.0, 12.0], [1, 2]),
        ("3L_sym_c",  0.8, 3.5, "TE", 0.25, 3, True,  False, [6.0, 10.0, 14.0, 18.0, 22.0], [1, 2]),
        ("3L_sym_b",  0.8, 3.5, "TE", 0.25, 3, True,  True,  [6.0, 10.0, 14.0, 18.0], [1, 2]),
        ("4L_asym_c", 0.8, 3.5, "TE", 0.25, 4, False, False, [8.0, 14.0, 20.0, 24.0], [1, 2]),
        ("4L_asym_c", 0.8, 3.5, "TE", 0.40, 4, False, False, [12.0, 18.0, 24.0, 30.0], [1, 2]),
        ("3L_sym_c",  0.8, 3.5, "TE", 0.40, 3, True,  False, [10.0, 16.0, 22.0, 28.0], [1, 2]),
        # Thin h=0.5 Si
        ("3L_sym_c",  0.5, 3.5, "TE", 0.30, 3, True,  False, [6.0, 10.0, 14.0, 18.0], [1, 2]),
        # Visible TiO2 n=2.4, h=0.8
        ("3L_sym_c",  0.8, 2.4, "TE", 0.30, 3, True,  False, [4.0, 8.0, 12.0], [1, 2]),
        ("4L_asym_c", 0.8, 2.4, "TE", 0.40, 4, False, False, [6.0, 10.0, 14.0], [1, 2]),
    ]
    for label, h, nm, pol, bw, L, zsym, binz, td_list, seeds in configs:
        tk = 2.0 * np.pi * h * (nm - 1.0)
        ml = (np.pi / np.sqrt(3.0)) * h * (nm**2 - 1.0)
        for td in td_list:
            best_r = None
            ts = time.time()
            for sd in seeds:
                r = optimize_target_dbp(h, nm, pol, bw, td, L=L, Nx=48, z_sym=zsym,
                                        M_opt=7, n_f=65, steps1=160, steps2=140,
                                        binarize=binz, seed=100 * sd + int(10 * td + 100 * bw))
                r["label"] = label
                if best_r is None or r["best_subband"]["dbp_ex"] > best_r["best_subband"]["dbp_ex"]:
                    best_r = r
            results.append(best_r)
            sb = best_r["best_subband"]
            print(f"  {label:9s} n={nm} h={h} bw={bw:.2f} td={td:4.1f} | "
                  f"FULL: DBP={best_r['full_dbp']:6.2f} Tmin={best_r['full_Tmin']:.3f} rip={best_r['full_rip']:.3f} ok={best_r['full_feas']} | "
                  f"SUB: DBP={sb['dbp_ex']:6.2f} dw={sb.get('dw',0)/(2*np.pi):.3f} | "
                  f"/Tuck={sb['dbp_ex']/tk:.2f} /Mill={sb['dbp_ex']/ml:.2f} [{time.time()-ts:.1f}s]", flush=True)

    with open("submission/PC-012845/invdesign_2d_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s. Saved submission/PC-012845/invdesign_2d_results.json")


if __name__ == "__main__":
    main()
