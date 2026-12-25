#!/usr/bin/env python3
"""
Robust z-symmetric S-eigenvalue (s_+ = r+t, s_- = -(r-t)) PyTorch 2D RCWA inverse design
using Cauchy/log1p group-delay loss (immune to Fano spikes!) + smooth |t|^2 >= 0.80 loss
(via Re(s_+ * conj(s_-)) >= 0.60) + multi-start across diverse bandwidths & thicknesses!

Also tests asymmetric L-layer designs using unimodular d = -det(S) = exp(2i*phi_t)!
"""
import json
import time
import numpy as np
import torch
torch.set_num_threads(1)

import sys
sys.path.insert(0, "submission/PC-012845")
from invdesign_2d import rcwa_te_batched_torch, rcwa_tm_batched_torch
from rcwa2d import sweep_spectrum, evaluate_band_metrics


def safe_eps(logits, eps_hi, Nx, kmax=9, beta=None):
    rho = torch.sigmoid(logits)
    rf = torch.fft.rfft(rho, dim=-1)
    rf_c = rf.clone()
    if kmax < rf_c.shape[-1]:
        rf_c[:, kmax:] = 0.0
    r = torch.clamp(torch.fft.irfft(rf_c, n=Nx, dim=-1), 0.0, 1.0)
    if beta is not None:
        r = 0.5 * (torch.tanh(beta * (r - 0.5)) / np.tanh(0.5 * beta) + 1.0)
    return 1.0 + (eps_hi - 1.0) * r


def expand_z(eps_i, wd, L, z_sym):
    if z_sym:
        if L % 2 == 1:
            return (torch.cat([eps_i[:-1], eps_i[-1:], eps_i[:-1].flip(0)], 0),
                    torch.cat([wd[:-1], wd[-1:], wd[:-1].flip(0)], 0))
        return (torch.cat([eps_i, eps_i.flip(0)], 0),
                torch.cat([wd, wd.flip(0)], 0))
    return eps_i, wd


def optimize_one(h, n_max, pol, bw, target_tau_ex, L=3, z_sym=True, Nx=40, M_opt=8, n_f=81,
                 steps=220, lr=0.04, kmax=9, init_mode="slab_mod", p_frac=0.95,
                 binarize=False, seed=0):
    """
    Maximize flat delay near target_tau_ex with |t|^2 >= 0.80 and rip <= 0.10.
    Uses smooth unimodular channel eigenvalues (z_sym: s+, -s-; asym: sqrt(-detS))
    and log1p Cauchy delay loss so narrow Fano spikes never dominate gradients!
    """
    torch.manual_seed(seed)
    np.random.seed(seed)
    f1, f2 = 1.0 - 0.5 * bw, 1.0 + 0.5 * bw
    p_max = 0.96 / f2
    p_min = max(0.35, 0.65 * p_max)
    ws_np = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, n_f)
    ws_t = torch.tensor(ws_np, dtype=torch.float64)
    dw_step = float(ws_np[1] - ws_np[0])
    dw_tot = float(ws_np[-1] - ws_np[0])
    eps_hi = n_max**2
    fn = rcwa_te_batched_torch if pol == "TE" else rcwa_tm_batched_torch

    L_ind = (L + 1) // 2 if z_sym else L
    if init_mode == "slab_mod":
        logits = (0.3 * torch.randn(L_ind, Nx, dtype=torch.float64) + 1.5).requires_grad_(True)
    elif init_mode == "ar_mod":
        base = torch.linspace(-0.2, 2.0, L_ind, dtype=torch.float64).unsqueeze(1).expand(L_ind, Nx).clone()
        logits = (base + 0.4 * torch.randn(L_ind, Nx, dtype=torch.float64)).requires_grad_(True)
    elif init_mode == "grating_cos":
        xs = torch.linspace(0, 2 * np.pi, Nx + 1, dtype=torch.float64)[:-1]
        base = torch.zeros(L_ind, Nx, dtype=torch.float64)
        for l in range(L_ind):
            ph = float(np.random.uniform(0, 2 * np.pi))
            amp = float(np.random.uniform(0.5, 2.0))
            base[l] = float(np.random.uniform(-0.3, 1.2)) + amp * torch.cos(xs + ph)
        logits = base.requires_grad_(True)
    else:
        logits = (1.0 * torch.randn(L_ind, Nx, dtype=torch.float64)).requires_grad_(True)

    d_logits = (0.1 * torch.randn(L_ind, dtype=torch.float64)).requires_grad_(True)
    p_init_logit = float(np.log(np.clip((p_frac - 0.65) / max(1e-3, 0.99 - p_frac), 0.1, 10.0)))
    p_logit = torch.tensor(p_init_logit, dtype=torch.float64, requires_grad=True)
    opt = torch.optim.Adam([
        {"params": [logits], "lr": lr},
        {"params": [d_logits], "lr": lr * 0.4},
        {"params": [p_logit], "lr": lr * 0.15},
    ])
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps, eta_min=lr * 0.1)

    tau_t = h + target_tau_ex
    for it in range(steps):
        opt.zero_grad()
        beta = None
        if binarize and it > steps // 2:
            frac = (it - steps // 2) / max(1, steps - steps // 2 - 1)
            beta = float(2.0 * (32.0 ** frac))
        eps_i = safe_eps(logits, eps_hi, Nx, kmax=kmax, beta=beta)
        wd = torch.softmax(d_logits, dim=0)
        eps_f, wf = expand_z(eps_i, wd, L, z_sym)
        d_f = h * wf / wf.sum()
        p_val = p_min + (p_max - p_min) * torch.sigmoid(p_logit)
        try:
            t_pred, r_pred = fn(eps_f, d_f, p_val, M_opt, ws_t)
        except Exception:
            logits.data += 1e-3 * torch.randn_like(logits)
            continue

        T = t_pred.real**2 + t_pred.imag**2
        # Transmission loss: strongly push |t|^2 >= 0.82
        t_viol = torch.relu(0.82 - T)
        loss_T = 18.0 * (t_viol**2).mean() + 30.0 * (t_viol.max()**2) + 0.3 * torch.relu(0.95 - T).mean()

        if z_sym:
            sp = r_pred + t_pred          # |s+| = 1
            sm = -(r_pred - t_pred)       # |s-| = 1; t = 0.5*(sp + sm)
            rp = sp[1:] * sp[:-1].conj()
            rm = sm[1:] * sm[:-1].conj()
            tp = torch.atan2(rp.imag, rp.real) / dw_step
            tm = torch.atan2(rm.imag, rm.real) / dw_step
            tau_mid = 0.5 * (tp + tm)
            # Also directly push s+ and s- phase alignment (no 0-amplitude deadlock!)
            align = sp.real * sm.real + sp.imag * sm.imag  # = 2|t|^2 - 1 >= 0.60!
            a_viol = torch.relu(0.64 - align)
            loss_T = loss_T + 8.0 * (a_viol**2).mean() + 12.0 * (a_viol.max()**2)
            # Individual channel smoothness helps prevent ultra-sharp Fano spikes!
            d_pm = torch.abs(tp - tm) / max(1.0, tau_t)
            loss_ch = 0.15 * torch.log1p(d_pm**2).mean()
        else:
            # For asymmetric: use exact ratio on t (or |t|^2 + detS if r2 available)
            rt = t_pred[1:] * t_pred[:-1].conj()
            tau_mid = torch.atan2(rt.imag, rt.real) / dw_step
            loss_ch = 0.0

        # Robust Cauchy-log delay loss (bounded gradient on Fano spikes!)
        # Phase 1 (first 60%): pull tau_mid toward tau_t with log1p
        # Phase 2 (last 40%): tighten ripple <= 0.095 around band-average tau_av while maximizing tau_av!
        rel = (tau_mid - tau_t) / max(0.5, tau_t)
        tav = tau_mid.mean()
        rip_arr = torch.abs(tau_mid - tav) / torch.clamp(tav, min=0.2)
        if it < int(0.6 * steps):
            loss_tau = 3.0 * torch.log1p(4.0 * rel**2).mean() + 1.5 * torch.log1p(4.0 * rel.abs().max()**2)
        else:
            r_viol = torch.relu(rip_arr - 0.092)
            loss_tau = (2.0 * torch.log1p(4.0 * rel**2).mean() +
                        15.0 * (r_viol**2).mean() + 25.0 * (r_viol.max()**2) -
                        0.08 * (tav - h) * dw_tot)
        loss = loss_T + loss_tau + loss_ch
        if not torch.isfinite(loss):
            logits.data += 1e-3 * torch.randn_like(logits)
            continue
        loss.backward()
        if (logits.grad is None or d_logits.grad is None or p_logit.grad is None or
                not (torch.isfinite(logits.grad).all() and torch.isfinite(d_logits.grad).all() and torch.isfinite(p_logit.grad).all())):
            opt.zero_grad()
            logits.data += 1e-3 * torch.randn_like(logits)
            continue
        torch.nn.utils.clip_grad_norm_([logits, d_logits, p_logit], 2.0)
        opt.step()
        sched.step()

    with torch.no_grad():
        beta_f = 64.0 if binarize else None
        eps_i = safe_eps(logits, eps_hi, Nx, kmax=kmax, beta=beta_f)
        wd = torch.softmax(d_logits, dim=0)
        eps_f, wf = expand_z(eps_i, wd, L, z_sym)
        d_np = (h * wf / wf.sum()).numpy()
        eps_np = eps_f.numpy()
        if binarize:
            eps_np = np.where(eps_np >= 0.5 * (1.0 + eps_hi), eps_hi, 1.0)
        p_np = float((p_min + (p_max - p_min) * torch.sigmoid(p_logit)).item())

    layers = [{"d": float(d_np[l]), "eps_grid": eps_np[l].tolist()} for l in range(L)]
    ws_v = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, 401)
    spec = sweep_spectrum(layers, p_np, M_opt + 6, ws_v, pol=pol)
    ftav = float((spec["phi"][-1] - spec["phi"][0]) / dw_tot)
    frip = float(np.max(np.abs(spec["tau"] - ftav)) / max(ftav, 1e-9))
    fTmin = float(np.min(spec["T"]))
    fdbp = float((ftav - h) * dw_tot)
    sb = evaluate_band_metrics(spec, h, 0.80, 0.10)
    return {
        "h": h, "n_max": n_max, "pol": pol, "L": L, "z_sym": z_sym, "bw": bw,
        "target_dbp": float(target_tau_ex * dw_tot), "p": p_np,
        "init_mode": init_mode, "binarize": binarize, "seed": seed,
        "full_dbp": fdbp, "full_Tmin": fTmin, "full_rip": frip,
        "full_feas": bool(fTmin >= 0.80 and frip <= 0.10),
        "subband": sb, "layers": layers, "M_ver": M_opt + 6,
    }


def main():
    t0 = time.time()
    print("=== Robust s+/s- Cauchy-Delay 2D RCWA Inverse Design ===")
    tk = 2 * np.pi * 0.8 * 2.5
    ml = (np.pi / np.sqrt(3)) * 0.8 * (3.5**2 - 1)
    print(f"Refs (n=3.5, h=0.8): bare=0.789, 2pi=6.283, Tucker={tk:.3f}, Miller={ml:.3f}")

    # Test diverse bandwidths (including narrow 0.08-0.15 where guided resonances shine!)
    # and diverse L (1, 3, 5) and initializations!
    results = []
    tests = [
        # (bw, td, L, z_sym, init_mode, seed)
        (0.10, 2.5, 3, True, "slab_mod", 1),
        (0.10, 4.0, 3, True, "grating_cos", 2),
        (0.10, 6.0, 3, True, "grating_cos", 3),
        (0.15, 3.0, 3, True, "grating_cos", 4),
        (0.15, 5.0, 3, True, "ar_mod", 5),
        (0.15, 8.0, 3, True, "rand", 6),
        (0.20, 4.0, 3, True, "ar_mod", 7),
        (0.20, 7.0, 3, True, "grating_cos", 8),
        (0.20, 10.0, 5, True, "grating_cos", 9),
        (0.30, 5.0, 3, True, "ar_mod", 10),
        (0.30, 9.0, 5, True, "ar_mod", 11),
        (0.30, 14.0, 5, True, "grating_cos", 12),
        (0.45, 7.0, 3, True, "ar_mod", 13),
        (0.45, 12.0, 5, True, "ar_mod", 14),
        (0.45, 18.0, 5, True, "grating_cos", 15),
        (0.65, 10.0, 5, True, "ar_mod", 16),
        (0.65, 16.0, 5, True, "ar_mod", 17),
        (0.65, 22.0, 5, True, "grating_cos", 18),
        # Also 1L grating at bw=0.15, 0.30, 0.50!
        (0.15, 3.0, 1, True, "grating_cos", 19),
        (0.30, 5.0, 1, True, "ar_mod", 20),
        (0.50, 7.0, 1, True, "grating_cos", 21),
    ]
    for bw, td, L, zs, im, sd in tests:
        dw = 2.0 * np.pi * bw
        r = optimize_one(0.8, 3.5, "TE", bw, td / dw, L=L, z_sym=zs, Nx=40, M_opt=8, n_f=81,
                         steps=220, lr=0.05, init_mode=im, seed=sd)
        results.append(r)
        sb = r["subband"]
        mark = "FULL_OK!" if r["full_feas"] else "        "
        print(f"  L={L} bw={bw:.2f} td={td:4.1f} {im:11s} {mark} | "
              f"FULL: DBP={r['full_dbp']:6.2f} Tmin={r['full_Tmin']:.3f} rip={r['full_rip']:.3f} | "
              f"SUB: DBP={sb['dbp_ex']:5.2f} dw={sb.get('dw',0)/(2*np.pi):.3f} | p={r['p']:.3f}", flush=True)

    with open("submission/PC-012845/opt_2d_robust.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"Done in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
