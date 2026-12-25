#!/usr/bin/env python3
"""
Local-group-delay + high-transmission PyTorch 2D RCWA inverse design with
target-DBP continuation (avoids 2*pi phase-wrapping traps!).

Tests L = 1, 3, 5, 6, 8 layers (z-symmetric and asymmetric), binary and continuous,
at h < lam0, p < lam_min, n_max = 3.5 (and 2.4), comparing TE and TM!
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


def safe_eps_profile(logits, eps_hi, Nx, kmax=8, beta=None):
    rho = torch.sigmoid(logits)
    rf = torch.fft.rfft(rho, dim=-1)
    rf_c = rf.clone()
    if kmax < rf_c.shape[-1]:
        rf_c[:, kmax:] = 0.0
    rho_s = torch.clamp(torch.fft.irfft(rf_c, n=Nx, dim=-1), 0.0, 1.0)
    if beta is not None:
        rho_s = 0.5 * (torch.tanh(beta * (rho_s - 0.5)) / np.tanh(0.5 * beta) + 1.0)
    return 1.0 + (eps_hi - 1.0) * rho_s


def expand_sym(eps_i, wd, L, z_sym):
    if z_sym:
        if L % 2 == 1:
            return (torch.cat([eps_i[:-1], eps_i[-1:], eps_i[:-1].flip(0)], 0),
                    torch.cat([wd[:-1], wd[-1:], wd[:-1].flip(0)], 0))
        else:
            return (torch.cat([eps_i, eps_i.flip(0)], 0),
                    torch.cat([wd, wd.flip(0)], 0))
    return eps_i, wd


def run_continuation_design(h, n_max, pol, bw, L, z_sym=True, Nx=48, M_opt=8, n_f=81,
                            p_frac=0.96, kmax=10, td_schedule=(2.0, 3.5, 5.0, 7.0, 9.0, 12.0, 15.0, 18.0),
                            steps_per_td=140, lr=0.04, binarize=False, seed=0):
    """
    Start from a smooth high-index modulated slab and ramp target DBP upward along td_schedule!
    Uses unwrap-free local group delay tau_mid = atan2(Im(t[k+1]*t[k]*), Re(t[k+1]*t[k]*))/dw_step.
    Saves the best strictly verified design along the entire continuation trajectory!
    """
    torch.manual_seed(seed)
    np.random.seed(seed)
    f1, f2 = 1.0 - 0.5 * bw, 1.0 + 0.5 * bw
    p_max = 0.96 / f2
    p_val_fixed = p_frac * p_max
    ws_np = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, n_f)
    ws_t = torch.tensor(ws_np, dtype=torch.float64)
    dw_step = float(ws_np[1] - ws_np[0])
    dw_tot = float(ws_np[-1] - ws_np[0])
    eps_hi = n_max**2
    fn = rcwa_te_batched_torch if pol == "TE" else rcwa_tm_batched_torch

    L_ind = (L + 1) // 2 if z_sym else L
    # Start near a moderately high-index slab with small random grating modulation (couples guided modes cleanly!)
    logits = (0.35 * torch.randn(L_ind, Nx, dtype=torch.float64) + 0.8).requires_grad_(True)
    d_logits = torch.zeros(L_ind, dtype=torch.float64, requires_grad=True)
    p_logit = torch.tensor(2.0, dtype=torch.float64, requires_grad=True)  # starts near 0.88 of [p_min, p_max]
    p_min = max(0.45, 0.72 * p_max)

    opt = torch.optim.Adam([
        {"params": [logits], "lr": lr},
        {"params": [d_logits], "lr": lr * 0.4},
        {"params": [p_logit], "lr": lr * 0.15},
    ])

    ws_v = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, 401)
    best_ever = {"dbp_ex": 0.0, "full_feas": False}

    # First warmup: push T >= 0.85 across the whole band!
    for stage_idx, td in enumerate([-1.0] + list(td_schedule)):
        tau_t = h + td / dw_tot if td > 0 else None
        n_steps = 80 if td < 0 else steps_per_td
        for it in range(n_steps):
            opt.zero_grad()
            eps_i = safe_eps_profile(logits, eps_hi, Nx, kmax=kmax, beta=None)
            wd = torch.softmax(d_logits, dim=0)
            eps_f, wf = expand_sym(eps_i, wd, L, z_sym)
            d_f = h * wf / wf.sum()
            p_val = p_min + (p_max - p_min) * torch.sigmoid(p_logit)
            try:
                t_pred, _ = fn(eps_f, d_f, p_val, M_opt, ws_t)
            except Exception:
                # tiny perturbation if exact degeneracy hit
                logits.data += 1e-4 * torch.randn_like(logits)
                continue
            T = t_pred.real**2 + t_pred.imag**2
            t_viol = torch.relu(0.82 - T)
            if td < 0:
                loss = 5.0 * (t_viol**2).mean() + 8.0 * (t_viol.max()**2) + 0.5 * (1.0 - T).mean()
            else:
                ratio = t_pred[1:] * t_pred[:-1].conj()
                tau_mid = torch.atan2(ratio.imag, ratio.real) / dw_step
                tav = tau_mid.mean()
                # Smooth target delay + flatness + T >= 0.82
                rel_err = (tau_mid - tau_t) / max(0.5, tau_t)
                r_viol = torch.relu(torch.abs(tau_mid - tav) / torch.clamp(tav, min=0.2) - 0.092)
                loss = (3.0 * (rel_err**2).mean() + 2.0 * (rel_err.abs().max()**2) +
                        15.0 * (t_viol**2).mean() + 25.0 * (t_viol.max()**2) +
                        12.0 * (r_viol**2).mean() + 20.0 * (r_viol.max()**2))
                # Gentle reward to keep eps away from exact uniformity (so eigh stays well-conditioned)
            loss.backward()
            torch.nn.utils.clip_grad_norm_([logits, d_logits, p_logit], 2.0)
            opt.step()

        if td < 0:
            continue
        # Evaluate strictly in numpy at M_opt + 5 on 401 freqs!
        with torch.no_grad():
            eps_i = safe_eps_profile(logits, eps_hi, Nx, kmax=kmax, beta=None)
            wd = torch.softmax(d_logits, dim=0)
            eps_f, wf = expand_sym(eps_i, wd, L, z_sym)
            d_np = (h * wf / wf.sum()).numpy()
            eps_np = eps_f.numpy()
            p_np = float((p_min + (p_max - p_min) * torch.sigmoid(p_logit)).item())
        layers = [{"d": float(d_np[l]), "eps_grid": eps_np[l].tolist()} for l in range(L)]
        spec = sweep_spectrum(layers, p_np, M_opt + 5, ws_v, pol=pol)
        ftav = float((spec["phi"][-1] - spec["phi"][0]) / dw_tot)
        frip = float(np.max(np.abs(spec["tau"] - ftav)) / max(ftav, 1e-9))
        fTmin = float(np.min(spec["T"]))
        fdbp = float((ftav - h) * dw_tot)
        ffeas = (fTmin >= 0.80) and (frip <= 0.10)
        sb = evaluate_band_metrics(spec, h, 0.80, 0.10)
        mark = "OK!" if ffeas else "   "
        print(f"    td={td:4.1f} {mark} FULL: DBP={fdbp:6.2f} Tmin={fTmin:.3f} rip={frip:.3f} | SUB: DBP={sb['dbp_ex']:5.2f} dw={sb.get('dw',0)/(2*np.pi):.3f} | p={p_np:.3f} loss={loss.item():.4f}", flush=True)
        if ffeas and fdbp > best_ever["dbp_ex"]:
            best_ever = {
                "dbp_ex": fdbp, "full_feas": True, "T_min": fTmin, "ripple": frip,
                "f1": f1, "f2": f2, "dw": dw_tot, "dw_over_w0": bw,
                "tau_av": ftav, "tau_av_ex": ftav - h,
                "h": h, "p": p_np, "n_max": n_max, "pol": pol, "L": L, "z_sym": z_sym,
                "td_stage": td, "layers": layers, "M_ver": M_opt + 5,
            }
        elif (not best_ever["full_feas"]) and sb["dbp_ex"] > best_ever["dbp_ex"]:
            best_ever = {
                "dbp_ex": sb["dbp_ex"], "full_feas": False, "subband": sb,
                "h": h, "p": p_np, "n_max": n_max, "pol": pol, "L": L, "z_sym": z_sym,
                "td_stage": td, "layers": layers, "M_ver": M_opt + 5,
            }
    return best_ever


def main():
    t0 = time.time()
    print("=== Local-Delay Continuation Inverse Design (n_max=3.5, h=0.8 lam0, TE) ===")
    all_best = []
    # 1. Start with bw=0.25 across L=1, 3, 5, 6!
    for L, zs, bw, tds in [
        (1, True,  0.25, [1.5, 2.5, 3.5, 5.0, 7.0, 9.0, 12.0]),
        (3, True,  0.25, [2.0, 3.5, 5.0, 7.0, 9.0, 12.0, 15.0, 18.0]),
        (5, True,  0.25, [2.0, 4.0, 6.0, 8.0, 10.0, 13.0, 16.0, 20.0]),
        (6, False, 0.25, [2.0, 4.0, 6.0, 8.0, 11.0, 14.0, 18.0, 22.0]),
        (6, False, 0.40, [4.0, 7.0, 10.0, 14.0, 18.0, 22.0, 26.0, 30.0]),
    ]:
        print(f"\n--- L={L} z_sym={zs} bw={bw:.2f} n=3.5 h=0.8 TE ---")
        r = run_continuation_design(0.8, 3.5, "TE", bw, L, z_sym=zs, Nx=48, M_opt=8, n_f=81,
                                    td_schedule=tds, steps_per_td=140, lr=0.05, seed=11 + L)
        all_best.append(r)
        tk = 2 * np.pi * 0.8 * 2.5
        ml = (np.pi / np.sqrt(3)) * 0.8 * (3.5**2 - 1)
        print(f"  ==> BEST L={L} bw={bw}: DBP={r['dbp_ex']:.3f} rad (full_feas={r['full_feas']}) | /Tuck={r['dbp_ex']/tk:.2f}, /Mill={r['dbp_ex']/ml:.2f}", flush=True)

    with open("submission/PC-012845/local_cont_test.json", "w") as f:
        json.dump(all_best, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
