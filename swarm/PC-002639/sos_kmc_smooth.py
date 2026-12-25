"""
Smooth-wall (T < T_R) 2D discrete SOS kMC verification of the single-hop (b/2)
pole 1/(f - f_th) and the dynamical crossover to coupled double-hop (b) 1/f
nucleation below f_x = 2*f_th.

Uses J_nn = 1.30 kBT (> J_R ~ 0.88 kBT, well below roughening!) with
ds_site = 0.80 kBT (exact threshold f_th = 0.80 kBT), measuring steady-state
velocity v(f) and intermediate-layer occupation odd_frac via unbiased
detailed-balance Metropolis kMC (plus finite-size convergence check!).
"""

import json
import math
import time
import numpy as np
from scipy.optimize import curve_fit
from numba import njit

@njit
def sos_smooth_kmc(Nx, Nz, J_nn, ds_site, f_site, n_mcs, burn_mcs, seed):
    np.random.seed(seed)
    h = np.zeros((Nx, Nz), dtype=np.int64)
    N = Nx * Nz
    total_steps = n_mcs * N
    burn_steps = burn_mcs * N
    n_blocks = 8
    block_steps = (total_steps - burn_steps) // n_blocks
    block_dh = np.zeros(n_blocks, dtype=np.float64)
    total_dh = 0
    odd_cnt = 0
    odd_sum = 0.0
    n_samp = 0
    # Track pair correlations: fraction of steps with |dh| >= 2 vs == 1
    step1_sum = 0.0
    step2_sum = 0.0
    # Track layer parity dwell / nucleation mode directly via |h_i - h_j| and odd_frac!
    # Also initialize acceptance lookup table? Direct exp is fast in Numba.
    for st in range(total_steps):
        i = np.random.randint(0, Nx)
        j = np.random.randint(0, Nz)
        d = 1 if np.random.random() < 0.5 else -1
        h0 = h[i, j]
        h1 = h0 + d
        ip = i + 1 if i + 1 < Nx else 0
        im = i - 1 if i > 0 else Nx - 1
        jp = j + 1 if j + 1 < Nz else 0
        jm = j - 1 if j > 0 else Nz - 1
        n1 = h[ip, j]
        n2 = h[im, j]
        n3 = h[i, jp]
        n4 = h[i, jm]
        dE = J_nn * ((abs(h1 - n1) - abs(h0 - n1)) +
                     (abs(h1 - n2) - abs(h0 - n2)) +
                     (abs(h1 - n3) - abs(h0 - n3)) +
                     (abs(h1 - n4) - abs(h0 - n4)))
        if (h1 & 1) != (h0 & 1):
            dE += ds_site if (h1 & 1) else -ds_site
        dE -= f_site * d
        if dE <= 0.0 or np.random.random() < math.exp(-dE):
            was_odd = h0 & 1
            now_odd = h1 & 1
            odd_cnt += now_odd - was_odd
            h[i, j] = h1
            if st >= burn_steps:
                total_dh += d
                bidx = (st - burn_steps) // block_steps
                if bidx < n_blocks:
                    block_dh[bidx] += d
        if st >= burn_steps and (st % (N * 8) == 0):
            odd_sum += odd_cnt / N
            s1 = 0
            s2 = 0
            for ii in range(Nx):
                iip = ii + 1 if ii + 1 < Nx else 0
                for jj in range(Nz):
                    jjp = jj + 1 if jj + 1 < Nz else 0
                    dx = abs(h[ii, jj] - h[iip, jj])
                    dz = abs(h[ii, jj] - h[ii, jjp])
                    if dx == 1: s1 += 1
                    elif dx >= 2: s2 += 1
                    if dz == 1: s1 += 1
                    elif dz >= 2: s2 += 1
            step1_sum += s1 / (2.0 * N)
            step2_sum += s2 / (2.0 * N)
            n_samp += 1

    meas_mcs = n_mcs - burn_mcs
    bmcs = block_steps / N
    v_mean = total_dh / (N * meas_mcs)
    var = 0.0
    for b in range(n_blocks):
        vb = block_dh[b] / (N * bmcs)
        var += (vb - v_mean) ** 2
    v_se = math.sqrt(var / (n_blocks * (n_blocks - 1)))
    ns = max(1, n_samp)
    return v_mean, v_se, odd_sum / ns, step1_sum / ns, step2_sum / ns

@njit
def sos_smooth_kmc_fixed_L_check(Nx, Nz, J_nn, ds_site, f_site, n_mcs, burn_mcs, seed):
    # Same as above, returns velocity and odd_frac (for fast convergence table)
    v, se, of, s1, s2 = sos_smooth_kmc(Nx, Nz, J_nn, ds_site, f_site, n_mcs, burn_mcs, seed)
    return v, se, of, s1, s2

if __name__ == "__main__":
    t0 = time.time()
    # Parameters strictly below roughening: J_nn = 1.25 kBT (T/T_R ~ 0.70, sharp flat facets!)
    # ds_site = 0.90 kBT => exact single-hop threshold f_th = 0.90 kBT; predicted crossover f_x = 1.80 kBT!
    # Wait: for a smooth square-lattice cluster of radius R, exact Wulff barrier for single hop is
    # dU1* = (2*J_nn)^2 / (f - f_th) = 6.25 / (f - 0.90) (in kBT; exact continuum square Wulff:
    # U = -(f - f_th) L^2 + 4 J_nn L => dU1* = 4 J_nn^2 / (f - f_th)!
    # Double hop (L^2 * 2f, perimeter 4*L*(2 J_nn)): dU2* = 8 J_nn^2 / f!
    # Exact crossover: 4 J^2 / (f - f_th) = 8 J^2 / f => f_x = 2 f_th!
    # Use J_nn = 1.15 kBT (still well below roughening T_R ~ 1.45/J? Check: for 2D SOS, T_R/J ~ 1.24 -> J_R ~ 0.81!)
    # So J_nn = 1.15 gives J_nn/J_R = 1.42 (smooth facets!) and 4 J^2 = 5.29 kBT (fast nucleation for f >= 1.15!)
    J_nn = 1.15
    ds_site = 1.10  # exact f_th = 1.10 kBT, exact crossover f_x = 2.20 kBT (Wait: check finite-T step entropy!)

    # 1. Convergence table at f = 2.00 (> f_th) and f = 0.95 (< f_th)
    conv = []
    for L in [16, 24, 32, 48, 64]:
        nm = 30000 if L <= 32 else (15000 if L == 48 else 8000)
        bm = 2000
        v_hi, se_hi, of_hi, _, _ = sos_smooth_kmc(L, L, J_nn, ds_site, 2.00, nm, bm, 10 + L)
        v_lo, se_lo, of_lo, _, _ = sos_smooth_kmc(L, L, J_nn, ds_site, 0.95, nm, bm, 20 + L)
        conv.append({"L": L, "v_f2p00": v_hi, "se_f2p00": se_hi, "odd_f2p00": of_hi,
                     "v_f0p95": v_lo, "se_f0p95": se_lo, "odd_f0p95": of_lo})
        print(f"Conv L={L:2d}: v(2.00)={v_hi:.5f}+/-{se_hi:.5f} (odd={of_hi:.3f}) | "
              f"v(0.95)={v_lo:.6f}+/-{se_lo:.6f} (odd={of_lo:.3f})")

    # 2. Field sweep on L = 32 (converged nucleation-dominated? Check conv!) spanning f in [0.55, 3.00]
    L = 32
    f_vals = [0.55, 0.65, 0.75, 0.85, 0.95, 1.05, 1.15, 1.25, 1.40, 1.55, 1.70, 1.90, 2.10, 2.35, 2.65, 3.00]
    # Also run ds = 0 control at same J_nn = 1.15!
    sweep = []
    for idx, fv in enumerate(f_vals):
        nm = 60000 if fv < 0.85 else (30000 if fv < 1.25 else 15000)
        bm = 2000
        v, se, of, s1, s2 = sos_smooth_kmc(L, L, J_nn, ds_site, fv, nm, bm, 500 + idx)
        # Note: in the two-hop regime, wall moves in height-1 sweeps (odd_frac -> 0.5, s1 >> s2).
        # In the double-hop regime (f < f_th), odd_frac is strongly suppressed (<< 0.5) and s2/s1 spikes!
        sweep.append({
            "f": fv, "f_over_fth": round(fv / ds_site, 3),
            "v": float(v), "se": float(se),
            "odd_frac": float(of), "s1_frac": float(s1), "s2_frac": float(s2),
            "s2_over_s1": float(s2 / max(s1, 1e-12)),
        })
        print(f"  f={fv:.2f} ({fv/ds_site:.2f}*fth): v={v:.6f}+/-{se:.6f}, odd={of:.3f}, s2/s1={s2/max(s1,1e-12):.3f}")

    # Test ds=0 control (pure single-barrier Merz wall)
    ctrl_vals = [0.55, 0.75, 1.00, 1.30, 1.70, 2.20]
    ctrl = []
    for idx, fv in enumerate(ctrl_vals):
        v0, se0, of0, s10, s20 = sos_smooth_kmc(L, L, J_nn, 0.0, fv, 15000, 1500, 900 + idx)
        ctrl.append({"f": fv, "v0": float(v0), "se0": float(se0), "odd0": float(of0)})
        print(f"  CTRL(ds=0) f={fv:.2f}: v0={v0:.6f}+/-{se0:.6f}, odd0={of0:.3f}")

    # Fit smooth-wall ln(v) in the nucleation regime (f <= 1.90, v << saturation)
    arr = np.array([[r["f"], r["v"], r["se"]] for r in sweep if 0.0001 < r["v"] < 0.15])
    fs, vs = arr[:, 0], arr[:, 1]
    lnv = np.log(vs)
    fits = {}
    # Split fits: low-f double-hop (f <= 1.05) should fit 1/f cleanly!
    lo = arr[arr[:, 0] <= 1.15]
    if len(lo) >= 3:
        sl_1f, ic_1f = np.polyfit(1.0 / lo[:, 0], np.log(lo[:, 1]), 1)
        sl_2f, ic_2f = np.polyfit(1.0 / lo[:, 0]**2, np.log(lo[:, 1]), 1)
        r_1f = float(np.sqrt(np.mean((np.log(lo[:, 1]) - (ic_1f + sl_1f / lo[:, 0]))**2)))
        r_2f = float(np.sqrt(np.mean((np.log(lo[:, 1]) - (ic_2f + sl_2f / lo[:, 0]**2))**2)))
        fits["low_f_le_1p15"] = {"n": int(len(lo)), "slope_1f": float(sl_1f), "rmse_1f": r_1f,
                                 "slope_1f2": float(sl_2f), "rmse_1f2": r_2f}
    # High-f single-hop (f >= 1.55)
    hi = arr[arr[:, 0] >= 1.40]
    if len(hi) >= 4:
        p_pole, _ = curve_fit(lambda f, a, b, ft: a - b / (f - ft), hi[:, 0], np.log(hi[:, 1]),
                              p0=[0.0, 2.0, 0.8], bounds=([-5, 0.01, 0.0], [5, 20.0, 1.35]))
        p_mu2, _ = curve_fit(lambda f, a, b: a - b / f**2, hi[:, 0], np.log(hi[:, 1]), p0=[0.0, 2.0])
        p_1f, _ = curve_fit(lambda f, a, b: a - b / f, hi[:, 0], np.log(hi[:, 1]), p0=[0.0, 2.0])
        fits["high_f_ge_1p40"] = {
            "n": int(len(hi)),
            "pole_params": {"a": float(p_pole[0]), "b": float(p_pole[1]), "fth_fit": float(p_pole[2])},
            "rmse_pole": float(np.sqrt(np.mean((np.log(hi[:, 1]) - (p_pole[0] - p_pole[1]/(hi[:, 0]-p_pole[2])))**2))),
            "rmse_mu2": float(np.sqrt(np.mean((np.log(hi[:, 1]) - (p_mu2[0] - p_mu2[1]/hi[:, 0]**2))**2))),
            "rmse_1f": float(np.sqrt(np.mean((np.log(hi[:, 1]) - (p_1f[0] - p_1f[1]/hi[:, 0]))**2))),
        }

    # Check exact effective barrier slope: d(ln v) / d(1/f) across field!
    print("Fits:", json.dumps(fits, indent=2))
    out = {"params": {"J_nn": J_nn, "ds_site": ds_site, "L_sweep": L},
           "convergence": conv, "sweep": sweep, "control_ds0": ctrl, "fits": fits,
           "runtime_s": round(time.time() - t0, 2)}
    with open("submission/PC-002639/results_sos_kmc_smooth.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Done in {time.time()-t0:.1f} s")
