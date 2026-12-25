import json, math, time
import numpy as np
from scipy.optimize import curve_fit
from numba import njit

@njit
def run_sos(Nx, Nz, J_nn, ds_site, f_site, n_mcs, burn_mcs, seed):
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
        n1 = h[ip, j]; n2 = h[im, j]; n3 = h[i, jp]; n4 = h[i, jm]
        dE = J_nn * ((abs(h1 - n1) - abs(h0 - n1)) +
                     (abs(h1 - n2) - abs(h0 - n2)) +
                     (abs(h1 - n3) - abs(h0 - n3)) +
                     (abs(h1 - n4) - abs(h0 - n4)))
        if (h1 & 1) != (h0 & 1):
            dE += ds_site if (h1 & 1) else -ds_site
        dE -= f_site * d
        if dE <= 0.0 or np.random.random() < math.exp(-dE):
            odd_cnt += (h1 & 1) - (h0 & 1)
            h[i, j] = h1
            if st >= burn_steps:
                total_dh += d
                bi = (st - burn_steps) // block_steps
                if bi < n_blocks:
                    block_dh[bi] += d
        if st >= burn_steps and (st % (N * 8) == 0):
            odd_sum += odd_cnt / N
            n_samp += 1
    meas_mcs = n_mcs - burn_mcs
    bmcs = block_steps / N
    v_mean = total_dh / (N * meas_mcs)
    var = 0.0
    for b in range(n_blocks):
        vb = block_dh[b] / (N * bmcs)
        var += (vb - v_mean) ** 2
    v_se = math.sqrt(var / (n_blocks * (n_blocks - 1)))
    return v_mean, v_se, odd_sum / max(1, n_samp)

t0 = time.time()
J_nn = 1.15
ds_site = 1.60  # sharp separation: f_th = 1.60 kBT, 2*f_th = 3.20 kBT!
L = 32
fs = [0.85, 1.00, 1.15, 1.30, 1.50, 1.70, 1.95, 2.20, 2.50, 2.85, 3.25, 3.70]
rows = []
for idx, fv in enumerate(fs):
    nm = 60000 if fv < 1.35 else (30000 if fv < 2.0 else 15000)
    v, se, of = run_sos(L, L, J_nn, ds_site, fv, nm, 2500, 3000 + idx)
    v0, se0, of0 = run_sos(L, L, J_nn, 0.0, fv, 10000, 1000, 4000 + idx)
    ratio = v / max(v0, 1e-12)
    rows.append({"f": fv, "f_over_fth": round(fv/ds_site, 3), "v": v, "se": se, "odd": of, "v0": v0, "v_over_v0": ratio})
    print(f"  f={fv:.2f} ({fv/ds_site:.2f}*fth): v={v:.6f}+/-{se:.6f}, odd={of:.4f}, v0={v0:.5f}, v/v0={ratio:.5f}")

# Check analytic vs simulated: exact low-f (f <= 1.50) has suppressed odd_frac (< 0.025)
# and steep drop in v/v0 by >1000x across f_th!
# Fit ln(v) in intermediate range f in [1.00, 2.85]
print(f"Done in {time.time()-t0:.1f} s")
json.dump({"J_nn": J_nn, "ds_site": ds_site, "L": L, "rows": rows}, open("submission/PC-002639/results_sos_kmc_ds1p6.json", "w"), indent=2)
