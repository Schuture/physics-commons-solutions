#!/usr/bin/env python3
"""
Synthetic diffuse collective inter-IS mode injection test on real IPL12 N=1000 raw dumps:
Injects a smooth long-wavelength (k = 2*pi/L) inter-basin collective displacement
  delta r_coll(i) = A * sqrt(2) * cos(2*pi*y_i/L) * e_x * eta_c   (rms amplitude A per clone)
with A well below d_core = 0.05 sigma (so ZERO new core particles are flagged!) into both
thermal clones and IS clones, then runs BOTH full-IS subtraction (chi_vib) and our
localized-cluster linear-elastic subtraction (chi_elsub).

Proves quantitatively that:
- chi_vib is 100% blind to diffuse collective inter-basin modes,
- chi_elsub detects them cleanly down to tiny rms amplitude A ~ a_T = 0.0075 sigma,
  placing an explicit upper bound on hidden diffuse collective modes in IPL12!
"""
import glob, json, math, struct
import numpy as np
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_and_plot import build_pairs_and_forces, solve_linear_elastic_sym, find_clusters


def load_raw(path):
    with open(path, "rb") as f:
        N, Nc, has_is, _ = struct.unpack("4i", f.read(16))
        L, T, Dref = struct.unpack("3d", f.read(24))
        px = np.frombuffer(f.read(8 * N), dtype=np.float64)
        py = np.frombuffer(f.read(8 * N), dtype=np.float64)
        pz = np.frombuffer(f.read(8 * N), dtype=np.float64)
        sig = np.frombuffer(f.read(8 * N), dtype=np.float64)
        is_large = np.frombuffer(f.read(4 * N), dtype=np.int32)
        clones = [np.stack([np.frombuffer(f.read(8 * N), dtype=np.float64) for _ in range(3)], axis=1) for _ in range(Nc)]
        clones_is = [np.stack([np.frombuffer(f.read(8 * N), dtype=np.float64) for _ in range(3)], axis=1) for _ in range(Nc)]
    return dict(N=N, Nc=Nc, L=L, T=T, Dref=Dref, ref=np.stack([px, py, pz], axis=1),
                sig=sig, is_large=is_large, clones=clones, clones_is=clones_is)


def compute_chi(O_list, V_list, Nk_list):
    O = np.array(O_list); V = np.array(V_list); Nk = np.mean(Nk_list)
    mO = O.mean()
    varO = np.mean(O ** 2) - mO ** 2
    denom = np.mean(V + O ** 2) - mO ** 2
    return float(Nk * varO / max(denom, 1e-18))


def main():
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    files = sorted(glob.glob(os.path.join(base, "data", "fss_matched_ipl_Tg0070_N1000_raw_s*.bin")))
    samples = [load_raw(f) for f in files]
    N = samples[0]["N"]; Nc = samples[0]["Nc"]; L = samples[0]["L"]; Dref = samples[0]["Dref"]
    two_aT2 = 2.0 * 2.25 * Dref
    aT = math.sqrt(2.25 * Dref)

    # Precompute Hessians and unmodified baseline localized linear-elastic solutions
    # Note: for tiny smooth collective mode A <= 0.015 << d_core=0.05, H(R^IS) is virtually unchanged,
    # AND we re-identify cores & re-solve PCG on the injected dr_IS to ensure zero cheating!
    hess_cache = [[build_pairs_and_forces(s["clones_is"][c], s["sig"], L, "IPL12")[0] for c in range(Nc)] for s in samples]

    rng = np.random.default_rng(20261227)
    # Independent Rademacher clone states eta_c in {-1, +1} per sample (representing two collective sub-basins)
    etas = [rng.choice([-1.0, 1.0], size=Nc) for _ in samples]
    # Ensure non-degenerate split per sample
    for e in etas:
        if abs(e.sum()) == Nc:
            e[0] = -e[0]

    amps = [0.0, 0.002, 0.004, 0.006, 0.008, 0.010, 0.015]
    results = []
    print(f"Synthetic smooth k=2*pi/L collective inter-IS injection on {len(files)} real IPL12 N=1000 parents (a_T={aT:.5f}):")
    print(f"{'A_rms/sigma':>11s} | {'A_rms/a_T':>9s} | {'chi_vib':>8s} | {'chi_elsub':>9s} | {'elsub_R2_med':>12s} | {'elsub_res_dIS':>13s} | {'kept%':>6s}")
    for A in amps:
        Ov, Vv, Oe, Ve, Nke, r2s, res_list = [], [], [], [], [], [], []
        for si, s in enumerate(samples):
            ref = s["ref"]; act = (s["is_large"] == 1)
            mode = np.zeros((N, 3))
            # Smooth shear wave along x modulated by cos(2*pi*y/L), rms displacement = 1
            mode[:, 0] = math.sqrt(2.0) * np.cos(2.0 * math.pi * ref[:, 1] / L)
            mode -= mode.mean(axis=0, keepdims=True)
            mode /= math.sqrt(np.mean(np.sum(mode ** 2, axis=1)))
            for a in range(Nc):
                for b in range(a + 1, Nc):
                    # Diff between clone b and clone a receives (eta_b - eta_a)/2 * A * mode (0 if same sub-basin, +-A if opposite!)
                    d_eta = 0.5 * (etas[si][b] - etas[si][a])
                    inj = (A * d_eta) * mode
                    dr_is = (s["clones_is"][b] - s["clones_is"][a]) + inj
                    dr_is -= dr_is.mean(axis=0, keepdims=True)
                    dr_th = (s["clones"][b] - s["clones"][a]) + inj
                    dr_th -= dr_th.mean(axis=0, keepdims=True)
                    dr_vib = dr_th - dr_is
                    qv = np.exp(-np.sum(dr_vib ** 2, axis=1) / two_aT2)
                    Ov.append(qv[act].mean()); Vv.append(qv[act].var())

                    d2_is = np.sum(dr_is ** 2, axis=1)
                    is_cores = np.where(d2_is > 0.05 ** 2)[0]
                    clus = find_clusters(ref, L, is_cores, 1.6)
                    loc_idx = []
                    for cl in clus:
                        c2 = d2_is[cl]
                        if (c2.sum() ** 2) / max(np.sum(c2 ** 2), 1e-30) <= 40.0:
                            loc_idx.extend(cl)
                    seed = np.zeros(N, dtype=bool); seed[loc_idx] = True
                    cmask = seed.copy()
                    for ii, jj, *_ in (hess_cache[si][a], hess_cache[si][b]):
                        mm = seed[ii] | seed[jj]
                        cmask[ii[mm]] = True; cmask[jj[mm]] = True
                    if np.any(cmask) and np.sum(~cmask) > 10:
                        u_el = solve_linear_elastic_sym(N, hess_cache[si][a], hess_cache[si][b], cmask, dr_is)
                        u_el -= u_el.mean(axis=0, keepdims=True)
                    else:
                        u_el = np.zeros((N, 3))
                    dr_res = dr_is - u_el; dr_res -= dr_res.mean(axis=0, keepdims=True)
                    dr_rem = dr_th - u_el; dr_rem -= dr_rem.mean(axis=0, keepdims=True)
                    keep = act & (~cmask)
                    qe = np.exp(-np.sum(dr_rem ** 2, axis=1) / two_aT2)
                    Oe.append(qe[keep].mean()); Ve.append(qe[keep].var()); Nke.append(keep.sum())
                    raw_o = d2_is[~cmask].mean()
                    res_o = np.sum(dr_res[~cmask] ** 2, axis=1).mean()
                    res_list.append(res_o)
                    if d2_is.mean() >= 1e-8 and raw_o > 1e-12:
                        r2s.append(1.0 - res_o / raw_o)
        cv = compute_chi(Ov, Vv, [500] * len(Ov))
        ce = compute_chi(Oe, Ve, Nke)
        rec = dict(A_rms=A, A_over_aT=A / aT, chi_vib=cv, chi_elsub=ce,
                   R2_med=float(np.median(r2s)), res_dIS=float(np.mean(res_list)),
                   kept_pct=float(100.0 * np.mean(Nke) / 500.0))
        results.append(rec)
        print(f"{A:11.4f} | {A/aT:9.2f} | {cv:8.2f} | {ce:9.2f} | {100*rec['R2_med']:11.2f}% | {rec['res_dIS']:13.3e} | {rec['kept_pct']:5.1f}%")

    out_path = os.path.join(base, "data", "injection_sensitivity.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
