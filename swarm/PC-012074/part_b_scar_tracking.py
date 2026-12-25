"""
part_b_scar_tracking.py — Symmetry-resolved numerics for
PC-012074 Part (b): tracking of the delta=0
2D scar band across the 3D-Ising critical point delta_c for N = 16, 18, 20, 26, 32
(plus low-energy 3D-Ising CFT spectrum at N = 36 via sparse eigsh).

Computes for both Model A (pure 2D PXP, V2=0, dc_inf = -0.115) and
Model B (2D PXP + R_b/a=1.2 NNN tail, V2 = 0.373248, dc_inf = +0.480):
  1. Exact chiral mirror symmetry verification C H(delta) C = -H(-delta) (Model A)
     and Wigner-Dyson GOE level-spacing ratio <r> confirming thermal bulk chaos.
  2. Unbiased delta-resolved spectral characterization at delta = 0, dc_chi(N),
     dc_inf, disordered delta < dc, ordered delta > dc, and delta_res = 2 V2:
     - Checkerboard |Z2> quench first revival F1(delta) and density f1 = -ln(F1)/N,
     - Mid-spectrum (eps in [0.25, 0.75]) top Neel-overlap states, exact half-system
       bipartite entanglement entropy S_E (all the way to N=32!), bulk median S_bulk,
       entanglement gap Delta_S = S_bulk - S_scar, and Rydberg density <n>/N.
  3. Continuous forward tracking of the delta=0 scar tower (both bottom O(1)
     states and mid-spectrum macroscopic-Neel-overlap scar band) across delta_c
     comparing fine/adiabatic vs coarse/diabatic step sizes (ddelta = 0.01..0.115),
     tracking min step overlap, cumulative overlap, avoided-crossing IPR/PR,
     energy density eps(dc), Neel overlap, and exact S_E(dc) vs S_bulk(dc).
  4. Reverse tracking from the low-energy 3D-Ising critical states
     (|I>, |sigma>, |epsilon>, ...) at delta_c back to delta = 0.
  5. Exact low-energy 3D-Ising torus excitation ratios (E_eps - E_0)/(E_sig - E_0)
     across N = 16, 18, 20, 26, 32, 36.

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 part_b_scar_tracking.py
"""

import os
import json
import time
import numpy as np
from pxp2d_lib import SquarePXP, V2_RB12


def level_spacing_ratio(ev, eps_lo=0.25, eps_hi=0.75):
    """Mean adjacent gap ratio <r> in the middle of the spectrum (GOE ~ 0.5307, Poisson ~ 0.3863)."""
    eps = (ev - ev[0]) / (ev[-1] - ev[0])
    e_mid = ev[(eps >= eps_lo) & (eps <= eps_hi)]
    if len(e_mid) < 10:
        return None
    s = np.diff(e_mid)
    # Exclude exact chiral/degeneracy zeros < 1e-10
    s = s[s > 1e-10]
    if len(s) < 5:
        return None
    r = np.minimum(s[:-1], s[1:]) / np.maximum(s[:-1], s[1:])
    return float(np.mean(r))


def identify_scar_tower(sys_obj, ev, ec, sector, include_low_edge=True):
    """Identify scar tower states: greedy energy-separated maxima of |<Z2|E>|^2 + low-energy edge."""
    neel_idx = sys_obj.neel0 if sector == "0" else sys_obj.neelP
    ov = ec[neel_idx, :] ** 2
    order = np.argsort(ov)[::-1]
    chosen = []
    # Energy separation ~0.55 separates adjacent scar shells (spacing ~1.22 in each sector)
    for k in order:
        if ov[k] < 0.005:
            break
        if all(abs(ev[k] - ev[c]) > 0.55 for c in chosen):
            chosen.append(int(k))
    if include_low_edge:
        for k in [0, 1]:
            if k < len(ev) and k not in chosen:
                chosen.append(k)
    chosen.sort(key=lambda idx: ev[idx])
    return chosen, ov


def analyze_spectrum_at_delta(sys_obj, sector, delta, V2=0.0, n_bulk_samp=15):
    """Unbiased spectral characterization at fixed delta (including exact S_E up to N=32)."""
    ev, ec = sys_obj.eigh_sector(sector, delta, V2=V2)
    N = sys_obj.N
    neel_idx = sys_obj.neel0 if sector == "0" else sys_obj.neelP
    n_diag = sys_obj.n0 if sector == "0" else sys_obj.nP
    ov = ec[neel_idx, :] ** 2
    eps = (ev - ev[0]) / (ev[-1] - ev[0])

    # Exact Neel quench first revival peak F1(delta)
    ts = np.linspace(1.8, 12.0, 205)
    amp = ov @ np.exp(-1j * np.outer(ev, ts))
    F_t = np.abs(amp) ** 2
    imax = int(np.argmax(F_t))
    F1 = float(F_t[imax])
    tF1 = float(ts[imax])
    f1 = float(-np.log(max(F1, 1e-300)) / N)

    # Level spacing ratio in bulk
    r_mean = level_spacing_ratio(ev)

    # Bulk median bipartite entropy in mid-spectrum eps in [0.30, 0.70]
    mid_all = np.where((eps >= 0.30) & (eps <= 0.70))[0]
    rng = np.random.default_rng(1000 + N)
    # Sample bulk states avoiding top 5% Neel overlap
    ov_thresh = np.percentile(ov[mid_all], 90) if len(mid_all) >= 10 else 1.0
    bulk_pool = mid_all[ov[mid_all] <= ov_thresh]
    if len(bulk_pool) == 0:
        bulk_pool = mid_all
    samp_idx = rng.choice(bulk_pool, size=min(n_bulk_samp, len(bulk_pool)), replace=False)
    S_bulk_vals = [sys_obj.bipartite_entropy(ec[:, int(k)], sector) for k in samp_idx]
    S_bulk_med = float(np.median(S_bulk_vals))
    S_bulk_std = float(np.std(S_bulk_vals))

    # Top 4 mid-spectrum Neel states (eps in [0.25, 0.75], separated by > 0.45 in energy)
    mid_wide = np.where((eps >= 0.25) & (eps <= 0.75))[0]
    mid_order = mid_wide[np.argsort(ov[mid_wide])[::-1]]
    top_mid = []
    for k in mid_order:
        if all(abs(ev[k] - ev[c]) > 0.45 for c in top_mid):
            top_mid.append(int(k))
        if len(top_mid) >= 4:
            break

    top_mid_info = []
    for k in top_mid:
        Sk = sys_obj.bipartite_entropy(ec[:, k], sector)
        nk = float(np.dot(ec[:, k] ** 2, n_diag) / N)
        top_mid_info.append({
            "idx": int(k),
            "E": float(ev[k]),
            "eps": float(eps[k]),
            "ov_Z2": float(ov[k]),
            "n_density": nk,
            "S_E": Sk,
            "dS_below_bulk": float(S_bulk_med - Sk),
        })

    # Global top 4 Neel states (anywhere in spectrum)
    glob_order = np.argsort(ov)[::-1]
    top_glob = []
    for k in glob_order:
        if all(abs(ev[k] - ev[c]) > 0.45 for c in top_glob):
            top_glob.append(int(k))
        if len(top_glob) >= 4:
            break
    top_glob_info = []
    for k in top_glob:
        Sk = sys_obj.bipartite_entropy(ec[:, k], sector)
        nk = float(np.dot(ec[:, k] ** 2, n_diag) / N)
        top_glob_info.append({
            "idx": int(k),
            "E": float(ev[k]),
            "eps": float(eps[k]),
            "ov_Z2": float(ov[k]),
            "n_density": nk,
            "S_E": Sk,
        })

    # Bottom 3 low-energy states
    low_info = []
    for k in range(min(3, len(ev))):
        Sk = sys_obj.bipartite_entropy(ec[:, k], sector)
        nk = float(np.dot(ec[:, k] ** 2, n_diag) / N)
        low_info.append({
            "idx": int(k),
            "E": float(ev[k]),
            "dE_above_gs": float(ev[k] - ev[0]),
            "ov_Z2": float(ov[k]),
            "n_density": nk,
            "S_E": Sk,
        })

    return {
        "delta": float(delta),
        "dim": int(len(ev)),
        "E_min": float(ev[0]),
        "E_max": float(ev[-1]),
        "r_mean": r_mean,
        "Neel_F1": F1,
        "Neel_tF1": tF1,
        "Neel_f1": f1,
        "S_bulk_med": S_bulk_med,
        "S_bulk_std": S_bulk_std,
        "n_bulk_avg": float(np.mean([np.dot(ec[:, int(k)] ** 2, n_diag) / N for k in samp_idx])),
        "top_mid": top_mid_info,
        "top_glob": top_glob_info,
        "low_states": low_info,
    }


def track_along_cached_path(sys_obj, sector, path_deltas, cached_eigs, init_indices, stride=1):
    """Track eigenstates along path_deltas[::stride] using greedy max-overlap matching."""
    neel_idx = sys_obj.neel0 if sector == "0" else sys_obj.neelP
    idxs_path = list(range(0, len(path_deltas), stride))
    if idxs_path[-1] != len(path_deltas) - 1:
        idxs_path.append(len(path_deltas) - 1)

    ev0, ec0 = cached_eigs[idxs_path[0]]
    cur_idx = list(init_indices)
    cur_vec = [ec0[:, k].copy() for k in cur_idx]
    min_ov = [1.0] * len(cur_idx)
    prod_ov = [1.0] * len(cur_idx)
    max_pr = [1.0] * len(cur_idx)

    for step_p in idxs_path[1:]:
        ev, ec = cached_eigs[step_p]
        for i in range(len(cur_idx)):
            ovs = (ec.T @ cur_vec[i]) ** 2
            best_m = int(np.argmax(ovs))
            best_o = float(ovs[best_m])
            pr = float(1.0 / np.sum(ovs ** 2))
            cur_idx[i] = best_m
            cur_vec[i] = ec[:, best_m].copy()
            if best_o < min_ov[i]:
                min_ov[i] = best_o
            prod_ov[i] *= best_o
            if pr > max_pr[i]:
                max_pr[i] = pr

    ev_end, ec_end = cached_eigs[idxs_path[-1]]
    eps0 = (ev0 - ev0[0]) / (ev0[-1] - ev0[0])
    eps_end = (ev_end - ev_end[0]) / (ev_end[-1] - ev_end[0])

    results = []
    for i, k0 in enumerate(init_indices):
        kf = cur_idx[i]
        # Direct end-to-end overlap |<psi_start | psi_end>|^2
        ov_direct = float(np.dot(ec0[:, k0], ec_end[:, kf]) ** 2)
        S_start = sys_obj.bipartite_entropy(ec0[:, k0], sector)
        S_end = sys_obj.bipartite_entropy(ec_end[:, kf], sector)
        results.append({
            "start_idx": int(k0),
            "start_E": float(ev0[k0]),
            "start_eps": float(eps0[k0]),
            "start_ovZ2": float(ec0[neel_idx, k0] ** 2),
            "start_S": S_start,
            "end_idx": int(kf),
            "end_E": float(ev_end[kf]),
            "end_dE_gs": float(ev_end[kf] - ev_end[0]),
            "end_eps": float(eps_end[kf]),
            "end_ovZ2": float(ec_end[neel_idx, kf] ** 2),
            "end_S": S_end,
            "min_step_ov": float(min_ov[i]),
            "prod_step_ov": float(prod_ov[i]),
            "max_step_PR": float(max_pr[i]),
            "direct_ov": ov_direct,
        })
    return {
        "n_steps": len(idxs_path) - 1,
        "ddelta_avg": float(abs(path_deltas[-1] - path_deltas[0]) / (len(idxs_path) - 1)),
        "tracked": results,
    }


def check_chiral_mirror(sys_obj):
    """Exact verification of C H(delta) C = -H(-delta) for pure 2D PXP (V2=0)."""
    ev_p, ec_p = sys_obj.eigh_sector("0", +0.27, V2=0.0)
    ev_m, ec_m = sys_obj.eigh_sector("0", -0.27, V2=0.0)
    err_E = float(np.max(np.abs(ev_p + ev_m[::-1])))
    ov_p = ec_p[sys_obj.neel0, :] ** 2
    ov_m = ec_m[sys_obj.neel0, ::-1] ** 2
    err_ov = float(np.max(np.abs(ov_p - ov_m)))
    return {"err_energy_mirror": err_E, "err_neel_ov_mirror": err_ov}


def main():
    t0 = time.time()
    base = os.path.dirname(os.path.abspath(__file__))
    crit_data = json.load(open(os.path.join(base, "data_part0_critical.json")))

    sizes_full = [16, 18, 20, 26, 32]
    systems = {}
    for N in sizes_full:
        systems[N] = SquarePXP(N, keep_full_states=True)
        print(f"Built N={N} (dim0={systems[N].dim0}, dimP={systems[N].dimP}, dimA={systems[N]._dimA})")

    out = {
        "chiral_mirror_check_N20": check_chiral_mirror(systems[20]),
        "unbiased_spectra": {"ModelA": {}, "ModelB": {}},
        "forward_tracking": {"ModelA": {}, "ModelB": {}},
        "reverse_tracking": {"ModelA": {}, "ModelB": {}},
        "cft_low_energy_ratios": {"ModelA": {}, "ModelB": {}},
    }
    print(f"Chiral mirror check (N=20): {out['chiral_mirror_check_N20']}")

    # ==========================================================================
    # 1. Unbiased delta-resolved spectral characterization (N = 16, 18, 20, 26, 32)
    # ==========================================================================
    print("\n=== 1. Unbiased delta-resolved Scar Spectrum & Entanglement Gap (N=16..32) ===")
    for N in sizes_full:
        s = systems[N]
        dcN_A = crit_data["models"]["ModelA_purePXP"]["by_N"][str(N)]["dc_chi"]
        dcN_B = crit_data["models"]["ModelB_V2_Rb12"]["by_N"][str(N)]["dc_chi"]
        out["unbiased_spectra"]["ModelA"][str(N)] = {}
        out["unbiased_spectra"]["ModelB"][str(N)] = {}

        # Model A key detunings
        d_list_A = [("d0", 0.0), ("dc_inf", -0.115), ("dc_N", dcN_A), ("dis_-0.30", -0.30), ("dis_-0.50", -0.50), ("ord_+0.50", +0.50)]
        for lbl, d in d_list_A:
            res0 = analyze_spectrum_at_delta(s, "0", d, V2=0.0, n_bulk_samp=(12 if N == 32 else 15))
            resP = analyze_spectrum_at_delta(s, "P", d, V2=0.0, n_bulk_samp=(10 if N == 32 else 15)) if lbl in ("d0", "dc_inf") else None
            out["unbiased_spectra"]["ModelA"][str(N)][lbl] = {"sec0": res0, "secP": resP}
            tm = res0["top_mid"][0] if res0["top_mid"] else None
            if lbl in ("d0", "dc_inf", "dis_-0.30", "dis_-0.50"):
                tm_str = f"ovZ2={tm['ov_Z2']:.4f}, S={tm['S_E']:.2f} (dS={tm['dS_below_bulk']:+.2f}, eps={tm['eps']:.2f}, n={tm['n_density']:.3f})" if tm else "none"
                print(f"  [ModelA N={N:2d} {lbl:9s} d={d:+.3f}] <r>={res0['r_mean']}, Neel_F1={res0['Neel_F1']:.3f}(f1={res0['Neel_f1']:.4f}), "
                      f"S_bulk={res0['S_bulk_med']:.2f}, n_bulk={res0['n_bulk_avg']:.3f} | top_mid: {tm_str}")

        # Model B key detunings
        d_list_B = [("d0", 0.0), ("dc_inf", +0.480), ("dc_N", dcN_B), ("d_res", 2.0 * V2_RB12)]
        for lbl, d in d_list_B:
            res0 = analyze_spectrum_at_delta(s, "0", d, V2=V2_RB12, n_bulk_samp=(12 if N == 32 else 15))
            out["unbiased_spectra"]["ModelB"][str(N)][lbl] = {"sec0": res0}
            tm = res0["top_mid"][0] if res0["top_mid"] else None
            tg = res0["top_glob"][0] if res0["top_glob"] else None
            print(f"  [ModelB N={N:2d} {lbl:9s} d={d:+.3f}] <r>={res0['r_mean']}, Neel_F1={res0['Neel_F1']:.3f}(f1={res0['Neel_f1']:.4f}), "
                  f"S_bulk={res0['S_bulk_med']:.2f} | top_glob: eps={tg['eps']:.2f},ov={tg['ov_Z2']:.3f},S={tg['S_E']:.2f} "
                  f"| top_mid: ov={tm['ov_Z2']:.3f},S={tm['S_E']:.2f}(dS={tm['dS_below_bulk']:+.2f})")

    # ==========================================================================
    # 2. Continuous Forward & Reverse Tracking across delta_c (N = 16, 18, 20, 26, 32)
    # ==========================================================================
    print("\n=== 2. Continuous Scar-Band Tracking across delta_c (Fine vs Diabatic Steps) ===")
    for N in sizes_full:
        s = systems[N]
        # Model A: path delta = 0.0 -> -0.115 (10 steps for N<=26, 5 steps for N=32)
        n_st_A = 10 if N <= 26 else 5
        d_path_A = np.linspace(0.0, -0.115, n_st_A + 1)
        out["forward_tracking"]["ModelA"][str(N)] = {}
        out["reverse_tracking"]["ModelA"][str(N)] = {}
        for sec in ["0", "P"]:
            cached = [s.eigh_sector(sec, d, V2=0.0) for d in d_path_A]
            ev0, ec0 = cached[0]
            scars0, _ = identify_scar_tower(s, ev0, ec0, sec, include_low_edge=True)
            # Track with stride=1 (fine), stride=2 (medium), and stride=n_st_A (single diabatic jump)
            tr_fine = track_along_cached_path(s, sec, d_path_A, cached, scars0, stride=1)
            tr_jump = track_along_cached_path(s, sec, d_path_A, cached, scars0, stride=n_st_A)
            out["forward_tracking"]["ModelA"][str(N)][sec] = {"fine": tr_fine, "diabatic_jump": tr_jump}

            # Reverse tracking from lowest 3 critical states at dc_inf back to delta=0
            rev_cached = list(reversed(cached))
            rev_d = d_path_A[::-1]
            tr_rev = track_along_cached_path(s, sec, rev_d, rev_cached, [0, 1, 2], stride=1)
            out["reverse_tracking"]["ModelA"][str(N)][sec] = tr_rev

            if sec == "0":
                # Summarize mid-spectrum scars vs bottom edge
                mid_f = [x for x in tr_fine["tracked"] if 0.25 <= x["start_eps"] <= 0.75]
                mid_j = [x for x in tr_jump["tracked"] if 0.25 <= x["start_eps"] <= 0.75]
                low_f = [x for x in tr_fine["tracked"] if x["start_idx"] <= 1]
                print(f"  [ModelA N={N:2d} sec=0: 0 -> -0.115] low-edge(0,1) minOv={[round(x['min_step_ov'],4) for x in low_f]}, end_idx={[x['end_idx'] for x in low_f]}")
                if mid_f:
                    print(f"    mid-scars ({len(mid_f)} states) FINE (dd={tr_fine['ddelta_avg']:.3f}): "
                          f"med_minOv={np.median([x['min_step_ov'] for x in mid_f]):.3f}, "
                          f"med_end_ovZ2={np.median([x['end_ovZ2'] for x in mid_f]):.4f}, "
                          f"med_end_S={np.median([x['end_S'] for x in mid_f]):.2f}, "
                          f"end_eps={[round(x['end_eps'],2) for x in mid_f[:4]]}")
                    print(f"    mid-scars DIABATIC JUMP (dd=0.115): "
                          f"med_ov={np.median([x['min_step_ov'] for x in mid_j]):.3f}, "
                          f"med_end_ovZ2={np.median([x['end_ovZ2'] for x in mid_j]):.4f}, "
                          f"med_end_S={np.median([x['end_S'] for x in mid_j]):.2f}, "
                          f"max_PR={np.median([x['max_step_PR'] for x in mid_j]):.1f}")

        # Model B: path delta = 0.0 -> +0.480 (12 steps for N<=26, 6 steps for N=32) in sec=0
        n_st_B = 12 if N <= 26 else 6
        d_path_B = np.linspace(0.0, +0.480, n_st_B + 1)
        cached_B = [s.eigh_sector("0", d, V2=V2_RB12) for d in d_path_B]
        ev0B, ec0B = cached_B[0]
        scars0B, _ = identify_scar_tower(s, ev0B, ec0B, "0", include_low_edge=True)
        tr_B_fine = track_along_cached_path(s, "0", d_path_B, cached_B, scars0B, stride=1)
        tr_B_coarse = track_along_cached_path(s, "0", d_path_B, cached_B, scars0B, stride=max(1, n_st_B // 3))
        tr_B_rev = track_along_cached_path(s, "0", d_path_B[::-1], list(reversed(cached_B)), [0, 1, 2], stride=1)
        out["forward_tracking"]["ModelB"][str(N)] = {"fine": tr_B_fine, "coarse": tr_B_coarse}
        out["reverse_tracking"]["ModelB"][str(N)] = tr_B_rev
        high_B = [x for x in tr_B_fine["tracked"] if x["start_ovZ2"] >= 0.02]
        print(f"  [ModelB N={N:2d} sec=0: 0 -> +0.480] Z2-scar states ({len(high_B)}): "
              f"start_eps={[round(x['start_eps'],2) for x in high_B[:4]]} -> end_eps={[round(x['end_eps'],2) for x in high_B[:4]]}, "
              f"minOv={[round(x['min_step_ov'],3) for x in high_B[:4]]}, end_ovZ2={[round(x['end_ovZ2'],3) for x in high_B[:4]]}")

    # ==========================================================================
    # 3. Low-energy 3D-Ising CFT torus spectrum ratios across ALL 6 sizes N=16..36
    # ==========================================================================
    print("\n=== 3. Low-energy 3D-Ising Critical Spectrum Ratios (N=16..36) ===")
    sys36 = SquarePXP(36, keep_full_states=False)
    all_sys = {**systems, 36: sys36}
    for mname, V2, dc_inf in [("ModelA", 0.0, -0.115), ("ModelB", V2_RB12, +0.480)]:
        for N in [16, 18, 20, 26, 32, 36]:
            s = all_sys[N]
            ev0, ec0 = s.ground_state("0", dc_inf, V2=V2, k=4)
            evP, ecP = s.ground_state("P", dc_inf, V2=V2, k=3)
            dE_sig = float(evP[0] - ev0[0])
            dE_eps = float(ev0[1] - ev0[0])
            dE_sig_p = float(evP[1] - ev0[0])
            ratio_eps_sig = dE_eps / dE_sig if dE_sig > 1e-12 else 0.0
            out["cft_low_energy_ratios"][mname][str(N)] = {
                "L": s.L,
                "L_dE_sig": float(s.L * dE_sig),
                "L_dE_eps": float(s.L * dE_eps),
                "ratio_eps_over_sig": float(ratio_eps_sig),
                "ratio_sig2_over_sig": float(dE_sig_p / dE_sig),
                "ovZ2_gs0": float(ec0[s.neel0, 0] ** 2),
                "ovZ2_sig": float(ecP[s.neelP, 0] ** 2),
                "ovZ2_eps": float(ec0[s.neel0, 1] ** 2),
            }
            print(f"  {mname} N={N:2d} (L={s.L:.2f}): L*dE_sig={s.L*dE_sig:.3f}, L*dE_eps={s.L*dE_eps:.3f}, "
                  f"dE_eps/dE_sig={ratio_eps_sig:.3f}, ovZ2(I,sig,eps)=({ec0[s.neel0,0]**2:.2e},{ecP[s.neelP,0]**2:.2e},{ec0[s.neel0,1]**2:.2e})")

    out_path = os.path.join(base, "data_part_b.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
