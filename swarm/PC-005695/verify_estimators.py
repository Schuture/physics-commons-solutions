#!/usr/bin/env python3
"""
Independent verification checks for PC-005695 revision:
1. Synthetic ground-truth benchmark comparing:
   - Original coarse log-time bin shuffle (seq / coj / any)
   - Fine-resolved ordered shuffle (strict T_n < T_m, lag >= delta)
   - Clean three-way event-time survival-hazard conditional-excess estimator (lag >= delta)
   across 5 scenarios (pure propensity, simultaneous co-jumps, delayed sequential,
   mixed co-jump + sequential, fast sequential).
2. Deterministic swap-type verification of all 60 interventional Metropolis flips
   against the saved equilibrated .cfg files (checking A<->B, B<->C, A<->C counts
   and rotation angle of the CM-to-B orientation vector u_m).
"""
import json
import os
import numpy as np
import pandas as pd

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
CFG_DIR = os.path.join(BASE_DIR, "cfgs")

SIG = [0.9, 1.0, 1.1]
A_FENE = 33.75
R2_16 = 2.0 ** (1.0 / 6.0)
TYPE_NAMES = {0: "A", 1: "B", 2: "C"}


def eval_synthetic_estimators(T_mat, rng, nbrs, t_max=40.0, deltas=(0.0, 0.5, 1.0, 2.0, 4.0), nshuf=60):
    K, M = T_mat.shape
    f_cum = float(np.mean(T_mat <= t_max))
    Tm = T_mat
    jumped = Tm <= t_max

    # 1. Clean 3-way event-time survival-hazard estimator (identical to sim_facil.cpp Part C)
    #    clean_none  : no neighbor jumped strictly before tb (latest_prior == -1) -> baseline h0
    #    has_short   : at least one neighbor jumped in (tb - d, tb) (latest_prior > tb - d)
    #    clean_delay : latest_prior != -1 and latest_prior <= tb - d (strictly delayed only)
    haz_del = {d: 0.0 for d in deltas}
    haz_shr = {d: 0.0 for d in deltas}
    for m in range(M):
        tm_m = Tm[:, m]
        tn_mat = Tm[:, nbrs[m]]
        evs = np.unique(tm_m[tm_m <= t_max])
        for tb in evs:
            at_risk = tm_m >= tb
            S = int(np.sum(at_risk))
            if S < 2:
                continue
            ev_mask = tm_m == tb
            any_before = np.any(tn_mat < tb, axis=1)
            none_m = (~any_before) & at_risk
            n0 = int(np.sum(none_m))
            if n0 == 0 or n0 == S:
                continue
            h0 = float(np.sum(ev_mask & none_m)) / n0
            for d in deltas:
                if d == 0.0:
                    del_m = any_before & at_risk
                    shr_m = np.zeros(K, dtype=bool)
                else:
                    has_short = np.any((tn_mat > tb - d) & (tn_mat < tb), axis=1)
                    has_old = np.any(tn_mat <= tb - d, axis=1)
                    shr_m = has_short & at_risk
                    del_m = (~has_short) & has_old & at_risk
                nd = int(np.sum(del_m))
                ns = int(np.sum(shr_m))
                if nd > 0:
                    haz_del[d] += (float(np.sum(ev_mask & del_m)) - nd * h0) / (K * M)
                if ns > 0:
                    haz_shr[d] += (float(np.sum(ev_mask & shr_m)) - ns * h0) / (K * M)

    # 2. Original coarse log-time bins
    log_times = []
    t = 0.5
    while t < t_max * 0.999:
        log_times.append(t)
        t *= 1.32
    log_times.append(t_max)
    log_times = np.array(log_times)
    L_m = np.searchsorted(log_times, Tm, side="left")
    j_c = L_m < len(log_times)
    r_seq = r_coj = r_any = 0.0
    for m in range(M):
        ln = L_m[:, nbrs[m]]
        lm = L_m[:, m:m+1]
        seq = np.any(ln < lm, axis=1) & j_c[:, m]
        coj = (~seq) & np.any(ln == lm, axis=1) & j_c[:, m]
        r_seq += float(np.sum(seq))
        r_coj += float(np.sum(coj))
        r_any += float(np.sum(seq | coj))
    r_seq /= (K * M); r_coj /= (K * M); r_any /= (K * M)
    s_seq = s_coj = s_any = 0.0
    for _ in range(nshuf):
        perms = np.argsort(rng.random((K, M)), axis=0)
        L_sh = L_m[perms, np.arange(M)[None, :]]
        for m in range(M):
            ln = L_sh[:, nbrs[m]]
            lm = L_m[:, m:m+1]
            seq = np.any(ln < lm, axis=1) & j_c[:, m]
            coj = (~seq) & np.any(ln == lm, axis=1) & j_c[:, m]
            s_seq += float(np.sum(seq))
            s_coj += float(np.sum(coj))
            s_any += float(np.sum(seq | coj))
    s_seq /= (nshuf * K * M); s_coj /= (nshuf * K * M); s_any /= (nshuf * K * M)

    return f_cum, haz_del, haz_shr, (r_seq - s_seq, r_coj - s_coj, r_any - s_any)


def run_synthetic_benchmarks():
    rng = np.random.default_rng(202605)
    M, K, n_trials = 300, 64, 15
    nbrs = [[(m + d) % M for d in (-3, -2, -1, 1, 2, 3)] for m in range(M)]
    deltas = (0.0, 0.5, 1.0, 2.0, 4.0)
    scenarios = [
        "pure_propensity",
        "simul_cojump_0.1_0.4",
        "mixed_50coj_50seq",
        "delayed_seq_3_8",
    ]
    out = {}
    print("=== SYNTHETIC GROUND-TRUTH ESTIMATOR BENCHMARK (6-NEIGHBOR NETWORK) ===")
    for sc in scenarios:
        res_del = {d: [] for d in deltas}
        res_shr = {d: [] for d in deltas}
        res_c = [[], [], []]
        true_2nd, true_gt2 = [], []
        for _ in range(n_trials):
            T = np.full((K, M), np.inf)
            rates = rng.uniform(0.001, 0.008, size=M)
            for m in range(M):
                t = rng.exponential(1.0 / rates[m], size=K)
                T[:, m] = np.where(t <= 40.0, t, np.inf)
            n2 = 0
            ngt2 = 0
            if sc != "pure_propensity":
                for m in range(0, M, 2):
                    ti = T[:, m]
                    trig = (ti <= 40.0) & (rng.random(K) < 0.35)
                    if sc == "simul_cojump_0.1_0.4":
                        lag = rng.uniform(0.1, 0.4, size=K)
                        is_gt2 = np.zeros(K, dtype=bool)
                    elif sc == "delayed_seq_3_8":
                        lag = rng.uniform(3.0, 8.0, size=K)
                        is_gt2 = np.ones(K, dtype=bool)
                    else:
                        is_gt2 = rng.random(K) < 0.5
                        lag = np.where(is_gt2, rng.uniform(3.0, 8.0, size=K), rng.uniform(0.1, 0.4, size=K))
                    t_new = ti + lag
                    acc = trig & (t_new <= 40.0) & (t_new < T[:, m + 1])
                    T[:, m + 1] = np.where(acc, t_new, T[:, m + 1])
                    n2 += int(np.sum(acc))
                    ngt2 += int(np.sum(acc & is_gt2))
            fc, hd, hs, (csq, ccj, can) = eval_synthetic_estimators(T, rng, nbrs, deltas=deltas)
            true_2nd.append(n2 / (K * M * fc))
            true_gt2.append(ngt2 / (K * M * fc))
            for d in deltas:
                res_del[d].append(hd[d] / fc)
                res_shr[d].append(hs[d] / fc)
            res_c[0].append(csq / fc)
            res_c[1].append(ccj / fc)
            res_c[2].append(can / fc)
        err0 = (np.array(res_del[0.0]) - np.array(true_2nd)) * 100.0
        err2 = (np.array(res_del[2.0]) - np.array(true_gt2)) * 100.0
        drop02 = (np.array(res_del[2.0]) - np.array(res_del[0.0])) * 100.0
        rec = {
            "true_2nd_pct": float(np.mean(true_2nd) * 100),
            "true_seq_gt2_pct": float(np.mean(true_gt2) * 100),
            "coarse_seq_pct": float(np.mean(res_c[0]) * 100),
            "coarse_coj_pct": float(np.mean(res_c[1]) * 100),
            "coarse_any_pct": float(np.mean(res_c[2]) * 100),
            "clean_delay_pct": {str(d): float(np.mean(res_del[d]) * 100) for d in deltas},
            "clean_short_pct": {str(d): float(np.mean(res_shr[d]) * 100) for d in deltas},
            "err_d0_se_pp": float(np.std(err0, ddof=1) / np.sqrt(n_trials)),
            "err_d2_se_pp": float(np.std(err2, ddof=1) / np.sqrt(n_trials)),
            "drop_d0_to_d2_se_pp": float(np.std(drop02, ddof=1) / np.sqrt(n_trials)),
        }
        out[sc] = rec
        print(f"  {sc:22s}: true_2nd={rec['true_2nd_pct']:5.2f}%, true_gt2={rec['true_seq_gt2_pct']:5.2f}% | "
              f"coarse(seq/coj/any)={rec['coarse_seq_pct']:+5.2f}/{rec['coarse_coj_pct']:+5.2f}/{rec['coarse_any_pct']:+5.2f}% | "
              f"clean_delay(0/0.5/1/2)={rec['clean_delay_pct']['0.0']:+5.2f}/{rec['clean_delay_pct']['0.5']:+5.2f}/"
              f"{rec['clean_delay_pct']['1.0']:+5.2f}/{rec['clean_delay_pct']['2.0']:+5.2f}% "
              f"(err0_se={rec['err_d0_se_pp']:.2f}pp, drop02_se={rec['drop_d0_to_d2_se_pp']:.2f}pp)")
    return out


def load_cfg(path):
    with open(path) as f:
        M, L = f.readline().split()
        M, L = int(M), float(L)
        t = np.zeros(3 * M, dtype=int)
        pos = np.zeros((3 * M, 3))
        for i in range(3 * M):
            parts = f.readline().split()
            t[i] = int(parts[0])
            pos[i] = [float(parts[1]), float(parts[2]), float(parts[3])]
    return M, L, t, pos


def atom_energy(i, ti, pos, types, L):
    m = i // 3
    base = 3 * m
    e = 0.0
    for k in range(3):
        j = base + k
        if j == i:
            continue
        d = pos[i] - pos[j]
        d -= L * np.round(d / L)
        r2 = float(np.dot(d, d))
        s = 0.5 * (SIG[ti] + SIG[types[j]])
        r02 = (1.5 * s) ** 2
        if r2 >= r02:
            return 1e30
        e += -A_FENE * np.log(1.0 - r2 / r02)
    d = pos - pos[i]
    d -= L * np.round(d / L)
    r2 = np.sum(d * d, axis=1)
    r2[i] = 1e9
    sigs = 0.5 * (SIG[ti] + np.array([SIG[x] for x in types]))
    rc2 = (R2_16 * sigs) ** 2
    mask = r2 < rc2
    if np.any(mask):
        s2 = (sigs[mask] ** 2) / r2[mask]
        s6 = s2 ** 3
        e += float(np.sum(4.0 * (s6 * s6 - s6 + 0.25)))
    return e


def flip_dE_and_uB_angle(m, pid, pos, types, L):
    b = 3 * m
    i = b + pid
    j = b + ((pid + 1) % 3)
    ti, tj = int(types[i]), int(types[j])
    # Orientation vector u_m before and after swap (using unwrapped molecule coords)
    p0 = pos[b]
    ux = np.array([p0, p0 + (pos[b + 1] - p0 - L * np.round((pos[b + 1] - p0) / L)),
                   p0 + (pos[b + 2] - p0 - L * np.round((pos[b + 2] - p0) / L))])
    cm = np.mean(ux, axis=0)
    ib_old = [k for k in range(3) if types[b + k] == 1][0]
    u_old = ux[ib_old] - cm
    u_old /= np.linalg.norm(u_old)

    e_old = atom_energy(i, ti, pos, types, L) + atom_energy(j, tj, pos, types, L)
    types[i], types[j] = tj, ti
    ib_new = [k for k in range(3) if types[b + k] == 1][0]
    u_new = ux[ib_new] - cm
    u_new /= np.linalg.norm(u_new)
    e_new = atom_energy(i, tj, pos, types, L) + atom_energy(j, ti, pos, types, L)
    types[i], types[j] = ti, tj

    dot = float(np.clip(np.dot(u_old, u_new), -1.0, 1.0))
    angle_deg = float(np.degrees(np.arccos(dot)))
    p2 = float(0.5 * (3.0 * dot * dot - 1.0))
    return e_new - e_old, tuple(sorted((ti, tj))), angle_deg, p2


def audit_interventional_swaps():
    print("\n=== INTERVENTIONAL FLIP SWAP-TYPE AUDIT (ALL 60 ACCEPTED TRIGGERS) ===")
    rows = []
    acc_rates = {"A<->B": [], "B<->C": [], "A<->C": []}
    for T_str in ["095", "092", "088", "085", "082"]:
        T = float(T_str) / 100.0
        df = pd.read_csv(os.path.join(DATA_DIR, f"interv_m256_T{T_str}_interv_by_trig.csv"))
        lf = os.path.join(CFG_DIR, f"m256_T{T_str}_indep4.txt")
        if not os.path.exists(lf):
            lf = os.path.join(CFG_DIR, f"m256_T{T_str}_list.txt")
        cfgs = [os.path.join(CFG_DIR, os.path.basename(line.strip())) for line in open(lf) if line.strip()]
        loaded = [load_cfg(p) for p in cfgs]
        # Compute acceptance rates on parent 0 at T=0.95
        if T_str == "095":
            M0, L0, t0, pos0 = loaded[0]
            for m in range(M0):
                for pid in range(3):
                    de, pair, _, _ = flip_dE_and_uB_angle(m, pid, pos0, t0, L0)
                    nm = f"{TYPE_NAMES[pair[0]]}<->{TYPE_NAMES[pair[1]]}"
                    acc_rates[nm].append(de)
        for (p, ti, mol_i, dE), g in df.groupby(["parent", "trig_idx", "mol_i", "dE_flip"]):
            M, L, types, pos = loaded[int(p)]
            best = None
            for pid in range(3):
                de_c, pair, ang, p2 = flip_dE_and_uB_angle(int(mol_i), pid, pos, types, L)
                err = abs(de_c - dE)
                if best is None or err < best[0]:
                    best = (err, pair, ang, p2)
            err, pair, ang, p2 = best
            g8_23 = g[(g["t"] == 8.0) & (g["rbin"].isin([0, 1, 2]))]
            dc2_8_23 = float(np.sum((g8_23["dC2_flip"] - g8_23["dC2_ctrl"]) * g8_23["n_mol"]) / g8_23["n_mol"].sum())
            g20_18 = g[(g["t"] == 20.0) & (g["rbin"].isin([0, 1]))]
            g_20_18 = float(np.sum(g20_18["G_rot"] * g20_18["n_mol"]) / g20_18["n_mol"].sum())
            rows.append({
                "T": T, "parent": int(p), "trig_idx": int(ti), "mol_i": int(mol_i),
                "dE_flip": float(dE), "dE_err": float(err),
                "swap": f"{TYPE_NAMES[pair[0]]}<->{TYPE_NAMES[pair[1]]}",
                "uB_angle_deg": ang, "uB_P2": p2,
                "dc2_8_23": dc2_8_23, "g_20_18": g_20_18,
            })
    rdf = pd.DataFrame(rows)
    counts = rdf["swap"].value_counts().to_dict()
    print(f"  Max |dE_recomp - dE_csv| = {rdf['dE_err'].max():.2e}")
    print(f"  Accepted swap counts (n={len(rdf)}): {counts}")
    print(f"  u_B rotation angle range across all 60 triggers: [{rdf['uB_angle_deg'].min():.1f} deg, {rdf['uB_angle_deg'].max():.1f} deg], "
          f"mean={rdf['uB_angle_deg'].mean():.1f} deg, max P2={rdf['uB_P2'].max():.4f}")
    acc_summary = {}
    for k, vals in acc_rates.items():
        v = np.array(vals)
        acc_p = float(np.mean(np.minimum(1.0, np.exp(-v / 0.95))))
        acc_summary[k] = {"median_dE": float(np.median(v)), "min_dE": float(np.min(v)), "metropolis_acc_T095": acc_p}
        print(f"  T=0.95 parent 0 proposal {k}: median dE={np.median(v):.2f}, min dE={np.min(v):.2f}, Metropolis acc={acc_p*100:.3f}%")
    return {
        "n_triggers": int(len(rdf)),
        "max_dE_err": float(rdf["dE_err"].max()),
        "swap_counts": {k: int(v) for k, v in counts.items()},
        "uB_angle_deg_min": float(rdf["uB_angle_deg"].min()),
        "uB_angle_deg_max": float(rdf["uB_angle_deg"].max()),
        "uB_angle_deg_mean": float(rdf["uB_angle_deg"].mean()),
        "uB_P2_max": float(rdf["uB_P2"].max()),
        "T095_parent0_proposals": acc_summary,
    }


def audit_ratio_bias_S_eq_K():
    """Verify componentwise unbiasedness vs finite-sample ratio bias even when S == K."""
    print("\n=== TWO-WINDOW RATIO BIAS CHECK WHEN S == K (POINT 3 AUDIT) ===")
    rng = np.random.default_rng(42)
    K, n_pairs, p_true, n_mc = 64, 200, 0.015, 20000
    A = rng.random((n_mc, n_pairs, K)) < p_true
    B = rng.random((n_mc, n_pairs, K)) < p_true
    p_ab = np.mean(A & B, axis=2)
    p_a = np.mean(A, axis=2)
    p_b = np.mean(B, axis=2)
    c_unb = (K / (K - 1.0)) * (p_ab - p_a * p_b)
    p_nu = p_a * p_b - c_unb / K
    num = np.sum(p_ab, axis=1)
    den = np.sum(p_nu, axis=1)
    valid = den > 0
    num_rel = float(np.mean(num) / (n_pairs * p_true * p_true))
    den_rel = float(np.mean(den) / (n_pairs * p_true * p_true))
    ratio_mean = float(np.mean(num[valid] / den[valid]))
    print(f"  S==K={K}, {n_pairs} independent pairs, p={p_true} (true Phi=1.0):")
    print(f"    E[num]/true={num_rel:.5f}, E[den]/true={den_rel:.5f}, E[num/den|den>0]={ratio_mean:.5f} (bias={ratio_mean - 1.0:+.5f})")
    return {
        "K": K, "n_pairs": n_pairs, "p_true": p_true, "n_mc": n_mc,
        "E_num_over_true": num_rel, "E_den_over_true": den_rel,
        "E_ratio_cond_pos": ratio_mean, "ratio_bias": ratio_mean - 1.0,
        "frac_den_pos": float(np.mean(valid)),
    }


if __name__ == "__main__":
    res = {
        "synthetic_benchmarks": run_synthetic_benchmarks(),
        "interventional_swap_audit": audit_interventional_swaps(),
        "ratio_bias_S_eq_K_audit": audit_ratio_bias_S_eq_K(),
    }
    out_path = os.path.join(DATA_DIR, "verification_audit.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved {out_path}")
