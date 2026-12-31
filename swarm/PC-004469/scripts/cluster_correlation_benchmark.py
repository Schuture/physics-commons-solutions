#!/usr/bin/env python3
"""
Force-balance audit (Review Point 2), synthetic force-balanced correlated-vs-independent
localized-rearrangement benchmark (Review Point 1), and exact finite-(Ns, Nc) Monte Carlo
resolution-limit analysis for PC-004469.

Replaces the withdrawn non-force-balanced plane-wave injection test (`injection_sensitivity.py`).
"""
import glob, json, math, os, struct, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_and_plot import build_pairs_and_forces, hess_matvec, solve_linear_elastic_sym, find_clusters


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


def compute_exact_forces(pos, sig, L, model="IPL12"):
    N = len(sig)
    IPL_RC = 1.25; IPL_RC2 = IPL_RC ** 2
    IPL_C2 = 48.0 / (IPL_RC ** 14); IPL_C4 = -21.0 / (IPL_RC ** 16)
    rc_max = IPL_RC * sig.max()
    forces = np.zeros((N, 3), dtype=np.float64)
    for i in range(N - 1):
        diff = pos[i] - pos[i + 1:]
        diff -= L * np.round(diff / L)
        r2 = np.sum(diff ** 2, axis=1)
        m0 = r2 < rc_max ** 2
        if not np.any(m0):
            continue
        js = np.where(m0)[0] + (i + 1)
        sij = 0.5 * (sig[i] + sig[js]) * (1.0 - 0.2 * np.abs(sig[i] - sig[js]))
        invs2 = 1.0 / (sij * sij)
        x2 = r2[m0] * invs2
        m1 = x2 < IPL_RC2
        if not np.any(m1):
            continue
        js = js[m1]; x2 = x2[m1]; invs2 = invs2[m1]; dr = diff[m0][m1]
        inv2 = 1.0 / x2; inv4 = inv2 * inv2; inv6 = inv4 * inv2; inv12 = inv6 * inv6
        fr = (12.0 * inv12 * inv2 - 2.0 * IPL_C2 - 4.0 * IPL_C4 * x2) * invs2
        ff = fr[:, None] * dr
        forces[i] += ff.sum(axis=0)
        forces[js] -= ff
    return forces


def symmetric_site_stats(ref, L, clones_is, d_core=0.05, r_link=1.6, r_merge=2.0, P_max=40.0):
    """Clone-permutation-invariant parent defect sites & overlap susceptibility."""
    Nc = len(clones_is)
    all_clus = []
    pair_d2 = []
    for a in range(Nc):
        for b in range(a + 1, Nc):
            dr = clones_is[b] - clones_is[a]
            dr -= dr.mean(axis=0, keepdims=True)
            d2 = np.sum(dr ** 2, axis=1)
            pair_d2.append(d2)
            cores = np.where(d2 > d_core ** 2)[0]
            for cl in find_clusters(ref, L, cores, r_link):
                c2 = d2[cl]
                P_cl = float((c2.sum() ** 2) / max(np.sum(c2 ** 2), 1e-30))
                if P_cl <= P_max:
                    im = cl[int(np.argmax(c2))]
                    diff = ref[cl] - ref[im]
                    diff -= L * np.round(diff / L)
                    cent = (ref[im] + ((c2 / max(c2.sum(), 1e-30))[:, None] * diff).sum(axis=0)) % L
                    all_clus.append(dict(members=set(cl), cent=cent, sum_d2=float(c2.sum())))
    if not all_clus:
        return None
    nC = len(all_clus)
    uf = list(range(nC))
    def fd(x):
        while uf[x] != x:
            uf[x] = uf[uf[x]]
            x = uf[x]
        return x
    for i in range(nC):
        for j in range(i + 1, nC):
            d = all_clus[i]["cent"] - all_clus[j]["cent"]
            d -= L * np.round(d / L)
            if (all_clus[i]["members"] & all_clus[j]["members"]) or np.dot(d, d) < r_merge ** 2:
                ri, rj = fd(i), fd(j)
                if ri != rj:
                    uf[ri] = rj
    gr = {}
    for i in range(nC):
        gr.setdefault(fd(i), []).append(all_clus[i])
    sites = []
    for g in gr.values():
        mem = sorted(set().union(*(c["members"] for c in g)))
        c0 = g[0]["cent"]
        ws = np.array([c["sum_d2"] for c in g])
        diffs = np.array([c["cent"] - c0 for c in g])
        diffs -= L * np.round(diffs / L)
        cent = (c0 + (ws[:, None] * diffs).sum(axis=0) / max(ws.sum(), 1e-30)) % L
        sites.append((mem, cent))
    nS = len(sites); nP = len(pair_d2)
    tau = np.zeros((nS, nP)); w_s = np.zeros(nS)
    for idx, (mem, _) in enumerate(sites):
        wv = []
        for p, d2 in enumerate(pair_d2):
            if np.max(d2[mem]) > d_core ** 2:
                tau[idx, p] = 1.0
                wv.append(float(np.sum(d2[mem])))
        w_s[idx] = float(np.mean(wv)) if wv else 0.0
    dtau = tau - tau.mean(axis=1, keepdims=True)
    cov = (dtau @ dtau.T) / nP
    vs = np.diag(cov)
    Mp = tau.sum(axis=0); Wp = (w_s[:, None] * tau).sum(axis=0)
    c_short, c_long, rho_long_sum, rho_long_cnt = 0.0, 0.0, 0.0, 0
    for i in range(nS):
        for j in range(i + 1, nS):
            d = sites[i][1] - sites[j][1]
            d -= L * np.round(d / L)
            R = math.sqrt(float(np.dot(d, d)))
            if R <= 4.0:
                c_short += 2.0 * cov[i, j]
            else:
                c_long += 2.0 * cov[i, j]
                if vs[i] > 1e-12 and vs[j] > 1e-12:
                    rho_long_sum += cov[i, j] / math.sqrt(vs[i] * vs[j])
                    rho_long_cnt += 1
    # Lowest k-shell S_site(k_min) (6 wavevectors along +-x, +-y, +-z; 3 independent)
    k1 = 2.0 * math.pi / L
    sk_num = 0.0
    for axis in range(3):
        ph = k1 * np.array([st[1][axis] for st in sites])
        ck, sk = np.cos(ph), np.sin(ph)
        re = ck @ dtau; im = sk @ dtau
        sk_num += float(np.mean(re ** 2 + im ** 2))
    sk_num /= 3.0
    return dict(
        nSites=nS, mean_M=float(Mp.mean()), var_M=float(Mp.var()), v_diag=float(vs.sum()),
        var_W=float(Wp.var()), vW_diag=float(np.sum((w_s ** 2) * vs)),
        c_short=float(c_short), c_long=float(c_long),
        rho_long_sum=float(rho_long_sum), rho_long_cnt=int(rho_long_cnt),
        sk_kmin_num=float(sk_num),
    )


def compute_chi_pairs(Om, Vm, Nkm):
    Om, Vm, Nkm = np.asarray(Om), np.asarray(Vm), np.asarray(Nkm)
    Os = Om.mean(axis=1)
    O2s = (Om ** 2).mean(axis=1)
    oi2 = (Vm + Om ** 2).mean(axis=1)
    mO = Os.mean()
    den = max(float(oi2.mean() - mO ** 2), 1e-18)
    tot = float(Nkm.mean() * (O2s.mean() - mO ** 2) / den)
    th = float(Nkm.mean() * (O2s.mean() - np.mean(Os ** 2)) / den)
    return tot, th


def run_force_balance_audit(samples, hess_cache):
    """Part A (Point 2): Compare force residuals of real IS diffs vs non-force-balanced plane wave."""
    N = samples[0]["N"]; Nc = samples[0]["Nc"]; L = samples[0]["L"]
    real_Hbar_far, real_HA_far, real_exact_far, real_Hbar_M = [], [], [], []
    pw_Hbar_far, pw_HA_far, pw_exact_far = [], [], []
    alg_id_err = []

    for si, s in enumerate(samples):
        ref = s["ref"]
        mode = np.zeros((N, 3))
        mode[:, 0] = math.sqrt(2.0) * np.cos(2.0 * math.pi * ref[:, 1] / L)
        mode -= mode.mean(axis=0, keepdims=True)
        mode /= math.sqrt(np.mean(np.sum(mode ** 2, axis=1)))
        w = 0.004 * mode
        for a in range(Nc):
            fa_exact = compute_exact_forces(s["clones_is"][a], s["sig"], L, "IPL12")
            fpw_exact = compute_exact_forces(s["clones_is"][a] + w, s["sig"], L, "IPL12")
            for b in range(a + 1, Nc):
                dr_is = s["clones_is"][b] - s["clones_is"][a]
                dr_is -= dr_is.mean(axis=0, keepdims=True)
                d2_is = np.sum(dr_is ** 2, axis=1)
                if d2_is.mean() < 1e-8:
                    continue
                cores = np.where(d2_is > 0.05 ** 2)[0]
                if len(cores) > 0:
                    diff = ref[:, None, :] - ref[cores][None, :, :]
                    diff -= L * np.round(diff / L)
                    far = np.min(np.sum(diff ** 2, axis=2), axis=1) > 3.0 ** 2
                else:
                    far = np.ones(N, dtype=bool)
                if far.sum() < 10:
                    continue
                hA, hB = hess_cache[si][a], hess_cache[si][b]
                f_real_mid = 0.5 * (hess_matvec(dr_is, N, *hA) + hess_matvec(dr_is, N, *hB))
                f_real_A = hess_matvec(dr_is, N, *hA)
                fb_exact = compute_exact_forces(s["clones_is"][b], s["sig"], L, "IPL12")
                f_pw_mid = 0.5 * (hess_matvec(w, N, *hA) + hess_matvec(w, N, *hB))
                f_pw_A = hess_matvec(w, N, *hA)

                real_Hbar_far.append(float(np.sqrt(np.mean(np.sum(f_real_mid[far] ** 2, axis=1)))))
                real_HA_far.append(float(np.sqrt(np.mean(np.sum(f_real_A[far] ** 2, axis=1)))))
                real_exact_far.append(float(np.sqrt(np.mean(np.sum((fb_exact[far] - fa_exact[far]) ** 2, axis=1)))))
                pw_Hbar_far.append(float(np.sqrt(np.mean(np.sum(f_pw_mid[far] ** 2, axis=1)))))
                pw_HA_far.append(float(np.sqrt(np.mean(np.sum(f_pw_A[far] ** 2, axis=1)))))
                pw_exact_far.append(float(np.sqrt(np.mean(np.sum((fpw_exact[far] - fa_exact[far]) ** 2, axis=1)))))

                # Verify exact algebraic identity H_MM (dr_M - u_el_M) = (H_bar * dr)_M on 1-hop matrix M
                seed = np.zeros(N, dtype=bool); seed[cores] = True
                cmask = seed.copy()
                for ii, jj, *_ in (hA, hB):
                    mm = seed[ii] | seed[jj]
                    cmask[ii[mm]] = True; cmask[jj[mm]] = True
                u_el = solve_linear_elastic_sym(N, hA, hB, cmask, dr_is, maxiter=500, tol=1e-7)
                res_M = np.zeros((N, 3))
                res_M[~cmask] = (dr_is - u_el)[~cmask]
                lhs = 0.5 * (hess_matvec(res_M, N, *hA) + hess_matvec(res_M, N, *hB))
                rel_err = float(np.linalg.norm((lhs - f_real_mid)[~cmask]) / max(np.linalg.norm(f_real_mid[~cmask]), 1e-18))
                alg_id_err.append(rel_err)
                real_Hbar_M.append(float(np.sqrt(np.mean(np.sum(f_real_mid[~cmask] ** 2, axis=1)))))

    return dict(
        n_diff_IS_pairs=len(real_Hbar_far),
        real_exact_force_diff_rms_far=float(np.mean(real_exact_far)),
        pw_0004_exact_force_diff_rms_far=float(np.mean(pw_exact_far)),
        real_Hbar_rms_far_mean=float(np.mean(real_Hbar_far)),
        real_Hbar_rms_far_med=float(np.median(real_Hbar_far)),
        real_Hbar_rms_M_mean=float(np.mean(real_Hbar_M)),
        pw_0004_Hbar_rms_far_mean=float(np.mean(pw_Hbar_far)),
        pw_0004_Hbar_rms_far_med=float(np.median(pw_Hbar_far)),
        ratio_Hbar_mean=float(np.mean(pw_Hbar_far) / np.mean(real_Hbar_far)),
        ratio_Hbar_med=float(np.median(pw_Hbar_far) / np.median(real_Hbar_far)),
        real_HA_rms_far_mean=float(np.mean(real_HA_far)),
        real_HA_rms_far_med=float(np.median(real_HA_far)),
        pw_0004_HA_rms_far_mean=float(np.mean(pw_HA_far)),
        ratio_HA_mean=float(np.mean(pw_HA_far) / np.mean(real_HA_far)),
        ratio_HA_med=float(np.median(pw_HA_far) / np.median(real_HA_far)),
        algebraic_identity_max_rel_err=float(np.max(alg_id_err)),
    )


def run_synthetic_cluster_benchmark(samples, hess_cache):
    """Part B (Point 1): Force-balanced localized defects (P<=40) flipping independently vs coherently."""
    N = samples[0]["N"]; Nc = samples[0]["Nc"]; L = samples[0]["L"]; Dref = samples[0]["Dref"]
    two_aT2 = 2.0 * 2.25 * Dref
    rng = np.random.default_rng(20261231)

    # Construct K=4 well-separated (>4.2 sigma) exact force-balanced localized defects per parent,
    # verifying each individual defect forms strictly ONE compact cluster (P_clus <= 15) with no satellite splitting!
    dsets = []
    for si, s in enumerate(samples):
        ref = s["ref"]; h0 = hess_cache[si][0]
        adj = [[] for _ in range(N)]
        for u, v in zip(h0[0], h0[1]):
            adj[u].append(v); adj[v].append(u)
        centers = []
        fields = []
        for c in rng.permutation(N):
            if not adj[c]:
                continue
            if not all(np.linalg.norm((ref[c] - ref[p]) - L * np.round((ref[c] - ref[p]) / L)) > 4.2 for p in centers):
                continue
            nb = adj[c][0]
            dr = ref[nb] - ref[c]; dr -= L * np.round(dr / L); dr /= np.linalg.norm(dr)
            perp = np.cross(dr, np.array([1.0, 0.0, 0.0]))
            if np.linalg.norm(perp) < 0.1:
                perp = np.cross(dr, np.array([0.0, 1.0, 0.0]))
            perp /= np.linalg.norm(perp)
            u_core = np.zeros((N, 3))
            u_core[c] = 0.095 * perp + 0.03 * dr
            u_core[nb] = -0.095 * perp - 0.03 * dr
            seed = np.zeros(N, dtype=bool); seed[c] = True; seed[nb] = True
            u_el = solve_linear_elastic_sym(N, h0, h0, seed, u_core, maxiter=1000, tol=1e-9)
            u_el -= u_el.mean(axis=0, keepdims=True)
            d2 = np.sum(u_el ** 2, axis=1)
            cores = np.where(d2 > 0.05 ** 2)[0]
            clus = find_clusters(ref, L, cores, 1.6)
            if len(clus) != 1:
                continue
            c2 = d2[clus[0]]
            P_cl = float((c2.sum() ** 2) / max(np.sum(c2 ** 2), 1e-30))
            if P_cl > 15.0:
                continue
            centers.append(int(c))
            fields.append(u_el)
            if len(centers) == 4:
                break
        dsets.append(fields)

    # Evaluate 4 correlation regimes across 5 independent state-assignment trials (20 effective parents)
    regimes = ["independent_D1", "domains_D2", "coherent_ferro_D4", "coherent_spinglass_D4"]
    n_trials = 5
    out = {}
    for reg in regimes:
        O_un, V_un, Nk_un = [], [], []
        O_el, V_el, Nk_el = [], [], []
        O_vb, V_vb, Nk_vb = [], [], []
        sk_el_list = []
        vM_tot, mM_tot, vD_tot, vW_tot, vWD_tot, c_sh_tot, c_lg_tot, rl_s, rl_c, sk_site_num = (
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0.0
        )
        for tr in range(n_trials):
            for si, s in enumerate(samples):
                ref = s["ref"]; act = (s["is_large"] == 1); h0 = hess_cache[si][0]
                fields = dsets[si]; K = len(fields)
                if reg == "independent_D1":
                    states = rng.integers(0, 2, size=(Nc, K))
                    # Ensure at least one active defect per trial-parent
                    if np.all(states == states[0:1, :]):
                        states[0, 0] = 1 - states[0, 0]
                elif reg == "domains_D2":
                    g1 = np.array([0, 0, 0, 1, 1, 1]); rng.shuffle(g1)
                    g2 = np.array([0, 0, 0, 1, 1, 1]); rng.shuffle(g2)
                    states = np.column_stack([g1, g1, g2, g2])
                elif reg == "coherent_ferro_D4":
                    g = np.array([0, 0, 0, 1, 1, 1]); rng.shuffle(g)
                    states = np.repeat(g[:, None], K, axis=1)
                else:  # frustrated spin-glass: half follow g, half follow 1-g!
                    g = np.array([0, 0, 0, 1, 1, 1]); rng.shuffle(g)
                    states = np.column_stack([g, 1 - g, g, 1 - g])

                syn_is, syn_th = [], []
                for c in range(Nc):
                    vib_c = s["clones"][c] - s["clones_is"][c]
                    disp = np.zeros((N, 3))
                    for k in range(K):
                        if states[c, k]:
                            disp += fields[k]
                    syn_is.append(s["clones_is"][0] + disp)
                    syn_th.append(s["clones_is"][0] + disp + vib_c)

                st = symmetric_site_stats(ref, L, syn_is, d_core=0.05, r_link=1.6, r_merge=2.0, P_max=40.0)
                if st:
                    vM_tot += st["var_M"]; mM_tot += st["mean_M"]; vD_tot += st["v_diag"]
                    vW_tot += st["var_W"]; vWD_tot += st["vW_diag"]
                    c_sh_tot += st["c_short"]; c_lg_tot += st["c_long"]
                    rl_s += st["rho_long_sum"]; rl_c += st["rho_long_cnt"]
                    sk_site_num += st["sk_kmin_num"]

                # Compute unmasked, vib, and elsub ONLY on first 2 trials to keep runtime fast (~20s)
                if tr < 2:
                    ou, vu, nku, oe, ve, nke, ov, vv, nkv = [], [], [], [], [], [], [], [], []
                    k1 = 2.0 * math.pi / L
                    for a in range(Nc):
                        for b in range(a + 1, Nc):
                            dr_is = syn_is[b] - syn_is[a]; dr_is -= dr_is.mean(axis=0, keepdims=True)
                            dr_th = syn_th[b] - syn_th[a]; dr_th -= dr_th.mean(axis=0, keepdims=True)
                            dr_vb = dr_th - dr_is
                            q_un = np.exp(-np.sum(dr_th ** 2, axis=1) / two_aT2)
                            q_vb = np.exp(-np.sum(dr_vb ** 2, axis=1) / two_aT2)
                            ou.append(q_un[act].mean()); vu.append(q_un[act].var()); nku.append(int(act.sum()))
                            ov.append(q_vb[act].mean()); vv.append(q_vb[act].var()); nkv.append(int(act.sum()))

                            d2_is = np.sum(dr_is ** 2, axis=1)
                            cores = np.where(d2_is > 0.05 ** 2)[0]
                            loc_idx = []
                            for cl in find_clusters(ref, L, cores, 1.6):
                                c2 = d2_is[cl]
                                if (c2.sum() ** 2) / max(np.sum(c2 ** 2), 1e-30) <= 40.0:
                                    loc_idx.extend(cl)
                            seed = np.zeros(N, dtype=bool); seed[loc_idx] = True
                            cmask = seed.copy()
                            mm = seed[h0[0]] | seed[h0[1]]
                            cmask[h0[0][mm]] = True; cmask[h0[1][mm]] = True
                            if np.any(cmask) and np.sum(~cmask) > 10:
                                u_el = solve_linear_elastic_sym(N, h0, h0, cmask, dr_is, maxiter=500, tol=1e-6)
                                u_el -= u_el.mean(axis=0, keepdims=True)
                            else:
                                u_el = np.zeros((N, 3))
                            dr_rem = dr_th - u_el; dr_rem -= dr_rem.mean(axis=0, keepdims=True)
                            keep = act & (~cmask)
                            q_el = np.exp(-np.sum(dr_rem ** 2, axis=1) / two_aT2)
                            mq = float(q_el[keep].mean()); vq = float(q_el[keep].var()); nk = int(keep.sum())
                            oe.append(mq); ve.append(vq); nke.append(nk)
                            if b == a + 1 and (a % 2 == 0) and vq > 1e-18:
                                dq = q_el[keep] - mq
                                rk = ref[keep]
                                s_acc = 0.0
                                for ax in range(3):
                                    ck = np.cos(k1 * rk[:, ax]); sk = np.sin(k1 * rk[:, ax])
                                    rq = float(np.dot(dq, ck)); iq = float(np.dot(dq, sk))
                                    rm = float(np.sum(ck)); im = float(np.sum(sk))
                                    smask = (rm * rm + im * im) / nk
                                    den = nk * vq * (nk / (nk - 1.0)) * max(0.1, 1.0 - smask / nk)
                                    s_acc += (rq * rq + iq * iq) / den
                                sk_el_list.append(s_acc / 3.0)
                    O_un.append(ou); V_un.append(vu); Nk_un.append(nku)
                    O_el.append(oe); V_el.append(ve); Nk_el.append(nke)
                    O_vb.append(ov); V_vb.append(vv); Nk_vb.append(nkv)

        un_tot, un_th = compute_chi_pairs(O_un, V_un, Nk_un)
        el_tot, el_th = compute_chi_pairs(O_el, V_el, Nk_el)
        vb_tot, vb_th = compute_chi_pairs(O_vb, V_vb, Nk_vb)
        out[reg] = dict(
            chi_unmask_tot=un_tot, chi_unmask_th=un_th,
            chi_elsub_tot=el_tot, chi_elsub_th=el_th,
            Sk_elsub_kmin=float(np.mean(sk_el_list)),
            chi_vib_tot=vb_tot,
            Fano_in=float(vM_tot / max(mM_tot, 1e-18)),
            chi_site_th=float(vM_tot / max(vD_tot, 1e-18)),
            chi_site_w=float(vW_tot / max(vWD_tot, 1e-24)),
            dchi_site_long=float(c_lg_tot / max(vD_tot, 1e-18)),
            C_site_rho_long=float(rl_s / max(rl_c, 1)),
            S_site_kmin=float(sk_site_num / max(vD_tot, 1e-18)),
        )
    return out


def run_resolution_limits(base_data_dir):
    """Part C (Point 1): Exact Monte Carlo null & statistical power curves calibrated to observed (N, Ns, K_s, p)."""
    rng = np.random.default_rng(202612310)
    Nc = 6
    pairs = [(a, b) for a in range(Nc) for b in range(a + 1, Nc)]
    a_idx = np.array([x[0] for x in pairs]); b_idx = np.array([x[1] for x in pairs])

    # Load observed site counts & excitation probabilities from matched IPL12 IS CSVs (if updated)
    cfg_specs = [
        (500, 20, 2, 0.30),
        (1000, 16, 4, 0.30),
        (2000, 10, 9, 0.30),
        (4000, 8, 16, 0.30),
        (8000, 4, 30, 0.30),
    ]
    calibrated = []
    for N, Ns, K_def, p_def in cfg_specs:
        fn = os.path.join(base_data_dir, f"fss_matched_ipl_Tg0070_N{N}_IS.csv")
        K_use, p_use = K_def, p_def
        if os.path.exists(fn):
            df = pd.read_csv(fn)
            row = df[np.isclose(df["T"], 1e-4)].iloc[0]
            if "sym_nsites" in df.columns and row["sym_nsites"] > 0:
                K_use = max(1, int(round(float(row["sym_nsites"]))))
                f_pair = float(row["sym_M_mean"]) / max(float(row["sym_nsites"]), 1e-9)
                # For binary TLS, E[tau] = 2 p (1 - p) -> solve p = 0.5*(1 - sqrt(max(0, 1 - 2 f)))
                p_use = float(0.5 * (1.0 - math.sqrt(max(0.0, 1.0 - 2.0 * min(f_pair, 0.499)))))
                p_use = min(max(p_use, 0.10), 0.50)
        calibrated.append((N, Ns, K_use, p_use))

    def mc_sim(K, Ns, p, D_corr=1, f_global=0.0, ntrials=2500):
        fanos, chis = [], []
        for _ in range(ntrials):
            vM_s, mM_s, vD_s = 0.0, 0.0, 0.0
            for _s in range(Ns):
                if f_global > 0.0:
                    Kg = max(1, int(round(K * f_global)))
                    Ki = max(0, K - Kg)
                    g = rng.binomial(1, p, size=(Nc, 1))
                    st = np.hstack([np.repeat(g, Kg, axis=1), rng.binomial(1, p, size=(Nc, Ki))]) if Ki > 0 else np.repeat(g, Kg, axis=1)
                elif D_corr > 1:
                    nblk = max(1, (K + D_corr - 1) // D_corr)
                    blk = rng.binomial(1, p, size=(Nc, nblk))
                    st = np.repeat(blk, D_corr, axis=1)[:, :K]
                else:
                    st = rng.binomial(1, p, size=(Nc, K))
                tau = (st[a_idx, :] != st[b_idx, :]).T.astype(float)
                act = tau.sum(axis=1) > 0
                if not np.any(act):
                    continue
                tau = tau[act]
                Mp = tau.sum(axis=0)
                vM_s += float(Mp.var()); mM_s += float(Mp.mean()); vD_s += float(tau.var(axis=1).sum())
            if mM_s > 0 and vD_s > 0:
                fanos.append(vM_s / mM_s); chis.append(vM_s / vD_s)
        fanos = np.array(fanos); chis = np.array(chis)
        return dict(
            fano_mean=float(fanos.mean()), fano_sd=float(fanos.std()), fano_q95=float(np.quantile(fanos, 0.95)),
            chi_mean=float(chis.mean()), chi_sd=float(chis.std()), chi_q95=float(np.quantile(chis, 0.95)),
            chi_q05=float(np.quantile(chis, 0.05)),
        )

    res_null = {}
    for N, Ns, K, p in calibrated:
        res_null[str(N)] = dict(N=N, Ns=Ns, K_cal=K, p_cal=round(p, 3), **mc_sim(K, Ns, p, 1, 0.0))

    # Power curves at N=4000 and N=8000 for domain size D_corr and global fraction f_global
    power_curves = {}
    for N, Ns, K, p in calibrated:
        if N not in (4000, 8000):
            continue
        dom_scan = []
        for D in [1, 2, 3, 4, 5, 6]:
            dom_scan.append(dict(D_corr=D, **mc_sim(K, Ns, p, D_corr=D, f_global=0.0, ntrials=2000)))
        glob_scan = []
        for fg in [0.0, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.75, 1.0]:
            glob_scan.append(dict(f_global=fg, **mc_sim(K, Ns, p, D_corr=1, f_global=fg, ntrials=2000)))
        power_curves[str(N)] = dict(K_cal=K, p_cal=round(p, 3), Ns=Ns, domain_scan=dom_scan, global_scan=glob_scan)

    return dict(null_by_N=res_null, power_curves=power_curves)


def main():
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    data_dir = os.path.join(base, "data")
    files = sorted(glob.glob(os.path.join(data_dir, "fss_matched_ipl_Tg0070_N1000_raw_s*.bin")))
    samples = [load_raw(f) for f in files]
    N = samples[0]["N"]; Nc = samples[0]["Nc"]; L = samples[0]["L"]
    hess_cache = [[build_pairs_and_forces(s["clones_is"][c], s["sig"], L, "IPL12")[0] for c in range(Nc)] for s in samples]

    print("=== [Part A] Force-Balance Audit (Review Point 2) ===")
    fb = run_force_balance_audit(samples, hess_cache)
    print(f"  Real IS diffs ({fb['n_diff_IS_pairs']} pairs, r > 3 sigma from cores):")
    print(f"    Exact |F(R^B)-F(R^A)|_rms : {fb['real_exact_force_diff_rms_far']:.3e}  vs plane wave (0.004): {fb['pw_0004_exact_force_diff_rms_far']:.3e}")
    print(f"    Midpoint |H_bar*dr|_rms   : mean={fb['real_Hbar_rms_far_mean']:.3e} (med={fb['real_Hbar_rms_far_med']:.3e})  vs plane wave: {fb['pw_0004_Hbar_rms_far_mean']:.3e} ({fb['ratio_Hbar_mean']:.1f}x mean, {fb['ratio_Hbar_med']:.1f}x med)")
    print(f"    One-sided |H_A*dr|_rms    : mean={fb['real_HA_rms_far_mean']:.3e} (med={fb['real_HA_rms_far_med']:.3e})  vs plane wave: {fb['pw_0004_HA_rms_far_mean']:.3e} ({fb['ratio_HA_mean']:.1f}x mean, {fb['ratio_HA_med']:.1f}x med)")
    print(f"    Algebraic identity H_MM*(dr-u_el) == (H_bar*dr)_M max rel err: {fb['algebraic_identity_max_rel_err']:.2e}")

    print("\n=== [Part B] Synthetic Force-Balanced Correlated vs Independent Localized Defects (Review Point 1) ===")
    syn = run_synthetic_cluster_benchmark(samples, hess_cache)
    print(f"  {'Regime':22s} | {'unmask':>7s} | {'elsub':>6s} | {'Sk_el':>6s} | {'vib':>5s} | {'Fano_in':>7s} | {'chi_site':>8s} | {'chi_w':>6s} | {'dchi_lg':>7s} | {'C_lg':>6s} | {'S_site':>6s}")
    for reg, v in syn.items():
        print(f"  {reg:22s} | {v['chi_unmask_tot']:7.1f} | {v['chi_elsub_tot']:6.2f} | {v['Sk_elsub_kmin']:6.2f} | {v['chi_vib_tot']:5.2f} | "
              f"{v['Fano_in']:7.2f} | {v['chi_site_th']:8.2f} | {v['chi_site_w']:6.2f} | {v['dchi_site_long']:+7.2f} | {v['C_site_rho_long']:+6.2f} | {v['S_site_kmin']:6.2f}")

    print("\n=== [Part C] Exact Finite-(Ns, Nc=6) Monte Carlo Null & Resolution Limits ===")
    rl = run_resolution_limits(data_dir)
    for N_s, v in rl["null_by_N"].items():
        print(f"  N={N_s:>4s} (Ns={v['Ns']:2d}, K={v['K_cal']:2d}, p={v['p_cal']:.2f}): "
              f"indep Fano_in={v['fano_mean']:.3f}±{v['fano_sd']:.3f} (95%={v['fano_q95']:.3f}) | "
              f"chi_site={v['chi_mean']:.3f}±{v['chi_sd']:.3f} (95%={v['chi_q95']:.3f})")
    for N_s in ("4000", "8000"):
        pc = rl["power_curves"][N_s]
        print(f"  Power at N={N_s} (Ns={pc['Ns']}, K={pc['K_cal']}):")
        print("    Domains: " + ", ".join(f"D={d['D_corr']}: chi={d['chi_mean']:.2f}±{d['chi_sd']:.2f} (q05={d['chi_q05']:.2f})" for d in pc["domain_scan"]))
        print("    Global : " + ", ".join(f"f={g['f_global']:.2f}: chi={g['chi_mean']:.2f}±{g['chi_sd']:.2f} (q05={g['chi_q05']:.2f})" for g in pc["global_scan"]))

    out = dict(force_balance_audit=fb, synthetic_cluster_benchmark=syn, resolution_limits=rl)
    out_path = os.path.join(data_dir, "cluster_correlation_benchmark.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
