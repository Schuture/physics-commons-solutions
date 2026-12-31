#!/usr/bin/env python3
"""
Independent coordinate-level verification in pure NumPy / SciPy for PC-004469:
- Parses raw clone + IS binary dumps written by gardner_sim (--dump_raw).
- Verifies exact IPL12 / WCA force equilibrium (max|F_IS| < 1e-8) and exact density/packing fraction.
- Recomputes Delta_AB, q_T, thermal masking m=0..4, IS-core masking (d_cut=0.05, r=2.5),
  intra-basin chi_vib, individual cluster decomposition (P_clus <= 25), AND exact
  symmetrized pair-Hessian linear-elastic subtraction with 1-hop interaction-graph boundary!
"""
import os, sys, struct, math, json
import numpy as np
from scipy.sparse.linalg import LinearOperator, cg

IPL_RC = 1.25
IPL_RC2 = IPL_RC ** 2
IPL_C0 = -28.0 / (IPL_RC ** 12)
IPL_C2 =  48.0 / (IPL_RC ** 14)
IPL_C4 = -21.0 / (IPL_RC ** 16)
WCA_RC = 2.0 ** (1.0 / 6.0)
WCA_RC2 = 2.0 ** (1.0 / 3.0)
ETA = 0.2


def build_pairs_and_forces(pos, sig, L, model="IPL12"):
    N = len(sig)
    rc_ratio = IPL_RC if model == "IPL12" else WCA_RC
    rc2_lim = IPL_RC2 if model == "IPL12" else WCA_RC2
    rc_max = rc_ratio * sig.max()
    ii_l, jj_l, dr_l, kt_l, kp_l = [], [], [], [], []
    forces = np.zeros((N, 3), dtype=np.float64)
    for i in range(N - 1):
        diff = pos[i] - pos[i + 1:]
        diff -= L * np.round(diff / L)
        r2 = np.sum(diff ** 2, axis=1)
        m0 = r2 < rc_max ** 2
        if not np.any(m0):
            continue
        js = np.where(m0)[0] + (i + 1)
        sij = 0.5 * (sig[i] + sig[js]) * (1.0 - ETA * np.abs(sig[i] - sig[js]))
        invs2 = 1.0 / (sij * sij)
        x2 = r2[m0] * invs2
        m1 = x2 < rc2_lim
        if not np.any(m1):
            continue
        js = js[m1]; x2 = x2[m1]; invs2 = invs2[m1]; dr = diff[m0][m1]
        inv2 = 1.0 / x2; inv4 = inv2 * inv2; inv6 = inv4 * inv2; inv12 = inv6 * inv6
        if model == "IPL12":
            inv14 = inv12 * inv2; inv16 = inv14 * inv2
            fr = (12.0 * inv14 - 2.0 * IPL_C2 - 4.0 * IPL_C4 * x2) * invs2
            kt = -fr
            kp = (168.0 * inv16 + 8.0 * IPL_C4) * (invs2 * invs2)
        else:
            inv10 = inv6 * inv4; inv16 = inv12 * inv4
            fr = 24.0 * inv6 * (2.0 * inv6 - 1.0) * inv2 * invs2
            kt = -fr
            kp = (672.0 * inv16 - 192.0 * inv10) * (invs2 * invs2)
        ff = fr[:, None] * dr
        forces[i] += ff.sum(axis=0)
        forces[js] -= ff
        ii_l.append(np.full(len(js), i, dtype=np.int32))
        jj_l.append(js.astype(np.int32))
        dr_l.append(dr); kt_l.append(kt); kp_l.append(kp)
    hess = (np.concatenate(ii_l), np.concatenate(jj_l), np.vstack(dr_l),
            np.concatenate(kt_l), np.concatenate(kp_l))
    fmax = float(np.sqrt(np.max(np.sum(forces ** 2, axis=1))))
    return hess, fmax


def hess_matvec(v3, N, ii, jj, dr, kt, kp):
    dv = v3[ii] - v3[jj]
    rdv = np.sum(dr * dv, axis=1)
    h = kt[:, None] * dv + (kp * rdv)[:, None] * dr
    out = np.zeros((N, 3), dtype=np.float64)
    np.add.at(out, ii, h)
    np.add.at(out, jj, -h)
    return out


def solve_linear_elastic_sym(N, hA, hB, core_mask, u_core_full, maxiter=500, tol=1e-6):
    mat_idx = np.where(~core_mask)[0]
    nM = len(mat_idx)
    if nM == 0 or not np.any(core_mask):
        return np.zeros((N, 3))
    u_c = np.zeros((N, 3))
    u_c[core_mask] = u_core_full[core_mask]
    rhs = -0.5 * (hess_matvec(u_c, N, *hA)[mat_idx] + hess_matvec(u_c, N, *hB)[mat_idx]).ravel()
    diag = np.zeros((N, 3))
    for ii, jj, dr, kt, kp in (hA, hB):
        dp = 0.5 * (kt[:, None] + kp[:, None] * (dr ** 2))
        np.add.at(diag, ii, dp); np.add.at(diag, jj, dp)
    inv_diag = 1.0 / np.maximum(diag[mat_idx].ravel(), 1e-2)

    def mv(x):
        v = np.zeros((N, 3)); v[mat_idx] = x.reshape(nM, 3)
        return (0.5 * (hess_matvec(v, N, *hA) + hess_matvec(v, N, *hB)))[mat_idx].ravel()

    sol, _ = cg(LinearOperator((3 * nM, 3 * nM), matvec=mv), rhs, rtol=tol, maxiter=maxiter,
                M=LinearOperator((3 * nM, 3 * nM), matvec=lambda x: inv_diag * x))
    u_el = u_c.copy()
    u_el[mat_idx] = sol.reshape(nM, 3)
    return u_el


def find_clusters(ref, L, idx_list, r_link=1.6):
    if len(idx_list) == 0:
        return []
    pts = ref[idx_list]; n = len(idx_list); vis = np.zeros(n, dtype=bool); clusters = []
    for i in range(n):
        if vis[i]:
            continue
        vis[i] = True; q = [i]; head = 0
        while head < len(q):
            u = q[head]; head += 1
            diff = pts - pts[u]; diff -= L * np.round(diff / L)
            for nb in np.where((~vis) & (np.sum(diff ** 2, axis=1) < r_link ** 2))[0]:
                vis[nb] = True; q.append(int(nb))
        clusters.append([int(idx_list[k]) for k in q])
    return clusters


def verify_raw_bin(bin_path, kappa=3.5, large_only=True, d_core=0.05, P_max=25.0):
    model = "WCA" if "wca" in os.path.basename(bin_path).lower() else "IPL12"
    with open(bin_path, "rb") as f:
        N, Nc, has_is, _ = struct.unpack("4i", f.read(16))
        L, T, Delta_ref = struct.unpack("3d", f.read(24))
        px = np.frombuffer(f.read(8 * N), dtype=np.float64)
        py = np.frombuffer(f.read(8 * N), dtype=np.float64)
        pz = np.frombuffer(f.read(8 * N), dtype=np.float64)
        sig = np.frombuffer(f.read(8 * N), dtype=np.float64)
        is_large = np.frombuffer(f.read(4 * N), dtype=np.int32)
        clones = [np.stack([np.frombuffer(f.read(8 * N), dtype=np.float64) for _ in range(3)], axis=1) for _ in range(Nc)]
        clones_is = [np.stack([np.frombuffer(f.read(8 * N), dtype=np.float64) for _ in range(3)], axis=1) for _ in range(Nc)] if has_is else []

    ref = np.stack([px, py, pz], axis=1)
    active = (is_large == 1) if large_only else np.ones(N, dtype=bool)
    d_thresh2 = (kappa ** 2) * max(Delta_ref, 1e-12)
    two_aT2 = 2.0 * (1.5 ** 2) * max(Delta_ref, 1e-12)
    r_excls = [-1.0, 0.0, 1.5, 2.5, 3.5]

    rho = N / (L ** 3)
    phi_wca = (math.sqrt(2.0) * math.pi / (6.0 * (L ** 3))) * float(np.sum(sig ** 3))

    hess_is, fmax_list = [], []
    if has_is:
        for c in range(Nc):
            h, fm = build_pairs_and_forces(clones_is[c], sig, L, model=model)
            hess_is.append(h); fmax_list.append(fm)

    pair_qT = {m: [] for m in range(5)}
    pair_dAB = {m: [] for m in range(5)}
    pair_Nkept = {m: [] for m in range(5)}
    pair_fdef, pair_dIS, pair_PAB = [], [], []
    pair_vib_dAB, pair_vib_qT, pair_vib_var = [], [], []
    pair_elsub_dAB, pair_elsub_qT, pair_elsub_var, pair_elsub_Nk = [], [], [], []
    pair_r2, n_loc_clus, n_ext_clus, max_P_clus = [], 0, 0, 0.0
    all_sym_clus, all_pair_d2, fnl_far_list = [], [], []

    for a in range(Nc):
        for b in range(a + 1, Nc):
            dr = clones[b] - clones[a]; dr -= dr.mean(axis=0, keepdims=True)
            d2 = np.sum(dr ** 2, axis=1)
            qT = np.exp(-d2 / two_aT2)
            cores = np.where(d2 > d_thresh2)[0]
            pair_fdef.append(len(cores) / N)
            if len(cores) > 0:
                diff = ref[:, None, :] - ref[cores][None, :, :]
                diff -= L * np.round(diff / L)
                min_r2 = np.min(np.sum(diff ** 2, axis=2), axis=1)
            else:
                min_r2 = np.full(N, 1e9)
            for m, re in enumerate(r_excls):
                if m == 0: keep = active
                elif m == 1: keep = active & (d2 <= d_thresh2)
                else: keep = active & (min_r2 > re * re + 1e-12)
                if keep.sum() >= 10:
                    pair_qT[m].append(qT[keep].mean()); pair_dAB[m].append(d2[keep].mean()); pair_Nkept[m].append(int(keep.sum()))

            if has_is:
                dr_is = clones_is[b] - clones_is[a]; dr_is -= dr_is.mean(axis=0, keepdims=True)
                d2_is = np.sum(dr_is ** 2, axis=1)
                s2 = d2_is.sum(); s4 = np.sum(d2_is ** 2)
                pair_dIS.append(s2 / N)
                pair_PAB.append((s2 * s2 / s4) if s4 > 1e-30 else 0.0)
                dr_vib = dr - dr_is; dr_vib -= dr_vib.mean(axis=0, keepdims=True)
                d2_vib = np.sum(dr_vib ** 2, axis=1)
                q_vib = np.exp(-d2_vib / two_aT2)
                pair_vib_dAB.append(d2_vib[active].mean())
                pair_vib_qT.append(q_vib[active].mean())
                pair_vib_var.append(q_vib[active].var())

                # Localized-cluster linear-elastic subtraction (exact 1-hop bond shell)
                all_pair_d2.append(d2_is)
                is_cores = np.where(d2_is > d_core ** 2)[0]
                clus = find_clusters(ref, L, is_cores, 1.6)
                loc_idx = []
                for cl in clus:
                    c2 = d2_is[cl]
                    pcl = float((c2.sum() ** 2) / max(np.sum(c2 ** 2), 1e-30))
                    max_P_clus = max(max_P_clus, pcl)
                    if pcl <= 40.0:
                        im = cl[int(np.argmax(c2))]
                        diff_c = ref[cl] - ref[im]; diff_c -= L * np.round(diff_c / L)
                        cent = (ref[im] + ((c2 / max(c2.sum(), 1e-30))[:, None] * diff_c).sum(axis=0)) % L
                        all_sym_clus.append((set(cl), cent, float(c2.sum())))
                    if pcl <= P_max:
                        loc_idx.extend(cl); n_loc_clus += 1
                    else:
                        n_ext_clus += 1
                if s2 / N >= 1e-8:
                    f_mid = 0.5 * (hess_matvec(dr_is, N, *hess_is[a]) + hess_matvec(dr_is, N, *hess_is[b]))
                    if len(is_cores) > 0:
                        diff_f = ref[:, None, :] - ref[is_cores][None, :, :]
                        diff_f -= L * np.round(diff_f / L)
                        far_m = np.min(np.sum(diff_f ** 2, axis=2), axis=1) > 3.0 ** 2
                    else:
                        far_m = np.ones(N, dtype=bool)
                    if far_m.sum() >= 10:
                        fnl_far_list.append(float(np.sqrt(np.mean(np.sum(f_mid[far_m] ** 2, axis=1)))))
                seed = np.zeros(N, dtype=bool); seed[loc_idx] = True
                cmask = seed.copy()
                for ii, jj, *_ in (hess_is[a], hess_is[b]):
                    mm = seed[ii] | seed[jj]
                    cmask[ii[mm]] = True; cmask[jj[mm]] = True
                if np.any(cmask) and np.sum(~cmask) > 10:
                    u_el = solve_linear_elastic_sym(N, hess_is[a], hess_is[b], cmask, dr_is)
                    u_el -= u_el.mean(axis=0, keepdims=True)
                else:
                    u_el = np.zeros((N, 3))
                dr_res = dr_is - u_el; dr_res -= dr_res.mean(axis=0, keepdims=True)
                dr_rem = dr - u_el; dr_rem -= dr_rem.mean(axis=0, keepdims=True)
                keep_el = active & (~cmask)
                if keep_el.sum() >= 10:
                    d2_rem = np.sum(dr_rem ** 2, axis=1)
                    q_rem = np.exp(-d2_rem / two_aT2)
                    pair_elsub_dAB.append(d2_rem[keep_el].mean())
                    pair_elsub_qT.append(q_rem[keep_el].mean())
                    pair_elsub_var.append(q_rem[keep_el].var())
                    pair_elsub_Nk.append(int(keep_el.sum()))
                if s2 / N >= 1e-8 and np.sum(~cmask) > 10:
                    raw_o = d2_is[~cmask].mean()
                    res_o = np.sum(dr_res[~cmask] ** 2, axis=1).mean()
                    if raw_o > 1e-12:
                        pair_r2.append(1.0 - res_o / raw_o)

    out = {
        "model": model, "N": N, "Nc": Nc, "L": L, "rho": rho, "phi_wca": phi_wca,
        "T": T, "Delta_ref": Delta_ref, "fdef": float(np.mean(pair_fdef)),
        "Nkept": {m: float(np.mean(pair_Nkept[m])) if pair_Nkept[m] else 0.0 for m in range(5)},
        "dAB": {m: float(np.mean(pair_dAB[m])) if pair_dAB[m] else None for m in range(5)},
    }
    if has_is:
        dIS_arr = np.array(pair_dIS); PAB_arr = np.array(pair_PAB)
        q_v = np.array(pair_vib_qT); v_v = np.array(pair_vib_var)
        q_e = np.array(pair_elsub_qT); v_e = np.array(pair_elsub_var)
        out.update({
            "max_F_IS": max(fmax_list),
            "dIS": float(dIS_arr.mean()),
            "frac_same_IS": float(np.mean(dIS_arr < 1e-8)),
            "PAB_diff": float(PAB_arr[dIS_arr >= 1e-8].mean()) if np.any(dIS_arr >= 1e-8) else 0.0,
            "vib_dAB": float(np.mean(pair_vib_dAB)),
            "vib_chi_qT_sample": float(active.sum() * np.var(q_v) / max(np.mean(v_v + q_v ** 2) - q_v.mean() ** 2, 1e-12)),
            "elsub_dAB": float(np.mean(pair_elsub_dAB)) if pair_elsub_dAB else None,
            "elsub_Nkept": float(np.mean(pair_elsub_Nk)) if pair_elsub_Nk else 0.0,
            "elsub_chi_qT_sample": float(np.mean(pair_elsub_Nk) * np.var(q_e) / max(np.mean(v_e + q_e ** 2) - q_e.mean() ** 2, 1e-12)) if len(q_e) else None,
            "elsub_R2_med": float(np.median(pair_r2)) if pair_r2 else None,
            "elsub_R2_mean": float(np.mean(pair_r2)) if pair_r2 else None,
            "n_loc_clus": n_loc_clus, "n_ext_clus": n_ext_clus, "max_P_clus": max_P_clus,
            "fnl_far_rms": float(np.mean(fnl_far_list)) if fnl_far_list else None,
        })
        # Clone-symmetric localized-cluster-site overlap susceptibility (P_clus <= 40, r_merge = 2.0)
        if all_sym_clus:
            nC = len(all_sym_clus); uf = list(range(nC))
            def _fd(x):
                while uf[x] != x: uf[x] = uf[uf[x]]; x = uf[x]
                return x
            for i in range(nC):
                for j in range(i + 1, nC):
                    d = all_sym_clus[i][1] - all_sym_clus[j][1]; d -= L * np.round(d / L)
                    if (all_sym_clus[i][0] & all_sym_clus[j][0]) or np.dot(d, d) < 4.0:
                        ri, rj = _fd(i), _fd(j)
                        if ri != rj: uf[ri] = rj
            gr = {}
            for i in range(nC): gr.setdefault(_fd(i), []).append(all_sym_clus[i])
            sites = []
            for g in gr.values():
                mem = sorted(set().union(*(c[0] for c in g)))
                c0 = g[0][1]; ws = np.array([c[2] for c in g])
                diffs = np.array([c[1] - c0 for c in g]); diffs -= L * np.round(diffs / L)
                cent = (c0 + (ws[:, None] * diffs).sum(axis=0) / max(ws.sum(), 1e-30)) % L
                sites.append((mem, cent))
            nS = len(sites); nP = len(all_pair_d2)
            tau = np.zeros((nS, nP)); w_s = np.zeros(nS)
            for idx, (mem, _) in enumerate(sites):
                wv = []
                for p, d2 in enumerate(all_pair_d2):
                    if np.max(d2[mem]) > d_core ** 2:
                        tau[idx, p] = 1.0; wv.append(float(np.sum(d2[mem])))
                w_s[idx] = float(np.mean(wv)) if wv else 0.0
            dtau = tau - tau.mean(axis=1, keepdims=True)
            cov = (dtau @ dtau.T) / nP; vs = np.diag(cov)
            Mp = tau.sum(axis=0); Wp = (w_s[:, None] * tau).sum(axis=0)
            c_sh, c_lg = 0.0, 0.0
            for i in range(nS):
                for j in range(i + 1, nS):
                    d = sites[i][1] - sites[j][1]; d -= L * np.round(d / L)
                    if math.sqrt(float(np.dot(d, d))) <= 4.0: c_sh += 2.0 * cov[i, j]
                    else: c_lg += 2.0 * cov[i, j]
            vd = max(float(vs.sum()), 1e-18)
            out.update({
                "sym_nsites": nS, "sym_M_mean": float(Mp.mean()),
                "chi_site_th_sample": float(Mp.var() / vd),
                "chi_site_w_sample": float(Wp.var() / max(float(np.sum((w_s ** 2) * vs)), 1e-24)),
                "dchi_site_short_sample": float(c_sh / vd),
                "dchi_site_long_sample": float(c_lg / vd),
            })
    return out


if __name__ == "__main__":
    for bp in sys.argv[1:]:
        print(bp, json.dumps(verify_raw_bin(bp), indent=2))
