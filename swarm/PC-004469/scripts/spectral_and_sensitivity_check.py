#!/usr/bin/env python3
"""
New independent checks on raw N=1000 IPL12 and WCA phi=0.85 binary dumps:
1. Lowest nonzero Hessian eigenvalue spectrum (via sparse shift-invert eigsh) comparing
   IPL12 away from jamming vs near-jamming WCA phi=0.85, plus projection of real
   linear-elastic-subtracted residuals dr_res_IS onto the lowest 20 collective modes.
2. Multi-threshold (d_core in {0.03, 0.05}, r_merge in {1.6, 2.0, 2.5}) and unthresholded
   continuous site-displacement sensitivity of Stage II cluster-flip susceptibility chi_site.
"""
import glob, json, math, os, struct, sys
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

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


def build_sparse_hessian(N, ii, jj, dr, kt, kp):
    """Assemble exact 3N x 3N sparse symmetric pair Hessian CSR matrix."""
    nP = len(ii)
    # 3x3 blocks per bond: B = kt * I + kp * (dr dr^T)
    rows, cols, vals = [], [], []
    # Vectorized assembly for 3x3 entries
    for a in range(3):
        for b in range(3):
            blk = kp * dr[:, a] * dr[:, b] + (kt if a == b else 0.0)
            ia = 3 * ii + a; ib = 3 * ii + b
            ja = 3 * jj + a; jb = 3 * jj + b
            rows.extend([ia, ja, ia, ja])
            cols.extend([ib, jb, jb, ib])
            vals.extend([blk, blk, -blk, -blk])
    r = np.concatenate(rows); c = np.concatenate(cols); v = np.concatenate(vals)
    H = csr_matrix((v, (r, c)), shape=(3 * N, 3 * N))
    return 0.5 * (H + H.T)


def lowest_modes(H, N, k_modes=20):
    """Compute k_modes lowest nonzero eigenvalues/eigenvectors of 3N x 3N Hessian (excluding 3 COM zero modes)."""
    # Add tiny rank-3 projector onto COM translations so zero modes shift to +1000 and never interfere
    # Actually shift-invert around small sigma = -1e-4 finds the 3 zero modes + k_modes lowest nonzero modes cleanly!
    vals, vecs = eigsh(H, k=k_modes + 3, sigma=-1e-4, which="LM", tol=1e-6)
    order = np.argsort(vals)
    vals = vals[order]; vecs = vecs[:, order]
    # Filter out the 3 translational zero modes (|lambda| < 1e-6 and COM overlap > 0.5)
    nz_vals, nz_vecs, nz_P = [], [], []
    for m in range(len(vals)):
        v3 = vecs[:, m].reshape(N, 3)
        com_frac = float(np.sum(v3.sum(axis=0) ** 2) / N)
        if abs(vals[m]) < 1e-5 and com_frac > 0.5:
            continue
        nz_vals.append(float(vals[m]))
        nz_vecs.append(vecs[:, m])
        e2 = np.sum(v3 ** 2, axis=1)
        nz_P.append(float((e2.sum() ** 2) / max(np.sum(e2 ** 2), 1e-30)))
        if len(nz_vals) == k_modes:
            break
    return np.array(nz_vals), np.column_stack(nz_vecs), np.array(nz_P)


def site_sensitivity(samples, d_core=0.05, r_merge=2.0, P_max=40.0):
    """Compute binary chi_site_th, weighted chi_site_w, and unthresholded continuous chi_site_cont."""
    vM_s, vD_s, vW_s, vWD_s, vU_s, vUD_s, c_lg_s = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    ns_list = []
    for s in samples:
        ref, L, Nc = s["ref"], s["L"], s["Nc"]
        all_clus, pair_d2 = [], []
        for a in range(Nc):
            for b in range(a + 1, Nc):
                dr = s["clones_is"][b] - s["clones_is"][a]; dr -= dr.mean(axis=0, keepdims=True)
                d2 = np.sum(dr ** 2, axis=1); pair_d2.append(d2)
                cores = np.where(d2 > d_core ** 2)[0]
                for cl in find_clusters(ref, L, cores, 1.6):
                    c2 = d2[cl]; P_cl = float((c2.sum() ** 2) / max(np.sum(c2 ** 2), 1e-30))
                    if P_cl <= P_max:
                        im = cl[int(np.argmax(c2))]
                        diff = ref[cl] - ref[im]; diff -= L * np.round(diff / L)
                        cent = (ref[im] + ((c2 / max(c2.sum(), 1e-30))[:, None] * diff).sum(axis=0)) % L
                        all_clus.append((set(cl), cent, float(c2.sum())))
        if not all_clus:
            ns_list.append(0); continue
        nC = len(all_clus); uf = list(range(nC))
        def fd(x):
            while uf[x] != x: uf[x] = uf[uf[x]]; x = uf[x]
            return x
        for i in range(nC):
            for j in range(i + 1, nC):
                d = all_clus[i][1] - all_clus[j][1]; d -= L * np.round(d / L)
                if (all_clus[i][0] & all_clus[j][0]) or np.dot(d, d) < r_merge ** 2:
                    ri, rj = fd(i), fd(j)
                    if ri != rj: uf[ri] = rj
        gr = {}
        for i in range(nC): gr.setdefault(fd(i), []).append(all_clus[i])
        sites = []
        for g in gr.values():
            mem = sorted(set().union(*(c[0] for c in g)))
            c0 = g[0][1]; ws = np.array([c[2] for c in g])
            diffs = np.array([c[1] - c0 for c in g]); diffs -= L * np.round(diffs / L)
            cent = (c0 + (ws[:, None] * diffs).sum(axis=0) / max(ws.sum(), 1e-30)) % L
            sites.append((mem, cent))
        nS = len(sites); nP = len(pair_d2); ns_list.append(nS)
        tau = np.zeros((nS, nP)); u_cont = np.zeros((nS, nP)); w_s = np.zeros(nS)
        for idx, (mem, _) in enumerate(sites):
            wv = []
            for p, d2 in enumerate(pair_d2):
                sd2 = float(np.sum(d2[mem]))
                u_cont[idx, p] = sd2
                if np.max(d2[mem]) > d_core ** 2:
                    tau[idx, p] = 1.0; wv.append(sd2)
            w_s[idx] = float(np.mean(wv)) if wv else 0.0
        dtau = tau - tau.mean(axis=1, keepdims=True)
        cov = (dtau @ dtau.T) / nP; vs = np.diag(cov)
        Mp = tau.sum(axis=0); Wp = (w_s[:, None] * tau).sum(axis=0); Up = u_cont.sum(axis=0)
        vM_s += float(Mp.var()); vD_s += float(vs.sum())
        vW_s += float(Wp.var()); vWD_s += float(np.sum((w_s ** 2) * vs))
        vU_s += float(Up.var()); vUD_s += float(np.sum(u_cont.var(axis=1)))
        for i in range(nS):
            for j in range(i + 1, nS):
                d = sites[i][1] - sites[j][1]; d -= L * np.round(d / L)
                if math.sqrt(float(np.dot(d, d))) > 4.0:
                    c_lg_s += 2.0 * cov[i, j]
    return dict(
        d_core=d_core, r_merge=r_merge, mean_nsites=float(np.mean(ns_list)),
        chi_site_th=float(vM_s / max(vD_s, 1e-18)),
        chi_site_w=float(vW_s / max(vWD_s, 1e-24)),
        chi_site_cont=float(vU_s / max(vUD_s, 1e-24)),
        dchi_site_long=float(c_lg_s / max(vD_s, 1e-18)),
    )


def main():
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    data_dir = os.path.join(base, "data")
    ipl_files = sorted(glob.glob(os.path.join(data_dir, "fss_matched_ipl_Tg0070_N1000_raw_s*.bin")))
    wca_files = sorted(glob.glob(os.path.join(data_dir, "ctrl_wca085_matched_N1000_raw_s*.bin")))
    ipl_s = [load_raw(f) for f in ipl_files]
    wca_s = [load_raw(f) for f in wca_files]

    print("=== [1] Hessian Lowest-Mode Spectrum: IPL12 vs WCA phi=0.85 (N=1000, clone 0 of s0..3) ===")
    spec_out = {}
    for tag, samps, mdl in [("IPL12", ipl_s, "IPL12"), ("WCA085", wca_s, "WCA")]:
        lmin_list, wmin_list, pmin_list, n_soft_list, proj_res_list = [], [], [], [], []
        for si, s in enumerate(samps):
            N, L, Nc = s["N"], s["L"], s["Nc"]
            h0, _ = build_pairs_and_forces(s["clones_is"][0], s["sig"], L, mdl)
            H0 = build_sparse_hessian(N, *h0)
            vals, vecs, Ps = lowest_modes(H0, N, k_modes=20)
            lmin_list.append(float(vals[0]))
            wmin_list.append(float(math.sqrt(max(vals[0], 0.0))))
            pmin_list.append(float(Ps[0]))
            # Count localized soft modes (P < 50) among lowest 20
            n_soft_list.append(int(np.sum(Ps < 50.0)))
            # Project elsub residual dr_res_IS of pairs (0, b) in IPL12 onto lowest 20 modes
            if tag == "IPL12":
                ref = s["ref"]
                for b in range(1, Nc):
                    dr = s["clones_is"][b] - s["clones_is"][0]; dr -= dr.mean(axis=0, keepdims=True)
                    d2 = np.sum(dr ** 2, axis=1)
                    if d2.mean() < 1e-8:
                        continue
                    hb, _ = build_pairs_and_forces(s["clones_is"][b], s["sig"], L, mdl)
                    cores = np.where(d2 > 0.05 ** 2)[0]
                    seed = np.zeros(N, dtype=bool); seed[cores] = True
                    cmask = seed.copy()
                    for ii, jj, *_ in (h0, hb):
                        mm = seed[ii] | seed[jj]
                        cmask[ii[mm]] = True; cmask[jj[mm]] = True
                    u_el = solve_linear_elastic_sym(N, h0, hb, cmask, dr, maxiter=500, tol=1e-6)
                    res = np.zeros((N, 3))
                    res[~cmask] = (dr - u_el)[~cmask]
                    res -= res.mean(axis=0, keepdims=True)
                    nrm2 = float(np.sum(res ** 2))
                    if nrm2 > 1e-18:
                        coeffs = vecs.T @ res.ravel()
                        proj_res_list.append(float(np.sum(coeffs ** 2) / nrm2))
        rec = dict(
            lambda_min_mean=float(np.mean(lmin_list)), lambda_min_min=float(np.min(lmin_list)),
            omega_min_mean=float(np.mean(wmin_list)), P_lowest_mean=float(np.mean(pmin_list)),
            n_loc_in_lowest20_mean=float(np.mean(n_soft_list)),
            res_IS_proj_lowest20_mean=float(np.mean(proj_res_list)) if proj_res_list else None,
        )
        spec_out[tag] = rec
        print(f"  {tag:6s}: lambda_min={rec['lambda_min_mean']:.3f} (min {rec['lambda_min_min']:.3f}), "
              f"omega_min={rec['omega_min_mean']:.3f}, P(mode 1)={rec['P_lowest_mean']:.1f}, "
              f"loc(P<50) in lowest 20={rec['n_loc_in_lowest20_mean']:.2f}"
              + (f", dr_res_IS proj onto lowest 20={100*rec['res_IS_proj_lowest20_mean']:.2f}%" if rec["res_IS_proj_lowest20_mean"] is not None else ""))

    print("\n=== [2] Multi-Threshold & Unthresholded Continuous Site-Correlation Sensitivity (IPL12 N=1000 raw_s0..3) ===")
    sens_out = []
    for dc in (0.03, 0.05):
        for rm in (1.6, 2.0, 2.5):
            r = site_sensitivity(ipl_s, d_core=dc, r_merge=rm, P_max=40.0)
            sens_out.append(r)
            print(f"  d_core={dc:.2f} r_merge={rm:.1f}: <K>={r['mean_nsites']:4.2f} | "
                  f"chi_site_th={r['chi_site_th']:.3f} | chi_site_w={r['chi_site_w']:.3f} | "
                  f"chi_site_cont={r['chi_site_cont']:.3f} | dchi_long={r['dchi_site_long']:+.3f}")

    out_path = os.path.join(data_dir, "spectral_and_sensitivity.json")
    with open(out_path, "w") as f:
        json.dump(dict(hessian_spectrum=spec_out, site_sensitivity=sens_out), f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
