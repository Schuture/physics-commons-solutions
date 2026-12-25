"""Experiment 5: Remaining precision checks for ironclad verification:
1. Evolution step-size convergence (ds_max = 1e-3, 5e-4, 2.5e-4) on Ia_Nk32 and BKT_N64 to chi=0.5.
2. Evolution discretization convergence (subdiv = 1, 2, 4 at fixed physical Nk=16; subdiv = 1, 2 at Nk=32) to chi=0.7.
3. Spatial localization of linear-sinusoid damping rate dA'_perp/ds along v (near cusp vs away from cusp) at kw=16, 32.
4. Direct comparison of exact P_n cusp-direction spectrum on Ia_Nk64 vs KT_base_N64 at chi=0, 0.3, 0.7
   (checking actual burst weakening rather than only the uniform-alpha upper bound Q!).
"""
import json, math, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loop_analysis import (load_brxn, brxn_rhs, enforce_closure, loop_length,
                           evolve_loop, kink_angle_stats, compute_cusps_and_Q, compute_Pn)
from exp2_damping_scaling import make_kt_wiggle, kt_unit_and_perp
from exp3_evolutions import make_broken_kt, make_kt

def main():
    lib = load_brxn(".tmp/PC-002468/libbrxn_opt.so")
    out = {}

    print("=== 1. Step-size convergence (ds_max = 1e-3, 5e-4, 2.5e-4) ===")
    da_i32, db_i32, *_ = make_kt_wiggle(32, 0.15, "square", subdiv=1)
    da_b64, db_b64 = make_broken_kt(0.1, math.pi/2, math.pi/2, 64)
    ds_rows = []
    for name, da0, db0 in [("Ia_Nk32", da_i32, db_i32), ("BKT_N64", da_b64, db_b64)]:
        for dsm in [1e-3, 5e-4, 2.5e-4]:
            snaps, hist, nev = evolve_loop(lib, da0, db0, chi_targets=(0.1, 0.3, 0.5),
                                           rtol=1e-3, ds_init=min(5e-5, dsm), ds_max=dsm, max_steps=600)
            s05 = snaps[0.5]
            ka = kink_angle_stats(s05[0], s05[1])
            row = {"loop": name, "ds_max": dsm, "nev": nev, "s_0.5": float(s05[2]),
                   "Gamma_0.5": float(s05[3]["Gamma"]), "med_deg_0.5": ka["median_deg"]}
            ds_rows.append(row)
            print(f"  {name:8s} ds_max={dsm:.1e}: nev={nev:3d} s(0.5)={row['s_0.5']:.6f} G(0.5)={row['Gamma_0.5']:.4f} med={row['med_deg_0.5']:.3f}", flush=True)
    out["ds_max_conv"] = ds_rows

    print("\n=== 2. Discretization convergence of FULL evolution (fixed Nk=16, subdiv=1,2,4; Nk=32, subdiv=1,2) ===")
    ev_sub = []
    for Nk, subs in [(16, [1, 2, 4]), (32, [1, 2])]:
        for sub in subs:
            da0, db0, *_ = make_kt_wiggle(Nk, 0.15, "square", subdiv=sub)
            snaps, hist, nev = evolve_loop(lib, da0, db0, chi_targets=(0.0, 0.1, 0.3, 0.5, 0.7),
                                           rtol=3e-3, ds_init=5e-5, ds_max=1e-3, max_steps=600)
            row = {"Nk": Nk, "subdiv": sub, "N_seg": len(da0)}
            for ck in (0.0, 0.1, 0.3, 0.5, 0.7):
                da, db, sv, dg = snaps[ck]
                cusps, Qt = compute_cusps_and_Q(da, db, n_phi=16)
                Qmax = max([c["Q"] for c in cusps], default=0.0)
                row[f"G_{ck:.1f}"] = float(dg["Gamma"])
                row[f"Qmax_{ck:.1f}"] = float(Qmax)
                row[f"nc_{ck:.1f}"] = len(cusps)
            ev_sub.append(row)
            print(f"  Nk={Nk:2d} sub={sub} (N={len(da0):2d}): G0={row['G_0.0']:.2f} G0.3={row['G_0.3']:.2f} G0.7={row['G_0.7']:.2f} | "
                  f"Qmax0={row['Qmax_0.0']:.2f} Qmax0.3={row['Qmax_0.3']:.2f} Qmax0.7={row['Qmax_0.7']:.2f} nc0.7={row['nc_0.7']}", flush=True)
    out["evol_subdiv_conv"] = ev_sub

    print("\n=== 3. Spatial localization of linear sinusoid damping (cusp vs bulk) ===")
    loc_rows = []
    for kw, sub in [(16, 4), (32, 4)]:
        N_seg = 2 * kw * sub
        v = (np.arange(N_seg) + 0.5) * (2*math.pi / N_seg)
        Ap0, Bp0, eA, eB = kt_unit_and_perp(0.1, math.pi/2, v)
        sA = np.sin(kw * v)
        aw = 0.01
        Ap = Ap0 + (aw * sA)[:, None] * eA
        Ap /= np.linalg.norm(Ap, axis=1, keepdims=True)
        da, db = enforce_closure((2*math.pi/N_seg)*Ap, (2*math.pi/N_seg)*Bp0)
        dda, ddb, diag = brxn_rhs(lib, da, db)
        sa = np.linalg.norm(da, axis=1)
        A3 = da / sa[:, None]
        dAp_ds = (dda - A3 * np.sum(A3 * dda, axis=1, keepdims=True)) / sa[:, None]
        proj = -np.sum(dAp_ds * (sA[:, None] * eA), axis=1) / aw
        denom_w = sA * sA
        # Locate cusp indices (min |A' - B'|)
        B3 = db / np.linalg.norm(db, axis=1, keepdims=True)
        dist_v = np.min(np.linalg.norm(Ap0[:, None, :] - B3[None, :, :], axis=2), axis=1)
        # Partition into near-cusp (dist_v < 0.25) vs mid vs far (dist_v > 0.7)
        bins = [("near_cusp(d<0.25)", dist_v < 0.25),
                ("mid(0.25<=d<0.7)", (dist_v >= 0.25) & (dist_v < 0.7)),
                ("far(d>=0.7)", dist_v >= 0.7),
                ("all", np.ones(N_seg, bool))]
        binfo = {}
        for bn, m in bins:
            wt = np.sum(sa[m] * denom_w[m])
            rate = float(np.sum(sa[m] * proj[m]) / (wt + 1e-30))
            frac_len = float(np.sum(sa[m]) / np.sum(sa))
            binfo[bn] = {"rate_local": rate, "frac_len": frac_len}
            print(f"  kw={kw:2d} {bn:18s}: frac_L={frac_len:.3f} local_rate_s={rate:7.3f}")
        # Check exact near-cusp contribution to global rate_s!
        loc_rows.append({"kw": kw, "N_seg": N_seg, "bins": binfo})
    out["sin_localization"] = loc_rows

    print("\n=== 4. Cusp-direction power spectrum check on KT vs Ia_Nk64 (actual burst vs Q upper bound!) ===")
    # Evolve KT_base_N64 and Ia_Nk64 and measure peak dP_n/dOmega over a 512-dir Fibonacci sphere at n=1,10,30,100,300
    def max_dPdO(da, db, ns, M_dir=1024):
        from loop_analysis import fibonacci_sphere
        sa = np.linalg.norm(da, axis=1); sb = np.linalg.norm(db, axis=1)
        L = 0.5 * (sa.sum() + sb.sum())
        A3 = da / sa[:, None]; B3 = db / sb[:, None]
        A_node = np.vstack([np.zeros((1,3)), np.cumsum(da, axis=0)[:-1]])
        B_node = np.vstack([np.zeros((1,3)), np.cumsum(db, axis=0)[:-1]])
        v_node = np.concatenate([[0.0], np.cumsum(sa)[:-1]])
        u_node = np.concatenate([[0.0], np.cumsum(sb)[:-1]])
        A3p, B3p = np.roll(A3, 1, axis=0), np.roll(B3, 1, axis=0)
        nhat, e1, e2 = fibonacci_sphere(M_dir)
        out_max = np.zeros(len(ns))
        out_mean = np.zeros(len(ns))
        for k, n in enumerate(ns):
            vals = np.zeros(M_dir)
            for s0 in range(0, M_dir, 64):
                s1 = min(M_dir, s0 + 64)
                nh, ex, ey = nhat[s0:s1], e1[s0:s1], e2[s0:s1]
                pA = (v_node[None,:] - nh @ A_node.T) / L
                pB = (u_node[None,:] - nh @ B_node.T) / L
                dA = np.where(np.abs(1 - nh @ A3.T)<1e-12, 1e-12, 1 - nh @ A3.T)
                dAp = np.where(np.abs(1 - nh @ A3p.T)<1e-12, 1e-12, 1 - nh @ A3p.T)
                dB = np.where(np.abs(1 - nh @ B3.T)<1e-12, 1e-12, 1 - nh @ B3.T)
                dBp = np.where(np.abs(1 - nh @ B3p.T)<1e-12, 1e-12, 1 - nh @ B3p.T)
                cxA = (ex @ A3p.T)/dAp - (ex @ A3.T)/dA; cyA = (ey @ A3p.T)/dAp - (ey @ A3.T)/dA
                cxB = (ex @ B3p.T)/dBp - (ex @ B3.T)/dB; cyB = (ey @ B3p.T)/dBp - (ey @ B3.T)/dB
                eA = np.exp(-2j*math.pi*n*pA); eB = np.exp(-2j*math.pi*n*pB)
                Ix, Iy = np.sum(cxA*eA, 1), np.sum(cyA*eA, 1)
                Jx, Jy = np.sum(cxB*eB, 1), np.sum(cyB*eB, 1)
                vals[s0:s1] = (1/(2*math.pi**3*n*n)) * ((np.abs(Ix)**2+np.abs(Iy)**2)*(np.abs(Jx)**2+np.abs(Jy)**2) + 4*np.imag(Ix*np.conj(Iy))*np.imag(Jx*np.conj(Jy)))
            out_max[k] = float(np.max(vals))
            out_mean[k] = float(np.mean(vals) * 4 * math.pi)
        return out_max, out_mean

    ns_b = np.array([1, 4, 16, 32, 64, 128, 256], dtype=float)
    burst_rows = {}
    for nm, (da0, db0) in [("KT_base_N64", make_kt(0.1, math.pi/2, 64)),
                           ("Ia_Nk64", make_kt_wiggle(64, 0.15, "square", subdiv=1)[:2])]:
        snaps, _, _ = evolve_loop(lib, da0, db0, chi_targets=(0.0, 0.3, 0.7), rtol=3e-3, ds_init=5e-5, ds_max=1e-3, max_steps=600)
        b_ent = {}
        for ck in (0.0, 0.3, 0.7):
            mx, mn = max_dPdO(snaps[ck][0], snaps[ck][1], ns_b, M_dir=1024)
            b_ent[f"{ck:.1f}"] = {"max_dPdO": mx.tolist(), "Pn": mn.tolist()}
            print(f"  {nm:12s} chi={ck:.1f}: max(dPdO)@n={dict(zip(ns_b.astype(int), np.round(mx, 4)))}", flush=True)
        burst_rows[nm] = b_ent
    out["burst_direct"] = {"ns": ns_b.tolist(), "data": burst_rows}

    with open(".tmp/PC-002468/exp5_extra_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved .tmp/PC-002468/exp5_extra_checks.json")

if __name__ == "__main__":
    main()
