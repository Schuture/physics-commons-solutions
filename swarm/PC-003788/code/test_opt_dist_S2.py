#!/usr/bin/env python3
"""Benchmark A with warped initial coordinate labels.
Test same-receiver Legendre correlations (D=0) weighted by initial proper area.
Run test_exact_benchmarks.py first. There is no D>0 inversion here.
"""
from runtime import TMP, DAT, prepare
import json
import os, subprocess
import numpy as np
from scipy.special import eval_legendre
import extract_spectrum as es
from sky_audit import pack
from test_exact_benchmarks import write_out_bin, adm_from_g4
import york_tt as yt

def main():
    prepare()
    L = 2.0 * np.pi
    nx = ny = 32; nz = 1
    nt = 31
    times = np.linspace(0.0, 6.0, nt)
    xs = np.linspace(0, L, nx, endpoint=False)
    XX, YY, ZZ = np.meshgrid(xs, xs, [0.0], indexing="ij")

    kvec = np.array([2.0, 1.0, 0.0])
    kmag = np.linalg.norm(kvec)
    e1 = np.array([-1.0, 2.0, 0.0]) / np.sqrt(5.0)
    e2 = np.array([0.0, 0.0, 1.0])
    ep = np.outer(e1, e1) - np.outer(e2, e2)
    ex = np.outer(e1, e2) + np.outer(e2, e1)
    A_p, A_x = 4.0e-3, 2.5e-3
    A_g, A_sp = 0.08, 0.14
    w1, w2 = 0.7, 1.1

    def g4_N(t, x, y):
        ph = kvec[0]*x + kvec[1]*y - kmag*t
        h = (A_p*np.cos(ph))[...,None,None]*ep + (A_x*np.sin(ph))[...,None,None]*ex
        g = np.zeros(x.shape + (4,4))
        g[...,0,0] = -1.0
        g[...,1:,1:] = np.eye(3) + h
        return g

    def map_S2(t, x, y):
        # Warps BOTH t>0 AND initial Sigma_i spatial coords x,y!
        c1, s1 = np.cos(x), np.sin(x)
        c2, s2 = np.cos(x+y), np.sin(x+y)
        cw1, sw1 = np.cos(w1*t), np.sin(w1*t)
        cw2, sw2 = np.cos(w2*t), np.sin(w2*t)
        T = A_g*(c1*sw1/w1 + c2*sw2/w2)
        Te = A_g*(c1*cw1 + c2*cw2)
        Tx = -A_g*(s1*sw1/w1 + s2*sw2/w2)
        Ty = -A_g*(s2*sw2/w2)
        # Spatial warp present already at t=0:
        sx, cx = np.sin(x), np.cos(x)
        sy, cy = np.sin(y), np.cos(y)
        xN = x + A_sp * sx - A_g*(s1*(1-cw1)/w1**2 + s2*(1-cw2)/w2**2)
        yN = y + A_sp * sy - A_g*(s2*(1-cw2)/w2**2)
        tN = t + T
        J = np.zeros(x.shape + (4,4))
        J[...,0,0] = 1+Te; J[...,0,1] = Tx; J[...,0,2] = Ty
        J[...,1,0] = -A_g*(s1*sw1/w1 + s2*sw2/w2)
        J[...,1,1] = 1 + A_sp*cx - A_g*(c1*(1-cw1)/w1**2 + c2*(1-cw2)/w2**2)
        J[...,1,2] = -A_g*(c2*(1-cw2)/w2**2)
        J[...,2,0] = -A_g*(s2*sw2/w2)
        J[...,2,1] = -A_g*(c2*(1-cw2)/w2**2)
        J[...,2,2] = 1 + A_sp*cy - A_g*(c2*(1-cw2)/w2**2)
        J[...,3,3] = 1.0
        return tN, xN, yN, J

    # Build Chart S2 out.bin
    chi = np.zeros((nt, nx, ny, nz)); gt = np.zeros((nt, 6, nx, ny, nz))
    K = np.zeros((nt, nx, ny, nz)); At = np.zeros((nt, 6, nx, ny, nz))
    alp = np.zeros((nt, nx, ny, nz)); bet = np.zeros((nt, 3, nx, ny, nz))
    dt_fd = 1e-5
    def g_at(t):
        tN, xN, yN, J = map_S2(t, XX, YY)
        return np.einsum("...ai,...ab,...bj->...ij", J, g4_N(tN, xN, yN), J)
    for it, t in enumerate(times):
        g = g_at(t)
        dgdt = (g_at(t+dt_fd) - g_at(t-dt_fd)) / (2*dt_fd)
        c, gts, al, bt = adm_from_g4(g)
        chi[it]=c; gt[it]=gts; alp[it]=al; bet[it]=bt
        gam_f = np.moveaxis(g[...,1:,1:], (-2,-1), (0,1))
        dgam_x = [yt.d1_fd4(gam_f, L/nx, a+2) for a in range(3)]
        dbet = [yt.d1_fd4(bt, L/nx, a+1) for a in range(3)]
        Kij = np.zeros_like(gam_f)
        for i in range(3):
            for j in range(3):
                Lbg = sum(bt[m]*dgam_x[m][i,j] + gam_f[m,j]*dbet[i][m] + gam_f[i,m]*dbet[j][m] for m in range(3))
                Kij[i,j] = -(dgdt[...,i,j] - Lbg)/(2.0*al)
        ginv, _ = yt.inv3x3_field(gam_f)
        Ktr = np.einsum("ijxyz,ijxyz->xyz", ginv, Kij)
        Ats = c[None,None,...]*(Kij - (1.0/3.0)*gam_f*Ktr[None,None,...])
        K[it] = Ktr
        At[it] = np.stack([Ats[0,0], Ats[0,1], Ats[0,2], Ats[1,1], Ats[1,2], Ats[2,2]], axis=0)
    pS2 = (TMP / "benchA_S2.bin")
    write_out_bin(pS2, times, L, chi, gt, K, At, alp, bet)

    sS2 = (TMP / "benchA_skyS2.bin")
    subprocess.run([(TMP / "geodesic_clock"), pS2, "sky", sS2, "4.5", "2.5", "8", "8", "1", "14", "14", "0.08", "0.04"],
                   env={**os.environ, "OMP_NUM_THREADS": "1", "PC_CONSISTENT_SHOOT": "0"}, check=True)
    pack("A_S2", sS2)

    # Coordinate-label FFTs use different tags in chart S2.
    rN = es.analyze_sky((TMP / "benchA_skyN.bin"), a_eff=1.0, H_eff=1.0)
    rS2 = es.analyze_sky(sS2, a_eff=1.0, H_eff=1.0)
    print("=== Template output on different initial tag lattices ===")
    print(f"  Chart N  (m=1,2,3): { {m: f'{12*v:.4e}' for m,v in rN['shell_gw_obs'].items() if m<=3} }")
    print(f"  Chart S2 (m=1,2,3): { {m: f'{12*v:.4e}' for m,v in rS2['shell_gw_obs'].items() if m<=3} }")

    # Sky-averaged Legendre auto-correlator with the initial proper-area weight.
    def compute_inv_Cl0(sky_path, p_bin, ls=(0,1,2,3,4,5,6)):
        sk = es.load_sky(sky_path)
        t0, L0, nt0, d0 = yt.load_snapshot(p_bin, 0)
        # Intrinsic area element on Sigma_i at the observer grid points:
        nox, noy = sk["nox"], sk["noy"]
        step = d0.shape[1] // nox
        chi0 = d0[0, ::step, ::step, 0]
        # 2D area element sqrt(gam_xx gam_yy - gam_xy^2) = chi^{-1} sqrt(gt_xx gt_yy - gt_xy^2)
        gxx = d0[1, ::step, ::step, 0] / chi0
        gxy = d0[2, ::step, ::step, 0] / chi0
        gyy = d0[4, ::step, ::step, 0] / chi0
        dA = np.sqrt(np.maximum(1e-30, gxx*gyy - gxy*gxy))
        dA = dA / np.sum(dA)
        # Normalized sky weights. By the addition theorem divide sum_m |a_lm|^2
        # by 4*pi*(2*l+1). This rotation invariance holds for exact angular integration.
        dirs = es.ray_dirs(sk["mus"], sk["phis"]).reshape(-1, 3) # (nsky, 3)
        W = np.broadcast_to(sk["wmu"][:, None] * (2*np.pi/sk["nphi"]), (sk["nmu"], sk["nphi"])).ravel() / (4*np.pi)
        cos_th = np.clip(dirs @ dirs.T, -1.0, 1.0)
        z = sk["z"].reshape(nox*noy, -1)
        wA = dA.ravel()
        out = {}
        for l in ls:
            Pl = eval_legendre(l, cos_th)
            # C_l(p) = sum_{a,b} W_a W_b z_{pa} z_{pb} P_l(n_a.n_b)
            # Fast: (z @ (Pl * W)) * z @ W
            val = np.sum(wA * np.sum((z * W[None,:]) @ Pl * (z * W[None,:]), axis=1))
            out[l] = float(val)
        return out

    clN  = compute_inv_Cl0((TMP / "benchA_skyN.bin"), (TMP / "benchA_N.bin"))
    clS  = compute_inv_Cl0((TMP / "benchA_skyS.bin"), (TMP / "benchA_S.bin"))
    clS2 = compute_inv_Cl0(sS2, pS2)
    print("\n=== Proper-area-weighted C_l(D=0) across Chart N, S, AND S2 (warped Sigma_i!) ===")
    for l in [3, 4, 5, 6]:
        print(f"  l={l}:  N={clN[l]:.8e}  |  S={clS[l]:.8e}  (rel={abs(clS[l]/clN[l]-1):.2e})  |  S2={clS2[l]:.8e}  (rel={abs(clS2[l]/clN[l]-1):.2e})")

    # Regenerate each field of the compact flat benchmark archive.
    result = {}
    for chart, cl in (("N",clN), ("S",clS), ("S2",clS2)):
        path = TMP / f"benchA_{chart}.bin"
        sky = TMP / f"benchA_sky{chart}.bin"
        sp = es.analyze_sky(sky, a_eff=1., H_eff=1.)
        y = yt.compute_standard_and_york(path, idx=22)
        result["cl0_"+chart] = cl
        # Legacy fft_gw_* keys store 12 times the flat template output.
        result["fft_gw_"+chart] = {m: 12*v for m,v in sp["shell_gw_obs"].items()}
        for field in ("met", "At", "York"):
            result.setdefault(field+"_hdot2", {})[chart] = 12*y["H_V"]**2*y["Om_"+field]
        result.setdefault("fit_res_k2", {})[chart] = sp["shell_fit_res"][2]
        result.setdefault("fit_l2_k2", {})[chart] = sp["shell_fit_l2"][2]
        result["stats_"+chart] = sp["stats"]
    (DAT / "opt_dist_S2.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
