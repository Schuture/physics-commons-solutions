#!/usr/bin/env python3
"""Benchmark B on a radiation background, eta_i=1 and a=eta.

The tensor trajectory is driven by two scalar modes. B1 suppresses the
scalars only in the photon/observer metric. B2 retains the scalars.
Neither run validates a free-wave inversion. Chart S is a finite pullback.
"""
import argparse
import json
import os
import subprocess
from runtime import TMP, DAT, prepare
from b1_response import history, power, L as L_com
from sky_audit import pack
import numpy as np
import extract_spectrum as es
import york_tt as yt
from test_exact_benchmarks import write_out_bin, adm_from_g4

def solve_2nd_order_rd(L=2*np.pi, nx=32, eps=0.04, eta_i=1.0, eta_f=7.0, nstep=600):
    # Evolve Phi and h_{ij} in radiation domination a(eta) = eta, H_cal = 1/eta (so H_0 = 1 at eta_i=1)
    # Initial scalar: two non-collinear modes k1=(1,0,0), k2=(1,1,0) -> induced GW at k=(2,1,0), plus (0,-1,0)!
    dx = L / nx
    xs = np.linspace(0, L, nx, endpoint=False)
    X, Y, Z = np.meshgrid(xs, xs, [0.0], indexing="ij")
    kx = 2*np.pi*np.fft.fftfreq(nx, d=dx)
    ky = 2*np.pi*np.fft.fftfreq(nx, d=dx)
    KX, KY, KZ = np.meshgrid(kx, ky, [0.0], indexing="ij")
    K2 = KX**2 + KY**2

    # Initial condition at finite eta_i, zero initial conformal derivative.
    Phi = eps * (np.cos(X) + 0.9 * np.cos(X + Y))
    dPhi = np.zeros_like(Phi)
    h = np.zeros((3,3,nx,nx,1))
    dh = np.zeros((3,3,nx,nx,1))

    def d1s(f, ax):
        k = [KX, KY, KZ][ax]
        return np.fft.ifftn(1j * k * np.fft.fftn(f)).real
    def laps(f):
        return np.fft.ifftn(-K2 * np.fft.fftn(f, axes=(-3,-2,-1)), axes=(-3,-2,-1)).real

    def sigma_source(eta, P, dP):
        Hc = 1.0 / eta
        gP = [d1s(P, 0), d1s(P, 1), np.zeros_like(P)]
        vP = dP + Hc * P
        gv = [d1s(vP, 0), d1s(vP, 1), np.zeros_like(P)]
        S = np.zeros((3,3,nx,nx,1))
        for i in range(3):
            for j in range(3):
                ddP = d1s(gP[j], i) if (i < 2 and j < 2) else 0.0
                S[i,j] = -4.0*P*ddP - 2.0*gP[i]*gP[j] + (1.0/(Hc*Hc))*gv[i]*gv[j]
        # TT project
        Stt, _ = yt.tt_project_field(S, L, use_fd4_k=False)
        return Stt

    def rhs(eta, P, dP, h_, dh_):
        Hc = 1.0 / eta
        ddP = -4.0*Hc*dP + (1.0/3.0)*laps(P)
        Stt = sigma_source(eta, P, dP)
        ddh = -2.0*Hc*dh_ + laps(h_) + 2.0*Stt
        return dP, ddP, dh_, ddh

    dt = (eta_f - eta_i) / nstep
    # Save snapshots every 20 steps -> 31 snapshots
    save_every = 20
    snaps = []
    eta = eta_i
    for s in range(nstep + 1):
        if s % save_every == 0:
            snaps.append((eta, Phi.copy(), dPhi.copy(), h.copy(), dh.copy()))
        if s == nstep:
            break
        k1 = rhs(eta, Phi, dPhi, h, dh)
        k2 = rhs(eta+0.5*dt, Phi+0.5*dt*k1[0], dPhi+0.5*dt*k1[1], h+0.5*dt*k1[2], dh+0.5*dt*k1[3])
        k3 = rhs(eta+0.5*dt, Phi+0.5*dt*k2[0], dPhi+0.5*dt*k2[1], h+0.5*dt*k2[2], dh+0.5*dt*k2[3])
        k4 = rhs(eta+dt, Phi+dt*k3[0], dPhi+dt*k3[1], h+dt*k3[2], dh+dt*k3[3])
        Phi  += (dt/6.0)*(k1[0]+2*k2[0]+2*k3[0]+k4[0])
        dPhi += (dt/6.0)*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
        h    += (dt/6.0)*(k1[2]+2*k2[2]+2*k3[2]+k4[2])
        dh   += (dt/6.0)*(k1[3]+2*k2[3]+2*k3[3]+k4[3])
        eta  += dt
    return snaps, X, Y, L, nx

def compare_snapshot(path, tag, eps, chart):
    """The displayed finite-difference snapshot is a comparator, not the ODE."""
    y = yt.compute_standard_and_york(path, idx=15)
    if tag == "B1" and chart == "N":
        fields = {k: y[k] for k in ("t","a_V","H_V","Om_met","Om_At")}
        fields["metric_bins"] = {str(j): v[0] for j,v in y["bins"].items() if j <= 3}
        fields["epsilon"] = eps
        fields["eta"] = 1.+y["t"]
        (DAT/f"snapshot_B1_{eps:g}.json").write_text(
            json.dumps(fields, indent=2, allow_nan=False)+"\n")
    return y


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("eps", nargs="?", type=float, default=.01)
    parser.add_argument("--case", choices=["B1", "B2", "scalar", "all"], default="B1",
                        help="scalar is the B2 control with h set to zero")
    parser.add_argument("--charts", choices=["N","S","NS"], default="N")
    parser.add_argument("--q", type=int, default=12)
    parser.add_argument("--dtau", type=float, default=.12)
    parser.add_argument("--dlam", type=float, default=.06)
    parser.add_argument("--consistent-shoot", action="store_true",
                        help="use the same timelike step in both Jacobian evaluations")
    parser.add_argument("--snapshots-only", action="store_true")
    args = parser.parse_args()
    eps = args.eps
    prepare()
    if eps <= 0:
        parser.error("epsilon must be positive")
    if args.q < 7 or args.dtau <= 0 or args.dlam <= 0:
        parser.error("at least seven angular nodes and positive integration steps required")
    for tag in (("B1","B2") if args.case == "all" else (args.case,)):
        include_phi = tag != "B1"
        print(f"{tag} epsilon={eps:g} include_phi={include_phi} include_h={tag != 'scalar'}")
        L = 2*np.pi; nx = 32; eta_i = 1.0; eta_f = 6.0
        snaps, X, Y, L, nx = solve_2nd_order_rd(L=L, nx=nx, eps=eps, eta_i=eta_i, eta_f=eta_f, nstep=600)
        rec = snaps[18]  # 18 * 20 * (5 / 600) = 3
        assert abs(rec[0]-4.) < 1.e-10
        print(f"Source solution at eta={rec[0]:.2f} max|Phi|={np.max(np.abs(rec[1])):.4e} "
              f"max|h^N|={np.max(np.abs(rec[3])):.4e} max|h^N'|={np.max(np.abs(rec[4])):.4e}")
        if tag == 'B1':
            # Direct derivative at the time of interest, independent of the ADM finite difference.
            dft = np.fft.fftn(rec[4], axes=(-3,-2,-1))/(nx*nx)
            direct = [2*np.sum(abs(dft[:,:,i,j,0])**2)/(12.*4**2*.0625**2)
                      for i,j in ((0,1),(2,1))]
            reduced = history(eps)(4.)
            reference = [power(reduced[i]) for i in (5,7)]
            np.testing.assert_allclose(direct, reference, rtol=1.e-6, atol=0.)
            print("B1 h' reference, bins 1 and 2", [f"{v:.9e}" for v in reference])
            print("Grid RK4 comparison", [f"{v:.9e}" for v in direct])
        A_g = .025
        w1, w2 = 1.4, 1.9
        from scipy.interpolate import CubicSpline
        etas = np.array([s[0] for s in snaps])
        Phis = np.stack([s[1] for s in snaps], axis=0) # (nt, nx, nx, 1)
        hs   = np.stack([s[3] for s in snaps], axis=0) # (nt, 3, 3, nx, nx, 1)
        if tag == 'scalar':
            hs.fill(0.)
        freq = np.fft.fftfreq(nx, d=1./nx)
        KX, KY = np.meshgrid(freq, freq, indexing="ij")

        # Precompute CubicSpline of Fourier coefficients of Phi (only modes with max|mode|>1e-12) and h!
        Pk_all = np.fft.fft2(Phis[:,:,:,0], axes=(1,2)) / (nx*nx)
        hk_all = np.fft.fft2(hs[:,:,:,:,:,0], axes=(3,4)) / (nx*nx)
        P_list = [(int(KX[i,j]), int(KY[i,j]), CubicSpline(etas, Pk_all[:,i,j]))
                  for i in range(nx) for j in range(nx) if np.max(np.abs(Pk_all[:,i,j])) > 1e-12]
        h_list = [(int(KX[i,j]), int(KY[i,j]), CubicSpline(etas, hk_all[:,:,:,i,j], axis=0))
                  for i in range(nx) for j in range(nx) if np.max(np.abs(hk_all[:,:,:,i,j])) > 1e-12]
        print(f"Active Fourier modes: Phi={len(P_list)}, h={len(h_list)}")

        def g4_N_pointwise(etaN, xN, yN):
            shp = etaN.shape
            ef = etaN.ravel(); xf = xN.ravel(); yf = yN.ravel()
            ef_c = np.clip(ef, etas[0], etas[-1])
            P = np.zeros_like(ef)
            if include_phi:
                for mx, my, sp_fn in P_list:
                    P += (sp_fn(ef_c) * np.exp(1j*(mx*xf + my*yf))).real
            H = np.zeros((ef.size, 3, 3))
            for mx, my, sp_fn in h_list:
                phase = np.exp(1j*(mx*xf + my*yf))[:,None,None]
                H += (sp_fn(ef_c) * phase).real
            a2 = (ef**2)
            g = np.zeros((ef.size, 4, 4))
            g[:,0,0] = -a2 * np.exp(2*P)
            # exp(-2P) * exp(H) ≈ exp(-2P)*(I + H + 0.5 H^2)
            e2p = np.exp(-2*P)[:,None,None]
            I3 = np.eye(3)[None,:,:]
            H2 = np.einsum("nik,nkj->nij", H, H)
            g[:,1:,1:] = a2[:,None,None] * e2p * (I3 + H + 0.5*H2)
            return g.reshape(shp + (4,4))

        # Finite slicing+shift diff vanishing at t = eta - eta_i = 0:
        def map_and_J(t, x, y):
            c1, s1 = np.cos(x), np.sin(x)
            c2, s2 = np.cos(x+y), np.sin(x+y)
            cw1, sw1 = np.cos(w1*t), np.sin(w1*t)
            cw2, sw2 = np.cos(w2*t), np.sin(w2*t)
            T = A_g * (c1*sw1/w1 + c2*sw2/w2)
            Te = A_g * (c1*cw1 + c2*cw2)
            Tx = -A_g * (s1*sw1/w1 + s2*sw2/w2)
            Ty = -A_g * (s2*sw2/w2)
            Lx = -A_g * (s1*(1-cw1)/w1**2 + s2*(1-cw2)/w2**2)
            Ly = -A_g * (s2*(1-cw2)/w2**2)
            Lxe = -A_g * (s1*sw1/w1 + s2*sw2/w2)
            Lye = -A_g * (s2*sw2/w2)
            Lxx = -A_g * (c1*(1-cw1)/w1**2 + c2*(1-cw2)/w2**2)
            Lxy = -A_g * (c2*(1-cw2)/w2**2)
            Lyy = Lxy
            etaN = (t + eta_i) + T; xN = x + Lx; yN = y + Ly
            J = np.zeros(x.shape + (4,4))
            J[...,0,0] = 1+Te; J[...,0,1] = Tx;    J[...,0,2] = Ty
            J[...,1,0] = Lxe;  J[...,1,1] = 1+Lxx; J[...,1,2] = Lxy
            J[...,2,0] = Lye;  J[...,2,1] = Lxy;   J[...,2,2] = 1+Lyy
            J[...,3,3] = 1.0
            return etaN, xN, yN, J

        # Time offsets from eta_i. The comparison snapshot has t=3 at index 15.
        t_save = np.linspace(0.0, 4.4, 23)
        def build(use_S, path):
            chi = np.zeros((len(t_save), nx, nx, 1))
            gt  = np.zeros((len(t_save), 6, nx, nx, 1))
            K   = np.zeros((len(t_save), nx, nx, 1))
            At  = np.zeros((len(t_save), 6, nx, nx, 1))
            alp = np.zeros((len(t_save), nx, nx, 1))
            bet = np.zeros((len(t_save), 3, nx, nx, 1))
            dt_fd = 1e-5
            def g_at(t):
                if not use_S:
                    return g4_N_pointwise(np.full_like(X, t + eta_i), X, Y)
                en, xn, yn, J = map_and_J(t, X, Y)
                return np.einsum("...ai,...ab,...bj->...ij", J, g4_N_pointwise(en, xn, yn), J)
            for it, t in enumerate(t_save):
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
                        Kij[i,j] = -(dgdt[...,1+i,1+j] - Lbg) / (2.0*al)
                ginv, _ = yt.inv3x3_field(gam_f)
                Ktr = np.einsum("ijxyz,ijxyz->xyz", ginv, Kij)
                Ats = c[None,None,...]*(Kij - (1.0/3.0)*gam_f*Ktr[None,None,...])
                K[it] = Ktr
                At[it] = np.stack([Ats[0,0], Ats[0,1], Ats[0,2], Ats[1,1], Ats[1,2], Ats[2,2]], axis=0)
            write_out_bin(path, t_save, L, chi, gt, K, At, alp, bet)

        _, _, _, Jt = map_and_J(np.full_like(X, 3.), X, Y)
        print(f"Chart map min det(J) at t=3.0: {np.min(np.linalg.det(Jt)):.4f}")
        sky = {}
        stem = f"{tag}_eps{eps:g}"
        for chart in args.charts:
            path = TMP / f"{stem}_{chart}.bin"
            build(chart == "S", path)
            y = compare_snapshot(path, tag, eps, chart)
            if args.snapshots_only:
                continue
            name = f"{tag}_{eps:g}_{chart}"
            if args.q != 12 or args.dtau != .12 or args.dlam != .06:
                name += f"_q{args.q}_dt{args.dtau:g}_dl{args.dlam:g}"
            if args.consistent_shoot:
                name += "_matched"
            out = TMP / f"{name}_sky.bin"
            cmd = [str(TMP / "geodesic_clock"), str(path), "sky", str(out), "7.5", "3.0",
                   "8", "8", "1", str(args.q), str(args.q), str(args.dtau), str(args.dlam)]
            env = {**os.environ, "OMP_NUM_THREADS": "1",
                   "PC_CONSISTENT_SHOOT": str(int(args.consistent_shoot))}
            result = subprocess.run(cmd, env=env)
            if result.returncode:
                print(f"{name}: ray trace failed. No template fit or sky archive was made for this trace.",
                      flush=True)
                raise SystemExit(result.returncode)
            sky[chart] = es.load_sky(out)
            pack(name, out)
            sp = es.analyze_arrays(sky[chart], a_eff=4., H_eff=.0625, L_com=L_com)
            print(f"Chart {chart}, eta_r(background)=4.0, H_V={y['H_V']:.7f}")
            print("  Slice totals", {k: f"{y[k]:.7e}" for k in ("Om_met","Om_At","Om_York")})
            print("  Metric-TT bins", {m: f"{v[0]:.7e}" for m,v in y["bins"].items() if m<=3})
            for label, key in (("m2", "shell_m2"), ("Free-wave template only", "shell_gw_obs"),
                               ("Mean relative misfit", "shell_fit_res"),("Pooled misfit", "shell_fit_l2")):
                print(f"  {label}", {m: f"{v:.7e}" for m,v in sp[key].items()})
            if chart == "N" and tag == "B1":
                for m, target in enumerate(reference, 1):
                    bias = 100*(sp["shell_gw_obs"][m]/target-1)
                    print(f"  Bin {m} signed template power error {bias:+.5f}%")
        if len(sky) == 2:
            dz = abs(sky["N"]["z"]-sky["S"]["z"])
            print(f"Pointwise |z_N - z_S| max={dz.max():.3e}, rms={np.sqrt(np.mean(dz**2)):.3e}")


if __name__ == "__main__":
    main()
