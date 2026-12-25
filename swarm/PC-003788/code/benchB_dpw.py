#!/usr/bin/env python3
"""
BENCHMARK B: Exact 2nd-order radiation-dominated scalar-induced GW (Domenech-Pi-Wang 2512.15704)
on expanding FLRW a(eta) = eta, written in:
  - Chart N (Newtonian gauge): ds^2 = a^2 [ -e^{2 Phi} d_eta^2 + e^{-2 Phi} (e^h)_{ij} dx^i dx^j ]
    where Phi solves Phi'' + 4 H Phi' - (1/3) lap Phi = 0,
    and   h^{N(2)''}_{ij} + 2 H h^{N(2)'}_{ij} - lap h^{N(2)}_{ij} = 2 Sigma_{ij}^{TT}!
  - Chart S (synchronous-like finite 4D diffeomorphism of Chart N with strong T, L -> HUGE X_{ij}^{tt}, Y_{ij}^{tt}!).
  - Chart S2 (Chart S PLUS nonlinear spatial coordinate warp on Sigma_i itself!).

Tests whether our geodesic-clock (l >= 3, m = +-2) spin-2 extractor:
  1) Gives identical z and spectrum on Chart N and Chart S (canceling X_{ij}^{tt}, Y_{ij}^{tt}!).
  2) Recovers h^{N(2)}_{ij} (and measures honestly any residual emitter-velocity / 2nd-order scalar term!).
  3) Beats Metric-TT, At-TT, and York-TT (which are contaminated in Chart S!).
"""
import os, struct, subprocess, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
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
    K2s = np.where(K2 == 0, 1.0, K2)

    # Exact radiation-era growing mode for Phi_k(eta): 3 * (sin(x)/x^3 - cos(x)/x^2), x = k*eta/sqrt(3)
    # Easier: RK4 evolve in conformal time with exact initial condition Phi(eta_i) = eps*(cos(x) + 0.9*cos(x+y)), Phi'=0!
    Phi = eps * (np.cos(X) + 0.9 * np.cos(X + Y))
    dPhi = np.zeros_like(Phi)
    h = np.zeros((3,3,nx,nx,1))
    dh = np.zeros((3,3,nx,nx,1))

    def d1s(f, ax):
        k = [KX, KY, KZ][ax]
        return np.fft.ifftn(1j * k * np.fft.fftn(f)).real
    def laps(f):
        return np.fft.ifftn(-K2 * np.fft.fftn(f)).real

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

def main():
    # First test with PURE 2nd-order h^{N(2)} AND Phi = 0 (control), THEN WITH Phi != 0!
    for case_name, include_phi in [("B1: Phi=0 + exact SIGW h^{N(2)}", False), ("B2: FULL Phi + SIGW h^{N(2)} (2512.15704 test!)", True)]:
        print(f"\n================================================================")
        print(case_name)
        print(f"================================================================")
        eps = float(sys.argv[1]) if len(sys.argv) > 1 else 0.01  # default weak-field 2nd-order PT: Phi ~ 0.01, h^{N(2)} ~ 1e-4 (100:1 scalar:tensor!)
        L = 2*np.pi; nx = 32; eta_i = 1.0; eta_f = 6.0
        snaps, X, Y, L, nx = solve_2nd_order_rd(L=L, nx=nx, eps=eps, eta_i=eta_i, eta_f=eta_f, nstep=600)
        # Note: in radiation domination, conformal time eta has a(eta) = eta. Use times = eta - eta_i!
        # Let's check exact final h^{N(2)} derivative dh/deta at eta = 5.0 (idx=20)
        times = np.array([s[0] for s in snaps]) - eta_i
        nt = len(snaps)
        print(f"At eta={snaps[20][0]:.2f}: max|Phi|={np.max(np.abs(snaps[20][1])):.4e}, max|h^N|={np.max(np.abs(snaps[20][3])):.4e}, max|h^N'|={np.max(np.abs(snaps[20][4])):.4e}")

        # Build Chart N (conformal time coordinate t = eta - eta_i, a = eta) AND Chart S (finite slicing+shift diff!)
        # Note: choose gauge mode T, L_g vanishing at eta = eta_i (t=0) so Sigma_i matches identically!
        A_g = 0.025
        w1, w2 = 1.4, 1.9
        # Build exact interpolator in eta for Phi(eta, X, Y) and h(eta, X, Y) using 6-pt Lagrange?
        # Even simpler: only pull back with T, L_g that we evaluate on snapshots, using cubic interp in eta via scipy!
        from scipy.interpolate import CubicSpline
        etas = np.array([s[0] for s in snaps])
        Phis = np.stack([s[1] for s in snaps], axis=0) # (nt, nx, nx, 1)
        hs   = np.stack([s[3] for s in snaps], axis=0) # (nt, 3, 3, nx, nx, 1)
        dhs  = np.stack([s[4] for s in snaps], axis=0)
        cs_P = CubicSpline(etas, Phis, axis=0)
        cs_h = CubicSpline(etas, hs, axis=0)
        # Spatial Fourier interp of Phi, h at shifted (etaN, xN, yN):
        # Remember Phi and h only have a tiny number of low-k modes! Spectral eval via DFT at exact shifted coords!
        kx = np.fft.fftfreq(nx, d=1.0/nx) # integer modes!
        ky = np.fft.fftfreq(nx, d=1.0/nx)
        KX, KY = np.meshgrid(kx, ky, indexing="ij")
        def eval_N_at(etaN, xN, yN):
            # Evaluate cs_P, cs_h at each point's etaN (clipped to range), then 2D trig interp using low-k modes (|k|<=4)
            # Fast: only modes with |kx|<=4, |ky|<=4 (since Phi has k=(1,0),(1,1) -> h has k<=2!)
            out_g = np.zeros(xN.shape + (4,4))
            # For Chart N, etaN is uniform; for Chart S, etaN varies pointwise -> loop over unique/slice or low-mode sum!
            # Actually evaluate cs_P(etaN) pointwise is easy with CubicSpline? Only if scalar eta, so use np.clip + polynomial!
            et_flat = np.clip(etaN.ravel(), etas[0], etas[-1])
            # Evaluate Fourier coeffs at et_flat: for modes |kx|<=3, |ky|<=3 only (~49 modes)
            x_flat = xN.ravel(); y_flat = yN.ravel()
            a2 = et_flat**2
            if include_phi:
                P_modes = np.fft.fft2(cs_P(et_flat), axes=(1,2)) / (nx*nx) # wait: cs_P expects 1D array, returns (M, nx, nx, 1) -> too big!
            # Smarter: precompute CubicSpline of the 25 nonzero Fourier modes!
            return None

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

        # Save snapshots for t in [0, 4.6] (keep safely inside [eta_i, eta_f] even with T!)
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

        tag = "B1" if not include_phi else "B2"
        pN = f".tmp/PC-003788/bench{tag}_N.bin"
        pS = f".tmp/PC-003788/bench{tag}_S.bin"
        build(False, pN); build(True, pS)
        _, _, _, Jt = map_and_J(np.full_like(X, 3.0), X, Y)
        print(f"  Diffeo min det(J) at t=3.0: {np.min(np.linalg.det(Jt)):.4f}")

        # In FLRW a(eta) = eta, proper time tau(eta) = 0.5*(eta^2 - eta_i^2)!
        # For eta_r = 4.0 (t_r = 3.0), tau_r = 0.5*(16 - 1) = 7.5!
        # Wait: at eta=4.0, a=4.0, physical wavelength of k=(2,1) is 2*pi*4/sqrt(5) = 11.2, so R = 8.0 covers ~0.7 wavelength!
        # Choose tau_r = 7.5 (eta_r = 4.0), R = 3.0 (goes back to eta_e ~ 2.0, t_e ~ 1.0)!
        sN = f".tmp/PC-003788/bench{tag}_skyN.bin"
        sS = f".tmp/PC-003788/bench{tag}_skyS.bin"
        for p, s in [(pN, sN), (pS, sS)]:
            subprocess.run([".tmp/PC-003788/geodesic_clock", p, "sky", s, "7.5", "3.0", "8", "8", "1", "12", "12", "0.12", "0.06"],
                           env={**os.environ, "OMP_NUM_THREADS": "2"}, check=True)
        skN = es.load_sky(sN); skS = es.load_sky(sS)
        dz = np.abs(skN["z"] - skS["z"])
        print(f"Pointwise |z_N - z_S|: max={dz.max():.3e}, rms={np.sqrt(np.mean(dz**2)):.3e}")

        # Exact Newtonian-gauge Omega_GW^{(2)} at eta_r = 4.0 (t_r = 3.0, idx=15):
        yN = yt.compute_standard_and_york(pN, idx=15)
        yS = yt.compute_standard_and_york(pS, idx=15)
        a_r = 4.0; H_r = 1.0 / (a_r**2) # exact FLRW H = a'/a^2 = 1/eta^2 = 1/16 = 0.0625!
        L_com = 4.0 - (4.0**3 - 3.0*4.0*3.0)**(1.0/3.0)
        rN = es.analyze_sky(sN, a_eff=a_r, H_eff=H_r, L_com=L_com)
        rS = es.analyze_sky(sS, a_eff=a_r, H_eff=H_r, L_com=L_com)
        print(f"Exact FLRW at eta=4.0: a={a_r:.3f}, H={H_r:.5f} | measured H_V(N)={yN['H_V']:.5f}, H_V(S)={yS['H_V']:.5f}")
        print(f"  Metric-TT  Om_met:  N = {yN['Om_met']:.6e} | S = {yS['Om_met']:.6e} (S/N = {yS['Om_met']/yN['Om_met']:.2f}x)")
        print(f"  At-TT      Om_At:   N = {yN['Om_At']:.6e}  | S = {yS['Om_At']:.6e}  (S/N = {yS['Om_At']/yN['Om_At']:.2f}x)")
        print(f"  York-TT    Om_York: N = {yN['Om_York']:.6e} | S = {yS['Om_York']:.6e} (S/N = {yS['Om_York']/yN['Om_York']:.2f}x)")
        print(f"  True h^N(2) bins:   { {m: f'{v[0]:.4e}' for m,v in yN['bins'].items() if m<=3} }")
        print(f"  OURS m2:    N = { {m: f'{v:.4e}' for m,v in rN['shell_m2'].items()} }")
        print(f"              S = { {m: f'{v:.4e}' for m,v in rS['shell_m2'].items()} }")
        print(f"  OURS gw_obs:N = { {m: f'{v:.4e}' for m,v in rN['shell_gw_obs'].items()} }")
        print(f"              S = { {m: f'{v:.4e}' for m,v in rS['shell_gw_obs'].items()} }")

if __name__ == "__main__":
    main()
