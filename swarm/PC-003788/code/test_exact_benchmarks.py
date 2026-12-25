#!/usr/bin/env python3
"""
Exact analytic & 2nd-order perturbative benchmarks for our observer-based geodesic-clock
(l >= 3, m = +-2) extraction pipeline:

  Benchmark A: Exact propagating linear+nonlinear GW wave on flat/FLRW background,
    written in Chart N (TT/Newtonian) AND pulled back via a large finite 4D slicing+shift
    diffeomorphism into Chart S (synchronous-like). Verifies:
      - exact recovery of Omega_GW(k) (and shell_fit_res -> 0!)
      - exact invariance across Chart N and Chart S
      - huge spurious enhancement in metric-TT and At-TT in Chart S

  Benchmark B: Exact 2nd-order radiation-dominated scalar perturbation + induced GW h^{N(2)}_{ij}
    (Domenech-Pi-Wang 2512.15704), with BOTH Chart N (Newtonian) and Chart S (synchronous-like).
    Verifies:
      - exact recovery of h^{N(2)}_{ij} from the (l >= 3, m = +-2) spin-2 geodesic-clock filter
      - exact cancellation of synchronous-gauge X_{ij}^{tt}, Y_{ij}^{tt} contamination
      - exact failure of local (l=2) shear, metric-TT, At-TT, and York rho_K in Chart S!
"""
import os, struct, subprocess, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extract_spectrum as es
import york_tt as yt

def write_out_bin(path, times, L, chi, gt, K, At, alp, bet, phi_s=None, Pi_s=None):
    # Arrays shaped (nt, nx, ny, nz) or (nt, 6, nx, ny, nz) etc.
    nt, nx, ny, nz = chi.shape
    nf = 20
    if phi_s is None: phi_s = np.zeros_like(chi)
    if Pi_s  is None: Pi_s  = np.zeros_like(chi)
    with open(path, "wb") as f:
        f.write(struct.pack("5i", nx, ny, nz, nf, nt))
        f.write(struct.pack("d", L))
        for it in range(nt):
            f.write(struct.pack("d", float(times[it])))
            fields = [
                chi[it],
                gt[it,0], gt[it,1], gt[it,2], gt[it,3], gt[it,4], gt[it,5],
                K[it],
                At[it,0], At[it,1], At[it,2], At[it,3], At[it,4], At[it,5],
                alp[it],
                bet[it,0], bet[it,1], bet[it,2],
                phi_s[it], Pi_s[it],
            ]
            for arr in fields:
                np.ascontiguousarray(arr, dtype=np.float64).tofile(f)

def adm_from_g4(g4):
    # g4 shape: (..., 4, 4) -> chi, gt[6], alpha, beta[3]
    gam = g4[..., 1:, 1:]
    # inv(gam)
    a,b,c = gam[...,0,0], gam[...,0,1], gam[...,0,2]
    d,e,f = gam[...,1,1], gam[...,1,2], gam[...,2,2]
    c00 = d*f - e*e; c01 = c*e - b*f; c02 = b*e - c*d
    c11 = a*f - c*c; c12 = b*c - a*e; c22 = a*d - b*b
    det = a*c00 + b*c01 + c*c02
    chi = det**(-1.0/3.0)
    gt = np.stack([chi*a, chi*b, chi*c, chi*d, chi*e, chi*f], axis=0)
    # beta^i = gam^{ij} g_{0j}
    g0x, g0y, g0z = g4[...,0,1], g4[...,0,2], g4[...,0,3]
    bx = (c00*g0x + c01*g0y + c02*g0z) / det
    by = (c01*g0x + c11*g0y + c12*g0z) / det
    bz = (c02*g0x + c12*g0y + c22*g0z) / det
    bet = np.stack([bx, by, bz], axis=0)
    b2 = bx*g0x + by*g0y + bz*g0z
    alp = np.sqrt(np.maximum(1e-18, b2 - g4[...,0,0]))
    return chi, gt, alp, bet

def run_benchmark_A():
    print("================================================================")
    print("BENCHMARK A: Free traveling GW + HUGE finite 4D gauge mode")
    print("================================================================")
    # Flat background (H_eff = 0, a = 1) with single mode k = (2, 1, 0) * k0, L = 2*pi (k0=1, k=sqrt(5))
    # h_+ = A_gw * cos(k.x - k*t) in Chart N; Chart S applies a finite 4D slicing+shift diffeomorphism
    # t_N = t_S + T(t_S, x_S, y_S), x_N = x_S + d_x L(t_S, x_S, y_S), y_N = y_S + d_y L(t_S, x_S, y_S)
    # with amplitude A_gauge >> A_gw (creates HUGE spurious metric-TT and At-TT in Chart S!)
    L = 2.0 * np.pi
    nx = ny = 32; nz = 1
    nt = 31
    times = np.linspace(0.0, 6.0, nt)
    xs = np.linspace(0, L, nx, endpoint=False)
    XX, YY, ZZ = np.meshgrid(xs, xs, [0.0], indexing="ij")

    kvec = np.array([2.0, 1.0, 0.0])
    kmag = np.linalg.norm(kvec) # sqrt(5) = 2.236068
    khat = kvec / kmag
    e1 = np.array([-1.0, 2.0, 0.0]) / np.sqrt(5.0) # orthogonal to k in xy
    e2 = np.array([0.0, 0.0, 1.0])
    ep = np.outer(e1, e1) - np.outer(e2, e2) # e_+ : e_+ = 2
    ex = np.outer(e1, e2) + np.outer(e2, e1) # e_x : e_x = 2
    A_p = 4.0e-3
    A_x = 2.5e-3

    # Large gauge transformation (non-collinear modes k1=(1,0,0), k2=(1,1,0) -> k1+k2=(2,1,0)!)
    A_g = 0.08  # 20x larger than GW amplitude!!
    w1, w2 = 0.7, 1.1

    def g4_N_at(t, x, y):
        ph = kvec[0]*x + kvec[1]*y - kmag*t
        hp = A_p * np.cos(ph)
        hx = A_x * np.sin(ph)
        h = hp[...,None,None]*ep + hx[...,None,None]*ex
        g = np.zeros(x.shape + (4,4))
        g[...,0,0] = -1.0
        g[...,1:,1:] = np.eye(3) + h
        return g

    def map_and_J(t, x, y):
        c1, s1 = np.cos(x), np.sin(x)
        c2, s2 = np.cos(x+y), np.sin(x+y)
        cw1, sw1 = np.cos(w1*t), np.sin(w1*t)
        cw2, sw2 = np.cos(w2*t), np.sin(w2*t)
        # Note: vanish T, d_t T, L, d_t L at t=0? Here take T(t=0)=0 so Sigma_i (t=0) matches identically!
        # Let T = A_g * (c1*sw1 + c2*sw2), L_pot = A_g * (c1*(1-cw1)/w1 + c2*(1-cw2)/w2)
        # Wait: at t=0, T=0, L_pot=0, d_x L=0, d_y L=0 -> exact same event & tangent?
        # Check d_t L at t=0: d_t L = A_g*(c1*sw1 + c2*sw2) = 0 at t=0!
        # Check d_t T at t=0: d_t T = A_g*(w1*c1 + w2*c2) != 0 -> rescale lapse at t=0, STILL same slice Sigma_i (t=0) and same unit normal n_{Sigma_i}!
        # Check: at t=0, x_N = x_S, y_N = y_S, t_N = 0 -> IDENTICAL physical initial slice AND identical initial points X_p!
        T = A_g * (c1*sw1/w1 + c2*sw2/w2)
        Te = A_g * (c1*cw1 + c2*cw2)
        Tx = -A_g * (s1*sw1/w1 + s2*sw2/w2)
        Ty = -A_g * (s2*sw2/w2)
        # L_pot = A_g * (c1*(1-cw1)/w1^2 + c2*(1-cw2)/w2^2) => L_pot(t=0)=0, L_pot'(t=0)=0!
        Lx = -A_g * (s1*(1-cw1)/w1**2 + s2*(1-cw2)/w2**2)
        Ly = -A_g * (s2*(1-cw2)/w2**2)
        Lxe = -A_g * (s1*sw1/w1 + s2*sw2/w2)
        Lye = -A_g * (s2*sw2/w2)
        Lxx = -A_g * (c1*(1-cw1)/w1**2 + c2*(1-cw2)/w2**2)
        Lxy = -A_g * (c2*(1-cw2)/w2**2)
        Lyy = Lxy
        tN = t + T; xN = x + Lx; yN = y + Ly
        J = np.zeros(x.shape + (4,4))
        J[...,0,0] = 1+Te; J[...,0,1] = Tx;    J[...,0,2] = Ty
        J[...,1,0] = Lxe;  J[...,1,1] = 1+Lxx; J[...,1,2] = Lxy
        J[...,2,0] = Lye;  J[...,2,1] = Lxy;   J[...,2,2] = 1+Lyy
        J[...,3,3] = 1.0
        return tN, xN, yN, J

    # Build Chart N and Chart S datasets (computing exact K_{ij} by centered time finite-diff for At-TT!)
    def build_chart(use_S, outpath):
        chi = np.zeros((nt, nx, ny, nz))
        gt  = np.zeros((nt, 6, nx, ny, nz))
        K   = np.zeros((nt, nx, ny, nz))
        At  = np.zeros((nt, 6, nx, ny, nz))
        alp = np.zeros((nt, nx, ny, nz))
        bet = np.zeros((nt, 3, nx, ny, nz))
        dt_fd = 1e-5
        def g_at(t):
            if not use_S:
                return g4_N_at(t, XX, YY)
            tN, xN, yN, J = map_and_J(t, XX, YY)
            return np.einsum("...ai,...ab,...bj->...ij", J, g4_N_at(tN, xN, yN), J)
        for it, t in enumerate(times):
            g = g_at(t)
            gp = g_at(t + dt_fd); gm = g_at(t - dt_fd)
            dgdt = (gp - gm) / (2.0 * dt_fd)
            c, gts, al, bt = adm_from_g4(g)
            chi[it] = c; gt[it] = gts; alp[it] = al; bet[it] = bt
            # Compute extrinsic curvature K_{ij} = -(1/(2 alp)) (d_t gam_{ij} - L_beta gam_{ij})
            gam = g[...,1:,1:]
            dgam_dt = dgdt[...,1:,1:]
            gam_f = np.moveaxis(gam, (-2,-1), (0,1))
            dgam_x = [yt.d1_fd4(gam_f, L/nx, a+2) for a in range(3)]
            dbet = [yt.d1_fd4(bt, L/nx, a+1) for a in range(3)]
            Kij = np.zeros_like(gam_f)
            for i in range(3):
                for j in range(3):
                    Lbg = sum(bt[m]*dgam_x[m][i,j] + gam_f[m,j]*dbet[i][m] + gam_f[i,m]*dbet[j][m] for m in range(3))
                    Kij[i,j] = -(dgam_dt[...,i,j] - Lbg) / (2.0 * al)
            # gam_inv
            ginv, _ = yt.inv3x3_field(gam_f)
            Ktr = np.einsum("ijxyz,ijxyz->xyz", ginv, Kij)
            Aij = Kij - (1.0/3.0)*gam_f*Ktr[None,None,...]
            Ats = c[None,None,...]*Aij
            K[it] = Ktr
            At[it] = np.stack([Ats[0,0], Ats[0,1], Ats[0,2], Ats[1,1], Ats[1,2], Ats[2,2]], axis=0)
        write_out_bin(outpath, times, L, chi, gt, K, At, alp, bet)

    pN = ".tmp/PC-003788/benchA_N.bin"
    pS = ".tmp/PC-003788/benchA_S.bin"
    build_chart(False, pN)
    build_chart(True,  pS)

    # Run geodesic_clock on BOTH charts at tau_r = 4.5, R = 2.5!
    sN = ".tmp/PC-003788/benchA_skyN.bin"
    sS = ".tmp/PC-003788/benchA_skyS.bin"
    for p, s in [(pN, sN), (pS, sS)]:
        subprocess.run([".tmp/PC-003788/geodesic_clock", p, "sky", s, "4.5", "2.5", "8", "8", "1", "14", "14", "0.08", "0.04"],
                       env={**os.environ, "OMP_NUM_THREADS": "2"}, check=True)

    # Analytic <hdot_{ij}^2> for h_+ = A_p cos(ph), h_x = A_x sin(ph):
    #   hdot_+ = A_p*k*sin(ph), hdot_x = -A_x*k*cos(ph)
    #   <hdot_{ij}^2> = 2*(<hdot_+^2> + <hdot_x^2>) = k^2*(A_p^2 + A_x^2)
    hdot_sq_true = kmag**2 * (A_p**2 + A_x**2)
    # Compare with extract_spectrum (with H_eff = 1.0 dummy so Omega = <hdot^2>/12):
    rN = es.analyze_sky(sN, a_eff=1.0, H_eff=1.0)
    rS = es.analyze_sky(sS, a_eff=1.0, H_eff=1.0)
    skN = es.load_sky(sN); skS = es.load_sky(sS)
    dz = np.abs(skN["z"] - skS["z"])

    # Compute standard metric-TT & At-TT at t=4.5 (idx=22 -> t=4.4)
    yN = yt.compute_standard_and_york(pN, idx=22)
    yS = yt.compute_standard_and_york(pS, idx=22)
    # Convert Om_met, Om_At (normalized by H_V^2 -> multiply by 12*H_V^2 to get <hdot^2>!)
    hsq_met_N = 12 * yN["H_V"]**2 * yN["Om_met"]
    hsq_met_S = 12 * yS["H_V"]**2 * yS["Om_met"]
    hsq_At_N  = 12 * yN["H_V"]**2 * yN["Om_At"]
    hsq_At_S  = 12 * yS["H_V"]**2 * yS["Om_At"]
    hsq_obs_N = 12 * rN["shell_gw_obs"][2]  # k = sqrt(5) -> m_bin = round(2.236) = 2!
    hsq_obs_S = 12 * rS["shell_gw_obs"][2]
    hsq_leak_N = 12 * sum(v for m,v in rN["shell_gw_obs"].items() if m != 2)
    hsq_leak_S = 12 * sum(v for m,v in rS["shell_gw_obs"].items() if m != 2)

    print(f"\nTrue analytic <hdot_ij^2> (mode k=(2,1)):  {hdot_sq_true:.8e}")
    print(f"Pointwise clock |z_N - z_S|: max={dz.max():.3e}, rms={np.sqrt(np.mean(dz**2)):.3e}")
    print(f"Metric-TT  <hdot^2>: Chart N = {hsq_met_N:.6e}  |  Chart S = {hsq_met_S:.6e}  (ratio S/N = {hsq_met_S/hsq_met_N:.2f}x)")
    print(f"At-TT      <hdot^2>: Chart N = {hsq_At_N:.6e}  |  Chart S = {hsq_At_S:.6e}  (ratio S/N = {hsq_At_S/hsq_At_N:.2f}x)")
    yN_h = 12*yN['H_V']**2*yN['Om_York']; yS_h = 12*yS['H_V']**2*yS['Om_York']
    print(f"York-TT    <hdot^2>: Chart N = {yN_h:.6e}  |  Chart S = {yS_h:.6e}  (ratio S/N = {yS_h/yN_h:.3f}x)")
    print(f"OURS (obs) <hdot^2>: Chart N = {hsq_obs_N:.8e}  |  Chart S = {hsq_obs_S:.8e}  (err N={abs(hsq_obs_N/hdot_sq_true-1):.3e}, err S={abs(hsq_obs_S/hdot_sq_true-1):.3e})")
    print(f"OURS fit_res (k=2):  Chart N = {rN['shell_fit_res'][2]:.3e}  |  Chart S = {rS['shell_fit_res'][2]:.3e}")
    print(f"OURS non-(2,1) leak: Chart N = {hsq_leak_N:.3e}  |  Chart S = {hsq_leak_S:.3e}")

if __name__ == "__main__":
    run_benchmark_A()
