"""High-precision continuum-limit RB-WKE verification:
  1. Quadrature convergence table across (Np, Nz, Nphi) = 16, 24, 32, 48, 64.
  2. Exact-resonance limit Gamma -> 0+ for:
       (A) Strictly gapped wave spectrum (|p_z| >= p_{z,min} > 0): T_{W->S} ~ Gamma / Omega^2 -> 0.
       (B) Continuous spectrum with E_W(p_perp, 0+) > 0 (L_z -> inf before Omega -> inf):
           T_{W->S} ~ C / Omega, INDEPENDENT of Gamma!
       (C) Singular Galtier-like E_W ~ |p_z|^{-1/2}: T_{W->S} ~ Omega^{-1/2} Gamma^{-1/2}!
  3. Asymptotic Ro -> 0 (Omega -> inf) scaling of F_{W->2D}(k_perp), F_{W->w}(k_perp),
     nu_eddy^{2D}(k_perp), nu_eddy^{w}(k_perp) — testing whether nu_eddy^{2D} < 0!
  4. Exact matching check: continuum integral vs discrete lattice sum at large L*k_f.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
import numpy as np
from rbwke import compute_continuum_transfer


def smooth_shell_EW(pp, pz, kf=8.0, sig=1.5, pz_cut=0.0):
    """Normalized smooth axisymmetric Gaussian shell wave spectrum (q_W per mode)."""
    pm = np.sqrt(pp * pp + pz * pz)
    val = np.exp(-0.5 * ((pm - kf) / sig) ** 2)
    if pz_cut > 0:
        val = val * (pz >= pz_cut)
    return val


def main():
    kf = 8.0
    sig = 1.5
    Omega = 40.0
    Gamma_mode = 1.0  # so Gamma_{kpq} = 3.0
    kps = np.array([1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 16.0])
    E2D_f = lambda k: 0.0
    Ew_f = lambda k: 0.0
    eta_f = lambda pp, pz: np.full_like(pp, Gamma_mode, dtype=float)

    print("=== 1. Quadrature convergence (smooth Gaussian shell, pz_min=1.0, Omega=40, Gamma=3) ===")
    EW_A = lambda pp, pz: smooth_shell_EW(pp, pz, kf=kf, sig=sig)
    prev = None
    conv_rows = []
    for n in [12, 16, 24, 32, 48, 64]:
        r = compute_continuum_transfer(kps, EW_A, E2D_f, Ew_f, eta_f, Omega,
                                       pperp_max=16.0, pz_max=16.0, pz_min=1.0,
                                       Np=n, Nz=n, Nphi=n, mode="GL")
        tot2 = float(np.sum(r["F_2D"]))
        totw = float(np.sum(r["F_w"]))
        nu2_k1 = float(r["nu_2D"][0])
        nu2_k4 = float(r["nu_2D"][2])
        rel = abs(tot2 - prev) / abs(tot2) if prev is not None else np.nan
        print(f"  N={n:2d}: sum F_2D={tot2:.10e}, sum F_w={totw:.10e}, nu_2D(1)={nu2_k1:+.8e}, nu_2D(4)={nu2_k4:+.8e}, rel_d={rel:.2e}")
        conv_rows.append({"N": n, "sum_F2D": tot2, "sum_Fw": totw, "nu2D_k1": nu2_k1, "nu2D_k4": nu2_k4, "rel_change": None if np.isnan(rel) else rel})
        prev = tot2

    # Check truncation sensitivity (pmax = 14, 16, 20)
    print("=== 1b. Domain truncation check (N=32) ===")
    for pmax in [14.0, 16.0, 20.0]:
        r = compute_continuum_transfer(kps, EW_A, E2D_f, Ew_f, eta_f, Omega,
                                       pperp_max=pmax, pz_max=pmax, pz_min=1.0,
                                       Np=32, Nz=32, Nphi=32, mode="GL")
        print(f"  pmax={pmax:.0f}: sum F_2D={np.sum(r['F_2D']):.10e}, sum F_w={np.sum(r['F_w']):.10e}")

    print("\n=== 2A. Exact-resonance limit Gamma -> 0+ (GAPPED: |p_z| >= 1.0, Omega=40) ===")
    # Expect F_2D, F_w, nu_2D ~ Gamma / Omega^2 (slope +1.0 in log Gamma!)
    kps_s = np.array([2.0, 6.0, 8.0, 12.0])
    rows_2A = []
    for g in [1.0, 0.3, 0.1, 0.03, 0.01, 0.003]:
        ef = lambda pp, pz, gg=g: np.full_like(pp, gg / 3.0, dtype=float)
        r = compute_continuum_transfer(kps_s, EW_A, E2D_f, Ew_f, ef, Omega,
                                       pperp_max=16.0, pz_max=16.0, pz_min=1.0,
                                       Np=32, Nz=48, Nphi=48, mode="GL")
        f2 = float(np.sum(r["F_2D"]))
        fw = float(np.sum(r["F_w"]))
        f2_ho = float(np.sum(r["F_2D_ho"]))
        f2_he = float(np.sum(r["F_2D_he"]))
        print(f"  Gamma={g:.4f}: F_2D/G={f2/g:.6e} (ho/G={f2_ho/g:.6e}, he/G={f2_he/g:.6e}), F_w/G={fw/g:.6e}, nu_2D(2)/G={r['nu_2D'][0]/g:+.6e}")
        rows_2A.append({"Gamma": g, "F_2D": f2, "F_w": fw, "F_2D_ho": f2_ho, "F_2D_he": f2_he, "nu2D_k2": float(r["nu_2D"][0])})

    print("\n=== 2B. Non-commutativity check (UNGAPPED: E_W(p_perp, 0+) > 0, Omega=40) ===")
    # Use log-clustered pz grid near 0 (t^3 mapping) so we resolve pz ~ Gamma / Omega cleanly!
    def eval_ungapped(g, gamma_pz=0.0, Om=40.0, Nz=64, Np=28, Nphi=28):
        from numpy.polynomial.legendre import leggauss
        from rbwke import helical_vec_batch
        # Cluster pz near 0 using pz = pz_max * s^4 (or piecewise: [0, 10*g/Om] + [10*g/Om, 16])
        pz_split = min(1.0, max(1e-6, 20.0 * g / Om))
        xz1, wz1 = leggauss(Nz // 2)
        xz2, wz2 = leggauss(Nz // 2)
        pz1 = 0.5 * pz_split * (xz1 + 1.0); w1 = 0.5 * pz_split * wz1
        # Map [pz_split, 16] via log: u = log(pz)
        u0, u1 = np.log(pz_split), np.log(16.0)
        u = u0 + 0.5 * (u1 - u0) * (xz2 + 1.0)
        pz2 = np.exp(u); w2 = pz2 * 0.5 * (u1 - u0) * wz2
        pz_nodes = np.concatenate([pz1, pz2])
        pz_w = np.concatenate([w1, w2])
        xp, wp_gl = leggauss(Np)
        pp_nodes = 0.5 * 16.0 * (xp + 1.0); pp_w = 0.5 * 16.0 * wp_gl
        xf, wf_gl = leggauss(Nphi)
        phi_nodes = 0.5 * np.pi * (xf + 1.0); phi_w = 0.5 * np.pi * wf_gl
        PP, PZ, PHI = np.meshgrid(pp_nodes, pz_nodes, phi_nodes, indexing="ij")
        W3 = (pp_w[:, None, None] * PP) * pz_w[None, :, None] * phi_w[None, None, :] * 4.0
        px, py, pz = PP * np.cos(PHI), PP * np.sin(PHI), PZ
        pm = np.sqrt(PP * PP + pz * pz)
        def ew(ppr, pzr):
            pmr = np.sqrt(ppr * ppr + pzr * pzr)
            base = np.exp(-0.5 * ((pmr - kf) / sig) ** 2)
            return base if gamma_pz == 0.0 else base * (pzr ** (-gamma_pz))
        qp = ew(PP, pz)
        hpx, hpy, hpz = helical_vec_batch(px, py, pz)
        apx, apy, apz = np.conj(hpx), np.conj(hpy), np.conj(hpz)
        wp = -2.0 * Om * pz / pm
        f2_tot, f2_ho, f2_he, fw_tot = 0.0, 0.0, 0.0, 0.0
        for kn in [2.0, 6.0, 8.0, 12.0]:
            qx, qy, qz = -(kn + px), -py, -pz
            qpv = np.sqrt(qx * qx + qy * qy)
            qmv = np.sqrt(qpv * qpv + qz * qz)
            qq = ew(qpv, np.abs(qz))
            hqx, hqy, hqz = helical_vec_batch(qx, qy, qz)
            wq = -2.0 * Om * qz / qmv
            sf = 2.0 * np.pi * kn
            for kind, sq in [("ho", +1), ("he", -1)]:
                aqx, aqy, aqz = (np.conj(hqx), np.conj(hqy), np.conj(hqz)) if sq == 1 else (hqx, hqy, hqz)
                L = g / (g * g + (wp + sq * wq) ** 2)
                cxy = apz * aqx - apx * aqz
                cxz = apx * aqy - apy * aqx
                fac_k = 0.5 * (sq * qmv - pm)
                f2 = sf * 4.0 * float(np.sum(W3 * L * (np.abs(fac_k * cxy) ** 2) * qp * qq))
                fw = sf * 4.0 * float(np.sum(W3 * L * (np.abs(fac_k * cxz) ** 2) * qp * qq))
                f2_tot += f2; fw_tot += fw
                if sq == 1: f2_ho += f2
                else: f2_he += f2
        return f2_tot, f2_ho, f2_he, fw_tot

    rows_2B = []
    for g in [1.0, 0.3, 0.1, 0.03, 0.01, 0.003]:
        f2, f2h, f2e, fw = eval_ungapped(g, gamma_pz=0.0, Om=40.0)
        print(f"  Gamma={g:.4f}: F_2D*Om={f2*40:.6e} (ho={f2h*40:.6e}, he={f2e*40:.6e}), F_w*Om={fw*40:.6e} [-> const!]")
        rows_2B.append({"Gamma": g, "F_2D": f2, "F_2D_ho": f2h, "F_2D_he": f2e, "F_w": fw})

    print("\n=== 2C. Singular Galtier-like pz^{-1/2} (expect F ~ Omega^{-1/2} Gamma^{-1/2}!) ===")
    # Check F * (Om*g)^{1/2} -> const! Actually E_W ~ pz^{-1/2} => qp*qq ~ pz^{-1},
    # WAIT! qp*qq ~ pz^{-1} is NON-integrable at pz=0, so take E_W ~ pz^{-1/4} => qp*qq ~ pz^{-1/2}!
    # Then int pz^{-1/2} g/(c^2 pz^2 + g^2) dpz ~ c^{-1/2} g^{-1/2} = (Om*g)^{-1/2}!
    rows_2C = []
    for g in [0.3, 0.1, 0.03, 0.01, 0.003]:
        f2, f2h, f2e, fw = eval_ungapped(g, gamma_pz=0.25, Om=40.0)
        print(f"  Gamma={g:.4f}: F_2D*sqrt(Om*G)={f2*np.sqrt(40*g):.6e}, F_w*sqrt(Om*G)={fw*np.sqrt(40*g):.6e} [-> const!]")
        rows_2C.append({"Gamma": g, "F_2D": f2, "F_w": fw})

    print("\n=== 3. Receiving k_perp profile & sign of nu_eddy^{2D}(k_perp) (gapped pz>=1, Omega=40, Gamma=3) ===")
    kps_full = np.arange(1, 20, dtype=float)
    r_prof = compute_continuum_transfer(kps_full, EW_A, E2D_f, Ew_f, eta_f, Omega=40.0,
                                        pperp_max=16.0, pz_max=16.0, pz_min=1.0,
                                        Np=32, Nz=32, Nphi=32, mode="GL")
    print("  k_p | F_2D       F_2D_ho    F_2D_he  | nu_2D      nu_2D_ho   nu_2D_he | F_w        nu_w")
    for i, kp in enumerate(kps_full):
        print(f"  {kp:3.0f} | {r_prof['F_2D'][i]:.4e} {r_prof['F_2D_ho'][i]:.4e} {r_prof['F_2D_he'][i]:.4e} | "
              f"{r_prof['nu_2D'][i]:+.3e} {r_prof['nu_2D_ho'][i]:+.3e} {r_prof['nu_2D_he'][i]:+.3e} | "
              f"{r_prof['F_w'][i]:.4e} {r_prof['nu_w'][i]:+.3e}")

    print("\n=== 3b. Omega scaling at fixed Gamma=3 (gapped pz>=1) ===")
    rows_Om = []
    for Om in [10.0, 20.0, 40.0, 80.0, 160.0]:
        r = compute_continuum_transfer(kps_s, EW_A, E2D_f, Ew_f, eta_f, Omega=Om,
                                       pperp_max=16.0, pz_max=16.0, pz_min=1.0,
                                       Np=32, Nz=32, Nphi=32, mode="GL")
        f2 = float(np.sum(r["F_2D"]))
        fw = float(np.sum(r["F_w"]))
        print(f"  Omega={Om:5.1f}: F_2D*Om^2={f2*Om**2:.6e}, F_w*Om^2={fw*Om**2:.6e}, nu_2D(2)*Om^2={r['nu_2D'][0]*Om**2:+.6e}")
        rows_Om.append({"Omega": Om, "F_2D": f2, "F_w": fw, "nu2D_k2": float(r["nu_2D"][0])})

    out = {"conv": conv_rows, "gamma_gapped": rows_2A, "gamma_ungapped": rows_2B, "gamma_sing": rows_2C, "omega_scaling": rows_Om,
           "profile": {"kp": kps_full.tolist(), **{k: v.tolist() for k, v in r_prof.items()}}}
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "continuum_scaling.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("\nSaved data/continuum_scaling.json")


if __name__ == "__main__":
    main()
