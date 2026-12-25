#!/usr/bin/env python3
"""Deep inspection of W_c(nu), gap eigenvector Delta(w, xi), and lambda(T) for Bi2Se3."""
import numpy as np
import dirac_rpa as dr
import eliashberg as el


def main():
    n = 1.4e20
    T38 = 3.8 * dr.KB_EV
    print("=== 1. W_c(kF, kF; i*nu) vs nu at n=1.4e20 cm^-3 (EF=343.4 meV, wp=140 meV, wLO~18 meV) ===")
    sol_f = el.DiracEliashbergSolver(n, mode="full")
    sol_p = el.DiracEliashbergSolver(n, mode="plasmon_only")
    sol_ph = el.DiracEliashbergSolver(n, mode="phonon_only")
    # Compute clean angular average over q in [q_lo, 2*pF] at p = p' = pF (q_lo = 0.005 * pF ~ w_0/v_F!)
    pF = sol_f.pF
    gx, wx = np.polynomial.legendre.leggauss(64)
    q_lo = 0.005 * pF
    lq = 0.5 * (np.log(2*pF) - np.log(q_lo)) * gx + 0.5 * (np.log(2*pF) + np.log(q_lo))
    qs = np.exp(lq)
    wt = (qs**2) * (0.5 * (np.log(2*pF) - np.log(q_lo)) * wx) / (2 * pF**2)
    xs = np.clip(1.0 - qs**2 / (2 * pF**2), -1.0, 1.0)
    F_g = sol_f._channel_form_factor(pF, pF, xs, "A1g")
    F_u = sol_f._channel_form_factor(pF, pF, xs, "A1u")
    F_e = sol_f._channel_form_factor(pF, pF, xs, "Eu")
    print(f"{'nu(meV)':>9} {'nu/EF':>6} {'full_A1g':>9} {'pl_A1g':>8} {'ph_A1g':>8} {'full_A1u':>9} {'pl_A1u':>8} {'pl_Eu':>8}")
    for nu_meV in [0.0, 2.0, 5.0, 10.0, 15.0, 25.0, 40.0, 70.0, 100.0, 150.0, 250.0, 350.0, 700.0, 1500.0, 5000.0]:
        nu = nu_meV * 1e-3
        wf = sol_f.W_dim(qs, nu)
        wp = sol_p.W_dim(qs, nu)
        wph = sol_ph.W_dim(qs, nu)
        print(f"{nu_meV:9.1f} {nu/sol_f.EF:6.3f} {np.sum(wf*F_g*wt):9.4f} {np.sum(wp*F_g*wt):8.4f} {np.sum(wph*F_g*wt):8.4f} {np.sum(wf*F_u*wt):9.4f} {np.sum(wp*F_u*wt):8.4f} {np.sum(wp*F_e*wt):8.4f}")

    print("\n=== 2. Gap eigenvector Delta(i*w_n, xi=0) (plasmon_only A1g, T=3.8 K, cut=1.0 EF) ===")
    lam, info = sol_p.solve(T38, channel="A1g", E_cut_EF=1.0, w_cut_EF=1.0,
                            M_disc=16, n_log=32, n_xi=16, n_ang=24, return_details=True)
    ws, d0, z0 = info["ws"], info["delta"][:, info["ikF"]], info["Z"][:, info["ikF"]]
    print(f"lam={lam:+.5f}, Z(0)={z0[0]:.4f}")
    for i in np.linspace(0, len(ws)-1, 14, dtype=int):
        print(f"  w={ws[i]*1e3:7.2f} meV ({ws[i]/sol_p.EF:.3f} EF): Delta={d0[i]:+8.4f}, Z={z0[i]:.4f}")

    print("\n=== 3. Temperature scan lambda(T) at n=1.4e20 cm^-3 (cut = 1.0 EF vs 15.0 EF) ===")
    Ts = [0.001, 0.01, 0.1, 0.5, 1.0, 3.8, 10.0, 30.0, 100.0]
    for cut in [1.0, 15.0]:
        print(f"--- cut = {cut:.1f} EF ---")
        print(f"{'T(K)':>7} {'pl_A1g':>8} {'pl_A1u':>8} {'pl_Eu':>8} {'ph_A1g':>8} {'fl_A1g':>8} {'fl_A1u':>8} {'fl_Eu':>8}")
        for T in Ts:
            Te = T * dr.KB_EV
            vals = []
            for s, ch in [(sol_p,"A1g"),(sol_p,"A1u"),(sol_p,"Eu"),(sol_ph,"A1g"),(sol_f,"A1g"),(sol_f,"A1u"),(sol_f,"Eu")]:
                l, _ = s.solve(Te, channel=ch, E_cut_EF=cut, w_cut_EF=cut, M_disc=16, n_log=36, n_xi=14, n_ang=20)
                vals.append(l)
            print(f"{T:7.3f} " + " ".join(f"{v:+8.4f}" for v in vals))

    print("\n=== 4. Cutoff dependence lambda(w_cut = E_cut) at T = 3.8 K, n = 1.4e20 (A1g) ===")
    print(f"{'cut/EF':>7} {'pl_A1g':>8} {'ph_A1g':>8} {'fl_A1g':>8} {'pl_A1u':>8} {'fl_A1u':>8} {'Z_pl':>7} {'Z_fl':>7}")
    for cut in [0.2, 0.3, 0.5, 0.7, 1.0, 2.0, 5.0, 10.0, 15.0, 30.0]:
        lp_g, ip = sol_p.solve(T38, "A1g", cut, cut, 16, 32, 14, 20)
        lph_g, _ = sol_ph.solve(T38, "A1g", cut, cut, 16, 32, 14, 20)
        lf_g, ifl = sol_f.solve(T38, "A1g", cut, cut, 16, 32, 14, 20)
        lp_u, _ = sol_p.solve(T38, "A1u", cut, cut, 16, 32, 14, 20)
        lf_u, _ = sol_f.solve(T38, "A1u", cut, cut, 16, 32, 14, 20)
        print(f"{cut:7.2f} {lp_g:+8.4f} {lph_g:+8.4f} {lf_g:+8.4f} {lp_u:+8.4f} {lf_u:+8.4f} {ip['Z_kF0']:7.4f} {ifl['Z_kF0']:7.4f}")

    print("\n=== 5. Exact check: separate E_cut (momentum) vs w_cut (Matsubara) at T=3.8K, plasmon_only A1g ===")
    for Ec in [1.0, 5.0, 15.0]:
        row = []
        for wc in [0.5, 1.0, 2.0, 5.0, 15.0]:
            l, _ = sol_p.solve(T38, "A1g", E_cut_EF=Ec, w_cut_EF=wc, M_disc=16, n_log=32, n_xi=14, n_ang=20)
            row.append(f"{l:+.4f}")
        print(f"  E_cut={Ec:4.1f} EF | wc=[0.5,1,2,5,15]: " + "  ".join(row))


if __name__ == "__main__":
    main()
