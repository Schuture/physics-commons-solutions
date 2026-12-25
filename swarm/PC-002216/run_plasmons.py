#!/usr/bin/env python3
"""
Compute exact RPA dielectric function, interband Dirac screening,
anisotropic plasmon-phonon coupled dispersion, and loss function
-Im[1/eps(q, w)] for doped Bi2Se3 across n = 1e17 to 4e20 cm^-3.
"""
from __future__ import annotations
import json
import os
import numpy as np
from scipy import optimize
import dirac_rpa as dr


def check_palle_schmalian_table1():
    m_hat = 0.8
    n_phi = 32
    phis = np.linspace(0, 2 * np.pi, n_phi, endpoint=False)
    ks = np.column_stack([np.cos(phis), np.sin(phis), np.zeros(n_phi)])
    Lmat = dr.overlap_matrix_vec(ks[:, None, :], ks[None, :, :], m_hat, 1.0, 0.0)
    Ld = np.conj(np.swapaxes(Lmat, -1, -2))

    def eval_op(d_vec):
        D = d_vec[:, 0, None, None] * dr._SX + d_vec[:, 1, None, None] * dr._SY + d_vec[:, 2, None, None] * dr._SZ
        out = np.einsum("ijab,jbc,ijcd->iad", Lmat, D, Ld)
        return 0.5 * np.stack([
            np.einsum("iab,ba->i", out, dr._SX),
            np.einsum("iab,ba->i", out, dr._SY),
            np.einsum("iab,ba->i", out, dr._SZ),
        ], axis=-1).real / n_phi

    w1_num = -np.mean(0.5 * np.einsum("ijab,ijba->ij", Lmat, Ld).real)
    w1_ps = -(1 + 2 * m_hat**2) / (2 * np.sqrt(1 + m_hat**2))
    d_a1u = np.column_stack([np.cos(phis), np.sin(phis), np.zeros(n_phi)])
    d_a2u = np.column_stack([-np.sin(phis), np.cos(phis), np.zeros(n_phi)])
    d_eu = np.column_stack([np.zeros(n_phi), np.zeros(n_phi), np.cos(phis)])
    w_a1u = -np.sum(d_a1u * eval_op(d_a1u)) / np.sum(d_a1u * d_a1u)
    w_a2u = -np.sum(d_a2u * eval_op(d_a2u)) / np.sum(d_a2u * d_a2u)
    w_eu = -np.sum(d_eu * eval_op(d_eu)) / np.sum(d_eu * d_eu)
    wt_ps = -1.0 / (2 * np.sqrt(1 + m_hat**2))
    print(f"=== Palle-Schmalian Table I check (m_hat={m_hat}, eta_hat=0) ===")
    print(f"  A1g: num={w1_num:.6f}, PS={w1_ps:.6f}, ratio={w1_num/w1_ps:.6f}")
    print(f"  A1u: num={w_a1u:.6f}, PS={wt_ps:.6f}, ratio={w_a1u/wt_ps:.6f}")
    print(f"  A2u: num={w_a2u:.6f}, PS={wt_ps:.6f}, ratio={w_a2u/wt_ps:.6f}")
    print(f"  Eu : num={w_eu:.6f}, PS={wt_ps:.6f}, ratio={w_eu/wt_ps:.6f}")


def eps_rpa_retarded(q_mag: float, cos_th: float, w: np.ndarray, pol: dr.DiracPolarizability,
                     vp: float, vz: float, dset: dict, include_interband: bool = True,
                     eta: float = 1e-4, gamma_scale: float = 0.0, nk: int = 96, nx: int = 96):
    q_tilde = q_mag * np.sqrt(vp**2 * (1.0 - cos_th**2) + vz**2 * cos_th**2)
    V0 = 4.0 * np.pi * dr.E2_4PIEPS0 / (q_mag**2)
    pi_t = pol.retarded_pi_tilde(q_tilde, w, eta=eta, n_k=nk, n_x=nx, include_interband=include_interband)
    pi = pi_t / (vp**2 * vz)
    eps_lat = dr.eps_lattice_retarded(w, cos_th, dset, gamma_scale=gamma_scale, eta=eta)
    return eps_lat - V0 * pi


def find_plasmon_root_q0(cos_th: float, pol: dr.DiracPolarizability, vp: float, vz: float,
                         dset: dict, include_interband: bool = True):
    """Exact q -> 0 plasmon/coupled plasmon-phonon roots of Re eps(q->0, w) = 0."""
    q0 = 1e-4  # A^-1, tiny so q_tilde << w (outside intra particle-hole continuum)
    q_tilde = q0 * np.sqrt(vp**2 * (1.0 - cos_th**2) + vz**2 * cos_th**2)
    V0 = 4.0 * np.pi * dr.E2_4PIEPS0 / (q0**2)
    # At q->0, Pi_intra = -(pF^3 / (3 pi^2 mu vp^2 vz)) * q_tilde^2 / w^2 = -n_eff * q_tilde^2 / w^2
    # Check: V0 * (-Pi_intra) = (4 pi e2 / q0^2) * (n / mu) * q0^2 * (vp^2 st2 + vz^2 ct2) / w^2
    n_tilde = pol.pF**3 / (3.0 * np.pi**2 * pol.mu)
    v_eff2 = vp**2 * (1.0 - cos_th**2) + vz**2 * cos_th**2
    wp_bare_num = 4.0 * np.pi * dr.E2_4PIEPS0 * n_tilde * v_eff2 / (vp**2 * vz)

    # Pauli interband & vacuum interband at q->0 (both proportional to q_tilde^2!)
    def eps_q0(w_val):
        eps_l = dr.eps_lattice_retarded(w_val, cos_th, dset, gamma_scale=0.0, eta=0.0).real
        eps_el = -wp_bare_num / (w_val**2)
        if include_interband:
            # Evaluate at small q0 (linearized exact!)
            p = pol.pk
            Ep = pol.Ep
            # O_{+-}(p, q->0) angular avg = q_tilde^2/(2 Ep^2) * (1 - p^2/(3 Ep^2))
            ang = 1.0 - p**2 / (3.0 * Ep**2)
            # Pauli diff: +int_0^{pF} p^2 dp/(2pi^2) * (q_tilde^2/(2Ep^2))*ang * 4 Ep / (4 Ep^2 - w^2)
            pauli = np.sum(pol.wpk * (p**2 / (2.0 * np.pi**2)) * (ang / (2.0 * Ep**2))
                           * (4.0 * Ep) / (4.0 * Ep**2 - w_val**2))
            # Vacuum diff: +1/(2pi^2) int dx x(1-x) ln|1 - x(1-x) w^2 / M^2|
            x1x = pol.xf * (1.0 - pol.xf)
            arg = np.abs(1.0 - x1x * w_val**2 / pol.M**2)
            vac = (1.0 / (2.0 * np.pi**2)) * np.sum(pol.xf_wt * np.log(np.maximum(arg, 1e-30)))
            eps_int = -4.0 * np.pi * dr.E2_4PIEPS0 * v_eff2 / (vp**2 * vz) * (pauli + vac)
        else:
            eps_int = 0.0
        return eps_l + eps_el + eps_int

    # Find all genuine undamped roots strictly below the interband edge 2*M (below 2*M there are no spurious GL poles!)
    w_inter_edge = 2.0 * pol.M * 0.99
    ws = np.geomspace(1e-4, w_inter_edge, 4000)
    vals = np.array([eps_q0(w) for w in ws])
    roots = []
    # Also compute bare (no interband, eps_inf only) Drude plasmon
    eps_inf_dir = dset["eps_inf_perp"] * (1.0 - cos_th**2) + dset["eps_inf_z"] * cos_th**2
    wp_inf = np.sqrt(wp_bare_num / eps_inf_dir)
    for i in range(len(ws) - 1):
        if vals[i] < 0 and vals[i + 1] > 0 and abs(vals[i + 1] - vals[i]) < 500:
            try:
                r = optimize.brentq(eps_q0, ws[i], ws[i + 1], xtol=1e-8)
                roots.append(float(r))
            except ValueError:
                pass
    return wp_inf, roots, eps_q0


def main():
    check_palle_schmalian_table1()
    M, vp, vz = 0.15, 3.33, 2.26
    dset = dr.DIELEC_WBF2015
    dset_noph = dr.make_dielec_no_phonons(dset)
    densities = [1e17, 3e17, 1e18, 3e18, 1e19, 3e19, 1e20, 1.4e20, 2e20, 4e20]

    print("\n=== q->0 Plasmon & Plasmon-Phonon Modes (Massive Dirac M=0.15, vp=3.33, vz=2.26, WBF2015) ===")
    print(f"{'n(cm^-3)':>9} {'EF':>6} {'mu':>6} {'eps_eff0':>8} {'wp_inf_p':>8} {'wp_el_p':>8} {'wp_tot_p':>9} {'wp_p/EF':>7} {'wp_el_z':>8} {'wp_tot_z':>9} {'wp_z/EF':>7} {'all_roots_p(meV)':>24}")
    rows = []
    for n_cm3 in densities:
        d = dr.dirac_params_from_n(n_cm3, M, vp, vz)
        pol = dr.DiracPolarizability(M, d["pF"], n_k=64, n_x=48)
        # Effective static interband eps_inf(q->0, w=0) including Pauli blocking:
        p, Ep = pol.pk, pol.Ep
        ang = 1.0 - p**2 / (3.0 * Ep**2)
        pauli0 = np.sum(pol.wpk * (p**2 / (2.0 * np.pi**2)) * (ang / (2.0 * Ep**2)) / Ep)
        deps_p = -4.0 * np.pi * dr.E2_4PIEPS0 * vp**2 / (vp**2 * vz) * pauli0
        deps_z = -4.0 * np.pi * dr.E2_4PIEPS0 * vz**2 / (vp**2 * vz) * pauli0
        eps_eff_p = dset["eps_inf_perp"] + deps_p
        eps_eff_z = dset["eps_inf_z"] + deps_z

        wp_inf_p, r_noph_p, _ = find_plasmon_root_q0(0.0, pol, vp, vz, dset_noph, include_interband=True)
        _, r_tot_p, _ = find_plasmon_root_q0(0.0, pol, vp, vz, dset, include_interband=True)
        wp_inf_z, r_noph_z, _ = find_plasmon_root_q0(1.0, pol, vp, vz, dset_noph, include_interband=True)
        _, r_tot_z, _ = find_plasmon_root_q0(1.0, pol, vp, vz, dset, include_interband=True)

        # Highest root is plasmon-like at high n; at low n lowest root is phonon-screened plasmon
        wp_el_p = r_noph_p[-1]
        wp_el_z = r_noph_z[-1]
        wp_hi_p = r_tot_p[-1]
        wp_hi_z = r_tot_z[-1]
        r_str = ",".join(f"{r*1e3:.1f}" for r in r_tot_p)
        print(f"{n_cm3:9.1e} {d['EF']*1e3:6.1f} {d['mu']*1e3:6.1f} {eps_eff_p:8.2f} {wp_inf_p*1e3:8.1f} {wp_el_p*1e3:8.1f} {wp_hi_p*1e3:9.1f} {wp_hi_p/d['EF']:7.3f} {wp_el_z*1e3:8.1f} {wp_hi_z*1e3:9.1f} {wp_hi_z/d['EF']:7.3f} {r_str:>24}")
        rows.append({
            "n_cm3": n_cm3, "EF_eV": d["EF"], "mu_eV": d["mu"], "kpF_Ainv": d["kpF"], "kzF_Ainv": d["kzF"],
            "eps_eff_perp_0": float(eps_eff_p), "eps_eff_z_0": float(eps_eff_z),
            "wp_inf_perp_eV": float(wp_inf_p), "wp_el_perp_eV": float(wp_el_p),
            "wp_tot_perp_roots_eV": r_tot_p,
            "wp_inf_z_eV": float(wp_inf_z), "wp_el_z_eV": float(wp_el_z),
            "wp_tot_z_roots_eV": r_tot_z,
        })

    # Also compute finite-q plasmon dispersion & loss function at n = 1.4e20 cm^-3!
    d = dr.dirac_params_from_n(1.4e20, M, vp, vz)
    pol = dr.DiracPolarizability(M, d["pF"], n_k=64, n_x=48)
    print(f"\n=== Finite-q Plasmon Dispersion at n = 1.4e20 cm^-3 (EF = {d['EF']*1e3:.1f} meV, kpF={d['kpF']:.3f}, kzF={d['kzF']:.3f} A^-1) ===")
    w_grid = np.linspace(0.005, 0.45, 220)
    disp = []
    for label, cos_th, kF_dir in [("perp (ab)", 0.0, d["kpF"]), ("z (c)", 1.0, d["kzF"])]:
        print(f"Direction: {label}")
        for q_frac in [0.05, 0.15, 0.25, 0.35, 0.50, 0.70, 1.00]:
            q_mag = q_frac * kF_dir
            eps = eps_rpa_retarded(q_mag, cos_th, w_grid, pol, vp, vz, dset, include_interband=True, eta=2e-3, gamma_scale=1.0, nk=64, nx=48)
            loss = -np.imag(1.0 / eps)
            ip = int(np.argmax(loss))
            w_peak = w_grid[ip]
            ph_edge = q_mag * (vp if cos_th == 0.0 else vz) * (d["pF"] / d["mu"])  # approx v_F * q
            # Exact max intraband p-h energy: sqrt(M^2 + (pF + q_tilde)^2) - mu
            q_tilde = q_mag * (vp if cos_th == 0.0 else vz)
            ph_exact = np.sqrt(M**2 + (d["pF"] + q_tilde)**2) - d["mu"]
            print(f"  q/kF={q_frac:.2f} (q={q_mag:.4f} A^-1): w_peak={w_peak*1e3:6.1f} meV, loss_max={loss[ip]:.3f}, ph_max={ph_exact*1e3:6.1f} meV, damped={w_peak < ph_exact}")
            disp.append({"dir": label, "q_frac": q_frac, "q_Ainv": float(q_mag), "w_peak_eV": float(w_peak),
                         "loss_max": float(loss[ip]), "ph_max_eV": float(ph_exact), "damped": bool(w_peak < ph_exact)})

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "plasmons.json"), "w") as f:
        json.dump({"density_scan": rows, "dispersion_1p4e20": disp}, f, indent=2)
    print("Saved work/PC-002216/plasmons.json")


if __name__ == "__main__":
    main()
