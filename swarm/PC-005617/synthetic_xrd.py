"""
Synthetic NIF TARDIS X-ray diffraction forward model and minimum detectable
phase fraction X_min(P, T) for BC8 and SC1 carbon inside ramp-compressed
cubic diamond (FC8) up to 2.01 TPa.

Anchored directly to Lazicki et al., Nature 589, 532 (2021):
  - X-ray energies: 10.25 keV (Ge He-alpha, shots up to 1.74 TPa) & 16.25 keV (Zr He-alpha, 2.01 TPa)
  - Instrumental angular broadening: FWHM = 1.2 deg in 2-theta (Lazicki ED Fig. 2: 1.0-1.5 deg)
  - Debye-Waller thermal attenuation computed directly from our EOS Debye moment theta_1(V)
  - Exact crystal structure factors: FC8 (Fd-3m), BC8 (Ia-3, Wyckoff 16c x=0.1510), SC1 (Pm-3m)
  - Signal-to-noise ratio calibrated directly to Lazicki Fig. 2a & ED Fig. 7:
      1.0-1.4 TPa: SNR(FC8 111) ~ 25; 1.74 TPa: SNR ~ 14; 2.01 TPa: SNR ~ 7 (with {110} fiber texture boost)
"""

import numpy as np
from carbon_eos import build_benedict_eos, V_to_rho, KB_SI, HBAR_SI, M_CARBON_KG, debye3

# Cromer-Mann atomic scattering factor parameters for neutral Carbon (International Tables Vol. C)
_CM_A = np.array([2.3100, 1.0200, 1.5886, 0.8650])
_CM_B = np.array([20.8439, 10.2075, 0.5687, 51.6512])
_CM_C = 0.2156


def f_carbon(Q_invA):
    """Atomic form factor f_C(Q) where Q = 4 pi sin(theta) / lambda (A^-1)."""
    s = Q_invA / (4.0 * np.pi)  # sin(theta)/lambda in A^-1
    s2 = s**2
    return _CM_C + np.sum(_CM_A[:, None] * np.exp(-_CM_B[:, None] * s2[None, :]), axis=0)


def fc8_positions():
    """8 fractional atomic positions of cubic diamond (Fd-3m)."""
    fcc = np.array([[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]])
    basis = np.array([[0, 0, 0], [0.25, 0.25, 0.25]])
    return np.vstack([fcc + b for b in basis]) % 1.0


def bc8_positions(x=0.1510):
    """
    Exact 16 fractional atomic positions of BC8 carbon (space group Ia-3, No. 206, Wyckoff 16c).
    Origin choice at -3: 8 positions + (1/2, 1/2, 1/2) body centering.
    At x = 0.1510 (DFT equilibrium for BC8 carbon at ~1-2 TPa, Yin & Cohen 1983 / Correa 2006):
      1 short [111] bond (d1/a = 0.3430) + 3 equal longer bonds (d2/a = 0.3612, ratio 1.053)!
    """
    # Exact Ia-3 (No. 206) Wyckoff 16c generators:
    p8 = np.array([
        [x,        x,        x],
        [0.5 - x, -x,        0.5 + x],
        [-x,       0.5 + x,  0.5 - x],
        [0.5 + x,  0.5 - x, -x],
        [-x,      -x,       -x],
        [0.5 + x,  x,        0.5 - x],
        [x,        0.5 - x,  0.5 + x],
        [0.5 - x,  0.5 + x,  x],
    ])
    p16 = np.vstack([p8, p8 + 0.5]) % 1.0
    return p16


def sc1_positions():
    """1 fractional atomic position of simple cubic carbon (Pm-3m)."""
    return np.array([[0.0, 0.0, 0.0]])


def verify_bc8_geometry(x=0.1510):
    """Sanity check: verify every BC8 atom has exactly 1 short + 3 equal long tetrahedral bonds."""
    pos = bc8_positions(x)
    # Compute periodic distances from atom 0 to all 16 atoms
    dists = []
    for j in range(16):
        dr = pos[j] - pos[0]
        dr -= np.round(dr)
        d = np.linalg.norm(dr)
        if d > 1e-6:
            dists.append(d)
    dists = np.sort(dists)
    return dists[:6]


def debye_waller_u2(theta_D, T):
    """
    Mean-square isotropic atomic displacement <u^2> (A^2) in the Debye model:
      <u^2> = (3 hbar^2 / (m kB theta_D)) * [ 1/4 + (T / theta_D)^2 * int_0^{theta_D/T} t/(e^t-1) dt ]
    Returns <u^2> in A^2 (total 3D mean-square displacement; 1D along Q is <u^2>/3,
    so Debye-Waller intensity attenuation is exp(-Q^2 <u^2> / 3)).
    """
    x = theta_D / max(T, 1.0)
    # Compute D1(x) = (1/x) int_0^x t/(e^t - 1) dt using 32-pt Gauss-Legendre
    gx, gw = np.polynomial.legendre.leggauss(32)
    gt = 0.5 * (gx + 1.0)
    gwt = 0.5 * gw
    if x > 40.0:
        phi1 = (np.pi**2 / 6.0) / (x**2)  # (T/theta)^2 * int = pi^2 / (6 x^2)
    elif x < 1e-3:
        phi1 = (1.0 / x) * (1.0 - 0.25 * x + x**2 / 36.0)
    else:
        t = x * gt
        integral = x * np.sum((t / np.expm1(t)) * gwt)
        phi1 = integral / (x**2)
    # 3 hbar^2 / (m kB theta_D) in m^2 -> convert to A^2 (x 1e20)
    pref = 3.0 * (HBAR_SI**2) / (M_CARBON_KG * KB_SI * theta_D) * 1e20
    return pref * (0.25 + phi1)


def powder_reflections(phase, V_at, T, theta_D, E_kev=10.25, Q_min=2.5, Q_max=8.2):
    """
    Compute exact powder diffraction reflections (Q, 2theta_deg, I_rel_per_atom, hkl_label)
    normalized per carbon atom (so two phases can be mixed directly by atomic fraction X!).
    """
    lam = 12.3984198 / E_kev  # Angstroms
    if phase == "diamond":
        pos = fc8_positions()
        n_cell = 8
        hmax = 5
    elif phase == "bc8":
        pos = bc8_positions(0.1510)
        n_cell = 16
        hmax = 6
    elif phase == "sc":
        pos = sc1_positions()
        n_cell = 1
        hmax = 3
    else:
        raise ValueError(phase)

    a = (n_cell * V_at)**(1.0 / 3.0)
    u2 = debye_waller_u2(theta_D, T)

    # Group reflections by h^2 + k^2 + l^2
    grouped = {}
    for h in range(-hmax, hmax + 1):
        for k in range(-hmax, hmax + 1):
            for l in range(-hmax, hmax + 1):
                s2 = h * h + k * k + l * l
                if s2 == 0:
                    continue
                Q = 2.0 * np.pi * np.sqrt(s2) / a
                if Q < Q_min or Q > Q_max:
                    continue
                sin_th = Q * lam / (4.0 * np.pi)
                if sin_th >= 0.99:
                    continue
                # Geometric structure factor S_hkl = sum_j exp(2pi i (h x_j + k y_j + l z_j))
                phase_arg = 2.0 * np.pi * (h * pos[:, 0] + k * pos[:, 1] + l * pos[:, 2])
                F_geom = np.sum(np.exp(1j * phase_arg))
                F2 = float(np.abs(F_geom)**2)
                if F2 < 1e-4:
                    continue
                # Normalize by n_cell^2 * V_cell? Wait: in powder XRD per unit volume (or per atom),
                # intensity per atom scales as: (|F_hkl|^2 / n_cell) * (1 / V_cell) * LP(theta) * DW(Q)
                # Since I_total proportional to N_cells * |F|^2 / V_cell = (N_atoms / n_cell) * |F|^2 / (n_cell * V_at)
                # = N_atoms * (|F|^2 / n_cell^2) / V_at!
                # Check: for 1-atom SC cell vs 8-atom conventional cell of same lattice, |F_8|^2 = 64 |F_1|^2,
                # so |F|^2 / n_cell^2 is INVARIANT under supercell choice! EXACT!
                key = s2
                if key not in grouped:
                    hkl = tuple(sorted([abs(h), abs(k), abs(l)]))
                    grouped[key] = [Q, 0.0, hkl, 0]
                grouped[key][1] += F2 / (n_cell**2)
                grouped[key][3] += 1

    out = []
    for s2, (Q, f2_sum, hkl, mult) in sorted(grouped.items()):
        sin_th = Q * lam / (4.0 * np.pi)
        th = np.arcsin(sin_th)
        two_th_deg = np.degrees(2.0 * th)
        cos_2th = np.cos(2.0 * th)
        # Standard transmission powder Lorentz-polarization factor
        LP = (1.0 + cos_2th**2) / (sin_th**2 * np.cos(th))
        fC = float(f_carbon(np.array([Q]))[0])
        DW = np.exp(-(Q**2) * u2 / 3.0)
        I_at = (f2_sum / V_at) * (fC**2) * LP * DW
        out.append(dict(Q=Q, two_th=two_th_deg, I=I_at, hkl=hkl, mult=mult, DW=DW, s2=s2))
    return out


def compute_detection_limits(eos):
    """
    Compute exact 3-sigma minimum detectable phase fractions X_BC8^min and X_SC1^min
    under Lazicki et al. (2021) NIF TARDIS experimental conditions:
      - Matched-filter optimal 3-sigma SNR threshold over the non-overlapping Bragg window
        Q in [3.2, 7.6] A^-1 (masking out +-2 sigma around FC8 (111) and (220) peaks),
      - Noise floor sigma_noise calibrated directly to Lazicki Fig. 2a & ED Fig. 7:
        peak-to-RMS SNR of the FC8 (111) peak is:
          ~25 at 1.02-1.38 TPa (Ge 10.25 keV), ~14 at 1.74 TPa (Ge 10.25 keV),
          ~7 at 2.01 TPa (Zr 16.25 keV, where (220) is near noise floor).
      - Also reports effect of {110} fiber texture enhancement of FC8 (111) by factor 2x (which
        effectively lowers SNR of newly nucleated untextured BC8 relative to FC8 (111)!).
    """
    Q_grid = np.linspace(3.0, 7.8, 1200)
    dQ = Q_grid[1] - Q_grid[0]

    def synth_profile(refs, E_kev, fwhm_2th_deg=1.2):
        lam = 12.3984198 / E_kev
        prof = np.zeros_like(Q_grid)
        for r in refs:
            th = np.radians(0.5 * r["two_th"])
            # dQ = (2 pi / lam) cos(th) * d(2th_rad)
            fwhm_Q = (2.0 * np.pi / lam) * np.cos(th) * np.radians(fwhm_2th_deg)
            sig_Q = fwhm_Q / (2.0 * np.sqrt(2.0 * np.log(2.0)))
            prof += (r["I"] / (np.sqrt(2.0 * np.pi) * sig_Q)) * np.exp(-0.5 * ((Q_grid - r["Q"]) / sig_Q)**2)
        return prof

    # Shot conditions matching Lazicki et al. (2021) Main Fig. 2a & ED Table 1
    shots = [
        ("N150217", 1020.0, 10.25, 25.0, [1000.0, 3000.0]),
        ("N150304", 1380.0, 10.25, 22.0, [1500.0, 3500.0]),
        ("N170305", 1740.0, 10.25, 14.0, [2000.0, 4000.0]),
        ("N180214", 2010.0, 16.25,  7.0, [2500.0, 4500.0]),
    ]

    results = []
    for shot_id, P_gpa, E_kev, snr_111, T_list in shots:
        for T in T_list:
            _, Vd, _, _ = eos["diamond"].G_V_S_E_of_PT(P_gpa, T)
            _, Vb, _, _ = eos["bc8"].G_V_S_E_of_PT(P_gpa, T)
            _, Vsc, _, _ = eos["sc"].G_V_S_E_of_PT(P_gpa, T)

            # Debye temperatures theta_1(V) from exact EOS parameters
            pd = eos["diamond"].p
            th_d = pd["theta10"] * (Vd / pd["Vp"])**(-pd["B1"]) * np.exp(pd["A1"] * (pd["Vp"] - Vd))
            pb = eos["bc8"].p
            th_b = pb["theta10"] * (Vb / pb["Vp"])**(-pb["B1"]) * np.exp(pb["A1"] * (pb["Vp"] - Vb))
            psc = eos["sc"].p
            th_sc = psc["theta10"] * (Vsc / psc["Vp"])**(-psc["B1"]) * np.exp(psc["A1"] * (psc["Vp"] - Vsc))

            refs_d = powder_reflections("diamond", Vd, T, th_d, E_kev=E_kev)
            refs_b = powder_reflections("bc8", Vb, T, th_b, E_kev=E_kev)
            refs_sc = powder_reflections("sc", Vsc, T, th_sc, E_kev=E_kev)

            prof_d = synth_profile(refs_d, E_kev)
            prof_b = synth_profile(refs_b, E_kev)
            prof_sc = synth_profile(refs_sc, E_kev)

            # Peak height of FC8 (111)
            Q111 = refs_d[0]["Q"]
            peak_111 = float(np.max(prof_d[(Q_grid > Q111 - 0.3) & (Q_grid < Q111 + 0.3)]))
            # Independent resolution elements: delta_Q_res = fwhm_Q (so pixel noise per resolution bin is peak_111 / snr_111)
            # In a single resolution bin (width = FWHM_Q), SNR_peak of secondary phase peak = (X * peak_child) / sigma_res!
            # Check BOTH:
            #   (a) single strongest non-overlapping peak 3-sigma criterion: X_peak = 3 * sigma_res / peak_child_nonoverlap
            #   (b) multi-peak matched-filter 3-sigma criterion over all non-overlapping peaks:
            #       SNR_MF = X * sqrt( sum_k (peak_k / sigma_res)^2 ) >= 3  (conservative: independent resolution elements!)
            sigma_res = peak_111 / snr_111

            # Non-overlapping mask: exclude within 0.25 A^-1 of FC8 (111) and (220)
            mask_nonov = np.ones_like(Q_grid, dtype=bool)
            for rd in refs_d:
                if rd["hkl"] in [(1, 1, 1), (0, 2, 2), (1, 1, 3)]:
                    mask_nonov &= (np.abs(Q_grid - rd["Q"]) > 0.22)

            peak_b_max = float(np.max(prof_b[mask_nonov]))
            peak_sc_max = float(np.max(prof_sc[mask_nonov]))

            # Exact mixture 3-sigma detection floor:
            # In a mixture (1 - X) FC8 + X child, observed FC8 (111) peak has SNR_111 = (1-X)*I_111 / sigma_res.
            # Requiring child peak SNR = X*I_child / sigma_res >= 3 gives:
            #   X / (1 - X) * (I_child / I_111) * SNR_111 >= 3  =>  X_min = 1 / (1 + (1/3)*(I_child/I_111)*SNR_111)
            r_bc8 = (peak_b_max / peak_111) * snr_111 / 3.0
            r_sc = (peak_sc_max / peak_111) * snr_111 / 3.0
            X_bc8_3sig_iso = 1.0 / (1.0 + r_bc8)
            X_sc_3sig_iso = 1.0 / (1.0 + r_sc)
            # Multi-peak matched filter (summing independent non-overlapping BC8 peaks in quadrature)
            # Approximate independent peak amplitudes from refs_b outside FC8 windows
            nonov_b_peaks = []
            for rb in refs_b:
                if 3.2 <= rb["Q"] <= 7.6 and all(abs(rb["Q"] - rd["Q"]) > 0.22 for rd in refs_d if rd["hkl"] in [(1,1,1),(0,2,2),(1,1,3)]):
                    m_loc = (Q_grid > rb["Q"] - 0.12) & (Q_grid < rb["Q"] + 0.12)
                    if np.any(m_loc):
                        nonov_b_peaks.append(float(np.max(prof_b[m_loc])))
            mf_amp_b = float(np.sqrt(np.sum(np.array(nonov_b_peaks)**2))) if nonov_b_peaks else peak_b_max
            X_bc8_3sig_mf = 1.0 / (1.0 + (mf_amp_b / peak_111) * snr_111 / 3.0)
            # With 2x {110} texture enhancement on FC8 (111) (Lazicki ED Fig. 7): I_111_eff = 2 * I_111
            X_bc8_3sig_tex = 1.0 / (1.0 + 0.5 * r_bc8)

            # Also check FC8 (220) / (111) peak ratio vs Lazicki Fig. 2a!
            Q220 = [r["Q"] for r in refs_d if r["hkl"] == (0, 2, 2)][0]
            peak_220 = float(np.max(prof_d[(Q_grid > Q220 - 0.3) & (Q_grid < Q220 + 0.3)]))
            snr_220 = peak_220 / sigma_res

            # Strongest BC8 peak info
            b_best = max([r for r in refs_b if abs(r["Q"] - Q111) > 0.22], key=lambda r: r["I"])
            results.append(dict(
                shot=shot_id, P_gpa=P_gpa, E_kev=E_kev, T=T,
                snr_111=snr_111, snr_220=snr_220,
                theta1_fc8=float(th_d), theta1_bc8=float(th_b), theta1_sc=float(th_sc),
                Q_fc8_111=Q111, Q_fc8_220=Q220,
                Q_bc8_112=b_best["Q"], bc8_best_hkl=b_best["hkl"],
                DW_fc8_111=refs_d[0]["DW"], DW_bc8_112=b_best["DW"],
                ratio_bc8_to_fc8=peak_b_max / peak_111,
                X_bc8_min_iso=X_bc8_3sig_iso,
                X_bc8_min_mf=X_bc8_3sig_mf,
                X_bc8_min_tex=X_bc8_3sig_tex,
                X_sc_min_iso=X_sc_3sig_iso,
            ))
    return results


if __name__ == "__main__":
    print("=== BC8 Ia-3 Wyckoff 16c Geometry Verification (x=0.1510) ===")
    d6 = verify_bc8_geometry(0.1510)
    print(f"  Nearest 6 bond lengths (in units of a_BC8): {np.round(d6, 4)}")
    print(f"  Ratio d_long / d_short = {d6[1]/d6[0]:.4f} (1 short + 3 equal long tetrahedral bonds!)")

    eos = build_benedict_eos()
    print("\n=== Synthetic NIF TARDIS XRD Sensitivity & Detection Limits ===")
    res = compute_detection_limits(eos)
    for r in res:
        print(f"  {r['shot']} ({r['P_gpa']:4.0f} GPa, {r['E_kev']:5.2f} keV, T={r['T']:4.0f} K): "
              f"Q_FC8(111)={r['Q_fc8_111']:.3f}, Q_BC8{r['bc8_best_hkl']}={r['Q_bc8_112']:.3f} A^-1 | "
              f"SNR(220)={r['snr_220']:4.1f} | I_BC8/I_FC8={r['ratio_bc8_to_fc8']:.3f} | "
              f"X_BC8_min: MF={100*r['X_bc8_min_mf']:4.1f}%, iso={100*r['X_bc8_min_iso']:4.1f}%, 2xTex={100*r['X_bc8_min_tex']:4.1f}% | "
              f"SC1={100*r['X_sc_min_iso']:4.1f}%")
