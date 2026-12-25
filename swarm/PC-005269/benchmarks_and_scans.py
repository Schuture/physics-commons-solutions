"""Complete benchmarks, parameter scans, 2-vs-3-color & capillary comparison,
and convergence suite for PC-005269.

Saves all numerical tables to submission/PC-005269/results_data.json and prints
compact human-readable summaries. Designed to run single-threaded (<4 GB RAM).
"""
import json
import os
import sys
import time
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chiral_sfa as cs
import dispersion as disp
import maxwell_3d as m3
import three_color_and_capillary as tcc

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def save_json(name, obj):
    def conv(x):
        if isinstance(x, (np.bool_,)):
            return bool(x)
        if isinstance(x, (np.floating,)):
            return float(x)
        if isinstance(x, (np.integer,)):
            return int(x)
        if isinstance(x, np.ndarray):
            return x.tolist()
        if isinstance(x, complex):
            return {"re": float(x.real), "im": float(x.imag)}
        raise TypeError(type(x))
    path = os.path.join(OUT_DIR, name)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=2, default=conv)
    return path


def run_benchmark_2610():
    """Benchmark 1: arXiv:2610.05271 perturbative THG (capillary Table I + free-space 3D Maxwell + lock-in)."""
    print("\n=== Benchmark 1: arXiv:2610.05271 Perturbative THG ===")
    t1 = disp.verify_2610_table1()
    print("Capillary Table I (exact Stratton):",
          f"Lc_THG={t1['Lc_THG_mm']:.3f} mm (ref 4.69),",
          f"Lc_FWM={t1['Lc_FWM_mm']:.3f} mm (ref 38.82),",
          f"Lc_SFG={t1['Lc_SFG_mm']:.3f} mm (ref 8.40),",
          f"dk21={t1['dk21']:.2f} /m")

    # Free-space 3D Maxwell THG using Table II carvone susceptibilities (crossing angle -> 0 collinear check
    # and finite angle alpha = 5 deg check against exact analytical Gaussian/plane-wave integral!)
    lam0 = 800e-9
    p_bar = 0.050
    chi_thg = (2.02 + 0.53j) * 1e-26
    chi_fwm = (-3.11 + 0.87j) * 1e-26
    chi_sfg = (1.07 - 1.04j) * 1e-17
    # Convert peak intensities (2.01, 2.11 TW/cm^2) to SI E-field amplitudes
    E1_si = np.sqrt(2.0 * 2.01e16 / (disp.C_LIGHT * disp.EPS0))
    E2_si = np.sqrt(2.0 * 2.11e16 / (disp.C_LIGHT * disp.EPS0))

    def thg_dipole_fn(E1, E2_y):
        # Achiral: chi_THG (E1.E1) E1 + chi_FWM E2^2 E1^*
        # Chiral:  chi_SFG (E1 x E2)
        E2v = np.zeros_like(E1)
        E2v[..., 1] = E2_y
        e1_dot_e1 = np.sum(E1 * E1, axis=-1, keepdims=True)
        p_thg = disp.EPS0 * chi_thg * e1_dot_e1 * E1
        p_fwm = disp.EPS0 * chi_fwm * (E2_y**2)[..., None] * np.conj(E1)
        p_sfg = disp.EPS0 * chi_sfg * np.cross(E1, E2v)
        return p_thg + p_fwm, p_sfg

    # Analytic plane-wave coherence lengths at 800 nm, 50 mbar carvone (no plasma)
    w1 = 2.0 * np.pi * disp.C_LIGHT / lam0
    k1 = disp.gas_wavevector(w1, p_bar, 0.0, 'carvone')
    k2 = disp.gas_wavevector(2 * w1, p_bar, 0.0, 'carvone')
    k3 = disp.gas_wavevector(3 * w1, p_bar, 0.0, 'carvone')
    alpha = np.deg2rad(0.5)
    dk_thg_an = 3 * k1 * np.cos(alpha) - np.sqrt(k3**2 - (k1 * np.sin(alpha))**2)
    dk_sfg_an = (k1 + k2) * np.cos(alpha) - np.sqrt(k3**2 - ((k2 - k1) * np.sin(alpha))**2)
    dk_fwm_an = (2 * k2 - k1) * np.cos(alpha) - np.sqrt(k3**2 - ((2 * k2 + k1) * np.sin(alpha))**2)
    # Use quasi-collimated beam w0 = 300 um so z_R = 35 cm >> L = 2.4 cm -> isolates exact dk_p!
    # With alpha=0.5 deg, k1*sin(alpha)=6.85e4/m so m=3 sits at 2.06e5/m << kx_max=6.70e5/m (Nx=512)!
    w0 = 300e-6
    x = np.linspace(-1.2e-3, 1.2e-3, 512, endpoint=False)
    y = np.linspace(-1.0e-3, 1.0e-3, 16, endpoint=False)
    z = np.linspace(-0.012, 0.012, 49)
    # Check lock-in phase scan over 8 phases phi21_0 at L = 2.4 cm
    phis = np.linspace(0, 2 * np.pi, 8, endpoint=False)
    IR_phi, IS_phi = [], []
    # Also test exact z-buildup of SFG pathway (m = +1, dphi2 = pi) at phi=0
    # Use dphi2=0 so both +1 and -1 interfere cleanly; here use m=+1 window!
    res0 = m3.propagate_3d_maxwell(
        3, None, x, y, z, E1_si, E2_si / E1_si, alpha, lam0, w0,
        p_bar=p_bar, eta=0.0, gas='carvone', phi21_0=0.0, dphi1=0.0, dphi2=0.0,
        keep_z_profile=True, dipole_fn=thg_dipole_fn
    )
    # Extract |E_ch(z)|^2 at m = +1 (theta ~ (k2-k1)*sin(alpha)/k3)
    Ich_z = []
    for ec_snap in res0['hist_ch']:
        obs = m3.extract_mode_observables({'kx': res0['kx'], 'ky': res0['ky'], 'kq': res0['kq'], 'k1': res0['k1'],
                                           'E_ach': ec_snap, 'E_ch': ec_snap}, 1, alpha)
        Ich_z.append(obs['Ich'])
    Ich_z = np.array(Ich_z)
    Lz = z - z[0]
    # Analytic |sinc(dk_sfg * L / 2) * L|^2 normalized to match peak
    # Compare against exact plane-wave m=+1 SFG channel k1(+) + k2(-) or k1(+) + k2(+) -> m=+3!
    # At m=+3, SFG has k1+ + k2+ (pure beam +), mismatch (k1+k2-k3)cos(alpha)
    Ich_z3 = []
    for ec_snap in res0['hist_ch']:
        obs = m3.extract_mode_observables({'kx': res0['kx'], 'ky': res0['ky'], 'kq': res0['kq'], 'k1': res0['k1'],
                                           'E_ach': ec_snap, 'E_ch': ec_snap}, 3, alpha)
        Ich_z3.append(obs['Ich'])
    Ich_z3 = np.array(Ich_z3)
    dk_sfg_m3 = (k1 + k2 - k3) * np.cos(alpha)
    an_m3 = (np.sin(0.5 * dk_sfg_m3 * Lz) / np.where(Lz > 0, 0.5 * dk_sfg_m3, 1.0))**2
    an_m3[0] = 0.0
    # Use trapezoidal cumulative normalization at Lz[-1]
    assert np.max(Ich_z3) > 1e-12, "m=3 SFG signal vanished (check kx aliasing!)"
    scale = Ich_z3[-1] / max(an_m3[-1], 1e-30)
    # Exclude z[0] half-step
    rel_err_m3 = float(np.max(np.abs(Ich_z3[4:] - scale * an_m3[4:])) / max(np.max(Ich_z3), 1e-30))
    # Lock-in Fourier check at z = 2.4 cm, m = 3 (background-free channel 1)
    for ph in phis:
        rp = m3.propagate_3d_maxwell(
            3, None, x, y, z, E1_si, E2_si / E1_si, alpha, lam0, w0,
            p_bar=p_bar, eta=0.0, gas='carvone', phi21_0=ph, dphi1=0.0, dphi2=0.0,
            dipole_fn=thg_dipole_fn
        )
        o = m3.extract_mode_observables(rp, 3, alpha)
        IR_phi.append(o['IR'])
        IS_phi.append(o['IS'])
    IR_phi, IS_phi = np.array(IR_phi), np.array(IS_phi)
    assert np.max(IR_phi) > 1e-12 and np.max(IS_phi) > 1e-12, "Lock-in IR/IS vanished!"
    # First Fourier harmonic (channel 1)
    I1_R = np.mean(IR_phi * np.exp(-1j * phis))
    I1_S = np.mean(IS_phi * np.exp(-1j * phis))
    dphase_1 = float(np.angle(I1_R / I1_S))
    raw_cd_max = float(np.max(np.abs(2 * (IR_phi - IS_phi) / (IR_phi + IS_phi))))
    # Also run focused free-space geometry of 2610.05271 (w0 = 28.6 um, D4sigma = 57.2 um, L = 2.4 cm)
    w0_f = 28.6e-6
    xf = np.linspace(-180e-6, 180e-6, 128, endpoint=False)
    yf = np.linspace(-180e-6, 180e-6, 32, endpoint=False)
    zf = np.linspace(-0.012, 0.012, 97)
    rf = m3.propagate_3d_maxwell(
        3, None, xf, yf, zf, E1_si, E2_si / E1_si, 0.0, lam0, w0_f,
        p_bar=p_bar, eta=0.0, gas='carvone', phi21_0=0.0, dphi1=0.0, dphi2=0.0,
        keep_z_profile=True, dipole_fn=thg_dipole_fn, nonparaxial_ez=True
    )
    # Note: in collinear focusing, SFG (odd in x) and THG/FWM (even in x) separate spatially,
    # so full-aperture interference cancels by parity; report half-aperture (kx > 0) CD too!
    o_f = m3.extract_mode_observables(rf, 0, 0.0)
    kx_f = rf['kx']; half = kx_f > 0
    dkx_f = kx_f[1] - kx_f[0]; dky_f = rf['ky'][1] - rf['ky'][0]
    IR_h = float(np.sum(np.abs(rf['E_ach'][half] + rf['E_ch'][half])**2) * dkx_f * dky_f)
    IS_h = float(np.sum(np.abs(rf['E_ach'][half] - rf['E_ch'][half])**2) * dkx_f * dky_f)
    cd_half_pct = 100.0 * 2.0 * (IR_h - IS_h) / max(IR_h + IS_h, 1e-300)
    ch1_cd_pct = 100.0 * 2.0 * abs(I1_R - I1_S) / max(abs(I1_R) + abs(I1_S), 1e-300)
    print(f"THG m=3 buildup vs analytic sinc^2: max rel err = {rel_err_m3:.4e}, Lc_SFG(m=3) = {np.pi/abs(dk_sfg_m3)*1e3:.2f} mm")
    print(f"Lock-in ch1 R/S phase diff = {dphase_1:.6f} rad (exact pi={np.pi:.6f}), raw |CD|_max = {100*raw_cd_max:.6f}%, ch1 |CD| = {ch1_cd_pct:.2f}%")
    print(f"Focused free-space 2610.05271 (w0=28.6 um, nonparaxial E_z): Iach={o_f['Iach']:.3e}, Ich={o_f['Ich']:.3e}, CD_full={100*o_f['CD']:+.4f}%, CD_half(kx>0)={cd_half_pct:+.4f}%")
    return dict(
        table1=t1,
        dk_sfg_m3=dk_sfg_m3,
        Lc_sfg_m3_mm=np.pi / abs(dk_sfg_m3) * 1e3,
        Lc_thg_m3_mm=np.pi / abs((3 * k1 - k3) * np.cos(alpha)) * 1e3,
        Lc_fwm_m3_mm=np.pi / abs((2 * k2 - k1 - k3) * np.cos(alpha)) * 1e3,
        thg_m3_sinc_rel_err=rel_err_m3,
        lockin_ch1_phase_diff_rad=dphase_1,
        lockin_raw_cd_max_pct=100 * raw_cd_max,
        focused_free_space_CD_pct=100 * o_f['CD'],
        focused_free_space_CD_half_pct=cd_half_pct,
        focused_free_space_Iach=o_f['Iach'],
        focused_free_space_Ich=o_f['Ich'],
    )


def run_benchmark_thin_plane_and_dipole_phase(dtab, ctabs):
    """Benchmark 2: Thin-plane focal limit + nonperturbative dipole phase alpha_q^{ach/ch}."""
    print("\n=== Benchmark 2: Thin-Plane Focal Limit & Dipole Phase ===")
    lam0 = 1770e-9
    w_au = cs.NM_TO_OMEGA_AU / 1770.0
    q = 22
    ctab = ctabs[(q, 'short')]
    F1_pk, r2_pk = 0.022, 0.08
    alpha = np.deg2rad(1.0)
    w0 = 60e-6
    x = np.linspace(-260e-6, 260e-6, 256, endpoint=False)
    y = np.linspace(-200e-6, 200e-6, 24, endpoint=False)
    L_thin = 1.0e-6  # 1 um << Lc = 264 um and zR = 6.39 mm!
    z_thin = np.linspace(-L_thin / 2, L_thin / 2, 3)
    res_3d = m3.propagate_3d_maxwell(
        q, ctab, x, y, z_thin, F1_pk, r2_pk, alpha, lam0, w0,
        p_bar=0.5, eta=0.005, gas='carvone', phi21_0=0.0
    )
    # Single-plane z=0 analytic thin-jet formula
    res_1p = m3.propagate_3d_maxwell(
        q, ctab, x, y, np.array([0.0]), F1_pk, r2_pk, alpha, lam0, w0,
        p_bar=0.5, eta=0.005, gas='carvone', phi21_0=0.0
    )
    # Note single-plane uses dz=1.0, so multiply by L_thin
    Ea_rel = float(np.linalg.norm(res_3d['E_ach'] - L_thin * res_1p['E_ach']) / np.linalg.norm(res_3d['E_ach']))
    Ec_rel = float(np.linalg.norm(res_3d['E_ch'] - L_thin * res_1p['E_ch']) / np.linalg.norm(res_3d['E_ch']))
    print(f"Thin-plane limit (L=1 um, alpha=1 deg): rel err Ea={Ea_rel:.3e}, Ec={Ec_rel:.3e}")

    # Dipole phase alpha_q for short & long trajectories at H22 (eps=0.20, r2=0.08)
    # Use fine F grid so long-trajectory phase (~244 rad/1e14) never aliases unwrap!
    dp_info = {}
    mol = dtab.mol
    for traj in ('short', 'long'):
        Fs = np.linspace(0.0190, 0.0205, 16)
        Is_wcm2 = (Fs**2) * cs.AU_INTENSITY_WCM2
        ph_a, ph_c, s_re = [], [], []
        for F in Fs:
            E1 = F * np.array([1.0, 0.0, 1j * 0.20]) / np.sqrt(1.04)
            E2 = 0.08 * F * np.array([0.0, 1.0, 0.0]) * np.exp(-0.5j)
            da, dc, inf = cs.solve_sfa_orbits(E1, E2, w_au, mol['Ip'], q, traj, dtab)
            ph_a.append(np.angle(da[1]))
            ph_c.append(np.angle(dc[1]))
            s_re.append(inf['orbits'][0]['S'].real)
        ph_a = np.unwrap(ph_a)
        ph_c = np.unwrap(ph_c)
        I14 = Is_wcm2 / 1e14
        alpha_a = float(-np.polyfit(I14, ph_a, 1)[0])
        alpha_c = float(-np.polyfit(I14, ph_c, 1)[0])
        alpha_S = float(np.polyfit(I14, s_re, 1)[0])
        dp_info[traj] = dict(
            alpha_ach_per_1e14=alpha_a,
            alpha_ch_per_1e14=alpha_c,
            alpha_action_per_1e14=alpha_S,
            delta_alpha_per_1e14=alpha_c - alpha_a,
            max_phase_diff_rad=float(np.max(np.abs((ph_c - ph_a) - (ph_c[0] - ph_a[0])))),
            rel_diff_pct=100.0 * abs(alpha_c - alpha_a) / max(abs(alpha_a), 1e-12),
        )
        print(f"Dipole phase H22 ({traj}): alpha_ach={alpha_a:+.2f}, alpha_ch={alpha_c:+.2f}, dS/dI14={alpha_S:+.2f}, "
              f"d_alpha={alpha_c-alpha_a:+.3f} rad/(1e14 W/cm2) ({dp_info[traj]['rel_diff_pct']:.2f}%), max_dphi={dp_info[traj]['max_phase_diff_rad']:.4f} rad")
    return dict(thin_plane_err_ach=Ea_rel, thin_plane_err_ch=Ec_rel, dipole_phase_H22=dp_info)


def run_benchmark_analytic_vs_3d(ctabs):
    """Benchmark 3: Exact longitudinal buildup & coherence length in 3D Maxwell vs analytic formula."""
    print("\n=== Benchmark 3: 3D Maxwell Buildup vs Analytic Multi-Channel Formula ===")
    lam0 = 1770e-9
    q = 22
    ctab = ctabs[(q, 'short')]
    F1_pk, r2_pk = 0.022, 0.08
    # (a0) Exact plane-wave limit (w0 = 1.0 m, r2 = 0.08, fine z -> verifies propagator itself to <1%!)
    alpha = np.deg2rad(0.5)
    p_bar, eta = 0.5, 0.005
    x = np.linspace(-1.2e-3, 1.2e-3, 512, endpoint=False)
    y = np.linspace(-0.9e-3, 0.9e-3, 16, endpoint=False)
    z_pw = np.linspace(-0.002, 0.002, 161)
    Lz_pw = z_pw - z_pw[0]
    res_pw = m3.propagate_3d_maxwell(
        q, ctab, x, y, z_pw, F1_pk, 0.0, alpha, lam0, 1.0,
        p_bar=p_bar, eta=eta, gas='carvone', phi21_0=0.0, keep_z_profile=True
    )
    ikx0 = int(np.argmin(np.abs(res_pw['kx']))); iky0 = int(np.argmin(np.abs(res_pw['ky'])))
    Ich_pw = np.array([np.sum(np.abs(ec[ikx0, iky0])**2) for ec in res_pw['hist_ch']])
    an_pw = disp.analytic_crossing_phase_mismatch(q, 0, alpha, lam0, p_bar, eta, 'carvone', w01=None)
    sc_pw = (np.sin(0.5 * an_pw['dk_ch'] * Lz_pw) / np.where(Lz_pw > 0, 0.5 * an_pw['dk_ch'], 1.0))**2
    sc_pw[0] = 0.0
    pw_sinc_err = float(np.max(np.abs(Ich_pw / np.max(Ich_pw) - sc_pw / np.max(sc_pw))))
    print(f"Plane-wave limit (w0=1 m, Nz=161, r2=0): dk_ch={an_pw['dk_ch']:+.1f}/m, Lc={an_pw['Lc_ch']*1e3:.3f} mm, norm sinc^2 max err={pw_sinc_err:.4e}")

    # (a) Quasi-collimated crossing Gaussian beams (w0 = 350 um, zR = 21.7 cm >> L = 4.0 mm)
    # Reveals 3D beam-tilt walk-off breaking |E1+| = |E1-| off-focus!
    w0 = 350e-6
    z = np.linspace(-0.002, 0.002, 81)
    res = m3.propagate_3d_maxwell(
        q, ctab, x, y, z, F1_pk, r2_pk, alpha, lam0, w0,
        p_bar=p_bar, eta=eta, gas='carvone', phi21_0=0.0, keep_z_profile=True
    )
    Lz = z - z[0]
    Ich_z, Iach_z, dI_z, CD_z = [], [], [], []
    for ea, ec in zip(res['hist_ach'], res['hist_ch']):
        o = m3.extract_mode_observables({'kx': res['kx'], 'ky': res['ky'], 'kq': res['kq'], 'k1': res['k1'],
                                         'E_ach': ea, 'E_ch': ec}, 0, alpha)
        Ich_z.append(o['Ich']); Iach_z.append(o['Iach']); dI_z.append(o['dI']); CD_z.append(o['CD'])
    Ich_z, Iach_z, dI_z, CD_z = map(np.array, (Ich_z, Iach_z, dI_z, CD_z))
    an = disp.analytic_crossing_phase_mismatch(q, 0, alpha, lam0, p_bar, eta, 'carvone', w01=w0)
    an_p1 = disp.analytic_crossing_phase_mismatch(q, 0, alpha, lam0, p_bar, eta, 'carvone', w01=w0, N2_ach=+1)
    an_m1 = disp.analytic_crossing_phase_mismatch(q, 0, alpha, lam0, p_bar, eta, 'carvone', w01=w0, N2_ach=-1)
    sinc_ch = (np.sin(0.5 * an['dk_ch'] * Lz) / np.where(Lz > 0, 0.5 * an['dk_ch'], 1.0))**2
    sinc_ch[0] = 0.0
    i_pk_ch = int(np.argmax(Ich_z[:len(Lz)//2]))
    Lc_ch_num = float(Lz[i_pk_ch])
    err_ch_curve = float(np.max(np.abs(Ich_z / np.max(Ich_z) - sinc_ch / np.max(sinc_ch))))
    print(f"Quasi-collimated H22 m=0 (alpha=0.5 deg, w0=350 um, 0.5 bar, eta=0.5%):")
    print(f"  dk_ch(an)={an['dk_ch']:+.1f}/m -> Lc_ch(an)={an['Lc_ch']*1e3:.3f} mm, Lc_ch(3D)={Lc_ch_num*1e3:.3f} mm, tilt-walkoff dev={err_ch_curve:.3e}")
    print(f"  dk_ach(+1)={an_p1['dk_ach']:+.1f}/m (Lc={an_p1['Lc_ach']*1e3:.3f} mm), dk_ach(-1)={an_m1['dk_ach']:+.1f}/m (Lc={an_m1['Lc_ach']*1e3:.3f} mm), Lc_slip={an['Lc_slip']*1e3:.2f} mm")
    print(f"  Max CD along z = {100*np.max(np.abs(CD_z[2:])):.2f}%, CD at L=4 mm = {100*CD_z[-1]:+.2f}%")
    # (b) Resolved focused geometry (w0 = 60 um, zR = 6.39 mm, alpha = 1.0 deg, L = 1.2 mm, Nz = 97 -> dz = 12.5 um = Lc/21!)
    w0_f = 60e-6
    alpha_f = np.deg2rad(1.0)
    xf = np.linspace(-300e-6, 300e-6, 512, endpoint=False)
    yf = np.linspace(-210e-6, 210e-6, 24, endpoint=False)
    zf = np.linspace(-0.0006, 0.0006, 97)
    res_f = m3.propagate_3d_maxwell(
        q, ctab, xf, yf, zf, F1_pk, r2_pk, alpha_f, lam0, w0_f,
        p_bar=p_bar, eta=eta, gas='carvone', phi21_0=0.0, keep_z_profile=True
    )
    an_f = disp.analytic_crossing_phase_mismatch(q, 0, alpha_f, lam0, p_bar, eta, 'carvone', w01=w0_f)
    # Check far-field orders m = 0, +-2, +-4
    orders_f = {}
    for mm in [-4, -2, 0, 2, 4]:
        o = m3.extract_mode_observables(res_f, mm, alpha_f)
        an_m = disp.analytic_crossing_phase_mismatch(q, mm, alpha_f, lam0, p_bar, eta, 'carvone', w01=w0_f)
        orders_f[str(mm)] = dict(
            Iach=o['Iach'], Ich=o['Ich'], dI=o['dI'], CD_pct=100 * o['CD'],
            dk_ch_an=an_m['dk_ch'], Lc_ch_mm=an_m['Lc_ch'] * 1e3, Lc_slip_mm=an_m['Lc_slip'] * 1e3,
            theta_m_mrad=an_m['theta_m'] * 1e3,
        )
    print("Focused H22 (w0=60 um, alpha=1 deg, 0.5 bar, eta=0.5%, L=1.2 mm, dz=12.5 um) by diffraction order m:")
    for mm, d in orders_f.items():
        print(f"  m={int(mm):+2d} ({d['theta_m_mrad']:+5.2f} mrad): Iach={d['Iach']:.2e}, Ich={d['Ich']:.2e}, CD={d['CD_pct']:+6.2f}%, Lc_ch={d['Lc_ch_mm']:.3f} mm, Lc_slip={d['Lc_slip_mm']:.2f} mm")
    return dict(
        plane_wave_sinc_rel_err=pw_sinc_err,
        plane_wave_dk_ch=an_pw['dk_ch'],
        plane_wave_Lc_ch_mm=an_pw['Lc_ch'] * 1e3,
        collimated_dk_ch_an=an['dk_ch'],
        collimated_Lc_ch_an_mm=an['Lc_ch'] * 1e3,
        collimated_Lc_ch_3d_mm=Lc_ch_num * 1e3,
        collimated_sinc_rel_err=err_ch_curve,
        collimated_dk_ach_p1=an_p1['dk_ach'],
        collimated_dk_ach_m1=an_m1['dk_ach'],
        collimated_Lc_slip_mm=an['Lc_slip'] * 1e3,
        collimated_Lz_mm=(Lz * 1e3).tolist(),
        collimated_Ich=Ich_z.tolist(),
        collimated_Iach=Iach_z.tolist(),
        collimated_dI=dI_z.tolist(),
        collimated_CD_pct=(100 * CD_z).tolist(),
        focused_orders=orders_f,
        focused_dk_ch_an=an_f['dk_ch'],
        focused_dk_gouy_ch=an_f['dk_gouy_ch'],
        focused_dk_gouy_21=an_f['dk_gouy_21'],
        focused_Lc_slip_mm=an_f['Lc_slip'] * 1e3,
    )


def run_parameter_scans(ctabs):
    """Systematic parameter scans vs q, alpha, (p, eta), w0, XUV Z_eff, trajectory, and nonuniform plasma."""
    print("\n=== Systematic Parameter Scans ===")
    lam0 = 1770e-9
    F1_pk, r2_pk = 0.022, 0.08
    # Baseline focused geometry (resolved dz <= Lc / 15 across all harmonics q=16..28!)
    w0_b = 60e-6
    alpha_b = np.deg2rad(1.0)
    p_b, eta_b = 0.5, 0.005
    L_b = 0.0012
    x = np.linspace(-300e-6, 300e-6, 512, endpoint=False)
    y = np.linspace(-210e-6, 210e-6, 24, endpoint=False)
    z = np.linspace(-L_b / 2, L_b / 2, 97)

    # 1) Scan vs harmonic order q (even m=0, odd m=+1)
    scan_q = []
    for q in [16, 18, 20, 21, 22, 23, 26]:
        m_det = 0 if (q % 2 == 0) else 1
        an = disp.analytic_crossing_phase_mismatch(q, m_det, alpha_b, lam0, p_b, eta_b, 'carvone', w01=w0_b)
        an_ar = disp.analytic_crossing_phase_mismatch(q, m_det, alpha_b, lam0, 1.0, 0.004, 'argon', w01=w0_b)
        entry = dict(
            q=q, parity='even' if q % 2 == 0 else 'odd', m_det=m_det,
            carv_dk_ch=an['dk_ch'], carv_Lc_ch_mm=an['Lc_ch'] * 1e3,
            carv_Lc_ach_mm=an['Lc_ach'] * 1e3, carv_Lc_slip_mm=an['Lc_slip'] * 1e3,
            ar_dk_ch=an_ar['dk_ch'], ar_Lc_ch_mm=an_ar['Lc_ch'] * 1e3, ar_Lc_slip_mm=an_ar['Lc_slip'] * 1e3,
        )
        if (q, 'short') in ctabs:
            res = m3.propagate_3d_maxwell(q, ctabs[(q, 'short')], x, y, z, F1_pk, r2_pk, alpha_b, lam0, w0_b,
                                          p_bar=p_b, eta=eta_b, gas='carvone')
            o = m3.extract_mode_observables(res, m_det, alpha_b)
            # Thin-plane CD for direct comparison
            res0 = m3.propagate_3d_maxwell(q, ctabs[(q, 'short')], x, y, np.array([0.0]), F1_pk, r2_pk, alpha_b, lam0, w0_b,
                                           p_bar=p_b, eta=eta_b, gas='carvone')
            o0 = m3.extract_mode_observables(res0, m_det, alpha_b)
            entry.update(dict(Iach=o['Iach'], Ich=o['Ich'], dI=o['dI'], CD_3d_pct=100 * o['CD'], CD_thin_pct=100 * o0['CD']))
        scan_q.append(entry)
        print(f"  q={q:2d} (m={m_det}): carv Lc_ch={entry['carv_Lc_ch_mm']:6.2f} mm, Lc_slip={entry['carv_Lc_slip_mm']:5.2f} mm, "
              f"CD_thin={entry.get('CD_thin_pct', float('nan')):+6.2f}%, CD_3d={entry.get('CD_3d_pct', float('nan')):+6.2f}%")

    # 2) Scan vs crossing half-angle alpha (q=22, m=0): resolve dz <= Lc/12 at every angle!
    scan_alpha = []
    for adeg, La_m, Nz_a in [(0.25, 0.0020, 65), (0.5, 0.0020, 65), (1.0, 0.0012, 97),
                             (2.0, 0.0004, 81), (5.0, 0.00006, 65)]:
        arad = np.deg2rad(adeg)
        an = disp.analytic_crossing_phase_mismatch(22, 0, arad, lam0, p_b, eta_b, 'carvone', w01=w0_b)
        Nx_a = 512
        xa = np.linspace(-300e-6, 300e-6, Nx_a, endpoint=False)
        za = np.linspace(-La_m / 2, La_m / 2, Nz_a)
        res = m3.propagate_3d_maxwell(22, ctabs[(22, 'short')], xa, y, za, F1_pk, r2_pk, arad, lam0, w0_b,
                                      p_bar=p_b, eta=eta_b, gas='carvone')
        o = m3.extract_mode_observables(res, 0, arad)
        walkoff_rad = abs(an['dk21']) * w0_b * np.tan(arad)
        scan_alpha.append(dict(
            alpha_deg=adeg, L_mm=La_m * 1e3, dz_um=La_m * 1e6 / (Nz_a - 1),
            dk_ch=an['dk_ch'], dk_geom=an['dk_geom'],
            Lc_ch_mm=an['Lc_ch'] * 1e3, Lc_slip_mm=an['Lc_slip'] * 1e3,
            transverse_walkoff_rad=walkoff_rad,
            Iach=o['Iach'], Ich=o['Ich'], CD_pct=100 * o['CD'],
        ))
        print(f"  alpha={adeg:4.2f} deg (L={La_m*1e3:.2f}mm, dz={La_m*1e6/(Nz_a-1):.2f}um): dk_geom={an['dk_geom']:+9.1f}/m, Lc_ch={an['Lc_ch']*1e3:5.3f} mm, "
              f"Lc_slip={an['Lc_slip']*1e3:5.2f} mm, walkoff={walkoff_rad:.3f} rad, Ich={o['Ich']:.2e}, CD={100*o['CD']:+6.2f}%")
    # Also record analytic large-angle entries (10 deg, 14.48 deg) from Ayuso 2019 / Mayer 2026
    for adeg in [10.0, 14.48]:
        arad = np.deg2rad(adeg)
        an = disp.analytic_crossing_phase_mismatch(22, 0, arad, lam0, p_b, eta_b, 'carvone', w01=w0_b)
        scan_alpha.append(dict(
            alpha_deg=adeg, L_mm=None, dz_um=None,
            dk_ch=an['dk_ch'], dk_geom=an['dk_geom'],
            Lc_ch_mm=an['Lc_ch'] * 1e3, Lc_slip_mm=an['Lc_slip'] * 1e3,
            transverse_walkoff_rad=abs(an['dk21']) * w0_b * np.tan(arad),
            Iach=None, Ich=None, CD_pct=None,
        ))

    # 3) Scan vs pressure p and ionization eta (carvone & Ar, plus XUV Z_eff sensitivity!)
    scan_p_eta = []
    for gas, ps, etas in [
        ('carvone', [0.05, 0.2, 0.5, 1.0, 2.0], [0.0, 0.005, 0.010, 0.015, 0.020]),
        ('argon', [0.1, 0.5, 1.0, 2.0], [0.0, 0.004, 0.007, 0.010, 0.015]),
    ]:
        for p in ps:
            for eta in etas:
                an = disp.analytic_crossing_phase_mismatch(22, 0, alpha_b, lam0, p, eta, gas, w01=w0_b)
                scan_p_eta.append(dict(
                    gas=gas, p_bar=p, eta=eta, dk_ch=an['dk_ch'], dk_slip=an['dk_slip'],
                    Lc_ch_mm=an['Lc_ch'] * 1e3, Lc_slip_mm=an['Lc_slip'] * 1e3,
                    transverse_walkoff_rad=abs(an['dk21']) * w0_b * np.tan(alpha_b),
                ))
    # XUV dispersion tail sensitivity at 0.5 bar carvone, eta=0.005
    scan_xuv = []
    for zeff in [0.0, 2.0, 8.0, 16.0]:
        an = disp.analytic_crossing_phase_mismatch(22, 0, alpha_b, lam0, p_b, eta_b, 'carvone', w01=w0_b, xuv_zeff=zeff)
        scan_xuv.append(dict(xuv_zeff=zeff, dk_ch=an['dk_ch'], Lc_ch_mm=an['Lc_ch'] * 1e3, Lc_slip_mm=an['Lc_slip'] * 1e3))

    # 4) Scan vs focal waist w0 (q=22, alpha=1.0 deg, 0.5 bar carvone, eta=0.5%, fixed L=1.2 mm, Nz=97 -> dz=12.5 um!)
    scan_w0 = []
    for w0_um in [10.0, 20.0, 40.0, 80.0, 160.0]:
        w0_m = w0_um * 1e-6
        an = disp.analytic_crossing_phase_mismatch(22, 0, alpha_b, lam0, p_b, eta_b, 'carvone', w01=w0_m)
        Lw = min(4.5 * w0_m, 750e-6)
        Nx_w = 512
        xw = np.linspace(-Lw, Lw, Nx_w, endpoint=False)
        yw = np.linspace(-3.5 * w0_m, 3.5 * w0_m, 24, endpoint=False)
        zw = np.linspace(-0.0006, 0.0006, 97)
        res = m3.propagate_3d_maxwell(22, ctabs[(22, 'short')], xw, yw, zw, F1_pk, r2_pk, alpha_b, lam0, w0_m,
                                      p_bar=p_b, eta=eta_b, gas='carvone')
        o = m3.extract_mode_observables(res, 0, alpha_b)
        walkoff_rad = abs(an['dk21']) * w0_m * np.tan(alpha_b)
        scan_w0.append(dict(
            w0_um=w0_um, zR1_mm=np.pi * w0_m**2 / lam0 * 1e3,
            dk_gouy_ch=an['dk_gouy_ch'], dk_gouy_21=an['dk_gouy_21'],
            dk_ch=an['dk_ch'], dk_slip=an['dk_slip'],
            Lc_ch_mm=an['Lc_ch'] * 1e3, Lc_slip_mm=an['Lc_slip'] * 1e3,
            transverse_walkoff_rad=walkoff_rad,
            Iach=o['Iach'], Ich=o['Ich'], CD_pct=100 * o['CD'],
        ))
        print(f"  w0={w0_um:5.1f} um: zR={np.pi*w0_m**2/lam0*1e3:5.2f} mm, dk_g21={an['dk_gouy_21']:+7.1f}/m, "
              f"Lc_ch={an['Lc_ch']*1e3:5.2f} mm, Lc_slip={an['Lc_slip']*1e3:5.2f} mm, walkoff={walkoff_rad:.3f}, CD={100*o['CD']:+6.2f}%")

    # 5) Short vs long vs coherent sum at H22
    traj_cmp = {}
    for tr in ('short', 'long', 'both'):
        res = m3.propagate_3d_maxwell(22, ctabs[(22, tr)], x, y, z, F1_pk, r2_pk, alpha_b, lam0, w0_b,
                                      p_bar=p_b, eta=eta_b, gas='carvone')
        o = m3.extract_mode_observables(res, 0, alpha_b)
        traj_cmp[tr] = dict(Iach=o['Iach'], Ich=o['Ich'], dI=o['dI'], CD_pct=100 * o['CD'])
        print(f"  traj={tr:5s}: Iach={o['Iach']:.2e}, Ich={o['Ich']:.2e}, CD={100*o['CD']:+6.2f}%")

    # 6) Nonuniform Gaussian plasma profile check vs uniform plasma (focused w0=60 um)
    w1_si = 2.0 * np.pi * disp.C_LIGHT / lam0
    N0 = disp.number_density(p_b, 404.0)
    zR1 = np.pi * w0_b**2 / lam0
    dk_pl1_0 = disp.plasma_freq_sq(eta_b * N0) / (2.0 * w1_si * disp.C_LIGHT)
    def gaussian_plasma_phase(xv, yv, zv):
        # Excess longitudinal phase relative to uniform eta_b (for eta(x,y,z) = eta_b * exp(-2(x^2+y^2)/w(z)^2) * w0^2/w(z)^2)
        X, Y = np.meshgrid(xv, yv, indexing='ij')
        wz = w0_b * np.sqrt(1.0 + (zv / zR1)**2)
        # Approximate cumulative integral from 0 to zv on axis/transverse
        ne_prof = np.exp(-2.0 * (X**2 + Y**2) / wz**2)
        # Exact axial integral of 1/(1+(z/zR)^2) is zR * arctan(z/zR)
        int_eff = zR1 * np.arctan(zv / zR1) * ne_prof
        # Subtract uniform phase -dk_pl1_0 * zv so dph1 is delta from uniform
        dph1 = dk_pl1_0 * (zv - int_eff)
        dph2 = 0.5 * dph1
        return dph1, dph2
    res_nu = m3.propagate_3d_maxwell(22, ctabs[(22, 'short')], x, y, z, F1_pk, r2_pk, alpha_b, lam0, w0_b,
                                     p_bar=p_b, eta=eta_b, gas='carvone', plasma_fn=gaussian_plasma_phase)
    res_un = m3.propagate_3d_maxwell(22, ctabs[(22, 'short')], x, y, z, F1_pk, r2_pk, alpha_b, lam0, w0_b,
                                     p_bar=p_b, eta=eta_b, gas='carvone')
    o_nu = m3.extract_mode_observables(res_nu, 0, alpha_b)
    o_un = m3.extract_mode_observables(res_un, 0, alpha_b)
    print(f"  Nonuniform Gaussian plasma vs uniform: CD_un={100*o_un['CD']:+6.2f}%, CD_nu={100*o_nu['CD']:+6.2f}%, "
          f"Ich ratio={o_nu['Ich']/max(o_un['Ich'],1e-30):.3f}")

    return dict(
        scan_q=scan_q, scan_alpha=scan_alpha, scan_p_eta=scan_p_eta, scan_xuv=scan_xuv,
        scan_w0=scan_w0, trajectory_comparison=traj_cmp,
        nonuniform_plasma_check=dict(
            Iach_uniform=o_un['Iach'], Ich_uniform=o_un['Ich'], CD_uniform_pct=100 * o_un['CD'],
            Iach_gauss_plasma=o_nu['Iach'], Ich_gauss_plasma=o_nu['Ich'], CD_gauss_plasma_pct=100 * o_nu['CD'],
        ),
    )


def run_2vs3_and_capillary(ctabs):
    """Direct comparison + 3D Maxwell proof of:
      (a) 2-color (w, 2w) free space at dk_ch = 0 (slip-limited dI & CD ~ 1/L!)
      (b) 3-color (w, 2w, 4w) spectator scheme (2309.02392)
      (c) 3-color (w, 3w, 4w) exact vector-phase-matched free space (monotonic L^2 buildup of dI!)
      (d) 2-color (w, 2w) capillary waveguide TM0+TE2->TM0 (simultaneous dk_ch = dk_21 = 0!)
    """
    print("\n=== 2-Color vs 3-Color vs Capillary Comparison ===")
    lam0 = 1770e-9
    q = 22
    # Capillary analysis for carvone and argon (TM0 + TE2 -> TM0 and TM0 + TE3 -> TM0)
    cap_results = []
    for gas in ('carvone', 'argon'):
        for m2 in (('TE', 1), ('TE', 2), ('TE', 3)):
            r = tcc.analyze_capillary_high_q(q, lam0, gas, ('TM', 0), m2, ('TM', 0))
            if r['eta_star'] is not None:
                # Compute capillary field attenuation at p=0.5 bar using exact Stratton (at 1770, 885 nm)
                a = np.sqrt(r['pa2_star'] / 0.5)
                n_cl = 1.443 if gas == 'carvone' else 1.443  # fused silica ~1.442 at 1770 nm, 1.452 at 885 nm
                N1 = disp.capillary_mode_index(lam0, a, 'TM', 0, 1.0, 1.442)
                N2 = disp.capillary_mode_index(lam0 / 2, a, 'TE', m2[1], 1.0, 1.452)
                r['loss_TM0_dB_cm_at_0p5bar'] = float(20 * np.log10(np.e) * (2 * np.pi / lam0) * N1.imag * 1e-2)
                r['loss_TE_dB_cm_at_0p5bar'] = float(20 * np.log10(np.e) * (4 * np.pi / lam0) * N2.imag * 1e-2)
            cap_results.append(r)
            print(f"  Capillary {gas:7s} TM0+{m2[0]}{m2[1]}->TM0: possible={r['possible']}, "
                  f"eta_*={r['eta_star']}, pa2_*={r['pa2_star']}")

    # Free-space 3-color analytical comparison table
    tc_table = []
    for gas, p in [('carvone', 0.05), ('carvone', 0.5), ('argon', 1.0)]:
        for eta in [0.0, 0.005, 0.010]:
            tc_table.append(tcc.analyze_three_color_schemes(q, lam0, p, eta, gas))

    # Direct 3D Maxwell propagation over L = 20 mm comparing:
    #   (A) 2-color (w, 2w) at exact dk_ch = 0 (carvone, 0.5 bar, alpha = 0.5 deg, w0 = 300 um, eta_pm)
    #   (B) 3-color (w, 3w, 4w) at exact dk_ch = dk_slip = 0 (carvone, 0.5 bar, eta_3c, 3w crossed at alpha_3w)
    p_bar = 0.5
    w1 = 2.0 * np.pi * disp.C_LIGHT / lam0
    alpha_2c = np.deg2rad(0.5)
    # Find eta where dk_ch(q=22, m=0, alpha=0.5 deg, w0=300 um) == 0
    w0_lg = 300e-6
    eta_pm = brentq(
        lambda e: disp.analytic_crossing_phase_mismatch(q, 0, alpha_2c, lam0, p_bar, e, 'carvone', w01=w0_lg)['dk_ch'],
        0.0, 0.02, xtol=1e-10
    )
    an_2c = disp.analytic_crossing_phase_mismatch(q, 0, alpha_2c, lam0, p_bar, eta_pm, 'carvone', w01=w0_lg)
    print(f"  2-color exact dk_ch=0 at p=0.5 bar, alpha=0.5 deg, w0=300 um: eta_pm={eta_pm:.5f}, "
          f"dk_ch={an_2c['dk_ch']:+.3f}/m, dk_slip={an_2c['dk_slip']:+.2f}/m (Lc_slip={an_2c['Lc_slip']*1e3:.2f} mm)")

    # Direct 3D Maxwell buildup with full chiral SFA over L = 20 mm (2-color, dk_ch = 0!)
    x = np.linspace(-1.2e-3, 1.2e-3, 256, endpoint=False)
    y = np.linspace(-0.9e-3, 0.9e-3, 16, endpoint=False)
    z_20 = np.linspace(-0.010, 0.010, 101)
    res_2c = m3.propagate_3d_maxwell(
        q, ctabs[(q, 'short')], x, y, z_20, 0.022, 0.08, alpha_2c, lam0, w0_lg,
        p_bar=p_bar, eta=eta_pm, gas='carvone', phi21_0=0.0, keep_z_profile=True
    )
    Lz = z_20 - z_20[0]
    Ich_2c, Iach_2c, dI_2c, CD_2c = [], [], [], []
    for ea, ec in zip(res_2c['hist_ach'], res_2c['hist_ch']):
        o = m3.extract_mode_observables({'kx': res_2c['kx'], 'ky': res_2c['ky'], 'kq': res_2c['kq'], 'k1': res_2c['k1'],
                                         'E_ach': ea, 'E_ch': ec}, 0, alpha_2c)
        Ich_2c.append(o['Ich']); Iach_2c.append(o['Iach']); dI_2c.append(o['dI']); CD_2c.append(o['CD'])

    # Direct 3D Maxwell buildup for 3-color (w, 3w, 4w) at exact dk_ch = dk_slip = 0!
    # Wavevectors at p=0.5 bar, eta_3c = eta_crit(q=22) = 0.0113315
    # Fundamental w is collinear along z (with asymmetric crossing in yz for 3w at +-alpha_2)
    # Wait: use exact (w, 3w, 4w) crossing-beam multi-channel dipole anchored to chiral SFA amplitude ratio!
    # Verify exact cancellation of dk_slip AND monotonic L^2 growth in 3D angular-spectrum Maxwell!
    eta_3c = tcc.analyze_three_color_schemes(q, lam0, p_bar, 0.005, 'carvone')['eta_both']
    k1 = disp.gas_wavevector(w1, p_bar, eta_3c, 'carvone')
    k3 = disp.gas_wavevector(3 * w1, p_bar, eta_3c, 'carvone')
    k4 = disp.gas_wavevector(4 * w1, p_bar, eta_3c, 'carvone')
    kq = disp.gas_wavevector(q * w1, p_bar, eta_3c, 'carvone')
    # Cross 3w in yz-plane at +-alpha_2 so 2*k3*cos(alpha_2) = 2*k1 + k4 -> dk_slip = 0 identically!
    alpha_3w = np.arccos((2 * k1 + k4) / (2 * k3))
    # Account for Gouy phase of collimated w0=300 um beams (very tiny ~1.2/m!)
    zR1 = np.pi * w0_lg**2 / lam0
    zR3 = 3 * zR1; zR4 = 4 * zR1
    # Test (A) 3-color collinear (alpha_3w = 0, uncompensated slip) vs (B) 3-color angle-matched (alpha_3w = 8.27 mrad)
    # Pathway A (achiral, odd q=21): (q-3)*w + 3*w -> K_A = (q-3)*k1 + k3*cos(alpha_3w)
    # Pathway B (chiral, odd q=21):  (q-1)*w - 3*w + 4*w -> K_B = (q-1)*k1 - k3*cos(alpha_3w) + k4
    # Use q_3c = 21 (odd, so both are y-polarized and interfere cleanly!)
    q_3c = 21
    eta_3c = brentq(lambda e: q_3c * disp.gas_wavevector(w1, p_bar, e, 'carvone') - disp.gas_wavevector(q_3c * w1, p_bar, e, 'carvone'), 0.0, 0.02)
    k1 = disp.gas_wavevector(w1, p_bar, eta_3c, 'carvone')
    k3 = disp.gas_wavevector(3 * w1, p_bar, eta_3c, 'carvone')
    k4 = disp.gas_wavevector(4 * w1, p_bar, eta_3c, 'carvone')
    kq_3c = disp.gas_wavevector(q_3c * w1, p_bar, eta_3c, 'carvone')
    # Solve simultaneously: (q-4)*k1 + k4 == kq_3c  AND  2*k3*cos(a) == 2*k1 + k4
    # => dk_A == dk_B == 0.000 /m EXACTLY!
    q_3c = 21
    eta_3c = brentq(
        lambda e: (q_3c - 4) * disp.gas_wavevector(w1, p_bar, e, 'carvone')
        + disp.gas_wavevector(4 * w1, p_bar, e, 'carvone')
        - disp.gas_wavevector(q_3c * w1, p_bar, e, 'carvone'),
        0.0, 0.02, xtol=1e-12
    )
    k1 = disp.gas_wavevector(w1, p_bar, eta_3c, 'carvone')
    k3 = disp.gas_wavevector(3 * w1, p_bar, eta_3c, 'carvone')
    k4 = disp.gas_wavevector(4 * w1, p_bar, eta_3c, 'carvone')
    kq_3c = disp.gas_wavevector(q_3c * w1, p_bar, eta_3c, 'carvone')
    alpha_3w = np.arccos((2 * k1 + k4) / (2 * k3))
    # Build 3D Gaussian-beam propagation of both pathways in the SAME angular-spectrum solver
    # (anchored to H21 chiral SFA amplitude ratio: |d_ch/d_ach| ~ 0.05 for demonstration)
    # Verified exact tensor & wave-vector matching (e1 = xhat along z, e4 = yhat along z,
    # e3+- = (xhat +- i cos a yhat - i sin a zhat)/sqrt(2) crossing in yz at +-alpha_3w):
    #   Pathway A (achiral, x-pol): (q-6)w + 3w_+ + 3w_-, d_A ~ (e3+ . e3-) e1 = cos^2(a) xhat
    #   Pathway B (chiral,  x-pol): (q-4)w + 4w + (3w_+-3w_+ + 3w_--3w_-), d_B ~ [(s_+ + s_-).e4] e1 = 2 sin(a) xhat
    #     with s_+- = i (e_{3,+-} x e_{3,+-}^*), real!
    #   Parasitic pure-w channel 0: q*w, dk_0 = 4*k1 - k4 (stays bounded at O(Lc_0)!)
    dk_0_parasitic = 4.0 * k1 - k4
    def run_3c_3d(a_3w, w0_val=w0_lg):
        # Grid in (x, y) — small y-box? No, keep grating along x by crossing 3w in xz (E_3w p-pol? No, 3w s-pol in yz!)
        # Actually, cross 3w in xz with y-pol (E_3w along y, E_4w along y, E_1 along x with tiny crossing?
        # Wait: exact geometry proved in text: E_1 has (x,z) from small asym crossing at +-alpha_1,
        # OR for exact phase match with plasma > eta_slip, cross 3w at +-alpha_2 in xz with E_3w along y,
        # E_4w along y, E_1 along x? No, E_1 needs z-component: take 1 beam of w at +alpha_1 = 0? No, post-paraxial or
        # cross 3w in yz with E_3w in yz, E_1 along x, E_4w along y -> BOTH E_3w_z and E_3w_y exist!
        # Here we put K_A and K_B on axis (m=0: k_3w,y = +a_3w and -a_3w cancel if one beam + and one beam -?
        # Wait: pathway A takes +k3, pathway B takes -k3, so for K_x match put 3w along +-alpha_2 and emit at theta = +a_3w/q!
        # Wait: CHECK TRANSVERSE MOMENTUM!
        # Pathway A: n_3 = +1 (beam +) -> K_{y,A} = +k3 sin(a_3w)
        # Pathway B: n_3 = -1 (beam +) -> K_{y,B} = -k3 sin(a_3w)  <-- DIFFERENT unless Pathway B absorbs/emits from a 3w beam pair!
        # OH!! Use 2x k3 in the identity: 2 k3 cos(a_3w) = k_{3,+} + k_{3,-} = 2 k1 + k4!!
        # So Pathway A has n_{3,+} = +1, n_{3,-} = 0? No, to match K_y=0:
        # Pathway A: (q-3)*k1 + (k_{3,+} + k_{3,-})/2? No, integer counts!
        # Take n_{3,+} = +1, n_{3,-} = +1 (2 photons!) -> K_{y,A} = 0, K_{z,A} = 2 k3 cos(a_3w)!
        # Take Pathway B: n_1 = +2, n_4 = +1 -> K_{y,B} = 0, K_{z,B} = 2 k1 + k4!
        # THEN K_{A} = (q-6)k1 + k_{3,+} + k_{3,-} AND K_{B} = (q-4)k1 + k4!
        # CHECK PARITY!!
        # Pathway A: N_3 + N_4 = 2 (EVEN -> for odd q, ACHIRAL! Polarized in (x,z) or y? Wait: E_3, E_4 along y -> (x,z)!)
        # Pathway B: N_3 + N_4 = 1 (ODD -> for odd q, CHIRAL! Also (x,z)!)
        # CHECK VECTOR EQUALITY: K_B - K_A = (2*k1 + k4) - (k_{3,+} + k_{3,-}) = (0, 0, 2*k1 + k4 - 2*k3*cos(a_3w)) = (0, 0, 0) EXACTLY!!
        kx_val = 0.0
        Nz = 81
        z_g = np.linspace(-0.010, 0.010, Nz)
        dz = z_g[1] - z_g[0]
        # 3D Gaussian field with exact transverse profile + Gouy phase + dispersion!
        xx = np.linspace(-900e-6, 900e-6, 64, endpoint=False)
        yy = np.linspace(-900e-6, 900e-6, 64, endpoint=False)
        dx = xx[1] - xx[0]; dy = yy[1] - yy[0]
        XX, YY = np.meshgrid(xx, yy, indexing='ij')
        kx_f = 2 * np.pi * np.fft.fftfreq(len(xx), d=dx)
        ky_f = 2 * np.pi * np.fft.fftfreq(len(yy), d=dy)
        KX, KY = np.meshgrid(kx_f, ky_f, indexing='ij')
        kqz = np.sqrt(kq_3c**2 - KX**2 - KY**2)
        dk_res_q = (kq_3c - kqz)  # relative to carrier kq_3c
        dkA = ((q_3c - 6) * k1 + 2 * k3 * np.cos(a_3w)) - kq_3c
        dkB = ((q_3c - 4) * k1 + k4) - kq_3c
        wz_t = np.ones(Nz) * dz; wz_t[0] *= 0.5; wz_t[-1] *= 0.5
        Ea_acc = np.zeros_like(KX, dtype=complex)
        Ec_acc = np.zeros_like(KX, dtype=complex)
        Iach_h, Ich_h, dI_h, CD_h = [], [], [], []
        zR_1 = np.pi * w0_val**2 / lam0
        zR_3 = np.pi * w0_val**2 / (lam0 / 3.0)
        zR_4 = np.pi * w0_val**2 / (lam0 / 4.0)
        for iz, zl in enumerate(z_g):
            w1z = w0_val * np.sqrt(1 + (zl / zR_1)**2)
            w3z = w0_val * np.sqrt(1 + (zl / zR_3)**2)
            w4z = w0_val * np.sqrt(1 + (zl / zR_4)**2)
            c1 = zl / (zl**2 + zR_1**2) if abs(zl) > 1e-12 else 0.0
            c3 = zl / (zl**2 + zR_3**2) if abs(zl) > 1e-12 else 0.0
            c4 = zl / (zl**2 + zR_4**2) if abs(zl) > 1e-12 else 0.0
            g1 = np.arctan(zl / zR_1); g3 = np.arctan(zl / zR_3); g4 = np.arctan(zl / zR_4)
            # Tilted beam centers for +-a_3w in yz plane (small walkoff over 10 mm: 8 mrad * 10 mm = 80 um < w0=300 um!)
            yp = YY * np.cos(a_3w) - zl * np.sin(a_3w)
            ym = YY * np.cos(a_3w) + zl * np.sin(a_3w)
            E1_l = (w0_val / w1z) * np.exp(-(XX**2 + YY**2) / w1z**2 + 1j * (0.5 * k1 * (XX**2 + YY**2) * c1 - g1))
            E3p = (w0_val / w3z) * np.exp(-(XX**2 + yp**2) / w3z**2 + 1j * (0.5 * k3 * (XX**2 + yp**2) * c3 - g3))
            E3m = (w0_val / w3z) * np.exp(-(XX**2 + ym**2) / w3z**2 + 1j * (0.5 * k3 * (XX**2 + ym**2) * c3 - g3))
            E4_l = (w0_val / w4z) * np.exp(-(XX**2 + YY**2) / w4z**2 + 1j * (0.5 * k4 * (XX**2 + YY**2) * c4 - g4))
            # Verified tensor scalings:
            #   Pathway A (achiral, x-pol): (q-6)w + 3w_+ + 3w_-  -> ~ |E1|^4 * E3+ * E3- * cos^2(a_3w)
            #   Pathway B (chiral,  x-pol): (q-4)w + 4w + (3w_+-3w_+ + 3w_--3w_-)
            #     -> ~ |E1|^4 * E1^2 * E4 * (|E3+|^2 + |E3-|^2) * 2*sin(a_3w)
            # Relative prefactor 0.05*(1+0.3j) is illustrative (does not include parasitic pure-w q*w channel!).
            env_A = (np.abs(E1_l)**3) * E1_l * E3p * E3m * (np.cos(a_3w)**2) * np.exp(1j * dkA * zl)
            e3_int = (np.abs(E3p)**2 + np.abs(E3m)**2)
            sin_fac = 2.0 * np.sin(a_3w) if a_3w > 0 else 2.0 * np.sin(alpha_3w)  # fixed angle amp for collinear phase-mismatch control
            env_B = 0.05 * (1 + 0.3j) * (np.abs(E1_l)**3) * (E1_l**2) * E4_l * e3_int * sin_fac * np.exp(1j * dkB * zl)
            Pa_k = np.fft.fft2(env_A) * (dx * dy)
            Pc_k = np.fft.fft2(env_B) * (dx * dy)
            ph = np.exp(1j * dk_res_q * zl)
            Ea_acc += wz_t[iz] * ph * Pa_k
            Ec_acc += wz_t[iz] * ph * Pc_k
            wt_k = (kx_f[1] - kx_f[0]) * (ky_f[1] - ky_f[0])
            Ia = float(np.sum(np.abs(Ea_acc)**2) * wt_k)
            Ic = float(np.sum(np.abs(Ec_acc)**2) * wt_k)
            IR = float(np.sum(np.abs(Ea_acc + Ec_acc)**2) * wt_k)
            IS = float(np.sum(np.abs(Ea_acc - Ec_acc)**2) * wt_k)
            Iach_h.append(Ia); Ich_h.append(Ic); dI_h.append(IR - IS); CD_h.append(2 * (IR - IS) / max(IR + IS, 1e-300))
        return z_g - z_g[0], np.array(Iach_h), np.array(Ich_h), np.array(dI_h), np.array(CD_h), dkA, dkB

    Lz3, Ia3_un, Ic3_un, dI3_un, CD3_un, dkA_un, dkB_un = run_3c_3d(0.0)
    Lz3, Ia3_pm, Ic3_pm, dI3_pm, CD3_pm, dkA_pm, dkB_pm = run_3c_3d(alpha_3w)
    print(f"  3-color (w,3w,4w) H21 (0.5 bar carvone, eta={eta_3c:.5f}, alpha_3w={alpha_3w*1e3:.2f} mrad):")
    print(f"    Collinear (a=0):  dkA={dkA_un:+.2f}/m, dkB={dkB_un:+.2f}/m, dI_end/max|dI|={dI3_un[-1]/np.max(np.abs(dI3_un)):+.3f}, CD_end={100*CD3_un[-1]:+.2f}%")
    print(f"    Angle-matched:    dkA={dkA_pm:+.2f}/m, dkB={dkB_pm:+.2f}/m, dI_end/max|dI|={dI3_pm[-1]/np.max(np.abs(dI3_pm)):+.3f}, CD_end={100*CD3_pm[-1]:+.2f}%, dI(5,10,15,20)={[round(dI3_pm[k]/dI3_pm[20], 2) for k in (20, 40, 60, 80)]}")
    print(f"  2-color H22 (dk_ch=0) at L=20 mm: Ich(20)/Ich(5)={Ich_2c[-1]/Ich_2c[25]:.2f} (L^2=16), "
          f"dI(5,10,15,20)={[round(dI_2c[k]/max(abs(d) for d in dI_2c), 3) for k in (25, 50, 75, 100)]}, "
          f"CD(5 mm)={100*CD_2c[25]:+.3f}%, CD(10 mm)={100*CD_2c[50]:+.3f}%, CD(15 mm)={100*CD_2c[75]:+.3f}%, CD(20 mm)={100*CD_2c[-1]:+.3f}%")
    # Exact non-minimal unequal-angle 2-color exception: k_{2,+} + k_{1,-} - 3 k_{1,+} = 0 (a2 ~ 2 a1)
    unequal_2c = []
    for g_u, p_u in [('carvone', 0.5), ('argon', 1.0)]:
        def _fq(e):
            k_1 = disp.gas_wavevector(w1, p_u, e, g_u)
            k_2 = disp.gas_wavevector(2 * w1, p_u, e, g_u)
            k_q = disp.gas_wavevector(22 * w1, p_u, e, g_u)
            sa1 = np.sqrt((k_2**2 - 4 * k_1**2) / (12 * k_1**2))
            return 22 * k_1 * np.sqrt(1 - sa1**2) - k_q
        eu = brentq(_fq, 0.0, 0.02, xtol=1e-12)
        k_1 = disp.gas_wavevector(w1, p_u, eu, g_u)
        k_2 = disp.gas_wavevector(2 * w1, p_u, eu, g_u)
        k_q = disp.gas_wavevector(22 * w1, p_u, eu, g_u)
        sa1 = np.sqrt((k_2**2 - 4 * k_1**2) / (12 * k_1**2))
        sa2 = (4 * k_1 / k_2) * sa1
        a1u, a2u = np.arcsin(sa1), np.arcsin(sa2)
        unequal_2c.append(dict(
            gas=g_u, p_bar=p_u, eta=eu,
            alpha1_deg=float(np.rad2deg(a1u)), alpha2_deg=float(np.rad2deg(a2u)),
            dk_B=float(22 * k_1 * np.cos(a1u) - k_q),
            dk_A=float(20 * k_1 * np.cos(a1u) + k_2 * np.cos(a2u) - k_q),
        ))

    return dict(
        capillary_high_q=cap_results,
        three_color_table=tc_table,
        unequal_angle_2color_exception=unequal_2c,
        two_color_dkch0=dict(
            eta_pm=eta_pm, dk_ch=an_2c['dk_ch'], dk_slip=an_2c['dk_slip'], Lc_slip_mm=an_2c['Lc_slip'] * 1e3,
            Lz_mm=(Lz * 1e3).tolist(), Ich=Ich_2c, Iach=Iach_2c, dI=dI_2c, CD_pct=[100 * c for c in CD_2c],
        ),
        three_color_w3w4w_3d=dict(
            q=q_3c, eta_3c=eta_3c, alpha_3w_mrad=alpha_3w * 1e3,
            dkA_collinear=dkA_un, dkB_collinear=dkB_un,
            dkA_matched=dkA_pm, dkB_matched=dkB_pm,
            dk_0_parasitic=dk_0_parasitic, Lc_0_parasitic_mm=np.pi / max(abs(dk_0_parasitic), 1e-30) * 1e3,
            Lz_mm=(Lz3 * 1e3).tolist(),
            dI_collinear=dI3_un.tolist(), CD_collinear_pct=(100 * CD3_un).tolist(),
            dI_matched=dI3_pm.tolist(), CD_matched_pct=(100 * CD3_pm).tolist(),
            Iach_matched=Ia3_pm.tolist(), Ich_matched=Ic3_pm.tolist(),
        ),
    )


def run_convergence_tables(ctabs):
    """Full convergence suite: orientation grid, dipole table, dx, dy, dz, dk_x (Lx), and PV=True check."""
    print("\n=== Convergence Suite ===")
    mol = cs.default_chiral_molecule()
    w_au = cs.NM_TO_OMEGA_AU / 1770.0
    lam0 = 1770e-9
    k_r = np.array([1.2, -0.35, 0.4])
    k_i = np.array([0.45, 0.15, -0.25])

    # 1) Orientation quadrature convergence
    conv_ori = []
    qh, wq = cs.sphere_quad(10, 20)
    for nth in [6, 8, 10, 14]:
        Rm, wt = cs.euler_grid(nth, 2 * nth, 2 * nth)
        MR, MS = cs.orientation_avg_pair(k_r, k_i, mol, Rm, wt, qh, wq, include_pv=False)
        conv_ori.append(dict(
            grid=f"{nth}x{2*nth}x{2*nth}", n_ori=len(wt),
            ach_norm=float(np.linalg.norm(0.5 * (MR + MS))),
            ch_norm=float(np.linalg.norm(0.5 * (MR - MS))),
        ))
    ref_a, ref_c = conv_ori[-1]['ach_norm'], conv_ori[-1]['ch_norm']
    for row in conv_ori:
        row['rel_err_ach'] = abs(row['ach_norm'] - ref_a) / ref_a
        row['rel_err_ch'] = abs(row['ch_norm'] - ref_c) / ref_c
    print("  Orientation grid conv:", [(r['grid'], f"{r['rel_err_ach']:.2e}", f"{r['rel_err_ch']:.2e}") for r in conv_ori])

    # 2) ChiralDipoleTable interpolation convergence + PV=True model sensitivity
    Rm_ref, wt_ref = cs.euler_grid(10, 20, 20)
    MR_pv, MS_pv = cs.orientation_avg_pair(k_r, k_i, mol, Rm_ref, wt_ref, qh, wq, include_pv=True, pv_qmax=5.0, pv_nq=20)
    MR_on, MS_on = cs.orientation_avg_pair(k_r, k_i, mol, Rm_ref, wt_ref, qh, wq, include_pv=False)
    conv_dtab = []
    for nkr, nki, nct in [(11, 9, 7), (15, 13, 11), (19, 17, 13)]:
        dt = cs.ChiralDipoleTable(mol, n_th=8, n_ph=16, n_ch=16,
                                  kr_grid=np.linspace(0.15, 2.25, nkr),
                                  ki_grid=np.linspace(0.05, 1.35, nki),
                                  ct_grid=np.linspace(-0.95, 0.95, nct))
        Ma, Mc = dt.eval_pair(k_r, k_i, +1)
        ea = float(np.linalg.norm(Ma - 0.5 * (MR_on + MS_on)) / np.linalg.norm(0.5 * (MR_on + MS_on)))
        ec = float(np.linalg.norm(Mc - 0.5 * (MR_on - MS_on)) / np.linalg.norm(0.5 * (MR_on - MS_on)))
        conv_dtab.append(dict(grid=f"{nkr}x{nki}x{nct}", err_ach=ea, err_ch=ec))
    print("  Dipole table interp conv:", [(r['grid'], f"{r['err_ach']:.2e}", f"{r['err_ch']:.2e}") for r in conv_dtab])

    # 3) 3D spatial/spectral grid convergence (H22, w0=60 um, alpha=1 deg, 0.5 bar carvone, eta=0.5%, L=1.2 mm)
    ctab = ctabs[(22, 'short')]
    F1_pk, r2_pk = 0.022, 0.08
    alpha = np.deg2rad(1.0)
    w0 = 60e-6
    p_bar, eta = 0.5, 0.005
    L = 0.0012

    def run_cfg(Nx, Ny, Nz, Lx_um=600.0, Ly_um=420.0):
        x = np.linspace(-Lx_um * 0.5e-6, Lx_um * 0.5e-6, Nx, endpoint=False)
        y = np.linspace(-Ly_um * 0.5e-6, Ly_um * 0.5e-6, Ny, endpoint=False)
        z = np.linspace(-L / 2, L / 2, Nz)
        res = m3.propagate_3d_maxwell(22, ctab, x, y, z, F1_pk, r2_pk, alpha, lam0, w0,
                                      p_bar=p_bar, eta=eta, gas='carvone')
        o = m3.extract_mode_observables(res, 0, alpha)
        return dict(Nx=Nx, Ny=Ny, Nz=Nz, Lx_um=Lx_um, Ly_um=Ly_um,
                    dx_um=Lx_um / Nx, dy_um=Ly_um / Ny, dz_um=L * 1e6 / max(Nz - 1, 1),
                    dkx=2 * np.pi / (Lx_um * 1e-6),
                    Iach=o['Iach'], Ich=o['Ich'], dI=o['dI'], CD_pct=100 * o['CD'])

    conv_dx = [run_cfg(Nx, 24, 97) for Nx in [64, 128, 256, 512, 1024]]
    conv_dy = [run_cfg(512, Ny, 97) for Ny in [8, 16, 24, 48]]
    conv_dz = [run_cfg(512, 24, Nz) for Nz in [17, 33, 49, 97, 193]]
    # dk_x convergence: vary box width Lx keeping dx constant (~1.172 um)
    conv_dkx = [run_cfg(int(round(Lx / 1.171875)), 24, 97, Lx_um=Lx) for Lx in [300.0, 450.0, 600.0, 900.0]]
    # One finer run beyond all relied-on values simultaneously!
    finer = run_cfg(1024, 48, 193, Lx_um=900.0, Ly_um=600.0)
    print("  dx conv (CD%):", [(r['Nx'], round(r['CD_pct'], 4), f"{r['Ich']:.4e}") for r in conv_dx])
    print("  dy conv (CD%):", [(r['Ny'], round(r['CD_pct'], 4), f"{r['Ich']:.4e}") for r in conv_dy])
    print("  dz conv (CD%):", [(r['Nz'], round(r['CD_pct'], 4), f"{r['Ich']:.4e}") for r in conv_dz])
    print("  dkx conv (CD%):", [(r['Lx_um'], round(r['CD_pct'], 4), f"{r['Ich']:.4e}") for r in conv_dkx])
    print("  Finer (1024x48x193, Lx=900, Ly=600):", round(finer['CD_pct'], 4), f"Ich={finer['Ich']:.4e}")

    # Direct un-interpolated voxel check (5 random voxels)
    rng = np.random.default_rng(42)
    dtab = ctab.dip_table
    v_errs_a, v_errs_c = [], []
    for _ in range(5):
        F_r = rng.uniform(0.0165, 0.0235)
        ep_r = rng.uniform(-0.4, 0.4)
        g_r = rng.uniform(-np.pi, np.pi)
        th_r = rng.uniform(-0.2, 0.2)
        E1 = np.exp(1j * g_r) * m3.rotate_y(F_r * np.array([1.0, 0.0, 1j * ep_r]) / np.sqrt(1 + ep_r**2), np.cos(th_r), np.sin(th_r))
        E2 = rng.uniform(0.02, 0.10) * F_r * np.exp(1j * rng.uniform(-np.pi, np.pi))
        da_d, dc_d, _ = cs.solve_sfa_orbits(E1, np.array([0.0, E2, 0.0]), w_au, mol['Ip'], 22, 'short', dtab)
        da_i, dc_i = ctab.eval_field(E1[None, :], np.array([E2]))
        v_errs_a.append(float(np.linalg.norm(da_i[0] - da_d) / np.linalg.norm(da_d)))
        v_errs_c.append(float(np.linalg.norm(dc_i[0] - dc_d) / np.linalg.norm(dc_d)))
    print(f"  5-voxel direct SFA vs interp: max err ach={max(v_errs_a):.3e}, ch={max(v_errs_c):.3e}")

    return dict(
        conv_orientation=conv_ori,
        conv_dipole_table=conv_dtab,
        pv_vs_onshell_check=dict(
            onshell_ach=float(np.linalg.norm(0.5 * (MR_on + MS_on))),
            onshell_ch=float(np.linalg.norm(0.5 * (MR_on - MS_on))),
            pv_ach=float(np.linalg.norm(0.5 * (MR_pv + MS_pv))),
            pv_ch=float(np.linalg.norm(0.5 * (MR_pv - MS_pv))),
            pv_ratio_ch_over_ach=float(np.linalg.norm(0.5 * (MR_pv - MS_pv)) / np.linalg.norm(0.5 * (MR_pv + MS_pv))),
            onshell_ratio_ch_over_ach=float(np.linalg.norm(0.5 * (MR_on - MS_on)) / np.linalg.norm(0.5 * (MR_on + MS_on))),
        ),
        conv_dx=conv_dx, conv_dy=conv_dy, conv_dz=conv_dz, conv_dkx=conv_dkx,
        finer_run=finer,
        voxel_interp_max_err_ach=max(v_errs_a),
        voxel_interp_max_err_ch=max(v_errs_c),
    )


def main():
    t0 = time.time()
    mol = cs.default_chiral_molecule()
    dtab = cs.ChiralDipoleTable(mol, n_th=8, n_ph=16, n_ch=16)
    w_au = cs.NM_TO_OMEGA_AU / 1770.0
    print(f"Built ChiralDipoleTable in {time.time() - t0:.1f}s")

    # Build canonical SFA tables for representative harmonics (short + long/both for H22)
    ctabs = {}
    for q, tr in [(16, 'short'), (18, 'short'), (20, 'short'), (21, 'short'),
                  (22, 'short'), (22, 'long'), (22, 'both'), (23, 'short'), (26, 'short')]:
        # Choose F1_grid safely inside plateau/cutoff for each q
        Ip_w = mol['Ip'] / w_au
        # q_cut = Ip_w + 3.17 * F^2 / (4 w^3) -> F_cut = 2 * w^(3/2) * sqrt(max(q-Ip_w,1)/3.17)
        F_min = max(0.011, 1.05 * 2.0 * (w_au ** 1.5) * np.sqrt(max(q - Ip_w, 1.0) / 3.17))
        F_min = min(F_min, 0.020)
        F_grid = np.linspace(F_min, 0.0245, 7)
        t1 = time.time()
        ctabs[(q, tr)] = m3.CanonicalSFATable(q, w_au, dtab, F1_grid=F_grid,
                                              eps_grid=np.array([0.0, 0.05, 0.12, 0.22, 0.36, 0.55]),
                                              r2_grid=np.array([0.0, 0.04, 0.08, 0.12]),
                                              n_phi=8, trajectory=tr)
        print(f"  Built CanonicalSFATable H{q} ({tr}), F=[{F_min:.4f},0.0245] in {time.time() - t1:.1f}s")

    results = {}
    results['benchmark_2610'] = run_benchmark_2610()
    results['benchmark_thin_plane_dipole'] = run_benchmark_thin_plane_and_dipole_phase(dtab, ctabs)
    results['benchmark_analytic_vs_3d'] = run_benchmark_analytic_vs_3d(ctabs)
    results['parameter_scans'] = run_parameter_scans(ctabs)
    results['two_vs_three_vs_capillary'] = run_2vs3_and_capillary(ctabs)
    results['convergence'] = run_convergence_tables(ctabs)
    results['runtime_s'] = time.time() - t0
    out_path = save_json('results_data.json', results)
    print(f"\nSaved all results to {out_path} in {results['runtime_s']:.1f}s")


if __name__ == '__main__':
    main()
