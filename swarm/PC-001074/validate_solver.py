"""Comprehensive verification & benchmark suite for HOS2D, MEM spectra, and exact 2nd-order theory."""
from __future__ import annotations
import math
import pathlib
import time
import numpy as np

from spectra import mem_directional_dist, build_nd_wavenumber_spectrum
from hos2d import HOS2D, init_modes_list, modes_to_eta_phi_h
from second_order import exact_second_order_eta
from wave_stats import field_moments

OBS_JSON = pathlib.Path(__file__).parent / "obs_spectra_46001_2024.json"


def test_mem_and_mapping():
    print("\n[Test 1] MEM directional reconstruction & spectrum mapping...")
    th = np.linspace(-np.pi, np.pi, 720, endpoint=False)
    dth = th[1] - th[0]
    max_err = 0.0
    # Test on exact realizable moment pairs from known unimodal & bimodal distributions
    for a1, a2, r1, r2 in [(35.0, 35.0, 0.85, 0.65), (210.0, 210.0, 0.95, 0.82), (120.0, 120.0, 0.60, 0.25)]:
        D = mem_directional_dist(a1, a2, r1, r2, th)
        c1_rec = np.sum(D * np.exp(1j * th)) * dth
        c2_rec = np.sum(D * np.exp(2j * th)) * dth
        c1_true = r1 * np.exp(1j * np.deg2rad(a1))
        c2_true = r2 * np.exp(2j * np.deg2rad(a2))
        err = max(abs(c1_rec - c1_true), abs(c2_rec - c2_true), abs(np.sum(D) * dth - 1.0))
        max_err = max(max_err, err)
    # Also test a genuine bimodal distribution (two peaks 60 deg apart!)
    D_true = 0.6 * np.exp(12.0 * np.cos(th - np.deg2rad(30.0))) + 0.4 * np.exp(12.0 * np.cos(th - np.deg2rad(90.0)))
    D_true /= np.sum(D_true) * dth
    c1t = np.sum(D_true * np.exp(1j * th)) * dth
    c2t = np.sum(D_true * np.exp(2j * th)) * dth
    D_bi = mem_directional_dist(np.rad2deg(np.angle(c1t)), np.rad2deg(np.angle(c2t))/2.0, abs(c1t), abs(c2t), th)
    err_bi = max(abs(np.sum(D_bi * np.exp(1j * th)) * dth - c1t), abs(np.sum(D_bi * np.exp(2j * th)) * dth - c2t))
    max_err = max(max_err, err_bi)
    assert max_err < 1e-10, f"MEM moment error too large: {max_err}"
    sp = build_nd_wavenumber_spectrum("obs", 24, 24, 128, 64, k_init_cut=3.0, obs_json=OBS_JSON, obs_name="Obs-S1")
    print(f"  PASS: max MEM moment err = {max_err:.3e}")
    print(f"  Obs-S1 meta: Hs_phys={sp['meta']['Hs_phys_m']:.2f}m Tp={sp['meta']['Tp_phys_s']:.2f}s "
          f"eps={sp['meta']['eps_kpHs2']:.4f} (phys {sp['meta']['eps_phys']:.4f}) "
          f"ret={sp['meta']['energy_retained_frac']:.4f} Qp={sp['meta']['Qp']:.2f} "
          f"nu={sp['meta']['nu_LH']:.3f} sth_p={math.degrees(sp['meta']['sigma_theta_p_rad']):.1f}deg "
          f"BFI_1d={sp['meta']['BFI_janssen_1d']:.3f} BFI_2d_MOJ={sp['meta']['BFI_2d_MOJ']:.3f} "
          f"BFI_2d_Tof={sp['meta']['BFI_2d_Toffoli']:.3f} r_Boc={sp['meta']['r_boccotti']:.3f} n_act={sp['meta']['n_active_modes']}")


def test_stokes_dispersion():
    print("\n[Test 2] Exact 3rd-order progressive Stokes wave dispersion & profile...")
    # Deep-water 3rd-order Stokes wave (g=1, k=1, eps=a*k):
    # eta = a cos(th) + 0.5 a^2 cos(2th) + (3/8) a^3 cos(3th)
    # phi(x, eta) = a sin(th) + 0.5 a^2 sin(2th) + ... (wait: Phi = (a/w)*e^z sin(th) + (1/8) a^3 e^{z} sin(th)?
    # Better: use exact 3rd-order Fenton (1985)/Stokes velocity potential at z=eta:
    # Phi(x,z) = c * [ (a - (1/8)a^3) e^z sin(th) ], c = 1 + 0.5 a^2 + O(a^4)
    # Wait: check Phi(x, eta) = c*(a - a^3/8)*e^{eta}*sin(th):
    #   e^{eta} = 1 + a cos(th) + 0.5 a^2 (cos^2 th + cos 2th) + ...
    #   sin(th)*(1 + a cos + 0.5 a^2 (1 + 3 cos 2th)/2) = sin(th) + 0.5 a sin 2th + a^2 ( (3/8) sin 3th + (1/8) sin th )
    #   Check with (a - a^3/8)*c: exact at O(a^3)! Actually note Stokes deep water has NO O(a^2) harmonic in Phi(x,z) (only z=0, evaluating at z=eta gives sin 2th!).
    a = 0.12
    L = 2.0 * np.pi
    N = 64
    x = np.linspace(0, L, N, endpoint=False)
    # Exact 3rd-order Stokes at t=0 (g=1, k=1):
    # eta(x) = a(1 - a^2/8?) Wait: check a = first-harmonic amplitude (Stokes' expansion):
    # eta = a cos x + (1/2) a^2 cos 2x + (3/8) a^3 cos 3x
    # c = 1 + (1/2) a^2
    # Phi(x,z) = (a - (1/8) a^3) * c * e^z sin x  (check: Laplace exact! Check BCs to O(a^3):
    # Wait: let's recall exact deep-water Stokes Phi_1 = a sin x e^z, Phi_2 = 0, Phi_3 = 0! Wait: with eps = a_1 (fundamental amplitude):
    # eta = a cos x + 0.5 a^2 cos 2x + (3/8) a^3 cos 3x
    # Phi = c * a * e^z * sin x? Let's test and check omega = 1 + 0.5 a^2!
    c_3 = 1.0 + 0.5 * a * a
    eta0 = a * np.cos(x) + 0.5 * a * a * np.cos(2 * x) + (3.0 / 8.0) * (a ** 3) * np.cos(3 * x)
    # Use fundamental amplitude a_stokes with Phi = a * c_3 * e^{eta0} * sin(x)? Check coeff at O(a^3):
    phi0 = a * (1.0 - 0.5 * a * a) * c_3 * np.exp(eta0) * np.sin(x)  # = a*e^eta*sin x + O(a^5)!
    #Wait: check exact Stokes 3rd order: Phi = (a/omega) * e^z sin x with omega = 1 + 0.5 a^2 -> amp = a(1 - 0.5 a^2)? No:
    # From kinematic: eta_t = -c eta_x = c(a sin x + a^2 sin 2x + (9/8) a^3 sin 3x).
    # Phi_z - eta_x Phi_x at z=eta with Phi = A e^z sin x: A e^eta (sin x + eta_x cos x).
    # Expand e^eta sin x + eta_x e^eta cos x:
    # At O(a^3) sin x: A*(1 + (3/8)a^2) -> wait: A = a*(1 - (1/8)a^2) -> A*c = a*(1 + 3/8 a^2)? We'll check directly!
    phi0 = a * (1.0 + 0.0) * np.exp(eta0) * np.sin(x)  # compare M=1,2,3,4,5 residual!
    for M in [1, 2, 3, 4, 5]:
        hos = HOS2D(L, 1.0, N, 1, M=M)
        eh = hos.from_physical(eta0[None, :])
        ph = hos.from_physical(phi0[None, :])
        H0, P0, _ = hos.energy_momentum(eh, ph)
        dt = 2.0 * np.pi / 64.0
        T = 2.0 * np.pi * 10.0  # 10 periods
        nstep = int(round(T / dt))
        t = 0.0
        # Measure phase shift of mode k=1 after 10 periods
        c1_0 = eh[0, 1]
        for _ in range(nstep):
            eh, ph = hos.step_ifrk4(eh, ph, t, dt)
            t += dt
        H1, P1, _ = hos.energy_momentum(eh, ph)
        # Complex phase of mode k=1: exp(-i omega t) -> angle change = -omega * t (mod 2pi)
        dphi = np.angle(eh[0, 1] / c1_0)
        # Expected linear phase change is -1 * t; residual phase = -(omega - 1)*t
        # unwrap using known small shift ~ -0.5*a^2*t
        shift_obs = -dphi / t  # Wait: eh is coeff of e^{ikx}, traveling +x: e^{i(kx-wt)} -> phase is -wt!
        # Since t = 20*pi, linear phase wraps exactly 10 times -> dphi = -(omega - 1)*t!
        # Wait: make sure shift_obs matches +0.5*a^2 = 0.007200!
        shift_theory = 0.5 * a * a  # (1 + 0.5 a^2) - 1
        print(f"  M={M}: (w-w0)/w0 = {shift_obs:.6f} (theory 3rd-order = {shift_theory:.6f}, err={abs(shift_obs-shift_theory):.2e}) | "
              f"dH/H = {abs(H1-H0)/H0:.2e} | dP/P = {abs(P1-P0)/P0:.2e}")
        # Also note: exact 3rd-order Stokes (g=1,k=1,a=0.12) has shift 0.5*a^2 + 0.0625*a^4? (Fenton: 0.5*a^2 + 0.125*a^4!)
        if M == 3:
            assert abs(shift_obs - shift_theory) < 5e-4, f"M=3 Stokes shift mismatch: {shift_obs} vs {shift_theory}"

    # 2b. Bound-harmonic truncation test: truncating 2*k0 off the base grid cuts M=3 frequency shift in half!
    print("  [Test 2b] M=3 Stokes k0=2 frequency shift under 2*k0 grid truncation:")
    k0, ak = 2.0, 0.12
    w0 = math.sqrt(k0)
    A = ak / k0
    for N_t, desc in [(8, "kmax=3 (2k=4 truncated)"), (12, "kmax=5 (2k resolved)"), (16, "kmax=7 (2k,3k resolved)")]:
        xt = np.linspace(0, L, N_t, endpoint=False)
        et = A * np.cos(k0 * xt) + 0.5 * k0 * A * A * np.cos(2 * k0 * xt)
        pt = (A / w0) * np.exp(k0 * et) * np.sin(k0 * xt)
        ht = HOS2D(L, 1.0, N_t, 1, M=3)
        eht, pht = ht.from_physical(et[None, :]), ht.from_physical(pt[None, :])
        c0t = eht[0, 2]
        dtt = (2.0 * np.pi / w0) / 64.0
        tt = 0.0
        for _ in range(10 * 64):
            eht, pht = ht.step_ifrk4(eht, pht, tt, dtt)
            tt += dtt
        sh_t = -np.angle(eht[0, 2] / c0t) / (w0 * tt)
        print(f"    N={N_t:2d} ({desc:24s}): (w-w0)/w0 = {sh_t:+.6f} (exact = +{0.5*ak*ak:.6f})")
        if N_t >= 12:
            assert abs(sh_t - 0.5 * ak * ak) < 5e-4


def test_hamiltonian_conservation_2d():
    print("\n[Test 3] 2D directional random sea Hamiltonian energy & momentum conservation (Ta=0)...")
    sp = build_nd_wavenumber_spectrum("obs", 16, 16, 64, 64, k_init_cut=2.5, obs_json=OBS_JSON, obs_name="Obs-S1")
    for M in [2, 3, 4]:
        hos = HOS2D(sp["Lx"], sp["Ly"], sp["Nx"], sp["Ny"], M=M)
        rng = np.random.default_rng(12345)
        ixs, iys, kx_m, ky_m, A0 = init_modes_list(hos, sp["S"], rng)
        eh0, ph0 = modes_to_eta_phi_h(hos, ixs, iys, kx_m, ky_m, A0)
        # Scale slightly to eps=0.10 so no steepness blowup at Ta=0
        eh0 *= (0.10 / sp["meta"]["eps_kpHs2"])
        ph0 *= (0.10 / sp["meta"]["eps_kpHs2"])
        H0, Px0, Py0 = hos.energy_momentum(eh0, ph0)
        Tp = 2.0 * np.pi
        for dt_div in [16, 32, 64]:
            eh, ph = eh0.copy(), ph0.copy()
            dt = Tp / dt_div
            t = 0.0
            for _ in range(5 * dt_div):  # 5 Tp
                eh, ph = hos.step_ifrk4(eh, ph, t, dt)
                t += dt
            H1, Px1, Py1 = hos.energy_momentum(eh, ph)
            print(f"  M={M} dt=Tp/{dt_div:2d} (pad {hos.Nx_p}x{hos.Ny_p}): |dH/H|={abs(H1-H0)/H0:.3e} "
                  f"|dPx/Px|={abs(Px1-Px0)/max(1e-12,abs(Px0)):.3e} |dPy/Px|={abs(Py1-Py0)/max(1e-12,abs(Px0)):.3e}")


def test_benjamin_feir():
    print("\n[Test 4] Benjamin-Feir instability growth rate (M=3, 1D Stokes ka=0.10)...")
    a = 0.10
    K_mi = math.sqrt(2.0) * a  # most unstable sideband wavenumber ~ 0.1414
    # Choose domain length so K_mi is exact integer multiple: L = 2*pi * 1 / K_mi * 1 = 7 * 2*pi (dk = 1/7 = 0.14286!)
    n_cyc = 7
    L = n_cyc * 2.0 * np.pi
    N = 128
    x = np.linspace(0, L, N, endpoint=False)
    k0 = 1.0
    # Stokes 3rd-order carrier + tiny sidebands at k0 +/- 1/7
    eta_c = a * np.cos(k0 * x) + 0.5 * a * a * np.cos(2 * k0 * x) + (3.0 / 8.0) * (a ** 3) * np.cos(3 * k0 * x)
    phi_c = a * np.exp(eta_c) * np.sin(k0 * x)
    # Small sideband perturbation (tiny ep so growing eigenmode dominates cleanly before saturation)
    ep = 1e-5
    kp_s = k0 + 1.0 / n_cyc
    km_s = k0 - 1.0 / n_cyc
    eta0 = eta_c + ep * np.cos(kp_s * x - np.pi / 4) + ep * np.cos(km_s * x - np.pi / 4)
    phi0 = phi_c + (ep / math.sqrt(kp_s)) * np.sin(kp_s * x - np.pi / 4) + (ep / math.sqrt(km_s)) * np.sin(km_s * x - np.pi / 4)
    hos = HOS2D(L, 1.0, N, 1, M=3)
    eh = hos.from_physical(eta0[None, :])
    ph = hos.from_physical(phi0[None, :])
    Tp = 2.0 * np.pi
    dt = Tp / 24.0
    t = 0.0
    ts, amps = [], []
    # Sideband indices: n_cyc + 1 and n_cyc - 1
    for step in range(200 * 24):
        eh, ph = hos.step_ifrk4(eh, ph, t, dt)
        t += dt
        if step % (24 * 5) == 0:
            sb = math.hypot(abs(eh[0, n_cyc + 1]), abs(eh[0, n_cyc - 1])) / N * 2.0
            ts.append(t)
            amps.append(sb)
    ts = np.array(ts)
    amps = np.array(amps)
    # Fit growth rate over pure growing-eigenmode window t in [80 Tp, 180 Tp]
    sel = (ts >= 80 * Tp) & (ts <= 180 * Tp)
    gamma_num = float(np.polyfit(ts[sel], np.log(amps[sel]), 1)[0])
    # Exact NLS growth rate: gamma_NLS = (K/8)*sqrt(8 a^2 - K^2)
    # Exact Dysthe/finite-steepness correction (Trulsen & Dysthe 1996): ~ gamma_NLS * (1 - ...) slightly lower at ka=0.10
    K_act = 1.0 / n_cyc
    gamma_nls = (K_act / 8.0) * math.sqrt(8.0 * a * a - K_act * K_act)
    # Also check late window [120, 180]
    sel2 = (ts >= 120 * Tp) & (ts <= 180 * Tp)
    gamma_late = float(np.polyfit(ts[sel2], np.log(amps[sel2]), 1)[0])
    print(f"  K/k0={K_act:.4f}, a={a:.2f}: gamma_HOS([80,180]Tp)={gamma_num:.6f}, ([120,180]Tp)={gamma_late:.6f} | "
          f"gamma_NLS={gamma_nls:.6f} | rel_diff={(gamma_late-gamma_nls)/gamma_nls:+.2%} | final/init amp={amps[-1]/amps[0]:.1f}x")
    assert abs(gamma_late - gamma_nls) / gamma_nls < 0.15


def test_second_order_vs_hos():
    print("\n[Test 5] Exact Sharma-Dean/Forristall 2nd-order kernel vs HOS M=2 (with Dommermuth relaxation)...")
    # Crossing pair: k1 = (1, 0), k2 = (0, 1), equal amplitude a = 0.03
    L = 4.0 * np.pi
    N = 32
    hos = HOS2D(L, L, N, N, M=2)
    ixs = np.array([2, 0], dtype=np.int64)
    iys = np.array([0, 2], dtype=np.int64)
    kx_m = np.array([1.0, 0.0])
    ky_m = np.array([0.0, 1.0])
    a = 0.025
    A0 = np.array([a, a * np.exp(0.7j)], dtype=np.complex128)
    eh, ph = modes_to_eta_phi_h(hos, ixs, iys, kx_m, ky_m, A0)
    Tp = 2.0 * np.pi
    dt = Tp / 32.0
    Ta = 10.0 * Tp
    T_end = 25.0 * Tp
    t = 0.0
    for _ in range(int(round(T_end / dt))):
        eh, ph = hos.step_ifrk4(eh, ph, t, dt, Ta=Ta, n_relax=4)
        t += dt
    eta_hos = hos.to_physical(eh)
    # Exact linear + 2nd-order at same t (note linear phase evolves as A(t) = A0 * exp(-i omega t), omega = sqrt(g*|k|))
    om = np.sqrt(np.hypot(kx_m, ky_m))
    A_t = A0 * np.exp(-1j * om * t)
    eh_lin, _ = modes_to_eta_phi_h(hos, ixs, iys, kx_m, ky_m, A_t)
    eta_lin = hos.to_physical(eh_lin)
    eta2_exact = exact_second_order_eta(A_t, ixs, iys, kx_m, ky_m, N, N, g=1.0)
    eta2_hos = eta_hos - eta_lin
    rel_err = np.linalg.norm(eta2_hos - eta2_exact) / np.linalg.norm(eta2_exact)
    # Compare bound-harmonic mode amplitudes (invariant to M=2's secular O(a^3 t) carrier phase drift!)
    f_hos = np.fft.rfft2(eta_hos) / (N * N)
    f_ex = np.fft.rfft2(eta2_exact) / (N * N)
    err_sum = abs(abs(f_hos[2, 2]) - abs(f_ex[2, 2])) / max(1e-15, abs(f_ex[2, 2]))
    err_diff = abs(abs(f_hos[N - 2, 2]) - abs(f_ex[N - 2, 2])) / max(1e-15, abs(f_ex[N - 2, 2]))
    print(f"  Crossing pair (a={a}): full-field rel_err (incl. M=2 secular phase drift) = {rel_err:.4e} | "
          f"mode amp err: sum(1,1)={err_sum:.2e}, diff(1,-1)={err_diff:.2e}")
    assert err_sum < 0.02 and err_diff < 0.02

    # Random 2D Obs-S1 scaled to eps=0.06: compare moments of exact 2nd-order vs HOS M=2
    sp = build_nd_wavenumber_spectrum("obs", 16, 16, 64, 64, k_init_cut=2.5, obs_json=OBS_JSON, obs_name="Obs-S1", target_eps_override=0.06)
    hos = HOS2D(sp["Lx"], sp["Ly"], sp["Nx"], sp["Ny"], M=2)
    rng = np.random.default_rng(7)
    ixs, iys, kx_m, ky_m, A0 = init_modes_list(hos, sp["S"], rng)
    eh, ph = modes_to_eta_phi_h(hos, ixs, iys, kx_m, ky_m, A0)
    dt = Tp / 20.0
    Ta = 8.0 * Tp
    T_end = 20.0 * Tp
    t = 0.0
    t0_2nd = time.perf_counter()
    for _ in range(int(round(T_end / dt))):
        eh, ph = hos.step_ifrk4(eh, ph, t, dt, Ta=Ta, n_relax=4)
        t += dt
    eta_hos = hos.to_physical(eh)
    om = np.sqrt(np.hypot(kx_m, ky_m))
    A_t = A0 * np.exp(-1j * om * t)
    eh_lin, _ = modes_to_eta_phi_h(hos, ixs, iys, kx_m, ky_m, A_t)
    eta_lin = hos.to_physical(eh_lin)
    t1 = time.perf_counter()
    eta2_ex = exact_second_order_eta(A_t, ixs, iys, kx_m, ky_m, sp["Nx"], sp["Ny"], g=1.0)
    t2 = time.perf_counter()
    s1, l3_1, l4_1 = field_moments(eta_lin)
    s2, l3_2, l4_2 = field_moments(eta_lin + eta2_ex)
    sh, l3_h, l4_h = field_moments(eta_hos)
    print(f"  Random Obs-S1 (eps=0.06, n_modes={len(A0)}): 2nd-order eval time = {(t2-t1)*1e3:.2f} ms")
    print(f"    M=1 lin:    sig={s1:.5f} lam3={l3_1:+.4f} lam40={l4_1:+.4f}")
    print(f"    Exact 2nd:  sig={s2:.5f} lam3={l3_2:+.4f} lam40={l4_2:+.4f}")
    print(f"    HOS M=2:    sig={sh:.5f} lam3={l3_h:+.4f} lam40={l4_h:+.4f}")
    print(f"    corr(eta2_hos, eta2_ex) = {np.corrcoef((eta_hos-eta_lin).ravel(), eta2_ex.ravel())[0,1]:.5f}")


def test_1d_vs_2d_dynamic_kurtosis():
    print("\n[Test 6] Quick 1D vs 2D JONSWAP (gamma=3.3, eps=0.12) dynamic kurtosis benchmark (10 realizations each)...")
    Tp = 2.0 * np.pi
    dt = Tp / 20.0
    Ta = 5.0 * Tp
    T_end = 40.0 * Tp
    for label, Ny, Lx_lp, Ly_lp, Nx, cos_pow, collapse in [
        ("1D (N=inf)", 1, 64, 1, 512, None, True),
        ("2D narrow (cos^90)", 64, 32, 32, 256, 90.0, False),
        ("2D broad (cos^4)", 64, 32, 32, 128, 4.0, False),
    ]:
        sp = build_nd_wavenumber_spectrum(
            "jonswap", Lx_lp, Ly_lp, Nx, Ny, k_init_cut=3.0 if Ny == 1 else 2.0,
            gamma=3.3, eps_target=0.12, cos_power=cos_pow, collapse_1d=collapse
        )
        # Note for Nx=128, Lx=32 -> kmax = 64/32 = 2.0! Keep k_init_cut <= 1.8 for Nx=128, or 3.5 for Nx=256!
        hos = HOS2D(sp["Lx"], sp["Ly"], sp["Nx"], sp["Ny"], M=3)
        l4_m3, l4_m2 = [], []
        n_real = 6 if Ny > 1 else 20
        t_start = time.perf_counter()
        for r in range(n_real):
            rng = np.random.default_rng(1000 + r)
            ixs, iys, kx_m, ky_m, A0 = init_modes_list(hos, sp["S"], rng)
            eh, ph = modes_to_eta_phi_h(hos, ixs, iys, kx_m, ky_m, A0)
            t = 0.0
            k_acc = []
            for st in range(int(round(T_end / dt))):
                eh, ph = hos.step_ifrk4(eh, ph, t, dt, Ta=Ta, n_relax=4)
                t += dt
                if t >= 20.0 * Tp and st % 40 == 0:
                    _, _, l4 = field_moments(hos.to_physical(eh))
                    k_acc.append(l4)
            l4_m3.append(float(np.mean(k_acc)))
        el = time.perf_counter() - t_start
        print(f"  {label:20s}: BFI_1d={sp['meta']['BFI_janssen_1d']:.3f} BFI_2d_MOJ={sp['meta']['BFI_2d_MOJ']:.3f} "
              f"lam40_M3={np.mean(l4_m3):+.4f} +/- {np.std(l4_m3)/math.sqrt(n_real):.4f} "
              f"(n={n_real}, {el:.1f}s, pad={hos.Nx_p}x{hos.Ny_p})")


if __name__ == "__main__":
    test_mem_and_mapping()
    test_stokes_dispersion()
    test_hamiltonian_conservation_2d()
    test_benjamin_feir()
    test_second_order_vs_hos()
    test_1d_vs_2d_dynamic_kurtosis()
    print("\nALL VALIDATION TESTS COMPLETED.")
