"""Dealiased 3D pseudospectral DNS of damped rapidly rotating incompressible
Navier-Stokes turbulence with STRICTLY 3D wave forcing (k_z != 0).

Equations in [0, 2*pi]^3:
  du/dt + (u . grad) u + 2 Omega z_hat x u = -grad p - D(k) u + f_W,  div u = 0,
where:
  D(k) = alpha_S(k) + alpha_all + nu * k^2 + nu_h * k^(2*p_h)
  f_W is white-in-time (Stratonovich/Ito exact), non-helical, solenoidal Gaussian
  forcing restricted to k_f - 0.5 <= |k| <= k_f + 0.5 AND |k_z| >= kz_min (>= 1).
  So epsilon_S = epsilon_2D = 0 IDENTICALLY, and epsilon_W = epsilon!

Diagnostics (time-averaged over statistical steady state):
  - Energy budget: eps_inj, diss_S (slow), diss_W (waves), P_{W->S}, P_{W->2D}, P_{W->w}
  - Exact receiving transfer spectra T_{W->2D}(k_perp), T_{W->w}(k_perp),
    split into homochiral (s_p = s_q) and heterochiral (s_p = -s_q) wave pairs!
  - Slow-slow redistribution T_{S->S}(k_perp) (must sum to 0!)
  - Axisymmetric spectra E_2D(k_perp), E_w(k_perp), E_W(k_perp, |k_z|), Z_W(k_perp, |k_z|), H_W(k_perp, |k_z|)
  - Two-time autocorrelation decay rates eta(k_perp, |k_z|) of inertial-wave amplitudes!
"""
import argparse
import json
import time
import numpy as np
import scipy.fft as sfft


def build_grid(N):
    k1d = np.fft.fftfreq(N, d=1.0 / N)
    kr1d = np.fft.rfftfreq(N, d=1.0 / N)
    kx, ky, kz = np.meshgrid(k1d, k1d, kr1d, indexing="ij")
    k2 = kx * kx + ky * ky + kz * kz
    k = np.sqrt(k2)
    kperp2 = kx * kx + ky * ky
    kperp = np.sqrt(kperp2)
    # 2/3 spherical dealiasing
    kmax = N // 3
    dealias = (k <= kmax) & (k > 0)
    # Symmetry weight for rfftn real-space energy sums: 1 at kz=0 and kz=N/2, 2 otherwise
    sym = np.full(kz.shape, 2.0)
    sym[:, :, 0] = 1.0
    if N % 2 == 0:
        sym[:, :, -1] = 1.0
    return kx, ky, kz, k, k2, kperp, dealias, sym, kmax


def build_helical_basis(kx, ky, kz, k, kperp):
    """Return h_+ (complex array shape (3, N, N, N//2+1)); h_- = conj(h_+).
    Satisfies: k.h_+ = 0, i k x h_+ = +k h_+, P_k(z x h_+) = -i (kz/k) h_+.
    At kz=0: (h_+ + h_-)/sqrt(2) = z_hat, i(h_+ - h_-)/sqrt(2) = e_1 = (-ky,kx,0)/kperp."""
    shape = kx.shape
    hp = np.zeros((3,) + shape, dtype=np.complex128)
    k_safe = np.where(k > 0, k, 1.0)
    kp_safe = np.where(kperp > 0, kperp, 1.0)
    regular = kperp > 1e-12
    # e1 = (-ky, kx, 0) / kperp
    e1x = np.where(regular, -ky / kp_safe, np.where(kz > 0, 1.0, -1.0))
    e1y = np.where(regular, kx / kp_safe, 0.0)
    e1z = np.zeros(shape)
    # e2 = (-kx kz, -ky kz, kperp^2) / (k kperp)
    e2x = np.where(regular, -kx * kz / (k_safe * kp_safe), 0.0)
    e2y = np.where(regular, -ky * kz / (k_safe * kp_safe), 1.0)
    e2z = np.where(regular, kperp / k_safe, 0.0)
    inv_s2 = 1.0 / np.sqrt(2.0)
    hp[0] = (e2x - 1j * e1x) * inv_s2
    hp[1] = (e2y - 1j * e1y) * inv_s2
    hp[2] = (e2z - 1j * e1z) * inv_s2
    hp[:, 0, 0, 0] = 0.0
    return hp


def project_solenoidal(v, kx, ky, kz, k2):
    k2_safe = np.where(k2 > 0, k2, 1.0)
    kdv = (kx * v[0] + ky * v[1] + kz * v[2]) / k2_safe
    out = np.empty_like(v)
    out[0] = v[0] - kx * kdv
    out[1] = v[1] - ky * kdv
    out[2] = v[2] - kz * kdv
    out[:, 0, 0, 0] = 0.0
    return out


def nl_rotational(u_hat, kx, ky, kz, k2, dealias, N):
    """Compute -P_k [ (omega x u)_hat ] using 2/3-dealiased rfftn."""
    # omega_hat = i k x u_hat
    ox = 1j * (ky * u_hat[2] - kz * u_hat[1])
    oy = 1j * (kz * u_hat[0] - kx * u_hat[2])
    oz = 1j * (kx * u_hat[1] - ky * u_hat[0])
    s = (N, N, N)
    ux = sfft.irfftn(u_hat[0], s=s, workers=1)
    uy = sfft.irfftn(u_hat[1], s=s, workers=1)
    uz = sfft.irfftn(u_hat[2], s=s, workers=1)
    wx = sfft.irfftn(ox, s=s, workers=1)
    wy = sfft.irfftn(oy, s=s, workers=1)
    wz = sfft.irfftn(oz, s=s, workers=1)
    cx = -(wy * uz - wz * uy)
    cy = -(wz * ux - wx * uz)
    cz = -(wx * uy - wy * ux)
    nl = np.empty_like(u_hat)
    nl[0] = sfft.rfftn(cx, workers=1)
    nl[1] = sfft.rfftn(cy, workers=1)
    nl[2] = sfft.rfftn(cz, workers=1)
    nl *= dealias[None, :, :, :]
    return project_solenoidal(nl, kx, ky, kz, k2)


def nl_pair(a_hat, b_hat, kx, ky, kz, k2, dealias, N):
    """Compute -0.5 P_k [ (omega_a x b + omega_b x a)_hat ] for symmetric triad split."""
    s = (N, N, N)
    ax = sfft.irfftn(a_hat[0], s=s, workers=1)
    ay = sfft.irfftn(a_hat[1], s=s, workers=1)
    az = sfft.irfftn(a_hat[2], s=s, workers=1)
    bx = sfft.irfftn(b_hat[0], s=s, workers=1)
    by = sfft.irfftn(b_hat[1], s=s, workers=1)
    bz = sfft.irfftn(b_hat[2], s=s, workers=1)
    wax = sfft.irfftn(1j * (ky * a_hat[2] - kz * a_hat[1]), s=s, workers=1)
    way = sfft.irfftn(1j * (kz * a_hat[0] - kx * a_hat[2]), s=s, workers=1)
    waz = sfft.irfftn(1j * (kx * a_hat[1] - ky * a_hat[0]), s=s, workers=1)
    wbx = sfft.irfftn(1j * (ky * b_hat[2] - kz * b_hat[1]), s=s, workers=1)
    wby = sfft.irfftn(1j * (kz * b_hat[0] - kx * b_hat[2]), s=s, workers=1)
    wbz = sfft.irfftn(1j * (kx * b_hat[1] - ky * b_hat[0]), s=s, workers=1)
    cx = -0.5 * ((way * bz - waz * by) + (wby * az - wbz * ay))
    cy = -0.5 * ((waz * bx - wax * bz) + (wbz * ax - wbx * az))
    cz = -0.5 * ((wax * by - way * bx) + (wbx * ay - wby * ax))
    nl = np.empty_like(a_hat)
    nl[0] = sfft.rfftn(cx, workers=1)
    nl[1] = sfft.rfftn(cy, workers=1)
    nl[2] = sfft.rfftn(cz, workers=1)
    nl *= dealias[None, :, :, :]
    return project_solenoidal(nl, kx, ky, kz, k2)


def run_dns(args):
    t_start = time.time()
    N = args.N
    kx, ky, kz, k, k2, kperp, dealias, sym, kmax = build_grid(N)
    hp = build_helical_basis(kx, ky, kz, k, kperp)
    hm = np.conj(hp)
    # Note: rfftn norm in numpy/scipy: u_phys = irfftn(u_hat) => mean(|u_phys|^2) = (1/N^6) sum sym |u_hat|^2
    # Work in normalized Fourier coefficients u_hat / N^3 so mean(|u|^2) = sum sym |u_hat|^2!
    # Wait: nl_rotational calls irfftn then rfftn; if u_hat is scaled by 1/N^3, irfftn is scaled by 1/N^3,
    # product by 1/N^6, rfftn multiplies back by N^3 => nl_rotational must be multiplied by N^3!
    # Even simpler: keep internal u_hat in standard scipy rfftn units, divide by N^6 for energy!
    invN6 = 1.0 / (N ** 6)
    N3 = float(N ** 3)

    # Linear damping operator D(k)
    is_slow = (kz == 0) & dealias
    is_wave = (kz > 0) | ((kz == 0) & False)  # in rfftn kz >= 0; waves are kz > 0!
    D = args.nu * k2 + args.nu_h * (k2 ** args.p_h) + args.alpha_all
    if args.alpha_S > 0:
        D = D + np.where(is_slow, args.alpha_S, 0.0)
    if args.alpha_H > 0:
        k2_safe = np.where(k2 > 0, k2, 1.0)
        hypo = np.where((k > 0) & (k <= args.k_hypo), args.alpha_H / k2_safe, 0.0)
        D = D + hypo

    # Wave frequency omega^+(k) = -2 Omega kz / k (omega^- = -omega^+)
    k_safe = np.where(k > 0, k, 1.0)
    omega_p = -2.0 * args.Omega * kz / k_safe

    # Forcing mask: strictly 3D waves (kz >= kz_min) in shell kf +/- dk!
    fmask = dealias & (kz >= args.kz_min) & (k >= args.kf - args.dk) & (k <= args.kf + args.dk)
    n_forced_sym = np.sum(sym[fmask])
    assert n_forced_sym > 0, "No forced modes!"
    # For each mode k in rfftn with kz > 0 (sym = 2), its energy contribution is 0.5 * 2 * (|a+|^2 + |a-|^2) / N^6 = (|a+|^2 + |a-|^2)/N^6.
    # For white-in-time forcing injecting total mean energy rate eps:
    # Let da^s = sigma_f * (g1 + i g2) / sqrt(2) with E[|da^s|^2] = sigma_f^2.
    # Then dE_tot = sum_{fmask} (2 * sigma_f^2) / N^6 = eps * dt  (since both s=+ and s=- are forced equally!)
    # Wait: sum(sym[fmask]) = 2 * count(fmask) since kz > 0!
    # So count(fmask) * 2 * sigma_f^2 / N^6 = eps * dt => sigma_f = N^3 * sqrt(eps * dt / n_forced_sym)!
    # Double-check: E_inj = (1/dt) * 0.5 * sum_{fmask} sym * E[|da+|^2 + |da-|^2] / N^6
    #                     = (1/dt) * 0.5 * sum_{fmask} sym * 2 * sigma_f^2 / N^6 = n_forced_sym * sigma_f^2 / (N^6 dt) = eps! EXACT!
    sigma_f = N3 * np.sqrt(args.eps * args.dt / n_forced_sym)

    # Exact linear propagator over dt in helical basis (since h_+, h_- diagonalize Coriolis + D!)
    lin_p = np.exp(-(D + 1j * omega_p) * args.dt)
    lin_m = np.exp(-(D - 1j * omega_p) * args.dt)
    lin_p_h = np.exp(-(D + 1j * omega_p) * (0.5 * args.dt))
    lin_m_h = np.exp(-(D - 1j * omega_p) * (0.5 * args.dt))

    def apply_lin(u_hat, lp, lm):
        ap = np.sum(np.conj(hp) * u_hat, axis=0) * lp
        am = np.sum(np.conj(hm) * u_hat, axis=0) * lm
        return ap[None] * hp + am[None] * hm

    def enforce_real_kz0(u_hat):
        # Enforce Hermitian symmetry on kz=0 plane using rfftn(irfftn)
        s = (N, N, N)
        out = np.empty_like(u_hat)
        for c in range(3):
            out[c] = sfft.rfftn(sfft.irfftn(u_hat[c], s=s, workers=1), workers=1)
        out *= dealias[None]
        return project_solenoidal(out, kx, ky, kz, k2)

    rng = np.random.default_rng(args.seed)
    u_hat = np.zeros((3,) + kx.shape, dtype=np.complex128)

    # Small initial seed on forcing shell to break symmetry quickly
    ap0 = (rng.normal(size=kx.shape) + 1j * rng.normal(size=kx.shape)) * fmask * (N3 * np.sqrt(0.05 / n_forced_sym))
    am0 = (rng.normal(size=kx.shape) + 1j * rng.normal(size=kx.shape)) * fmask * (N3 * np.sqrt(0.05 / n_forced_sym))
    u_hat = ap0[None] * hp + am0[None] * hm
    u_hat = enforce_real_kz0(u_hat)

    # Horizontal wavenumber bins for slow modes: k_perp in {1, 2, ..., kmax}
    kp_int = np.rint(kperp).astype(int)
    kz_int = np.rint(kz).astype(int)
    nb_p = kmax + 1
    nb_z = kmax + 1

    # Accumulators
    E2D_k = np.zeros(nb_p)
    Ew_k = np.zeros(nb_p)
    TW2D_k = np.zeros(nb_p)
    TWw_k = np.zeros(nb_p)
    TW2D_ho_k = np.zeros(nb_p)
    TW2D_he_k = np.zeros(nb_p)
    TWw_ho_k = np.zeros(nb_p)
    TWw_he_k = np.zeros(nb_p)
    TSS_2D_k = np.zeros(nb_p)
    TSS_w_k = np.zeros(nb_p)
    # Axisymmetric wave spectra E_W(k_perp, k_z) and polarization Z_W(k_perp, k_z) and helicity H_W
    EW_pz = np.zeros((nb_p, nb_z))
    ZW_pz = np.zeros((nb_p, nb_z), dtype=np.complex128)
    HW_pz = np.zeros((nb_p, nb_z))
    cnt_pz = np.zeros((nb_p, nb_z))
    for ip in range(nb_p):
        for iz in range(1, nb_z):
            cnt_pz[ip, iz] = np.sum(sym[dealias & (kp_int == ip) & (kz_int == iz)])
    cnt_p_slow = np.array([np.sum(sym[is_slow & (kp_int == ip)]) for ip in range(nb_p)])

    # Shell-integrated 3D spectrum E(k) for EDQNM eddy damping
    k_int = np.rint(k).astype(int)
    Ek_3d = np.zeros(nb_p)

    # Scalar budgets
    E_S_tot, E_W_tot, eps_inj_acc, diss_S_acc, diss_W_acc = 0.0, 0.0, 0.0, 0.0, 0.0
    E_S_k1_acc = 0.0
    max_u_acc = 0.0
    nsamp = 0
    nsamp_diag = 0
    n_burn = int(round(args.t_burn / args.dt))
    n_tot = int(round((args.t_burn + args.t_avg) / args.dt))

    # Track two-time autocorrelation of wave amplitudes a^+(k, t) on selected (kp, kz) bins!
    corr_bins = [(3, 1), (3, 4), (6, 2), (8, 2), (8, 5), (8, 8), (12, 4), (12, 10)]
    corr_masks = []
    for (ip, iz) in corr_bins:
        m = dealias & (kp_int == ip) & (kz_int == iz)
        corr_masks.append(m)
    max_lag = min(60, max(10, int(round(1.5 / (args.dt * args.diag_every)))))
    a_hist = []  # store wave amplitudes on corr_masks at diagnostic times (in interaction picture!)
    t_hist = []
    corr_num = np.zeros((len(corr_bins), max_lag), dtype=np.complex128)
    corr_den = np.zeros(len(corr_bins))
    corr_cnt = np.zeros(max_lag)

    # Time series for stationarity check
    ts_t, ts_ES, ts_EW, ts_ES1, ts_PWS = [], [], [], [], []

    # Precompute slow horizontal & vertical unit vectors at kz=0
    kp_safe = np.where(kperp[:, :, 0] > 0, kperp[:, :, 0], 1.0)
    eh_x = np.where(is_slow[:, :, 0], -ky[:, :, 0] / kp_safe, 0.0)
    eh_y = np.where(is_slow[:, :, 0], kx[:, :, 0] / kp_safe, 0.0)

    eps_inj_win = 0.0
    n_win = 0
    t = 0.0

    for step in range(n_tot):
        # RK2 (Heun) in helical interaction picture:
        # 1. Stage 1
        k1 = nl_rotational(u_hat, kx, ky, kz, k2, dealias, N)
        # 2. Predictor at t+dt
        u_pred = apply_lin(u_hat + args.dt * k1, lin_p, lin_m)
        # 3. Stage 2
        k2_nl = nl_rotational(u_pred, kx, ky, kz, k2, dealias, N)
        # 4. Corrector (exact linear factor for u_hat and k1)
        u_det = apply_lin(u_hat + 0.5 * args.dt * k1, lin_p, lin_m) + 0.5 * args.dt * k2_nl
        # 5. White-in-time solenoidal forcing (Ito):
        gp = (rng.normal(size=kx.shape) + 1j * rng.normal(size=kx.shape)) * (sigma_f / np.sqrt(2.0)) * fmask
        gm = (rng.normal(size=kx.shape) + 1j * rng.normal(size=kx.shape)) * (sigma_f / np.sqrt(2.0)) * fmask
        df = gp[None] * hp + gm[None] * hm
        # Measure exact energy injection (Ito: Re(u_det^* . df) + 0.5 |df|^2) / dt
        if step >= n_burn:
            dE_inj = (np.sum(sym * np.real(np.sum(np.conj(u_det) * df, axis=0)))
                      + 0.5 * np.sum(sym * np.sum(np.abs(df) ** 2, axis=0))) * invN6
            eps_inj_win += dE_inj / args.dt
            n_win += 1
        u_hat = u_det + df
        if (step + 1) % 200 == 0:
            u_hat = enforce_real_kz0(u_hat)
        t += args.dt

        if step >= n_burn and (step + 1) % args.diag_every == 0:
            # Energy & dissipation
            u2_mode = 0.5 * sym * np.sum(np.abs(u_hat) ** 2, axis=0) * invN6
            e_s = np.sum(u2_mode[is_slow])
            e_w = np.sum(u2_mode[kz > 0])
            d_s = np.sum(2.0 * D[is_slow] * u2_mode[is_slow])
            d_w = np.sum(2.0 * D[kz > 0] * u2_mode[kz > 0])
            E_S_tot += e_s
            E_W_tot += e_w
            diss_S_acc += d_s
            diss_W_acc += d_w
            E_S_k1_acc += np.sum(u2_mode[is_slow & (kp_int == 1)])
            if n_win > 0:
                eps_inj_acc += eps_inj_win / n_win
                eps_inj_win = 0.0
                n_win = 0

            # Slow 2D / w decomposition
            uh_s = eh_x * u_hat[0, :, :, 0] + eh_y * u_hat[1, :, :, 0]
            uz_s = u_hat[2, :, :, 0]
            e2d_m = 0.5 * sym[:, :, 0] * (np.abs(uh_s) ** 2) * invN6
            ew_m = 0.5 * sym[:, :, 0] * (np.abs(uz_s) ** 2) * invN6
            kp0 = kp_int[:, :, 0]
            sl0 = is_slow[:, :, 0]
            np.add.at(E2D_k, kp0[sl0], e2d_m[sl0])
            np.add.at(Ew_k, kp0[sl0], ew_m[sl0])

            # 3D shell spectrum
            m_all = dealias
            np.add.at(Ek_3d, k_int[m_all], u2_mode[m_all])

            # Helical wave decomposition (kz > 0)
            ap = np.sum(np.conj(hp) * u_hat, axis=0)
            am = np.sum(np.conj(hm) * u_hat, axis=0)
            wmask = dealias & (kz > 0)
            ep_w = 0.5 * sym * (np.abs(ap) ** 2) * invN6
            em_w = 0.5 * sym * (np.abs(am) ** 2) * invN6
            # Polarization Z_W = <a+ a-*> e^{+2 i omega_p t} (slow part!)
            zw_m = sym * (ap * np.conj(am)) * np.exp(2j * omega_p * t) * invN6
            np.add.at(EW_pz, (kp_int[wmask], kz_int[wmask]), (ep_w + em_w)[wmask])
            np.add.at(ZW_pz, (kp_int[wmask], kz_int[wmask]), zw_m[wmask])
            np.add.at(HW_pz, (kp_int[wmask], kz_int[wmask]), (k * (ep_w - em_w))[wmask])

            # Exact wave -> slow transfer BEFORE slow-slow redistribution!
            uW = u_hat.copy()
            uW[:, :, :, 0] = 0.0
            uS = np.zeros_like(u_hat)
            uS[:, :, :, 0] = u_hat[:, :, :, 0]
            nl_WW = nl_rotational(uW, kx, ky, kz, k2, dealias, N)
            nl_SS = nl_rotational(uS, kx, ky, kz, k2, dealias, N)

            nl_ww_h = eh_x * nl_WW[0, :, :, 0] + eh_y * nl_WW[1, :, :, 0]
            nl_ww_z = nl_WW[2, :, :, 0]
            tw2d_m = sym[:, :, 0] * np.real(np.conj(uh_s) * nl_ww_h) * invN6
            tww_m = sym[:, :, 0] * np.real(np.conj(uz_s) * nl_ww_z) * invN6
            np.add.at(TW2D_k, kp0[sl0], tw2d_m[sl0])
            np.add.at(TWw_k, kp0[sl0], tww_m[sl0])

            nl_ss_h = eh_x * nl_SS[0, :, :, 0] + eh_y * nl_SS[1, :, :, 0]
            nl_ss_z = nl_SS[2, :, :, 0]
            tss2d_m = sym[:, :, 0] * np.real(np.conj(uh_s) * nl_ss_h) * invN6
            tssw_m = sym[:, :, 0] * np.real(np.conj(uz_s) * nl_ss_z) * invN6
            np.add.at(TSS_2D_k, kp0[sl0], tss2d_m[sl0])
            np.add.at(TSS_w_k, kp0[sl0], tssw_m[sl0])

            # Homochiral / heterochiral split of W -> 2D and W -> w!
            uWp = ap[None] * hp * (kz > 0)[None]
            uWm = am[None] * hm * (kz > 0)[None]
            nl_pp = nl_rotational(uWp, kx, ky, kz, k2, dealias, N)
            nl_mm = nl_rotational(uWm, kx, ky, kz, k2, dealias, N)
            nl_ho = nl_pp + nl_mm
            nl_he = nl_WW - nl_ho
            tw2d_ho = sym[:, :, 0] * np.real(np.conj(uh_s) * (eh_x * nl_ho[0, :, :, 0] + eh_y * nl_ho[1, :, :, 0])) * invN6
            tw2d_he = sym[:, :, 0] * np.real(np.conj(uh_s) * (eh_x * nl_he[0, :, :, 0] + eh_y * nl_he[1, :, :, 0])) * invN6
            tww_ho = sym[:, :, 0] * np.real(np.conj(uz_s) * nl_ho[2, :, :, 0]) * invN6
            tww_he = sym[:, :, 0] * np.real(np.conj(uz_s) * nl_he[2, :, :, 0]) * invN6
            np.add.at(TW2D_ho_k, kp0[sl0], tw2d_ho[sl0])
            np.add.at(TW2D_he_k, kp0[sl0], tw2d_he[sl0])
            np.add.at(TWw_ho_k, kp0[sl0], tww_ho[sl0])
            np.add.at(TWw_he_k, kp0[sl0], tww_he[sl0])

            # Two-time correlation of slow-envelope wave amplitude a^+ = b^+ exp(+i omega_p t)
            snap = [ap[m] * np.exp(1j * omega_p[m] * t) for m in corr_masks]
            a_hist.append(snap)
            t_hist.append(t)
            idx_cur = len(a_hist) - 1
            for lag in range(min(max_lag, len(a_hist))):
                corr_cnt[lag] += 1
                prev = a_hist[idx_cur - lag]
                for ib in range(len(corr_bins)):
                    if snap[ib].size > 0:
                        corr_num[ib, lag] += np.sum(snap[ib] * np.conj(prev[ib]))
                        if lag == 0:
                            corr_den[ib] += np.sum(np.abs(snap[ib]) ** 2)
            if len(a_hist) > max_lag:
                a_hist.pop(0)

            pws_now = float(np.sum(tw2d_m[sl0]) + np.sum(tww_m[sl0]))
            if nsamp_diag % 5 == 0:
                ts_t.append(round(t, 4))
                ts_ES.append(float(e_s))
                ts_EW.append(float(e_w))
                ts_ES1.append(float(np.sum(u2_mode[is_slow & (kp_int == 1)])))
                ts_PWS.append(pws_now)
            # CFL check
            if nsamp_diag % 20 == 0:
                ux = sfft.irfftn(u_hat[0], s=(N, N, N), workers=1)
                uy = sfft.irfftn(u_hat[1], s=(N, N, N), workers=1)
                uz = sfft.irfftn(u_hat[2], s=(N, N, N), workers=1)
                umax = float(np.max(np.sqrt(ux * ux + uy * uy + uz * uz)))
                max_u_acc = max(max_u_acc, umax)
            nsamp += 1
            nsamp_diag += 1

        if (step + 1) % max(1, n_tot // 5) == 0:
            u2_now = 0.5 * sym * np.sum(np.abs(u_hat) ** 2, axis=0) * invN6
            print(f"  step {step+1}/{n_tot} t={t:.2f} E_S={np.sum(u2_now[is_slow]):.4f} "
                  f"E_W={np.sum(u2_now[kz>0]):.4f} elapsed={time.time()-t_start:.1f}s", flush=True)

    # Normalize averages
    inv_s = 1.0 / nsamp
    E2D_k *= inv_s
    Ew_k *= inv_s
    TW2D_k *= inv_s
    TWw_k *= inv_s
    TW2D_ho_k *= inv_s
    TW2D_he_k *= inv_s
    TWw_ho_k *= inv_s
    TWw_he_k *= inv_s
    TSS_2D_k *= inv_s
    TSS_w_k *= inv_s
    EW_pz *= inv_s
    ZW_pz *= inv_s
    HW_pz *= inv_s
    Ek_3d *= inv_s

    eps_inj = eps_inj_acc * inv_s
    E_S = E_S_tot * inv_s
    E_W = E_W_tot * inv_s
    E_S_k1 = E_S_k1_acc * inv_s
    diss_S = diss_S_acc * inv_s
    diss_W = diss_W_acc * inv_s
    P_W2D = float(np.sum(TW2D_k))
    P_Ww = float(np.sum(TWw_k))
    P_WS = P_W2D + P_Ww

    # Half-time stationarity error of P_WS and E_S
    h = len(ts_PWS) // 2
    P_WS_h1 = float(np.mean(ts_PWS[:h])) if h > 0 else P_WS
    P_WS_h2 = float(np.mean(ts_PWS[h:])) if h > 0 else P_WS
    E_S_h1 = float(np.mean(ts_ES[:h])) if h > 0 else E_S
    E_S_h2 = float(np.mean(ts_ES[h:])) if h > 0 else E_S

    # Autocorrelation decay rates (fit -log|C(tau)|/tau or 1/e time / integral time!)
    dt_diag = args.dt * args.diag_every
    corr_out = {}
    for ib, (ip, iz) in enumerate(corr_bins):
        if corr_den[ib] > 0:
            c_tau = np.abs(corr_num[ib]) / (corr_cnt * (corr_den[ib] / corr_cnt[0]))
            # integral correlation time tau_c = integral_0^{tau*} |C(tau)| dtau (stop at first drop below 0.05)
            lags = np.arange(max_lag) * dt_diag
            cut = max_lag
            for j in range(1, max_lag):
                if c_tau[j] < 0.05:
                    cut = j + 1
                    break
            tau_int = float(np.trapezoid(c_tau[:cut], lags[:cut])) if hasattr(np, "trapezoid") else float(np.trapz(c_tau[:cut], lags[:cut]))
            # Initial slope fit on C(tau) in [0.25, 0.9]
            fit_idx = [j for j in range(1, cut) if 0.25 <= c_tau[j] <= 0.95]
            eta_fit = float(-np.sum(lags[fit_idx] * np.log(c_tau[fit_idx])) / np.sum(lags[fit_idx] ** 2)) if len(fit_idx) >= 2 else (1.0 / tau_int if tau_int > 0 else 0.0)
            corr_out[f"{ip}_{iz}"] = {
                "kp": ip, "kz": iz, "tau_int": tau_int,
                "eta_int": 1.0 / tau_int if tau_int > 0 else 0.0,
                "eta_expfit": eta_fit,
                "c_tau": [round(float(x), 5) for x in c_tau[:min(25, max_lag)]],
                "dt_diag": dt_diag,
            }

    Ro = (args.eps ** (1.0 / 3.0)) * (args.kf ** (2.0 / 3.0)) / (2.0 * args.Omega)
    cfl = max_u_acc * args.dt * kmax
    wdt_max = 2.0 * args.Omega * args.dt

    res = {
        "params": vars(args),
        "Ro": Ro,
        "kmax": kmax,
        "n_forced_sym": float(n_forced_sym),
        "nsamp": nsamp,
        "elapsed_s": time.time() - t_start,
        "cfl_max": cfl,
        "omega_dt_max": wdt_max,
        "eps_inj": eps_inj,
        "E_S": E_S,
        "E_W": E_W,
        "E_S_frac": E_S / (E_S + E_W),
        "E_S_k1_frac_of_S": E_S_k1 / max(E_S, 1e-30),
        "diss_S": diss_S,
        "diss_W": diss_W,
        "P_W2D": P_W2D,
        "P_Ww": P_Ww,
        "P_WS": P_WS,
        "P_W2D_frac": P_W2D / eps_inj,
        "P_Ww_frac": P_Ww / eps_inj,
        "P_WS_frac": P_WS / eps_inj,
        "P_W2D_ho": float(np.sum(TW2D_ho_k)),
        "P_W2D_he": float(np.sum(TW2D_he_k)),
        "P_Ww_ho": float(np.sum(TWw_ho_k)),
        "P_Ww_he": float(np.sum(TWw_he_k)),
        "budget_err_S": (P_WS - diss_S) / eps_inj,
        "budget_err_tot": (eps_inj - diss_S - diss_W) / eps_inj,
        "TSS_2D_sum": float(np.sum(TSS_2D_k)),
        "TSS_w_sum": float(np.sum(TSS_w_k)),
        "stat_PWS_h1_h2": [P_WS_h1 / eps_inj, P_WS_h2 / eps_inj],
        "stat_ES_h1_h2": [E_S_h1, E_S_h2],
        "kp": list(range(nb_p)),
        "E2D_k": E2D_k.tolist(),
        "Ew_k": Ew_k.tolist(),
        "TW2D_k": TW2D_k.tolist(),
        "TWw_k": TWw_k.tolist(),
        "TW2D_ho_k": TW2D_ho_k.tolist(),
        "TW2D_he_k": TW2D_he_k.tolist(),
        "TWw_ho_k": TWw_ho_k.tolist(),
        "TWw_he_k": TWw_he_k.tolist(),
        "TSS_2D_k": TSS_2D_k.tolist(),
        "TSS_w_k": TSS_w_k.tolist(),
        "Ek_3d": Ek_3d.tolist(),
        "EW_pz": EW_pz.tolist(),
        "ZW_pz_abs": np.abs(ZW_pz).tolist(),
        "HW_pz": HW_pz.tolist(),
        "cnt_pz": cnt_pz.tolist(),
        "cnt_p_slow": cnt_p_slow.tolist(),
        "corr": corr_out,
        "ts": {"t": ts_t, "E_S": ts_ES, "E_W": ts_EW, "E_S_k1": ts_ES1, "P_WS": ts_PWS},
    }
    with open(args.out, "w") as f:
        json.dump(res, f, indent=1)
    print(f"DONE {args.out}: Ro={Ro:.4f}, E_S={E_S:.4f} (k1={E_S_k1/max(E_S,1e-30):.2f}), E_W={E_W:.4f}, "
          f"P_W2D/eps={P_W2D/eps_inj:+.4f}, P_Ww/eps={P_Ww/eps_inj:+.4f}, P_WS/eps={P_WS/eps_inj:+.4f}, "
          f"bErrS={res['budget_err_S']:+.4f}, bErrTot={res['budget_err_tot']:+.4f}, "
          f"CFL={cfl:.3f}, wdt={wdt_max:.3f}, time={res['elapsed_s']:.1f}s")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--N", type=int, default=64)
    p.add_argument("--Omega", type=float, default=20.0)
    p.add_argument("--kf", type=float, default=8.0)
    p.add_argument("--dk", type=float, default=0.5)
    p.add_argument("--kz_min", type=int, default=1)
    p.add_argument("--eps", type=float, default=1.0)
    p.add_argument("--nu", type=float, default=0.002)
    p.add_argument("--nu_h", type=float, default=0.0)
    p.add_argument("--p_h", type=int, default=4)
    p.add_argument("--alpha_all", type=float, default=0.0)
    p.add_argument("--alpha_S", type=float, default=0.5)
    p.add_argument("--alpha_H", type=float, default=0.0)
    p.add_argument("--k_hypo", type=float, default=2.5)
    p.add_argument("--dt", type=float, default=0.002)
    p.add_argument("--t_burn", type=float, default=4.0)
    p.add_argument("--t_avg", type=float, default=8.0)
    p.add_argument("--diag_every", type=int, default=10)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--out", type=str, required=True)
    run_dns(p.parse_args())


if __name__ == "__main__":
    main()
