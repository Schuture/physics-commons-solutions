"""Directional ocean wave spectra: NDBC MEM reconstruction and idealized JONSWAP."""
from __future__ import annotations
import json
import pathlib
import numpy as np

G_STD = 9.80665


def mem_directional_dist(
    alpha1_deg: float, alpha2_deg: float, r1: float, r2: float, theta: np.ndarray
) -> np.ndarray:
    """Lygre & Krogstad (1986, JPO 16, 2052-2060) Maximum Entropy Method D(theta).

    Uses complex Fourier moments c1 = r1 exp(i alpha1), c2 = r2 exp(2 i alpha2)
    so that int_0^{2pi} D(theta) exp(i m theta) dtheta = c_m for m = 0, 1, 2
    (when (c1, c2) is strictly inside the trigonometric moment cone).
    Here alpha1, alpha2 follow the NDBC convention (direction waves come FROM);
    relative rotation to the peak propagation direction is handled by caller.
    """
    r1 = float(np.clip(r1, 0.0, 0.995))
    r2 = float(np.clip(r2, 0.0, 0.995))
    a1 = np.deg2rad(alpha1_deg)
    a2 = np.deg2rad(alpha2_deg)
    c1 = r1 * np.exp(1j * a1)
    c2 = r2 * np.exp(2j * a2)

    # Enforce strict positive-definiteness of Toeplitz moment matrix:
    # |c1| < 1 and |c2 - c1^2| < 1 - |c1|^2  <=>  |phi2| < 1
    denom = 1.0 - abs(c1) ** 2
    phi2 = (c2 - c1 * c1) / denom
    if abs(phi2) >= 0.98:
        phi2 = 0.98 * phi2 / abs(phi2)
    phi1 = c1 - phi2 * np.conj(c1)
    sigma2 = max(1e-8, float(np.real(1.0 - phi1 * np.conj(c1) - phi2 * np.conj(c2))))

    e1 = np.exp(-1j * theta)
    e2 = np.exp(-2j * theta)
    D = (sigma2 / (2.0 * np.pi)) / (np.abs(1.0 - phi1 * e1 - phi2 * e2) ** 2)
    # Normalize numerically on theta grid
    dth = theta[1] - theta[0]
    D /= np.sum(D) * dth
    return D


def jonswap_1d(f: np.ndarray, fp: float, Hs: float, gamma: float = 3.3) -> np.ndarray:
    """Standard JONSWAP frequency spectrum normalized to exact m0 = (Hs/4)^2."""
    sigma = np.where(f <= fp, 0.07, 0.09)
    r = np.exp(-0.5 * ((f - fp) / (sigma * fp)) ** 2)
    S = np.where(f > 0, (f / fp) ** (-5) * np.exp(-1.25 * (f / fp) ** (-4)) * (gamma ** r), 0.0)
    m0 = np.trapezoid(S, f)
    return S * ((Hs / 4.0) ** 2 / m0)


def cos_power_spread(theta: np.ndarray, n_pow: float | None) -> np.ndarray:
    """Normalized cos^{n_pow}(theta) spreading for |theta| < pi/2 (n_pow=None -> 1D)."""
    if n_pow is None:
        raise ValueError("Use 1D mode directly for n_pow=None")
    c = np.maximum(np.cos(theta), 0.0)
    D = c ** n_pow
    dth = theta[1] - theta[0]
    return D / (np.sum(D) * dth)


def load_observed_event(json_path: str | pathlib.Path, name: str, use_avg2p5h: bool = False):
    """Load an observed NDBC 46001 directional spectrum and spectral diagnostics."""
    data = json.loads(pathlib.Path(json_path).read_text())
    freqs = np.array(data["freqs_Hz"], dtype=float)
    ev = data["events"][name]
    src = ev["avg2p5h"] if use_avg2p5h else ev
    E_f = np.array(src["E_f"], dtype=float)
    a1 = np.array(src["alpha1_deg"], dtype=float)
    a2 = np.array(src["alpha2_deg"], dtype=float)
    r1 = np.array(src["r1"], dtype=float)
    r2 = np.array(src["r2"], dtype=float)
    return {
        "name": name,
        "meta": {k: v for k, v in ev.items() if k not in ("E_f", "alpha1_deg", "alpha2_deg", "r1", "r2", "avg2p5h")},
        "freqs": freqs,
        "E_f": E_f,
        "alpha1_deg": a1,
        "alpha2_deg": a2,
        "r1": r1,
        "r2": r2,
    }


def _interp_periodic_angle(f_q: np.ndarray, f: np.ndarray, ang_deg: np.ndarray, order: int = 1) -> np.ndarray:
    """Interpolate direction angles in frequency via exp(i * order * ang)."""
    z = np.exp(1j * order * np.deg2rad(ang_deg))
    zr = np.interp(f_q, f, z.real)
    zi = np.interp(f_q, f, z.imag)
    return (np.rad2deg(np.angle(zr + 1j * zi)) / order) % 360.0


def build_nd_wavenumber_spectrum(
    kind: str,
    Lx_lp: float,
    Ly_lp: float,
    Nx: int,
    Ny: int,
    k_init_cut: float = 3.5,
    obs_json: str | pathlib.Path | None = None,
    obs_name: str | None = None,
    use_avg2p5h: bool = False,
    collapse_1d: bool = False,
    spread_scale: float = 1.0,
    gamma: float = 3.3,
    eps_target: float = 0.12,
    cos_power: float | None = 24.0,
    k_min_cut: float = 0.2,
    target_eps_override: float | None = None,
    force_rotate_peak_deg: float | None = None,
):
    """Build nondimensional (g=1, kp=1, omega_p=1) wavenumber spectrum S(ky, kx).

    Returns dict with kx, ky, K, omega, S (energy variance per mode so sum(S)=m0_nd),
    and metadata including exact m0_nd, Hs_nd, eps=kp*Hs/2, nu, Qp, sigma_f_hwhm,
    sigma_theta, R, BFI_1D, BFI_2D_MOJ, BFI_2D_Toffoli, energy_retained_frac.
    """
    # Nondimensional domain lengths in units of kp^-1 (lambda_p = 2*pi)
    Lx = Lx_lp * 2.0 * np.pi
    Ly = Ly_lp * 2.0 * np.pi
    dkx = 2.0 * np.pi / Lx
    dky = 2.0 * np.pi / Ly if Ny > 1 else 1.0

    kx = np.fft.fftfreq(Nx, d=Lx / Nx) * 2.0 * np.pi
    ky = np.fft.fftfreq(Ny, d=Ly / Ny) * 2.0 * np.pi if Ny > 1 else np.array([0.0])
    KX, KY = np.meshgrid(kx, ky)
    K = np.sqrt(KX ** 2 + KY ** 2)
    TH = np.arctan2(KY, KX)  # in [-pi, pi]
    # Note: for Ny == 1 (strictly 1D), keep only kx > 0 (right-going waves)
    # For 2D, use full wavevector plane (including waves traveling at >90 deg in crossing seas!)

    # Prepare dimensional-to-nondimensional spectral density E_nd(f_hat) with f_hat = f/fp
    theta_grid = np.linspace(-np.pi, np.pi, 720, endpoint=False)
    dth_g = theta_grid[1] - theta_grid[0]

    if kind == "obs":
        assert obs_json is not None and obs_name is not None
        ev = load_observed_event(obs_json, obs_name, use_avg2p5h=use_avg2p5h)
        freqs = ev["freqs"]
        E_f = ev["E_f"]
        df = np.zeros_like(freqs)
        df[0] = 0.5 * (freqs[1] - freqs[0])
        df[-1] = 0.5 * (freqs[-1] - freqs[-2])
        df[1:-1] = 0.5 * (freqs[2:] - freqs[:-2])
        ip = int(np.argmax(E_f))
        fp = freqs[ip]
        kp = (2.0 * np.pi * fp) ** 2 / G_STD
        m0_phys = float(np.sum(E_f * df))
        Hs_phys = 4.0 * np.sqrt(m0_phys)
        eps_phys = kp * Hs_phys / 2.0
        # Nondimensional frequency f_hat = f / fp, E_nd = E(f) * fp * kp^2
        f_hat = freqs / fp
        E_nd_raw = E_f * fp * (kp ** 2)
        # Rotate so peak direction is theta = 0 (propagation along +x)
        rot_deg = ev["alpha1_deg"][ip] if force_rotate_peak_deg is None else force_rotate_peak_deg
        a1_rel = (ev["alpha1_deg"] - rot_deg) % 360.0
        a2_rel = (ev["alpha2_deg"] - rot_deg) % 360.0
        r1_arr = ev["r1"]
        r2_arr = ev["r2"]
        # High-frequency tail beyond buoy f_max=0.485 Hz: zero (above k_init_cut anyway)
        f_max_hat = float(f_hat[-1])
        f_min_hat = float(f_hat[0])
        m0_raw = float(np.sum(E_nd_raw * (df / fp)))

        def eval_E_D_at(f_q: np.ndarray, th_q: np.ndarray) -> np.ndarray:
            """Evaluate E_nd(f_q) * D(f_q, th_q) at arrays of same shape."""
            out = np.zeros_like(f_q, dtype=float)
            mask = (f_q >= f_min_hat) & (f_q <= f_max_hat)
            if not np.any(mask):
                return out
            fq = f_q[mask]
            thq = th_q[mask]
            Ef_q = np.interp(fq, f_hat, E_nd_raw, left=0.0, right=0.0)
            a1_q = _interp_periodic_angle(fq, f_hat, a1_rel, order=1)
            a2_q = _interp_periodic_angle(fq, f_hat, a2_rel, order=2)
            r1_q = np.clip(np.interp(fq, f_hat, r1_arr), 0.0, 0.995)
            r2_q = np.clip(np.interp(fq, f_hat, r2_arr), 0.0, 0.995)
            # Apply optional spread scaling toward mean direction (sharpening/broadening r1, r2)
            if abs(spread_scale - 1.0) > 1e-12:
                # Circular std sigma -> spread_scale * sigma => r_n = exp(-n^2 sigma^2 / 2)
                s1 = np.sqrt(np.maximum(0.0, -2.0 * np.log(np.maximum(r1_q, 1e-6))))
                s2 = np.sqrt(np.maximum(0.0, -0.5 * np.log(np.maximum(r2_q, 1e-6))))
                r1_q = np.exp(-0.5 * (spread_scale * s1) ** 2)
                r2_q = np.exp(-2.0 * (spread_scale * s2) ** 2)
            # Vectorized MEM per query point
            c1 = r1_q * np.exp(1j * np.deg2rad(a1_q))
            c2 = r2_q * np.exp(2j * np.deg2rad(a2_q))
            denom = np.maximum(1e-6, 1.0 - np.abs(c1) ** 2)
            phi2 = (c2 - c1 * c1) / denom
            abs_p2 = np.abs(phi2)
            phi2 = np.where(abs_p2 >= 0.98, 0.98 * phi2 / np.maximum(abs_p2, 1e-12), phi2)
            phi1 = c1 - phi2 * np.conj(c1)
            sig2 = np.maximum(1e-8, np.real(1.0 - phi1 * np.conj(c1) - phi2 * np.conj(c2)))
            D = (sig2 / (2.0 * np.pi)) / (np.abs(1.0 - phi1 * np.exp(-1j * thq) - phi2 * np.exp(-2j * thq)) ** 2)
            out[mask] = Ef_q * D
            return out

        def eval_E_1d(f_q: np.ndarray) -> np.ndarray:
            return np.interp(f_q, f_hat, E_nd_raw, left=0.0, right=0.0)

        meta_extra = {
            "obs_name": obs_name,
            "use_avg2p5h": use_avg2p5h,
            "Hs_phys_m": Hs_phys,
            "Tp_phys_s": 1.0 / fp,
            "kp_phys_inv_m": kp,
            "eps_phys": eps_phys,
            "rot_deg": float(rot_deg),
        }
        eps_use = eps_phys if target_eps_override is None else target_eps_override
    elif kind == "jonswap":
        f_hat = np.linspace(0.2, 5.0, 2000)
        Hs_nd = 2.0 * eps_target  # since kp = 1, eps = kp * Hs / 2
        E_nd_raw = jonswap_1d(f_hat, 1.0, Hs_nd, gamma=gamma)
        m0_raw = float(np.trapezoid(E_nd_raw, f_hat))
        eps_use = eps_target
        meta_extra = {"gamma": gamma, "cos_power": cos_power}

        if not collapse_1d and cos_power is not None:
            # Compute normalization constant for cos^{cos_power}(theta)
            c_norm = float(np.sum(np.maximum(np.cos(theta_grid), 0.0) ** cos_power) * dth_g)

            def eval_E_D_at(f_q: np.ndarray, th_q: np.ndarray) -> np.ndarray:
                Ef_q = np.interp(f_q, f_hat, E_nd_raw, left=0.0, right=0.0)
                D = np.where(np.cos(th_q) > 0, (np.cos(th_q) ** cos_power) / c_norm, 0.0)
                return Ef_q * D
        else:
            def eval_E_D_at(f_q: np.ndarray, th_q: np.ndarray) -> np.ndarray:
                raise RuntimeError("1D mode")

        def eval_E_1d(f_q: np.ndarray) -> np.ndarray:
            return np.interp(f_q, f_hat, E_nd_raw, left=0.0, right=0.0)
    else:
        raise ValueError(f"Unknown kind: {kind}")

    # Map to discrete grid S_mode(ky, kx) such that sum(S_mode) = variance of eta!
    # Relation: f_hat = sqrt(k) (since omega = sqrt(g k), omega_p = sqrt(g kp) => f/fp = sqrt(k/kp))
    # df_hat / dk = 1 / (2 sqrt(k)), Jacobian (kx, ky) -> (k, theta) has factor 1/k
    # So S(kx, ky) = E_nd(f_hat) * D(f_hat, theta) / (2 * k^{3/2})
    S_mode = np.zeros_like(K, dtype=float)
    f_K = np.sqrt(K)
    if Ny == 1 or collapse_1d:
        # Put all energy on ky=0, kx>0
        iy0 = 0
        pos = (kx >= k_min_cut) & (kx <= k_init_cut)
        k_pos = kx[pos]
        f_pos = np.sqrt(k_pos)
        df_dk = 0.5 / np.sqrt(k_pos)
        S_mode[iy0, pos] = eval_E_1d(f_pos) * df_dk * dkx
    else:
        mask = (K >= k_min_cut) & (K <= k_init_cut)
        Km = K[mask]
        S_mode[mask] = eval_E_D_at(f_K[mask], TH[mask]) * (0.5 / (Km ** 1.5)) * dkx * dky

    m0_pre = float(np.sum(S_mode))
    if m0_pre <= 0:
        raise ValueError("Zero spectral energy on discrete grid")
    # Also compute exact energy fraction within [k_min_cut, k_init_cut] of the continuous raw spectrum
    f_lo, f_hi = np.sqrt(k_min_cut), np.sqrt(k_init_cut)
    f_dense = np.linspace(max(f_hat[0], f_lo), min(f_hat[-1], f_hi), 2000)
    m0_in_band = float(np.trapezoid(eval_E_1d(f_dense), f_dense))
    energy_retained_frac = m0_in_band / m0_raw

    # Scale discrete mode energy so Hs_nd = 2 * eps_use (Wait: for obs, preserve exact in-band variance
    # relative to m0_raw unless target_eps_override is specified, OR preserve exact total m0!
    # Preserving exact in-band energy fraction gives exact physical steepness of resolved modes,
    # while scaling to exact total m0 matches buoy Hs. We report both and match total m0 when
    # energy_retained_frac is high, or preserve exact in-band variance when testing k_init_cut convergence!)
    if target_eps_override is not None:
        m0_target = (0.5 * target_eps_override) ** 2
    else:
        m0_target = m0_in_band  # exact physical variance of modes inside [k_min_cut, k_init_cut]
    S_mode *= (m0_target / m0_pre)

    # Compute exact discrete spectral moments and diagnostics
    m0 = float(np.sum(S_mode))
    Hs = 4.0 * np.sqrt(m0)
    eps = 0.5 * Hs  # kp = 1
    m1 = float(np.sum(f_K * S_mode))
    m2 = float(np.sum((f_K ** 2) * S_mode))
    fm = m1 / m0
    km = fm ** 2
    mu_m = km * np.sqrt(m0)
    nu = float(np.sqrt(max(0.0, m0 * m2 / (m1 ** 2) - 1.0)))
    # Compute continuous in-band Goda peakedness Qp & HWHM bandwidth (free of discrete bin noise!)
    E_d_band = eval_E_1d(f_dense)
    Qp = float(2.0 / (m0_in_band ** 2) * np.trapezoid(f_dense * (E_d_band ** 2), f_dense))
    ip_d = int(np.argmax(E_d_band))
    above_d = np.where(E_d_band >= 0.5 * E_d_band[ip_d])[0]
    sigma_f_hwhm = float(0.5 * (f_dense[above_d[-1]] - f_dense[above_d[0]]) / f_dense[ip_d]) if len(above_d) > 1 else 0.05
    # Janssen (2003) BFI = sqrt(2*pi) * kp * sqrt(m0) * Qp
    bfi_janssen = float(np.sqrt(2.0 * np.pi) * np.sqrt(m0) * Qp)
    # Directional spreading (circular std from energy-weighted first Fourier moment)
    nz = S_mode > 0
    c1_tot = np.sum(S_mode[nz] * np.exp(1j * TH[nz])) / m0
    mean_dir = float(np.angle(c1_tot))
    sigma_theta_m = float(np.sqrt(max(0.0, 2.0 * (1.0 - min(1.0, abs(c1_tot))))))
    # Peak-band directional spreading (|f - fp| <= 0.15)
    pk = nz & (np.abs(f_K - 1.0) <= 0.15)
    if np.any(pk):
        c1_pk = np.sum(S_mode[pk] * np.exp(1j * TH[pk])) / np.sum(S_mode[pk])
        sigma_theta_p = float(np.sqrt(max(0.0, 2.0 * (1.0 - min(1.0, abs(c1_pk))))))
    else:
        sigma_theta_p = sigma_theta_m

    # Mori-Onorato-Janssen (2011) / Fedele (2015) / Toffoli (2024) directional parameters
    # Using Fedele (2015) definitions: R = sigma_theta^2 / (2 * nu^2)
    R_fedele = float(0.5 * (sigma_theta_m / max(nu, 1e-6)) ** 2)
    R_toffoli = float(0.5 * (sigma_theta_p / max(sigma_f_hwhm, 1e-6)) ** 2)
    # Peak-band Janssen/MOJ R with sigma_f = 1/(sqrt(pi)*Qp)
    sigma_f_qp = 1.0 / (np.sqrt(np.pi) * max(Qp, 1e-6))
    R_qp = float(0.5 * (sigma_theta_p / sigma_f_qp) ** 2)
    bfi_2d_moj = float(bfi_janssen / np.sqrt(1.0 + 7.1 * R_qp))
    bfi_2d_toffoli = float((np.sqrt(2.0) * eps / max(sigma_f_hwhm, 1e-6)) / (1.0 + 7.0 * R_toffoli))

    # Bound kurtosis & skewness estimates (Janssen 2009 / Tayfun 1980 / Toffoli 2024)
    lam3_tayfun = float(3.0 * mu_m)
    c4_bound_nb = float(24.0 * m0)  # Toffoli Eq. (2): 24 * kp^2 * m0 (kp=1)
    c4_free_moj = float((np.pi / np.sqrt(3.0)) * bfi_2d_moj ** 2)
    c4_free_toffoli = float((np.pi / np.sqrt(3.0)) * bfi_2d_toffoli ** 2)
    # Exact Boccotti parameter r from linear autocorrelation psi(tau) = (1/m0) sum S cos(omega tau)
    taus = np.linspace(0.0, 2.0 * np.pi * 1.5, 400)
    om_nz = f_K[nz] * 2.0 * np.pi  # wait: omega = sqrt(K), not 2*pi*f_hat! kp=1, g=1 => omega_p=1
    om_nz = np.sqrt(K[nz])
    psi = (S_mode[nz] @ np.cos(om_nz[:, None] * taus[None, :])) / m0
    # first local minimum
    dpsi = np.diff(psi)
    mins = np.where((dpsi[:-1] < 0) & (dpsi[1:] >= 0))[0]
    if len(mins) > 0:
        im = int(mins[0]) + 1
        r_boccotti = float(-psi[im])
        tau_star = float(taus[im])
    else:
        r_boccotti = float(-np.min(psi))
        tau_star = float(taus[np.argmin(psi)])

    # Check active modes count
    n_active = int(np.sum(S_mode > 0))
    return {
        "kx": kx,
        "ky": ky,
        "KX": KX,
        "KY": KY,
        "K": K,
        "omega": np.sqrt(K),
        "S": S_mode,
        "Lx": Lx,
        "Ly": Ly,
        "Lx_lp": Lx_lp,
        "Ly_lp": Ly_lp,
        "Nx": Nx,
        "Ny": Ny,
        "dkx": dkx,
        "dky": dky,
        "meta": {
            **meta_extra,
            "kind": kind,
            "collapse_1d": collapse_1d,
            "spread_scale": spread_scale,
            "k_init_cut": k_init_cut,
            "k_min_cut": k_min_cut,
            "energy_retained_frac": energy_retained_frac,
            "m0_nd": m0,
            "Hs_nd": Hs,
            "eps_kpHs2": eps,
            "mu_km_sigma": float(mu_m),
            "fm_over_fp": float(fm),
            "nu_LH": nu,
            "Qp": Qp,
            "sigma_f_hwhm": sigma_f_hwhm,
            "sigma_f_qp": float(sigma_f_qp),
            "sigma_theta_m_rad": sigma_theta_m,
            "sigma_theta_p_rad": sigma_theta_p,
            "mean_dir_rad": mean_dir,
            "R_fedele": R_fedele,
            "R_qp": R_qp,
            "R_toffoli": R_toffoli,
            "BFI_janssen_1d": bfi_janssen,
            "BFI_2d_MOJ": bfi_2d_moj,
            "BFI_2d_Toffoli": bfi_2d_toffoli,
            "lam3_tayfun_nb": lam3_tayfun,
            "c4_bound_nb": c4_bound_nb,
            "c4_free_MOJ": c4_free_moj,
            "c4_free_Toffoli": c4_free_toffoli,
            "r_boccotti": r_boccotti,
            "tau_star_om_p": tau_star,
            "n_active_modes": n_active,
        },
    }
