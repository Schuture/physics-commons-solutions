#!/usr/bin/env python3
"""
analyze_spectra.py

Post-processing & analytical benchmark verification for maxwell_sbe_bor.c.
Computes:
  1. Vector Hankel-Fourier far-field angularly resolved reflected and
     transmitted spectra d^2 U_{R/T} / (dOmega dw) (E-plane, H-plane, and
     azimuthally averaged), with separate near-field and Poynting diagnostics.
  2. Fixed-band integrals, spectral centroids, and divergence angles.
  3. Analytical linear Airy/Fresnel slab benchmark (Models L, A and B).
  4. Paraxial focused Gaussian diffraction benchmark (Model V:
     waist w(z), on-axis amplitude, Gouy phase, and TFSF empty-vacuum leakage).
"""

import json
import struct
import sys
import numpy as np
from scipy.special import j0, j1, jn
from scipy.signal.windows import tukey

C0 = 2.99792458e8
EPS0 = 8.8541878128e-12
QE = 1.602176634e-19
HBAR = 1.054571817e-34
AU_EV = 27.211386245988
AU_T = 2.4188843265857e-17
AU_A0 = 5.29177210903e-11

AC_EV = np.array([1.85276, 0.97439, 0.22400, -0.01675])
AV_EV = np.array([-1.92365, 1.36351, 0.22474, 0.06152])
AT_AU = np.array([5.19805, 0.41717, 0.03021, 0.04151, 0.07399])
SI_A0_BOHR = 5.431 / 0.529177210903


def read_plane(path):
    """Read temporal plane records. An absent moving-window monitor gives zeros."""
    with open(path, "rb") as f:
        nrec, nr, np_ = struct.unpack("<iii", f.read(12))
        dt, dr = struct.unpack("<dd", f.read(16))
        er = np.fromfile(f, dtype="<f8", count=nrec * nr).reshape(nrec, nr)
        ep = np.fromfile(f, dtype="<f8", count=nrec * np_).reshape(nrec, np_)
    return er, ep, dt, dr


def read_axial(path):
    with open(path, "rb") as f:
        nz, jf, jb = struct.unpack("<iii", f.read(12))
        dz = struct.unpack("<d", f.read(8))[0]
        peak_ax = np.fromfile(f, dtype=np.float64, count=nz)
        nr = struct.unpack("<i", f.read(4))[0]
        dr = struct.unpack("<d", f.read(8))[0]
        peak_r = np.fromfile(f, dtype=np.float64, count=nr)
    return peak_ax, jf, jb, dz, peak_r, dr


def eps_si_model(w_eV, model="A", T2_fs=8.0, W_fac=1.0, Nk=201):
    """Continuum target permittivity (dense periodic quadrature) eps(w) for Models A, B, L, V."""
    if model == "V":
        return np.ones_like(w_eV, dtype=np.complex128)
    if model == "L":
        return (3.453 ** 2) * np.ones_like(w_eV, dtype=np.complex128)
    u = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
    Eg = sum((AC_EV[n] - AV_EV[n]) * np.cos(n * u) for n in range(4)) / AU_EV
    d = sum(AT_AU[n] * np.cos(n * u) for n in range(5))
    W_au = W_fac / (SI_A0_BOHR ** 3)
    T2_au = (T2_fs * 1e-15) / AU_T
    wa = np.asarray(w_eV, dtype=np.float64) / AU_EV
    chi_sbe = np.array([4.0 * np.pi * W_au * np.mean(2.0 * d * d * Eg / (Eg * Eg - (wi + 1j / T2_au) ** 2)) for wi in wa])
    if model == "A":
        w_uv = 10.0
        f_uv = (11.921 - 1.0 - 4.7373 * W_fac) * (w_uv ** 2 - 0.62 ** 2)
        eps_bg = 1.0 + f_uv / (w_uv ** 2 - w_eV ** 2)
    elif model == "B":
        eps_bg = 2.290 + 92.055 / (4.364 ** 2 - w_eV ** 2 - 1j * 0.588 * w_eV)
    else:
        raise ValueError(model)
    return eps_bg + chi_sbe


def airy_slab_rt(w_eV, L_m, model="A", T2_fs=8.0, W_fac=1.0):
    """Normal-incidence Airy amplitudes r, t for slab thickness L."""
    eps = eps_si_model(w_eV, model=model, T2_fs=T2_fs, W_fac=W_fac)
    n = np.sqrt(eps)
    # Ensure Im(n) >= 0 for passive medium with exp(-i w t)
    n = np.where(n.imag < 0, -n, n)
    w = w_eV * QE / HBAR
    k = w * n / C0
    r01 = (1.0 - n) / (1.0 + n)
    t01 = 2.0 / (1.0 + n)
    t10 = 2.0 * n / (1.0 + n)
    phase = np.exp(1j * k * L_m)
    denom = 1.0 - r01 * r01 * phase * phase
    r = r01 + (t01 * t10 * (-r01) * phase * phase) / denom
    t = (t01 * t10 * phase) / denom
    return r, t


def bessel02(x):
    """Real J0 and J2. Use the direct J2 near the origin to avoid cancellation."""
    a = j0(x)
    b = 2.0 * j1(x)
    small = np.abs(x) < 0.5
    np.divide(b, x, out=b, where=~small)
    b -= a
    b[small] = jn(2, x[small])
    return a, b


def compute_farfield(er, ep, dt, dr, lam0_um=2.0, n_theta=46, theta_max_deg=45.0,
                     q_max=13.0, use_window=True, r_pad_cut=None, nfft=None):
    """
    Compute the vector m=1 Hankel-Fourier far-field spectrum d^2 U / (dOmega dw).
    Returns q, theta_deg, S_H (legacy name for psi=0, p), S_E (psi=pi/2, s),
    S_avg (azimuthal mean), S_onaxis (near field), U_ang_J and U_nf_J.
    """
    nrec, nr = er.shape
    if r_pad_cut is not None:
        nr_use = min(nr, r_pad_cut)
    else:
        nr_use = nr
    r = (np.arange(nr_use) + 0.5) * dr
    # Project (er, ep) onto ex = 0.5*(er - ep_avg) and eplus = 0.5*(er + ep_avg)
    ep_avg = 0.5 * (ep[:, :nr_use] + ep[:, 1:nr_use + 1])
    ex = 0.5 * (er[:, :nr_use] - ep_avg)
    eplus = 0.5 * (er[:, :nr_use] + ep_avg)

    if use_window:
        win = tukey(nrec, 0.15)[:, None]
        ex = ex * win
        eplus = eplus * win

    # The archived thick maps have 32768 (20 um) or 65536 (50 um)
    # transform points. Matching the bins matters at a clipped band edge.
    if nfft is None:
        nfft = max(32768, 1 << (int(nrec) - 1).bit_length())
    if nfft < nrec:
        raise ValueError("nfft would truncate the recorded pulse")
    Ex_w = np.fft.rfft(ex, n=nfft, axis=0) * dt     # V*s/m
    Ep_w = np.fft.rfft(eplus, n=nfft, axis=0) * dt  # V*s/m
    freqs = np.fft.rfftfreq(nfft, dt)               # Hz
    f0 = C0 / (lam0_um * 1e-6)
    q = freqs / f0
    mask = (q >= 0.05) & (q <= q_max)
    qw = q[mask]
    om = 2.0 * np.pi * freqs[mask]
    Ex_w = Ex_w[mask, :]
    Ep_w = Ep_w[mask, :]

    theta = np.deg2rad(np.linspace(0.0, theta_max_deg, n_theta))
    sin_t = np.sin(theta)
    cos_t = np.cos(theta)
    # Build S_H(iw, it) and S_E(iw, it) in J / (sr * (rad/s))
    nw = len(qw)
    S_H = np.zeros((nw, n_theta))
    S_E = np.zeros((nw, n_theta))
    S_avg = np.zeros((nw, n_theta))
    pref = EPS0 / (4.0 * np.pi ** 3 * C0)
    r_dr = r * dr

    for iw in range(nw):
        k0 = om[iw] / C0
        kp = k0 * sin_t[:, None]                    # (n_theta, 1)
        kr = kp * r[None, :]                        # (n_theta, nr_use)
        J0, J2 = bessel02(kr)
        # Hankel transforms (2*pi factor included)
        F0 = (2.0 * np.pi) * (J0 @ (Ex_w[iw, :] * r_dr))
        F2 = (2.0 * np.pi) * (J2 @ (Ep_w[iw, :] * r_dr))
        # Exact 2D FT at psi=0 (p-pol: E_x = F0 - F2, E_y = 0, E_z = -tan(t)*E_x)
        Ex_H = F0 - F2
        E2_H = (np.abs(Ex_H) ** 2) / np.maximum(cos_t ** 2, 1e-12)
        # Exact 2D FT at psi=pi/2 (s-pol: E_x = F0 + F2, E_y = 0, E_z = 0)
        Ex_E = F0 + F2
        E2_E = np.abs(Ex_E) ** 2
        # Exact azimuthal average over psi in [0, 2*pi):
        # <|E_x|^2 + |E_y|^2 + |k_x E_x + k_y E_y|^2/k_z^2>_psi
        # E_x = F0 - F2 cos(2psi), E_y = -F2 sin(2psi)
        # cos(psi) E_x + sin(psi) E_y = (F0 - F2) cos(psi)
        E2_avg = (np.abs(F0) ** 2 + np.abs(F2) ** 2) + 0.5 * ((sin_t / np.maximum(cos_t, 1e-6)) ** 2) * np.abs(F0 - F2) ** 2

        fac = pref * (om[iw] ** 2) * (cos_t ** 2)
        S_H[iw, :] = fac * E2_H
        S_E[iw, :] = fac * E2_E
        S_avg[iw, :] = fac * E2_avg

    # Also compute a transverse near-field energy proxy in J (from r-integrated E^2)
    # E_time = 2*pi * int dt int r dr (eps0*c/2) * 2*(|ex|^2 + |eplus|^2)
    # Note: one-sided FFT Parseval: int |E(t)|^2 dt = (1/pi) int_0^inf |E(w)|^2 dw
    # With factor 1/(2*pi) for angular freq: U_par = 2*pi * eps0 * c * (1/pi) * int_0^inf dw int r dr (|Ex_w|^2 + |Ep_w|^2)
    dw = 2.0 * np.pi * (freqs[1] - freqs[0])
    # Solid-angle integral of S_avg (up to theta_max):
    U_ang = np.trapezoid(np.trapezoid(S_avg * (2.0 * np.pi * sin_t[None, :]), theta, axis=1), om)
    # Near-field proxy over the same positive-frequency bins:
    U_nf = 2.0 * EPS0 * C0 * np.trapezoid(np.sum((np.abs(Ex_w) ** 2 + np.abs(Ep_w) ** 2) * r_dr[None, :], axis=1), om)

    # Also compute raw on-axis electric field spectrum |E_x(r=0, w)|^2
    S_onaxis = np.abs(Ex_w[:, 0]) ** 2

    return {
        "q": qw,
        "omega": om,
        "theta_deg": np.rad2deg(theta),
        "S_H": S_H,
        "S_E": S_E,
        "S_avg": S_avg,
        "S_onaxis": S_onaxis,
        "U_ang_J": float(U_ang),
        "U_nf_J": float(U_nf),
        "dw": float(dw),
        "f0": float(f0),
    }


def harmonic_summary(ff, orders=(1, 3, 5, 7, 9, 11)):
    q = ff["q"]
    om = ff["omega"]
    th = np.deg2rad(ff["theta_deg"])
    S_avg = ff["S_avg"]
    S_on = ff["S_onaxis"]
    out = {}
    # A fixed search band always has a numerical integral, even without a peak.
    for h in orders:
        m = (q >= h - 0.45) & (q <= h + 0.45)
        if not np.any(m):
            continue
        # Solid-angle integrated yield [J]
        ang_int = np.trapezoid(S_avg[m, :] * (2.0 * np.pi * np.sin(th)[None, :]), th, axis=1)
        U_h = float(np.trapezoid(ang_int, om[m]))
        # Spectral centroid in units of omega0
        q_cent = float(np.trapezoid(q[m] * ang_int, om[m]) / max(U_h, 1e-300))
        # Angular distribution integrated over harmonic band
        dUdO = np.trapezoid(S_avg[m, :], om[m], axis=0)
        dUdO_H = np.trapezoid(ff["S_H"][m, :], om[m], axis=0)
        dUdO_E = np.trapezoid(ff["S_E"][m, :], om[m], axis=0)
        # Peak and 1/e^2 divergence half-angle
        pk_idx = int(np.argmax(dUdO))
        pk = max(dUdO[pk_idx], 1e-300)
        above = np.where(dUdO >= pk * np.exp(-2.0))[0]
        th_div = float(ff["theta_deg"][above[-1]]) if len(above) > 0 else 0.0
        # RMS half-angle
        th_rms = float(np.rad2deg(np.sqrt(np.trapezoid((th ** 2) * dUdO * np.sin(th), th) /
                                          max(np.trapezoid(dUdO * np.sin(th), th), 1e-300))))
        # On-axis peak
        on_pk = float(np.max(S_on[m]))
        out[str(h)] = {
            "U_J": U_h,
            "q_centroid": q_cent,
            "theta_peak_deg": float(ff["theta_deg"][pk_idx]),
            "theta_1e2_deg": th_div,
            "theta_rms_deg": th_rms,
            "dUdO_0": float(dUdO[0]),
            "onaxis_peak": on_pk,
            "dUdO_H_peak": float(np.max(dUdO_H)),
            "dUdO_E_peak": float(np.max(dUdO_E)),
        }
    return out


def analyze_run(prefix, theta_max_deg=45.0, n_theta=46, q_max=13.0, nfft=None):
    with open(prefix + "_meta.json") as f:
        meta = json.load(f)
    erR, epR, dt, dr = read_plane(prefix + "_obsR.bin")
    erT, epT, _, _ = read_plane(prefix + "_obsT.bin")
    # Historical transform radius. The last 0.4 um is in the radial sponge.
    nr_phys = int(round((meta["Rmax_um"] - 1.6) * 1e-6 / dr))
    if nr_phys < 4 or nr_phys > erR.shape[1]:
        nr_phys = erR.shape[1]
    ffR = compute_farfield(erR, epR, dt, dr, lam0_um=meta["lam0_um"],
                           n_theta=n_theta, theta_max_deg=theta_max_deg,
                           q_max=q_max, r_pad_cut=nr_phys, nfft=nfft)
    ffT = compute_farfield(erT, epT, dt, dr, lam0_um=meta["lam0_um"],
                           n_theta=n_theta, theta_max_deg=theta_max_deg,
                           q_max=q_max, r_pad_cut=nr_phys, nfft=nfft)
    return meta, ffR, ffT, harmonic_summary(ffR), harmonic_summary(ffT)


def verify_vacuum(prefix):
    with open(prefix + "_meta.json") as f:
        meta = json.load(f)
    erR, epR, dt, dr = read_plane(prefix + "_obsR.bin")
    erT, epT, _, _ = read_plane(prefix + "_obsT.bin")
    peak_ax, jf, jb, dz, peak_r, _ = read_axial(prefix + "_axial.bin")
    w0 = meta["w0_um"] * 1e-6
    lam0 = meta["lam0_um"] * 1e-6
    zR = np.pi * w0 * w0 / lam0
    L = meta["L_um"] * 1e-6
    E0 = meta["E0_Vm"]
    z = (np.arange(len(peak_ax)) - jf) * dz
    # Paraxial Gaussian envelope on axis (valid for z in [0.5, L-0.5] um)
    m = (z >= 0.5e-6) & (z <= L - 0.5e-6)
    ex_th = E0 / np.sqrt(1.0 + (z[m] / zR) ** 2)
    rel_ax_err = np.max(np.abs(peak_ax[m] - ex_th) / ex_th)
    # Waist at z = L (peak_r at jb - 1)
    r = (np.arange(len(peak_r)) + 0.5) * dr
    wz_th = w0 * np.sqrt(1.0 + (L / zR) ** 2)
    # Fit waist from peak_r[i] where r < 2.5*wz_th
    mr = (r < 1.8 * wz_th) & (peak_r > 0.05 * peak_r[0])
    # log(peak_r) = c - r^2 / w^2
    coef = np.polyfit(r[mr] ** 2, np.log(peak_r[mr]), 1)
    wz_num = np.sqrt(-1.0 / coef[0])
    # Gouy phase at obsT = L + 0.6 um relative to z = 0
    z_obsT = L + 0.6e-6
    nfft = 1 << int(np.ceil(np.log2(erT.shape[0])) + 1)
    exT0 = 0.5 * (erT[:, 0] - 0.5 * (epT[:, 0] + epT[:, 1]))
    S = np.fft.rfft(exT0, n=nfft)
    fr = np.fft.rfftfreq(nfft, dt)
    iw0 = int(np.argmin(np.abs(fr - C0 / lam0)))
    # Expected phase of e^{+i w0 t} wave at z_obsT (pulse centered at t0 at z=0):
    # At frequency +w0, phase is -w0*t0 - k0*z + psi_G(z).
    t0 = meta.get("t0_fs", 48.0) * 1e-15
    om0 = 2.0 * np.pi * fr[iw0]
    ph_meas = np.angle(S[iw0] * np.exp(1j * om0 * (t0 + z_obsT / C0)))
    # Wrap to (-pi, pi]
    ph_meas = (ph_meas + np.pi) % (2.0 * np.pi) - np.pi
    gouy_th = np.arctan(z_obsT / zR)
    leak_E = np.max(np.abs(erR)) / E0
    print(f"[VACUUM GAUSSIAN BENCHMARK] {prefix}")
    print(f"  z_R = {zR*1e6:.3f} um, L/z_R = {L/zR:.3f}, z_obsT/z_R = {z_obsT/zR:.3f}")
    print(f"  Poynting T = {meta['T_frac']:.6f}, R_leak = {meta['R_frac']:.3e}, max|E_leak|/E0 = {leak_E:.3e}")
    print(f"  On-axis |E(z)| max rel err vs paraxial 1/sqrt(1+(z/zR)^2) on [0.5, {meta['L_um']-0.5:.1f}] um: {rel_ax_err:.4%}")
    print(f"  Beam waist w(L): num = {wz_num*1e6:.4f} um vs paraxial = {wz_th*1e6:.4f} um (rel err = {abs(wz_num-wz_th)/wz_th:.4%})")
    print(f"  Gouy phase at z_obsT={z_obsT*1e6:.2f} um: num = {ph_meas:.4f} rad vs paraxial arctan(z/zR) = {gouy_th:.4f} rad (diff = {abs(ph_meas - gouy_th):.4f} rad)")


def verify_fresnel(prefix):
    with open(prefix + "_meta.json") as f:
        meta = json.load(f)
    erR, epR, dt, dr = read_plane(prefix + "_obsR.bin")
    erT, epT, _, _ = read_plane(prefix + "_obsT.bin")
    L_m = meta["L_um"] * 1e-6
    model = meta["model"]
    # Compare on-axis R(w) and T(w) against exact Airy slab (and total power R, T)
    nfft = 1 << int(np.ceil(np.log2(erT.shape[0])) + 1)
    exR = 0.5 * (erR[:, 0] - 0.5 * (epR[:, 0] + epR[:, 1]))
    exT = 0.5 * (erT[:, 0] - 0.5 * (epT[:, 0] + epT[:, 1]))
    # Reconstruct incident on-axis pulse at z=0
    t0 = meta.get("t0_fs", 48.0 if model == "L" or meta["use_sbe"] else 85.0) * 1e-15
    sigma_t = (meta["fwhm_fs"] * 1e-15) / (2.0 * np.sqrt(np.log(2.0)))
    om0 = 2.0 * np.pi * C0 / (meta["lam0_um"] * 1e-6)
    t = np.arange(erT.shape[0]) * dt
    einc = meta["E0_Vm"] * np.exp(-0.5 * ((t - t0) / sigma_t) ** 2) * np.cos(om0 * (t - t0))
    SR = np.fft.rfft(exR, n=nfft)
    ST = np.fft.rfft(exT, n=nfft)
    SI = np.fft.rfft(einc, n=nfft)
    fr = np.fft.rfftfreq(nfft, dt)
    w_eV = fr * 2.0 * np.pi * HBAR / QE
    m = (w_eV >= 0.50) & (w_eV <= 0.74)
    r_th, t_th = airy_slab_rt(w_eV[m], L_m, model=model, T2_fs=meta["T2_fs"])
    R_num = np.abs(SR[m] / SI[m]) ** 2
    T_num = np.abs(ST[m] / SI[m]) ** 2
    R_th = np.abs(r_th) ** 2
    T_th = np.abs(t_th) ** 2
    # Integrated power R, T from exact Airy across incident spectrum
    S2 = np.abs(SI[m]) ** 2
    R_tot_th = float(np.trapezoid(R_th * S2, fr[m]) / np.trapezoid(S2, fr[m]))
    T_tot_th = float(np.trapezoid(T_th * S2, fr[m]) / np.trapezoid(S2, fr[m]))
    print(f"[LINEAR FRESNEL/AIRY BENCHMARK] {prefix} (model={model}, L={meta['L_um']:.2f} um)")
    print(f"  Power R: FDTD = {meta['R_frac']:.6f} vs exact Airy = {R_tot_th:.6f} (diff = {abs(meta['R_frac']-R_tot_th):.5f})")
    print(f"  Power T: FDTD = {meta['T_frac']:.6f} vs exact Airy = {T_tot_th:.6f} (diff = {abs(meta['T_frac']-T_tot_th):.5f})")
    print(f"  Energy R+T+Rad+AbsRem = {meta['R_frac']+meta['T_frac']+meta['Rad_frac']+meta['AbsRem_frac']:.8f}, Rad = {meta['Rad_frac']:.2e}")
    print(f"  Spectral |R(w)|^2 max abs err on [0.50,0.74] eV: {np.max(np.abs(R_num-R_th)):.5f}")
    print(f"  Spectral |T(w)|^2 max abs err on [0.50,0.74] eV: {np.max(np.abs(T_num-T_th)):.5f}")
    print(f"  At 0.62 eV: R_num={R_num[np.argmin(np.abs(w_eV[m]-0.62))]:.5f} (Airy {R_th[np.argmin(np.abs(w_eV[m]-0.62))]:.5f}), "
          f"T_num={T_num[np.argmin(np.abs(w_eV[m]-0.62))]:.5f} (Airy {T_th[np.argmin(np.abs(w_eV[m]-0.62))]:.5f})")


if __name__ == "__main__":
    mode = sys.argv[1]
    prefix = sys.argv[2]
    if mode == "vac":
        verify_vacuum(prefix)
    elif mode == "fresnel":
        verify_fresnel(prefix)
    elif mode == "hhg":
        meta, ffR, ffT, hR, hT = analyze_run(prefix)
        print(f"[HHG ANALYSIS] {prefix} L={meta['L_um']} um wall={meta['wall_s']:.2f}s rss={meta['peak_rss_mb']:.1f}MB")
        print(f"  Energy: R={meta['R_frac']:.5f} T={meta['T_frac']:.5f} Rad={meta['Rad_frac']:.2e} AbsRem={meta['AbsRem_frac']:.5f}")
        print(f"  Far field R: U_ang={ffR['U_ang_J']:.4e} U_nf={ffR['U_nf_J']:.4e} (FDTD={meta['E_R_J']:.4e})")
        print(f"  Far field T: U_ang={ffT['U_ang_J']:.4e} U_nf={ffT['U_nf_J']:.4e} (FDTD={meta['E_T_J']:.4e})")
        print("  Fixed frequency bands only. A nonzero integral does not imply a peak.")
        print("  Order |  R U_q (J)   q_c_R  th_1e2_R |  T U_q (J)   q_c_T  th_1e2_T")
        for h in ("1", "3", "5", "7", "9", "11"):
            r, t = hR.get(h, {}), hT.get(h, {})
            print(f"   H{int(h):2d}  | {r.get('U_J',0):.3e}  {r.get('q_centroid',0):5.2f}  {r.get('theta_1e2_deg',0):6.2f}d | "
                  f"{t.get('U_J',0):.3e}  {t.get('q_centroid',0):5.2f}  {t.get('theta_1e2_deg',0):6.2f}d")
