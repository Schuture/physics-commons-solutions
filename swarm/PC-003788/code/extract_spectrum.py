#!/usr/bin/env python3
"""Analyze geodesic-clock redshifts at fixed initial observer labels and frames.

shell_m2 is measured multipole power. The legacy key shell_gw_obs stores
filtered redshift power passed through a constant-amplitude free-wave template.
It is a diagnostic, without scalar subtraction or an FLRW endpoint correction.
shell_fit_res is an unweighted mean of active relative residuals. The additional
shell_fit_l2 pools residuals and signals in quadrature over the whole shell.
A good fit would still not identify the source of the signal.
"""
import struct
import numpy as np
from scipy.special import sph_harm_y

def load_sky(path):
    with open(path, "rb") as f:
        nox, noy, noz, nmu, nphi = struct.unpack("5i", f.read(20))
        L, tau_r, R = struct.unpack("3d", f.read(24))
        max_ortho, max_null, max_shoot, min_detJ = struct.unpack("4d", f.read(32))
        mus = np.fromfile(f, dtype=np.float64, count=nmu)
        wmu = np.fromfile(f, dtype=np.float64, count=nmu)
        phis = np.fromfile(f, dtype=np.float64, count=nphi)
        nobs = nox * noy * noz
        nsky = nmu * nphi
        zmap = np.fromfile(f, dtype=np.float64, count=nobs * nsky).reshape(nox, noy, noz, nmu, nphi)
        temap = np.fromfile(f, dtype=np.float64, count=nobs * nsky).reshape(nox, noy, noz, nmu, nphi)
        tr_x = np.fromfile(f, dtype=np.float64, count=nobs * 4).reshape(nox, noy, noz, 4)
        tr_u = np.fromfile(f, dtype=np.float64, count=nobs * 4).reshape(nox, noy, noz, 4)
    return {
        "nox": nox, "noy": noy, "noz": noz, "nmu": nmu, "nphi": nphi,
        "L": L, "tau_r": tau_r, "R": R,
        "stats": {"max_ortho": max_ortho, "max_null": max_null, "max_shoot": max_shoot, "min_detJ": min_detJ},
        "mus": mus, "wmu": wmu, "phis": phis,
        "z": zmap, "tau_e": temap, "tr_x": tr_x, "tr_u": tr_u,
    }

def ray_dirs(mus, phis):
    MU, PHI = np.meshgrid(mus, phis, indexing="ij")
    ST = np.sqrt(np.maximum(0.0, 1.0 - MU*MU))
    # shape (nmu, nphi, 3)
    return np.stack([ST * np.cos(PHI), ST * np.sin(PHI), MU], axis=-1)

def transfer_matrix(kR, ls, mus, wmu, phis):
    """Flat-space columns for h'_s(eta_r)/k, phase exp(i k (mu+s) chi)."""
    MU, PHI = np.meshgrid(mus, phis, indexing="ij")
    TH = np.arccos(np.clip(MU, -1.0, 1.0))
    S2 = 1.0 - MU*MU
    W = wmu[:, None] * (2.0 * np.pi / len(phis))
    M = np.zeros((len(ls), 2), dtype=np.complex128)
    for j, sgn in enumerate([+1.0, -1.0]):
        denom_p = sgn + MU
        fac_p = np.full_like(MU, kR, dtype=complex)
        np.divide(np.exp(1j*denom_p*kR) - 1., 1j*denom_p,
                  out=fac_p, where=np.abs(denom_p) >= 1.e-10)
        Z_unit = 0.5 * S2 * np.cos(2.0 * PHI) * fac_p
        for il, l in enumerate(ls):
            Y = sph_harm_y(l, 2, TH, PHI)
            M[il, j] = np.sum(W * np.conj(Y) * Z_unit)
    return M

def analyze_sky(sky_path, a_eff=None, H_eff=None, L_com=None, ls=(3,4,5,6), use_div_z=True):
    return analyze_arrays(load_sky(sky_path), a_eff, H_eff, L_com, ls, use_div_z)


def analyze_arrays(sk, a_eff=None, H_eff=None, L_com=None, ls=(3,4,5,6), use_div_z=True,
                   all_m=True):
    """Fit the original template. all_m=False skips only the unused shell_all_l."""
    nox, noy, noz = sk["nox"], sk["noy"], sk["noz"]
    nmu, nphi = sk["nmu"], sk["nphi"]
    L, R, tau_r = sk["L"], sk["R"], sk["tau_r"]
    mus, wmu, phis = sk["mus"], sk["wmu"], sk["phis"]
    W = wmu[:, None] * (2.0 * np.pi / nphi)
    dirs = ray_dirs(mus, phis)  # (nmu, nphi, 3)

    # Monopole over the observer tags and the sphere. The defaults are proxies.
    z_all = sk["z"]
    z_mono = float(np.sum(np.mean(z_all, axis=(0,1,2)) * W) / (4.0 * np.pi))
    if H_eff is None:
        H_eff = np.log(1.0 + z_mono) / R if (1.0 + z_mono) > 0 else 0.0
    if a_eff is None:
        a_eff = 1.0
    if L_com is None:
        # Subhorizon fallback: R / a_eff
        L_com = R / a_eff

    # Removing a common monopole leaves direction-dependent endpoint shifts.
    z_work = (z_all - z_mono) / (1.0 + z_mono) if use_div_z else z_all
    z_var_tot = float(np.sum(np.mean(z_work**2, axis=(0,1,2)) * W) / (4.0 * np.pi))

    # FFT over fixed initial tags. Relabeling the points changes this FFT.
    Zk = np.fft.fftn(z_work, axes=(0,1,2)) / (nox * noy * noz)
    kx = 2.0 * np.pi * np.fft.fftfreq(nox, d=L/nox)
    ky = 2.0 * np.pi * np.fft.fftfreq(noy, d=L/noy)
    kz = np.array([0.0]) if noz == 1 else 2.0 * np.pi * np.fft.fftfreq(noz, d=L/noz)
    k0 = 2.0 * np.pi / L

    # Quadrature estimates of angular multipoles, summed over Fourier shells.
    shell_m2 = {}    # sum |a_{l, +-2}|^2
    template_power = {}  # historical output key shell_gw_obs
    shell_res = {}   # per-polarization relative residuals above the global cut
    shell_squared_error = {}
    shell_cond = {}
    shell_signal = {}
    shell_all = {l: {} for l in range(7)} if all_m else {}
    matrices = {}

    b_norms = []
    mode_cache = []
    for ix in range(nox):
        for iy in range(noy):
            for iz in range(noz):
                if ix == 0 and iy == 0 and iz == 0:
                    continue
                if (nox % 2 == 0 and ix == nox//2) or (noy % 2 == 0 and iy == noy//2) or (noz > 1 and noz % 2 == 0 and iz == noz//2):
                    continue
                kv = np.array([kx[ix], ky[iy], kz[iz]])
                kmag = np.linalg.norm(kv)
                m_bin = int(round(kmag / k0))
                if m_bin < 1 or m_bin > min(nox//2 - 1, 6):
                    continue
                khat = kv / kmag
                if abs(khat[2]) < 0.9:
                    e1 = np.cross(np.array([0.0, 0.0, 1.0]), khat)
                    e1 /= np.linalg.norm(e1)
                else:
                    e1 = np.cross(np.array([1.0, 0.0, 0.0]), khat)
                    e1 /= np.linalg.norm(e1)
                e2 = np.cross(khat, e1)
                mu_k = np.clip(dirs @ khat, -1.0, 1.0)
                th_k = np.arccos(mu_k)
                ph_k = np.arctan2(dirs @ e2, dirs @ e1)
                z_k = Zk[ix, iy, iz]

                for l in shell_all:
                    cl = 0.0
                    for m in range(-l, l+1):
                        Y = sph_harm_y(l, m, th_k, ph_k)
                        alm = np.sum(W * np.conj(Y) * z_k)
                        cl += abs(alm)**2
                    shell_all[l][m_bin] = shell_all[l].get(m_bin, 0.0) + float(cl)

                ap2 = np.array([np.sum(W * np.conj(sph_harm_y(l,  2, th_k, ph_k)) * z_k) for l in ls])
                am2 = np.array([np.sum(W * np.conj(sph_harm_y(l, -2, th_k, ph_k)) * z_k) for l in ls])
                b_plus  = 0.5 * (ap2 + am2)
                # e_cross gives sin(2 phi). Reversing this convention changes
                # an overall sign but leaves every reported power/residual unchanged.
                b_cross = (am2 - ap2) / (2.0j)
                p_m2 = float(np.sum(np.abs(ap2)**2 + np.abs(am2)**2))
                shell_m2[m_bin] = shell_m2.get(m_bin, 0.0) + p_m2

                # Flat, two-branch free wave. This transfer omits both the
                # fixed-affine endpoint shift in FLRW and any driving source.
                if kmag not in matrices:
                    matrices[kmag] = transfer_matrix(kmag * L_com, ls, mus, wmu, phis)
                M = matrices[kmag]
                sol_p, _, _, _ = np.linalg.lstsq(M, b_plus, rcond=None)
                sol_x, _, _, _ = np.linalg.lstsq(M, b_cross, rcond=None)
                bpn = float(np.linalg.norm(b_plus)); bxn = float(np.linalg.norm(b_cross))
                b_norms.append(max(bpn, bxn))
                res_p = float(np.linalg.norm(M @ sol_p - b_plus) / (bpn + 1e-30))
                res_x = float(np.linalg.norm(M @ sol_x - b_cross) / (bxn + 1e-30))
                hdot_p = (sol_p[0] + sol_p[1]) * kmag / a_eff
                hdot_x = (sol_x[0] + sol_x[1]) * kmag / a_eff
                pwr_hdot = 2.0 * (abs(hdot_p)**2 + abs(hdot_x)**2)
                om_mode = pwr_hdot / (12.0 * H_eff**2) if H_eff != 0 else 0.0
                template_power[m_bin] = template_power.get(m_bin, 0.0) + float(om_mode)
                shell_cond[m_bin] = max(shell_cond.get(m_bin, 0.0), float(np.linalg.cond(M)))
                error2 = np.linalg.norm(M @ sol_p - b_plus)**2 + np.linalg.norm(M @ sol_x - b_cross)**2
                shell_squared_error[m_bin] = shell_squared_error.get(m_bin, 0.) + float(error2)
                shell_signal[m_bin] = shell_signal.get(m_bin, 0.) + bpn*bpn + bxn*bxn
                mode_cache.append((m_bin, bpn, bxn, res_p, res_x))

    bmax = max(b_norms) if b_norms else 0.0
    for m_bin, bpn, bxn, res_p, res_x in mode_cache:
        if bpn > 1e-6 * bmax:
            shell_res.setdefault(m_bin, []).append(res_p)
        if bxn > 1e-6 * bmax:
            shell_res.setdefault(m_bin, []).append(res_x)

    shell_res_mean = {m: float(np.mean(v)) for m, v in shell_res.items()}
    for m,p in shell_m2.items():
        # Sum over both angular signs is twice the polarization norm squared.
        np.testing.assert_allclose(p, 2*shell_signal[m], rtol=1.e-12, atol=0.)
    return {
        "tau_r": tau_r, "R": R, "L": L, "L_com": L_com, "a_eff": a_eff, "H_eff": H_eff,
        "z_mono": z_mono, "z_var_tot": z_var_tot,
        "stats": sk["stats"],
        "shell_m2": shell_m2,
        "shell_gw_obs": template_power,
        "template_description": "Fixed-amplitude free-wave fit to filtered redshift, no wave isolation",
        "shell_fit_l2": {m: float(np.sqrt(shell_squared_error[m]/p)) for m,p in shell_signal.items() if p > 0},
        "shell_fit_count": {m: len(v) for m, v in shell_res.items()},
        "shell_condition_max": shell_cond,
        "shell_fit_res": shell_res_mean,
        "shell_all_l": shell_all,
    }

if __name__ == "__main__":
    import sys, json
    res = analyze_sky(sys.argv[1])
    print(json.dumps(res, indent=2))
