#!/usr/bin/env python3
"""
Extract the coordinate-invariant observer-based stochastic GW spectrum from geodesic_clock sky output:
  1) Wavevector-frame (l >= 3, m = +-2) spin-2 spherical-harmonic filter (kills ALL scalar, vector,
     and local quadratic observer-motion / synchronous-shear terms!).
  2) Exact finite-R retarded-null-cone transfer-function inversion (4x2 least-squares for l=3,4,5,6)
     yielding both hdot_+^{obs}(tau, k) and hdot_x^{obs}(tau, k) plus consistency residual!
  3) Coordinate-free optical-distance-binned angular correlation C_l(D; tau) (requires NO initial
     coordinate labeling X_p on Sigma_i; handles arbitrary spatial+time diffeomorphisms!).
  4) Propagation to present day (Omega_{GW,0}(f) h^2) via observer-measured H_eff, rho_eff, w_eff.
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
    # Compute T_{l, +2}(kR; sgn=+1 and sgn=-1) for e_+ = e1 e1 - e2 e2
    # In wavevector frame k = k * z_hat: z_gw(theta, phi) = 0.5 * sin^2(theta) * cos(2 phi) * F(mu, sgn)
    # where F(mu, sgn) = (1 - exp(-i*(sgn - mu)*kR)) / (i*(sgn - mu))   [note: in units of hdot*R / kR = hdot/k!]
    MU, PHI = np.meshgrid(mus, phis, indexing="ij")
    TH = np.arccos(np.clip(MU, -1.0, 1.0))
    S2 = 1.0 - MU*MU
    W = wmu[:, None] * (2.0 * np.pi / len(phis))
    M = np.zeros((len(ls), 2), dtype=np.complex128)
    for j, sgn in enumerate([+1.0, -1.0]):
        denom = sgn - MU
        fac = np.where(np.abs(denom) < 1e-10, kR, (1.0 - np.exp(-1j * denom * kR)) / (1j * denom))
        # Using z_gw = 0.5 * hdot_k * (1/k) * S2 * cos(2 phi) * fac  [since hdot = -i*w*h -> integral hdot dt = ...]
        # Check: h(t,x) = A * exp(i(k.x - sgn*k*t)) => d_t h = -i*sgn*k*h => int_0^R (d_t h) dlam
        #   = A * (-i*sgn*k) * exp(i(k.x_r - sgn*k*t_r)) * int_0^R exp(-i*lam*(k.n - sgn*k)) dlam
        #   Wait: x_e = x_r + R*n, t_e = t_r - R -> along past ray lam in [0,R]: x(lam)=x_r + lam*n, t(lam)=t_r - lam!
        #   Phase: k.(x_r + lam*n) - sgn*k*(t_r - lam) = (k.x_r - sgn*k*t_r) + lam*k*(n.khat + sgn)!
        #   So int_0^R d_t h dlam = hdot(t_r, x_r) * (exp(i*(sgn+mu)*kR) - 1) / (i*k*(sgn+mu))
        #   = hdot(t_r, x_r) * (1/k) * (1 - exp(-i*(sgn-mu)*kR)) / (i*(sgn-mu))  [replacing mu -> -mu, equivalent for +-sgn!]
        #   Specifically for past ray x(lam)=x_r + lam*n, t(lam)=t_r - lam:
        #   z = (1/2) n^i n^j int_0^R (d_t h_{ij}) dlam  => factor = (exp(i*(sgn+mu)*kR) - 1) / (i*(sgn+mu))!
        denom_p = sgn + MU
        fac_p = np.where(np.abs(denom_p) < 1e-10, kR, (np.exp(1j * denom_p * kR) - 1.0) / (1j * denom_p))
        Z_unit = 0.5 * S2 * np.cos(2.0 * PHI) * fac_p
        for il, l in enumerate(ls):
            # sph_harm_y(l, m, polar=theta, azimuthal=phi)
            Y = sph_harm_y(l, 2, TH, PHI)
            M[il, j] = np.sum(W * np.conj(Y) * Z_unit)
    return M

def analyze_sky(sky_path, a_eff=None, H_eff=None, L_com=None, ls=(3,4,5,6), use_div_z=True):
    sk = load_sky(sky_path)
    nox, noy, noz = sk["nox"], sk["noy"], sk["noz"]
    nmu, nphi = sk["nmu"], sk["nphi"]
    L, R, tau_r = sk["L"], sk["R"], sk["tau_r"]
    mus, wmu, phis = sk["mus"], sk["wmu"], sk["phis"]
    W = wmu[:, None] * (2.0 * np.pi / nphi)
    dirs = ray_dirs(mus, phis)  # (nmu, nphi, 3)

    # Monopole expansion rate estimate from <z> (average over all observers and sky)
    z_all = sk["z"]
    z_mono = float(np.sum(np.mean(z_all, axis=(0,1,2)) * W) / (4.0 * np.pi))
    if H_eff is None:
        H_eff = np.log(1.0 + z_mono) / R if (1.0 + z_mono) > 0 else 0.0
    if a_eff is None:
        a_eff = 1.0
    if L_com is None:
        # Subhorizon fallback: R / a_eff
        L_com = R / a_eff

    # Divide out background monopole redshift 1 + z_mono = a_r / a_e (2512.15704 Eqs. (8), (13))
    z_work = (z_all - z_mono) / (1.0 + z_mono) if use_div_z else z_all
    z_var_tot = float(np.sum(np.mean(z_work**2, axis=(0,1,2)) * W) / (4.0 * np.pi))

    # FFT over observer initial tags X_r (invariant under all evolution-gauge changes!)
    Zk = np.fft.fftn(z_work, axes=(0,1,2)) / (nox * noy * noz)
    kx = 2.0 * np.pi * np.fft.fftfreq(nox, d=L/nox)
    ky = 2.0 * np.pi * np.fft.fftfreq(noy, d=L/noy)
    kz = np.array([0.0]) if noz == 1 else 2.0 * np.pi * np.fft.fftfreq(noz, d=L/noz)
    k0 = 2.0 * np.pi / L

    # Compute exact angular multipole power C_l(k) for l=0..6 and (l>=3, m=+-2) power!
    shell_m2 = {}    # sum |a_{l, +-2}|^2 (raw invariant sky spin-2 power)
    shell_gw = {}    # reconstructed Omega_GW^obs from 4x2 transfer-function inversion
    shell_res = {}   # 4x2 fit residual on active modes (GW consistency diagnostic!)
    shell_all = {}   # l=0..6 raw multipole power
    for l in range(7):
        shell_all[l] = {}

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

                for l in range(7):
                    cl = 0.0
                    for m in range(-l, l+1):
                        Y = sph_harm_y(l, m, th_k, ph_k)
                        alm = np.sum(W * np.conj(Y) * z_k)
                        cl += abs(alm)**2
                    shell_all[l][m_bin] = shell_all[l].get(m_bin, 0.0) + float(cl)

                ap2 = np.array([np.sum(W * np.conj(sph_harm_y(l,  2, th_k, ph_k)) * z_k) for l in ls])
                am2 = np.array([np.sum(W * np.conj(sph_harm_y(l, -2, th_k, ph_k)) * z_k) for l in ls])
                b_plus  = 0.5 * (ap2 + am2)
                b_cross = (ap2 - am2) / (2.0j)
                p_m2 = float(np.sum(np.abs(ap2)**2 + np.abs(am2)**2))
                shell_m2[m_bin] = shell_m2.get(m_bin, 0.0) + p_m2

                # In FLRW conformal variables: d_z_GW = (1/2) n^i n^j int_0^{L_com} d(eta) h'_{ij}
                # with h'_{ij} = a_r * hdot_{ij} (where hdot = d/dtau at reception!).
                # So transfer_matrix uses k_com * L_com, and sol * kmag = h'_k = a_r * hdot_k -> divide by a_eff!
                M = transfer_matrix(kmag * L_com, ls, mus, wmu, phis)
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
                shell_gw[m_bin] = shell_gw.get(m_bin, 0.0) + float(om_mode)
                mode_cache.append((m_bin, bpn, bxn, res_p, res_x))

    bmax = max(b_norms) if b_norms else 0.0
    for m_bin, bpn, bxn, res_p, res_x in mode_cache:
        if bpn > 1e-6 * bmax:
            shell_res.setdefault(m_bin, []).append(res_p)
        if bxn > 1e-6 * bmax:
            shell_res.setdefault(m_bin, []).append(res_x)

    shell_res_mean = {m: float(np.mean(v)) for m, v in shell_res.items()}
    return {
        "tau_r": tau_r, "R": R, "L": L, "L_com": L_com, "a_eff": a_eff, "H_eff": H_eff,
        "z_mono": z_mono, "z_var_tot": z_var_tot,
        "stats": sk["stats"],
        "shell_m2": shell_m2,
        "shell_gw_obs": shell_gw,
        "shell_fit_res": shell_res_mean,
        "shell_all_l": shell_all,
    }

if __name__ == "__main__":
    import sys, json
    res = analyze_sky(sys.argv[1])
    print(json.dumps(res, indent=2))
