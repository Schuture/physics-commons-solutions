#!/usr/bin/env python3
"""Analytical non-interacting trap reference, variance-balance threshold, & discrete Eshelby kernel diagnostics."""
import json
import math
import numpy as np
from scipy import integrate, optimize


def build_scalar_kernel_2d(L, psi, mode):
    Lf = 2 * L
    kf = np.fft.fftfreq(Lf) * 2 * np.pi
    KFX, KFY = np.meshgrid(kf, kf)
    cp, sp = math.cos(psi), math.sin(psi)
    if mode == "unrot_lxL":
        k = np.fft.fftfreq(L) * 2 * np.pi
        KX, KY = np.meshgrid(k, k)
        c1 = 1.0 - np.cos(KX)
        c2 = 1.0 - np.cos(KY)
        d = c1 + c2
        fl = np.zeros_like(d)
        nz = d > 1e-30
        fl[nz] = -4.0 * c1[nz] * c2[nz] / (d[nz] * d[nz])
        G = np.fft.ifft2(fl).real
    else:
        qxp = cp * KFX + sp * KFY
        qyp = -sp * KFX + cp * KFY
        c1 = 1.0 - np.cos(qxp)
        c2 = 1.0 - np.cos(qyp)
        d = c1 + c2
        fs = np.zeros_like(d)
        nz = d > 1e-30
        fs[nz] = -4.0 * c1[nz] * c2[nz] / (d[nz] * d[nz])
        if mode == "ob_avg":
            gsf = np.fft.ifft2(fs).real
            G = 0.25 * (gsf[0::2, 0::2] + gsf[0::2, 1::2] + gsf[1::2, 0::2] + gsf[1::2, 1::2])
        elif mode == "ob_sample":
            gsf = np.fft.ifft2(fs).real
            G = gsf[0::2, 0::2].copy()
        elif mode == "ob_sym":
            ph = np.cos(0.5 * KFX) * np.cos(0.5 * KFY)
            gsf = np.fft.ifft2(fs * ph).real
            G = gsf[0::2, 0::2].copy()
        else:
            raise ValueError(mode)
    raw_G0 = float(G[0, 0])
    G = G / (-G[0, 0])
    s = float(G.sum())
    flat = G.ravel()
    flat[1:] -= s / (L * L - 1)
    flat[0] = -1.0
    return flat.reshape(L, L), raw_G0


def kernel_diagnostics(L=64, n_ori=36):
    stats = {}
    for mode in ["ob_avg", "ob_sym", "ob_sample", "unrot_lxL"]:
        s2s = []
        max_offs = []
        raw_g0s = []
        max_sums = 0.0
        max_asyms = 0.0
        by_psi = {}
        for o in range(n_ori):
            psi = (0.5 * math.pi) * o / n_ori
            G, raw_g0 = build_scalar_kernel_2d(L, psi, mode)
            flat = G.ravel()
            s2 = float(np.sum(flat[1:] ** 2))
            mo = float(np.max(np.abs(flat[1:])))
            s2s.append(s2)
            max_offs.append(mo)
            raw_g0s.append(raw_g0)
            max_sums = max(max_sums, abs(float(flat.sum())))
            Ginv = np.roll(np.roll(G[::-1, ::-1], 1, axis=0), 1, axis=1)
            max_asyms = max(max_asyms, float(np.max(np.abs(G - Ginv))))
            if o in (0, 7, 18):
                by_psi[f"o{o}_psi{psi:.3f}"] = {
                    "G0": float(flat[0]),
                    "raw_G0": raw_g0,
                    "sum": float(flat.sum()),
                    "sumG2_offsite": s2,
                    "max_abs_offsite": mo,
                }
        mean_s2 = float(np.mean(s2s))
        stats[f"scalar_{mode}"] = {
            "G0": -1.0,
            "max_abs_sum": max_sums,
            "raw_G0_range": [float(min(raw_g0s)), float(max(raw_g0s))],
            "sumG2_offsite_min": float(min(s2s)),
            "sumG2_offsite_max": float(max(s2s)),
            "sumG2_offsite_mean": mean_s2,
            "max_abs_offsite_range": [float(min(max_offs)), float(max(max_offs))],
            "max_inversion_asym": max_asyms,
            "mf_fluidization_z0c": float(1.0 / (1.0 + mean_s2)),
            "samples": by_psi,
        }

    # Tensor continuum-q projector eigenvalues (Tahaei et al. PRX 2023 Eqs. A4-A6)
    k = np.fft.fftfreq(L) * 2 * np.pi
    KX, KY = np.meshgrid(k, k)
    q2 = KX ** 2 + KY ** 2
    q4 = np.where(q2 > 0, q2 * q2, 1.0)
    diff = KX ** 2 - KY ** 2
    f1 = np.where(q2 > 0, -(diff ** 2) / q4, 0.0)
    f2 = np.where(q2 > 0, -4 * KX ** 2 * KY ** 2 / q4, 0.0)
    f3 = np.where(q2 > 0, -2 * KX * KY * diff / q4, 0.0)
    tr = f1 + f2
    det = f1 * f2 - f3 * f3
    l1 = 0.5 * (tr - np.sqrt(np.maximum(0.0, tr * tr - 4 * det)))
    l2 = 0.5 * (tr + np.sqrt(np.maximum(0.0, tr * tr - 4 * det)))
    G1 = np.fft.ifft2(f1).real
    G2 = np.fft.ifft2(f2).real
    G3 = np.fft.ifft2(f3).real
    off_tot = 0.5 * ((np.sum(G1 ** 2) - G1[0, 0] ** 2 + np.sum(G3 ** 2)) +
                     (np.sum(G2 ** 2) - G2[0, 0] ** 2 + np.sum(G3 ** 2)))
    self_sq = 0.5 * (G1[0, 0] ** 2 + G2[0, 0] ** 2)
    stats["tensor_cont_q"] = {
        "eig_min": float(l1.min()),
        "eig_max": float(l2.max()),
        "Gxxxx_0": float(G1[0, 0]),
        "Gxyxy_0": float(G2[0, 0]),
        "Gxxxy_0": float(G3[0, 0]),
        "proj_sumG2_over_self2": float(0.5 * off_tot / self_sq),
    }

    # Elastic displacement variance scaling with L: sum_{r!=0} u^2 / N ~ ln(L)
    el_vars = {}
    cu = 1.0 / np.pi
    for Lv in [32, 64, 128, 256]:
        idx = np.arange(Lv)
        d = np.where(idx <= Lv // 2, idx, idx - Lv)
        DX, DY = np.meshgrid(d, d)
        R2 = (DX ** 2 + DY ** 2).astype(float)
        nz = R2 > 0
        var = 0.5 * (cu ** 2) * np.sum(1.0 / R2[nz]) / (Lv * Lv)
        el_vars[str(Lv)] = float(var)
    stats["el_var_per_ds2_by_L"] = el_vars
    return stats


def pure_trunc_gauss_trap(s, T, mu=0.0, lo=0.0):
    """Exact non-interacting annealed truncated-Gaussian trap model observables."""
    mu_eq = mu + (s * s) / T
    u_lo = (lo - mu_eq) / s
    a = max(u_lo, -12.0)
    b = 12.0
    Z_eq, _ = integrate.quad(lambda u: math.exp(-0.5 * u * u) / math.sqrt(2 * math.pi), a, b)

    def P_of_lnt(lt):
        def ig(u):
            E = mu_eq + s * u
            arg = lt - E / T
            if arg > 50:
                return 0.0
            return math.exp(-0.5 * u * u - math.exp(arg)) / math.sqrt(2 * math.pi) / Z_eq
        val, _ = integrate.quad(ig, a, b, epsabs=1e-10, epsrel=1e-9, limit=200)
        return val

    target = math.exp(-1.0)
    lt_ctr = mu_eq / T
    lt_alpha = optimize.brentq(lambda lt: P_of_lnt(lt) - target, lt_ctr - 15 * s / T - 5, lt_ctr + 5 * s / T + 5)
    tau_alpha = math.exp(lt_alpha)

    lts = np.linspace(lt_alpha - 6 * max(1.0, s / T), lt_alpha + 4 * max(1.0, s / T), 200)
    Ps = np.array([P_of_lnt(lt) for lt in lts])
    sel = (Ps >= 0.10) & (Ps <= 0.90)
    xs = lts[sel] - lt_alpha
    ps = Ps[sel]
    res = optimize.minimize_scalar(
        lambda beta: np.sum((ps - np.exp(-np.exp(beta * xs))) ** 2),
        bounds=(0.05, 1.5), method="bounded"
    )
    beta = float(res.x)
    rmse = float(np.sqrt(np.mean((ps - np.exp(-np.exp(beta * xs))) ** 2)))

    def log_mgf(k):
        c = mu + k * s * s
        ul = (lo - c) / s
        aa = max(ul, -12.0)
        val, _ = integrate.quad(lambda u: math.exp(-0.5 * u * u), aa, 12.0)
        if ul > 10.0:
            log_val = -0.5 * ul * ul - math.log(ul)
        else:
            log_val = math.log(val)
        return (k * mu + 0.5 * k * k * s * s) + log_val

    ln_tau_mean = log_mgf(1.0 / T) - log_mgf(0.0)
    ln_tau_res_mean = log_mgf(2.0 / T) - log_mgf(1.0 / T)
    D_onsite_tau = 0.25 * math.exp(lt_alpha - ln_tau_mean)
    D_hop_naive_tau = 0.25 * math.exp(lt_alpha - ln_tau_res_mean)
    E_eq_mean, _ = integrate.quad(lambda u: (mu_eq + s * u) * math.exp(-0.5 * u * u) / math.sqrt(2 * math.pi) / Z_eq, a, b)

    return {
        "T": T, "s": s, "mu": mu,
        "tau_alpha": tau_alpha,
        "tau_mean": math.exp(ln_tau_mean),
        "beta_10_90": beta,
        "rmse_10_90": rmse,
        "D_onsite_tau": D_onsite_tau,
        "D_hop_res_bound_tau": D_hop_naive_tau,
        "E_eq_mean": E_eq_mean,
    }


def pure_exp_trap(Ebar, T):
    """Exact non-interacting annealed exponential trap model: rho(E) = (1/Ebar) exp(-E/Ebar)."""
    if T <= Ebar:
        return {"T": T, "Ebar": Ebar, "note": "non-normalizable (T <= Ebar glass phase)"}
    gam = 1.0 - Ebar / T

    def P_of_lnt(lt):
        def ig(E):
            arg = lt - E / T
            if arg > 50:
                return 0.0
            return gam / Ebar * math.exp(-E * gam / Ebar - math.exp(arg))
        val, _ = integrate.quad(ig, 0, np.inf, limit=200)
        return val

    tau_mean = T / (T - Ebar)
    lt_alpha = optimize.brentq(lambda lt: P_of_lnt(lt) - math.exp(-1.0), -10, 30)
    tau_alpha = math.exp(lt_alpha)
    lts = np.linspace(lt_alpha - 10, lt_alpha + 6, 200)
    Ps = np.array([P_of_lnt(lt) for lt in lts])
    sel = (Ps >= 0.10) & (Ps <= 0.90)
    xs, ps = lts[sel] - lt_alpha, Ps[sel]
    res = optimize.minimize_scalar(lambda b: np.sum((ps - np.exp(-np.exp(b * xs))) ** 2), bounds=(0.05, 1.5), method="bounded")
    return {
        "T": T, "Ebar": Ebar, "tau_alpha": tau_alpha, "tau_mean": tau_mean,
        "beta_10_90": float(res.x), "D_onsite_tau": 0.25 * tau_alpha / tau_mean,
    }


if __name__ == "__main__":
    print("=== KERNEL DIAGNOSTICS ===")
    print(json.dumps(kernel_diagnostics(64), indent=2))
    print("\n=== PURE TRUNCATED GAUSSIAN TRAP (mu=0, s=0.4) ===")
    for T in [0.25, 0.16, 0.11, 0.08, 0.06, 0.05]:
        print(json.dumps(pure_trunc_gauss_trap(0.4, T)))
    print("\n=== PURE EXPONENTIAL TRAP (Ebar=0.3) ===")
    for T in [0.60, 0.45, 0.36, 0.32]:
        print(json.dumps(pure_exp_trap(0.3, T)))
