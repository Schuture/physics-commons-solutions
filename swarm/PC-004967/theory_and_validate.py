#!/usr/bin/env python3
"""Analytical non-interacting trap reference & discrete Eshelby kernel diagnostics."""
import json
import math
import numpy as np
from scipy import integrate, optimize


def kernel_diagnostics(L=64, n_ori=36):
    # Scalar ob_sample kernel (matches tep_sim.cpp)
    Lf = 2 * L
    kf = np.fft.fftfreq(Lf) * 2 * np.pi
    KFX, KFY = np.meshgrid(kf, kf)
    stats = {}
    for psi_label, psi in [("psi0", 0.0), ("psi0.3", 0.3), ("psi_pi4", np.pi / 4)]:
        cp, sp = np.cos(psi), np.sin(psi)
        qxp = cp * KFX + sp * KFY
        qyp = -sp * KFX + cp * KFY
        c1 = 1 - np.cos(qxp)
        c2 = 1 - np.cos(qyp)
        d = c1 + c2
        fs = np.where(d > 0, -4 * c1 * c2 / (d * d), 0.0)
        gsf = np.fft.ifft2(fs).real
        G = gsf[0::2, 0::2].copy()
        norm = -G[0, 0]
        G /= norm
        corr = G.sum() / (L * L - 1)
        G[1:] -= corr
        G[0, 1:] -= corr
        # Wait: exact uniform shift on all i != 0
        G = gsf[0::2, 0::2].copy() / (-gsf[0, 0])
        s = G.sum()
        G -= s / (L * L - 1)
        G[0, 0] = -1.0
        # Recompute exact shift
        G = gsf[0::2, 0::2].copy() / (-gsf[0, 0])
        s = G.sum()
        flat = G.ravel()
        flat[1:] -= s / (L * L - 1)
        flat[0] = -1.0
        stats[f"scalar_{psi_label}"] = {
            "G0": float(flat[0]),
            "sum": float(flat.sum()),
            "sumG2_offsite": float(np.sum(flat[1:] ** 2)),
            "max_abs_offsite": float(np.max(np.abs(flat[1:]))),
        }

    # Tensor continuum-q projector eigenvalues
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
    stats["tensor_cont_q"] = {
        "eig_min": float(l1.min()),
        "eig_max": float(l2.max()),
        "Gxxxx_0": float(np.fft.ifft2(f1).real[0, 0]),
        "Gxyxy_0": float(np.fft.ifft2(f2).real[0, 0]),
        "Gxxxy_0": float(np.fft.ifft2(f3).real[0, 0]),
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
        # Average over uniform dipole orientation psi: <sin^2(2(th-psi))> = 1/2
        # u^2 = (cu^2 / r^2) * sin^2 -> average = 0.5 * cu^2 / r^2
        var = 0.5 * (cu ** 2) * np.sum(1.0 / R2[nz]) / (Lv * Lv)
        el_vars[str(Lv)] = float(var)
    stats["el_var_per_ds2_by_L"] = el_vars
    return stats


def pure_trunc_gauss_trap(s, T, mu=0.0, lo=0.0):
    """Exact non-interacting annealed truncated-Gaussian trap model observables:
    rho(E) propto exp(-(E-mu)^2 / (2 s^2)) for E >= lo.
    Returns tau_alpha, beta_10_90, D_onsite_tau, D_hop_tau_uncorr, E_eq_mean, tau_mean.
    """
    # Compute shifted equilibrium Gaussian center: mu_eq = mu + s^2 / T
    mu_eq = mu + (s * s) / T
    # Log-safe integration using shifted variable u = (E - mu_eq) / s
    u_lo = (lo - mu_eq) / s
    # Truncated normal normalization Z = Phi(-u_lo) = 0.5 * erfc(u_lo / sqrt(2))
    # For large negative u_lo, Z ~ 1; integrate on [max(u_lo, -10), 10]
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

    # Find tau_alpha where P = 1/e
    target = math.exp(-1.0)
    lt_ctr = mu_eq / T
    lt_alpha = optimize.brentq(lambda lt: P_of_lnt(lt) - target, lt_ctr - 15 * s / T - 5, lt_ctr + 5 * s / T + 5)
    tau_alpha = math.exp(lt_alpha)

    # Compute P(t) grid and fit KWW exp(-(t/tau_alpha)^beta) on [0.10, 0.90]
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

    # Mean waiting time <tau> = int_0^inf P_eq(E) e^{E/T} dE = Z(mu + s^2/T) / Z(mu) ...
    # Shift back cleanly: <tau> = E_rho[e^{E/T}], E_eq[e^{E/T}] = E_rho[e^{2E/T}] / E_rho[e^{E/T}]
    def log_mgf(k):
        # log int_lo^inf exp(-(E-mu)^2/(2s^2) + k E) dE (up to common constant)
        c = mu + k * s * s
        ul = (lo - c) / s
        aa = max(ul, -12.0)
        val, _ = integrate.quad(lambda u: math.exp(-0.5 * u * u), aa, 12.0)
        # If ul < -12, tail is tiny; if ul > 12, use asymptotic Mills ratio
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
    # Equilibrium exists iff T > Ebar (Bouchaud glass transition T_g = Ebar!)
    if T <= Ebar:
        return {"T": T, "Ebar": Ebar, "note": "non-normalizable (T <= Ebar glass phase)"}
    # rho_eq(E) = (1/Ebar - 1/T) exp(-E*(1/Ebar - 1/T))
    # => exact stretched/power-law decay with alpha_B = 1 - Ebar/T
    gam = 1.0 - Ebar / T  # effective rate exponent
    def P_of_lnt(lt):
        def ig(E):
            arg = lt - E / T
            if arg > 50:
                return 0.0
            return gam / Ebar * math.exp(-E * gam / Ebar - math.exp(arg))
        val, _ = integrate.quad(ig, 0, np.inf, limit=200)
        return val
    # Exact <tau> = int (1/Ebar) e^{-E(1/Ebar - 1/T)} dE = T / (T - Ebar)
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
    print("\n=== PURE TRUNCATED GAUSSIAN TRAP (mu=0, s=0.8) ===")
    for T in [0.60, 0.40, 0.28, 0.20, 0.14]:
        print(json.dumps(pure_trunc_gauss_trap(0.8, T)))
    print("\n=== PURE EXPONENTIAL TRAP (Ebar=0.3) ===")
    for T in [0.60, 0.45, 0.36, 0.32]:
        print(json.dumps(pure_exp_trap(0.3, T)))
