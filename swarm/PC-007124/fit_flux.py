import sys, os
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

def fit_run(prefix, m_lo=4, m_hi=None):
    hm = pd.read_csv(prefix + "_hermite.csv")
    m = hm["m"].values.astype(float)
    Em = hm["Em"].values
    Gm = hm["Gamma_norm"].values
    Dpar = hm["Dpar_m_norm"].values
    Dperp = hm["Dperp_m_norm"].values
    M = int(m[-1])
    if m_hi is None:
        # Stop well before collisional cutoff (where cumulative Dpar > 2% of total Dpar)
        mask3 = m >= 3
        tot_dp = np.sum(Dpar[mask3])
        if tot_dp > 0:
            cdf = np.cumsum(Dpar[mask3]) / tot_dp
            idx_2 = np.searchsorted(cdf, 0.02)
            m_cut_on = int(m[mask3][idx_2])
            m_hi = max(m_lo + 4, min(m_cut_on - 2, M - 4))
        else:
            m_hi = M // 2
    sel = (m >= m_lo) & (m <= m_hi) & (Gm > 1e-6)
    ms, Gs = m[sel], Gm[sel]
    if len(ms) < 5:
        print(f"{os.path.basename(prefix)}: too few points in [{m_lo}, {m_hi}]")
        return None
    logG = np.log(Gs)

    # Model 1: Power law: A * m^(-delta)
    p_pow = np.polyfit(np.log(ms), logG, 1)
    delta = -p_pow[0]
    rms_pow = float(np.sqrt(np.mean((logG - np.polyval(p_pow, np.log(ms)))**2)))

    # Model 2: Stretched exp (beta=0.5, ballistic linear phase mixing + constant perp leak): A * exp(-c * sqrt(m))
    p_sq = np.polyfit(np.sqrt(ms), logG, 1)
    c_sq = -p_sq[0]
    rms_sq = float(np.sqrt(np.mean((logG - np.polyval(p_sq, np.sqrt(ms)))**2)))

    # Model 3: Pure exp: A * exp(-c * m)
    p_exp = np.polyfit(ms, logG, 1)
    c_exp = -p_exp[0]
    rms_exp = float(np.sqrt(np.mean((logG - np.polyval(p_exp, ms))**2)))

    # Model 4: Constant + power law: G_inf + A * m^(-delta) (constrained G_inf >= 0)
    try:
        popt_cp, _ = curve_fit(
            lambda x, Ginf, A, d: np.log(np.maximum(1e-12, Ginf + A * x**(-d))),
            ms, logG, p0=[0.0, Gs[0] * ms[0]**delta, max(0.2, delta)],
            bounds=([0.0, 0.0, 0.05], [Gs[-1], 1e4, 5.0]), maxfev=10000
        )
        pred_cp = np.log(np.maximum(1e-12, popt_cp[0] + popt_cp[1] * ms**(-popt_cp[2])))
        rms_cp = float(np.sqrt(np.mean((logG - pred_cp)**2)))
        Ginf_cp, d_cp = float(popt_cp[0]), float(popt_cp[2])
    except Exception:
        rms_cp, Ginf_cp, d_cp = np.nan, np.nan, np.nan

    # Model 5: Free stretched exp: A * exp(-c * m^beta)
    try:
        popt_se, _ = curve_fit(
            lambda x, lnA, c, b: lnA - c * x**b,
            ms, logG, p0=[np.log(Gs[0]) + 0.5, 0.3, 0.4],
            bounds=([-10.0, 0.0, 0.02], [10.0, 20.0, 2.0]), maxfev=10000
        )
        pred_se = popt_se[0] - popt_se[1] * ms**popt_se[2]
        rms_se = float(np.sqrt(np.mean((logG - pred_se)**2)))
        beta_se, c_se = float(popt_se[2]), float(popt_se[1])
    except Exception:
        rms_se, beta_se, c_se = np.nan, np.nan, np.nan

    # Effective leak rate gamma_perp(m) = Dperp_m / Em, and effective Hermite velocity v_m = Gamma_m / Em
    # Note: Dperp_m and Em are both normalized consistently to epsW? Check:
    # Em is raw energy; Dperp_m is raw! Wait: use Dperp_m (raw) / Em (raw) and Gamma_m (raw) / Em (raw).
    g_perp = hm["Dperp_m"].values[sel] / np.maximum(1e-30, Em[sel])
    v_m = hm["Gamma_m"].values[sel] / np.maximum(1e-30, Em[sel])
    p_Em = np.polyfit(np.log(ms), np.log(np.maximum(1e-30, Em[sel])), 1)
    p_vm = np.polyfit(np.log(ms), np.log(np.maximum(1e-30, v_m)), 1)
    p_gp = np.polyfit(np.log(ms), np.log(np.maximum(1e-30, g_perp)), 1)

    res = {
        "prefix": os.path.basename(prefix), "M": M, "range": f"[{m_lo},{m_hi}]",
        "delta_pow": delta, "rms_pow": rms_pow,
        "c_sqrt": c_sq, "rms_sqrt": rms_sq,
        "c_exp": c_exp, "rms_exp": rms_exp,
        "Ginf_cp": Ginf_cp, "d_cp": d_cp, "rms_cp": rms_cp,
        "beta_se": beta_se, "c_se": c_se, "rms_se": rms_se,
        "alpha_E": -p_Em[0], "vm_exp": p_vm[0], "gp_exp": p_gp[0],
        "gp_med": float(np.median(g_perp)), "vm_med_over_sqrtm": float(np.median(v_m / np.sqrt(ms))),
    }
    print(f"[{res['prefix']:22s}] {res['range']:9s} | "
          f"pow: d={delta:.3f} (rms={rms_pow:.4f}) | "
          f"sqrt: c={c_sq:.3f} (rms={rms_sq:.4f}) | "
          f"exp: rms={rms_exp:.4f} | "
          f"Ginf+pow: Ginf={Ginf_cp:.4f},d={d_cp:.3f} (rms={rms_cp:.4f}) | "
          f"stexp: b={beta_se:.3f},c={c_se:.3f} (rms={rms_se:.4f}) | "
          f"E~m^-{res['alpha_E']:.2f}, v_m~m^{res['vm_exp']:.2f}, gp~m^{res['gp_exp']:.2f} (med={res['gp_med']:.2f})")
    return res

if __name__ == "__main__":
    for p in sys.argv[1:]:
        if os.path.exists(p + "_hermite.csv"):
            fit_run(p)
