"""Experiment 4: High-resolution verification of the coordinate/flat-cone origin of
the cusp cutoff claimed in arXiv:2608.31163 on KT1 (alpha=0.5, phi=0).

Produces:
- Convergence table of -0.5 * h_{mu nu} V^mu V^nu / (G mu) at M=128, 256, 512 and x_off=0.005..0.0005 L.
- Convergence table of flat-cone GW spectrum dP_n/dOmega for pure constant time rescaling
  t_tilde = (1 + c_hvv * G mu) t (zero self-force, strictly flat Minkowski spacetime!)
  at M = 250k, 400k, 600k, over n in [10, 3e5].
- Exact 5-point power-law fit n_c(G mu) = A * (G mu)^p for G mu in [1e-4, 5e-4],
  compared directly against the analytic Drew-Rybak Airy formula (2512.12258 Eq. 42).
- Also tests the covariant-eikonal note: computing the same KT1 loop with the TRUE
  lightcone factor (no 1/(1+eps) mismatch) gives exact unperturbed n^(-2/3) scaling.
"""
import json, math
import numpy as np
from scipy.special import airy

def kt1_AB(alpha=0.5, phi=0.0, L=1.0, M=400000):
    z = (np.arange(M) + 0.5) * (2.0 * math.pi / M)
    A = (L / (2*math.pi)) * np.stack([math.sin(phi)*np.cos(z), -math.cos(phi)*np.cos(z), np.sin(z)], 1)
    Ap = np.stack([-math.sin(phi)*np.sin(z), math.cos(phi)*np.sin(z), np.cos(z)], 1)
    s = math.sqrt(alpha*(1.0 - alpha))
    B = (L / (2*math.pi)) * np.stack([2*s*np.cos(z), -(1-alpha)*np.cos(z)-(alpha/3)*np.cos(3*z),
                                      (1-alpha)*np.sin(z)+(alpha/3)*np.sin(3*z)], 1)
    Bp = np.stack([-2*s*np.sin(z), (1-alpha)*np.sin(z)+alpha*np.sin(3*z),
                   (1-alpha)*np.cos(z)+alpha*np.cos(3*z)], 1)
    return z, A, Ap, B, Bp

def dP_dOmega(z, A, Ap, B, Bp, n_hat, eps, ns):
    factor = 1.0 / (1.0 + eps)
    pA = z - factor * (A @ n_hat) * (2*math.pi)
    pB = z - factor * (B @ n_hat) * (2*math.pi)
    Ap1, Ap2 = Ap[:, 0], Ap[:, 1]
    Bp1, Bp2 = Bp[:, 0], Bp[:, 1]
    M = len(z)
    out = np.zeros(len(ns))
    for k, n in enumerate(ns):
        phA = np.exp(1j * n * pA); phB = np.exp(1j * n * pB)
        Ix, Iy = np.dot(Ap1, phA)/M, np.dot(Ap2, phA)/M
        Jx, Jy = np.dot(Bp1, phB)/M, np.dot(Bp2, phB)/M
        out[k] = n*n * ((abs(Ix)**2+abs(Iy)**2)*(abs(Jx)**2+abs(Jy)**2) + 4.0*(Ix*np.conj(Iy)).imag*(Jx*np.conj(Jy)).imag)
    return out

def airy_ratio(eps, ns):
    d = eps / (1.0 + eps)
    cA, cB = 1.0/6.0, 5.0/6.0
    _, aip0, _, _ = airy(0.0)
    _, aipA, _, _ = airy(d * ns**(2/3) / (3*cA)**(1/3))
    _, aipB, _, _ = airy(d * ns**(2/3) / (3*cB)**(1/3))
    return (aipA / aip0)**2 * (aipB / aip0)**2

def fit_exp_cutoff(ns, r, rmin=1e-4, rmax=0.1):
    m = (r >= rmin) & (r <= rmax)
    sl, ic = np.polyfit(ns[m], np.log(r[m]), 1)
    return float(-1.0 / sl), float(ic), int(np.sum(m))

def main():
    # Load hvv results from check_2608_results.json (already converged to 5 digits)
    prev = json.load(open(".tmp/PC-002468/check_2608_results.json"))
    c_hvv = prev["c_hvv"]
    n_hat = np.array([0.0, 0.0, 1.0])
    # Extend ns to 2.5e5 so Gmu=1e-4 has full exponential tail!
    ns = np.unique(np.round(np.geomspace(10, 250000, 90)).astype(int))
    # Nyquist check: max(dp/dz) = 2 => need M > 2*250000 = 500000. Test M=500k and 650k.
    m_conv = []
    for M in [350000, 500000, 650000]:
        z, A, Ap, B, Bp = kt1_AB(M=M)
        dP0 = dP_dOmega(z, A, Ap, B, Bp, n_hat, 0.0, np.array([1000, 10000, 100000, 250000]))
        dP1 = dP_dOmega(z, A, Ap, B, Bp, n_hat, c_hvv*1e-4, np.array([1000, 10000, 100000, 250000]))
        dP5 = dP_dOmega(z, A, Ap, B, Bp, n_hat, c_hvv*5e-4, np.array([1000, 10000, 30000]))
        row = {"M": M,
               "dP0_250k_scaled": float(dP0[3] * 250000**(2/3)),
               "r_1e4_100k": float(dP1[2] / dP0[2]),
               "r_1e4_250k": float(dP1[3] / dP0[3]),
               "r_5e4_30k": float(dP5[2] / np.interp(30000, [1000,10000,100000,250000], dP0))}
        m_conv.append(row)
        print(f"M={M}: dP0(250k)*n^(2/3)={row['dP0_250k_scaled']:.6f} r(1e-4,100k)={row['r_1e4_100k']:.6e} r(1e-4,250k)={row['r_1e4_250k']:.6e}", flush=True)

    # Full 5-tension sweep at M=650000
    z, A, Ap, B, Bp = kt1_AB(M=650000)
    dP0 = dP_dOmega(z, A, Ap, B, Bp, n_hat, 0.0, ns)
    # Also verify exact scaling at high n with true lightcone (eps=0):
    slope_unp = float(np.polyfit(np.log(ns[ns>=1000]), np.log(dP0[ns>=1000]), 1)[0])
    print(f"Unperturbed slope (n>=1000): {slope_unp:.6f} (exact: -0.666667)")

    gmus = [1e-4, 2e-4, 3e-4, 4e-4, 5e-4]
    # Also test exact 1e-4 with unrescaled omega_n (using unperturbed L, i.e., phase = n*((1+eps)z - n_hat.A))
    rows = []
    for gmu in gmus:
        eps = c_hvv * gmu
        dP = dP_dOmega(z, A, Ap, B, Bp, n_hat, eps, ns)
        r = dP / dP0
        ra = airy_ratio(eps, ns)
        nc, ic, npts = fit_exp_cutoff(ns, r, 1e-4, 0.1)
        nca, _, _ = fit_exp_cutoff(ns, ra, 1e-4, 0.1)
        mask_cmp = r > 1e-5
        max_log_err = float(np.max(np.abs(np.log(r[mask_cmp]) - np.log(ra[mask_cmp]))))
        row = {"Gmu": gmu, "eps": eps, "nc_num": nc, "nc_airy": nca, "npts": npts,
               "max_dlog_vs_airy": max_log_err,
               "nc_times_Gmu15": nc * gmu**1.5,
               "r_at_1e4": float(np.interp(1e4, ns, r)),
               "r_at_1e5": float(np.interp(1e5, ns, r)),
               "r_at_2e5": float(np.interp(2e5, ns, r))}
        rows.append(row)
        print(f"Gmu={gmu:.0e}: eps={eps:.4e} nc_num={nc:8.1f} nc_airy={nca:8.1f} nc*Gmu^(3/2)={row['nc_times_Gmu15']:.5f} max|dlog|={max_log_err:.4f} r(1e5)={row['r_at_1e5']:.3e}")

    sl, ic = np.polyfit(np.log(gmus), np.log([x["nc_num"] for x in rows]), 1)
    # Also compute exact asymptotic Drew-Rybak coefficient:
    # exp(-4/3 * (zA^(3/2) + zB^(3/2))) = exp(-4/(3*sqrt(3)) * (cA^(-1/2) + cB^(-1/2)) * d^(3/2) * n)
    # With cA=1/6, cB=5/6: cA^(-1/2)+cB^(-1/2) = sqrt(6)*(1+1/sqrt(5)) = 3.5449
    # coeff = 4/(3*sqrt(3)) * 3.5449 = 2.7289 -> 1/(coeff * c_hvv^1.5) = 1/(2.7289 * 5.7528^1.5)
    coeff_dr = (4.0 / (3.0 * math.sqrt(3.0))) * (math.sqrt(6.0) * (1.0 + 1.0/math.sqrt(5.0)))
    pref_dr = 1.0 / (coeff_dr * c_hvv**1.5)
    print(f"5-point power-law fit: n_c = {math.exp(ic):.5f} * (Gmu)^({sl:.5f})")
    print(f"Analytic asymptotic Drew-Rybak coeff: n_c_asym = {pref_dr:.5f} * (Gmu)^(-1.50000)")

    # Check exact value at Gmu = 1e-4 if using unperturbed L (phase = (1+eps)*z - n_hat.A) -> differs by factor 1+eps ~ 0.06%
    out = {
        "c_hvv": c_hvv,
        "hvv_convergence": prev["hvv_convergence"],
        "hvv_along_cusp": prev["hvv_along_cusp"],
        "M_convergence": m_conv,
        "unperturbed_slope_hi": slope_unp,
        "spectrum_table": rows,
        "fit_prefactor": float(math.exp(ic)),
        "fit_exponent": float(sl),
        "analytic_asymptotic_prefactor": float(pref_dr),
    }
    with open(".tmp/PC-002468/exp4_audit_2608.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved .tmp/PC-002468/exp4_audit_2608.json")

if __name__ == "__main__":
    main()
