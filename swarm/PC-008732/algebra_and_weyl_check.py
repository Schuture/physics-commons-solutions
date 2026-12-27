#!/usr/bin/env python3
"""Model checks accompanying Sections 2 and 3. Run with python3.

The finite thermofield example has an inner modular action. It checks trace
normalization and clock errors, not the factor type, a spatial modular flow,
or a gravitational first law. The remaining calculations use flat TT modes
and finite-register or relativistic-gas estimates.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy import integrate, linalg, optimize, special


def matrix_entropy(matrix):
    vals = np.linalg.eigvalsh(matrix)
    assert vals.min() >= -1e-14
    vals = vals.clip(min=0)
    return -np.sum(special.xlogy(vals, vals), axis=-1)


def gaussian_mixture_correction(k, sigma, width, nodes):
    """Independent integration of the correction in Appendix A.

    P(z) is a mixture with weights sigma_ii and Gaussian means k_i.
    Use Gauss-Hermite quadrature in each component, over the whole line.
    Conditional entropy uses sqrt(sigma) F^2 sqrt(sigma) / P, which has the
    same spectrum as F sigma F / P. Constants in both differential entropies
    cancel. This avoids evaluating the exponentially weighted trace.
    """
    eigenvalues, basis = np.linalg.eigh(sigma)
    root = (basis * np.sqrt(eigenvalues)) @ basis.T
    weights = np.diag(sigma)
    x, w = special.roots_hermitenorm(nodes)
    z = (k[:, None] + width * x).ravel()
    probabilities = (weights[:, None] * w / np.sqrt(2 * np.pi)).ravel()
    log_g = -0.5 * ((z[:, None] - k) / width)**2
    log_mix = special.logsumexp(log_g + np.log(weights), axis=1)
    ratio = np.exp(log_g - log_mix[:, None])
    conditional = root @ (ratio[:, :, None] * root)
    assert np.max(abs(np.trace(conditional, axis1=1, axis2=2) - 1)) < 1e-11
    entropy_gain = np.dot(probabilities, -log_mix) - 0.5
    return (entropy_gain + np.dot(probabilities, matrix_entropy(conditional))
            - matrix_entropy(sigma))


def check_clock_entropy(k, sigma, width, *, grid=161, tails=10.0):
    """Entropy of a noncommuting state for a Gaussian clock on the full line.

    Pre-conjugation product state with f(q), q=beta_c H_c. In the basis
    (i,j) of the thermofield double h_ij=k_i-k_j. Under U=exp(-iph)
    the clock wavefunction becomes f(q-h_ij). Set z=q+k_j. Then X+h
    acts by k_i-z, f(q-h_ij)=f(z-k_i), and the trace is
      int dz exp(-z) tr_d(.) / Z,   Z=sum_i exp(-k_i).
    The state with field density sigma has density Z exp(z) B(z),
      B(z)_il = f(z-k_i) sigma_il f(z-k_l)*.
    Integrate the eigenvalue entropy of this density with the trace weight.
    """
    assert grid % 2 and width > 0
    logZ = special.logsumexp(-k)
    s = matrix_entropy(sigma)
    rel = -s + np.dot(k, sigma.diagonal()) + logZ
    clock_S = 0.5 * math.log(2 * math.pi * math.e * width**2)
    leading = -rel + clock_S  # mean q=0
    z = np.linspace(k.min() - tails * width, k.max() + tails * width, grid)
    f = np.exp(-0.25 * ((z[:, None] - k[None, :]) / width)**2)
    f /= (2 * math.pi * width**2)**0.25
    B = f[:, :, None] * sigma[None, :, :] * f[:, None, :]
    prob = np.trace(B, axis1=-2, axis2=-1)
    norm = integrate.simpson(prob, x=z)
    # Keep the exponential in the logarithm for numerical stability.
    value = integrate.simpson(matrix_entropy(B) - (logZ + z) * prob, x=z)
    epsilon = value - leading
    # Upper bounds from restricting to the clock-dressed field
    # subalgebra and from the relative modular second moment, respectively.
    smeared = sigma * np.exp(-(k[:, None] - k[None, :])**2 / (8 * width**2))
    dpi_upper = matrix_entropy(smeared) - s
    eigenvalues, U = linalg.eigh(sigma)
    log_ratio = (U * np.log(eigenvalues)) @ U.T + np.diag(k + logZ)
    second_moment = np.trace(sigma @ log_ratio @ log_ratio)
    gaussian_upper = second_moment / (2 * width**2)
    assert abs(norm - 1) < 1e-11
    assert -1e-11 <= epsilon <= min(dpi_upper, gaussian_upper) + 1e-11
    return {
        "sigma_q": width, "grid": grid, "tail_widths": tails,
        "normalization": float(norm), "trace_entropy": float(value),
        "leading_entropy": float(leading), "clock_correction": float(epsilon),
        "smeared_field_bound": float(dpi_upper),
        "Gaussian_moment_bound": float(gaussian_upper),
    }


def gamma_clock_table(p, r, relative_entropy):
    """Commuting state, q>=0, density g(q) proportional to q^3 exp(-q/1.5).

    A common finite grid makes the entropy identity algebraically exact even
    when the individual entropies have a quadrature or tail error. Compare
    separately to the analytic, untruncated Gamma(4,1.5) distribution.
    """
    shape, scale = 4, 1.5
    continuum = (-relative_entropy - shape * scale + shape + math.log(scale)
                 + special.gammaln(shape) + (1 - shape) * special.digamma(shape))
    rows = []
    for qmax, grid in [(30, 64), (30, 128), (30, 256), (30, 512),
                       (60, 1024), (90, 4096), (90, 8192)]:
        q = np.linspace(0, qmax, grid)
        weights = np.full_like(q, q[1] - q[0])
        weights[[0, -1]] *= 0.5
        g = q**(shape - 1) * np.exp(-q / scale)
        g /= np.dot(weights, g)
        H = -np.dot(weights, special.xlogy(g, g))
        mean = np.dot(weights, q * g)
        # For diagonal sigma, use each diagonal entry's own q=z-k_i.
        rho = (r / p)[:, None] * (g * np.exp(q))[None, :]
        wgt = p[:, None] * (np.exp(-q) * weights)[None, :]
        norm = np.sum(wgt * rho)
        entropy = -np.sum(wgt * special.xlogy(rho, rho))
        residual = abs(entropy - (-relative_entropy - mean + H))
        assert abs(norm - 1) < 1e-13 and residual < 1e-13
        # Adaptive integral of the normalized truncated distribution
        # separates the finite cutoff from the trapezoid error.
        norm_g = scale**shape * special.gamma(shape) * special.gammainc(shape, qmax / scale)

        def integrand(x):
            density = x**(shape - 1) * math.exp(-x / scale) / norm_g
            return -density * x - special.xlogy(density, density)

        trunc = integrate.quad(integrand, 0.0, qmax, epsabs=1e-13, epsrel=1e-13)[0]
        trunc -= relative_entropy
        rows.append({"N_clk": grid, "q_max": qmax,
                     "trace_rho": float(norm), "trace_entropy": float(entropy),
                     "identity_residual": float(residual),
                     "abs_quadrature_error": float(abs(entropy - trunc)),
                     "abs_cutoff_error": float(abs(trunc - continuum)),
                     "abs_error_vs_continuum": float(abs(entropy - continuum))})
    assert rows[-1]["abs_error_vs_continuum"] < 1e-9
    return {"untruncated_entropy": float(continuum), "grid_checks": rows}


def check_crossed_product_trace_and_entropy():
    """Test the clock algebra using a thermal six-level system."""
    rng = np.random.default_rng(42)
    beta = 1.3
    E = np.array([0.0, 0.3, 0.7, 1.2, 1.9, 2.8])
    d = len(E)
    k = beta * E
    p = special.softmax(-k)

    # Tr(a F1(X+h) b F2(X+h)). Cyclicity follows by swapping j,k and
    # shifting X by k_j-k_k. Use decaying Gaussians so both traces exist.
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    b = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))

    def F1(x):
        return np.exp(-0.35 * (x - 0.2)**2) * (1 + 0.4 * np.sin(0.9 * x))

    def F2(x):
        return np.exp(-0.5 * (x + 0.3)**2) * np.cos(0.7 * x)

    def tr_AB(M1, M2, G1, G2):
        xs = np.linspace(-12, 12, 512)
        total = 0j
        for j in range(d):
            for i in range(d):
                vals = np.exp(xs) * G1(xs + k[i] - k[j]) * G2(xs)
                total += p[j] * M1[j, i] * M2[i, j] * integrate.trapezoid(vals, x=xs)
        return total

    t_ab = tr_AB(a, b, F1, F2)
    t_ba = tr_AB(b, a, F2, F1)
    trace_err = abs(t_ab - t_ba) / abs(t_ab)
    assert trace_err < 1e-12

    r = special.softmax(-0.8 * E)
    dS = matrix_entropy(np.diag(r)) - matrix_entropy(np.diag(p))
    dk = np.dot(k, r - p)
    rel = np.sum(r * (np.log(r) - np.log(p)))
    assert abs(rel - (dk - dS)) < 1e-13
    commuting = gamma_clock_table(p, r, rel)
    # The Gaussian calculation must also give zero correction in the
    # commuting limit, even with a narrow energy profile.
    control = check_clock_entropy(k, np.diag(r), 1.0)
    assert abs(control["clock_correction"]) < 1e-11

    perturbation = rng.normal(size=(d, d))
    perturbation = (perturbation + perturbation.T) / 2
    sigma = linalg.expm(-np.diag(k) + 0.4 * perturbation)
    sigma /= np.trace(sigma)
    assert np.linalg.norm(np.diag(k) @ sigma - sigma @ np.diag(k)) > 1e-3
    nc_table = []
    for width in [1.0, 3.0, 10.0, 30.0]:
        row = check_clock_entropy(k, sigma, width, grid=321, tails=10)
        coarse = check_clock_entropy(k, sigma, width, grid=161, tails=10)
        longer = check_clock_entropy(k, sigma, width, grid=481, tails=12)
        row["abs_grid_change"] = abs(row["trace_entropy"] - coarse["trace_entropy"])
        row["abs_extended_change"] = abs(row["trace_entropy"] - longer["trace_entropy"])
        assert max(row["abs_grid_change"], row["abs_extended_change"]) < 1e-11
        for nodes in (32, 64, 96):
            correction = gaussian_mixture_correction(k, sigma, width, nodes)
            error = abs(correction - row["clock_correction"])
            row[f"abs_correction_difference_GH_{nodes}"] = float(error)
        assert row["abs_correction_difference_GH_96"] < 1e-11
        nc_table.append(row)

    return {
        "model": "finite thermal field matrix with continuous clock, no gravity",
        "thermal_beta": beta, "energies": E.tolist(),
        "trace_cyclicity_rel_err": float(trace_err),
        "commuting_state_S_rel": float(rel),
        "commuting_state_dS_field": float(dS),
        "commuting_state_beta_dE_field": float(dk),
        "commuting_gamma_clock": commuting,
        "commuting_gaussian_control": control,
        "noncommuting_gaussian_entropy": nc_table,
    }


def weyl_spin2_angular_identity_check():
    """Perform the m=2 projection at fixed propagation direction.

    Integrate the azimuthal dependence of each TT polarization analytically,
    then P_l^2(u) (1-u^2) exp(i z u) by Gauss-Legendre quadrature. The
    m=-2 term has the same magnitude. Rotational averaging distributes
    their sum equally over the 2*l+1 possible m.
    """
    results = []
    for l in [2, 3, 4]:
        for z in [0.3, 1.5, 4.0]:
            us, ws = np.polynomial.legendre.leggauss(64)
            Pl2 = special.lpmv(2, l, us)
            # int_{-1}^1 du P_l^2(u) (1-u^2) e^{i z u}
            ang_int = np.sum(ws * Pl2 * (1.0 - us**2) * np.exp(1j * z * us))
            # Projection of e^+_{rr} = (1/sqrt(2)) sin^2(th) cos(2ph) onto Y_{l,2}^*:
            #   int_0^{2pi} dph e^{-2i ph} cos(2 ph) = pi.
            #   Prefactor of Y_{l,2}: sqrt((2l+1)/(4pi) * (l-2)!/(l+2)!)
            #   For e^x: int_0^{2pi} dph e^{-2i ph} sin(2 ph) = -i * pi (same |.|^2).
            norm_Y = math.sqrt((2 * l + 1) / (4 * math.pi) * math.factorial(l - 2) / math.factorial(l + 2))
            sum_lam_m2 = 2 * (norm_Y * (math.pi / math.sqrt(2))) ** 2 * abs(ang_int) ** 2
            # Include m = -2 (identical) and divide by (2l+1) for angular average over k-hat:
            avg_per_m_num = 2 * sum_lam_m2 / (2 * l + 1)
            # Analytical formula:
            jl = special.spherical_jn(l, z)
            avg_per_m_ana = 2.0 * math.pi * math.factorial(l + 2) / math.factorial(l - 2) * (jl / z**2) ** 2
            ratio = avg_per_m_num / avg_per_m_ana
            results.append({"l": l, "z": z, "num": float(avg_per_m_num), "ana": float(avg_per_m_ana), "ratio": float(ratio)})
    ratios = [r["ratio"] for r in results]
    assert np.allclose(ratios, 1.0, atol=0, rtol=1e-12), f"Ratio != 1: {ratios}"
    return {"constant_ratio_to_2pi": ratios[0], "checks": results}


def weyl_variance_table():
    """Integrate the dimensionless flat-space Weyl-multipole vacuum variance.

      < |C_{lm}(r_c, T)|^2 >_vac = 4 * G_4 * ((l+2)!/(l-2)!) * int_0^oo dw w^5 e^{-w^2 T^2} (j_l(w r_c)/(w r_c)^2)^2.
    (Prefactor check: (1/2)^2 [from C_0r0r = -1/2 d_t^2 h_rr^TT] * 32*pi*G_4 [canonical norm]
     * (1/(2pi)^3) * (1/2) [from 1/(2w)] * 4*pi [from dOmega_k] * 2*pi [angular projection] = 4*G_4.
     Small-argument check at r_c->0, l=2: 4*G_4 * 24 * (1/225) * int_0^oo u^5 e^{-u^2} du = (32/75) * G_4/T^6.)
    """
    ang = weyl_spin2_angular_identity_check()

    rows = []
    conv_rows = []
    for l in [2, 3, 4]:
        pref = 4.0 * math.factorial(l + 2) / math.factorial(l - 2)
        dfact = 1
        for m in range(1, 2 * l + 2, 2):
            dfact *= m
        asymp_coeff = pref * math.factorial(l) / (2 * dfact**2)
        for alpha in [0.01, 0.1, 0.5, 1.0, 2.0]:
            def integrand(u):
                z = alpha * u
                if z < 1e-6:
                    jz = z ** (l - 2) / dfact
                else:
                    jz = special.spherical_jn(l, z) / (z**2)
                return u**5 * math.exp(-u**2) * jz**2

            val, err = integrate.quad(integrand, 0.0, 12.0, limit=200, epsabs=1e-18, epsrel=1e-13)
            assert err < 2e-13
            var_norm = pref * val  # = Var(C_{lm}) * T^6 / G_4
            var_asymp = asymp_coeff * alpha ** (2 * l - 4)
            rows.append({
                "l": l,
                "r_c_over_T": alpha,
                "Var_T6_over_G4": float(var_norm),
                "asymp_T_gg_rc": float(var_asymp),
                "ratio_to_asymp": float(var_norm / var_asymp),
                "quad_err": float(pref * err),
            })
        # Quadrature cutoff convergence for l=2, alpha=0.1
        if l == 2:
            for umax in [4.0, 6.0, 8.0, 12.0]:
                def ig(u):
                    z = 0.1 * u
                    return u**5 * math.exp(-u**2) * (special.spherical_jn(2, z) / z**2) ** 2
                v, _ = integrate.quad(ig, 0.0, umax, limit=200, epsabs=1e-18, epsrel=1e-13)
                conv_rows.append({"u_max": umax, "Var_T6_over_G4": float(pref * v)})

    return {
        "angular_identity_ratio_to_2pi": ang["constant_ratio_to_2pi"],
        "angular_checks": ang["checks"],
        "variance_table": rows,
        "cutoff_convergence_l2_alpha0p1": conv_rows,
    }


# ---------------------------------------------------------------------------
# 3. Kitaev / Fannes-Audenaert Stability & QC Non-Collapse Radius Bounds
# ---------------------------------------------------------------------------

def check_kitaev_and_qc_bounds():
    """Illustrative register budgets with log(dim)=S. No gravitational channel is inferred."""
    rows = []
    for S in [10.0, 100.0, 1e4, 1e76]:
        # Replace log(d-1) by the weaker upper bound S=log(d).
        def entropy_bound(log_delta):
            delta = 10.0**log_delta
            return delta*S - delta*math.log(delta) - (1-delta)*math.log1p(-delta)

        def threshold(target):
            return 10.0**optimize.brentq(lambda x: entropy_bound(x) - target,
                                         -math.log10(S) - 20, -0.4)

        one_nat = threshold(1)
        rows.append({
            "S_BH": S,
            "delta_for_1nat_S_error": one_nat,
            "delta_times_SBH_1nat": one_nat*S,
            "delta_for_1pct_of_SBH": threshold(0.01*S),
            "R_QC_relgas_over_rs_cq10": math.sqrt(math.pi) * 10**(2/3) * S**(1/6),
        })
    return rows


def main():
    cp = check_crossed_product_trace_and_entropy()
    wv = weyl_variance_table()
    data = {
        "crossed_product_verification": cp,
        "weyl_multipole_vacuum_variance": wv,
        "kitaev_and_qc_bounds": check_kitaev_and_qc_bounds(),
    }
    out_path = Path(__file__).with_name("algebra_weyl_results.json")
    out_path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print("Trace cyclicity relative residual:", cp["trace_cyclicity_rel_err"])
    print("Noncommuting clock corrections:", [r["clock_correction"]
                                             for r in cp["noncommuting_gaussian_entropy"]])
    print("First Weyl angular ratio:", wv["angular_identity_ratio_to_2pi"])


if __name__ == "__main__":
    main()
