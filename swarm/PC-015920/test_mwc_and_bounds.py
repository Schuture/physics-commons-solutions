"""Test the exact MWC-squared reversible family (2*(2n+1) states) for n=1..7,
plus the minimal 5-state and 6-state reversible models, inspecting ALL elementary
rate constants, binding/unbinding ratios, cooperativity factors, Hill coefficients,
and exact finite-b coarse-graining error Delta.
"""
import numpy as np
from test_eq_exact import analyze_model


def poly_binom_pow(n, alpha):
    """Coefficients of (1 + alpha * c)^n, ascending degree 0..n."""
    from math import comb
    return np.array([comb(n, k) * (alpha ** k) for k in range(n + 1)], dtype=float)


def build_exact_factorized_eq(zt_off, zt_on, tau=1.37, b_target=60.0, rate_mode="const_b",
                              use_binom_norm=True):
    """Given polynomials zt_off(c), zt_on(c) with nonnegative coefficients
    and degrees d_off, d_on (assuming connected support 0..d_off, 0..d_on):
      Z_OFF(c) = (zt_off + zt_on) * zt_off
      Z_ON(c)  = (zt_off + zt_on) * zt_on
      G(c)     = tau^-1 * zt_off * zt_on
    Constructs the exact detailed-balance CTMC generator Q with:
      OFF_0 .. OFF_{D_off} (D_off = max(d_off,d_on) + d_off)
      ON_0  .. ON_{D_on}   (D_on  = max(d_off,d_on) + d_on)
    Promoter edges OFF_m <-> ON_m for m = 0..min(D_off, D_on, d_off + d_on) where g_m > 0.
    TF edges OFF_m <-> OFF_{m+1} and ON_m <-> ON_{m+1}.
    Returns builder(c), state_info, rate_stats.
    """
    from math import comb
    d_sum = max(len(zt_off), len(zt_on))
    zs = np.zeros(d_sum)
    zs[:len(zt_off)] += zt_off
    zs[:len(zt_on)] += zt_on

    w_off = np.convolve(zs, zt_off)
    w_on = np.convolve(zs, zt_on)
    g = (1.0 / tau) * np.convolve(zt_off, zt_on)

    n_off = len(w_off)
    n_on = len(w_on)
    N = n_off + n_on
    on_mask = np.zeros(N, dtype=bool)
    on_mask[n_off:] = True

    # Collect TF edges (i, j, n_from, n_to, D_chain, ratio = w_j / w_i)
    edges = []
    for m in range(n_off - 1):
        if w_off[m] > 0 and w_off[m + 1] > 0:
            edges.append((m, m + 1, m, m + 1, n_off - 1, w_off[m + 1] / w_off[m]))
    for m in range(n_on - 1):
        if w_on[m] > 0 and w_on[m + 1] > 0:
            edges.append((n_off + m, n_off + m + 1, m, m + 1, n_on - 1, w_on[m + 1] / w_on[m]))

    # For each edge, if use_binom_norm: intrinsic per-site ratio is
    # r_site = ratio / ((D_chain - m) / (m + 1))
    # Forward binding rate per empty site is kappa_site * c, unbinding per occupied site is b_site
    # Detail balance: (D-m)*kappa_site * c / ((m+1)*b_site) = ratio * c  => kappa_site / b_site = r_site.
    r_sites = []
    for (i, j, m, mp1, D, ratio) in edges:
        stat_fac = (D - m) / (m + 1) if use_binom_norm else 1.0
        r_sites.append(ratio / stat_fac)
    r_sites = np.array(r_sites)

    # Choose scale c0 so geometric mean of r_sites is 1 (pure rescaling of [TF] units!)
    c_scale = 1.0 / np.exp(np.mean(np.log(r_sites)))
    r_norm = r_sites * c_scale  # intrinsic K_a in rescaled TF units

    # Assign b_site and kappa_site for each edge
    b_sites = []
    k_sites = []
    b_edges = []
    k_edges = []
    for idx, (i, j, m, mp1, D, ratio) in enumerate(edges):
        stat_fac_f = (D - m) if use_binom_norm else 1.0
        stat_fac_b = (m + 1) if use_binom_norm else 1.0
        rn = r_norm[idx]
        if rate_mode == "const_b":
            bs = b_target
            ks = b_target * rn
        elif rate_mode == "const_kappa":
            # Set minimum b_site = b_target? No, set max b_site = b_target so comparison fair,
            # or set geometric mean of b_site = b_target
            ks = b_target
            bs = ks / rn
        elif rate_mode == "sqrt_split":
            # Split affinity factor equally between binding and unbinding: ks = b*sqrt(rn), bs = b/sqrt(rn)
            ks = b_target * np.sqrt(rn)
            bs = b_target / np.sqrt(rn)
        elif rate_mode == "min_b_floor":
            # Put as much as possible into b_site down to b_target, remainder into ks? No, exact min_b = b_target
            # means bs >= b_target => ks = b_target * max(1, rn), bs = b_target * max(1, 1/rn)
            ks = b_target * max(1.0, rn)
            bs = b_target * max(1.0, 1.0 / rn)
        else:
            raise ValueError(rate_mode)
        b_sites.append(bs)
        k_sites.append(ks)
        b_edges.append(stat_fac_b * bs)
        k_edges.append(stat_fac_f * ks)

    b_sites = np.array(b_sites)
    k_sites = np.array(k_sites)
    b_edges = np.array(b_edges)
    k_edges = np.array(k_edges)

    # Promoter switching rates (all f-independent)
    prom_rates = []
    prom_edges = []
    for m in range(min(n_off, n_on, len(g))):
        if g[m] > 0 and w_off[m] > 0 and w_on[m] > 0:
            kf = g[m] / w_off[m]
            kb = g[m] / w_on[m]
            prom_edges.append((m, n_off + m, kf, kb))
            prom_rates.extend([kf, kb])
    prom_rates = np.array(prom_rates)

    # Sanity: check exact ratio k_edges[idx] / b_edges[idx] = edges[idx].ratio * c_scale
    for idx, (i, j, m, mp1, D, ratio) in enumerate(edges):
        assert np.isclose(k_edges[idx] / b_edges[idx], ratio * c_scale, rtol=1e-12)

    def builder(c_tilde):
        # c_tilde = c / c_scale
        c = c_tilde * c_scale
        Q = np.zeros((N, N))
        for (i, j, kf, kb) in prom_edges:
            Q[i, j] = kf
            Q[j, i] = kb
        for idx, (i, j, m, mp1, D, ratio) in enumerate(edges):
            Q[i, j] = k_edges[idx] * c_tilde
            Q[j, i] = b_edges[idx]
        np.fill_diagonal(Q, -Q.sum(axis=1))
        return Q, on_mask

    # Midpoint c_mid where zt_on(c) = zt_off(c)
    # Find via bisection in log c
    lo, hi = -30.0, 30.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        cc = np.exp(mid)
        vo = np.polyval(zt_off[::-1], cc)
        vn = np.polyval(zt_on[::-1], cc)
        if vn > vo:
            hi = mid
        else:
            lo = mid
    c_mid = np.exp(0.5 * (lo + hi))
    ct_mid = c_mid / c_scale

    info = dict(
        N=N, n_off=n_off, n_on=n_on,
        r_site_ratio=float(r_sites.max() / r_sites.min()),
        b_site_min=float(b_sites.min()),
        b_site_max=float(b_sites.max()),
        k_site_ratio=float(k_sites.max() / k_sites.min()),
        k_bind_mid_max=float(np.max(k_edges * ct_mid)),
        k_bind_mid_min=float(np.min(k_edges * ct_mid)),
        prom_min=float(prom_rates.min()),
        prom_max=float(prom_rates.max()),
        c_mid=c_mid, ct_mid=ct_mid,
        r_norm=r_norm,
    )
    return builder, info


if __name__ == "__main__":
    E = 1e3
    tau = 1.37
    print("=== MWC-squared exact EQ models: zt_off=(1+c)^n, zt_on=E^-1*(1+alpha*c)^n, alpha=E^(2/n) ===")
    print(f"{'n':>2} {'N':>3} {'alpha':>7} {'r_max/min':>10} {'b_min':>8} {'k_max/min':>10} {'prom_max':>9} {'nH':>6} {'Delta_AC':>9} {'dwell_ON':>9} {'TC_ratio':>9} {'EPR':>9}")
    for n in [1, 2, 3, 4, 5, 6, 7]:
        alpha = E ** (2.0 / n)
        zt_off = poly_binom_pow(n, 1.0)
        zt_on = (1.0 / E) * poly_binom_pow(n, alpha)
        builder, info = build_exact_factorized_eq(zt_off, zt_on, tau=tau, b_target=60.0, rate_mode="const_b")
        c_mid = info["ct_mid"]
        # sweep covering P_ON from P_min to P_max around midpoint
        grid = c_mid * np.logspace(-5, 5, 100)
        rows = [analyze_model(*builder(x)) for x in grid]
        Pon = np.array([r["P_on"] for r in rows])
        Tc = np.array([r["T_C"] for r in rows])
        dAC = max(r["delta_AC"] for r in rows)
        dOn = max(r["dwell_on_dev"] for r in rows)
        epr = max(r["epr"] for r in rows)
        # Hill coeff at P_on = 0.5
        idx = np.argmin(np.abs(Pon - 0.5))
        nH = 4.0 * (Pon[idx+1] - Pon[idx-1]) / (np.log(grid[idx+1]) - np.log(grid[idx-1]))
        print(f"{n:2d} {info['N']:3d} {alpha:7.2f} {info['r_site_ratio']:10.2f} {info['b_site_min']:8.2f} "
              f"{info['k_site_ratio']:10.2f} {info['prom_max']:9.3f} {nH:6.3f} {dAC:9.2e} {dOn:9.2e} {Tc.max()/Tc.min():9.6f} {epr:9.2e}")

    print("\n--- Same models with rate_mode='const_kappa' (purely uniform per-site binding rate, varying b_site!) ---")
    print(f"{'n':>2} {'N':>3} {'alpha':>7} {'b_min':>8} {'b_max':>8} {'1/b_min(s)':>11} {'Delta_AC':>9} {'dwell_ON':>9}")
    for n in [1, 2, 3, 4, 5, 6, 7]:
        alpha = E ** (2.0 / n)
        zt_off = poly_binom_pow(n, 1.0)
        zt_on = (1.0 / E) * poly_binom_pow(n, alpha)
        builder, info = build_exact_factorized_eq(zt_off, zt_on, tau=tau, b_target=60.0, rate_mode="const_kappa")
        # rescale b_target so geometric mean of b_site = 60? Actually let's check max b_site = 60 vs min b_site
        b_scale = 60.0 / info["b_site_max"]
        builder, info = build_exact_factorized_eq(zt_off, zt_on, tau=tau, b_target=60.0 * b_scale, rate_mode="const_kappa")
        grid = info["ct_mid"] * np.logspace(-5, 5, 100)
        rows = [analyze_model(*builder(x)) for x in grid]
        dAC = max(r["delta_AC"] for r in rows)
        dOn = max(r["dwell_on_dev"] for r in rows)
        print(f"{n:2d} {info['N']:3d} {alpha:7.2f} {info['b_site_min']:8.2f} {info['b_site_max']:8.2f} "
              f"{60.0/info['b_site_min']:11.2f} {dAC:9.2e} {dOn:9.2e}")

    print("\n--- Also check: what about zt_off = (1+c)^n, zt_on = E^-1 * (1 + E^(1/n) c)^n (P_max -> 1, P_min = 1/(E+1))? ---")
    for n in [1, 2, 3, 4, 7]:
        alpha = E ** (1.0 / n)
        zt_off = np.array([1.0]) if n == 1 else poly_binom_pow(n - 1, 1.0)
        zt_on = (1.0 / E) * poly_binom_pow(n, alpha)
        builder, info = build_exact_factorized_eq(zt_off, zt_on, tau=tau, b_target=60.0, rate_mode="const_b")
        grid = info["ct_mid"] * np.logspace(-5, 5, 80)
        rows = [analyze_model(*builder(x)) for x in grid]
        Pon = np.array([r["P_on"] for r in rows])
        dAC = max(r["delta_AC"] for r in rows)
        print(f"n={n}, N={info['N']}, alpha={alpha:.2f}, r_max/min={info['r_site_ratio']:.2f}, "
              f"P=[{Pon.min():.2e},{Pon.max():.6f}], Delta_AC={dAC:.2e}, prom_max={info['prom_max']:.3f}")
