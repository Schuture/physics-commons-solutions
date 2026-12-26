"""Verify:
1. The exact 4-state reversible linear chain OFF_0 <-> OFF_1 <-> ON_1 <-> ON_2
   (zero cycles, zero cooperativity, uniform b=60, uniform kappa, T_C === tau identically!).
2. Comparison of f-range (dynamic range of TF concentration!) vs Zoller et al. 2026 4-state NEQ cycle.
3. High-precision (mpmath 80-digit) verification of detailed balance (EPR = 0) and T_C = tau
   for the 4-state chain, 5-state EQ, 6-state EQ, and 30-state (n=7) MWC-squared EQ models.
4. Full elementary rate table of the n=7 (30-state) and n=6 (26-state) MWC-squared EQ models.
5. Check whether the 4-state chain with cooperative extension (2n+2 states, n=2,3,4) hits hb steepness n_H.
"""
import numpy as np
import mpmath as mp
from test_eq_exact import analyze_model, build_4state_cycle
from test_mwc_and_bounds import poly_binom_pow, build_exact_factorized_eq


def build_4state_chain(f, b=60.0, tau=1.37):
    """Exact 4-state linear chain (tree): OFF_0 <-> OFF_1 <-> ON_1 <-> ON_2.
    States: 0=OFF_0, 1=OFF_1, 2=ON_1, 3=ON_2.  ON = {2, 3}.
    TF binding: 0->1 at rate f, 1->0 at rate b; 2->3 at rate f, 3->2 at rate b.
    Promoter switching: 1 <-> 2 at rate 1/tau both ways.
    P_ON(f) = f / (f + b),  T_C(f) === tau EXACTLY for all f > 0 and all b > 0!
    """
    k = 1.0 / tau
    Q = np.zeros((4, 4))
    Q[0, 1] = f; Q[1, 0] = b
    Q[1, 2] = k; Q[2, 1] = k
    Q[2, 3] = f; Q[3, 2] = b
    np.fill_diagonal(Q, -Q.sum(axis=1))
    on_mask = np.array([False, False, True, True])
    return Q, on_mask


def build_2np2_chain(f, b=60.0, tau=1.37, n=2, omega=10.0):
    """(2n+2)-state cooperative linear chain:
    OFF_0 <-> ... <-> OFF_n <-> ON_n <-> ... <-> ON_{2n}.
    Weights (with c=f/b): w(OFF_0)=1, w(OFF_k)=omega^{-(k(n-k))/2}?
    Use standard cooperativity: b_k = k*b / omega^{k-1}, f_k = (n-k)*f for k=0..n-1 on OFF,
    and similarly for j=0..n-1 on ON (shifted by n, rescaled so w(ON_n)=w(OFF_n)).
    Actually normalize so P_ON(c_mid)=0.5 at c_mid = 1/omega^{(n-1)/2},
    i.e. w(OFF_0) = 1, w(OFF_n) = 1, w(ON_n) = 1, w(ON_{2n}) = 1!
    """
    from math import comb
    # For k=0..n: weight(k) = comb(n, k) * omega^{k(k-1)/2} * c_0^k, choose c_0 = omega^{-(n-1)/2}
    # so weight(n) = omega^{n(n-1)/2} * omega^{-n(n-1)/2} = 1!
    c0 = omega ** (-0.5 * (n - 1))
    w_chain = np.array([comb(n, k) * (omega ** (0.5 * k * (k - 1))) * (c0 ** k) for k in range(n + 1)])
    # Rescale f so c_tilde = c / c0 matches, i.e., edge k->k+1 has forward (n-k)*f, backward (k+1)*b / omega^k
    N = 2 * (n + 1)
    Q = np.zeros((N, N))
    kp = 1.0 / tau
    for k in range(n):
        kf = (n - k) * f
        kb = (k + 1) * b / (omega ** k)
        Q[k, k + 1] = kf; Q[k + 1, k] = kb
        Q[n + 1 + k, n + 2 + k] = kf; Q[n + 2 + k, n + 1 + k] = kb
    Q[n, n + 1] = kp; Q[n + 1, n] = kp
    np.fill_diagonal(Q, -Q.sum(axis=1))
    on_mask = np.zeros(N, dtype=bool)
    on_mask[n + 1:] = True
    return Q, on_mask


def mp_verify_factorized(zt_off_str, zt_on_str, tau_str="1.37", b_str="60", dps=80):
    """Exact high-precision verification of EPR = 0 and T_C = tau for factorized EQ model."""
    mp.mp.dps = dps
    zo = [mp.mpf(x) for x in zt_off_str]
    zn = [mp.mpf(x) for x in zt_on_str]
    tau = mp.mpf(tau_str)
    b = mp.mpf(b_str)

    def poly_add(p, q):
        L = max(len(p), len(q))
        out = [mp.mpf(0)] * L
        for i, v in enumerate(p): out[i] += v
        for i, v in enumerate(q): out[i] += v
        return out

    def poly_mul(p, q):
        out = [mp.mpf(0)] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            for j, v in enumerate(q):
                out[i + j] += a * v
        return out

    zs = poly_add(zo, zn)
    w_off = poly_mul(zs, zo)
    w_on = poly_mul(zs, zn)
    g = [v / tau for v in poly_mul(zo, zn)]
    assert all(v >= 0 for v in w_off) and all(v >= 0 for v in w_on) and all(v >= 0 for v in g)

    # Check exact identity at 5 test values of c spanning 12 decades
    max_tc_err = mp.mpf(0)
    max_db_err = mp.mpf(0)
    for log10c in [-8, -5, -2, 0, 2, 5]:
        c = mp.mpf(10) ** log10c
        Zoff = sum(w_off[m] * c**m for m in range(len(w_off)))
        Zon = sum(w_on[m] * c**m for m in range(len(w_on)))
        G = sum(g[m] * c**m for m in range(len(g)))
        Z = Zoff + Zon
        Ton = Zon / G
        Toff = Zoff / G
        Tc = 1 / (1 / Ton + 1 / Toff)
        max_tc_err = max(max_tc_err, abs(Tc - tau) / tau)
        # Detailed balance on every edge
        pi_off = [w_off[m] * c**m / Z for m in range(len(w_off))]
        pi_on = [w_on[m] * c**m / Z for m in range(len(w_on))]
        for m in range(min(len(w_off), len(w_on), len(g))):
            if g[m] > 0 and w_off[m] > 0 and w_on[m] > 0:
                fij = pi_off[m] * (g[m] / w_off[m])
                fji = pi_on[m] * (g[m] / w_on[m])
                max_db_err = max(max_db_err, abs(fij - fji) / (fij + fji))
        for m in range(len(w_off) - 1):
            if w_off[m] > 0 and w_off[m + 1] > 0:
                kb = b
                kf = b * (w_off[m + 1] / w_off[m]) * c
                fij = pi_off[m] * kf
                fji = pi_off[m + 1] * kb
                max_db_err = max(max_db_err, abs(fij - fji) / (fij + fji))
        for m in range(len(w_on) - 1):
            if w_on[m] > 0 and w_on[m + 1] > 0:
                kb = b
                kf = b * (w_on[m + 1] / w_on[m]) * c
                fij = pi_on[m] * kf
                fji = pi_on[m + 1] * kb
                max_db_err = max(max_db_err, abs(fij - fji) / (fij + fji))
    return float(max_tc_err), float(max_db_err)


if __name__ == "__main__":
    print("=== 1. EXACT 4-STATE REVERSIBLE LINEAR CHAIN (OFF_0 <-> OFF_1 <-> ON_1 <-> ON_2) ===")
    b = 60.0
    f_grid = b * np.logspace(-3.5, 3.5, 140)
    rows = [analyze_model(*build_4state_chain(f, b=b, tau=1.37)) for f in f_grid]
    Pon = np.array([r["P_on"] for r in rows])
    Tc = np.array([r["T_C"] for r in rows])
    ti = np.array([r["tau_int"] for r in rows])
    dAC = np.array([r["delta_AC"] for r in rows])
    dExp = np.array([r["delta_exp"] for r in rows])
    dBox = np.array([r["delta_box"] for r in rows])
    dOn = np.array([r["dwell_on_dev"] for r in rows])
    dOff = np.array([r["dwell_off_dev"] for r in rows])
    epr = np.array([r["epr"] for r in rows])
    print(f"  P_ON range: [{Pon.min():.6e}, {Pon.max():.6f}], E = {Pon.max()/Pon.min():.1f}")
    print(f"  f/b range for P_ON in [1e-3, 0.999]: [1e-3, 1e3] (6.0 decades)")
    print(f"  T_C range:  [{Tc.min():.12f}, {Tc.max():.12f}] min (ratio {Tc.max()/Tc.min():.12f})")
    print(f"  tau_int:    [{ti.min():.6f}, {ti.max():.6f}] min")
    print(f"  max Delta_AC={dAC.max():.4e}, Delta_exp={dExp.max():.4e}, Delta_box={dBox.max():.4e}")
    print(f"  max dwell dev: ON={dOn.max():.4e}, OFF={dOff.max():.4e}")
    print(f"  max EPR={epr.max():.4e}")

    # Check exact f-range needed for Zoller et al. 2026 4-state NEQ cycle to span P_ON in [0.002, 0.998]
    print("\n=== 2. COMPARE TF CONCENTRATION RANGE (f_hi/f_lo) FOR P_ON IN [0.005, 0.995] AND [0.01, 0.99] ===")
    for name, builder, fvec in [
        ("Zoller 4-state NEQ (best-fit)", lambda f: build_4state_cycle(f, b=60.0, E=1e3, r=1.04, eta=0.48, gamma=-6.32, nu=-1.69), np.logspace(-5, 7, 500)),
        ("4-state EQ linear chain", lambda f: build_4state_chain(f, b=60.0, tau=1.37), np.logspace(-3, 7, 500)),
        ("5-state EQ exact", lambda f: build_exact_factorized_eq([1.0], [1e-3, 1e3], tau=1.37, b_target=60.0)[0](f), np.logspace(-6, 6, 500)),
        ("6-state EQ exact", lambda f: build_exact_factorized_eq([1.0, 1.0], [1e-3, 1e3], tau=1.37, b_target=60.0)[0](f), np.logspace(-6, 6, 500)),
    ]:
        Ps = np.array([analyze_model(*builder(x))["P_on"] for x in fvec])
        for p_lo, p_hi in [(0.01, 0.99), (0.005, 0.995)]:
            i_lo = np.argmin(np.abs(Ps - p_lo))
            i_hi = np.argmin(np.abs(Ps - p_hi))
            print(f"  {name:32s} [{p_lo:.3f},{p_hi:.3f}]: f_hi/f_lo = {fvec[i_hi]/fvec[i_lo]:.2e} (decades={np.log10(fvec[i_hi]/fvec[i_lo]):.2f})")

    # 3. Check 4-state linear chain finite-b breakdown (sweep b = 1..60)
    print("\n=== 3. 4-STATE LINEAR CHAIN FINITE-b DEPENDENCE (tau=1.37, P_ON in [1e-3, 0.999]) ===")
    for bv in [0.5, 1.0, 2.0, 6.0, 10.0, 30.0, 60.0, 600.0]:
        fg = bv * np.logspace(-3, 3, 80)
        rs = [analyze_model(*build_4state_chain(f, b=bv, tau=1.37)) for f in fg]
        print(f"  b={bv:5.1f} (1/b={60/bv:5.1f}s): T_C=[{min(r['T_C'] for r in rs):.4f},{max(r['T_C'] for r in rs):.4f}], "
              f"tau_int=[{min(r['tau_int'] for r in rs):.4f},{max(r['tau_int'] for r in rs):.4f}], "
              f"Delta_AC={max(r['delta_AC'] for r in rs):.4e}, dwell_ON={max(r['dwell_on_dev'] for r in rs):.4e}")

    # 4. Cooperative (2n+2)-state linear chain
    print("\n=== 4. COOPERATIVE (2n+2)-STATE LINEAR CHAIN (P_min=0, P_max=1, tau=1.37, b=60) ===")
    for n, omega in [(1, 1.0), (2, 10.0), (2, 30.0), (2, 100.0), (3, 10.0), (3, 30.0), (4, 10.0)]:
        c0 = omega ** (-0.5 * (n - 1))
        fg = 60.0 * c0 * np.logspace(-3.5 / n, 3.5 / n, 80)
        rs = [analyze_model(*build_2np2_chain(f, b=60.0, tau=1.37, n=n, omega=omega)) for f in fg]
        Pon = np.array([r["P_on"] for r in rs])
        Tc = np.array([r["T_C"] for r in rs])
        idx = np.argmin(np.abs(Pon - 0.5))
        nH = 4.0 * (Pon[idx+1] - Pon[idx-1]) / (np.log(fg[idx+1]) - np.log(fg[idx-1]))
        print(f"  n={n}, N={2*n+2}, omega={omega:5.1f} (b_min={60/omega**(n-1):5.2f}): nH={nH:.2f}, "
              f"T_C=[{Tc.min():.3f},{Tc.max():.3f}] (min/max={Tc.min()/Tc.max():.3f}), "
              f"Delta_AC={max(r['delta_AC'] for r in rs):.3e}, EPR={max(r['epr'] for r in rs):.2e}")

    # 5. Inspect per-site ratios r_norm for n=7 (30-state) and n=6 (26-state) MWC-squared exact EQ models
    print("\n=== 5. PER-SITE AFFINITY RATIOS r_norm FOR MWC-SQUARED n=6,7 (E=1000) ===")
    for n in [6, 7]:
        alpha = 1e3 ** (2.0 / n)
        zt_off = poly_binom_pow(n, 1.0)
        zt_on = 1e-3 * poly_binom_pow(n, alpha)
        _, info = build_exact_factorized_eq(zt_off, zt_on, tau=1.37, b_target=60.0, rate_mode="const_b")
        rn = info["r_norm"]
        print(f"  n={n} (N={info['N']}, alpha={alpha:.3f}):")
        print("    OFF r_norm:", np.round(rn[:2*n], 3))
        print("    ON  r_norm:", np.round(rn[2*n:], 3))
        print(f"    min={rn.min():.3f}, max={rn.max():.3f}, max/min={rn.max()/rn.min():.3f}")

    # 6. mpmath 80-digit verification
    print("\n=== 6. MPMATH 80-DIGIT EXACT VERIFICATION (EPR=0 & T_C===1.37) ===")
    from math import comb
    for name, zo, zn in [
        ("4-state linear chain", ["1"], ["0", "1"]),
        ("5-state EQ exact", ["1"], ["1e-3", "1e3"]),
        ("6-state EQ exact", ["1", "1"], ["1e-3", "1e3"]),
        ("30-state (n=7) MWC-sq EQ",
         [str(comb(7, k)) for k in range(8)],
         [str(mp.mpf(comb(7, k)) * mp.mpf(10)**(mp.mpf(6*k)/7 - 3)) for k in range(8)]),
    ]:
        tc_err, db_err = mp_verify_factorized(zo, zn, "1.37", "60", dps=80)
        print(f"  {name:26s}: max |T_C-tau|/tau = {tc_err:.3e}, max DB asym = {db_err:.3e}")
