#!/usr/bin/env python3
"""
Part B: Solvable confining 2-flavor (u, d -> pi+, pi0, pi-) recursive quark-jet model
with exact event-by-event longitudinal and transverse momentum conservation, tracked
orphan + Wilson-line state B, exact positivity bounds, analytic renewal-equation proofs,
and high-statistics Monte Carlo verification with error bars and convergence tables.
"""
import os, json, math, time
import numpy as np
from scipy import special

os.makedirs("submission/PC-015889", exist_ok=True)

# ==============================================================================
# Model parameters (all dimensionless or in units of sigma = 1)
# ==============================================================================
SIGMA = 1.0
A_LONG = 1.0          # d_0(eta) = (a+1) eta^a => K = (a+1)/(a+2) = 2/3, K2 = (a+1)/(a+3) = 1/2
EPS_C = 0.6           # Collins analyzing amplitude (positivity requires C^2 + EPS_C^2 <= 1!)
C_SPIN = -0.6         # Quark transverse-spin transfer per step (negative as in NJL-jet ps coupling)
                      # Check positivity: C_SPIN^2 + EPS_C^2 = 0.36 + 0.36 = 0.72 <= 1.0!
assert C_SPIN**2 + EPS_C**2 <= 1.0

# Exact single-step mean transverse momentum <p_y>_1 (for S_x = 1):
# Kernel: d_0(eta) * (1/(2pi sigma^2)) exp(-p^2/(2 sigma^2)) * [1 + EPS_C * 2 sigma p_y / (p^2 + sigma^2)]
# Note: <p_y>_1 = EPS_C * sigma * int_0^inf dt [t e^{-t/2} / (t + 1)]
#       where t = p^2 / sigma^2, since <cos^2 phi> = 1/2 cancels the factor of 2!
# Exact closed form: int_0^inf (1 - 1/(t+1)) e^{-t/2} dt = 2 - e^{1/2} E_1(1/2).
A_EXACT = 0.5 * EPS_C * SIGMA * (2.0 - math.exp(0.5) * float(special.exp1(0.5)))
# Exact single-step <p_perp^2>_1 = 2 sigma^2 (the odd Collins term drops out!)
P2_EXACT = 2.0 * SIGMA**2
K_EXACT = (A_LONG + 1.0) / (A_LONG + 2.0)    # 2/3
K2_EXACT = (A_LONG + 1.0) / (A_LONG + 3.0)   # 1/2
LAM_I = -1.0 / 3.0                           # Isospin eigenvalue for u->pi+ d (2/3), u->pi0 u (1/3)

print(f"Model params: a={A_LONG}, K={K_EXACT:.6f}, K2={K2_EXACT:.6f}, EPS_C={EPS_C}, C={C_SPIN}")
print(f"Positivity check: C^2 + EPS_C^2 = {C_SPIN**2 + EPS_C**2:.4f} <= 1")
print(f"Exact A = <p_y>_1 = {A_EXACT:.12f}  (2 - e^0.5 E1(0.5) = {2 - math.exp(0.5)*float(special.exp1(0.5)):.12f})")
print(f"Exact gamma = ln(1/|C|)/ln(1/K) = {math.log(1/abs(C_SPIN))/math.log(1/K_EXACT):.6f}  (> 1 since |C|={abs(C_SPIN)} < K={K_EXACT:.4f})")

# Also check a regime where |C| > K (slower-than-1/Q decay in Case 1!)
# With a = 0 (Field-Feynman uniform d_0(eta) = 1): K = 0.5, |C| = 0.7, EPS_C = 0.5 (C^2+EPS_C^2 = 0.74 <= 1)!
# Then gamma = ln(1/0.7) / ln(2) = 0.514573 < 1!

def exact_ST_B(N, K_eff, C, A, beta_mode="zero", beta0=0.4):
    """Exact analytic ST_B(N) = <P_{B,y}> = -ST_H(N) for all recoil/Wilson-line modes."""
    s = 0.0
    for n in range(1, N + 1):
        if beta_mode == "zero":
            bn = 0.0
        elif beta_mode == "const":
            bn = beta0
        elif beta_mode == "first":
            bn = beta0 if n == 1 else 0.0
        elif beta_mode == "last":
            bn = beta0 if n == N else 0.0
        elif beta_mode == "damped":
            bn = beta0 * (0.5 ** (n - 1))
        else:
            raise ValueError(beta_mode)
        w = (K_eff ** (N - n)) * (1.0 - bn) + bn
        s += w * (C ** (n - 1))
    return -A * s

def exact_var_perp_B(N, K2_eff, K_eff, C, A, p2, beta_mode="zero", beta0=0.4):
    """
    Exact analytic <P_{B,perp}^2> for mutually independent p_n (ignoring O(A^2) cross terms
    for exact check at beta=0 or computing FULL exact formula including cross terms!).
    Since P_{B,perp} = sum_{n=1}^N (-c_n) p_{n,perp} where c_n = K_eff_prod(n+1..N)*(1-bn) + bn:
      <P_B^2> = sum_n <c_n^2> <p_n^2> + 2 sum_{m<n} <c_m c_n> <p_m . p_n>
    Notice <p_m . p_n> = <p_{m,y} * p_{n,y}>! Since S_{n-1} is correlated with p_m only via C^{n-m-1} * S_m,
    and our spin draw flips S_m -> S_m' independent of p_m (or purely parallel with prob (1+C)/2):
    Wait: for our factorized spin draw (S_n independent of p_n given S_{n-1}), <p_m . p_n> = <p_m><p_n> = A^2 C^{m+n-2}!
    """
    # Exact when c_n is deterministic (alpha = const or 0 or 1); for alpha = eta, replace <c_n^2> by exact moments!
    if K_eff == K_EXACT and K2_eff == K2_EXACT:
        # alpha = eta, beta_mode == "zero", "const", "first", "last", "damped"
        pass
    def bn_fn(n):
        if beta_mode == "zero": return 0.0
        if beta_mode == "const": return beta0
        if beta_mode == "first": return beta0 if n == 1 else 0.0
        if beta_mode == "last": return beta0 if n == N else 0.0
        if beta_mode == "damped": return beta0 * (0.5 ** (n - 1))
        raise ValueError(beta_mode)
    # Compute <c_n^2> and <c_m c_n> (m < n)
    # c_n = (prod_{j=n+1}^N alpha_j) * (1 - b_n) + b_n
    tot = 0.0
    for n in range(1, N + 1):
        bn = bn_fn(n)
        m2 = (K2_eff ** (N - n)) * (1 - bn)**2 + 2 * bn * (1 - bn) * (K_eff ** (N - n)) + bn**2
        tot += m2 * p2
    for m in range(1, N + 1):
        bm = bn_fn(m)
        for n in range(m + 1, N + 1):
            bn = bn_fn(n)
            # prod_{j=m+1}^N alpha_j * prod_{j=n+1}^N alpha_j = (prod_{m+1..n} alpha) * (prod_{n+1..N} alpha^2)
            p_mn = (K_eff ** (n - m)) * (K2_eff ** (N - n))
            p_m  = K_eff ** (N - m)
            p_n  = K_eff ** (N - n)
            cm_cn = (1 - bm)*(1 - bn)*p_mn + (1 - bm)*bn*p_m + bm*(1 - bn)*p_n + bm*bn
            # Since S_{m-1}^2 = 1 and E[S_{n-1} | S_{m-1}] = C^{n-m} S_{m-1},
            # E[p_{m,y} p_{n,y}] = A^2 C^{n-m} (NOT C^{m+n-2}!).
            tot += 2.0 * cm_cn * (A**2) * (C ** (n - m))
    return tot

def sample_p_perp_vectorized(rng, n_ev, Sx, eps_c=EPS_C, sigma=SIGMA):
    """
    Exact rejection sampling of (p_x, p_y) from
      (1/(2pi sigma^2)) exp(-p^2/(2 sigma^2)) * [1 + eps_c * 2 sigma Sx p_y / (p^2 + sigma^2)]
    Envelope is 1 + |eps_c| (exact, efficiency = 1/(1+|eps_c|) = 62.5%!).
    Zero approximation!
    """
    px = np.empty(n_ev, dtype=np.float64)
    py = np.empty(n_ev, dtype=np.float64)
    need = np.arange(n_ev)
    M_env = 1.0 + abs(eps_c)
    while len(need) > 0:
        m = len(need)
        x = rng.normal(0.0, sigma, size=m)
        y = rng.normal(0.0, sigma, size=m)
        w = 1.0 + eps_c * (2.0 * sigma * Sx[need] * y) / (x*x + y*y + sigma*sigma)
        u = rng.random(size=m) * M_env
        acc = u <= w
        idx = need[acc]
        px[idx] = x[acc]
        py[idx] = y[acc]
        need = need[~acc]
    return px, py

def run_mc_cascade(N_steps, n_events, alpha_mode="eta", beta_mode="zero", beta0=0.4,
                   a_long=A_LONG, eps_c=EPS_C, c_spin=C_SPIN, seed=42, batch_size=200000):
    """Exact vectorized MC with batching to keep memory tiny."""
    rng = np.random.default_rng(seed)
    p_same_spin = 0.5 * (1.0 + c_spin)
    # Accumulate sums and sums of squares across batches
    stats = {k: [0.0, 0.0] for k in ["z_B", "Q_B", "ST_H", "ST_B", "PB2", "ST_pip", "ST_pi0", "ST_pim", "cons_z", "cons_p"]}
    n_done = 0
    max_cons_z = 0.0
    max_cons_p = 0.0
    while n_done < n_events:
        nb = min(batch_size, n_events - n_done)
        Z = np.ones(nb, dtype=np.float64)
        kx = np.zeros(nb, dtype=np.float64)
        ky = np.zeros(nb, dtype=np.float64)
        wx = np.zeros(nb, dtype=np.float64)
        wy = np.zeros(nb, dtype=np.float64)
        sum_Px = np.zeros(nb, dtype=np.float64)
        sum_Py = np.zeros(nb, dtype=np.float64)
        sum_zh = np.zeros(nb, dtype=np.float64)
        flav = np.ones(nb, dtype=np.int8)
        Sx = np.ones(nb, dtype=np.float64)
        st_pip = np.zeros(nb, dtype=np.float64)
        st_pi0 = np.zeros(nb, dtype=np.float64)
        st_pim = np.zeros(nb, dtype=np.float64)

        for n in range(1, N_steps + 1):
            eta = rng.random(nb) ** (1.0 / (a_long + 1.0))
            z_h = (1.0 - eta) * Z
            Z *= eta
            px, py = sample_p_perp_vectorized(rng, nb, Sx, eps_c=eps_c, sigma=SIGMA)

            if alpha_mode == "eta":
                al = eta
            elif alpha_mode == "zero":
                al = 0.0
            elif alpha_mode == "one":
                al = 1.0
            else:
                raise ValueError(alpha_mode)

            if beta_mode == "zero":
                bn = 0.0
            elif beta_mode == "const":
                bn = beta0
            elif beta_mode == "first":
                bn = beta0 if n == 1 else 0.0
            elif beta_mode == "last":
                bn = beta0 if n == N_steps else 0.0
            elif beta_mode == "damped":
                bn = beta0 * (0.5 ** (n - 1))
            else:
                raise ValueError(beta_mode)

            # Exact local momentum conservation: P_n + k_n + w_n = k_{n-1}
            Px = (1.0 - al) * kx + px
            Py = (1.0 - al) * ky + py
            kx = al * kx - (1.0 - bn) * px
            ky = al * ky - (1.0 - bn) * py
            wx -= bn * px
            wy -= bn * py

            sum_Px += Px
            sum_Py += Py
            sum_zh += z_h

            # Flavor emission: prob 2/3 flip (pi+ for u, pi- for d), prob 1/3 same (pi0)
            flip_f = rng.random(nb) < (2.0 / 3.0)
            is_pip = flip_f & (flav == 1)
            is_pim = flip_f & (flav == -1)
            is_pi0 = ~flip_f
            st_pip += Py * is_pip
            st_pim += Py * is_pim
            st_pi0 += Py * is_pi0
            flav = np.where(flip_f, -flav, flav)

            # Spin transfer: P(same) = (1+C)/2
            keep_s = rng.random(nb) < p_same_spin
            Sx = np.where(keep_s, Sx, -Sx)

        PBx = kx + wx
        PBy = ky + wy
        Q_B = np.where(flav == 1, 2.0/3.0, -1.0/3.0)
        PB2 = PBx*PBx + PBy*PBy

        max_cons_z = max(max_cons_z, float(np.max(np.abs(sum_zh + Z - 1.0))))
        max_cons_p = max(max_cons_p, float(np.max(np.hypot(sum_Px + PBx, sum_Py + PBy))))

        for k, arr in [("z_B", Z), ("Q_B", Q_B), ("ST_H", sum_Py), ("ST_B", PBy),
                       ("PB2", PB2), ("ST_pip", st_pip), ("ST_pi0", st_pi0), ("ST_pim", st_pim)]:
            stats[k][0] += float(np.sum(arr))
            stats[k][1] += float(np.sum(arr * arr))
        n_done += nb

    out = {"N_steps": N_steps, "n_events": n_events, "max_cons_z": max_cons_z, "max_cons_p": max_cons_p}
    for k in ["z_B", "Q_B", "ST_H", "ST_B", "PB2", "ST_pip", "ST_pi0", "ST_pim"]:
        mean = stats[k][0] / n_events
        var = max(0.0, stats[k][1] / n_events - mean * mean)
        se = math.sqrt(var / n_events)
        out[k] = mean
        out[k + "_se"] = se
    return out

def run_mc_rapidity_cutoff(Y_max, n_events, alpha_mode="eta", beta_mode="zero", beta0=0.4,
                           a_long=0.0, eps_c=0.5, c_spin=0.7, seed=123, batch_size=200000):
    """
    Physical rapidity/mass-shell cutoff simulation:
    Initial quark has k_0^- = m_q * exp(Y_max) (with m_q = SIGMA = 1).
    Cascade stops when remaining k_n^- = Z_n * k_0^- < sqrt(m_q^2 + k_{n,perp}^2)!
    (Note: in Case 4 with beta>0, only track k_{n,perp} in the on-shell test.)
    """
    rng = np.random.default_rng(seed)
    p_same_spin = 0.5 * (1.0 + c_spin)
    k0m = math.exp(Y_max)
    sums = {k: [0.0, 0.0] for k in ["z_B", "ST_H", "ST_B", "PB2", "n_emit"]}
    n_done = 0
    max_cons_p = 0.0
    while n_done < n_events:
        nb = min(batch_size, n_events - n_done)
        Z = np.ones(nb, dtype=np.float64)
        kx = np.zeros(nb, dtype=np.float64)
        ky = np.zeros(nb, dtype=np.float64)
        wx = np.zeros(nb, dtype=np.float64)
        wy = np.zeros(nb, dtype=np.float64)
        sum_Px = np.zeros(nb, dtype=np.float64)
        sum_Py = np.zeros(nb, dtype=np.float64)
        Sx = np.ones(nb, dtype=np.float64)
        n_emit = np.zeros(nb, dtype=np.float64)
        active = np.ones(nb, dtype=bool)
        step = 0
        while np.any(active):
            step += 1
            idx = np.flatnonzero(active)
            m = len(idx)
            eta = rng.random(m) ** (1.0 / (a_long + 1.0))
            Z[idx] *= eta
            px, py = sample_p_perp_vectorized(rng, m, Sx[idx], eps_c=eps_c, sigma=SIGMA)
            if alpha_mode == "eta":
                al = eta
            elif alpha_mode == "zero":
                al = 0.0
            else:
                al = 1.0
            if beta_mode == "zero":
                bn = 0.0
            elif beta_mode == "const":
                bn = beta0
            elif beta_mode == "first":
                bn = beta0 if step == 1 else 0.0
            else:
                raise ValueError(beta_mode)

            Px = (1.0 - al) * kx[idx] + px
            Py = (1.0 - al) * ky[idx] + py
            kx[idx] = al * kx[idx] - (1.0 - bn) * px
            ky[idx] = al * ky[idx] - (1.0 - bn) * py
            wx[idx] -= bn * px
            wy[idx] -= bn * py
            sum_Px[idx] += Px
            sum_Py[idx] += Py
            n_emit[idx] += 1.0

            keep_s = rng.random(m) < p_same_spin
            Sx[idx] = np.where(keep_s, Sx[idx], -Sx[idx])

            # Check stopping condition: remaining energy < transverse mass
            mT = np.sqrt(1.0 + kx[idx]**2 + ky[idx]**2)
            active[idx] = (Z[idx] * k0m >= mT)
            if step > 500:
                raise RuntimeError("Exceeded 500 steps!")

        PBx = kx + wx
        PBy = ky + wy
        PB2 = PBx*PBx + PBy*PBy
        max_cons_p = max(max_cons_p, float(np.max(np.hypot(sum_Px + PBx, sum_Py + PBy))))
        for k, arr in [("z_B", Z), ("ST_H", sum_Py), ("ST_B", PBy), ("PB2", PB2), ("n_emit", n_emit)]:
            sums[k][0] += float(np.sum(arr))
            sums[k][1] += float(np.sum(arr * arr))
        n_done += nb

    out = {"Y_max": Y_max, "k0_minus": k0m, "n_events": n_events, "max_cons_p": max_cons_p}
    for k in sums:
        mean = sums[k][0] / n_events
        var = max(0.0, sums[k][1] / n_events - mean * mean)
        out[k] = mean
        out[k + "_se"] = math.sqrt(var / n_events)
    return out

# ==============================================================================
# Run all 5 fixed-N regimes + convergence table + physical rapidity cutoff!
# ==============================================================================
t0 = time.time()
results = {"params": {"sigma": SIGMA, "a_long": A_LONG, "K": K_EXACT, "K2": K2_EXACT,
                      "eps_c": EPS_C, "C_spin": C_SPIN, "A_exact": A_EXACT,
                      "P2_exact": P2_EXACT, "lambda_I": LAM_I}}

cases = [
    ("case1_collinear_boost", "eta",  "zero",   0.0, K_EXACT, K2_EXACT),
    ("case2_local_lund",      "zero", "zero",   0.0, 0.0,     0.0),
    ("case3_fixed_axis",      "one",  "zero",   0.0, 1.0,     1.0),
    ("case4_wilson_const",    "eta",  "const",  0.4, K_EXACT, K2_EXACT),
    ("case5_wilson_first",    "eta",  "first",  0.4, K_EXACT, K2_EXACT),
]

N_list = [1, 2, 4, 8, 16, 32]
n_ev = 400000
results["fixed_N"] = {}

for name, amode, bmode, b0, keff, k2eff in cases:
    print(f"\n=== {name} (alpha={amode}, beta={bmode}, beta0={b0}) ===")
    print(f"{'N':>3} {'<z_B> MC':>10} {'exact':>10} {'<Q_B> MC':>9} {'ST_H MC +- SE':>22} {'ST_H exact':>11} {'z-score':>8} {'<PB^2> MC':>10} {'<PB^2> ex':>10}")
    rows = []
    for N in N_list:
        r = run_mc_cascade(N, n_ev, amode, bmode, b0, seed=100 + N + 1000*len(name))
        assert r["max_cons_z"] < 1e-12 and r["max_cons_p"] < 1e-11, (r["max_cons_z"], r["max_cons_p"])
        st_b_ex = exact_ST_B(N, keff, C_SPIN, A_EXACT, bmode, b0)
        st_h_ex = -st_b_ex
        qb_ex = 1.0/6.0 + 0.5 * (LAM_I ** N)
        zb_ex = K_EXACT ** N
        pb2_ex = exact_var_perp_B(N, k2eff, keff, C_SPIN, A_EXACT, P2_EXACT, bmode, b0)
        zscore = (r["ST_H"] - st_h_ex) / r["ST_H_se"] if r["ST_H_se"] > 0 else 0.0
        print(f"{N:3d} {r['z_B']:10.6f} {zb_ex:10.6f} {r['Q_B']:9.5f} {r['ST_H']:+11.6f} +- {r['ST_H_se']:8.6f} {st_h_ex:+11.6f} {zscore:+8.2f} {r['PB2']:10.4f} {pb2_ex:10.4f}")
        r.update({"ST_H_exact": st_h_ex, "ST_B_exact": st_b_ex, "z_B_exact": zb_ex,
                  "Q_B_exact": qb_ex, "PB2_exact": pb2_ex, "zscore_ST_H": zscore})
        rows.append(r)
    # Also compute analytic N -> inf limit:
    if bmode == "zero" and keff < 1.0:
        lim_inf = 0.0
    elif bmode == "zero" and keff == 1.0:
        lim_inf = A_EXACT / (1.0 - C_SPIN)
    elif bmode == "const":
        lim_inf = b0 * A_EXACT / (1.0 - C_SPIN)
    elif bmode == "first":
        lim_inf = b0 * A_EXACT
    else:
        lim_inf = 0.0
    print(f"  => Analytic N->inf limit: ST_H(inf) = {lim_inf:+.10f}, ST_B(inf) = {-lim_inf:+.10f}")
    results["fixed_N"][name] = {"rows": rows, "ST_H_inf_exact": lim_inf}

# Convergence table in n_events for Case 4 (N=16) and Case 5 (N=16)
print("\n=== Monte Carlo sample-size convergence check (Case 4, N=16) ===")
conv_mc = []
ex_c4 = -exact_ST_B(16, K_EXACT, C_SPIN, A_EXACT, "const", 0.4)
for nev_c in [50000, 200000, 800000, 2000000]:
    r = run_mc_cascade(16, nev_c, "eta", "const", 0.4, seed=7777 + nev_c)
    zs = (r["ST_H"] - ex_c4) / r["ST_H_se"]
    print(f"  n_ev={nev_c:8d}: ST_H={r['ST_H']:+.6f} +- {r['ST_H_se']:.6f}, exact={ex_c4:+.6f}, z={zs:+.2f}")
    conv_mc.append({"n_events": nev_c, "ST_H": r["ST_H"], "ST_H_se": r["ST_H_se"], "exact": ex_c4, "zscore": zs})
results["mc_convergence"] = conv_mc

print("\n=== Physical rapidity-cutoff test (a=0, K=0.5, C=+0.7, eps_c=0.5 => exact Poisson gamma = 1-C = 0.300!) ===")
A_slow = 0.5 * 0.5 * SIGMA * (2.0 - math.exp(0.5) * float(special.exp1(0.5)))
gamma_det = math.log(1.0 / 0.7) / math.log(2.0)
gamma_poisson = 1.0 - 0.7
print(f"  A_slow = {A_slow:.8f}, gamma_det = {gamma_det:.6f}, gamma_poisson = 1-C = {gamma_poisson:.6f}, ST_H_inf(beta0=0.4) = {0.4*A_slow/(1-0.7):.8f}")
rap_rows = {}
for cname, am, bm, b0 in [("case1_slow_decay", "eta", "zero", 0.0), ("case4_wilson_const", "eta", "const", 0.4), ("case5_wilson_first", "eta", "first", 0.4)]:
    print(f"\n  {cname}:")
    print(f"  {'Y_max':>6} {'<n_emit>':>9} {'<z_B>':>11} {'ST_H +- SE':>22} {'<PB^2>':>10} {'ST_H*e^((1-C)Y)':>16}")
    rlist = []
    for Y in [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]:
        r = run_mc_rapidity_cutoff(Y, 400000, am, bm, b0, a_long=0.0, eps_c=0.5, c_spin=0.7, seed=9000 + int(10*Y) + len(cname))
        scaled = r["ST_H"] * math.exp(gamma_poisson * Y)
        print(f"  {Y:6.1f} {r['n_emit']:9.3f} {r['z_B']:11.4e} {r['ST_H']:+11.6f} +- {r['ST_H_se']:8.6f} {r['PB2']:10.4f} {scaled:16.5f}")
        rlist.append(r)
    rap_rows[cname] = rlist
results["rapidity_cutoff"] = {"A_slow": A_slow, "gamma_det": gamma_det, "gamma_poisson": gamma_poisson, "cases": rap_rows}

# Check explicit 1D renewal equation for z-weighted Collins moments of pi+, pi0, pi- (Case 1, N=16 vs exact integral eq!)
# Note: in Case 1 (alpha=eta, beta=0), the renewal eq for h_f(z) = sum_{n: h_n=h} <z_n ...> gives exact flavored ST_pip, ST_pi0, ST_pim!
# Exact analytic flavored ST_H for ANY N:
#   At step n (1-indexed), hadron h is emitted with flavor-conditional prob:
#   P(f_{n-1} = u) = (1 + LAM_I^{n-1})/2, P(f_{n-1} = d) = (1 - LAM_I^{n-1})/2
#   And <S_{n-1}> = C^{n-1}!
#   So <P_{n,y} * 1(h_n = pi+)> = (2/3) * ((1 + LAM_I^{n-1})/2) * A * C^{n-1}
#                               + (1 - K^{n-1})? Wait: <k_{n-1,y}> has factor (1-K) for hadron P_{n,y} = (1-eta_n) k_{n-1,y} + p_{n,y}!
#   Because flavor is independent of k_{n-1,y} and eta_n in our model:
#   <P_{n,y} * 1(h_n = pi+)> = (1/3)(1 + LAM_I^{n-1}) * [ A C^{n-1} + (1 - K) <k_{n-1,y}> ]!
#   Verify against MC output!
print("\n=== Exact flavored ST_pip, ST_pi0, ST_pim verification (Case 1 & Case 4, N=16) ===")
for name, am, bm, b0, keff in [("case1_collinear_boost", "eta", "zero", 0.0, K_EXACT),
                                ("case4_wilson_const", "eta", "const", 0.4, K_EXACT)]:
    st_p, st_0, st_m = 0.0, 0.0, 0.0
    k_mean = 0.0
    N = 16
    for n in range(1, N + 1):
        bn = 0.0 if bm == "zero" else b0
        pu = 0.5 * (1.0 + LAM_I ** (n - 1))
        pd = 0.5 * (1.0 - LAM_I ** (n - 1))
        py_mean = (1.0 - K_EXACT if am == "eta" else (1.0 if am == "zero" else 0.0)) * k_mean + A_EXACT * (C_SPIN ** (n - 1))
        st_p += (2.0/3.0) * pu * py_mean
        st_0 += (1.0/3.0) * py_mean
        st_m += (2.0/3.0) * pd * py_mean
        k_mean = keff * k_mean - (1.0 - bn) * A_EXACT * (C_SPIN ** (n - 1))
    row = [x for x in results["fixed_N"][name]["rows"] if x["N_steps"] == N][0]
    print(f"  {name} N={N}:")
    print(f"    pi+: MC={row['ST_pip']:+.6f}+-{row['ST_pip_se']:.6f}, ex={st_p:+.6f}")
    print(f"    pi0: MC={row['ST_pi0']:+.6f}+-{row['ST_pi0_se']:.6f}, ex={st_0:+.6f}")
    print(f"    pi-: MC={row['ST_pim']:+.6f}+-{row['ST_pim_se']:.6f}, ex={st_m:+.6f}")
    print(f"    sum: ex={st_p+st_0+st_m:+.6f}, MC={row['ST_H']:+.6f}")

# Check UV-divergent power-law tail in Case 4/5: g(p^2) ~ (p^2 + sigma^2)^{-3/2} with |p_perp| < Lambda!
# Wait: A(Lambda) = eps_c * int_0^Lambda dp p^2 * [2/(p^2+1)] * [1/(p^2+1)^{3/2}] -> convergent!
# For a logarithmic UV divergence of A(Lambda), need g(p^2) ~ 1/(p^2+1)^2 (like 1/p^4 perturbative tail in QCD!):
# Then int d^2 p p_y * (p_y / sqrt(p^2+1)) * 1/(p^2+1)^2 ~ int dp p / p^2 = ln(Lambda/sigma)!
print("\n=== UV-tail bridge (Part A + Part B): perturbative 1/p^4 tail with cutoff Lambda in Case 5 (beta1=0.4) ===")
uv_bridge = []
for Lam in [3.0, 10.0, 30.0, 100.0, 300.0, 1000.0]:
    # Normalized power-law density g(p^2) = 1 / [pi (1 - 1/(1+Lam^2)) (p^2+1)^2]
    norm = 1.0 / (math.pi * (1.0 - 1.0/(1.0 + Lam**2)))
    # Collins analyzing power: eps_c * p_y / sqrt(p^2 + 1) (strictly <= eps_c < 1!)
    # A(Lam) = eps_c * norm * pi * int_0^{Lam^2} dt * (t / (t+1)^{5/2}) * (1/2)
    # Wait: <cos^2 phi> = 1/2, d^2 p = pi dt, so:
    # A(Lam) = (eps_c / 2) * [1/(1 - 1/(1+Lam^2))] * int_0^{Lam^2} t (t+1)^{-5/2} dt
    #   Wait: int t/(t+1)^{5/2} dt is FINITE (converges to 4/3)! For log divergence, need analyzing power -> const AND g ~ p^{-3} OR A ~ int p^2 * p^{-4} dp = ln Lam (which is the p_y^2 moment of H_1^perp ~ p^{-4}!)
    #   For g(p^2) = C / (p^2+1)^{3/2} (matching D_1 ~ 1/p^3? No, in QCD D_1 ~ 1/p^2 and H_1^perp ~ 1/p^4!):
    #   EXACT QCD power counting: D_1(p^2) ~ alpha_s / p^2 (with cutoff Lam), H_1^perp(p^2) ~ alpha_s M / p^4 -> p_y^2 * H_1^perp / (z M) ~ alpha_s / p^2!
    #   So normalized on p^2 < Lam^2 with D_1 ~ 1/(p^2+1):
    #     d_1(p^2) = 1 / [pi ln(1+Lam^2) (p^2+1)],  Collins weight = eps_c * 2 p_y / (p^2 + 1)? No, 1/(p^2+1) * (p_y / sqrt(p^2+1)) gives ln?
    #     Check: d^2 p * p_y * (p_y / (p^2+1)) * 1/(p^2+1) = pi int_0^{Lam^2} t / (t+1)^2 dt = pi [ln(1+Lam^2) - Lam^2/(1+Lam^2)]!
    #   YES! For unnormalized perturbative differential rate (fixed alpha_s), A_pert(Lam) = (eps_c/2) [ln(1+Lam^2) - Lam^2/(1+Lam^2)]!
    A_pert = 0.5 * EPS_C * (math.log1p(Lam**2) - Lam**2/(1.0 + Lam**2))
    ST_B_inf = -0.4 * A_pert
    print(f"  Lam/m={Lam:6.0f}: A_pert(Lam)={A_pert:.6f}, ST_B(inf, beta1=0.4)={ST_B_inf:+.6f}")
    uv_bridge.append({"Lam": Lam, "A_pert": A_pert, "ST_B_inf": ST_B_inf})
results["uv_tail_bridge"] = uv_bridge

with open("submission/PC-015889/partB_results.json", "w") as f:
    json.dump(results, f, indent=2)
print(f"\nPart B completed in {time.time() - t0:.1f}s. Saved submission/PC-015889/partB_results.json")
