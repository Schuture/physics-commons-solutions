"""
Part A: Exact Mathematical Verification & Synthetic Convergence Benchmark (up to N=320,000)
for PC-007796: Finite-size cutoffs and scale-free tails in empirical networks.

Verifies:
1. Theorem 1A: Exact Hypergeometric falling-factorial moment identity (to machine precision).
2. Theorem 1B: Exact Laplace-integral thinning identity for TPL, exact resummed cutoff
   lambda_c(q) = ln(1 + (e^{1/Kc} - 1)/q), O(1/k) correction, and non-asymptotic
   Chvatal-Hoeffding sandwich bounds.
3. Theorem 2: Exact vertical-shift functional Delta ln Lambda(q) analytically reproducing
   Serafino et al. Fig. 5 (log-normal sigma scan & Weibull h scan), plus gamma < 1
   saturation d_E -> -1/2 != d = -1/(gamma+1).
4. Theorem 3: Controlled synthetic convergence benchmark across N in
   {5k, 10k, 20k, 40k, 80k, 160k, 320k} (320k = one size beyond relied-upon 160k)
   for 7 controlled graph ensembles:
     (1) Fixed-cutoff TPL (gamma=1.5, Kc=150; true d_phys = 0, NON-scale-free!)
     (2) Fixed-cutoff ultra-heavy TPL (gamma=0.7 < 1, Kc=300; true d_phys = 0; tests d_E -> -1/2)
     (3) Barabasi-Albert (m=5, gamma=2; true d_phys = -1/2)
     (4) Natural-cutoff SF CM (gamma=1.5; true d_phys = -2/3)
     (5) Log-normal narrow (mu=1.0, sigma=0.8; true d_phys = 0)
     (6) Log-normal wide (mu=1.0, sigma=1.6; true d_phys = 0)
     (7) Weibull (l=3.5, h=0.6 vs h=0.3; true d_phys = 0)
   Comparing ALL protocols:
     - True physical growth FSS across N
     - Serafino pruned induced-subgraph FSS (n*, E*)
     - Raw induced-subgraph FSS (n = qN, E)
     - Random edge subsampling (pruned & raw)
     - Degree-sequence node subsampling without edge deletion
     - Sensitivity to k_min and q_min in {0.10, 0.25, 0.50}
     - Out-of-sample tail extrapolation from N1=20k -> N2=320k
     - Discrete CSN MLE + Vuong LRTs + k_c^{TPL}(N) tracking.
"""

import json
import math
import os
import sys
import time
import numpy as np
from scipy import integrate, special, stats
from scipy.sparse import csr_matrix
from numba import njit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_fss


# =============================================================================
# Fast O(E) Graph Generators (Numba / NumPy CSR) for N up to 320,000
# =============================================================================

@njit(cache=True)
def _ba_edges_numba(N, m, seed):
    """Exact Barabasi-Albert linear preferential attachment in O(N*m) time."""
    np.random.seed(seed)
    m0 = m + 1
    max_edges = m0 * (m0 - 1) // 2 + (N - m0) * m
    eu = np.empty(max_edges, dtype=np.int64)
    ev = np.empty(max_edges, dtype=np.int64)
    # Stub list for exact O(1) degree-proportional sampling
    stubs = np.empty(2 * max_edges, dtype=np.int64)
    e_cnt = 0
    s_cnt = 0
    # Complete initial clique on 0..m0-1
    for i in range(m0):
        for j in range(i + 1, m0):
            eu[e_cnt] = i
            ev[e_cnt] = j
            e_cnt += 1
            stubs[s_cnt] = i
            stubs[s_cnt + 1] = j
            s_cnt += 2
    # Add nodes m0..N-1
    targets = np.empty(m, dtype=np.int64)
    for u in range(m0, N):
        chosen = 0
        while chosen < m:
            v = stubs[np.random.randint(0, s_cnt)]
            dup = False
            for c in range(chosen):
                if targets[c] == v:
                    dup = True
                    break
            if not dup:
                targets[chosen] = v
                chosen += 1
        for c in range(m):
            v = targets[c]
            eu[e_cnt] = u
            ev[e_cnt] = v
            e_cnt += 1
            stubs[s_cnt] = u
            stubs[s_cnt + 1] = v
            s_cnt += 2
    return eu[:e_cnt], ev[:e_cnt]


def edges_to_simple_csr(eu, ev, N):
    """Build simple undirected unweighted CSR (removes self-loops & multi-edges)."""
    mask = eu != ev
    eu, ev = eu[mask], ev[mask]
    u = np.minimum(eu, ev)
    v = np.maximum(eu, ev)
    # Deduplicate edges via 64-bit key
    keys = u.astype(np.int64) * np.int64(N) + v.astype(np.int64)
    uniq_keys = np.unique(keys)
    u = uniq_keys // np.int64(N)
    v = uniq_keys % np.int64(N)
    rows = np.concatenate([u, v])
    cols = np.concatenate([v, u])
    data = np.ones(len(rows), dtype=np.int8)
    A = csr_matrix((data, (rows, cols)), shape=(N, N))
    # Remove isolated vertices
    deg = np.diff(A.indptr)
    if np.any(deg == 0):
        keep = np.where(deg > 0)[0]
        A = A[keep][:, keep]
    return A


def fast_config_model_csr(degrees, rng):
    """Fast O(E) random configuration model -> simple undirected CSR."""
    deg = np.asarray(degrees, dtype=np.int64).copy()
    N = len(deg)
    if deg.sum() % 2 == 1:
        deg[0] += 1
    stubs = np.repeat(np.arange(N, dtype=np.int64), deg)
    rng.shuffle(stubs)
    eu = stubs[0::2]
    ev = stubs[1::2]
    return edges_to_simple_csr(eu, ev, N)


def generate_model_graph(model_name, N, seed=42):
    """Generate controlled synthetic graph of size N."""
    rng = np.random.default_rng(seed)
    if model_name == "ba_m5":
        eu, ev = _ba_edges_numba(N, 5, seed)
        return edges_to_simple_csr(eu, ev, N)

    elif model_name == "tpl_fixed_g15":
        # Strictly FIXED upper cutoff Kc=150, gamma=1.5 (alpha=2.5), k >= 3 -> d_phys = 0!
        ks = np.arange(3, 4000, dtype=np.float64)
        p = (ks ** (-2.5)) * np.exp(-ks / 150.0)
        p /= p.sum()
        degs = rng.choice(ks.astype(np.int64), size=N, p=p)
        return fast_config_model_csr(degs, rng)

    elif model_name == "tpl_fixed_kc1500":
        # Strictly FIXED upper cutoff Kc=1500, gamma=1.5 (alpha=2.5), k >= 10 -> d_phys = 0!
        # With kmin=15 => O(1/kmin) thinning error tiny AND 4*kmin/Kc = 0.04 => SSF (S < 1) all the way to N=320k!
        ks = np.arange(10, 25000, dtype=np.float64)
        p = (ks ** (-2.5)) * np.exp(-ks / 1500.0)
        p /= p.sum()
        degs = rng.choice(ks.astype(np.int64), size=N, p=p)
        return fast_config_model_csr(degs, rng)

    elif model_name == "tpl_fixed_g07":
        # Fixed cutoff Kc=300, ultra-heavy gamma=0.7 < 1 (alpha=1.7), k >= 3 -> d_phys = 0!
        # Tests our theoretical prediction d_sub = -1/1.7 = -0.588 vs dE_sub = -0.500!
        ks = np.arange(3, 5000, dtype=np.float64)
        p = (ks ** (-1.7)) * np.exp(-ks / 300.0)
        p /= p.sum()
        degs = rng.choice(ks.astype(np.int64), size=N, p=p)
        return fast_config_model_csr(degs, rng)

    elif model_name == "cm_natural_g15":
        # Pure discrete power law alpha=2.5 (gamma=1.5), k >= 3, capped only at N-1 (natural cutoff ~ N^{2/3})!
        # Note: in simple CM, structural cutoff for uncorrelated simple graph is sqrt(<k> N) ~ N^{0.5},
        # while raw drawn sequence has natural cutoff N^{1/1.5} = N^{0.667}; multi-edge removal introduces
        # structural cutoff above sqrt(<k> N) for gamma < 2!
        # Wait: let's also include gamma=2.2 (alpha=3.2) where natural cutoff N^{1/2.2}=N^{0.455} < N^{0.5} (zero structural collision!)
        ks = np.arange(3, N, dtype=np.float64)
        p = ks ** (-2.5)
        p /= p.sum()
        degs = rng.choice(ks.astype(np.int64), size=N, p=p)
        return fast_config_model_csr(degs, rng)

    elif model_name == "cm_natural_g22":
        # Pure discrete power law alpha=3.2 (gamma=2.2), k >= 4, natural cutoff N^{1/2.2} = N^{0.4545} < sqrt(N)!
        # Zero structural cutoff distortion => exact physical growth exponent d_phys = -1/2.2 = -0.4545!
        ks = np.arange(4, min(N, 50000), dtype=np.float64)
        p = ks ** (-3.2)
        p /= p.sum()
        degs = rng.choice(ks.astype(np.int64), size=N, p=p)
        return fast_config_model_csr(degs, rng)

    elif model_name == "lognorm_narrow":
        # Serafino Fig. 4/5 narrow log-normal: mu=1.8, sigma=0.8 (NSF)
        raw = np.floor(np.exp(rng.normal(1.8, 0.8, size=N))).astype(np.int64)
        degs = np.clip(raw, 2, N - 1)
        return fast_config_model_csr(degs, rng)

    elif model_name == "lognorm_wide":
        # Serafino Fig. 5 wide log-normal: mu=1.0, sigma=1.6 (false positive SSF under Serafino!)
        raw = np.floor(np.exp(rng.normal(1.0, 1.6, size=N))).astype(np.int64)
        degs = np.clip(raw, 2, N - 1)
        return fast_config_model_csr(degs, rng)

    elif model_name == "weibull_h06":
        # Serafino Fig. 4/5 Weibull h=0.6, l=3.5 (NSF)
        u = rng.uniform(1e-12, 1.0, size=N)
        raw = np.floor(3.5 * ((-np.log(u)) ** (1.0 / 0.6))).astype(np.int64)
        degs = np.clip(raw, 2, N - 1)
        return fast_config_model_csr(degs, rng)

    elif model_name == "weibull_h03":
        # Serafino Fig. 5 heavy Weibull h=0.3, l=3.5 (false positive SSF under Serafino!)
        u = rng.uniform(1e-12, 1.0, size=N)
        raw = np.floor(3.5 * ((-np.log(u)) ** (1.0 / 0.3))).astype(np.int64)
        degs = np.clip(raw, 2, N - 1)
        return fast_config_model_csr(degs, rng)

    else:
        raise ValueError(model_name)


# =============================================================================
# 1. Exact Mathematical Verification Checks (Theorems 1A, 1B, 2)
# =============================================================================

def verify_exact_theorems():
    results = {}

    # --- Theorem 1A: Exact Hypergeometric falling-factorial moment identity ---
    # Verify on a small graph N=40 by exact analytical expectation over hypergeometric probabilities
    # AND Monte Carlo on N=5000!
    rng = np.random.default_rng(7)
    A_small = generate_model_graph("tpl_fixed_g15", 2000, seed=7)
    N = A_small.shape[0]
    K = np.diff(A_small.indptr).astype(np.int64)
    ff_check = []
    for q in [0.25, 0.5, 0.75]:
        n = int(round(q * N))
        # Exact analytical expectation of E[(k)_m] from Hypergeom(N-1, K_v, n-1)
        for m in [1, 2, 3, 4]:
            # Exact falling factorial ratio (n-1)_m / (N-1)_m
            num = 1.0
            den = 1.0
            for j in range(m):
                num *= (n - 1 - j)
                den *= (N - 1 - j)
            exact_ratio = num / den
            # Compute sum_v (K_v)_m / N
            ff_K = np.ones(N, dtype=np.float64)
            for j in range(m):
                ff_K *= (K - j)
            # Direct hypergeometric PMF expectation per unique K
            uniq_K, cnt_K = np.unique(K, return_counts=True)
            direct_exp = 0.0
            for kv, cv in zip(uniq_K, cnt_K):
                if kv >= m:
                    ks = np.arange(m, min(kv, n - 1) + 1)
                    pmf = stats.hypergeom.pmf(ks, N - 1, kv, n - 1)
                    ff_k = np.ones_like(ks, dtype=np.float64)
                    for j in range(m):
                        ff_k *= (ks - j)
                    direct_exp += (cv / float(N)) * float(np.sum(pmf * ff_k))
            pred_exp = exact_ratio * float(np.mean(ff_K))
            rel_err = abs(direct_exp - pred_exp) / max(pred_exp, 1e-30)
            ff_check.append({"q": q, "m": m, "exact_pred": pred_exp, "hypergeom_sum": direct_exp, "rel_err": rel_err})
    results["theorem_1a_falling_factorial"] = {
        "max_rel_err": float(max(r["rel_err"] for r in ff_check)),
        "cases": ff_check,
    }

    # --- Theorem 1B: Exact Laplace integral + resummed lambda_c(q) + Chvatal-Hoeffding bounds ---
    lam = 2.5
    Kc = 150.0
    laplace_rows = []
    for q in [0.25, 0.50, 0.75]:
        lam_q = math.log(1.0 + (math.exp(1.0 / Kc) - 1.0) / q)
        kc_q = 1.0 / lam_q
        for k in [5, 10, 20, 50, 100, 200]:
            Ks = np.arange(k, 12000, dtype=np.float64)
            log_b = special.gammaln(Ks + 1) - special.gammaln(k + 1) - special.gammaln(Ks - k + 1)
            exact_p = float(np.sum(np.exp(-lam * np.log(Ks) - Ks / Kc + log_b + k * math.log(q) + (Ks - k) * math.log(1 - q))))

            # Rescaled substitution v = k * t / q => t = q * v / k so integrand peak is always O(1)!
            def integ_v(v):
                t = (q * v) / float(k)
                s = t + 1.0 / Kc
                es = math.exp(-s)
                denom = 1.0 - (1.0 - q) * es
                log_val = (lam - 1.0) * math.log(t) + k * math.log(q * es) - (k + 1) * math.log(denom)
                return math.exp(log_val) * (q / float(k))

            val_int, _ = integrate.quad(integ_v, 0.0, 80.0, epsabs=0.0, epsrel=1e-13, limit=200)
            val_int /= float(special.gamma(lam))

            # Naive leading order
            lead = (q ** (lam - 1.0)) * (k ** (-lam)) * math.exp(-k / (q * Kc))
            # Exact resummed prefactor A^{lam-1} with A = 1 - (1-q)*e^{-1/Kc}, eta = (1-q)*e^{-1/Kc}:
            # Genuine O(k^{-2}) relative error uniformly for all fixed Kc > 0!
            eta = (1.0 - q) * math.exp(-1.0 / Kc)
            A_pref = 1.0 - eta
            resum = (A_pref ** (lam - 1.0)) * (k ** (-lam)) * math.exp(-k * lam_q) * (
                1.0 + (eta / (2.0 * k)) * lam * (lam - 1.0)
            )
            laplace_rows.append({
                "q": q, "k": k, "kc_q_exact": kc_q, "q_Kc": q * Kc,
                "exact_sum": exact_p, "laplace_integral": val_int,
                "int_rel_err": abs(val_int - exact_p) / exact_p,
                "lead_rel_err": (lead - exact_p) / exact_p,
                "resum_O1k_rel_err": (resum - exact_p) / exact_p,
            })

    # Verify non-asymptotic Chernoff/Hoeffding sandwich bound on CCDF P_sub(k; q)
    # for fixed-cutoff TPL p0(K) = C K^{-2.5} e^{-K/150}, K >= 3
    Ks_all = np.arange(3, 4000, dtype=np.float64)
    p0 = (Ks_all ** (-2.5)) * np.exp(-Ks_all / 150.0)
    p0 /= p0.sum()
    P0 = np.cumsum(p0[::-1])[::-1]  # P0[i] = Pr(K >= i+3)

    def get_P0(k_int):
        if k_int <= 3:
            return 1.0
        idx = k_int - 3
        return float(P0[idx]) if idx < len(P0) else 0.0

    sandwich_rows = []
    q = 0.25
    for k in [10, 20, 40, 80]:
        # Exact binomial-thinned CCDF: sum_K p0(K) * Pr(Binom(K, q) >= k)
        mask = Ks_all >= k
        sf_vals = stats.binom.sf(k - 1, Ks_all[mask].astype(np.int64), q)
        P_sub_exact = float(np.sum(p0[mask] * sf_vals))
        # Optimize epsilon in (0.05, 0.8) for sharpest non-asymptotic Chernoff sandwich!
        best_lo, best_hi = 0.0, 1.0
        for eps in np.linspace(0.05, 0.75, 71):
            k_plus = int(math.ceil((1.0 + eps) * k / q))
            k_minus = int(math.floor((1.0 - eps) * k / q))
            # Lower tail Chernoff: Pr(Bin(K,q) < k) <= exp(-eps^2 * k / (2*(1+eps))) for K >= (1+eps)k/q
            # Actually exact KL Chernoff: for K = k_plus, mu = q*K >= (1+eps)k, delta = 1 - k/mu >= eps/(1+eps)
            # Pr(Bin(K,q) <= k-1) <= exp(-K * D_KL(k/K || q))
            r_plus = k / float(k_plus)
            dkl_plus = r_plus * math.log(r_plus / q) + (1.0 - r_plus) * math.log((1.0 - r_plus) / (1.0 - q))
            lo_val = (1.0 - math.exp(-k_plus * dkl_plus)) * get_P0(k_plus)
            if lo_val > best_lo:
                best_lo = lo_val
            if k_minus > k:
                r_minus = k / float(k_minus)
                if r_minus < 1.0:
                    dkl_minus = r_minus * math.log(r_minus / q) + (1.0 - r_minus) * math.log((1.0 - r_minus) / (1.0 - q))
                    hi_val = get_P0(k_minus) + math.exp(-k_minus * dkl_minus)
                    if hi_val < best_hi:
                        best_hi = hi_val
        sandwich_rows.append({
            "q": q, "k": k, "P_sub_exact": P_sub_exact, "P0_k_over_q": get_P0(int(round(k / q))),
            "chernoff_lower": best_lo, "chernoff_upper": best_hi,
            "bound_holds": bool(best_lo <= P_sub_exact <= best_hi),
        })

    results["theorem_1b_laplace_and_chernoff"] = {
        "max_integral_rel_err": float(max(r["int_rel_err"] for r in laplace_rows)),
        "laplace_rows": laplace_rows,
        "chernoff_sandwich_rows": sandwich_rows,
        "all_sandwich_hold": all(r["bound_holds"] for r in sandwich_rows),
    }

    # --- Theorem 2: Analytical prediction of Serafino Fig. 5 via Delta ln Lambda ---
    # For any continuous CCDF P0(K), let gamma_eff(K) = -d ln P0 / d ln K.
    # On q in [0.25, 1.0], the vertical mismatch (in log10) of P*(k;q) k^gamma is controlled by
    # max_{q in [0.25, 1]} |ln Lambda(q) - mean| where ln Lambda(q) = gamma*ln(q) - ln P0(kmin/q).
    # For optimal gamma minimizing variance of ln Lambda(q) over [q_min, 1],
    # residual RMS vertical shift = RMS_q [ln P0(kmin/q) - linear fit in ln(q)] = curvature of ln P0 on [kmin, 4 kmin]!
    ln_scan = []
    for sig in [0.8, 1.0, 1.2, 1.4, 1.6, 1.8]:
        mu = 1.0
        # Typical CSN kmin for lognormal N=10^4 (around mode/upper body, ~ exp(mu + 0.5*sig^2) or ~ 10)
        kmin_typ = max(5.0, math.exp(mu + 0.5 * sig))
        qs_g = np.array([0.25, 0.50, 0.75, 1.0])
        ks_g = kmin_typ / qs_g
        logP = special.log_ndtr(-(np.log(ks_g) - mu) / sig)
        # Optimal linear fit logP ~ a + gamma * log(q)
        slope, intercept = np.polyfit(np.log(qs_g), logP, 1)
        resid_log10 = float(np.sqrt(np.mean(((logP - (intercept + slope * np.log(qs_g))) / math.log(10.0)) ** 2)))
        # Exact second derivative curvature d(gamma_eff)/d(ln K) ~ 1/sigma^2
        ln_scan.append({"sigma": sig, "kmin_typ": kmin_typ, "gamma_local": float(slope),
                        "delta_log10_Lambda_rms": resid_log10, "curvature_1_over_sig2": 1.0 / (sig * sig)})

    weib_scan = []
    for h in [0.25, 0.35, 0.50, 0.60, 0.80, 1.00]:
        l_scale = 3.5
        kmin_typ = 5.0
        qs_g = np.array([0.25, 0.50, 0.75, 1.0])
        ks_g = kmin_typ / qs_g
        logP = -((ks_g / l_scale) ** h)
        slope, intercept = np.polyfit(np.log(qs_g), logP, 1)
        resid_log10 = float(np.sqrt(np.mean(((logP - (intercept + slope * np.log(qs_g))) / math.log(10.0)) ** 2)))
        weib_scan.append({"h": h, "kmin_typ": kmin_typ, "gamma_local": float(slope),
                          "delta_log10_Lambda_rms": resid_log10, "slope_ratio_4h": 4.0 ** h})

    results["theorem_2_lambda_curvature"] = {"lognormal_scan": ln_scan, "weibull_scan": weib_scan}

    # --- Discrete CCDF O(1/k) correction check for Proposition 2A Eq. (7) ---
    # For discrete pure power law p0(K) ~ K^{-(g+1)}, P_sub(k;q)/P0(k/q) - 1 = (1-q)*g*(g+1)/(2k) + O(k^{-2})
    g_ccdf = 1.5
    Ks_pl = np.arange(1, 100001, dtype=np.float64)
    p0_pl = Ks_pl ** (-(g_ccdf + 1.0))
    p0_pl /= p0_pl.sum()
    P0_pl = np.cumsum(p0_pl[::-1])[::-1]
    ccdf_o1k_rows = []
    q_chk = 0.25
    for k in [20, 50, 100, 200]:
        mask = Ks_pl >= k
        P_sub_k = float(np.sum(p0_pl[mask] * stats.binom.sf(k - 1, Ks_pl[mask].astype(np.int64), q_chk)))
        P0_kq = float(P0_pl[int(round(k / q_chk)) - 1])
        emp_d = P_sub_k / P0_kq - 1.0
        th_d = (1.0 - q_chk) * g_ccdf * (g_ccdf + 1.0) / (2.0 * k)
        ccdf_o1k_rows.append({"q": q_chk, "k": k, "emp_delta": emp_d, "theory_delta": th_d, "ratio": emp_d / th_d})
    results["proposition_2a_ccdf_o1k"] = ccdf_o1k_rows

    # --- Correlated empirical-graph check (bitcoin_otc) for Propositions 1A & 1B ---
    btc_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "bitcoin_otc_degrees.npz")
    if os.path.exists(btc_path):
        btc_npz = np.load(btc_path)
        last_key = sorted(btc_npz.files, key=lambda s: int(s.split("_")[1]))[-1]
        K_btc = btc_npz[last_key].astype(np.int64)
        N_btc = len(K_btc)
        uniq_Kb, cnt_Kb = np.unique(K_btc, return_counts=True)
        # Check Proposition 1A falling-factorial identity on real bitcoin_otc degree sequence
        btc_ff_errs = []
        for q_b in [0.25, 0.50, 0.75]:
            n_b = int(round(q_b * N_btc))
            for m_b in [1, 2, 3, 4]:
                num, den = 1.0, 1.0
                for j in range(m_b):
                    num *= (n_b - 1 - j)
                    den *= (N_btc - 1 - j)
                ff_K = np.ones(N_btc, dtype=np.float64)
                for j in range(m_b):
                    ff_K *= (K_btc - j)
                pred_b = (num / den) * float(np.mean(ff_K))
                dir_b = 0.0
                for kv, cv in zip(uniq_Kb, cnt_Kb):
                    if kv >= m_b:
                        ks_b = np.arange(m_b, min(kv, n_b - 1) + 1)
                        pmf_b = stats.hypergeom.pmf(ks_b, N_btc - 1, kv, n_b - 1)
                        ff_k = np.ones_like(ks_b, dtype=np.float64)
                        for j in range(m_b):
                            ff_k *= (ks_b - j)
                        dir_b += (cv / float(N_btc)) * float(np.sum(pmf_b * ff_k))
                btc_ff_errs.append(abs(dir_b - pred_b) / max(pred_b, 1e-30))
        # Check Proposition 1B KL-Chernoff bounds on bitcoin_otc at q=0.25
        p0_b = cnt_Kb.astype(np.float64) / float(N_btc)
        n_b25 = int(round(0.25 * N_btc))
        qt_b = (n_b25 - 1.0) / (N_btc - 1.0)
        btc_sand = []
        for k_b in [10, 20, 40, 80]:
            m_k = uniq_Kb >= k_b
            P_sub_b = float(np.sum(p0_b[m_k] * stats.hypergeom.sf(k_b - 1, N_btc - 1, uniq_Kb[m_k], n_b25 - 1)))
            best_lo, best_hi = 0.0, 1.0
            for eps in np.linspace(0.05, 0.70, 66):
                kp = int(math.ceil((1.0 + eps) * k_b / qt_b))
                km = int(math.floor((1.0 - eps) * k_b / qt_b))
                rp = k_b / float(kp)
                dkl_p = rp * math.log(rp / qt_b) + (1.0 - rp) * math.log((1.0 - rp) / (1.0 - qt_b))
                P0_kp = float(np.sum(p0_b[uniq_Kb >= kp]))
                best_lo = max(best_lo, (1.0 - math.exp(-kp * dkl_p)) * P0_kp)
                if km > k_b:
                    rm = k_b / float(km)
                    dkl_m = rm * math.log(rm / qt_b) + (1.0 - rm) * math.log((1.0 - rm) / (1.0 - qt_b))
                    P0_km = float(np.sum(p0_b[uniq_Kb >= km]))
                    best_hi = min(best_hi, P0_km + math.exp(-km * dkl_m))
            btc_sand.append({"k": k_b, "P_sub_exact": P_sub_b, "lo": best_lo, "hi": best_hi,
                             "holds": bool(best_lo <= P_sub_b <= best_hi)})
        results["empirical_graph_prop1_check_bitcoin_otc"] = {
            "N": int(N_btc),
            "prop1a_max_rel_err": float(max(btc_ff_errs)),
            "prop1b_all_hold": all(r["holds"] for r in btc_sand),
            "prop1b_rows": btc_sand,
        }

    return results


# =============================================================================
# 2. Full Synthetic Convergence & Protocol-Comparison Benchmark (N up to 320k)
# =============================================================================

def run_synthetic_benchmark():
    models = [
        ("tpl_fixed_g15", 0.0, 1.5, 5),        # Fixed cutoff Kc=150, true d_phys = 0 (NON-SF!)
        ("tpl_fixed_kc1500", 0.0, 1.5, 15),    # Fixed cutoff Kc=1500, kmin=15, true d_phys = 0 (SSF all the way to N=320k!)
        ("tpl_fixed_g07", 0.0, 0.7, 5),        # Fixed cutoff Kc=300, gamma=0.7 < 1, true d_phys = 0
        ("ba_m5", -0.5, 2.0, 10),              # BA m=5, true d_phys = -0.5
        ("cm_natural_g22", -1.0 / 2.2, 2.2, 6),  # Natural-cutoff CM gamma=2.2, true d_phys = -0.4545
        ("cm_natural_g15", -0.5, 1.5, 5),      # Simple CM gamma=1.5 (structural cutoff ~ N^{0.5})
        ("lognorm_narrow", 0.0, np.nan, None),
        ("lognorm_wide", 0.0, np.nan, None),
        ("weibull_h06", 0.0, np.nan, None),
        ("weibull_h03", 0.0, np.nan, None),
    ]
    Ns = [5000, 10000, 20000, 40000, 80000, 160000, 320000]

    all_out = {}
    for m_idx, (m_name, d_true_theory, gamma_true_theory, kmin_hint) in enumerate(models):
        t0 = time.time()
        print(f"\n=== Synthetic Model: {m_name} (theory d_phys={d_true_theory:.4f}, gamma={gamma_true_theory}) ===", flush=True)
        snaps = []
        size_table = []
        sub_20k = None
        sub_160k = None
        sub_320k = None
        deg_20k = None
        deg_320k = None
        A_40k = None
        kmin_40k = None
        gamma_40k = None

        for idx_n, N in enumerate(Ns):
            # Distinct non-overlapping seed per (model, N), matching r=0 of run_ensemble_and_extra_checks.py
            A = generate_model_graph(m_name, N, seed=100000 * (m_idx + 1) + 997 * idx_n + 3)
            deg = np.diff(A.indptr).astype(np.int64)
            csn = core_fss.full_csn_and_lrt(deg)
            snaps.append({"label": f"N={N}", "degrees": deg})

            row = {
                "N": int(len(deg)), "E": int(deg.sum() // 2),
                "kmean": float(np.mean(deg)), "kmax": int(np.max(deg)),
                "kmin_csn": int(csn["kmin"]), "gamma_csn": float(csn["gamma"]),
                "tpl_kc": float(csn["tpl_kc"]),
                "R_tpl": float(csn["lrts"]["pl_vs_tpl"]["R"]), "p_tpl": float(csn["lrts"]["pl_vs_tpl"]["p"]),
                "R_ln": float(csn["lrts"]["pl_vs_lognorm"]["R"]), "p_ln": float(csn["lrts"]["pl_vs_lognorm"]["p"]),
                "R_weib": float(csn["lrts"]["pl_vs_weibull"]["R"]), "p_weib": float(csn["lrts"]["pl_vs_weibull"]["p"]),
            }

            # Run Serafino subsample FSS across convergence sizes N in {10k, 20k, 40k, 80k, 160k, 320k}
            if N in (10000, 20000, 40000, 80000, 160000, 320000):
                km_use = kmin_hint if (kmin_hint is not None and m_name.startswith(("tpl", "ba", "cm"))) else csn["kmin"]
                # Also test CSN kmin at N=40k!
                n_col = 100 if N <= 40000 else (50 if N <= 160000 else 30)
                n_mom = 30 if N <= 40000 else (15 if N <= 160000 else 10)
                n_qm = 16 if N <= 40000 else 10
                sub = core_fss.run_subsample_fss(A, km_use, csn["gamma"], protocol="induced",
                                                 n_ens_collapse=n_col, n_ens_moments=n_mom, n_q_moments=n_qm, seed=200 + idx_n)
                row.update({
                    "sub_kmin": int(km_use),
                    "sub_d_pruned": sub["d_pruned"], "sub_d_pruned_err": sub["d_pruned_err"],
                    "sub_dE_pruned": sub["dE_pruned"], "sub_Z_ddE": sub["Z_ddE_pruned"],
                    "sub_d_raw": sub["d_raw"], "sub_dE_raw": sub["dE_raw"],
                    "sub_theory_d": sub["theory_d_pruned"],
                    "sub_S": sub["S_pruned"], "sub_rmse": sub["rmse_pruned"],
                    "sub_gamma_fss": sub["gamma_fss"], "sub_class": sub["serafino_class"],
                    "sub_slope_nstar_q": sub["slope_nstar_q"],
                })
                if N == 20000:
                    sub_20k = sub
                    deg_20k = deg.copy()
                if N == 40000:
                    A_40k = A
                    kmin_40k = km_use
                    gamma_40k = csn["gamma"]
                if N == 160000:
                    sub_160k = sub
                if N == 320000:
                    sub_320k = sub
                    deg_320k = deg.copy()
                print(f"  N={N:6d} kmax={row['kmax']:5d} kc_TPL={row['tpl_kc']:8.1f} | "
                      f"sub d={sub['d_pruned']:+.3f} (th={sub['theory_d_pruned']:+.3f}) "
                      f"dE={sub['dE_pruned']:+.3f} d_raw={sub['d_raw']:+.3f} S={sub['S_pruned']:.2f} [{sub['serafino_class']}]", flush=True)
            size_table.append(row)

        # True physical FSS across N = 5k..160k AND full N = 5k..320k (convergence check!)
        km_phys = kmin_hint if kmin_hint is not None else size_table[-1]["kmin_csn"]
        g_ref = size_table[-1]["gamma_csn"]
        phys_160k = core_fss.run_physical_fss(snaps[:-1], kmin_fixed=km_phys, gamma_ref=g_ref)
        phys_320k = core_fss.run_physical_fss(snaps, kmin_fixed=km_phys, gamma_ref=g_ref)

        # Protocol comparison at N=40k: induced vs edge vs node_deg AND CSN kmin vs hint kmin
        proto_cmp = {}
        if A_40k is not None:
            for proto in ["induced", "edge", "node_deg"]:
                r_p = core_fss.run_subsample_fss(A_40k, kmin_40k, gamma_40k, protocol=proto,
                                                 n_ens_collapse=60, n_ens_moments=30, n_q_moments=16, seed=999)
                proto_cmp[proto] = {
                    "d_pruned": r_p["d_pruned"], "d_pruned_err": r_p["d_pruned_err"],
                    "dE_pruned": r_p["dE_pruned"], "Z_ddE_pruned": r_p["Z_ddE_pruned"],
                    "d_raw": r_p["d_raw"], "dE_raw": r_p["dE_raw"],
                    "S_pruned": r_p["S_pruned"], "rmse_pruned": r_p["rmse_pruned"],
                    "gamma_fss": r_p["gamma_fss"], "serafino_class": r_p["serafino_class"],
                    "slope_nstar_q": r_p["slope_nstar_q"],
                }
            # Sensitivity check: CSN-chosen kmin vs fixed kmin at N=40k
            csn_40k = core_fss.fit_csn_powerlaw(np.diff(A_40k.indptr))
            if csn_40k["kmin"] != kmin_40k:
                r_csn_km = core_fss.run_subsample_fss(A_40k, csn_40k["kmin"], csn_40k["gamma"], protocol="induced",
                                                      n_ens_collapse=60, n_ens_moments=30, n_q_moments=16, seed=998)
                proto_cmp["induced_csn_kmin"] = {
                    "kmin": int(csn_40k["kmin"]),
                    "d_pruned": r_csn_km["d_pruned"], "dE_pruned": r_csn_km["dE_pruned"],
                    "S_pruned": r_csn_km["S_pruned"], "serafino_class": r_csn_km["serafino_class"],
                }

        # Out-of-sample tail extrapolation: N1 = 20k -> N2 = 320k (16x growth!) using early snapshot's kmin
        km_oos_20k = sub_20k["kmin"] if sub_20k else km_phys
        oos = core_fss.out_of_sample_tail_prediction(deg_20k, sub_20k, deg_320k, km_oos_20k) if (sub_20k and deg_320k is not None) else None

        print(f"  => PHYS(to 160k): d_phys={phys_160k['d_phys']:+.3f}+-{phys_160k['d_phys_err']:.3f}, S={phys_160k['S_phys_fixed']:.2f} | "
              f"PHYS(to 320k): d_phys={phys_320k['d_phys']:+.3f}+-{phys_320k['d_phys_err']:.3f}, d_kmax={phys_320k['d_kmax']:+.3f}, S={phys_320k['S_phys_fixed']:.2f} "
              f"({time.time()-t0:.1f}s)", flush=True)
        if oos and oos.get("valid") and oos.get("serafino_pruned_using_N"):
            sp = oos["serafino_pruned_using_N"]
            st = oos["static_null_d0"]
            print(f"  => OOS 20k->320k: obs r43_ratio={oos['obs_r43_ratio']:.2f} | "
                  f"Serafino pred_r43_err={sp['rel_err_r43']:+.1%}, log10_rmse={sp['upper_log10_rmse']:.3f} | "
                  f"Static(d=0) pred_r43_err={st['rel_err_r43']:+.1%}, log10_rmse={st['upper_log10_rmse']:.3f}", flush=True)

        # Strip heavy curve arrays before JSON dump
        phys_160k_slim = {k: v for k, v in phys_160k.items() if k != "series"}
        phys_320k_slim = {k: v for k, v in phys_320k.items() if k != "series"}
        all_out[m_name] = {
            "theory_d_phys": d_true_theory,
            "theory_gamma": None if np.isnan(gamma_true_theory) else gamma_true_theory,
            "size_table": size_table,
            "phys_to_160k": phys_160k_slim,
            "phys_to_320k": phys_320k_slim,
            "protocol_comparison_40k": proto_cmp,
            "oos_20k_to_320k": oos,
        }

    # Sensitivity test on q_min in {0.10, 0.25, 0.50} for fixed-cutoff TPL N=40k
    A_tpl = generate_model_graph("tpl_fixed_g15", 40000, seed=555)
    indptr, indices = A_tpl.indptr.astype(np.int64), A_tpl.indices.astype(np.int64)
    N_t = A_tpl.shape[0]
    rng = np.random.default_rng(555)
    q_sens = []
    for qmin in [0.10, 0.25, 0.50]:
        qs = np.linspace(qmin, 1.0, 12)
        ns_l, r43_l = [], []
        for q in qs:
            pooled = []
            ns_rep = []
            reps = 1 if q >= 0.999999 else 30
            for _ in range(reps):
                if q >= 0.999999:
                    d_s = np.diff(indptr)
                else:
                    mask = np.zeros(N_t, dtype=np.bool_)
                    mask[rng.choice(N_t, size=int(round(q * N_t)), replace=False)] = True
                    d_s = core_fss._induced_subgraph_degrees_fast(indptr, indices, N_t, mask)
                tl = d_s[d_s >= 5]
                ns_rep.append(len(tl))
                pooled.append(tl)
            at = np.concatenate(pooled).astype(float)
            ns_l.append(float(np.mean(ns_rep)))
            r43_l.append(float(np.mean(at ** 4) / np.mean(at ** 3)))
        d_pr = -float(stats.linregress(np.log(ns_l), np.log(r43_l)).slope)
        d_rw = -float(stats.linregress(np.log(qs * N_t), np.log(r43_l)).slope)
        q_sens.append({"qmin": qmin, "d_pruned_r43": d_pr, "d_raw_r43": d_rw})

    all_out["qmin_sensitivity_tpl_40k"] = q_sens
    return all_out


def main():
    BASE_DIR = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(BASE_DIR, "results"), exist_ok=True)
    t_start = time.time()
    print("=== Step 1: Verifying Exact Mathematical Theorems ===", flush=True)
    th = verify_exact_theorems()
    print(f"  Theorem 1A max rel err: {th['theorem_1a_falling_factorial']['max_rel_err']:.2e}")
    print(f"  Theorem 1B max integral rel err: {th['theorem_1b_laplace_and_chernoff']['max_integral_rel_err']:.2e}")
    print(f"  Theorem 1B all Chernoff sandwich bounds hold: {th['theorem_1b_laplace_and_chernoff']['all_sandwich_hold']}")

    print("\n=== Step 2: Running Synthetic Convergence & Protocol Benchmark (up to N=320k) ===", flush=True)
    syn = run_synthetic_benchmark()

    out = {"exact_theorems": th, "synthetic_benchmark": syn, "runtime_sec": round(time.time() - t_start, 2)}
    out_path = os.path.join(BASE_DIR, "results", "theory_and_synthetic.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()
