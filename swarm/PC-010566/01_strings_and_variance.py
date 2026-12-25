"""Exact Bethe-ansatz s-string properties, variance under isotropic/anisotropic V,
and exact hyperbolic Inozemtsev 1- and 2-magnon kinematics."""
import numpy as np

# ============================================================
# 1. Exact NN XXX s-string: exact variance of V = sum v(r) S_i.S_{i+r}
#    and noisy sum_{i,r} v(r)^2 Var(S_i.S_{i+r})!
# ============================================================
# Exact s-string wavefunction for s flipped spins at n_1 < n_2 < ... < n_s:
#   Psi(n_1,...,n_s) = exp(i P n_1) * prod_{j=1}^{s-1} w_j^{n_{j+1}-n_j}
#   with w_j = (lam0 + i*(s-2j)/2) / (lam0 - i*s/2), and exp(i P) = (lam0 + i*s/2)/(lam0 - i*s/2).
# Wait: let's verify this is an EXACT eigenstate of H_NN = sum (1/4 - S_i.S_{i+1}) for s=2,3,4,5 first!

def verify_exact_string():
    L = 16
    for s in [2, 3, 4]:
        lam0 = 0.7 * s
        # Build sector basis of s flipped spins on open/long chain (only check amplitude in bulk)
        from itertools import combinations
        w = np.array([(lam0 + 0.5j*(s - 2*j)) / (lam0 - 0.5j*s) for j in range(1, s)])
        exp_iP = (lam0 + 0.5j*s) / (lam0 - 0.5j*s)
        P = np.angle(exp_iP)
        E_exact = 2.0 * s / (4.0 * lam0**2 + s**2) # for H = sum (1/2 - 2 S_i.S_{i+1}) = sum (1 - P_{i,i+1})
        # Test H psi = E psi on a configuration strictly inside [3, L-4]
        def psi(ns):
            val = exp_iP ** ns[0]
            for j in range(s-1):
                val *= w[j] ** (ns[j+1] - ns[j])
            return val
        ns = tuple(3 + 2*k for k in range(s)) # well separated
        ns_close = tuple(3 + k for k in range(s)) # tightly packed
        max_err = 0.0
        for cfg in [ns, ns_close, tuple([3,4] + [6+k for k in range(s-2)]) if s>=3 else (3,5)]:
            # Act with H = sum_i (1 - P_{i,i+1})
            res = 0.0j
            s_set = set(cfg)
            for idx_m, x in enumerate(cfg):
                for y in [x-1, x+1]:
                    if y in s_set:
                        continue
                    cfg2 = sorted((s_set - {x}) | {y})
                    res += psi(cfg) - psi(cfg2)
            err = abs(res - E_exact * psi(cfg)) / abs(psi(cfg))
            max_err = max(max_err, err)
        print(f"Verify XXX s={s}-string (P={P:.4f}, E={E_exact:.6f}): max rel error = {max_err:.3e}")

verify_exact_string()

# ============================================================
# 2. Exact distribution of separations d_j = n_{j+1} - n_j in XXX s-string!
#    P(d_1,...,d_{s-1}) = prod_{j=1}^{s-1} (1 - q_j) q_j^{d_j - 1},  q_j = |w_j|^2!
# ============================================================
# We can compute EXACT <s,P | O | s,P> AND EXACT <s,P | O^2 | s,P> for:
#   - local bond flip-flop h_r(i) = (1 - P_{i, i+r})!
#   - V_r = sum_i (1 - P_{i, i+r})!
#   - V_anis = sum_i S_i^z S_{i+1}^z!
# Note: (1 - P_{i, i+r}) acts on |cfg> by:
#   - 0 if both i, i+r in cfg or both not in cfg
#   - |cfg> - |cfg'> if exactly one of i, i+r is in cfg!
# So for a translation-invariant V_r, <V_r> is obtained by fixing the leftmost spin at 0 (removing L!)
# and computing EXACT expectation of sum_{x in Z} (1 - P_{x, x+r})!
# Even better: for the variance Var(V_r) = <Psi| V_r^2 |Psi> - <V_r>^2,
# V_r |Psi> = sum_cfg' A(cfg') |cfg'> where for each cfg, a relative amplitude is defined!
# Because each d_j is independent geometric, the exact 1-site/r-bond action splits cleanly,
# and Monte Carlo sampling from the EXACT product geometric distribution (zero autocorrelation,
# exact independent samples!) computes BOTH <V_r> and Var(V_r) = E_cfg[|sum_{x} (1 - Psi(cfg_x)/Psi(cfg))|^2] - |<V_r>|^2!
# WAIT: verify that identity!
# <Psi| V^\dagger V |Psi> / <Psi|Psi> = sum_cfg p(cfg) |(V Psi)(cfg) / Psi(cfg)|^2 !!
# That's EXACTLY variance-reduced local energy! For V = H_NN, (V Psi)/Psi == E_exact identically (ZERO variance)!

def exact_local_ratio_V(cfg_d, w, exp_iP, r, kind='iso'):
    """Compute (V_r Psi)(cfg) / Psi(cfg) EXACTLY for a single configuration of separations cfg_d!"""
    # cfg_d has length s-1, d_j >= 1. Set n_0 = 0, n_j = sum_{l<j} d_l.
    s = len(cfg_d) + 1
    ns = np.empty(s, dtype=np.int64)
    ns[0] = 0
    for j in range(s-1):
        ns[j+1] = ns[j] + cfg_d[j]
    # Precompute log ratios or direct product using cumulative n_j
    # Wait: if we move particle at index m to y (keeping sorted order at index m2),
    # ratio Psi(new)/Psi(old) is super fast to compute!
    # Store z_j = w_j / w_{j-1} with w_0 = exp(iP), w_s = 1 -> Psi(n) = prod_{j=0}^{s-1} z_j^{n_j}
    s_set = set(ns.tolist())
    # Precompute cumulative log(z_j)
    # Wait: Psi(ns) = exp(iP n_0) prod_{j=0}^{s-2} w_j^{n_{j+1}-n_j}
    # For small/moderate s, compute directly from changed separations!
    def psi_ratio(old_ns, new_ns):
        # new_ns is sorted array of length s
        log_r = 1j * np.angle(exp_iP) * (new_ns[0] - old_ns[0])
        # Use exact complex products over indices where diff changed
        # Better: precompute w_j; ratio = (exp_iP)^{dn0} * prod_{j=0}^{s-2} w_j^{dd_j}
        val = exp_iP ** int(new_ns[0] - old_ns[0])
        for j in range(s-1):
            dd = int((new_ns[j+1] - new_ns[j]) - (old_ns[j+1] - old_ns[j]))
            if dd != 0:
                val *= w[j] ** dd
        return val

    total = 0.0j
    if kind == 'iso':
        # V_r = sum_x (1 - P_{x, x+r})
        for x in ns:
            for y in (x - r, x + r):
                if y in s_set:
                    continue
                new_ns = sorted((s_set - {int(x)}) | {int(y)})
                total += 1.0 - psi_ratio(ns, new_ns)
    elif kind == 'anis':
        # V_r = sum_x (1/4 - S_x^z S_{x+r}^z) = (1/2) * #{(x, x+r) with exactly one flipped}
        for x in ns:
            for y in (x - r, x + r):
                if y not in s_set:
                    total += 0.5
    elif kind == 'noisy_iso':
        # sum_x Var(1 - P_{x, x+r}) = sum_x |1 - psi_ratio|^2 (sum of single-bond variances, upper bound)
        # Note: for noisy perturbation sum_x g_x(t) (1 - P_{x, x+r}), FGR rate ~ sum_x ||(1 - P_{x,x+r})|Psi> - <...>|Psi>||^2!
        # Wait: <Psi| 1 - P_{x,x+r} |Psi> is O(1/L), so ||(1 - P_{x,x+r})|Psi>||^2 = <Psi|(1-P)^2|Psi> = 2<Psi|1-P|Psi>!
        # Even simpler: sum_x |<cfg| (1-P_{x,x+r}) |Psi>/Psi(cfg)|^2!
        s2 = 0.0
        for x in ns:
            for y in (x - r, x + r):
                if y in s_set:
                    continue
                new_ns = sorted((s_set - {int(x)}) | {int(y)})
                val = 1.0 - psi_ratio(ns, new_ns)
                s2 += (val.real**2 + val.imag**2)
        return s2
    return total

def run_string_variance():
    rng = np.random.default_rng(42)
    print("\n=== EXACT XXX s-string local energy ratio & variance (P = pi/2 fixed, lam0 = s/2) ===")
    print("Note: V_1 = H_0 must give Var(V_1) = 0 identically!")
    print(f"{'s':>4} {'E_s(1/s)':>9} {'<V2>':>9} {'Var(V2)':>12} {'std(V2)':>10} {'Var(V3)':>12} {'Var(Vanis)':>12} {'NoisyV1':>10} {'NoisyV2':>10} {'<V1>':>9} {'Var(V1)':>10}")
    for s in [2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64]:
        lam0 = 0.5 * s # P = pi/2!
        w = np.array([(lam0 + 0.5j*(s - 2*j)) / (lam0 - 0.5j*s) for j in range(1, s)])
        q = np.abs(w)**2
        exp_iP = (lam0 + 0.5j*s) / (lam0 - 0.5j*s)
        E_s = 2.0 * s / (4.0 * lam0**2 + s**2)
        # Number of samples: exact geometric draws
        nsamp = 4000 if s <= 16 else (2000 if s <= 32 else 1000)
        # Vectorized draw of geometric(1-q_j) in {1, 2, ...}
        ds = rng.geometric(1.0 - q[None, :], size=(nsamp, s-1))
        v1 = np.zeros(nsamp, dtype=complex)
        v2 = np.zeros(nsamp, dtype=complex)
        v3 = np.zeros(nsamp, dtype=complex)
        va = np.zeros(nsamp, dtype=complex)
        nv1 = np.zeros(nsamp, dtype=float)
        nv2 = np.zeros(nsamp, dtype=float)
        for t in range(nsamp):
            d = ds[t]
            v1[t] = exact_local_ratio_V(d, w, exp_iP, 1, 'iso')
            v2[t] = exact_local_ratio_V(d, w, exp_iP, 2, 'iso')
            v3[t] = exact_local_ratio_V(d, w, exp_iP, 3, 'iso')
            va[t] = exact_local_ratio_V(d, w, exp_iP, 1, 'anis')
            nv1[t] = exact_local_ratio_V(d, w, exp_iP, 1, 'noisy_iso').real
            nv2[t] = exact_local_ratio_V(d, w, exp_iP, 2, 'noisy_iso').real
        var1 = np.mean(np.abs(v1 - v1.mean())**2)
        var2 = np.mean(np.abs(v2 - v2.mean())**2)
        var3 = np.mean(np.abs(v3 - v3.mean())**2)
        vara = np.mean(np.abs(va - va.mean())**2)
        print(f"{s:4d} {E_s:9.5f} {v2.mean().real:9.5f} {var2:12.4e} {np.sqrt(var2):10.4e} {var3:12.4e} {vara:12.4e} {nv1.mean():10.4e} {nv2.mean():10.4e} {v1.mean().real:9.5f} {var1:10.2e}")

run_string_variance()

# ============================================================
# 3. Also test analytic V_2 expectation and variance for P=pi/2, AND modulated V_cos = sum cos(r) f_k(r) (1-P_{i,i+r})!
# ============================================================
def run_string_variance_cos(kappa=0.7, eta=1):
    rng = np.random.default_rng(123)
    rmax = int(np.ceil(12.0 / (2*kappa))) + 4
    rs = np.arange(1, rmax+1)
    f = (np.sinh(kappa) / np.sinh(kappa * rs))**2
    v_cos = np.cos(eta * rs) * f
    v_cos2 = np.cos(2 * rs) * f
    print(f"\n=== EXACT XXX s-string variance for v_cos = cos({eta}r) f_{kappa}(r) (rmax={rmax}) ===")
    print(f"{'s':>4} {'<V_cos>':>10} {'Var(V_cos)':>12} {'std(V_cos)':>10} {'Var(V_cos2)':>12} {'NoisyVcos':>12} {'s^2*Var(V2_check)':>17}")
    for s in [2, 3, 4, 6, 8, 12, 16, 24, 32, 48]:
        lam0 = 0.5 * s
        w = np.array([(lam0 + 0.5j*(s - 2*j)) / (lam0 - 0.5j*s) for j in range(1, s)])
        q = np.abs(w)**2
        exp_iP = (lam0 + 0.5j*s) / (lam0 - 0.5j*s)
        nsamp = 2500 if s <= 16 else 1000
        ds = rng.geometric(1.0 - q[None, :], size=(nsamp, s-1))
        vc = np.zeros(nsamp, dtype=complex)
        vc2 = np.zeros(nsamp, dtype=complex)
        nvc = np.zeros(nsamp, dtype=float)
        for t in range(nsamp):
            d = ds[t]
            acc = 0.0j; acc2 = 0.0j; nacc = 0.0
            for idx_r, r in enumerate(rs):
                lr = exact_local_ratio_V(d, w, exp_iP, int(r), 'iso')
                acc += v_cos[idx_r] * lr
                acc2 += v_cos2[idx_r] * lr
                nacc += (v_cos[idx_r]**2) * exact_local_ratio_V(d, w, exp_iP, int(r), 'noisy_iso').real
            vc[t] = acc; vc2[t] = acc2; nvc[t] = nacc
        varc = np.mean(np.abs(vc - vc.mean())**2)
        varc2 = np.mean(np.abs(vc2 - vc2.mean())**2)
        print(f"{s:4d} {vc.mean().real:10.5f} {varc:12.4e} {np.sqrt(varc):10.4e} {varc2:12.4e} {nvc.mean():12.4e} {s*s*varc:17.5f}")

run_string_variance_cos(0.7, 1)

# ============================================================
# 4. Exact hyperbolic Inozemtsev 1-magnon dispersion & check kinematics of s -> (s-m) + m!
# ============================================================
def eps_hyp(p, kappa, rmax=400):
    rs = np.arange(1, rmax+1)
    f = (np.sinh(kappa) / np.sinh(kappa * rs))**2
    return 2.0 * np.sum((1.0 - np.cos(p * rs)) * f)

def rho1_check_hyp(p, kappa, nmax=40):
    # -check_rho1(p) for lattice Z + (i*pi/kappa)*Z:
    # comb_{i*pi/kappa} of pi*cot(pi*z) -> sum_n pi*cot(pi*(p/(2pi) + n*i*pi/kappa))
    # For p in (0, 2pi), z = p/(2pi), omega = i*pi/kappa:
    # Actually Klabbers-Lamers (2009.14513) eq (3.11) uses bar_omega2 = i*pi/kappa,
    # check_rho_1(p) = (1/(2pi)) * bar_rho_1(p/(2pi)) where bar_rho_1 has periods (1, i*pi/kappa)!
    # Use hyperbolic comb: -check_rho_1(p) = (1/2) cot(p/2) + sum_{m=1}^inf ...
    # Actually exact q-series for theta_1'(pi*z)/theta_1(pi*z) with tau = i*pi/kappa (q = exp(-pi^2/kappa)):
    q = np.exp(-np.pi**2 / kappa)
    val = 0.5 / np.tan(0.5 * p)
    for m in range(1, nmax+1):
        val += 2.0 * (q**(2*m) / (1.0 - q**(2*m))) * np.sin(m * p)
    return val # check at kappa -> inf: q->0, gives 0.5*cot(p/2)!

# Verify exact dispersion formula eq (3.19) of Klabbers-Lamers!
print("\n=== Verify hyperbolic Inozemtsev 1-magnon dispersion & rapidity ===")
for kappa in [0.4, 0.7, 1.0, 2.0]:
    pgrid = np.linspace(0.2, np.pi, 5)
    vals_sum = [eps_hyp(p, kappa) for p in pgrid]
    # Note: eps_s(p) = -2*kappa^2 * check_F1(p) where check_F1(p) = check_rho1'(p) + check_rho1(p)^2 + const
    # Here we test numerical derivative of rho1_check_hyp:
    dp = 1e-6
    vals_F = []
    for p in pgrid:
        r0 = rho1_check_hyp(p, kappa)
        dr = (rho1_check_hyp(p+dp, kappa) - rho1_check_hyp(p-dp, kappa)) / (2*dp)
        # Note check_rho1 = -r0; check_F1 = -dr + r0^2 + c. Shift by eps(0)=0 -> compare difference!
        vals_F.append(-dr + r0**2)
    # Normalize ratio using p=pi and p=0.2
    c_ratio = (vals_sum[-1] - vals_sum[0]) / (vals_F[-1] - vals_F[0])
    const = vals_sum[0] - c_ratio * vals_F[0]
    errs = [abs(vs - (c_ratio*vf + const)) for vs, vf in zip(vals_sum, vals_F)]
    print(f"kappa={kappa}: ratio={c_ratio:.8f} (vs 2*sinh^2(k)={2*np.sinh(kappa)**2:.8f}), max err={max(errs):.3e}")
    # Also check kinematics of 2-magnon bound state at P = pi!
    # E_2(P=pi) = 2 * eps(pi/2 + i*kappa)! Check if E_2(pi) < 2*eps(pi/2) (ferromagnetic sign, H = sum f (1-P))!
    # Wait: for p1 = 0 + i*kappa, p2 = pi - i*kappa (exact exceptional bound state in KL 2009.14513!):
    # Let's check exact E_2(pi) via 1D numerical eigenvalue of 2-magnon problem!
    N = 120
    # Relative coord r = 1..N for P = pi: psi(r) with H_rel psi(r) = ...
    # H = sum_{j<k} f(|j-k|) (1 - P_{jk}); for P=pi, Psi(n1,n2) = (-1)^n1 * phi(n2-n1) * ...
    # Better: Psi(n1,n2) = exp(i P (n1+n2)/2) * phi(n2-n1), phi(-r) = phi(r) (symmetric for triplet/bound!)
    # H_rel phi(r) = sum_{d!=0} f(|d|) [ 2 phi(r) - 2 cos(P d/2) phi(r+d) ]  (Wait: exclude d=-r!)
    rs = np.arange(1, N+1)
    def f_k(d):
        if d == 0: return 0.0
        return (np.sinh(kappa) / np.sinh(kappa * abs(d)))**2
    P = np.pi
    Hrel = np.zeros((N, N))
    for i, r in enumerate(rs):
        diag = 0.0
        for d in range(-N, N+1):
            if d == 0 or d == -r: continue
            w = f_k(d)
            diag += 2.0 * w
            rn = r + d
            if rn < 0: rn = -rn # phi(-r) = phi(r)
            if 1 <= rn <= N:
                Hrel[i, rn-1] -= 2.0 * w * np.cos(0.5 * P * d)
        Hrel[i, i] += diag
    evals = np.linalg.eigvalsh(Hrel)
    e_cont_min = min(eps_hyp(p, kappa) + eps_hyp(P - p, kappa) for p in np.linspace(0, np.pi, 200))
    print(f"  P=pi 2-magnon: E_min={evals[0]:.6f}, continuum_min={e_cont_min:.6f}, bound? {evals[0] < e_cont_min - 1e-4} (binding={e_cont_min-evals[0]:.6f})")
    # Check 2-magnon binding at P = pi/2 too!
    P = np.pi / 2
    Hrel = np.zeros((N, N))
    for i, r in enumerate(rs):
        diag = 0.0
        for d in range(-N, N+1):
            if d == 0 or d == -r: continue
            w = f_k(d)
            diag += 2.0 * w
            rn = r + d
            if rn < 0: rn = -rn
            if 1 <= rn <= N:
                Hrel[i, rn-1] -= 2.0 * w * np.cos(0.5 * P * d)
        Hrel[i, i] += diag
    evals = np.linalg.eigvalsh(Hrel)
    e_cont_min = min(eps_hyp(p, kappa) + eps_hyp(P - p, kappa) for p in np.linspace(-np.pi, np.pi, 400))
    print(f"  P=pi/2 2-magnon: E_min={evals[0]:.6f}, continuum_min={e_cont_min:.6f}, bound? {evals[0] < e_cont_min - 1e-4} (binding={e_cont_min-evals[0]:.6f})")
