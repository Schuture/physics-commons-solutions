"""Mass-conserving 2D Smoluchowski coagulation-fragmentation (+ drift) Population Balance solver.

Uses Kumar-Ramkrishna (1996) fixed-pivot discretization for exact conservation of total droplet
area f = sum_i A_i n_i (and exact number birth/death bookkeeping for binary breakup and coalescence).
Also supports independent discrete Gillespie-like finite-L Monte Carlo simulation for cross-check!
"""
import numpy as np


def _fixed_pivot_weights(A_grid, x):
    """Distribute a droplet of area x onto adjacent grid pivots preserving number (1) and area (x)."""
    M = len(A_grid)
    if x <= A_grid[0]:
        # Put fraction x/A_0 to keep area exact (or clamp to pivot 0 with weight x/A_0 if small)
        return [(0, x / A_grid[0])]
    if x >= A_grid[-1]:
        return [(M - 1, x / A_grid[-1])]
    i = int(np.searchsorted(A_grid, x)) - 1
    a0, a1 = A_grid[i], A_grid[i + 1]
    w1 = (x - a0) / (a1 - a0)
    w0 = 1.0 - w1
    return [(i, w0), (i + 1, w1)]


class SmoluchowskiPBE:
    def __init__(self, A_grid, K_coal, B_rate, K_frag_mat, f_target, G_drift=None, nuc_rate=0.0, nuc_idx=0):
        """
        Parameters
        ----------
        A_grid : (M,) array of pivot areas (strictly increasing)
        K_coal : (M, M) symmetric coalescence kernel (rate per unit area * n_i * n_j)
        B_rate : (M,) breakup rate B(A_i) (number rate per droplet)
        K_frag_mat : (M, M) matrix where K_frag_mat[k, i] is number of daughter droplets placed
            at pivot k per breakup event of parent i (must satisfy sum_k A_k * K_frag_mat[k, i] = A_i
            and typically sum_k K_frag_mat[k, i] = 2).
        f_target : target total droplet area fraction sum_i A_i * n_i = f_target
        G_drift : optional (M,) continuous growth rate dA/dt at pivot A_i (mass-conserving only if
            sum_i n_i G_i = 0; enforced by adjusting chemical potential shift externally if used).
        """
        self.A = np.asarray(A_grid, dtype=np.float64)
        self.M = len(self.A)
        self.K = np.asarray(K_coal, dtype=np.float64)
        self.B = np.asarray(B_rate, dtype=np.float64)
        self.F = np.asarray(K_frag_mat, dtype=np.float64)
        self.f_target = float(f_target)
        self.G = None if G_drift is None else np.asarray(G_drift, dtype=np.float64)
        self.nuc_rate = float(nuc_rate)
        self.nuc_idx = int(nuc_idx)

        # Precompute fixed-pivot coalescence gain sparse tensor: (i, j) -> list of (k, weight)
        # To stay super fast for M ~ 50-120, store dense weight matrix C[k, i, j] (only ~1 MB for M=80!)
        M = self.M
        self.coal_W = np.zeros((M, M, M), dtype=np.float64)
        for i in range(M):
            for j in range(i, M):
                x = self.A[i] + self.A[j]
                wt = 0.5 if i == j else 1.0  # sum_{i<=j} wt * K_ij * n_i * n_j = (1/2) sum_{i,j} K_ij n_i n_j
                for k, w in _fixed_pivot_weights(self.A, x):
                    self.coal_W[k, i, j] += wt * self.K[i, j] * w

    def rhs(self, n):
        # Coalescence gain: einsum over i, j
        rate_ij = np.outer(n, n)
        gain_c = np.tensordot(self.coal_W, rate_ij, axes=([1, 2], [0, 1]))
        # Coalescence loss: n_i * sum_j K_ij n_j
        loss_c = n * (self.K @ n)
        # Breakup gain & loss
        bn = self.B * n
        gain_b = self.F @ bn
        loss_b = bn
        dn = gain_c - loss_c + gain_b - loss_b
        if self.G is not None:
            # Upwind flux for d/dt n_i + d/dA (G n) = 0, preserving total area?
            # Simple conservative finite-volume upwind on dual cells dA_i
            dA = np.gradient(self.A)
            flux = np.zeros(self.M + 1)
            for i in range(self.M - 1):
                g_face = 0.5 * (self.G[i] + self.G[i + 1])
                if g_face >= 0:
                    flux[i + 1] = g_face * n[i]
                else:
                    flux[i + 1] = g_face * n[i + 1]
            dn += -(flux[1:] - flux[:-1]) / dA
        return dn

    def solve_steady(self, n0=None, dt=0.1, max_steps=50000, tol=1e-10):
        """Time-march with RK2 (midpoint) to steady state, checking mass conservation."""
        if n0 is None:
            # Exponential initial condition
            A_mean = self.A[len(self.A) // 3]
            n = np.exp(-self.A / A_mean)
        else:
            n = np.asarray(n0, dtype=np.float64).copy()
        n *= self.f_target / max(1e-30, float(self.A @ n))

        for step in range(1, max_steps + 1):
            k1 = self.rhs(n)
            # Adaptive dt cap to keep positivity
            neg_mask = k1 < 0
            if np.any(neg_mask & (n > 1e-30)):
                max_dt = 0.35 * np.min(n[neg_mask & (n > 1e-30)] / (-k1[neg_mask & (n > 1e-30)]))
                h = min(dt, max_dt)
            else:
                h = dt
            n_mid = np.maximum(0.0, n + 0.5 * h * k1)
            k2 = self.rhs(n_mid)
            n_new = np.maximum(0.0, n + h * k2)
            # Track drift before renorm (should be ~1e-15!)
            rel_chg = np.linalg.norm(n_new - n) / max(1e-30, np.linalg.norm(n))
            n = n_new
            if step % 20 == 0 and rel_chg < tol * max(1.0, h / dt):
                break
        f_final = float(self.A @ n)
        return n, {"steps": step, "rel_chg": float(rel_chg), "mass_err": abs(f_final - self.f_target) / self.f_target}


def build_frag_matrix(A_grid, shape="uniform", beta_a=2.0, beta_b=2.0, min_A_split=0.0):
    """Build exact mass-conserving binary fragmentation matrix F[k, i] for pivot i -> daughter k."""
    M = len(A_grid)
    F = np.zeros((M, M), dtype=np.float64)
    # Quadrature points for daughter fraction z in (0, 1)
    nodes, weights = np.polynomial.legendre.leggauss(48)
    zs = 0.5 * (nodes + 1.0)
    ws = 0.5 * weights
    if shape == "uniform":
        pdf = np.ones_like(zs)
    elif shape == "equal":
        zs = np.array([0.5])
        ws = np.array([1.0])
        pdf = np.array([1.0])
    elif shape == "beta":
        from scipy.special import beta as beta_fn
        pdf = (zs ** (beta_a - 1.0)) * ((1.0 - zs) ** (beta_b - 1.0)) / beta_fn(beta_a, beta_b)
        # Symmetrize so z and 1-z have equal probability
        pdf = 0.5 * (pdf + pdf[::-1])
    else:
        raise ValueError(f"Unknown frag shape: {shape}")
    # Normalize pdf quadrature
    pdf = pdf / np.sum(ws * pdf)

    for i in range(M):
        Ai = A_grid[i]
        if Ai < min_A_split:
            # No breakup -> identity (unused when B_i = 0)
            F[i, i] = 1.0
            continue
        for z, w, p in zip(zs, ws, pdf):
            # Each binary split yields two daughters z*Ai and (1-z)*Ai
            for dA in (z * Ai, (1.0 - z) * Ai):
                for k, wk in _fixed_pivot_weights(A_grid, dA):
                    F[k, i] += w * p * wk
    return F


def gillespie_mc(box_area, f_target, K_func, B_func, frag_sampler, T_burn=500.0, T_meas=1500.0,
                 sample_every=5.0, seed=0, max_events=500000):
    """Independent finite-L stochastic Gillespie coagulation-fragmentation check."""
    rng = np.random.default_rng(seed)
    target_A = box_area * f_target
    # Initialize ~40 equal droplets
    n0 = max(10, int(round(40)))
    drops = [target_A / n0] * n0
    t = 0.0
    next_sample = T_burn
    samples = []
    ev_cnt = 0

    while t < T_burn + T_meas and ev_cnt < max_events:
        N = len(drops)
        arr = np.array(drops, dtype=np.float64)
        # Breakup rates
        b_rates = np.array([B_func(a) for a in arr])
        b_tot = float(b_rates.sum())
        # Coalescence rates (scaled by 1/box_area)
        if N >= 2:
            # Pairwise matrix upper triangle
            a1 = arr[:, None]
            a2 = arr[None, :]
            Km = K_func(a1, a2) / box_area
            iu, ju = np.triu_indices(N, k=1)
            c_rates = Km[iu, ju]
            c_tot = float(c_rates.sum())
        else:
            c_rates = np.array([])
            c_tot = 0.0
        tot = b_tot + c_tot
        if tot <= 0:
            break
        dt = rng.exponential(1.0 / tot)
        t += dt
        while t >= next_sample and next_sample <= T_burn + T_meas:
            samples.append(arr.copy())
            next_sample += sample_every
        # Choose event
        r = rng.uniform(0.0, tot)
        if r < b_tot:
            idx = int(np.searchsorted(np.cumsum(b_rates), r))
            idx = min(idx, N - 1)
            a_par = drops.pop(idx)
            z = float(frag_sampler(rng, a_par))
            drops.append(z * a_par)
            drops.append((1.0 - z) * a_par)
        else:
            r2 = r - b_tot
            pidx = int(np.searchsorted(np.cumsum(c_rates), r2))
            pidx = min(pidx, len(c_rates) - 1)
            i, j = int(iu[pidx]), int(ju[pidx])
            a_new = drops[i] + drops[j]
            drops.pop(j)
            drops.pop(i)
            drops.append(a_new)
        ev_cnt += 1
    return np.concatenate(samples) if samples else np.array(drops)


def area_to_d_pdf(A_grid, n):
    """Convert number density n(A_i) (or pivot counts N_i) on pivot grid to normalized PDF P(d) of d=sqrt(A)."""
    # Here n_i represents number in bin i (so total N = sum n_i, total area = sum A_i n_i)
    # Build bin edges in d = sqrt(A)
    d = np.sqrt(A_grid)
    edges = np.empty(len(d) + 1)
    edges[1:-1] = 0.5 * (d[:-1] + d[1:])
    edges[0] = max(0.0, d[0] - 0.5 * (d[1] - d[0]))
    edges[-1] = d[-1] + 0.5 * (d[-1] - d[-2])
    dd = np.diff(edges)
    Ntot = np.sum(n)
    p_d = (n / Ntot) / dd
    return d, p_d, dd


if __name__ == "__main__":
    # Exact analytic validation: K(A1, A2) = K0 = 1.0, B(A) = b0 * A (b0 = 0.01), uniform split, f = 0.25
    # Exact solution: A_* = sqrt(K0 * f / (2 * b0)) = sqrt(0.25 / 0.02) = sqrt(12.5) = 3.5355339!
    # n_ss(A) = (f / A_*^2) * exp(-A / A_*), N_ss = f / A_*
    K0, b0, f = 1.0, 0.01, 0.25
    A_star = np.sqrt(K0 * f / (2.0 * b0))
    A_grid = np.linspace(0.2, 40.0, 80)
    K = K0 * np.ones((len(A_grid), len(A_grid)))
    B = b0 * A_grid
    F = build_frag_matrix(A_grid, shape="uniform")
    pbe = SmoluchowskiPBE(A_grid, K, B, F, f_target=f)
    n_ss, info = pbe.solve_steady(dt=0.5, max_steps=50000, tol=1e-11)
    # Compare <A> = sum A^2 n / sum A n vs exact 2*A_*, and N = sum n vs exact f/A_*
    N_num = float(np.sum(n_ss))
    N_ex = f / A_star
    A_mean_num = float(np.sum(A_grid * n_ss) / N_num)
    d_mean_num = float(np.sum(np.sqrt(A_grid) * n_ss) / N_num)
    d_mean_ex = 0.5 * np.sqrt(np.pi * A_star)
    # Cross-check with Gillespie MC!
    mc_A = gillespie_mc(2000.0, f, lambda a1, a2: K0 * np.ones_like(a1 + a2),
                        lambda a: b0 * a, lambda rng, a: rng.uniform(0.0, 1.0),
                        T_burn=200.0, T_meas=800.0, sample_every=2.0, seed=0)
    print(f"Exact-solution benchmark (K=1, B=0.01*A, uniform split, f=0.25):")
    print(f"  info = {info}")
    print(f"  N:      PBE={N_num:.6f}  exact={N_ex:.6f}  rel_err={abs(N_num-N_ex)/N_ex:.3e}")
    print(f"  <A>:    PBE={A_mean_num:.6f}  exact={A_star:.6f}  MC={mc_A.mean():.6f}")
    print(f"  <sqrtA>: PBE={d_mean_num:.6f}  exact={d_mean_ex:.6f}  MC={np.sqrt(mc_A).mean():.6f}")
