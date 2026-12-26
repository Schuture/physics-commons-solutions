"""Exact verification of 5-state and 6-state reversible (detailed-balance)
promoter models vs Zoller et al. (PNAS 2026) 4-state NEQ cycle model.

Conventions:
  Generator Q has Q[i,j] >= 0 for i != j (rate from state i to state j),
  and Q[i,i] = -sum_{j != i} Q[i,j].  Stationary distribution pi satisfies pi @ Q = 0.
"""
import numpy as np
from scipy import linalg


def analyze_model(Q, on_mask, label="", tau_grid=None):
    """Compute exact stationary & dynamical properties of a CTMC generator Q."""
    N = Q.shape[0]
    on_idx = np.where(on_mask)[0]
    off_idx = np.where(~on_mask)[0]
    assert np.all(np.abs(Q.sum(axis=1)) <= 1e-12 * np.maximum(1.0, np.max(np.abs(Q), axis=1)))
    assert np.all(Q - np.diag(np.diag(Q)) >= -1e-15)

    # Stationary distribution via nullspace of Q^T (use SVD for high accuracy)
    # Better: solve linear system replacing last column by 1
    A = Q.T.copy()
    A[-1, :] = 1.0
    bvec = np.zeros(N)
    bvec[-1] = 1.0
    pi = np.linalg.solve(A, bvec)
    pi = np.maximum(pi, 0.0)
    pi /= pi.sum()
    stat_res = np.max(np.abs(pi @ Q))

    # Detailed balance & entropy production rate (nats / min)
    flux_asym = 0.0
    epr = 0.0
    for i in range(N):
        for j in range(i + 1, N):
            fij = pi[i] * Q[i, j]
            fji = pi[j] * Q[j, i]
            if fij + fji > 0:
                flux_asym = max(flux_asym, abs(fij - fji) / (fij + fji))
            if fij > 0 and fji > 0:
                epr += (fij - fji) * np.log(fij / fji)
            elif (fij > 0) != (fji > 0):
                epr = np.inf

    P_on = pi[on_idx].sum()
    P_off = 1.0 - P_on

    # Exact mean dwell times T_ON and T_OFF (phase-type entrance distributions)
    # flux from OFF to ON:
    J_off_on = pi[off_idx] @ Q[np.ix_(off_idx, on_idx)]  # shape (|on|,)
    flux_tot = J_off_on.sum()
    alpha_on = J_off_on / flux_tot
    J_on_off = pi[on_idx] @ Q[np.ix_(on_idx, off_idx)]
    alpha_off = J_on_off / J_on_off.sum()

    Q_on = Q[np.ix_(on_idx, on_idx)]
    Q_off = Q[np.ix_(off_idx, off_idx)]
    T_on = float(-alpha_on @ np.linalg.solve(Q_on, np.ones(len(on_idx))))
    T_off = float(-alpha_off @ np.linalg.solve(Q_off, np.ones(len(off_idx))))
    T_C = 1.0 / (1.0 / T_on + 1.0 / T_off)
    # Sanity: T_on = P_on / flux_tot, T_off = P_off / flux_tot
    assert abs(T_on - P_on / flux_tot) < 1e-6 * max(T_on, 1e-15)
    assert abs(T_off - P_off / flux_tot) < 1e-6 * max(T_off, 1e-15)

    # Spectral decomposition of normalized autocorrelation C(tau) = sum_k w_k exp(lam_k tau)
    # For reversible Q, use symmetrized S = D^{1/2} Q D^{-1/2} for guaranteed real precision!
    is_rev = flux_asym < 1e-10
    x = on_mask.astype(float)
    var_x = P_on * P_off
    if is_rev and np.all(pi > 0):
        sq = np.sqrt(pi)
        S = (sq[:, None] * Q) / sq[None, :]
        S = 0.5 * (S + S.T)
        evals, evecs = np.linalg.eigh(S)
        # modes with eval < -1e-15 * max|eval|
        y = sq * (x - P_on)
        coeffs = (evecs.T @ y) ** 2 / var_x
        # exclude zero mode (largest eigenvalue ~ 0)
        order = np.argsort(evals)[::-1]
        evals = evals[order]
        coeffs = coeffs[order]
        rates = -evals[1:]
        weights = coeffs[1:]
    else:
        evals, R = np.linalg.eig(Q)
        L = np.linalg.inv(R)
        order = np.argsort(evals.real)[::-1]
        evals = evals[order]
        R = R[:, order]
        L = L[order, :]
        # C(tau) = sum_k (pi * (x-Pon)) . R[:,k] * (L[k,:] . (x-Pon)) / var_x * exp(lam_k tau)
        u = pi * (x - P_on)
        v = x - P_on
        weights = ((u @ R) * (L @ v) / var_x)[1:]
        rates = -evals[1:]

    # Integral autocorrelation time tau_int = int_0^inf C(tau) dtau
    tau_int = float(np.real(np.sum(weights / rates)))
    # Slowest non-zero relaxation time
    tau_slow = float(1.0 / np.min(np.real(rates)))

    if tau_grid is None:
        tau_grid = np.logspace(-5, 3, 2000) * T_C

    # Exact C_N(tau), phi_exp(tau_M), phi_box(T)
    # C_N(tau) = sum w_k exp(-r_k tau)
    exp_mat = np.exp(-np.outer(tau_grid, rates))
    C_N = np.real(exp_mat @ weights)
    C_2 = np.exp(-tau_grid / T_C)
    delta_AC = float(np.max(np.abs(C_N - C_2)))

    # mRNA exponential filter phi_exp(tau_M) = sum w_k / (1 + r_k * tau_M)
    phi_exp_N = np.real(np.sum(weights[None, :] / (1.0 + np.outer(tau_grid, rates)), axis=1))
    phi_exp_2 = 1.0 / (1.0 + tau_grid / T_C)
    delta_exp = float(np.max(np.abs(phi_exp_N - phi_exp_2)))

    # Box-average filter phi_box(T) = (2/T) int_0^T (1-s/T) C(s) ds
    # For single mode exp(-r s): g(r T) = 2 [r T - 1 + exp(-r T)] / (r T)^2
    z = np.outer(tau_grid, rates)
    gz = np.where(np.abs(z) < 1e-4, 1.0 - z / 3.0 + z**2 / 12.0 - z**3 / 60.0,
                  2.0 * (z - 1.0 + np.exp(-z)) / (z**2))
    phi_box_N = np.real(gz @ weights)
    z2 = tau_grid / T_C
    phi_box_2 = np.where(z2 < 1e-4, 1.0 - z2 / 3.0 + z2**2 / 12.0 - z2**3 / 60.0,
                         2.0 * (z2 - 1.0 + np.exp(-z2)) / (z2**2))
    delta_box = float(np.max(np.abs(phi_box_N - phi_box_2)))

    # Dwell-time CDF deviation from single exponential
    t_on_grid = np.logspace(-4, 1.5, 400) * T_on
    # S_ON(t) = alpha_on @ expm(Q_on t) @ 1
    ev_on, V_on = np.linalg.eig(Q_on)
    V_on_inv = np.linalg.inv(V_on)
    a_on = (alpha_on @ V_on) * (V_on_inv @ np.ones(len(on_idx)))
    S_on = np.real(np.exp(np.outer(t_on_grid, ev_on)) @ a_on)
    dwell_on_dev = float(np.max(np.abs(S_on - np.exp(-t_on_grid / T_on))))

    t_off_grid = np.logspace(-4, 1.5, 400) * T_off
    ev_off, V_off = np.linalg.eig(Q_off)
    V_off_inv = np.linalg.inv(V_off)
    a_off = (alpha_off @ V_off) * (V_off_inv @ np.ones(len(off_idx)))
    S_off = np.real(np.exp(np.outer(t_off_grid, ev_off)) @ a_off)
    dwell_off_dev = float(np.max(np.abs(S_off - np.exp(-t_off_grid / T_off))))

    return dict(
        P_on=P_on, T_on=T_on, T_off=T_off, T_C=T_C,
        tau_int=tau_int, tau_slow=tau_slow,
        epr=epr, flux_asym=flux_asym, stat_res=stat_res,
        delta_AC=delta_AC, delta_exp=delta_exp, delta_box=delta_box,
        dwell_on_dev=dwell_on_dev, dwell_off_dev=dwell_off_dev,
    )


def build_4state_cycle(f, b=60.0, E=1e3, r=1.04, eta=0.48, gamma=-6.32, nu=-1.69):
    """Zoller et al. (PNAS 2026) Fig. 2A. States: 00, 10, 01, 11 (ON = 01, 11)."""
    q = r / E
    alpha1 = E ** (2 * eta)
    beta1 = E ** (2 * (1 - eta))
    alpha2 = alpha1 * np.exp(gamma + nu)
    beta2 = beta1 * np.exp(gamma - nu)
    Q = np.zeros((4, 4))
    # 00 <-> 10: f, b
    Q[0, 1] = f; Q[1, 0] = b
    # 01 <-> 11: alpha2*f, b/beta2
    Q[2, 3] = alpha2 * f; Q[3, 2] = b / beta2
    # 00 <-> 01: q, r
    Q[0, 2] = q; Q[2, 0] = r
    # 10 <-> 11: alpha1*q, r/beta1
    Q[1, 3] = alpha1 * q; Q[3, 1] = r / beta1
    np.fill_diagonal(Q, -Q.sum(axis=1))
    on_mask = np.array([False, False, True, True])
    return Q, on_mask


def build_5state_eq(c, b=60.0, E=1e3, tau=1.37, mode="const_b"):
    """Exact 5-state reversible model with P_ON(c) = (E^-1 + E c) / (1 + E^-1 + E c).

    States:
      0: OFF_0 (w = 1 + E^-1)
      1: OFF_1 (w = E)
      2: ON_0  (w = E^-1 (1 + E^-1))
      3: ON_1  (w = 2 + E)
      4: ON_2  (w = E^2)
    TF-binding edges (linear in c = f/b0):
      0 <-> 1, 2 <-> 3, 3 <-> 4.
    Promoter switching edges (f-independent, symmetric conductance G = tau^-1 (E^-1 + E c)):
      0 <-> 2 (g0 = tau^-1 E^-1)
      1 <-> 3 (g1 = tau^-1 E)
    """
    w = np.array([1.0 + 1.0/E, E, (1.0 + 1.0/E)/E, 2.0 + E, E**2])
    g0 = (1.0 / tau) / E
    g1 = (1.0 / tau) * E
    Q = np.zeros((5, 5))
    # Promoter edges
    Q[0, 2] = g0 / w[0]; Q[2, 0] = g0 / w[2]
    Q[1, 3] = g1 / w[1]; Q[3, 1] = g1 / w[3]

    # TF edges: for edge (i, j) with n_j = n_i + 1, k_ji = b_edge, k_ij = b_edge * (w_j/w_i) * c
    edges = [(0, 1), (2, 3), (3, 4)]
    for i, j in edges:
        ratio = w[j] / w[i]
        if mode == "const_b":
            # unbinding rate = b everywhere; binding rate = b * ratio * c
            b_edge = b
        elif mode == "const_kappa":
            # binding rate = b * c * E (rescaled so OFF 0->1 has kappa=1); unbinding = b_edge
            # i.e. b_edge = b * E / ratio (so OFF 0->1 has b_edge = b * (1+1/E))
            b_edge = b * E / ratio
        elif mode == "balanced_E":
            # rescale c -> c_tilde = E*c so midpoint at c_tilde=1; kappa = 1 on (0,1) and (3,4)
            b_edge = b * (w[1] / w[0]) / ratio if (i, j) != (2, 3) else b * (w[1] / w[0]) / ratio
        else:
            raise ValueError(mode)
        Q[j, i] = b_edge
        Q[i, j] = b_edge * ratio * c

    np.fill_diagonal(Q, -Q.sum(axis=1))
    on_mask = np.array([False, False, True, True, True])
    return Q, on_mask


def build_6state_eq(c, b=60.0, E=1e3, tau=1.37, mode="const_b"):
    """Exact 6-state reversible model with P_min=1/(E+1), P_max=E/(E+1), T_C(c) === tau.

    Z~_OFF(c) = 1 + c, Z~_ON(c) = E^-1 + E c
    Z_OFF(c) = (Z~_OFF + Z~_ON) Z~_OFF = (1+1/E) + (2+E+1/E)c + (1+E)c^2
    Z_ON(c)  = (Z~_OFF + Z~_ON) Z~_ON  = (1+1/E)/E + (E+2+1/E+1/E^2)c + E(1+E)c^2
    G(c)     = tau^-1 (1+c)(E^-1 + E c) = tau^-1 [E^-1 + (E+E^-1)c + E c^2]
    States: OFF_0, OFF_1, OFF_2, ON_0, ON_1, ON_2.
    """
    w = np.array([
        1.0 + 1.0/E,
        2.0 + E + 1.0/E,
        1.0 + E,
        (1.0 + 1.0/E) / E,
        E + 2.0 + 1.0/E + 1.0/(E**2),
        E * (1.0 + E),
    ])
    g = (1.0 / tau) * np.array([1.0/E, E + 1.0/E, E])
    Q = np.zeros((6, 6))
    for m in range(3):
        Q[m, m+3] = g[m] / w[m]
        Q[m+3, m] = g[m] / w[m+3]
    edges = [(0, 1), (1, 2), (3, 4), (4, 5)]
    for i, j in edges:
        ratio = w[j] / w[i]
        if mode == "const_b":
            b_edge = b
        elif mode == "const_kappa":
            b_edge = b * E / ratio
        else:
            raise ValueError(mode)
        Q[j, i] = b_edge
        Q[i, j] = b_edge * ratio * c
    np.fill_diagonal(Q, -Q.sum(axis=1))
    on_mask = np.array([False, False, False, True, True, True])
    return Q, on_mask


def sweep(builder, grid, name):
    rows = [analyze_model(*builder(x)) for x in grid]
    Pon = np.array([r["P_on"] for r in rows])
    Tc = np.array([r["T_C"] for r in rows])
    ti = np.array([r["tau_int"] for r in rows])
    ts = np.array([r["tau_slow"] for r in rows])
    dAC = np.array([r["delta_AC"] for r in rows])
    dExp = np.array([r["delta_exp"] for r in rows])
    dBox = np.array([r["delta_box"] for r in rows])
    dOn = np.array([r["dwell_on_dev"] for r in rows])
    dOff = np.array([r["dwell_off_dev"] for r in rows])
    epr = np.array([r["epr"] for r in rows])
    asym = np.array([r["flux_asym"] for r in rows])

    # Hill coefficient at P_on = 0.5
    idx_mid = np.argmin(np.abs(Pon - 0.5))
    if 0 < idx_mid < len(Pon) - 1:
        nH = 4.0 * (Pon[idx_mid + 1] - Pon[idx_mid - 1]) / (np.log(grid[idx_mid + 1]) - np.log(grid[idx_mid - 1]))
    else:
        nH = np.nan

    print(f"\n=== {name} ===")
    print(f"  P_ON range: [{Pon.min():.6e}, {Pon.max():.6f}], E = {Pon.max()/Pon.min():.2f}, n_H@0.5 = {nH:.3f}")
    print(f"  T_C  range: [{Tc.min():.6f}, {Tc.max():.6f}] min, min/max = {Tc.min()/Tc.max():.6f}, max/min = {Tc.max()/Tc.min():.6f}")
    print(f"  tau_int:    [{ti.min():.6f}, {ti.max():.6f}] min, tau_slow: [{ts.min():.6f}, {ts.max():.6f}] min")
    print(f"  max Delta_AC = {dAC.max():.4e}, Delta_exp = {dExp.max():.4e}, Delta_box = {dBox.max():.4e}")
    print(f"  max dwell dev: ON = {dOn.max():.4e}, OFF = {dOff.max():.4e}")
    print(f"  max EPR = {epr.max():.4e} nats/min, max flux_asym = {asym.max():.4e}")


if __name__ == "__main__":
    f_grid = np.logspace(-7, 7, 160)
    c_grid = np.logspace(-9, 5, 160)
    sweep(lambda f: build_4state_cycle(f, b=60.0, E=1e3, r=1.04, eta=0.48, gamma=-6.32, nu=-1.69),
          f_grid, "Zoller 2026 4-state NEQ cycle (best-fit, b=60)")
    sweep(lambda f: build_4state_cycle(f, b=60.0, E=1e3, r=1.04, eta=0.50, gamma=0.0, nu=0.0),
          f_grid, "Zoller 2026 4-state EQ cycle (gamma=0, eta=0.5, b=60)")
    sweep(lambda c: build_5state_eq(c, b=60.0, E=1e3, tau=1.37, mode="const_b"),
          c_grid, "5-state EQ exact (const b=60, tau=1.37)")
    sweep(lambda c: build_5state_eq(c, b=60.0, E=1e3, tau=1.37, mode="const_kappa"),
          c_grid, "5-state EQ exact (const kappa, tau=1.37)")
    sweep(lambda c: build_6state_eq(c, b=60.0, E=1e3, tau=1.37, mode="const_b"),
          c_grid, "6-state EQ exact (const b=60, tau=1.37)")
    sweep(lambda c: build_6state_eq(c, b=60.0, E=1e3, tau=1.37, mode="const_kappa"),
          c_grid, "6-state EQ exact (const kappa, tau=1.37)")
