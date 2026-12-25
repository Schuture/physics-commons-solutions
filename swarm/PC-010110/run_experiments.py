#!/usr/bin/env python3
"""
PC-010110: Free fall in the metric reconstructed from bulk entanglement.
Reproducible numerical experiments (1 CPU thread, pure NumPy/SciPy).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010110/run_experiments.py
"""
import json
import os
import time
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.integrate import solve_ivp


# ---------------------------------------------------------------------------
# Helper functions: entanglement, mutual information, modular Hamiltonian
# ---------------------------------------------------------------------------

def h2(p):
    """Binary entropy in nats."""
    p = np.clip(p, 1e-15, 1.0 - 1e-15)
    return -(p * np.log(p) + (1.0 - p) * np.log(1.0 - p))


def fermi_mi_pair(C, i, j):
    """Exact mutual information I(i:j) for two spinless fermion sites."""
    sub = np.array([[C[i, i], C[i, j]], [C[j, i], C[j, j]]])
    ev = np.linalg.eigvalsh(sub)
    return float(h2(C[i, i]) + h2(C[j, j]) - np.sum(h2(ev)))


def fermi_mi_blocks(C, idxA, idxB):
    """Exact mutual information I(A:B) for two disjoint blocks of fermion sites."""
    idxAB = np.concatenate([idxA, idxB])
    SA = float(np.sum(h2(np.linalg.eigvalsh(C[np.ix_(idxA, idxA)]))))
    SB = float(np.sum(h2(np.linalg.eigvalsh(C[np.ix_(idxB, idxB)]))))
    SAB = float(np.sum(h2(np.linalg.eigvalsh(C[np.ix_(idxAB, idxAB)]))))
    return SA + SB - SAB


def fermi_entropy(C, idx):
    ev = np.linalg.eigvalsh(C[np.ix_(idx, idx)])
    return float(np.sum(h2(ev)))


def fermi_mod_ham(C, idx):
    """Single-particle modular Hamiltonian K_A = log((1-C_A)/C_A)."""
    Csub = C[np.ix_(idx, idx)]
    ev, ec = np.linalg.eigh(Csub)
    ev_c = np.clip(ev, 1e-13, 1.0 - 1e-13)
    K = (ec * np.log((1.0 - ev_c) / ev_c)) @ ec.conj().T
    return K, ev


def bose_g(nu):
    """Entropy of a single bosonic mode with symplectic eigenvalue nu >= 0.5."""
    nu = np.asarray(nu, dtype=float)
    t1 = (nu + 0.5) * np.log(nu + 0.5)
    diff = nu - 0.5
    t2 = np.where(diff > 1e-300, diff * np.log(np.maximum(diff, 1e-300)), 0.0)
    return t1 - t2


def bose_mi_2mode(ax, bx, ay, by, cp, cq):
    """
    Exact mutual information of a 2-mode zero-mean Gaussian state with
    covariance diag(ax,bx,ay,by) + off-diag cp*(phi_x phi_y), cq*(pi_x pi_y).
    Uses analytical 2nd-order Taylor expansion when |cp/sqrt(ax*ay)| and |cq/sqrt(bx*by)| < 1e-3
    to avoid catastrophic cancellation in float64.
    """
    u = cp / np.sqrt(ax * ay)
    v = cq / np.sqrt(bx * by)
    nux = np.sqrt(ax * bx)
    nuy = np.sqrt(ay * by)
    if max(abs(u), abs(v)) < 1e-3:
        # Exact second-order expansion of S(rho_x) + S(rho_y) - S(rho_xy)
        # using perturbation theory for eigenvalues of Lambda = (i Omega S)^2
        # Lambda has block eigenvalues [nux^2, nuy^2] at eps=0.
        # Compute via central differences only when safe, or exact closed form:
        # Det(lambda - Lambda) = lambda^2 - (nux^2 + nuy^2 + 2 cp cq) lambda + (ax ay - cp^2)(bx by - cq^2)
        d = nux * nux - nuy * nuy
        tr_pert = 2.0 * cp * cq
        det_pert = -(cp * cp * bx * by + cq * cq * ax * ay)  # O(eps^2)
        if abs(d) > 1e-6 * (nux * nux + nuy * nuy):
            # non-degenerate perturbation of lambda_1, lambda_2:
            # lambda_1^2 - (nux^2+nuy^2+tr) lambda_1 + (nux^2 nuy^2 + det_pert) = 0
            # dlambda_1 * (2 nux^2 - nux^2 - nuy^2) - tr * nux^2 + det_pert = 0
            dl1 = (tr_pert * nux * nux - det_pert) / d
            dl2 = (-tr_pert * nuy * nuy + det_pert) / d
            gp1 = np.log((nux + 0.5) / (nux - 0.5))
            gp2 = np.log((nuy + 0.5) / (nuy - 0.5))
            # Wait: check 2nd-order term in lambda_1!
            # lambda_1 = nux^2 + dl1 + O(eps^4) because tr_pert = O(cp*cq) and det_pert = O(eps^2)
            # So dnu_1 = dl1 / (2 nux), dnu_2 = dl2 / (2 nuy)!
            # Check: when cp = cq = 0, both vanish; and when cp*cq != 0, dl1 + dl2 = tr_pert = 2 cp cq!
            return float(-gp1 * dl1 / (2.0 * nux) - gp2 * dl2 / (2.0 * nuy))
        else:
            # symmetric limit nux == nuy = nu
            nu = 0.5 * (nux + nuy)
            gp = np.log((nu + 0.5) / (nu - 0.5))
            gpp = -1.0 / (nu * nu - 0.25)
            # exact symmetric formula: n_{+-} = nu * sqrt((1 +- u)(1 +- v))
            # sum dnu = nu * (2 u v - u^2 - v^2) / 4, sum dnu^2 = nu^2 * (u + v)^2 / 2
            return float(-(gp * nu * (2.0 * u * v - u * u - v * v) / 4.0
                           + 0.5 * gpp * nu * nu * 0.5 * (u + v) ** 2))
    # Direct exact symplectic eigenvalues
    Delta = ax * bx + ay * by + 2.0 * cp * cq
    detS = (ax * ay - cp * cp) * (bx * by - cq * cq)
    disc = max(Delta * Delta - 4.0 * detS, 0.0)
    nu1 = np.sqrt(max(0.5 * (Delta - np.sqrt(disc)), 0.25))
    nu2 = np.sqrt(max(0.5 * (Delta + np.sqrt(disc)), 0.25))
    return float(bose_g(nux) + bose_g(nuy) - bose_g(nu1) - bose_g(nu2))


# ---------------------------------------------------------------------------
# Experiment 1: 1+1D massive free Dirac & scalar fields with lapse N(x)
# ---------------------------------------------------------------------------

def build_1d_dirac_H(L, N_site, m_site, a=1.0, hopping=0.5):
    """
    Staggered 1D massive Dirac chain:
      H = N^{1/2} [ -sum (hopping/a)(c_j^dag c_{j+1} + hc) + sum (-1)^j m_j c_j^dag c_j ] N^{1/2}
    With hopping = 0.5, the continuum Fermi velocity is v = 2*hopping = 1.0.
    """
    H0 = np.zeros((L, L))
    idx = np.arange(L - 1)
    H0[idx, idx + 1] = -hopping / a
    H0[idx + 1, idx] = -hopping / a
    diag_sign = np.where(np.arange(L) % 2 == 0, 1.0, -1.0)
    H0[np.arange(L), np.arange(L)] = m_site * diag_sign
    sq = np.sqrt(N_site)
    return (sq[:, None] * H0) * sq[None, :]


def build_1d_scalar_TV(L, N_site, m0, a=1.0, periodic=False):
    """
    1D minimally coupled scalar Hamiltonian H = 0.5 pi^T T pi + 0.5 phi^T V phi
    with ds^2 = -N(x)^2 dt^2 + dx^2 (T = diag(N/a), V = -div(N grad)a + diag(N m0^2 a)).
    """
    T = N_site / a
    V = np.diag(N_site * (m0 * m0) * a)
    inv_a = 1.0 / a
    for j in range(L - 1):
        Nb = 0.5 * (N_site[j] + N_site[j + 1]) * inv_a
        V[j, j] += Nb
        V[j + 1, j + 1] += Nb
        V[j, j + 1] -= Nb
        V[j + 1, j] -= Nb
    if periodic:
        Nb = 0.5 * (N_site[L - 1] + N_site[0]) * inv_a
        V[L - 1, L - 1] += Nb
        V[0, 0] += Nb
        V[L - 1, 0] -= Nb
        V[0, L - 1] -= Nb
    else:
        V[0, 0] += N_site[0] * inv_a
        V[L - 1, L - 1] += N_site[L - 1] * inv_a
    return T, V


def scalar_corrs_dense(T, V):
    sqT = np.sqrt(T)
    M = (sqT[:, None] * V) * sqT[None, :]
    ev, ec = np.linalg.eigh(M)
    sq = np.sqrt(ev)
    isq = 1.0 / sq
    Gphi = 0.5 * (sqT[:, None] * ((ec * isq) @ ec.T)) * sqT[None, :]
    Gpi = 0.5 * ((1.0 / sqT)[:, None] * ((ec * sq) @ ec.T)) * (1.0 / sqT)[None, :]
    return Gphi, Gpi


def exp1_1d_lapse():
    print("Running Experiment 1 (1+1D massive Dirac & scalar with lapse N(x))...")
    res = {"table_1a_semiclassical": [], "table_1b_continuum": [], "wavepacket_bound": {}, "wavepacket_travel": {}, "scalar_pert_check": []}
    alpha = 0.5
    m0 = 0.5

    # Table 1A: Semiclassical limit m0 * Lc -> infinity at fixed m0*a = 0.5
    for L in [120, 240, 480, 960]:
        x = np.arange(L, dtype=float)
        Lc = L / 12.0
        Ns = 1.0 - alpha * np.exp(-0.5 * ((x - L / 2.0) / Lc) ** 2)
        # Dirac
        H0 = build_1d_dirac_H(L, np.ones(L), np.full(L, m0))
        HN = build_1d_dirac_H(L, Ns, np.full(L, m0))
        _, ec0 = np.linalg.eigh(H0)
        _, ecN = np.linalg.eigh(HN)
        C0 = ec0[:, :L // 2] @ ec0[:, :L // 2].T
        CN = ecN[:, :L // 2] @ ecN[:, :L // 2].T
        sl = slice(L // 4, 3 * L // 4)
        max_dC = float(np.max(np.abs(CN[sl, sl] - C0[sl, sl])))
        # CCM MI metric factor from differential distance between r1 and r2 at center
        i0 = L // 2 - 4
        mi_ratios = {}
        for r1, r2 in [(4, 6), (6, 8), (5, 7)]:
            I0_1, I0_2 = fermi_mi_pair(C0, i0, i0 + r1), fermi_mi_pair(C0, i0, i0 + r2)
            IN_1, IN_2 = fermi_mi_pair(CN, i0, i0 + r1), fermi_mi_pair(CN, i0, i0 + r2)
            d0 = -0.5 * np.log(I0_2 / I0_1)
            dN = -0.5 * np.log(IN_2 / IN_1)
            mi_ratios[f"r{r1}_{r2}"] = float(dN / d0)
        # Half-chain entropy & modular Hamiltonian hopping near cut L/2
        idxL = np.arange(L // 2)
        S0 = fermi_entropy(C0, idxL)
        SN = fermi_entropy(CN, idxL)
        K0, _ = fermi_mod_ham(C0, idxL)
        KN, _ = fermi_mod_ham(CN, idxL)
        K_ratio = float(KN[L // 2 - 2, L // 2 - 1] / K0[L // 2 - 2, L // 2 - 1])
        # Scalar
        T0, V0 = build_1d_scalar_TV(L, np.ones(L), m0)
        TN, VN = build_1d_scalar_TV(L, Ns, m0)
        Gp0, Gq0 = scalar_corrs_dense(T0, V0)
        GpN, GqN = scalar_corrs_dense(TN, VN)
        max_dGp = float(np.max(np.abs(GpN[sl, sl] - Gp0[sl, sl])))
        max_dGq = float(np.max(np.abs(GqN[sl, sl] - Gq0[sl, sl])))
        is0 = L // 2 - 3
        sI0_1 = bose_mi_2mode(Gp0[is0, is0], Gq0[is0, is0], Gp0[is0 + 4, is0 + 4], Gq0[is0 + 4, is0 + 4], Gp0[is0, is0 + 4], Gq0[is0, is0 + 4])
        sI0_2 = bose_mi_2mode(Gp0[is0, is0], Gq0[is0, is0], Gp0[is0 + 6, is0 + 6], Gq0[is0 + 6, is0 + 6], Gp0[is0, is0 + 6], Gq0[is0, is0 + 6])
        sIN_1 = bose_mi_2mode(GpN[is0, is0], GqN[is0, is0], GpN[is0 + 4, is0 + 4], GqN[is0 + 4, is0 + 4], GpN[is0, is0 + 4], GqN[is0, is0 + 4])
        sIN_2 = bose_mi_2mode(GpN[is0, is0], GqN[is0, is0], GpN[is0 + 6, is0 + 6], GqN[is0 + 6, is0 + 6], GpN[is0, is0 + 6], GqN[is0, is0 + 6])
        sc_mi_ratio = float(np.log(sIN_2 / sIN_1) / np.log(sI0_2 / sI0_1))
        row = {
            "L": L, "Lc": Lc, "m0_Lc": m0 * Lc,
            "dirac_max_dC": max_dC,
            "dirac_hMI_ratio_r4_6": mi_ratios["r4_6"],
            "dirac_hMI_ratio_r6_8": mi_ratios["r6_8"],
            "dirac_hMI_ratio_r5_7": mi_ratios["r5_7"],
            "dirac_S0": S0, "dirac_SN": SN, "dirac_abs_dS": abs(SN - S0),
            "dirac_K_cut_ratio": K_ratio,
            "scalar_max_dGphi": max_dGp, "scalar_max_dGpi": max_dGq,
            "scalar_hMI_ratio_r4_6": sc_mi_ratio,
            "true_optical_ratio": 1.0 / (1.0 - alpha),
        }
        res["table_1a_semiclassical"].append(row)
        print(f"  1A L={L:3d} m0*Lc={m0*Lc:4.1f}: dC={max_dC:.3e} d_hMI={mi_ratios['r4_6']:.6f} |dS|={abs(SN-S0):.3e} Krat={K_ratio:.6f} | dGp={max_dGp:.3e} s_hMI={sc_mi_ratio:.6f}")

    # Table 1B: Continuum limit a -> 0 at fixed physical m0 * Lc = 6.0
    m0_Lc_fix = 6.0
    m0_phys = 1.0
    Lc_phys = m0_Lc_fix / m0_phys
    L_phys = 12.0 * Lc_phys
    for N_lat in [144, 288, 576]:
        a = L_phys / N_lat
        x = (np.arange(N_lat, dtype=float) + 0.5) * a
        Ns = 1.0 - alpha * np.exp(-0.5 * ((x - L_phys / 2.0) / Lc_phys) ** 2)
        H0 = build_1d_dirac_H(N_lat, np.ones(N_lat), np.full(N_lat, m0_phys), a=a)
        HN = build_1d_dirac_H(N_lat, Ns, np.full(N_lat, m0_phys), a=a)
        _, ec0 = np.linalg.eigh(H0)
        _, ecN = np.linalg.eigh(HN)
        C0 = ec0[:, :N_lat // 2] @ ec0[:, :N_lat // 2].T
        CN = ecN[:, :N_lat // 2] @ ecN[:, :N_lat // 2].T
        # physical distance r1 = 1.0, r2 = 2.0 (always even steps if N_lat/72 is even)
        step1 = int(round(1.0 / a))
        step2 = int(round(2.0 / a))
        if step1 % 2 == 1: step1 += 1
        if step2 % 2 == 1: step2 += 1
        i0 = N_lat // 2 - step1
        I0_1, I0_2 = fermi_mi_pair(C0, i0, i0 + step1), fermi_mi_pair(C0, i0, i0 + step2)
        IN_1, IN_2 = fermi_mi_pair(CN, i0, i0 + step1), fermi_mi_pair(CN, i0, i0 + step2)
        d_ratio = float(np.log(IN_2 / IN_1) / np.log(I0_2 / I0_1))
        idxL = np.arange(N_lat // 2)
        S0, SN = fermi_entropy(C0, idxL), fermi_entropy(CN, idxL)
        # Also scalar continuum check
        T0, V0 = build_1d_scalar_TV(N_lat, np.ones(N_lat), m0_phys, a=a)
        TN, VN = build_1d_scalar_TV(N_lat, Ns, m0_phys, a=a)
        Gp0, Gq0 = scalar_corrs_dense(T0, V0)
        GpN, GqN = scalar_corrs_dense(TN, VN)
        # normalized pointwise relative diff at physical separation r = 1.5
        sr = int(round(1.5 / a))
        ic = N_lat // 2 - sr // 2
        rel_Gp = float(abs(GpN[ic, ic + sr] - Gp0[ic, ic + sr]) / abs(Gp0[ic, ic + sr]))
        sI0_1 = bose_mi_2mode(Gp0[ic, ic], Gq0[ic, ic], Gp0[ic + step1, ic + step1], Gq0[ic + step1, ic + step1], Gp0[ic, ic + step1], Gq0[ic, ic + step1])
        sI0_2 = bose_mi_2mode(Gp0[ic, ic], Gq0[ic, ic], Gp0[ic + step2, ic + step2], Gq0[ic + step2, ic + step2], Gp0[ic, ic + step2], Gq0[ic, ic + step2])
        sIN_1 = bose_mi_2mode(GpN[ic, ic], GqN[ic, ic], GpN[ic + step1, ic + step1], GqN[ic + step1, ic + step1], GpN[ic, ic + step1], GqN[ic, ic + step1])
        sIN_2 = bose_mi_2mode(GpN[ic, ic], GqN[ic, ic], GpN[ic + step2, ic + step2], GqN[ic + step2, ic + step2], GpN[ic, ic + step2], GqN[ic, ic + step2])
        sc_ratio = float(np.log(sIN_2 / sIN_1) / np.log(sI0_2 / sI0_1))
        row = {
            "N_lat": N_lat, "m0_a": m0_phys * a, "m0_Lc": m0_Lc_fix,
            "dirac_hMI_ratio": d_ratio, "dirac_dS": float(SN - S0),
            "scalar_rel_dGp_r1p5": rel_Gp, "scalar_hMI_ratio": sc_ratio,
        }
        res["table_1b_continuum"].append(row)
        print(f"  1B N={N_lat:3d} m0*a={m0_phys*a:.4f}: d_hMI={d_ratio:.6f} dS={SN-S0:.6e} | sc_rel_dGp={rel_Gp:.6e} s_hMI={sc_ratio:.6f}")

    # 1C: Wave-packet evolution in 1+1D staggered Dirac chain with Gaussian lapse well
    # Bound massive packet AND ultra-relativistic traveling packet (converge in L=480, 960)
    def run_1d_wp(L, m0_wp, q0, x0_frac, sigma_frac, T_end, n_out=60):
        x = np.arange(L, dtype=float)
        xc = L / 2.0
        Lc = L / 12.0
        Ns = 1.0 - alpha * np.exp(-0.5 * ((x - xc) / Lc) ** 2)
        dN_fn = lambda xv: alpha * ((xv - xc) / (Lc * Lc)) * np.exp(-0.5 * ((xv - xc) / Lc) ** 2)
        N_fn = lambda xv: 1.0 - alpha * np.exp(-0.5 * ((xv - xc) / Lc) ** 2)
        HN = build_1d_dirac_H(L, Ns, np.full(L, m0_wp))
        ev, ec = np.linalg.eigh(HN)
        # Construct positive-energy Gaussian wave packet at x0, momentum k0 = pi/2 - q0
        # For staggered chain H0 = -0.5 sum (c_j^dag c_{j+1} + hc) + m0 sum (-1)^j c_j^dag c_j:
        # In 2-site unit cell (a_n = c_{2n}, b_n = c_{2n+1}), H0(k) = -cos(k/2) [cos(k/2) sx + sin(k/2) sy] + m0 sz
        # Wait: exact single-site plane wave with k = pi/2 - q has H0 = -cos(k) = -sin(q)
        # Build 2-site spinor eigenstate at momentum q0 (in units of single-site lattice spacing):
        # a_n = c_{2n} ~ e^{i q0 (2n)}, b_n = c_{2n+1} ~ e^{i q0 (2n+1)}:
        # H_cell(q0) = [[m0, -cos(q0)], [-cos(q0), -m0]] -> wait: near q0 = pi/2, cos(q0) = sin(pi/2 - q0)!
        # Let p0 = pi/2 - q0 (small momentum around Dirac point pi/2).
        k_cell = np.pi / 2.0 + q0
        h2 = np.array([[m0_wp, -np.cos(k_cell)], [-np.cos(k_cell), -m0_wp]])
        ev2, ec2 = np.linalg.eigh(h2)
        u_pos = ec2[:, 1]  # positive-energy spinor
        x0 = x0_frac * L
        sigma = sigma_frac * L
        psi0 = np.zeros(L, dtype=complex)
        env = np.exp(-0.5 * ((x - x0) / sigma) ** 2)
        phase = np.exp(1j * k_cell * x)
        psi0[0::2] = env[0::2] * phase[0::2] * u_pos[0]
        psi0[1::2] = env[1::2] * phase[1::2] * u_pos[1]
        # Project onto positive-energy subspace of HN (negligible negative part in semiclassical limit)
        coeffs = ec.T @ psi0
        pos_mask = ev > 0
        neg_frac = float(np.sum(np.abs(coeffs[~pos_mask]) ** 2) / np.sum(np.abs(coeffs) ** 2))
        coeffs[~pos_mask] = 0.0
        coeffs /= np.linalg.norm(coeffs)
        # Exact spectral evolution
        ts = np.linspace(0.0, T_end, n_out)
        xs_wp = np.zeros(n_out)
        stds_wp = np.zeros(n_out)
        for ti, t in enumerate(ts):
            psi = ec @ (coeffs * np.exp(-1j * ev * t))
            prob = np.abs(psi) ** 2
            xm = float(np.sum(x * prob))
            xs_wp[ti] = xm
            stds_wp[ti] = float(np.sqrt(np.sum(((x - xm) ** 2) * prob)))
        v0_num = (xs_wp[1] - xs_wp[0]) / (ts[1] - ts[0])
        sgn = 1.0 if v0_num >= 0 else -1.0
        p0_eff = sgn * abs(q0)
        def ode_cont(t, y):
            xv, pv = y
            Nv = N_fn(xv)
            dNv = dN_fn(xv)
            E = np.sqrt(pv * pv + m0_wp * m0_wp)
            return [Nv * pv / E, -dNv * E]
        def ode_lat(t, y):
            xv, pv = y
            Nv = N_fn(xv)
            dNv = dN_fn(xv)
            E = np.sqrt(np.sin(pv) ** 2 + m0_wp * m0_wp)
            return [Nv * np.sin(pv) * np.cos(pv) / E, -dNv * E]
        sol_c = solve_ivp(ode_cont, (0.0, T_end), [xs_wp[0], p0_eff], t_eval=ts, rtol=1e-10, atol=1e-12)
        sol_l = solve_ivp(ode_lat, (0.0, T_end), [xs_wp[0], p0_eff], t_eval=ts, rtol=1e-10, atol=1e-12)
        # Flat entanglement geodesic (N=1): constant velocity v = p0_eff / sqrt(p0_eff^2 + m0^2)
        v_ent = p0_eff / np.sqrt(p0_eff * p0_eff + m0_wp * m0_wp)
        xs_ent = xs_wp[0] + v_ent * ts
        v_ent_lat = np.sin(p0_eff) * np.cos(p0_eff) / np.sqrt(np.sin(p0_eff) ** 2 + m0_wp * m0_wp)
        xs_ent_lat = xs_wp[0] + v_ent_lat * ts
        # Check backreaction on entanglement entropy & distant MI of 1-particle excitation
        E_wp = float(np.sum(ev * np.abs(coeffs) ** 2))
        psi_0 = ec @ coeffs
        # Note: C_exc = C_gs + psi_0 psi_0^\dag (since psi_0 is strictly in positive-energy subspace)
        C_gs = ec[:, :L // 2] @ ec[:, :L // 2].T
        C_ex = C_gs + np.outer(psi_0, psi_0.conj())
        dS_far = abs(fermi_entropy(C_ex, np.arange(L // 6)) - fermi_entropy(C_gs, np.arange(L // 6)))
        return {
            "L": L, "Lc": Lc, "m0": m0_wp, "q0": q0, "sigma": sigma, "T_end": T_end,
            "E_wp": E_wp, "neg_energy_frac": neg_frac, "dS_far": dS_far,
            "max_err_vs_cont_geo_over_Lc": float(np.max(np.abs(xs_wp - sol_c.y[0])) / Lc),
            "max_err_vs_lat_geo_over_Lc": float(np.max(np.abs(xs_wp - sol_l.y[0])) / Lc),
            "max_err_vs_ent_geo_over_Lc": float(np.max(np.abs(xs_wp - xs_ent)) / Lc),
            "final_x_wp_minus_xc_over_Lc": float((xs_wp[-1] - xc) / Lc),
            "final_x_lat_minus_xc_over_Lc": float((sol_l.y[0, -1] - xc) / Lc),
            "final_x_ent_minus_xc_over_Lc": float((xs_ent[-1] - xc) / Lc),
            "x_min_over_Lc": float((np.min(xs_wp) - xc) / Lc),
            "x_max_over_Lc": float((np.max(xs_wp) - xc) / Lc),
            "lat_x_min_over_Lc": float((np.min(sol_l.y[0]) - xc) / Lc),
            "lat_x_max_over_Lc": float((np.max(sol_l.y[0]) - xc) / Lc),
            "cont_x_max_over_Lc": float((np.max(sol_c.y[0]) - xc) / Lc),
            "sample_t_over_Lc": (ts[::6] / Lc).tolist(),
            "sample_x_wp_over_Lc": ((xs_wp[::6] - xc) / Lc).tolist(),
            "sample_x_cont_over_Lc": ((sol_c.y[0, ::6] - xc) / Lc).tolist(),
            "sample_x_ent_over_Lc": ((xs_ent[::6] - xc) / Lc).tolist(),
        }

    # Bound massive wave packet oscillating inside Gaussian lapse well!
    # E/m0 = 0.5 * sqrt(0.3^2 + 0.5^2) / 0.5 = 0.5831 => turning point N = 0.5831 => |x-xc|/Lc = sqrt(2 ln(0.5/0.4169)) = 0.603
    # Better: use q0 = 0.45, m0 = 0.5 => E/m0 = 0.5 * sqrt(0.45^2 + 0.25)/0.5 = 0.6727 => N = 0.6727 => |x-xc|/Lc = sqrt(2 ln(0.5/0.3273)) = 0.921!
    for L in [480, 960]:
        Lc = L / 12.0
        rb = run_1d_wp(L, m0_wp=0.5, q0=0.45, x0_frac=0.5, sigma_frac=1.0 / 64.0, T_end=14.0 * Lc, n_out=141)
        rt = run_1d_wp(L, m0_wp=0.1, q0=0.4, x0_frac=0.25, sigma_frac=1.0 / 48.0, T_end=8.0 * Lc, n_out=121)
        res["wavepacket_bound"][f"L{L}"] = rb
        res["wavepacket_travel"][f"L{L}"] = rt
        print(f"  1C BOUND  L={L}: range/Lc=[{rb['x_min_over_Lc']:.4f},{rb['x_max_over_Lc']:.4f}] (lat=[{rb['lat_x_min_over_Lc']:.4f},{rb['lat_x_max_over_Lc']:.4f}], ent_fin={rb['final_x_ent_minus_xc_over_Lc']:.2f}) | err_lat/Lc={rb['max_err_vs_lat_geo_over_Lc']:.4f} err_cont/Lc={rb['max_err_vs_cont_geo_over_Lc']:.4f} err_ent/Lc={rb['max_err_vs_ent_geo_over_Lc']:.2f}")
        print(f"  1C TRAVEL L={L}: xfin/Lc={rt['final_x_wp_minus_xc_over_Lc']:.4f} (lat={rt['final_x_lat_minus_xc_over_Lc']:.4f}, ent={rt['final_x_ent_minus_xc_over_Lc']:.4f}) | err_lat/Lc={rt['max_err_vs_lat_geo_over_Lc']:.4f} err_cont/Lc={rt['max_err_vs_cont_geo_over_Lc']:.4f} err_ent/Lc={rt['max_err_vs_ent_geo_over_Lc']:.4f}")

    # Verify exact linearized 1D scalar perturbation formula:
    # <p| delta<phi phi^T> |k> = eps * Phi_tilde(p-k) * (omega_p omega_k - p k - m0^2) / (2 omega_p omega_k (omega_p + omega_k))
    # (on periodic ring with discrete lattice dispersion omega_k = sqrt(4 sin^2(k/2) + m0^2))
    L_p = 128
    m0_p = 0.5
    x_p = np.arange(L_p, dtype=float)
    q_mode = 2 # Phi(x) = cos(2*pi*q_mode*x/L_p)
    Phi = np.cos(2.0 * np.pi * q_mode * x_p / L_p)
    ks = 2.0 * np.pi * np.fft.fftfreq(L_p)
    om_k = np.sqrt(4.0 * np.sin(0.5 * ks) ** 2 + m0_p ** 2)
    T0, V0 = build_1d_scalar_TV(L_p, np.ones(L_p), m0_p, periodic=True)
    Gp0, _ = scalar_corrs_dense(T0, V0)
    # Build momentum-space analytical delta G (continuum formula evaluated on lattice momenta; check q_mode=2 -> small q)
    # First check exact lattice-kernel version:
    # V1_{jk} comes from 0.5*(Phi_j+Phi_k) on bonds and Phi_j m0^2 on sites ->
    # <p|V1|k> = Phi_tilde(p-k) * (4 sin(p/2) sin(k/2) cos((p-k)/2) + m0^2)
    # Check p*k limit: 4*(p/2)*(k/2)*1 = p*k! Exact!
    # Also exact <p|delta G|k> = eps * Phi_tilde(p-k) * (om_p*om_k - 4 sin(p/2)sin(k/2)cos((p-k)/2) - m0^2) / (2 om_p om_k (om_p+om_k))
    for eps in [1e-2, 1e-3, 1e-4]:
        TN, VN = build_1d_scalar_TV(L_p, 1.0 + eps * Phi, m0_p, periodic=True)
        GpN, _ = scalar_corrs_dense(TN, VN)
        dG_num = (GpN - Gp0) / eps
        # Transform to momentum space: F @ dG_num @ F^\dag
        U = np.exp(-1j * np.outer(ks, x_p)) / np.sqrt(L_p)
        dG_mom = U @ dG_num @ U.conj().T
        # Analytical prediction on the nonzero sideband p - k = +- 2*pi*q_mode/L_p (coeff 0.5)
        errs_lat, errs_cont = [], []
        for idx_k in range(L_p):
            for sgn in (+q_mode, -q_mode):
                idx_p = (idx_k + sgn) % L_p
                kp, kk = ks[idx_p], ks[idx_k]
                op, ok = om_k[idx_p], om_k[idx_k]
                dot_lat = 4.0 * np.sin(0.5 * kp) * np.sin(0.5 * kk) * np.cos(0.5 * (kp - kk))
                pred_lat = 0.5 * (op * ok - dot_lat - m0_p ** 2) / (2.0 * op * ok * (op + ok))
                num_val = np.real(dG_mom[idx_p, idx_k])
                errs_lat.append(abs(num_val - pred_lat))
                if abs(kp) < 0.5 and abs(kk) < 0.5:
                    op_c, ok_c = np.sqrt(kp * kp + m0_p ** 2), np.sqrt(kk * kk + m0_p ** 2)
                    pred_cont = 0.5 * (op_c * ok_c - kp * kk - m0_p ** 2) / (2.0 * op_c * ok_c * (op_c + ok_c))
                    errs_cont.append(abs(num_val - pred_cont) / max(abs(pred_cont), 1e-12))
        row = {"eps": eps, "max_err_exact_lattice_formula": float(max(errs_lat)), "max_rel_err_continuum_lowk": float(max(errs_cont))}
        res["scalar_pert_check"].append(row)
        print(f"  1D scalar pert eps={eps:.0e}: max|err_lat|={row['max_err_exact_lattice_formula']:.3e} rel_err_cont_lowk={row['max_rel_err_continuum_lowk']:.3e}")

    return res


# ---------------------------------------------------------------------------
# Experiment 2: Exact periodic Möbius free-fermion chain (Theorem 2)
# ---------------------------------------------------------------------------

def build_mobius_H(L, beta, apbc=True):
    j = np.arange(L, dtype=float)
    v = np.cosh(2.0 * beta) - np.sinh(2.0 * beta) * np.cos(2.0 * np.pi * (j + 0.5) / L)
    H = np.zeros((L, L))
    for k in range(L - 1):
        H[k, k + 1] = H[k + 1, k] = -0.5 * v[k]
    s = -1.0 if apbc else 1.0
    H[L - 1, 0] = H[0, L - 1] = -0.5 * s * v[L - 1]
    return H, v


def exp2_mobius_1d():
    print("Running Experiment 2 (Exact periodic Möbius free-fermion chain)...")
    res = {"state_invariance": [], "wavepacket": {}}
    configs = [(64, True, 0.5), (128, True, 0.5), (256, True, 0.5), (512, True, 0.5),
               (66, False, 0.5), (130, False, 0.5), (258, False, 0.5),
               (128, True, 1.0), (256, True, 1.0), (512, True, 1.0)]
    for L, apbc, beta in configs:
        H0, _ = build_mobius_H(L, 0.0, apbc=apbc)
        Hb, vb = build_mobius_H(L, beta, apbc=apbc)
        ev0, ec0 = np.linalg.eigh(H0)
        evb, ecb = np.linalg.eigh(Hb)
        C0 = ec0[:, :L // 2] @ ec0[:, :L // 2].T
        Cb = ecb[:, :L // 2] @ ecb[:, :L // 2].T
        # Check commutator ||[Hb, P_-(H0)]||_F
        comm = np.linalg.norm(Hb @ C0 - C0 @ Hb)
        max_dC = float(np.max(np.abs(Cb - C0)))
        idxL = np.arange(L // 2)
        S0, Sb = fermi_entropy(C0, idxL), fermi_entropy(Cb, idxL)
        K0, eK0 = fermi_mod_ham(C0, idxL)
        Kb, eKb = fermi_mod_ham(Cb, idxL)
        # Compare K_nn near cut (where eigenvalues of C_A are well-conditioned)
        max_dK_cut = float(np.max(np.abs(Kb[L // 2 - 5:L // 2, L // 2 - 5:L // 2] - K0[L // 2 - 5:L // 2, L // 2 - 5:L // 2])))
        # Compare max |I(i:j)| difference across all pairs with j = i + 1, 3, 5, L/4
        max_dI = 0.0
        for i in [0, L // 4, L // 2]:
            for r in [1, 3, 5, L // 4 + 1]:
                j = (i + r) % L
                max_dI = max(max_dI, abs(fermi_mi_pair(Cb, i, j) - fermi_mi_pair(C0, i, j)))
        # Determinant positivity check via log-product
        sign_det = float(np.prod(np.sign(evb)))
        row = {
            "L": L, "BC": "APBC" if apbc else "PBC", "beta": beta,
            "v_max_over_v_min": float(np.max(vb) / np.min(vb)),
            "gap0": float(ev0[L // 2] - ev0[L // 2 - 1]),
            "gapb": float(evb[L // 2] - evb[L // 2 - 1]),
            "comm_norm": float(comm), "max_dC": max_dC,
            "max_dI": float(max_dI), "abs_dS": float(abs(Sb - S0)),
            "max_dK_near_cut": max_dK_cut, "sign_det_Hb": sign_det,
        }
        res["state_invariance"].append(row)
        print(f"  Mobius L={L:3d} {row['BC']:4s} beta={beta}: vratio={row['v_max_over_v_min']:.2f} ||[H,P]||={comm:.2e} max|dC|={max_dC:.2e} max|dI|={max_dI:.2e} |dS|={abs(Sb-S0):.2e} max|dK|={max_dK_cut:.2e}")

    # Wave-packet evolution on periodic Möbius ring (right-moving near k = +pi/2)
    for beta, L_list in [(0.5, [128, 256, 512]), (1.0, [256, 512, 1024])]:
        for L in L_list:
            Hb, vb = build_mobius_H(L, beta, apbc=True)
            evb, ecb = np.linalg.eigh(Hb)
            j = np.arange(L, dtype=float)
            x0 = 0.25 * L  # theta0 = pi/2
            sigma = L / (24.0 if beta < 0.8 else 16.0)
            # Periodic distance to x0
            dx = (j - x0 + 0.5 * L) % L - 0.5 * L
            psi0 = np.exp(-0.5 * (dx / sigma) ** 2) * np.exp(1j * (np.pi / 2.0) * j)
            # Project onto positive-energy subspace of H0 (which equals positive subspace of Hb!)
            H0, _ = build_mobius_H(L, 0.0, apbc=True)
            ev0, ec0 = np.linalg.eigh(H0)
            c0 = ec0.T @ psi0
            c0[ev0 < 0] = 0.0
            psi_exc = ec0 @ c0
            psi_exc /= np.linalg.norm(psi_exc)
            # Evolve with Hb
            cb = ecb.T @ psi_exc
            T_end = 0.6 * L  # covers angle ~ 1.2 pi on flat ring
            n_out = 97
            ts = np.linspace(0.0, T_end, n_out)
            thetas_wp = np.zeros(n_out)
            # circular mean angle theta = arg(sum |psi_j|^2 exp(i 2 pi (j+0.5) / L))
            ang = 2.0 * np.pi * j / L
            ei_ang = np.exp(1j * ang)
            for ti, t in enumerate(ts):
                psi = ecb @ (cb * np.exp(-1j * evb * t))
                prob = np.abs(psi) ** 2
                thetas_wp[ti] = np.angle(np.sum(prob * ei_ang))
            thetas_wp = np.unwrap(thetas_wp)
            if thetas_wp[0] < 0:
                thetas_wp += 2.0 * np.pi
            th0 = thetas_wp[0]
            # Exact Möbius null geodesic: dtheta/dt = (2 pi / L) * [cosh(2b) - sinh(2b) cos(theta)]
            def geo_ode(t, y):
                return [(2.0 * np.pi / L) * (np.cosh(2.0 * beta) - np.sinh(2.0 * beta) * np.cos(y[0]))]
            sol = solve_ivp(geo_ode, (0.0, T_end), [th0], t_eval=ts, rtol=1e-11, atol=1e-13)
            th_geo = sol.y[0]
            # Closed-form check: tan(theta/2) = exp(-2 beta) * tan(u/2) where u(t) = u0 + 2*pi*t/L
            u0 = 2.0 * np.arctan(np.exp(2.0 * beta) * np.tan(0.5 * th0))
            u_t = u0 + 2.0 * np.pi * ts / L
            th_closed = np.unwrap(2.0 * np.arctan(np.exp(-2.0 * beta) * np.tan(0.5 * u_t)))
            # Fix branch offset of pi if any
            th_closed += 2.0 * np.pi * round((th_geo[0] - th_closed[0]) / (2.0 * np.pi))
            closed_err = float(np.max(np.abs(th_geo - th_closed)))
            # Flat entanglement-reconstructed metric geodesic: constant speed 2*pi/L
            th_ent = th0 + 2.0 * np.pi * ts / L
            # Speed ratio measured at slow region (near theta = 0/2pi) vs fast region (near theta = pi)
            vel_wp = np.gradient(thetas_wp, ts) * (L / (2.0 * np.pi))
            # Check backreaction on S([L/2, L]) when packet starts at L/4
            C0 = ec0[:, :L // 2] @ ec0[:, :L // 2].T
            Cex = C0 + np.outer(psi_exc, psi_exc.conj())
            idx_opp = np.arange(L // 2, L)
            dS_opp = abs(fermi_entropy(Cex, idx_opp) - fermi_entropy(C0, idx_opp))
            key = f"b{beta}_L{L}"
            res["wavepacket"][key] = {
                "beta": beta, "L": L, "sigma": sigma,
                "ode_vs_closed_err": closed_err,
                "max_err_wp_vs_mobius_rad": float(np.max(np.abs(thetas_wp - th_geo))),
                "max_err_wp_vs_ent_rad": float(np.max(np.abs(thetas_wp - th_ent))),
                "v_wp_min": float(np.min(vel_wp[2:-2])), "v_wp_max": float(np.max(vel_wp[2:-2])),
                "v_mobius_min_theory": float(np.exp(-2.0 * beta)), "v_mobius_max_theory": float(np.exp(2.0 * beta)),
                "dS_opposite_half": float(dS_opp),
                "sample_tau": (2.0 * np.pi * ts[::8] / L).tolist(),
                "sample_theta_wp": thetas_wp[::8].tolist(),
                "sample_theta_mobius": th_geo[::8].tolist(),
                "sample_theta_ent": th_ent[::8].tolist(),
            }
            print(f"  Mobius WP b={beta} L={L:3d}: err_mob={res['wavepacket'][key]['max_err_wp_vs_mobius_rad']:.4f} rad | err_ent={res['wavepacket'][key]['max_err_wp_vs_ent_rad']:.4f} rad | v=[{np.min(vel_wp[2:-2]):.3f},{np.max(vel_wp[2:-2]):.3f}] vs theory [{np.exp(-2*beta):.3f},{np.exp(2*beta):.3f}] | dS_opp={dS_opp:.2e}")
    return res


# ---------------------------------------------------------------------------
# Experiment 3: 2+1D massive free scalar field (lapse, positive control, Schwarzschild)
# ---------------------------------------------------------------------------

def build_2d_TV(N, N_fn, Om_fn, m0, a=1.0):
    xs = (np.arange(N) - (N - 1) / 2.0) * a
    X, Y = np.meshgrid(xs, xs, indexing='ij')
    Nxy = N_fn(X, Y).ravel()
    Oxy = Om_fn(X, Y).ravel()
    Tinv = (Oxy * Oxy) / Nxy
    # Vectorized 5-point stencil for V = -div(N grad) + N * Om^2 * m0^2 (Dirichlet BC at outer box)
    inv_a2 = 1.0 / (a * a)
    N2d = Nxy.reshape(N, N)
    diag = (Nxy * (Oxy * Oxy) * (m0 * m0)).reshape(N, N).copy()
    rows, cols, vals = [], [], []
    # x-bonds (i, i+1)
    Nb_x = 0.5 * (N2d[:-1, :] + N2d[1:, :]) * inv_a2
    diag[:-1, :] += Nb_x
    diag[1:, :] += Nb_x
    ii, jj = np.meshgrid(np.arange(N - 1), np.arange(N), indexing='ij')
    p = (ii * N + jj).ravel()
    q = ((ii + 1) * N + jj).ravel()
    w = -Nb_x.ravel()
    rows += [p, q]; cols += [q, p]; vals += [w, w]
    # y-bonds (j, j+1)
    Nb_y = 0.5 * (N2d[:, :-1] + N2d[:, 1:]) * inv_a2
    diag[:, :-1] += Nb_y
    diag[:, 1:] += Nb_y
    ii, jj = np.meshgrid(np.arange(N), np.arange(N - 1), indexing='ij')
    p = (ii * N + jj).ravel()
    q = (ii * N + (jj + 1)).ravel()
    w = -Nb_y.ravel()
    rows += [p, q]; cols += [q, p]; vals += [w, w]
    # Dirichlet boundary contributions
    diag[0, :] += N2d[0, :] * inv_a2
    diag[-1, :] += N2d[-1, :] * inv_a2
    diag[:, 0] += N2d[:, 0] * inv_a2
    diag[:, -1] += N2d[:, -1] * inv_a2
    p_all = np.arange(N * N)
    rows.append(p_all); cols.append(p_all); vals.append(diag.ravel())
    V = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N * N, N * N))
    return Tinv, V, X, Y


def green_col_2d(Tinv, V, src_idx, m0, n_omega=24):
    """Exact ground-state correlator columns G_phi[:, src], G_pi[:, src] via Gauss-Legendre in omega."""
    ts, ws = np.polynomial.legendre.leggauss(n_omega)
    ts = 0.25 * np.pi * (ts + 1.0)
    ws = 0.25 * np.pi * ws
    Ntot = V.shape[0]
    rhs = np.zeros(Ntot)
    rhs[src_idx] = 1.0
    Vcol = np.asarray(V[:, src_idx].toarray()).ravel()
    Gphi = np.zeros(Ntot)
    Gpi = np.zeros(Ntot)
    Gpi_diag = 0.0
    Tinv_mat = sp.diags(Tinv, format='csc')
    m_sc = max(m0, 0.25) * 1.5
    for t, w in zip(ts, ws):
        om = m_sc * np.tan(t)
        dom = m_sc / (np.cos(t) ** 2)
        u = spla.spsolve(V + (om * om) * Tinv_mat, rhs)
        fac = w * dom / np.pi
        Gphi += fac * u
        Gpi -= fac * (om * om) * (Tinv * u) * Tinv[src_idx]
        Gpi_diag += fac * Tinv[src_idx] * float(np.dot(Vcol, u))
    Gpi[src_idx] = Gpi_diag
    return Gphi, Gpi


def evolve_2d_scalar_lensing(N, a, N_fn, Om_fn, m0, k0, x_launch, b, sigma, T_end, dt):
    """
    Symplectic Störmer-Verlet (leapfrog) evolution of q_tt = -M q where M = T^{1/2} V T^{1/2}
    for an FFT-initialized positive-frequency right-moving Gaussian wave packet at (x_launch, b).
    Returns both momentum deflection angle atan2(<P_y>, <P_x>) and trajectory tangent angle.
    """
    Tinv, V, X, Y = build_2d_TV(N, N_fn, Om_fn, m0, a=a)
    sqT = np.sqrt(1.0 / Tinv)
    sqT_mat = sp.diags(sqT, format='csc')
    M = (sqT_mat @ V @ sqT_mat).tocsr()
    k1 = 2.0 * np.pi * np.fft.fftfreq(N, d=a)
    KX, KY = np.meshgrid(k1, k1, indexing='ij')
    N0 = float(N_fn(x_launch, b))
    O0 = float(Om_fn(x_launch, b))
    om_k = N0 * np.sqrt((4.0 * np.sin(0.5 * KX * a) ** 2 + 4.0 * np.sin(0.5 * KY * a) ** 2) / (a * a * O0 * O0) + m0 * m0)
    psi = np.exp(-0.5 * (((X - x_launch) ** 2 + (Y - b) ** 2) / (sigma * sigma))) * np.exp(1j * k0 * X)
    q = np.real(psi).ravel()
    p = np.real(np.fft.ifft2(-1j * om_k * np.fft.fft2(psi))).ravel()
    def energy(qv, pv):
        return 0.5 * (float(np.dot(pv, pv)) + float(np.dot(qv, M @ qv)))
    E0 = energy(q, p)
    n_steps = int(round(T_end / dt))
    dt = T_end / n_steps
    acc = -(M @ q)
    def measure(qv, pv):
        e_tot = 0.5 * (pv * pv) + 0.5 * (qv * (M @ qv))
        e_pos = np.maximum(e_tot, 0.0)
        Et = float(np.sum(e_pos))
        xm = float(np.sum(X.ravel() * e_pos) / Et)
        ym = float(np.sum(Y.ravel() * e_pos) / Et)
        phi2d = (sqT * qv).reshape(N, N)
        pi2d = (pv / sqT).reshape(N, N)
        dpx = np.zeros_like(phi2d); dpy = np.zeros_like(phi2d)
        dpx[1:-1, :] = (phi2d[2:, :] - phi2d[:-2, :]) / (2.0 * a)
        dpy[:, 1:-1] = (phi2d[:, 2:] - phi2d[:, :-2]) / (2.0 * a)
        Px = -float(np.sum(pi2d * dpx))
        Py = -float(np.sum(pi2d * dpy))
        return xm, ym, Px, Py
    _, _, Px0, Py0 = measure(q, p)
    traj = []
    for s in range(1, n_steps + 1):
        p += 0.5 * dt * acc
        q += dt * p
        acc = -(M @ q)
        p += 0.5 * dt * acc
        if s % max(1, n_steps // 20) == 0:
            xm, ym, _, _ = measure(q, p)
            traj.append((s * dt, xm, ym))
    Ef = energy(q, p)
    xf, yf, Px_f, Py_f = measure(q, p)
    th_init = float(np.arctan2(Py0, Px0))
    th_final = float(np.arctan2(Py_f, Px_f))
    # Trajectory tangent angle over final 10% of evolution
    th_traj = float(np.arctan2(traj[-1][2] - traj[-3][2], traj[-1][1] - traj[-3][1]))
    return {
        "dtheta_rad": float(th_final - th_init), "dtheta_traj_rad": th_traj,
        "th_init": th_init, "th_final": th_final,
        "x_end": xf, "y_end": yf,
        "rel_energy_drift": float(abs(Ef - E0) / E0),
        "x_launch": float(x_launch), "b": float(b),
        "traj_sample": traj,
    }


def geodesic_2d_ode(N_fn, gradN_fn, Om_fn, gradOm_fn, m0, k0, x0, y0, T_end):
    """Exact continuum Hamilton/geodesic ODE for H = N(r) sqrt(Om(r)^{-2} (px^2+py^2) + m0^2)."""
    def rhs(t, s):
        x, y, px, py = s
        Nv = N_fn(x, y); dNx, dNy = gradN_fn(x, y)
        Ov = Om_fn(x, y); dOx, dOy = gradOm_fn(x, y)
        p2 = px * px + py * py
        R = np.sqrt(p2 / (Ov * Ov) + m0 * m0)
        dxdt = Nv * px / (Ov * Ov * R)
        dydt = Nv * py / (Ov * Ov * R)
        dpxdt = -dNx * R + Nv * p2 * dOx / (Ov ** 3 * R)
        dpydt = -dNy * R + Nv * p2 * dOy / (Ov ** 3 * R)
        return [dxdt, dydt, dpxdt, dpydt]
    sol = solve_ivp(rhs, (0.0, T_end), [x0, y0, k0, 0.0], rtol=1e-11, atol=1e-13)
    pxf, pyf = sol.y[2, -1], sol.y[3, -1]
    return float(np.arctan2(pyf, pxf)), float(sol.y[0, -1]), float(sol.y[1, -1])


def geodesic_2d_lattice_ode(N_fn, gradN_fn, Om_fn, gradOm_fn, m0, k0, a, x0, y0, T_end):
    """Lattice-dispersion ray ODE for H = N(r) sqrt(Om(r)^{-2} (4 sin^2(px a/2)+4 sin^2(py a/2))/a^2 + m0^2)."""
    def rhs(t, s):
        x, y, px, py = s
        Nv = N_fn(x, y); dNx, dNy = gradN_fn(x, y)
        Ov = Om_fn(x, y); dOx, dOy = gradOm_fn(x, y)
        k2 = (4.0 * np.sin(0.5 * px * a) ** 2 + 4.0 * np.sin(0.5 * py * a) ** 2) / (a * a)
        R = np.sqrt(k2 / (Ov * Ov) + m0 * m0)
        dxdt = Nv * np.sin(px * a) / (a * Ov * Ov * R)
        dydt = Nv * np.sin(py * a) / (a * Ov * Ov * R)
        dpxdt = -dNx * R + Nv * k2 * dOx / (Ov ** 3 * R)
        dpydt = -dNy * R + Nv * k2 * dOy / (Ov ** 3 * R)
        return [dxdt, dydt, dpxdt, dpydt]
    sol = solve_ivp(rhs, (0.0, T_end), [x0, y0, k0, 0.0], rtol=1e-11, atol=1e-13)
    return float(np.arctan2(sol.y[3, -1], sol.y[2, -1]))


def exp3_2d_scalar():
    print("Running Experiment 3 (2+1D massive scalar: lapse-only, positive control, isotropic Schwarzschild)...")
    res = {"unit_test_vs_eigh": {}, "metric_reconstruction": {}, "lensing": {}}

    # Unit test: sparse green_col_2d vs dense eigh on N=13 inhomogeneous 2D grid
    Nt = 13
    mt = 0.5
    N_ut = lambda x, y: 1.0 - 0.35 * np.exp(-(x * x + y * y) / 10.0)
    O_ut = lambda x, y: 1.0 + 0.30 * np.exp(-((x - 1.0) ** 2 + y * y) / 12.0)
    Tinv, V, _, _ = build_2d_TV(Nt, N_ut, O_ut, mt)
    src = (Nt // 2) * Nt + (Nt // 2)
    gp_sp, gq_sp = green_col_2d(Tinv, V, src, mt, n_omega=24)
    sqT = np.sqrt(1.0 / Tinv)
    Vd = V.toarray()
    M = (sqT[:, None] * Vd) * sqT[None, :]
    ev, ec = np.linalg.eigh(M)
    Gp_d = 0.5 * (sqT[:, None] * ((ec / np.sqrt(ev)) @ ec.T)) * sqT[None, :]
    Gq_d = 0.5 * ((1.0 / sqT)[:, None] * ((ec * np.sqrt(ev)) @ ec.T)) * (1.0 / sqT)[None, :]
    res["unit_test_vs_eigh"] = {
        "N": Nt,
        "max_abs_err_Gphi": float(np.max(np.abs(gp_sp - Gp_d[:, src]))),
        "max_abs_err_Gpi": float(np.max(np.abs(gq_sp - Gq_d[:, src]))),
    }
    print(f"  Unit test vs dense eigh (N={Nt}): err_Gphi={res['unit_test_vs_eigh']['max_abs_err_Gphi']:.2e}, err_Gpi={res['unit_test_vs_eigh']['max_abs_err_Gpi']:.2e}")

    # Physical geometries (dimensionless coordinates with Lc = 1.0 for Gaussians, rs=0.16 for Schw)
    alpha = 0.25
    rs = 0.16
    eps_s = 0.16  # smooth core well inside impact parameter b = 1.2 (ratio eps_s/b = 0.13)

    def make_geom(name):
        if name == "lapse_only":
            Nf = lambda x, y: 1.0 - alpha * np.exp(-0.5 * (x * x + y * y))
            gNf = lambda x, y: (alpha * x * np.exp(-0.5 * (x * x + y * y)), alpha * y * np.exp(-0.5 * (x * x + y * y)))
            Of = lambda x, y: np.ones_like(x) if isinstance(x, np.ndarray) else 1.0
            gOf = lambda x, y: (0.0, 0.0)
        elif name == "spatial_only":
            Nf = lambda x, y: np.ones_like(x) if isinstance(x, np.ndarray) else 1.0
            gNf = lambda x, y: (0.0, 0.0)
            Of = lambda x, y: 1.0 / (1.0 - alpha * np.exp(-0.5 * (x * x + y * y)))
            def gOf(x, y):
                f = 1.0 - alpha * np.exp(-0.5 * (x * x + y * y))
                df = alpha * np.exp(-0.5 * (x * x + y * y))
                return (-df * x / (f * f), -df * y / (f * f))
        elif name == "schwarzschild_iso":
            def r_eff(x, y): return np.sqrt(x * x + y * y + eps_s * eps_s)
            def Nf(x, y):
                r = r_eff(x, y); u = rs / (4.0 * r)
                return (1.0 - u) / (1.0 + u)
            def gNf(x, y):
                r = r_eff(x, y); u = rs / (4.0 * r)
                dNdu = -2.0 / ((1.0 + u) ** 2)
                dudr = -rs / (4.0 * r * r)
                c = dNdu * dudr / r
                return (c * x, c * y)
            def Of(x, y):
                r = r_eff(x, y); u = rs / (4.0 * r)
                return (1.0 + u) ** 2
            def gOf(x, y):
                r = r_eff(x, y); u = rs / (4.0 * r)
                dOdu = 2.0 * (1.0 + u)
                dudr = -rs / (4.0 * r * r)
                c = dOdu * dudr / r
                return (c * x, c * y)
        return Nf, gNf, Of, gOf

    # 3.1 Metric reconstruction convergence in m0 * Lc (fixed m0*a = 0.4, measuring r1=0.5..r2=1.0)
    for gname in ["lapse_only", "spatial_only", "schwarzschild_iso"]:
        Nf, gNf, Of, gOf = make_geom(gname)
        rows = []
        probe_x = 0.0 if gname != "schwarzschild_iso" else 1.0
        for N in [61, 81, 101, 121]:
            Lc_lat = (N - 1) / 10.0  # physical box is [-5, 5]^2 in units of Lc=1
            a = 1.0 / Lc_lat
            m0_lat = 0.4
            m0_phys = m0_lat / a  # 2.4, 3.2, 4.0, 4.8
            Tinv0, V0, X, Y = build_2d_TV(N, lambda x, y: np.ones_like(x), lambda x, y: np.ones_like(x), m0_phys, a=a)
            TinvG, VG, _, _ = build_2d_TV(N, Nf, Of, m0_phys, a=a)
            c = N // 2
            ic = c + int(round(probe_x / a))
            r1_lat = int(round(0.4 / a))
            r2_lat = int(round(0.8 / a))
            src = c * N + ic
            j1 = c * N + (ic + r1_lat)
            j2 = c * N + (ic + r2_lat)
            gp0, gq0 = green_col_2d(Tinv0, V0, src, m0_phys, n_omega=24)
            gpG, gqG = green_col_2d(TinvG, VG, src, m0_phys, n_omega=24)
            gp0_1, gq0_1 = green_col_2d(Tinv0, V0, j1, m0_phys, n_omega=24)
            gp0_2, gq0_2 = green_col_2d(Tinv0, V0, j2, m0_phys, n_omega=24)
            gpG_1, gqG_1 = green_col_2d(TinvG, VG, j1, m0_phys, n_omega=24)
            gpG_2, gqG_2 = green_col_2d(TinvG, VG, j2, m0_phys, n_omega=24)
            I0_1 = bose_mi_2mode(gp0[src], gq0[src], gp0_1[j1], gq0_1[j1], gp0[j1], gq0[j1])
            I0_2 = bose_mi_2mode(gp0[src], gq0[src], gp0_2[j2], gq0_2[j2], gp0[j2], gq0[j2])
            IG_1 = bose_mi_2mode(gpG[src], gqG[src], gpG_1[j1], gqG_1[j1], gpG[j1], gqG[j1])
            IG_2 = bose_mi_2mode(gpG[src], gqG[src], gpG_2[j2], gqG_2[j2], gpG[j2], gqG[j2])
            Om_MI_ratio = float(np.log(IG_2 / IG_1) / np.log(I0_2 / I0_1))
            phi_ratio = float(np.log(gpG[j2] / gpG[j1]) / np.log(gp0[j2] / gp0[j1]))
            x1 = (ic - c + r1_lat) * a
            x2 = (ic - c + r2_lat) * a
            xs_seg = np.linspace(x1, x2, 200)
            Om_true = float(np.mean(Of(xs_seg, np.zeros_like(xs_seg))))
            Ninv_true = float(np.mean(1.0 / Nf(xs_seg, np.zeros_like(xs_seg))))
            quad_err = None
            if N == 61:
                gpG_36, gqG_36 = green_col_2d(TinvG, VG, src, m0_phys, n_omega=36)
                quad_err = float(max(np.max(np.abs(gpG_36 - gpG)) / np.max(np.abs(gpG)),
                                     np.max(np.abs(gqG_36 - gqG)) / np.max(np.abs(gqG))))
            row = {
                "N": N, "a": a, "m0_Lc": m0_phys, "m0_a": m0_lat,
                "probe_x": probe_x, "x1": x1, "x2": x2,
                "Om_MI_ratio": Om_MI_ratio, "phi_decay_ratio": phi_ratio,
                "Om_true_avg": Om_true, "Ninv_true_avg": Ninv_true,
                "optical_Om_over_N_avg": float(np.mean(Of(xs_seg, np.zeros_like(xs_seg)) / Nf(xs_seg, np.zeros_like(xs_seg)))),
                "quad_err_24_vs_36": quad_err,
            }
            rows.append(row)
            print(f"  2D MI {gname:17s} N={N:3d} m0*Lc={m0_phys:.1f}: Om_MI={Om_MI_ratio:.5f} (phi={phi_ratio:.5f}) | Om_true={Om_true:.5f} | Om/N={row['optical_Om_over_N_avg']:.5f}")
        res["metric_reconstruction"][gname] = rows

    # 3.2 Wave-packet lensing in 2+1D (dimensionless Lc=1 coords, geometric optics k0*Lc = 15..30!)
    lensing_specs = [
        ("lapse_only", 6.4, -2.0, 1.0, 1.25, 15.0, 0.26, 4.2, [161, 201, 241]),
        ("spatial_only", 6.4, -2.0, 1.0, 1.25, 15.0, 0.26, 4.2, [161, 201, 241]),
        ("schwarzschild_iso", 8.0, -2.4, 1.2, 1.25, 15.0, 0.30, 5.2, [161, 201, 241]),
    ]
    for gname, box, x_launch, b_imp, m0_wp, k0_wp, sig_wp, T_end, N_list in lensing_specs:
        Nf, gNf, Of, gOf = make_geom(gname)
        dth_cont, _, _ = geodesic_2d_ode(Nf, gNf, Of, gOf, m0_wp, k0_wp, x_launch, b_imp, T_end)
        one = lambda x, y: 1.0
        zero2 = lambda x, y: (0.0, 0.0)
        dth_ent_lim, _, _ = geodesic_2d_ode(one, zero2, Of, gOf, m0_wp, k0_wp, x_launch, b_imp, T_end)
        dth_null, _, _ = geodesic_2d_ode(Nf, gNf, Of, gOf, 0.0, 1.0, x_launch, b_imp, T_end)
        dth_ent_null, _, _ = geodesic_2d_ode(one, zero2, Of, gOf, 0.0, 1.0, x_launch, b_imp, T_end)
        rows = []
        for N in N_list:
            a = box / (N - 1)
            dt = 0.22 * a
            wp = evolve_2d_scalar_lensing(N, a, Nf, Of, m0_wp, k0_wp, x_launch, b_imp, sig_wp, T_end, dt)
            dth_lat = geodesic_2d_lattice_ode(Nf, gNf, Of, gOf, m0_wp, k0_wp, a, x_launch, b_imp, T_end)
            row = {
                "N": N, "a": a, "dt": dt, "k0_a": k0_wp * a, "b": b_imp, "m0": m0_wp, "k0": k0_wp,
                "dtheta_wp": wp["dtheta_rad"], "dtheta_wp_traj": wp["dtheta_traj_rad"],
                "dtheta_lat_ray": dth_lat,
                "dtheta_cont_geo": dth_cont,
                "dtheta_ent_lim": dth_ent_lim,
                "dtheta_null_cont": dth_null,
                "dtheta_ent_null": dth_ent_null,
                "rel_energy_drift": wp["rel_energy_drift"],
                "x_end": wp["x_end"], "y_end": wp["y_end"],
                "traj_sample": wp["traj_sample"],
            }
            if gname == "schwarzschild_iso":
                row["analytic_2rs_over_b"] = float(-2.0 * rs / b_imp)
                row["analytic_rs_over_b"] = float(-rs / b_imp)
            rows.append(row)
            print(f"  2D LENS {gname:17s} N={N:3d} k0a={k0_wp*a:.2f}: wp={wp['dtheta_rad']:.5f} traj={wp['dtheta_traj_rad']:.5f} lat={dth_lat:.5f} cont={dth_cont:.5f} | ent_lim={dth_ent_lim:.5f} | dE/E={wp['rel_energy_drift']:.2e}")
        N0 = N_list[0]; a0 = box / (N0 - 1)
        wp_fine = evolve_2d_scalar_lensing(N0, a0, Nf, Of, m0_wp, k0_wp, x_launch, b_imp, sig_wp, T_end, 0.11 * a0)
        rows[0]["dtheta_wp_half_dt"] = wp_fine["dtheta_rad"]
        res["lensing"][gname] = rows
    return res


# ---------------------------------------------------------------------------
# Experiment 4: 2602.15524 Rindler XX chain, smooth bump XX chain, and mass barrier
# ---------------------------------------------------------------------------

def exp4_2602_and_mass():
    print("Running Experiment 4 (2602.15524 Rindler/bump XX chain & 1D mass barrier)...")
    res = {"xx_bump": [], "xx_rindler_2602": [], "xx_rindler_wp": {}, "mass_barrier": {}}

    # 4A-1: Smooth bump massless XX chain
    for L in [100, 200, 400]:
        x = np.arange(L, dtype=float)
        v = 1.0 + 1.5 * np.exp(-((x - L / 2.0) / (L / 8.0)) ** 2)
        H = np.zeros((L, L))
        for j in range(L - 1):
            H[j, j + 1] = H[j + 1, j] = -0.5 * v[j]
        ev, ec = np.linalg.eigh(H)
        C = ec[:, :L // 2] @ ec[:, :L // 2].T
        xt = np.zeros(L)
        for j in range(L - 1):
            xt[j + 1] = xt[j] + 1.0 / v[j]
        vi = 0.5 * (np.r_[v[0], v[:-1]] + np.r_[v[:-1], v[-1]])
        Lt = xt[-1]
        # Check |C_{ij}| vs curved CFT OBC formula and flat OBC formula
        i1, j1 = L // 5, 4 * L // 5 - 1
        if (j1 - i1) % 2 == 0: j1 += 1
        c_num = abs(C[i1, j1])
        c_flat = (1.0 / (2.0 * (L + 1))) * abs(1.0 / np.sin(np.pi * (j1 - i1) / (2.0 * (L + 1))) + 1.0 / np.sin(np.pi * (i1 + j1 + 2) / (2.0 * (L + 1))))
        c_cft = (1.0 / (2.0 * Lt * np.sqrt(vi[i1] * vi[j1]))) * abs(1.0 / np.sin(np.pi * (xt[j1] - xt[i1]) / (2.0 * Lt)) + 1.0 / np.sin(np.pi * (xt[i1] + xt[j1]) / (2.0 * Lt)))
        # Local CCM MI metric (Phi(u) = u^{-1/2}): w(j, j+1) = 1/sqrt(I(j:j+1))
        I_mid = fermi_mi_pair(C, L // 2, L // 2 + 1)
        I_edge = fermi_mi_pair(C, L // 6, L // 6 + 1)
        local_ccm_ratio = float(np.sqrt(I_edge / I_mid))
        # Macroscopic MI distance non-additivity: I(i1, j1)^{-1/2} vs sum of local steps
        I_long = fermi_mi_pair(C, i1, j1)
        d_macro = float(1.0 / np.sqrt(I_long))
        d_path = float(sum(1.0 / np.sqrt(fermi_mi_pair(C, k, k + 1)) for k in range(i1, j1)))
        # Modular Hamiltonian K_A of left half: hopping ratio at j = L/2 - 2
        idxL = np.arange(L // 2)
        K, _ = fermi_mod_ham(C, idxL)
        K_nn = abs(K[L // 2 - 2, L // 2 - 1])
        h_cft_cut = np.pi * (xt[L // 2 - 1] + 0.5 / vi[L // 2 - 1] - 0.5 * (xt[L // 2 - 2] + xt[L // 2 - 1])) * v[L // 2 - 2]
        # Note finite-L OBC sine factor: (2 Lt / pi) sin(pi x~ / Lt) -> near x~ = Lt/2, matches pi*(x~_cut - x~)
        h_cft_full = (2.0 * Lt) * (np.sin(np.pi * (xt[L // 2 - 1] + 0.5 / vi[L // 2 - 1]) / Lt) - np.sin(np.pi * 0.5 * (xt[L // 2 - 2] + xt[L // 2 - 1]) / Lt)) / (2.0 * np.cos(np.pi * 0.5 * (xt[L // 2 - 2] + xt[L // 2 - 1]) / Lt) + 1e-30)
        # Simpler exact CFT formula for interval [0, x0] inside [0, Lt] (Cardy-Tonni 2016):
        # beta(x~) = (2 Lt / pi) * (cos(pi x~ / Lt) - cos(pi x0~ / Lt)) / sin(pi x0~ / Lt)
        x0t = xt[L // 2 - 1] + 0.5 / vi[L // 2 - 1]
        xmt = 0.5 * (xt[L // 2 - 2] + xt[L // 2 - 1])
        h_cft_exact = 2.0 * Lt * (np.cos(np.pi * xmt / Lt) - np.cos(np.pi * x0t / Lt)) / np.sin(np.pi * x0t / Lt) * (0.5 * v[L // 2 - 2])
        # Check K[j, j+1] / v[j] slope near cut: at L/2-2, beta ~ pi*(1.5), K_nn ~ pi*1.5*v_j? Wait, H has -0.5, so K_nn = beta(x) * (0.5 * v_j) * 2pi -> pi * d_xtilde * v_j = 3.14 for 1 step!
        res["xx_bump"].append({
            "L": L, "v_mid": float(v[L // 2]), "v_edge": float(v[L // 6]),
            "C_long_num": float(c_num), "C_long_flat": float(c_flat), "C_long_cft": float(c_cft),
            "C_ratio_cft": float(c_num / c_cft), "C_ratio_flat": float(c_num / c_flat),
            "local_ccm_mid_over_edge": local_ccm_ratio,
            "macro_d_MI_over_path": float(d_macro / d_path),
            "K_cut_nn": float(K_nn), "K_cut_nn_over_v": float(K_nn / v[L // 2 - 2]),
            "K_cut_cft_pred": float(h_cft_cut),
        })
        print(f"  XX bump L={L:3d}: C/cft={c_num/c_cft:.5f} C/flat={c_num/c_flat:.4f} local_CCM={local_ccm_ratio:.5f} d_macro/d_path={d_macro/d_path:.4f} K_cut/v={K_nn/v[L//2-2]:.4f} (v_mid={v[L//2]:.2f})")

    # 4A-2: Exact 2602.15524 Eq. (4) Rindler profile (Delta=0)
    for N in [80, 160, 320]:
        jstar = N / 7.0
        j = np.arange(1, N, dtype=float)
        v = np.sin(np.pi / N * (j - 1.0 - jstar)) * np.sin(np.pi / N * (j - 1.0 + jstar)) / np.sin(2.0 * np.pi / N * jstar)
        # Restrict to bulk region between the two horizons where v > 0 (or gauge away sign flips: gauge c_k -> -c_k removes minus signs on open chain)
        va = np.abs(v)
        # Inside horizon bounds
        idx_in = np.where(j > jstar + 1.5)[0]
        i_left = int(idx_in[0]); i_right = int(np.where(j < N - jstar - 1.5)[0][-1])
        H = np.zeros((N, N))
        for k in range(N - 1):
            H[k, k + 1] = H[k + 1, k] = -0.5 * v[k]
        ev, ec = np.linalg.eigh(H)
        C = ec[:, :N // 2] @ ec[:, :N // 2].T
        # Local CCM nearest-neighbor weight w(j,j+1) = I(j:j+1)^{-1/2} at center vs near horizon
        j_mid = N // 2
        j_hrz = i_left + 3
        I_mid = fermi_mi_pair(C, j_mid, j_mid + 1)
        I_hrz = fermi_mi_pair(C, j_hrz, j_hrz + 1)
        ccm_ratio = float(np.sqrt(I_mid / I_hrz)) # w_hrz / w_mid
        v_ratio = float(va[j_mid] / va[j_hrz]) # true optical metric ratio (1/v_hrz) / (1/v_mid)
        res["xx_rindler_2602"].append({
            "N": N, "jstar": jstar, "i_left_horizon": int(round(jstar + 1)), "i_right_horizon": int(round(N - jstar + 1)),
            "v_mid": float(va[j_mid]), "v_near_hrz": float(va[j_hrz]),
            "true_optical_ratio_hrz_over_mid": v_ratio,
            "local_CCM_ratio_hrz_over_mid": ccm_ratio,
        })
        print(f"  2602.15524 Rindler N={N:3d}: v_mid/v_hrz={v_ratio:.3f} vs local_CCM w_hrz/w_mid={ccm_ratio:.4f}")
        if N in (160, 320):
            # Evolve localized wave packet from center toward right horizon
            x = np.arange(N, dtype=float)
            x0 = 0.5 * N
            sig = N / 24.0
            psi0 = np.exp(-0.5 * ((x - x0) / sig) ** 2) * np.exp(1j * (np.pi / 2.0) * x)
            psi0 /= np.linalg.norm(psi0)
            c = ec.T @ psi0
            c[ev < 0] = 0.0
            c /= np.linalg.norm(c)
            # Note: horizon is at x_R = N - jstar; travel from N/2 toward x_R
            T_end = 0.35 * N
            ts = np.linspace(0.0, T_end, 65)
            xs_wp = np.zeros_like(ts)
            for ti, t in enumerate(ts):
                psi = ec @ (c * np.exp(-1j * ev * t))
                xs_wp[ti] = float(np.sum(x * np.abs(psi) ** 2))
            # Check direction sign
            sgn = 1.0 if xs_wp[1] >= xs_wp[0] else -1.0
            def v_cont(xv):
                jj = xv + 0.5  # bond midpoint index
                return abs(np.sin(np.pi / N * (jj - 1.0 - jstar)) * np.sin(np.pi / N * (jj - 1.0 + jstar)) / np.sin(2.0 * np.pi / N * jstar))
            sol = solve_ivp(lambda t, y: [sgn * v_cont(y[0])], (0.0, T_end), [xs_wp[0]], t_eval=ts, rtol=1e-10, atol=1e-12)
            # Local CCM flat prediction: constant speed v_ent = 1 (or normalized to v_mid!)
            v_mid_val = v_cont(xs_wp[0])
            xs_ent_norm = xs_wp[0] + sgn * v_mid_val * ts
            res["xx_rindler_wp"][f"N{N}"] = {
                "N": N, "T_end": T_end,
                "max_err_vs_null_geo_over_N": float(np.max(np.abs(xs_wp - sol.y[0])) / N),
                "max_err_vs_local_ccm_norm_over_N": float(np.max(np.abs(xs_wp - xs_ent_norm)) / N),
                "final_x_wp_over_N": float(xs_wp[-1] / N),
                "final_x_geo_over_N": float(sol.y[0, -1] / N),
                "final_x_ccm_over_N": float(xs_ent_norm[-1] / N),
            }
            print(f"    Rindler WP N={N}: x_fin/N={xs_wp[-1]/N:.4f} (geo={sol.y[0,-1]/N:.4f}, ccm_flat={xs_ent_norm[-1]/N:.4f}) | err_geo/N={res['xx_rindler_wp'][f'N{N}']['max_err_vs_null_geo_over_N']:.4f} err_ccm/N={res['xx_rindler_wp'][f'N{N}']['max_err_vs_local_ccm_norm_over_N']:.4f}")

    # 4B: 1+1D single-species mass barrier (N=1, h_xx=1, varying m(x))
    for L in [240, 480]:
        x = np.arange(L, dtype=float)
        xc = 0.5 * L
        Lc = L / 12.0
        m0 = 0.25
        gamma = 1.2  # m_max = 0.55
        ms = m0 * (1.0 + gamma * np.exp(-0.5 * ((x - xc) / Lc) ** 2))
        Hm = build_1d_dirac_H(L, np.ones(L), ms)
        ev, ec = np.linalg.eigh(Hm)
        C = ec[:, :L // 2] @ ec[:, :L // 2].T
        # CCM MI metric ratio: at center (m=0.55) vs far (m=0.25) -> should approach m_max / m0 = 2.20!
        ic_in = L // 2 - 2
        ic_out = L // 6
        r1, r2 = 4, 6
        mi_in = -0.5 * np.log(fermi_mi_pair(C, ic_in, ic_in + r2) / fermi_mi_pair(C, ic_in, ic_in + r1))
        mi_out = -0.5 * np.log(fermi_mi_pair(C, ic_out, ic_out + r2) / fermi_mi_pair(C, ic_out, ic_out + r1))
        # Also test mass-barrier bounce! Launch at x0 = 0.25 L with q0 = 0.35 -> E = sqrt(sin^2(0.35) + 0.25^2) = 0.421 < m_max = 0.55!
        q0 = 0.35
        k_cell = np.pi / 2.0 + q0
        h2m = np.array([[m0, -np.cos(k_cell)], [-np.cos(k_cell), -m0]])
        _, ec2 = np.linalg.eigh(h2m)
        up = ec2[:, 1]
        x0 = 0.25 * L
        sig = L / 32.0
        psi0 = np.zeros(L, dtype=complex)
        env = np.exp(-0.5 * ((x - x0) / sig) ** 2)
        ph = np.exp(1j * k_cell * x)
        psi0[0::2] = env[0::2] * ph[0::2] * up[0]
        psi0[1::2] = env[1::2] * ph[1::2] * up[1]
        c = ec.T @ psi0
        c[ev < 0] = 0.0
        c /= np.linalg.norm(c)
        E_wp = float(np.sum(ev * np.abs(c) ** 2))
        T_end = 7.0 * Lc
        ts = np.linspace(0.0, T_end, 85)
        xs_wp = np.zeros_like(ts)
        for ti, t in enumerate(ts):
            psi = ec @ (c * np.exp(-1j * ev * t))
            xs_wp[ti] = float(np.sum(x * np.abs(psi) ** 2))
        sgn = 1.0 if xs_wp[1] >= xs_wp[0] else -1.0
        p0_eff = sgn * q0
        m_fn = lambda xv: m0 * (1.0 + gamma * np.exp(-0.5 * ((xv - xc) / Lc) ** 2))
        dm_fn = lambda xv: -m0 * gamma * ((xv - xc) / (Lc * Lc)) * np.exp(-0.5 * ((xv - xc) / Lc) ** 2)
        # Dynamical geodesic: H = sqrt(sin^2(p) + m(x)^2)
        sol_dyn = solve_ivp(lambda t, y: [np.sin(y[1]) * np.cos(y[1]) / np.sqrt(np.sin(y[1]) ** 2 + m_fn(y[0]) ** 2),
                                          -m_fn(y[0]) * dm_fn(y[0]) / np.sqrt(np.sin(y[1]) ** 2 + m_fn(y[0]) ** 2)],
                            (0.0, T_end), [xs_wp[0], p0_eff], t_eval=ts, rtol=1e-10, atol=1e-12)
        # Unit-lapse entanglement metric ds^2 = -dt^2 + (m(x)/m0)^2 dx^2: H = sqrt((m0/m(x))^2 p^2 + M^2)
        # -> constant proper speed ds/dt = p_s / E! NO turning point!
        # Compute exact proper coordinate s(x) = int_0^x (m(x')/m0) dx'
        xs_grid = np.linspace(0.0, L - 1, 4000)
        ss_grid = np.cumsum(np.r_[0.0, 0.5 * (m_fn(xs_grid[:-1]) + m_fn(xs_grid[1:])) * (xs_grid[1] - xs_grid[0])]) / m0
        s0 = float(np.interp(xs_wp[0], xs_grid, ss_grid))
        v_ent = sgn * q0 / np.sqrt(q0 * q0 + m0 * m0)
        xs_ent_unit_lapse = np.interp(s0 + v_ent * ts, ss_grid, xs_grid)
        res["mass_barrier"][f"L{L}"] = {
            "L": L, "Lc": Lc, "m0": m0, "m_max": float(np.max(ms)), "E_wp": E_wp,
            "ccm_ratio_in_over_out": float(mi_in / mi_out),
            "true_m_max_over_m0": float(1.0 + gamma),
            "x_max_wp_over_Lc": float((np.max(xs_wp) - xc) / Lc),
            "x_max_dyn_over_Lc": float((np.max(sol_dyn.y[0]) - xc) / Lc),
            "x_fin_wp_over_Lc": float((xs_wp[-1] - xc) / Lc),
            "x_fin_dyn_over_Lc": float((sol_dyn.y[0, -1] - xc) / Lc),
            "x_fin_unit_lapse_ent_over_Lc": float((xs_ent_unit_lapse[-1] - xc) / Lc),
            "bounced_wp": bool(xs_wp[-1] < np.max(xs_wp) - 0.5 * Lc),
            "bounced_unit_lapse_ent": bool(xs_ent_unit_lapse[-1] < np.max(xs_ent_unit_lapse) - 0.1 * Lc),
        }
        rb = res["mass_barrier"][f"L{L}"]
        print(f"  Mass barrier L={L}: CCM_in/out={rb['ccm_ratio_in_over_out']:.4f} (true m/m0={1+gamma:.2f}) | xmax/Lc={rb['x_max_wp_over_Lc']:.3f} (dyn={rb['x_max_dyn_over_Lc']:.3f}) | xfin/Lc={rb['x_fin_wp_over_Lc']:.3f} (dyn={rb['x_fin_dyn_over_Lc']:.3f}, unit_lapse_ent={rb['x_fin_unit_lapse_ent_over_Lc']:.3f})")
    return res


def main():
    t_start = time.time()
    out = {
        "meta": {"threads": 1, "date": time.strftime("%Y-%m-%d %H:%M:%S")},
        "exp1_1d_lapse": exp1_1d_lapse(),
        "exp2_mobius_1d": exp2_mobius_1d(),
        "exp3_2d_scalar": exp3_2d_scalar(),
        "exp4_2602_and_mass": exp4_2602_and_mass(),
    }
    out["meta"]["runtime_sec"] = round(time.time() - t_start, 2)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL DONE in {out['meta']['runtime_sec']:.2f}s -> {out_path}")


if __name__ == "__main__":
    main()
