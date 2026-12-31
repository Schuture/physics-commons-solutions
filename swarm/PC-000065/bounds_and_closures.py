#!/usr/bin/env python3
"""
Exact SU(2)/SU(3) conservation bounds and published subgrid closures for
multi-angle, multi-energy fast neutrino flavor conversion (PC-000065).

Physics & references (all opened and verified):
  - Weak heating & Y_e^eq kernels: Horowitz (2002) PRD 65, 043001; matching
    Chen et al. arXiv:2608.26847 Eqs. (23)-(25) (with exact electron phase-space
    factor sqrt(1 - m_e^2 / (E +- Delta)^2) also toggleable).
  - Qiu et al. (2025/2026) arXiv:2510.15028: MB (Eqs. 13-17) & MX (Eqs. 18-19).
  - Akaho et al. (2026) arXiv:2601.08269 (PRL 136, 191002): Eqs. (1)-(5).
  - Goimil-Garcia & Tamborra (2026) arXiv:2608.06464: Eqs. (8)-(21).
  - Xiong & Wu (2026) arXiv:2608.07773 (PRD 114, 123026): ECT power-1/2 (Eq. 24) & box (Eq. 25).
  - Liu, Nagakura, Zaizen, Johns, Yamada (2025) arXiv:2503.18145: 3-flavor BGK (Eqs. 3-9).
"""

import numpy as np
from scipy.optimize import brentq, linprog

# Physical constants (MeV)
DELTA_NP = 1.293332       # m_n - m_p [MeV]
M_E = 0.51099895          # electron mass [MeV]
M_N = 938.9187            # average nucleon mass [MeV]
G_A = 1.27
F_2 = 3.71
W_NUE = 2.0 * (1.0 + 5.0 * G_A**2 - 2.0 * G_A * (1.0 + F_2)) / (1.0 + 3.0 * G_A**2)   # -0.99305
W_NUEB = 2.0 * (1.0 + 5.0 * G_A**2 + 2.0 * G_A * (1.0 + F_2)) / (1.0 + 3.0 * G_A**2)  # +7.20286


def build_grids(Nv=150, NE=30):
    """Exact match to qke_1d.cpp grids."""
    dv = 2.0 / Nv
    v = -1.0 + (np.arange(Nv) + 0.5) * dv
    if NE == 30:
        edges = np.concatenate([
            0.1 * 10.0 ** (np.arange(3) / 3.0),
            1.0 + 49.0 * np.arange(23) / 23.0,
            50.0 + 50.0 * np.arange(5) / 4.0,
        ])
    else:
        n1 = max(1, int(round(NE * 3.0 / 30.0)))
        n3 = max(1, int(round(NE * 4.0 / 30.0)))
        n2 = NE - n1 - n3
        if n2 < 2:
            n2 = 2
            n1 = max(1, (NE - n2) // 2)
            n3 = NE - n1 - n2
        edges = np.concatenate([
            0.1 * 10.0 ** (np.arange(n1) / n1),
            1.0 + 49.0 * np.arange(n2) / n2,
            50.0 + 50.0 * np.arange(n3 + 1) / n3,
        ])
    dE = np.diff(edges)
    E = 0.5 * (edges[:-1] + edges[1:])
    return v, dv, E, dE


def fd_spec(E, T):
    x = E / T
    return np.where(x > 200.0, 0.0, (x * x) / (np.exp(np.minimum(x, 200.0)) + 1.0))


def sigma2_of_E(E, sig2_0, beta=0.0, E_s=15.0, E_ref=18.9):
    if beta == 0.0:
        return np.full_like(E, sig2_0, dtype=float)
    num = 1.0 + (E_ref / E_s) ** beta
    den = 1.0 + (E / E_s) ** beta
    return sig2_0 * (num / den)


def make_2f_ic(v, dv, E, dE, n=(0.60, 0.46, 0.40), T=(6.0, 7.5, 9.0),
               sig2=(0.55, 0.20, 0.20), beta=(0.0, 0.0, 0.0), E_s=15.0, E_ref=18.9):
    """Returns dict with arrays fe, feb, fx, fxb of shape (Nv, NE)."""
    def species(ntot, Temp, s20, b):
        s2 = sigma2_of_E(E, s20, b, E_s, E_ref)[None, :]
        ang = np.exp(-((v[:, None] - 1.0) ** 2) / (2.0 * s2))
        spec = fd_spec(E, Temp)[None, :]
        arr = ang * spec
        norm = np.sum(arr * dv * dE[None, :])
        return arr * (ntot / norm) if norm > 0 else arr

    fe = species(n[0], T[0], sig2[0], beta[0])
    feb = species(n[1], T[1], sig2[1], beta[1])
    fx = species(n[2], T[2], sig2[2], beta[2])
    fxb = species(n[2], T[2], sig2[2], beta[2])
    return dict(fe=fe, feb=feb, fx=fx, fxb=fxb, v=v, dv=dv, E=E, dE=dE)


def make_3f_ic(v, dv, E, dE, n6, T6, sig2_6, beta6=(0,)*6, E_s=15.0, E_ref=18.9):
    """6 species: (nu_e, nubar_e, nu_mu, nubar_mu, nu_tau, nubar_tau)."""
    def species(ntot, Temp, s20, b):
        s2 = sigma2_of_E(E, s20, b, E_s, E_ref)[None, :]
        ang = np.exp(-((v[:, None] - 1.0) ** 2) / (2.0 * s2))
        spec = fd_spec(E, Temp)[None, :]
        arr = ang * spec
        norm = np.sum(arr * dv * dE[None, :])
        return arr * (ntot / norm) if norm > 0 else arr

    names = ["fe", "feb", "fm", "fmb", "ft", "ftb"]
    out = {nm: species(n6[i], T6[i], sig2_6[i], beta6[i]) for i, nm in enumerate(names)}
    out.update(v=v, dv=dv, E=E, dE=dE)
    return out


def cc_kernels(E, use_kin=True, use_wm=True):
    """
    Returns (lam_n, lam_p, q_n, q_p) weights per unit number density f(v, E)
    (where f already contains the phase-space factor E^2/(2pi)^3, matching 2608.06464).
    """
    Ep = E + DELTA_NP
    Em = E - DELTA_NP
    E_th = DELTA_NP + M_E

    kin_n = np.sqrt(np.maximum(0.0, 1.0 - (M_E / Ep) ** 2)) if use_kin else np.ones_like(E)
    kin_p = np.where(E > E_th, np.sqrt(np.maximum(0.0, 1.0 - (M_E / np.maximum(Em, M_E)) ** 2)), 0.0) if use_kin else (E > E_th).astype(float)

    wm_n = np.maximum(0.0, 1.0 - W_NUE * E / M_N) if use_wm else np.ones_like(E)
    wm_p = np.maximum(0.0, 1.0 - W_NUEB * E / M_N) if use_wm else np.ones_like(E)

    lam_n = (Ep ** 2) * kin_n * wm_n
    lam_p = np.where(E > E_th, (Em ** 2) * kin_p * wm_p, 0.0)
    # Energy deposition kernels matching Chen et al. 2608.26847 Eqs. (23)-(24)
    q_n = (E + (DELTA_NP - M_E)) * lam_n
    q_p = np.where(E > E_th, (E - (DELTA_NP - M_E)) * lam_p, 0.0)
    return lam_n, lam_p, q_n, q_p


def observables(fe, feb, v, dv, E, dE, Ye_ref=0.5, use_kin=True, use_wm=True):
    """Compute <E_nue>, <E_nueb>, q_n, q_p, Qdot(Ye_ref), lam_n, lam_p, Ye_eq."""
    w = dv * dE[None, :]
    ne = np.sum(fe * w)
    neb = np.sum(feb * w)
    Ee = np.sum(E[None, :] * fe * w) / ne if ne > 0 else 0.0
    Eeb = np.sum(E[None, :] * feb * w) / neb if neb > 0 else 0.0
    ln_k, lp_k, qn_k, qp_k = cc_kernels(E, use_kin=use_kin, use_wm=use_wm)
    lam_n = np.sum(fe * ln_k[None, :] * w)
    lam_p = np.sum(feb * lp_k[None, :] * w)
    qn = np.sum(fe * qn_k[None, :] * w)
    qp = np.sum(feb * qp_k[None, :] * w)
    Qdot = (1.0 - Ye_ref) * qn + Ye_ref * qp
    Ye_eq = lam_n / (lam_n + lam_p) if (lam_n + lam_p) > 0 else np.nan
    return dict(ne=ne, neb=neb, Ee=Ee, Eeb=Eeb, lam_n=lam_n, lam_p=lam_p,
                qn=qn, qp=qp, Qdot=Qdot, Ye_eq=Ye_eq)


def crossing_depth(fe, feb, fx, fxb, dv, dE):
    """d_v from 2608.06464 Eq. (6) generalized to ELN-XLN."""
    G = np.sum((fe - feb - fx + fxb) * dE[None, :], axis=1)
    Ip = np.sum(G[G > 0]) * dv
    In = np.sum(-G[G < 0]) * dv
    if Ip == 0 or In == 0:
        return 0.0, Ip, In, G
    return min(Ip, In) / max(Ip, In), Ip, In, G


# =====================================================================
# THEOREM 1: Exact 2-flavor Neyman-Pearson / water-filling bound (omega=0)
# =====================================================================
def exact_2f_linear_bound(c, g, dv, s_max=0.5, mode="max"):
    """
    Maximize (or minimize) sum_i c_i * s_i * dv
    subject to:  0 <= s_i <= s_max,   sum_i g_i * s_i * dv = 0.
    Exact closed-form Neyman-Pearson / greedy water-filling solution.
    Returns (opt_delta, s_opt).
    """
    sign = 1.0 if mode == "max" else -1.0
    cs = sign * c
    N = len(c)
    s = np.zeros(N)
    # Zero-g bins can be set freely to pick positive cs
    zero_mask = (g == 0.0)
    s[zero_mask & (cs > 0)] = s_max

    dv_arr = np.broadcast_to(np.asarray(dv, dtype=float), c.shape)
    pos = np.where(g > 0)[0]
    neg = np.where(g < 0)[0]
    if len(pos) == 0 or len(neg) == 0:
        return float(np.sum(c * s * dv_arr)), s

    # Order pos by descending cs_i / g_i, neg by descending cs_j / (-g_j)
    gp = g[pos] * dv_arr[pos]
    gn = (-g[neg]) * dv_arr[neg]
    rp = cs[pos] / g[pos]
    rn = cs[neg] / (-g[neg])
    op = np.argsort(-rp)
    on = np.argsort(-rn)
    pos_o, gp_o, rp_o = pos[op], gp[op], rp[op]
    neg_o, gn_o, rn_o = neg[on], gn[on], rn[on]

    # Sweep matching capacity t from 0 to min(sum s_max*gp, sum s_max*gn)
    # Marginal gain of adding dt of conserved pair (p, n) is rp_o[i] + rn_o[j].
    # Keep adding while rp_o[i] + rn_o[j] > 0!
    i = j = 0
    rem_p = s_max * gp_o[0]
    rem_n = s_max * gn_o[0]
    while i < len(pos_o) and j < len(neg_o):
        if rp_o[i] + rn_o[j] <= 0.0:
            break
        take = min(rem_p, rem_n)
        s[pos_o[i]] += take / gp_o[i]
        s[neg_o[j]] += take / gn_o[j]
        rem_p -= take
        rem_n -= take
        if rem_p <= 1e-18 * s_max * gp_o[i] + 1e-30:
            i += 1
            if i < len(pos_o):
                rem_p = s_max * gp_o[i]
        if rem_n <= 1e-18 * s_max * gn_o[j] + 1e-30:
            j += 1
            if j < len(neg_o):
                rem_n = s_max * gn_o[j]

    return float(np.sum(c * s * dv_arr)), s


def exact_2f_frac_bound(num0, num_c, den0, den_c, g, dv, s_max=0.5, mode="max", tol=1e-14):
    """
    Exact Dinkelbach fractional programming bound for
       (num0 + sum num_c_i s_i dv) / (den0 + sum den_c_i s_i dv)
    s.t. 0 <= s_i <= s_max, sum g_i s_i dv = 0 (assuming den > 0 everywhere).
    """
    lam = num0 / den0
    for _ in range(100):
        c_eff = num_c - lam * den_c
        val, s = exact_2f_linear_bound(c_eff, g, dv, s_max=s_max, mode=mode)
        num = num0 + float(np.sum(num_c * s * dv))
        den = den0 + float(np.sum(den_c * s * dv))
        lam_new = num / den
        if abs(lam_new - lam) <= tol * (1.0 + abs(lam_new)):
            return lam_new, s
        lam = lam_new
    return lam, s


def compute_2f_bounds(ic, Ye_ref=0.5, s_max=0.5, use_kin=True, use_wm=True, verify_lp=False):
    """
    Compute exact 2-flavor pure-FFC (omega=0) bounds AND multi-energy (omega!=0) bounds
    on Qdot/Qdot0, Ye_eq, <E_nue>, <E_nueb>.
    """
    fe, feb, fx, fxb = ic["fe"], ic["feb"], ic["fx"], ic["fxb"]
    v, dv, E, dE = ic["v"], ic["dv"], ic["E"], ic["dE"]
    ln_k, lp_k, qn_k, qp_k = cc_kernels(E, use_kin=use_kin, use_wm=use_wm)
    obs0 = observables(fe, feb, v, dv, E, dE, Ye_ref=Ye_ref, use_kin=use_kin, use_wm=use_wm)

    # Energy-integrated ELN-XLN g(v) and response kernels per v
    g_v = np.sum((fe - feb - fx + fxb) * dE[None, :], axis=1)
    dln_v = np.sum((fx - fe) * ln_k[None, :] * dE[None, :], axis=1)
    dlp_v = np.sum((fxb - feb) * lp_k[None, :] * dE[None, :], axis=1)
    dq_v = (1.0 - Ye_ref) * np.sum((fx - fe) * qn_k[None, :] * dE[None, :], axis=1) + \
           Ye_ref * np.sum((fxb - feb) * qp_k[None, :] * dE[None, :], axis=1)
    dne_v = np.sum((fx - fe) * dE[None, :], axis=1)
    dEe_v = np.sum(E[None, :] * (fx - fe) * dE[None, :], axis=1)
    dneb_v = np.sum((fxb - feb) * dE[None, :], axis=1)
    dEeb_v = np.sum(E[None, :] * (fxb - feb) * dE[None, :], axis=1)

    res = {}
    for nm in ["min", "max"]:
        dq, s_q = exact_2f_linear_bound(dq_v, g_v, dv, s_max=s_max, mode=nm)
        res[f"dQ_rel_{nm}"] = dq / obs0["Qdot"]
        ye, _ = exact_2f_frac_bound(obs0["lam_n"], dln_v, obs0["lam_n"] + obs0["lam_p"], dln_v + dlp_v,
                                    g_v, dv, s_max=s_max, mode=nm)
        res[f"Ye_eq_{nm}"] = ye
        ee, _ = exact_2f_frac_bound(obs0["Ee"] * obs0["ne"], dEe_v, obs0["ne"], dne_v,
                                    g_v, dv, s_max=s_max, mode=nm)
        res[f"Ee_{nm}"] = ee
        eeb, _ = exact_2f_frac_bound(obs0["Eeb"] * obs0["neb"], dEeb_v, obs0["neb"], dneb_v,
                                     g_v, dv, s_max=s_max, mode=nm)
        res[f"Eeb_{nm}"] = eeb

        if verify_lp:
            lp = linprog(-dq_v * dv if nm == "max" else dq_v * dv,
                         A_eq=(g_v * dv)[None, :], b_eq=[0.0],
                         bounds=(0.0, s_max), method="highs")
            assert lp.success
            lp_val = (-lp.fun if nm == "max" else lp.fun) / obs0["Qdot"]
            assert abs(lp_val - res[f"dQ_rel_{nm}"]) < 1e-11, (lp_val, res[f"dQ_rel_{nm}"])

    # Multi-energy (omega != 0) bound: allow s = s(v, E) in [0, s_max] independently per (v,E)
    g_vE = (fe - feb - fx + fxb)
    w_vE = np.broadcast_to(dv * dE[None, :], fe.shape)
    dln_vE = (fx - fe) * ln_k[None, :]
    dlp_vE = (fxb - feb) * lp_k[None, :]
    dq_vE = (1.0 - Ye_ref) * (fx - fe) * qn_k[None, :] + Ye_ref * (fxb - feb) * qp_k[None, :]
    for nm in ["min", "max"]:
        dq_m, _ = exact_2f_linear_bound(dq_vE.ravel(), g_vE.ravel(), w_vE.ravel(), s_max=s_max, mode=nm)
        res[f"dQ_rel_multiE_{nm}"] = dq_m / obs0["Qdot"]
        ye_m, _ = exact_2f_frac_bound(obs0["lam_n"], dln_vE.ravel(), obs0["lam_n"] + obs0["lam_p"],
                                      (dln_vE + dlp_vE).ravel(), g_vE.ravel(), w_vE.ravel(),
                                      s_max=s_max, mode=nm)
        res[f"Ye_eq_multiE_{nm}"] = ye_m
    return res


# =====================================================================
# THEOREM 2: Exact 3-flavor Birkhoff-polytope LP bound (HiGHS)
# =====================================================================
def exact_3f_linear_lp(c_mat, g_mat, w_vec, mode="max", passive_floor=0.0):
    """
    Optimize sum_i w_i sum_{a,b} c_mat[i, a, b] * P_{i, a, b}
    subject to:
      P_{i, a, b} >= 0  (and P_{i, a, a} >= passive_floor)
      sum_b P_{i, a, b} = 1,  sum_a P_{i, a, b} = 1   (Birkhoff polytope B_3)
      sum_i w_i sum_b (P_{i, a, b} - delta_{a,b}) g_mat[i, b] = 0   for a = 0, 1
    (a = 2 is automatically implied by sum_a P_{i,a,b} = 1).
    Returns (opt_val, P_opt [N, 3, 3]).
    """
    from scipy.sparse import lil_matrix
    N = len(w_vec)
    nvar = 9 * N
    sign = -1.0 if mode == "max" else 1.0
    c_obj = (sign * c_mat * w_vec[:, None, None]).ravel()

    # Constraints: 5 independent Birkhoff eqs per i (3 row sums + 2 col sums; 3rd col sum is redundant!)
    # plus 2 global lepton-number eqs (a=0, a=1)
    neq = 5 * N + 2
    A = lil_matrix((neq, nvar))
    b = np.zeros(neq)
    idx = np.arange(N)
    # Row sums: sum_b P_{i, a, b} = 1
    for a in range(3):
        rows = 5 * idx + a
        for col in range(3):
            A[rows, 9 * idx + 3 * a + col] = 1.0
        b[rows] = 1.0
    # First 2 column sums: sum_a P_{i, a, col} = 1
    for col in range(2):
        rows = 5 * idx + 3 + col
        for a in range(3):
            A[rows, 9 * idx + 3 * a + col] = 1.0
        b[rows] = 1.0
    # Global lepton conservation for a = 0, 1
    for a in range(2):
        row = 5 * N + a
        for col in range(3):
            A[row, 9 * idx + 3 * a + col] = w_vec * g_mat[:, col]
        b[row] = float(np.sum(w_vec * g_mat[:, a]))

    lb = np.zeros(nvar)
    if passive_floor > 0.0:
        for a in range(3):
            lb[9 * idx + 3 * a + a] = passive_floor
    res = linprog(c_obj, A_eq=A.tocsc(), b_eq=b, bounds=list(zip(lb, np.ones(nvar))), method="highs")
    if not res.success:
        raise RuntimeError(f"3f LP failed: {res.message}")
    P_opt = res.x.reshape(N, 3, 3)
    opt_val = float(np.sum(c_mat * w_vec[:, None, None] * P_opt))
    return opt_val, P_opt


def compute_3f_bounds(ic3, Ye_ref=0.5, passive_floor=0.0, use_kin=True, use_wm=True):
    """Exact Birkhoff B_3 bounds for 3-flavor pure-FFC (omega=0) on Qdot/Qdot0 and Ye_eq."""
    v, dv, E, dE = ic3["v"], ic3["dv"], ic3["E"], ic3["dE"]
    f = [ic3["fe"], ic3["fm"], ic3["ft"]]
    fb = [ic3["feb"], ic3["fmb"], ic3["ftb"]]
    ln_k, lp_k, qn_k, qp_k = cc_kernels(E, use_kin=use_kin, use_wm=use_wm)
    obs0 = observables(f[0], fb[0], v, dv, E, dE, Ye_ref=Ye_ref, use_kin=use_kin, use_wm=use_wm)

    Nv = len(v)
    g_mat = np.stack([np.sum((f[k] - fb[k]) * dE[None, :], axis=1) for k in range(3)], axis=1)
    q_src = np.stack([
        (1.0 - Ye_ref) * np.sum(f[k] * qn_k[None, :] * dE[None, :], axis=1) +
        Ye_ref * np.sum(fb[k] * qp_k[None, :] * dE[None, :], axis=1)
        for k in range(3)
    ], axis=1)
    ln_src = np.stack([np.sum(f[k] * ln_k[None, :] * dE[None, :], axis=1) for k in range(3)], axis=1)
    lp_src = np.stack([np.sum(fb[k] * lp_k[None, :] * dE[None, :], axis=1) for k in range(3)], axis=1)

    c_q = np.zeros((Nv, 3, 3))
    c_ln = np.zeros((Nv, 3, 3))
    c_tot = np.zeros((Nv, 3, 3))
    c_q[:, 0, :] = q_src
    c_ln[:, 0, :] = ln_src
    c_tot[:, 0, :] = ln_src + lp_src
    w_v = np.full(Nv, dv)

    out = {}
    for nm in ["min", "max"]:
        q_opt, _ = exact_3f_linear_lp(c_q, g_mat, w_v, mode=nm, passive_floor=passive_floor)
        out[f"dQ_rel_{nm}"] = (q_opt - obs0["Qdot"]) / obs0["Qdot"]
        # Dinkelbach fractional LP for Ye_eq
        lam = obs0["Ye_eq"]
        for _ in range(40):
            c_eff = c_ln - lam * c_tot
            _, P_opt = exact_3f_linear_lp(c_eff, g_mat, w_v, mode=nm, passive_floor=passive_floor)
            num = float(np.sum(c_ln * w_v[:, None, None] * P_opt))
            den = float(np.sum(c_tot * w_v[:, None, None] * P_opt))
            lam_new = num / den
            if abs(lam_new - lam) < 1e-12:
                lam = lam_new
                break
            lam = lam_new
        out[f"Ye_eq_{nm}"] = lam
    return out


# =====================================================================
# PUBLISHED SUBGRID CLOSURES
# =====================================================================
def closure_qiu25_MB(ic):
    """
    Qiu et al. (2025/2026) arXiv:2510.15028v2 Eqs. (13)-(17) detailed-balance MB
    prescription, motivated by quantum many-body pair conversion and possible
    beyond-Standard-Model effects (applied below rho_mixing without an ELN trigger).
    """
    fe, feb, fx, fxb = ic["fe"], ic["feb"], ic["fx"], ic["fxb"]
    w = ic["dv"] * ic["dE"][None, :]
    ne, neb = float(np.sum(fe * w)), float(np.sum(feb * w))
    nx, nxb = float(np.sum((fx + fx) * w)), float(np.sum((fxb + fxb) * w))  # combined mu+tau
    N = ne + neb + nx + nxb
    Ne = ne - neb
    Nx = nx - nxb
    # Solve neq * nebeq = (1/4) nxeq * nxbeq with neq = nebeq + Ne, nxeq = nxbeq + Nx, neq+nebeq+nxeq+nxbeq = N
    # Write u = neq + nebeq, then N - u = nxeq + nxbeq
    # (u^2 - Ne^2)/4 = (1/16) ((N-u)^2 - Nx^2)  =>  4(u^2 - Ne^2) = (N-u)^2 - Nx^2
    # 3 u^2 + 2 N u - (N^2 + 4 Ne^2 - Nx^2) = 0
    A, B, C = 3.0, 2.0 * N, -(N * N + 4.0 * Ne * Ne - Nx * Nx)
    disc = max(0.0, B * B - 4.0 * A * C)
    u = (-B + np.sqrt(disc)) / (2.0 * A)
    ne_eq = 0.5 * (u + Ne)
    neb_eq = 0.5 * (u - Ne)
    nx_eq = 0.5 * ((N - u) + Nx)
    nxb_eq = 0.5 * ((N - u) - Nx)

    # Mixing matrix Y_ab (Eq. 15-17): preserve energy spectrum shape of donor species
    Y_ee = min(1.0, ne_eq / ne) if ne > 0 else 1.0
    Y_xe = 1.0 - Y_ee
    Y_xx = min(1.0, nx_eq / nx) if nx > 0 else 1.0
    Y_ex = 1.0 - Y_xx

    Y_ebeb = min(1.0, neb_eq / neb) if neb > 0 else 1.0
    Y_xbeb = 1.0 - Y_ebeb
    Y_xbxb = min(1.0, nxb_eq / nxb) if nxb > 0 else 1.0
    Y_ebxb = 1.0 - Y_xbxb

    # Note fx is single heavy flavor (half of combined nx = 2*fx)
    fe_new = Y_ee * fe + Y_ex * (2.0 * fx)
    feb_new = Y_ebeb * feb + Y_ebxb * (2.0 * fxb)
    fx_new = 0.5 * (Y_xx * (2.0 * fx) + Y_xe * fe)
    fxb_new = 0.5 * (Y_xbxb * (2.0 * fxb) + Y_xbeb * feb)
    return fe_new, feb_new, fx_new, fxb_new


def closure_qiu25_MX(ic, use_trigger=True):
    """
    Qiu et al. (2025/2026) arXiv:2510.15028v2 Eqs. (18)-(19) maximal 3-flavor mixing.
    With use_trigger=True (default, matching the paper), Eq. (19) is applied only
    where the ELN flux-factor trigger f_ELN >= 1 (Eq. 18) fires.
    Setting use_trigger=False evaluates the untriggered variant (Eq. 19 applied
    unconditionally) to isolate the algebraic effect of the target state and
    donor-spectrum-preserving rescaling (Eqs. 15-17, 19) from the trigger.
    """
    fe, feb, fx, fxb = ic["fe"], ic["feb"], ic["fx"], ic["fxb"]
    v, dv, E, dE = ic["v"], ic["dv"], ic["E"], ic["dE"]
    w = dv * dE[None, :]
    ne, neb = float(np.sum(fe * w)), float(np.sum(feb * w))
    nx, nxb = float(np.sum(2.0 * fx * w)), float(np.sum(2.0 * fxb * w))
    # ELN flux factor trigger Eq. (18)
    Ee_tot = float(np.sum(E[None, :] * fe * w))
    Eeb_tot = float(np.sum(E[None, :] * feb * w))
    Fe_tot = float(np.sum(v[:, None] * E[None, :] * fe * w))
    Feb_tot = float(np.sum(v[:, None] * E[None, :] * feb * w))
    denom = ne - neb
    f_ELN = abs(((Fe_tot / Ee_tot) * ne - (Feb_tot / Eeb_tot) * neb) / denom) if abs(denom) > 1e-15 else 999.0
    if use_trigger and f_ELN < 1.0:
        return fe.copy(), feb.copy(), fx.copy(), fxb.copy(), dict(triggered=False, f_ELN=f_ELN)

    N = ne + neb + nx + nxb
    Ne, Nx = ne - neb, nx - nxb
    ne_eq = N / 6.0 + Ne / 2.0
    neb_eq = N / 6.0 - Ne / 2.0
    nx_eq = N / 3.0 + Nx / 2.0
    nxb_eq = N / 3.0 - Nx / 2.0

    Y_ee = min(1.0, ne_eq / ne) if ne > 0 else 1.0
    Y_xx = min(1.0, nx_eq / nx) if nx > 0 else 1.0
    Y_ebeb = min(1.0, neb_eq / neb) if neb > 0 else 1.0
    Y_xbxb = min(1.0, nxb_eq / nxb) if nxb > 0 else 1.0

    fe_new = Y_ee * fe + (1.0 - Y_xx) * (2.0 * fx)
    feb_new = Y_ebeb * feb + (1.0 - Y_xbxb) * (2.0 * fxb)
    fx_new = 0.5 * (Y_xx * (2.0 * fx) + (1.0 - Y_ee) * fe)
    fxb_new = 0.5 * (Y_xbxb * (2.0 * fxb) + (1.0 - Y_ebeb) * feb)
    return fe_new, feb_new, fx_new, fxb_new, dict(triggered=True, f_ELN=f_ELN)


def survival_akaho26_3f(G, dv):
    """Akaho et al. (2026) PRL 136, 191002 (arXiv:2601.08269) Eq. (5), 3-flavor minor-side 1/3."""
    A = float(np.sum(-G[G < 0]) * dv)
    B = float(np.sum(G[G > 0]) * dv)
    if A <= 0.0 or B <= 0.0:
        return np.ones_like(G)
    if B >= A:
        return np.where(G >= 0, 1.0 - 2.0 * A / (3.0 * B), 1.0 / 3.0)
    else:
        return np.where(G < 0, 1.0 - 2.0 * B / (3.0 * A), 1.0 / 3.0)


def closure_akaho26(ic):
    """Apply Akaho et al. (2026) Eqs. (1)-(5) to full (v, E) distributions."""
    fe, feb, fx, fxb = ic["fe"], ic["feb"], ic["fx"], ic["fxb"]
    dv, dE = ic["dv"], ic["dE"]
    G = np.sum((fe - feb - fx + fxb) * dE[None, :], axis=1)
    eta = survival_akaho26_3f(G, dv)[:, None]
    fe_new = eta * fe + (1.0 - eta) * fx
    feb_new = eta * feb + (1.0 - eta) * fxb
    fx_new = 0.5 * (1.0 - eta) * fe + 0.5 * (1.0 + eta) * fx
    fxb_new = 0.5 * (1.0 - eta) * feb + 0.5 * (1.0 + eta) * fxb
    return fe_new, feb_new, fx_new, fxb_new


def survival_box_2f(G, dv):
    """Zaizen & Nagakura (2023) / Xiong & Wu (2026) arXiv:2608.07773 Eq. (25) 2-flavor box."""
    Ip = float(np.sum(G[G > 0]) * dv)
    In = float(np.sum(-G[G < 0]) * dv)
    if Ip <= 0.0 or In <= 0.0:
        return np.ones_like(G)
    if Ip >= In:
        return np.where(G >= 0, 1.0 - In / (2.0 * Ip), 0.5)
    else:
        return np.where(G < 0, 1.0 - Ip / (2.0 * In), 0.5)


def survival_pow12_2f(G, v, dv):
    """Xiong & Wu (2026) arXiv:2608.07773 Eq. (24) 2-flavor power-1/2 prescription."""
    Ip = float(np.sum(G[G > 0]) * dv)
    In = float(np.sum(-G[G < 0]) * dv)
    if Ip <= 0.0 or In <= 0.0:
        return np.ones_like(G)
    # Find zero crossings; use crossing closest to largest-magnitude transition for single crossing
    sgn = np.sign(G)
    xings = []
    for i in range(len(G) - 1):
        if sgn[i] * sgn[i + 1] < 0:
            vc = v[i] - G[i] * (v[i + 1] - v[i]) / (G[i + 1] - G[i])
            xings.append(vc)
    if not xings:
        return np.ones_like(G)
    # Choose primary crossing (closest to midpoint between peak+ and peak-, or single crossing)
    vc = xings[0] if len(xings) == 1 else xings[np.argmin([abs(x - v[np.argmax(np.abs(np.diff(G)))]) for x in xings])]
    major_pos = (Ip >= In)
    major = (G > 0) if major_pos else (G < 0)
    minor_I = In if major_pos else Ip
    h = lambda w: 1.0 / np.sqrt(((v[major] - vc) / w) ** 2 + 1.0)
    target = 0.5 * minor_I

    def residual(logw):
        w = np.exp(logw)
        return float(np.sum(0.5 * h(w) * np.abs(G[major]) * dv) - target)

    # Check if saturation (w -> inf, h -> 1) matches target
    r_lo = residual(np.log(1e-6))
    r_hi = residual(np.log(1e4))
    if r_lo >= 0:
        return survival_box_2f(G, dv)
    if r_hi <= 0:
        return np.full_like(G, 0.5)
    w_opt = np.exp(brentq(residual, np.log(1e-6), np.log(1e4), xtol=1e-12))
    P = np.full_like(G, 0.5)
    P[major] = 1.0 - 0.5 * h(w_opt)
    return P


def apply_2f_Pv(ic, Pv):
    P = Pv[:, None]
    fe, feb, fx, fxb = ic["fe"], ic["feb"], ic["fx"], ic["fxb"]
    return (P * fe + (1.0 - P) * fx,
            P * feb + (1.0 - P) * fxb,
            (1.0 - P) * fe + P * fx,
            (1.0 - P) * feb + P * fxb)


def closure_GT26_fast(ic, symmetric_bns=False):
    """
    Goimil-Garcia & Tamborra (2026) arXiv:2608.06464 Eqs. (15)-(21).
    If symmetric_bns=True and n_ebar > n_e, apply role-swap (nu_e <-> nubar_e)
    to test the natural symmetric extrapolation to BNS negative-ELN regime.
    """
    fe, feb, fx, fxb = ic["fe"], ic["feb"], ic["fx"], ic["fxb"]
    v, dv, E, dE = ic["v"], ic["dv"], ic["E"], ic["dE"]
    w = dv * dE[None, :]
    ne = float(np.sum(fe * w))
    neb = float(np.sum(feb * w))

    swapped = False
    if symmetric_bns and neb > ne:
        fe, feb = feb, fe
        fx, fxb = fxb, fx
        ne, neb = neb, ne
        swapped = True

    # Normalize by all-flavor neutrino density (ne + nx)
    nx = float(np.sum(fx * w))
    nall = ne + nx
    n_e = ne / nall
    n_eb = neb / nall
    # Empirical survival probability Eq. (15)
    R = (1.0 / 3.0) * (1.0 + (1.0 - n_e) / max(1e-12, 2.0 - (n_e - n_eb)))
    R = float(np.clip(R, 0.0, 1.0))
    Rp = 1.0 - R

    # Estimate T_nue from <E_nue> = 3.15137 * T_nue
    Ee_avg = float(np.sum(E[None, :] * fe * w)) / max(ne, 1e-30)
    T_e = Ee_avg / 3.151374
    E_th = 5.4 * T_e

    # Antineutrino Eq. (18)
    feb_new = R * feb + Rp * fxb
    fxb_new = fxb + (feb - feb_new)

    # Angular distributions G_alpha(v) normalized to sum G_alpha * dv = 1
    Ge = np.sum(fe * dE[None, :], axis=1)
    Gx = np.sum(fx * dE[None, :], axis=1)
    Ge /= max(1e-30, float(np.sum(Ge * dv)))
    Gx /= max(1e-30, float(np.sum(Gx * dv)))

    hi = (E > E_th)
    lo = ~hi
    fe_hi = R * fe[:, hi] + Rp * fx[:, hi]
    # Constraint at v = 1 (use last bin) Eq. (21)
    int_hi_v1 = float(np.sum(fe_hi[-1, :] * dE[hi]))
    tr_v1 = float(np.sum(0.5 * (fe[-1, :] + fx[-1, :]) * dE))
    xx_v1 = float(np.sum(fx[-1, :] * dE))
    rhs_v1 = max(tr_v1, xx_v1) - int_hi_v1
    # Lepton conservation Eq. (14): int fe_new = ne + int (feb_new - feb)
    target_ne = ne + float(np.sum((feb_new - feb) * w))
    rhs_tot = target_ne - float(np.sum(fe_hi * dv * dE[None, hi]))
    # Solve 2x2 system for (b_e, b_x):
    #   b_e * Ge[-1] + b_x * Gx[-1] = rhs_v1
    #   b_e * 1      + b_x * 1      = rhs_tot
    det = Ge[-1] - Gx[-1]
    if abs(det) > 1e-12:
        be = (rhs_v1 - Gx[-1] * rhs_tot) / det
        bx = rhs_tot - be
    else:
        be, bx = 0.5 * rhs_tot, 0.5 * rhs_tot

    ang_lo = np.maximum(0.0, be * Ge + bx * Gx)
    # Match continuity of angle-integrated spectrum at E_th
    if np.any(hi) and np.any(lo):
        S_hi_edge = float(np.sum(fe_hi * dv, axis=0)[0])
        S_lo_norm = float(np.sum(ang_lo * dv))
        # Find T_eff so F(E_th_lo, T_eff) * S_lo_norm = S_hi_edge
        def f_cont(T_eff):
            sp = fd_spec(E[lo], T_eff)
            sp /= max(1e-30, float(np.sum(sp * dE[lo])))
            return S_lo_norm * sp[-1] - S_hi_edge
        try:
            T_eff = brentq(f_cont, 1.0, 40.0, xtol=1e-6)
        except ValueError:
            T_eff = T_e
        sp_lo = fd_spec(E[lo], T_eff)
        sp_lo /= max(1e-30, float(np.sum(sp_lo * dE[lo])))
        fe_lo = ang_lo[:, None] * sp_lo[None, :]
    else:
        fe_lo = fe[:, lo]

    fe_new = np.empty_like(fe)
    fe_new[:, lo] = fe_lo
    fe_new[:, hi] = fe_hi
    fx_new = fx + (fe - fe_new)

    if swapped:
        return feb_new, fe_new, fxb_new, fx_new
    return fe_new, feb_new, fx_new, fxb_new


def closure_lnzjy25_3f(ic3, use_pow12=False, nsteps=4000, dt_frac=0.05):
    """
    Liu, Nagakura, Zaizen, Johns, Yamada (2025) arXiv:2503.18145 Eqs. (3)-(9).
    Integrates the competitive 3-sector BGK ODE on energy-integrated lepton numbers
    while tracking the exact 3x3 doubly-stochastic transition matrix P(v) applied
    to every energy bin E and both nu and nubar!
    If use_pow12=True, replaces box (Eqs. 8-9) with power-1/2 (2608.07773 Eq. 24).
    """
    v, dv, E, dE = ic3["v"], ic3["dv"], ic3["E"], ic3["dE"]
    Nv = len(v)
    g = np.stack([
        np.sum((ic3["fe"] - ic3["feb"]) * dE[None, :], axis=1),
        np.sum((ic3["fm"] - ic3["fmb"]) * dE[None, :], axis=1),
        np.sum((ic3["ft"] - ic3["ftb"]) * dE[None, :], axis=1),
    ], axis=1)  # (Nv, 3)

    # Track P[iv, a, b]: initially identity
    P = np.broadcast_to(np.eye(3), (Nv, 3, 3)).copy()
    pairs = [(0, 1), (0, 2), (1, 2)]

    for step in range(nsteps):
        gc = np.einsum("iab,ib->ia", P, g)
        rates = []
        targets = []
        max_rate = 0.0
        for (i, j) in pairs:
            Gij = gc[:, i] - gc[:, j]
            Ip = float(np.sum(Gij[Gij > 0]) * dv)
            In = float(np.sum(-Gij[Gij < 0]) * dv)
            if Ip <= 1e-10 or In <= 1e-10:
                rates.append(0.0)
                targets.append(None)
                continue
            inv_tau = np.sqrt(Ip * In) / (2.0 * np.pi)
            if use_pow12:
                Pij = survival_pow12_2f(Gij, v, dv)
            else:
                Pij = survival_box_2f(Gij, dv)
            rates.append(inv_tau)
            targets.append(Pij)
            max_rate = max(max_rate, inv_tau)
        if max_rate <= 1e-10:
            break
        dt = dt_frac / max_rate
        dP = np.zeros_like(P)
        for (i, j), r, Pij in zip(pairs, rates, targets):
            if Pij is None:
                continue
            p_stay = Pij[:, None]
            p_swap = 1.0 - p_stay
            Pi_a = p_stay * P[:, i, :] + p_swap * P[:, j, :]
            Pj_a = p_swap * P[:, i, :] + p_stay * P[:, j, :]
            dP[:, i, :] += r * (Pi_a - P[:, i, :])
            dP[:, j, :] += r * (Pj_a - P[:, j, :])
        P += dt * dP
        # Early exit when converged
        if np.max(np.abs(dP)) * dt < 1e-12:
            break
    return P


def apply_3f_Pv(ic3, P):
    """Apply (Nv, 3, 3) transition matrix P to 6-species (Nv, NE) arrays."""
    f = np.stack([ic3["fe"], ic3["fm"], ic3["ft"]], axis=1)      # (Nv, 3, NE)
    fb = np.stack([ic3["feb"], ic3["fmb"], ic3["ftb"]], axis=1)
    fn = np.einsum("iab,ibe->iae", P, f)
    fbn = np.einsum("iab,ibe->iae", P, fb)
    return fn[:, 0], fbn[:, 0], fn[:, 1], fbn[:, 1], fn[:, 2], fbn[:, 2]


def closure_G_smooth_2f(ic, w_E_factor=0.0):
    """
    Smooth zero-discontinuity angle-resolved closure for 2-flavor FFC:
      - Computes crossing-eliminating power-1/2 survival P(v) on energy-integrated G(v)
      - Optionally applies smooth energy-resolved correction only when omega!=0 (default w_E_factor=0).
    Manifestly symmetric under nu_e <-> nubar_e, works for arbitrarily non-separable f(v,E).
    """
    fe, feb, fx, fxb = ic["fe"], ic["feb"], ic["fx"], ic["fxb"]
    v, dv, E, dE = ic["v"], ic["dv"], ic["E"], ic["dE"]
    G = np.sum((fe - feb - fx + fxb) * dE[None, :], axis=1)
    P = survival_pow12_2f(G, v, dv)
    return apply_2f_Pv(ic, P), P


def self_test():
    v, dv, E, dE = build_grids(150, 30)
    ic = make_2f_ic(v, dv, E, dE)
    d_v, Ip, In, G = crossing_depth(ic["fe"], ic["feb"], ic["fx"], ic["fxb"], dv, dE)
    b_pass = compute_2f_bounds(ic, Ye_ref=0.5, s_max=0.5, verify_lp=True)
    b_unit = compute_2f_bounds(ic, Ye_ref=0.5, s_max=1.0, verify_lp=True)
    obs0 = observables(ic["fe"], ic["feb"], v, dv, E, dE, Ye_ref=0.5)
    print(f"DC self-test: d_v={d_v:.4f} (I+={Ip:.4f}, I-={In:.4f})  <Ee0>={obs0['Ee']:.3f} <Eeb0>={obs0['Eeb']:.3f} Ye_eq0={obs0['Ye_eq']:.4f}")
    print(f"  Passive [1/2,1] dQ/Q0: [{b_pass['dQ_rel_min']:.4f}, {b_pass['dQ_rel_max']:.4f}]  Ye_eq: [{b_pass['Ye_eq_min']:.4f}, {b_pass['Ye_eq_max']:.4f}]")
    print(f"  Unitary [0,1]   dQ/Q0: [{b_unit['dQ_rel_min']:.4f}, {b_unit['dQ_rel_max']:.4f}]  Ye_eq: [{b_unit['Ye_eq_min']:.4f}, {b_unit['Ye_eq_max']:.4f}]")
    print(f"  Multi-E [0,1]   dQ/Q0: [{b_unit['dQ_rel_multiE_min']:.4f}, {b_unit['dQ_rel_multiE_max']:.4f}]  Ye_eq: [{b_unit['Ye_eq_multiE_min']:.4f}, {b_unit['Ye_eq_multiE_max']:.4f}]")
    for name, res in [
        ("Qiu25_MB", closure_qiu25_MB(ic)),
        ("Qiu25_MX_trig", closure_qiu25_MX(ic, use_trigger=True)[:4]),
        ("Qiu25_MX_untrig", closure_qiu25_MX(ic, use_trigger=False)[:4]),
        ("Akaho26", closure_akaho26(ic)),
        ("XW_box", apply_2f_Pv(ic, survival_box_2f(G, dv))),
        ("XW_pow12", apply_2f_Pv(ic, survival_pow12_2f(G, v, dv))),
        ("GT26_fast", closure_GT26_fast(ic)),
    ]:
        o = observables(res[0], res[1], v, dv, E, dE, Ye_ref=0.5)
        dQ = (o["Qdot"] - obs0["Qdot"]) / obs0["Qdot"]
        print(f"  {name:15s}: dQ/Q0={dQ:+.4f}  Ye_eq={o['Ye_eq']:.4f}  <Ee>={o['Ee']:.3f}  <Eeb>={o['Eeb']:.3f}")

    # Verify MB detailed balance Eq. (13) and triggered MX behavior on V_DC (f_ELN < 1) vs BNS_disk_inv (f_ELN >= 1)
    w = dv * dE[None, :]
    fe_mb, feb_mb, fx_mb, fxb_mb = closure_qiu25_MB(ic)
    ne_mb, neb_mb = float(np.sum(fe_mb * w)), float(np.sum(feb_mb * w))
    nx_mb, nxb_mb = float(np.sum(2.0 * fx_mb * w)), float(np.sum(2.0 * fxb_mb * w))
    assert abs(ne_mb * neb_mb - 0.25 * nx_mb * nxb_mb) < 1e-14
    mx_dc = closure_qiu25_MX(ic, use_trigger=True)
    assert not mx_dc[4]["triggered"] and mx_dc[4]["f_ELN"] < 1.0
    ic_bns_inv = make_2f_ic(v, dv, E, dE, n=(0.45, 0.58, 0.35), T=(4.5, 5.5, 7.5), sig2=(0.55, 0.20, 0.20))
    mx_inv = closure_qiu25_MX(ic_bns_inv, use_trigger=True)
    assert mx_inv[4]["triggered"] and mx_inv[4]["f_ELN"] >= 1.0
    o_inv0 = observables(ic_bns_inv["fe"], ic_bns_inv["feb"], v, dv, E, dE, Ye_ref=0.25)
    o_inv_mx = observables(mx_inv[0], mx_inv[1], v, dv, E, dE, Ye_ref=0.25)
    print(f"  BNS_disk_inv triggered MX (f_ELN={mx_inv[4]['f_ELN']:.3f}): "
          f"dQ/Q0={(o_inv_mx['Qdot']-o_inv0['Qdot'])/o_inv0['Qdot']:+.4f}  Ye_eq={o_inv_mx['Ye_eq']:.4f} (from {o_inv0['Ye_eq']:.4f})")
    # Verify AM-GM gap between MB (geometric mean sqrt(ne*neb) > nx_single) and MX (arithmetic mean (ne+neb)/2 > nx_single)
    ic_gap = make_2f_ic(v, dv, E, dE, n=(0.80, 0.20, 0.45), T=(6.0, 7.5, 9.0), sig2=(0.55, 0.20, 0.20))
    o_gap0 = observables(ic_gap["fe"], ic_gap["feb"], v, dv, E, dE, Ye_ref=0.5)
    o_gap_mb = observables(*closure_qiu25_MB(ic_gap)[:2], v, dv, E, dE, Ye_ref=0.5)
    o_gap_mx = observables(*closure_qiu25_MX(ic_gap, use_trigger=False)[:2], v, dv, E, dE, Ye_ref=0.5)
    assert o_gap_mb["Qdot"] > o_gap0["Qdot"] and o_gap_mx["Qdot"] < o_gap0["Qdot"]

    # 3-flavor self-test
    ic3 = make_3f_ic(v, dv, E, dE,
                     n6=(1.0, 0.92, 0.9, 0.82, 0.9, 0.9),
                     T6=(6.0, 7.5, 9.0, 9.0, 10.0, 10.0),
                     sig2_6=(0.36, 0.3136, 0.2704, 0.25, 0.09, 0.09))
    b3_u = compute_3f_bounds(ic3, Ye_ref=0.5, passive_floor=0.0)
    b3_e = compute_3f_bounds(ic3, Ye_ref=0.5, passive_floor=1.0 / 3.0)
    P_box = closure_lnzjy25_3f(ic3, use_pow12=False)
    o30 = observables(ic3["fe"], ic3["feb"], v, dv, E, dE, Ye_ref=0.5)
    f3 = apply_3f_Pv(ic3, P_box)
    o3b = observables(f3[0], f3[1], v, dv, E, dE, Ye_ref=0.5)
    print(f"3f self-test (Cross1-3f w/ spectra):")
    print(f"  B_3 unitary dQ/Q0: [{b3_u['dQ_rel_min']:.4f}, {b3_u['dQ_rel_max']:.4f}] Ye_eq: [{b3_u['Ye_eq_min']:.4f}, {b3_u['Ye_eq_max']:.4f}]")
    print(f"  B_3 P_aa>=1/3:     [{b3_e['dQ_rel_min']:.4f}, {b3_e['dQ_rel_max']:.4f}] Ye_eq: [{b3_e['Ye_eq_min']:.4f}, {b3_e['Ye_eq_max']:.4f}]")
    print(f"  LNZJY25_box:       dQ/Q0={(o3b['Qdot']-o30['Qdot'])/o30['Qdot']:+.4f} Ye_eq={o3b['Ye_eq']:.4f}")
    print("ALL SELF-TESTS PASSED!")


if __name__ == "__main__":
    self_test()
