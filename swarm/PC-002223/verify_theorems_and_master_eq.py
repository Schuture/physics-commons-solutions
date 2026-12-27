#!/usr/bin/env python3
"""Numerical checks and finite-grid master equations for PC-002223.

Historical class names are kept so that the failed cutoffs can be audited.
They are not physical regime assignments. See solution.md, §§4, 6 and 7.
"""
import json, math, os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(OUT_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)


def composite_dF(c, a, mu_AS, mu_CA, sig_AS, sig_CA, sig_CS, xi, v0=1.0, lam_a=0.0):
    """3D core-shell composite cluster free energy (units of k_B T)."""
    if xi is None:
        A_c = (36.0 * math.pi * v0 * v0) ** (1.0 / 3.0) * (c ** (2.0 / 3.0)) if c > 0 else 0.0
        return -c * (mu_AS + mu_CA) + sig_CS * A_c + lam_a * a

    n = c + a
    if n == 0:
        return 0.0
    pref_R = (3.0 * v0 / (4.0 * math.pi)) ** (1.0 / 3.0)
    pref_A = (36.0 * math.pi * v0 * v0) ** (1.0 / 3.0)
    R = pref_R * (n ** (1.0 / 3.0))
    A_n = pref_A * (n ** (2.0 / 3.0))
    if c == 0:
        # Pure disordered droplet. No core/shell interface term on this slice.
        return -n * mu_AS + sig_AS * A_n + lam_a * a
    r = pref_R * (c ** (1.0 / 3.0))
    A_c = pref_A * (c ** (2.0 / 3.0))
    spread = sig_CS - sig_AS - sig_CA
    return (
        -n * mu_AS
        - c * mu_CA
        + sig_AS * A_n
        + sig_CA * A_c
        + spread * A_n * math.exp(-(R - r) / xi)
        + lam_a * a
    )


def build_generator(params, dc=1.0, orthogonal_only=False):
    c_max = params["c_max"]
    a_max = params["a_max"]
    nc = int(round(c_max / dc)) + 1
    na = int(round(a_max / dc)) + 1
    ns = nc * na

    def idx(i, j):
        return i * na + j

    F = np.zeros((nc, na))
    for i in range(nc):
        c = i * dc
        for j in range(na):
            a = j * dc
            F[i, j] = composite_dF(
                c, a,
                params["mu_AS"], params["mu_CA"],
                params["sig_AS"], params["sig_CA"], params["sig_CS"],
                params["xi"], params.get("v0", 1.0), params.get("lam_a", 0.0)
            )
    F_min = float(np.min(F))
    pi = np.exp(-(F - F_min)).ravel()
    pi /= pi.sum()

    rows, cols, vals = [], [], []
    edge_type = []
    D_a0 = params.get("D_a", 1.0)
    D_ord0 = params.get("D_ord", 1.0)
    D_dir0 = params.get("D_dir", 0.0)
    cat_alpha = params.get("cat_alpha", 0.0)
    cat_a0 = params.get("cat_a0", 5.0)
    size_scale = params.get("size_scaled_D", False)
    F_flat = F.ravel()

    def add_edge(u, v, mob, etype):
        dF = F_flat[v] - F_flat[u]
        # Symmetric mobility with Boltzmann detailed balance.
        # Fail loudly instead of silently clipping a large free-energy step.
        half = 0.5 * dF
        if abs(half) > 35:
            raise ValueError("energy step exceeds the range used in the submitted calculations")
        w_uv = mob * math.exp(-half)
        w_vu = mob * math.exp(+half)
        rows.extend([u, v])
        cols.extend([v, u])
        vals.extend([w_uv, w_vu])
        edge_type.append((u, v, etype))

    inv_dc2 = 1.0 / (dc * dc)
    for i in range(nc):
        c = i * dc
        for j in range(na):
            a = j * dc
            u = idx(i, j)
            if j + 1 < na:
                v = idx(i, j + 1)
                n_mid = c + a + 0.5 * dc
                mob = D_a0 * inv_dc2 * ((1.0 + n_mid) ** (2.0 / 3.0) if size_scale else 1.0)
                add_edge(u, v, mob, "shell")
            if i + 1 < nc and D_dir0 > 0:
                v = idx(i + 1, j)
                c_mid = c + 0.5 * dc
                cat = 1.0 + cat_alpha * (a / (a + cat_a0)) if cat_alpha > 0 else 1.0
                mob = D_dir0 * cat * inv_dc2 * ((1.0 + c_mid) ** (2.0 / 3.0) if size_scale else 1.0)
                add_edge(u, v, mob, "direct")
            if (not orthogonal_only) and (i + 1 < nc) and (j - 1 >= 0) and D_ord0 > 0:
                v = idx(i + 1, j - 1)
                c_mid = c + 0.5 * dc
                a_mid = a - 0.5 * dc
                cat = 1.0 + cat_alpha * (a_mid / (a_mid + cat_a0)) if cat_alpha > 0 else 1.0
                mob = D_ord0 * cat * inv_dc2 * ((1.0 + c_mid) ** (2.0 / 3.0) if size_scale else 1.0)
                add_edge(u, v, mob, "internal")

    L = sp.csr_matrix((vals, (rows, cols)), shape=(ns, ns))
    diag = -np.asarray(L.sum(axis=1)).ravel()
    L = L + sp.diags(diag, format="csr")
    return L, F, pi, nc, na, edge_type


def solve_tpt_masks(L, F, pi, nc, na, edge_type, dc, A_mask, B_mask, compute_eigs=True, compute_tpt_time=True, a_hi_fixed=None):
    ns = nc * na
    I_mask = ~(A_mask | B_mask)
    I_idx = np.where(I_mask)[0]
    B_idx = np.where(B_mask)[0]

    # Forward committor q
    L_II = L[I_idx, :][:, I_idx].tocsc()
    rhs = -np.asarray(L[I_idx, :][:, B_idx].sum(axis=1)).ravel()
    q_I = spla.spsolve(L_II, rhs)
    q = np.zeros(ns)
    q[B_mask] = 1.0
    q[I_idx] = np.clip(q_I, 0.0, 1.0)
    res_q = float(np.max(np.abs(L_II @ q_I - rhs)))

    # Normalize each residual by the exit rate. This is the residual of
    # the embedded jump chain, including any effect of clipping roundoff.
    exit_rate = -L_II.diagonal()
    scaled_res_q = float(np.max(abs(L_II @ q[I_idx] - rhs) / exit_rate))
    qm = 1.0 - q
    rho_R = pi * q * qm
    Z_R = float(rho_R.sum())

    # Exact reactive flux J_2D via Dirichlet form
    L_coo = L.tocoo()
    mask_off = L_coo.row != L_coo.col
    ru = L_coo.row[mask_off]
    cv = L_coo.col[mask_off]
    wv = L_coo.data[mask_off]
    dq = q[cv] - q[ru]
    J_2D = 0.5 * float(np.sum(pi[ru] * wv * dq * dq))
    in_B_v = B_mask[cv]
    out_B_u = ~B_mask[ru]
    J_2D_bdry = float(np.sum(pi[ru[in_B_v & out_B_u]] * wv[in_B_v & out_B_u] * (1.0 - q[ru[in_B_v & out_B_u]])))

    # Transition rate k_AB = J_2D / sum_x pi_x (1-q_x)
    denom_AB = float(np.sum(pi * qm))
    k_AB = J_2D / denom_AB if denom_AB > 0 else 0.0

    # 1D effective free energy F_eff(c) = -ln sum_a exp(-F(c,a))
    F_eff = np.zeros(nc)
    for i in range(nc):
        m = np.min(F[i, :])
        F_eff[i] = m - math.log(float(np.sum(np.exp(-(F[i, :] - m)))))
    F_eff -= F_eff[0]
    i_B = int(np.min(np.where(B_mask.reshape(nc, na))[0]))
    i_star = int(np.argmax(F_eff[:max(2, i_B)]))
    if i_star == 0:
        i_star = max(1, i_B // 2)

    # Exact flux-splitting across c = i_star - 1 -> i_star
    f_internal = 0.0
    f_direct = 0.0
    for (u, v, etype) in edge_type:
        iu, ju = divmod(u, na)
        iv, jv = divmod(v, na)
        if iu < i_star <= iv:
            net = pi[u] * L[u, v] * (q[v] - q[u])
            if etype == "internal":
                f_internal += net
            elif etype == "direct":
                f_direct += net
        elif iv < i_star <= iu:
            net = pi[v] * L[v, u] * (q[u] - q[v])
            if etype == "internal":
                f_internal += net
            elif etype == "direct":
                f_direct += net
    R_seq = f_internal / (f_internal + f_direct) if (f_internal + f_direct) > 0 else 0.0

    # Restricted Dirichlet minimum, a flux bound. Every edge changing c counts.
    C_slice = np.zeros(i_B)
    for (u, v, etype) in edge_type:
        iu, ju = divmod(u, na)
        iv, jv = divmod(v, na)
        if iv == iu + 1 and iu < i_B:
            C_slice[iu] += pi[u] * L[u, v]
        elif iu == iv + 1 and iv < i_B:
            C_slice[iv] += pi[v] * L[v, u]
    J_1D_eff = 1.0 / float(np.sum(1.0 / np.maximum(C_slice, 1e-300)))
    pi_c0 = float(pi[:na].sum())
    k_1D_eff = J_1D_eff / pi_c0
    adiabaticity_A = J_2D / J_1D_eff if J_1D_eff > 0 else 1.0

    # Bare direct-edge reference per unit pi_(0,0). E_th includes mobilities.
    # Uses total c-step conductance along a=0 (direct move).
    C_bare = np.zeros(i_B)
    for i in range(i_B):
        u = i * na
        v = (i + 1) * na
        C_bare[i] = pi[u] * L[u, v]
    if np.all(C_bare > 1e-300):
        J_bare = 1.0 / float(np.sum(1.0 / C_bare))
        k_bare = J_bare / pi[0]
        E_th = k_1D_eff / k_bare
    else:
        J_bare = 0.0
        k_bare = 0.0
        E_th = float("inf")

    # Committor-gradient angle eta_q weighted by rho_R on q in [0.05, 0.95]
    q2d = q.reshape(nc, na)
    rho2d = rho_R.reshape(nc, na)
    pi2d = pi.reshape(nc, na)
    num_eta = 0.0
    den_eta = 0.0
    for i in range(1, nc - 1):
        for j in range(1, na - 1):
            w = rho2d[i, j]
            if w <= 0 or q2d[i, j] < 0.05 or q2d[i, j] > 0.95:
                continue
            dq_dc = (q2d[i + 1, j] - q2d[i - 1, j]) / (2.0 * dc)
            dq_da = (q2d[i, j + 1] - q2d[i, j - 1]) / (2.0 * dc)
            gn = math.hypot(dq_dc, dq_da)
            if gn > 1e-14:
                num_eta += w * abs(dq_da)
                den_eta += w * gn
    # Also include j=0 boundary using forward difference in a
    for i in range(1, nc - 1):
        w = rho2d[i, 0]
        if w <= 0 or q2d[i, 0] < 0.05 or q2d[i, 0] > 0.95:
            continue
        dq_dc = (q2d[i + 1, 0] - q2d[i - 1, 0]) / (2.0 * dc)
        dq_da = (q2d[i, 1] - q2d[i, 0]) / dc
        gn = math.hypot(dq_dc, dq_da)
        if gn > 1e-14:
            num_eta += w * abs(dq_da)
            den_eta += w * gn
    eta_q = num_eta / den_eta if den_eta > 0 else 0.0

    # Precursor-conditioned committor gain G_q at c = i_star:
    # Compare q(c*, a_90) - q(c*, a_10) where percentiles come from pi(a | c*)
    # (or fixed a_hi_fixed if supplied)
    a_vals = np.arange(na) * dc
    p_eq_star = pi2d[i_star, :] / np.maximum(pi2d[i_star, :].sum(), 1e-300)
    cdf_star = np.cumsum(p_eq_star)
    j10 = int(np.searchsorted(cdf_star, 0.10))
    j90 = int(np.searchsorted(cdf_star, 0.90))
    if a_hi_fixed is not None:
        j10 = 0
        j90 = min(na - 1, int(round(a_hi_fixed / dc)))
    G_q_eq = float(q2d[i_star, j90] - q2d[i_star, j10])
    # Also fixed delta-a = 5 gain at c*
    j5 = min(na - 1, int(round(5.0 / dc)))
    G_q_5 = float(q2d[i_star, j5] - q2d[i_star, 0])

    # Conditional reactive shell excess Delta a_TPE(c) and KL(rho_TPE(a|c) || pi(a|c))
    a_eq_c = np.zeros(nc)
    a_tpe_c = np.zeros(nc)
    kl_tpe_eq = np.zeros(nc)
    for i in range(nc):
        p_eq = pi2d[i, :] / np.maximum(pi2d[i, :].sum(), 1e-300)
        a_eq_c[i] = float(np.sum(p_eq * a_vals))
        s_r = float(rho2d[i, :].sum())
        if s_r > 0:
            p_r = rho2d[i, :] / s_r
            a_tpe_c[i] = float(np.sum(p_r * a_vals))
            pos = (p_r > 1e-30) & (p_eq > 1e-30)
            kl_tpe_eq[i] = float(np.sum(p_r[pos] * np.log(p_r[pos] / p_eq[pos])))
        else:
            a_tpe_c[i] = a_eq_c[i]

    w_c = rho2d[:i_B, :].sum(axis=1)
    i_end_pre = min(i_B, i_star + 1)
    w_pre = rho2d[:i_end_pre, :].sum(axis=1)
    if w_c.sum() > 0:
        w_c_norm = w_c / w_c.sum()
        mean_da_tpe_all = float(np.sum(w_c_norm * (a_tpe_c[:i_B] - a_eq_c[:i_B])))
        mean_kl_tpe = float(np.sum(w_c_norm * kl_tpe_eq[:i_B]))
    else:
        mean_da_tpe_all = mean_kl_tpe = 0.0
    if w_pre.sum() > 0:
        w_pre_norm = w_pre / w_pre.sum()
        mean_da_tpe = float(np.sum(w_pre_norm * (a_tpe_c[:i_end_pre] - a_eq_c[:i_end_pre])))
        max_da_tpe = float(np.max(a_tpe_c[:i_end_pre] - a_eq_c[:i_end_pre]))
    else:
        mean_da_tpe = max_da_tpe = 0.0
    da_tpe_star = float(a_tpe_c[i_star] - a_eq_c[i_star])

    # Signed midpoint loop sum over edges through c*. The committor depends on c_B.
    L_dyn_sum = 0.0
    c_star_val = max(dc, i_star * dc)
    for (u, v, etype) in edge_type:
        iu, ju = divmod(u, na)
        iv, jv = divmod(v, na)
        if max(iu, iv) > i_star:
            continue
        dc_uv = (iv - iu) * dc
        if dc_uv == 0:
            continue
        a_mid = 0.5 * (ju + jv) * dc
        a_eq_mid = 0.5 * (a_eq_c[iu] + a_eq_c[iv])
        f_net = pi[u] * L[u, v] * (q[v] - q[u])
        L_dyn_sum += f_net * (a_mid - a_eq_mid) * dc_uv
    L_dyn = L_dyn_sum / (J_2D * c_star_val) if (J_2D > 0) else 0.0

    # Transition-path time moments of successful excursions via killed-chain solves.
    tpt_mean = tpt_cv = tpt_skew = float("nan")
    if compute_tpt_time and J_2D > 0:
        A_idx = np.where(A_mask)[0]
        p_entry_full = np.asarray(pi[A_idx] @ L[A_idx, :][:, I_idx]).ravel()
        z_entry = float(np.sum(p_entry_full * q_I))
        if z_entry > 0:
            lu = spla.splu(-L_II)
            v1 = lu.solve(q_I)
            v2 = lu.solve(2.0 * v1)
            v3 = lu.solve(3.0 * v2)
            m1 = float(np.dot(p_entry_full, v1)) / z_entry
            m2 = float(np.dot(p_entry_full, v2)) / z_entry
            m3 = float(np.dot(p_entry_full, v3)) / z_entry
            var = m2 - m1 * m1
            if m1 > 0 and var >= -1e-10 * m1 * m1:
                var = max(0.0, var)
                tpt_mean = m1
                tpt_cv = math.sqrt(var) / m1
                tpt_skew = (m3 - 3.0 * m1 * var - m1 ** 3) / (var ** 1.5) if var > 1e-24 * m1 * m1 else 0.0

    # Estimate slow eigenvalues of the symmetrized generator S = pi^{1/2} (-L) pi^{-1/2}
    eig_ratio = float("nan")
    lam1 = lam2 = float("nan")
    if compute_eigs:
        sp_half = np.sqrt(np.maximum(pi, 1e-300))
        inv_half = 1.0 / sp_half
        S = sp.diags(sp_half) @ (-L) @ sp.diags(inv_half)
        S = 0.5 * (S + S.T)
        try:
            v_start = np.random.default_rng(2026).standard_normal(ns)
            evals = spla.eigsh(S, k=5, sigma=-1e-11, which="LM",
                               return_eigenvectors=False, v0=v_start)
            evals = np.sort(np.real(evals))
            pos = evals[evals > 1e-13]
            if len(pos) >= 2:
                lam1, lam2 = float(pos[0]), float(pos[1])
                eig_ratio = lam2 / lam1
        except Exception:
            pass

    F_c0 = F[0, :] - F[0, 0]
    candidate = peak_drop_candidate(F_c0, dc, include_wall=True)
    interior = peak_drop_candidate(F_c0, dc, include_wall=False)

    c_grid, a_grid = np.meshgrid(np.arange(nc) * dc, np.arange(na) * dc, indexing="ij")
    c_TS = float(np.sum(rho2d * c_grid) / Z_R) if Z_R > 0 else 0.0
    a_TS = float(np.sum(rho2d * a_grid) / Z_R) if Z_R > 0 else 0.0
    a_eq_star = float(a_eq_c[i_star])
    # Legacy *_TS keys are reactive occupation means, not q=1/2 observations.
    n_over_c_TS = (c_TS + a_TS) / c_TS if c_TS > 0 else 1.0

    dF_star_eff = float(F_eff[i_star])
    dF_star_bare = float(np.max(F[:i_B, 0]) - F[0, 0])
    # Marginal edge weight at just one c slice. It is not a truncation-error bound.
    p_edge_amax = float(p_eq_star[-1])

    # Conditional expectation curves for plotting
    curves = {
        "c": [float(i * dc) for i in range(i_B + 1)],
        "F_eff": [float(F_eff[i]) for i in range(i_B + 1)],
        "F_bare": [float(F[i, 0] - F[0, 0]) for i in range(i_B + 1)],
        "a_eq": [float(a_eq_c[i]) for i in range(i_B + 1)],
        "a_tpe": [float(a_tpe_c[i]) for i in range(i_B + 1)],
    }

    return {
        "res_q": res_q, "scaled_res_q": scaled_res_q,
        "J_2D": J_2D,
        "J_2D_bdry_rel_err": abs(J_2D - J_2D_bdry) / max(1e-300, J_2D),
        "J_1D_eff": J_1D_eff,
        "k_AB": k_AB,
        "k_1D_eff": k_1D_eff,
        "k_bare": k_bare,
        "E_th": E_th,
        "adiabaticity_A": adiabaticity_A,
        "R_seq": R_seq,
        "eta_q": eta_q,
        "G_q_eq": G_q_eq,
        "G_q_5": G_q_5,
        "a_10_90_star": [float(j10 * dc), float(j90 * dc)],
        "mean_da_tpe": mean_da_tpe,
        "mean_da_tpe_all": mean_da_tpe_all,
        "da_tpe_star": da_tpe_star,
        "max_da_tpe": max_da_tpe,
        "mean_kl_tpe": mean_kl_tpe,
        "L_dyn": L_dyn,
        "tpt_mean": tpt_mean,
        "tpt_cv": tpt_cv,
        "tpt_skew": tpt_skew,
        "lam1": lam1,
        "lam2": lam2,
        "eig_ratio": eig_ratio,
        "c_star": float(i_star * dc),
        "c_TS": c_TS,
        "a_TS": a_TS,
        "a_eq_star": a_eq_star,
        "n_over_c_TS": n_over_c_TS,
        "dF_star_eff": dF_star_eff,
        "dF_star_bare": dF_star_bare,
        "has_amorphous_basin": interior is not None,
        "amorphous_peak": interior["peak"] if interior else None,
        "amorphous_min": interior["minimum"] if interior else None,
        "legacy_basin_candidate": candidate,
        "p_edge_amax": p_edge_amax,
        "curves": curves,
    }


def peak_drop_candidate(profile, dc, *, include_wall):
    """Return the first qualifying peak/drop pair in the submitted scan.

    The historical version accepted a descending right endpoint. Run with
    include_wall=False to require a two-sided minimum on the same grid.
    This is a profile heuristic, not a bulk free-energy test.
    """
    size = len(profile)
    if size <= 8:
        return None
    for j in range(2, size - 3):
        if not (profile[j] >= profile[j - 1] and profile[j] > profile[j + 1]):
            continue
        for k in range(j + 1, size):
            at_wall = k == size - 1
            if at_wall:
                minimum = include_wall and profile[k] < profile[k - 1]
            else:
                minimum = profile[k] <= profile[k - 1] and profile[k] < profile[k + 1]
            if minimum:
                drop = float(profile[j] - profile[k])
                if drop >= 0.5 and profile[j] >= 0.5:
                    return {"peak": j * dc, "minimum": k * dc,
                            "height": float(profile[j]), "drop": drop,
                            "at_wall": at_wall}
                break
    return None


def r2_triggers(res):
    """Exact disjunction used in the original numerical rule."""
    tests = (
        ("A < 0.85", res["adiabaticity_A"] < 0.85),
        ("eta_q > 0.20", res["eta_q"] > 0.20),
        ("abs(L_dyn) > 0.5", abs(res["L_dyn"]) > 0.5),
        ("mean_kl_tpe > 0.15", res["mean_kl_tpe"] > 0.15),
    )
    return [name for name, active in tests if active]


def classify_regime(res, mu_AS):
    """Historical label only. See §§4 and 7 of solution.md for failures.

    R3 has priority and uses the original endpoint convention. The fallback
    branches did not check mu_AS < 0. No lattice settings are classified here.
    """
    if mu_AS > 0 and res["legacy_basin_candidate"] is not None:
        return "R3_ripening"
    if r2_triggers(res):
        return "R2_dynamic_2step"
    if res["E_th"] > 5.0:
        return "R1_thermo_adiabatic_2step"
    return "R0_disguised_1step"


def class_record(res, mu_AS):
    return {
        "class": classify_regime(res, mu_AS),
        "negative_mu_AS": bool(mu_AS < 0),
        "R3_test": bool(mu_AS > 0 and res["legacy_basin_candidate"] is not None),
        "R2_conditions_met": r2_triggers(res),
    }


def solve_control(p, c_B, *, full_slice, eigs=False):
    """Common unit-grid calculation for the controlled comparisons."""
    L, F, pi, nc, na, edges = build_generator(p)
    states = np.arange(nc * na)
    A = (states < na) if full_slice else (states == 0)
    B = states >= (c_B * na)
    r = solve_tpt_masks(L, F, pi, nc, na, edges, 1.0, A, B, compute_eigs=eigs)
    r.pop("curves")
    return r, F[0] - F[0, 0]


def lab_row(result, params):
    """All inputs needed to replay the historical R0–R3 decision."""
    return {
        "D_a": params["D_a"], "D_ord": params["D_ord"], "D_dir": params["D_dir"],
        "a_max": params["a_max"], "A": result["adiabaticity_A"],
        "eta_q": result["eta_q"], "da_TPE": result["mean_da_tpe"],
        "L_dyn": result["L_dyn"], "mean_kl_tpe": result["mean_kl_tpe"],
        "E_th": result["E_th"], "R_seq": result["R_seq"],
        "tpt_cv": result["tpt_cv"], "k_AB": result["k_AB"],
        "p_edge_amax": result["p_edge_amax"],
        "has_amorphous_basin": result["has_amorphous_basin"],
        "legacy_basin_candidate": result["legacy_basin_candidate"],
        "J_2D_bdry_rel_err": result["J_2D_bdry_rel_err"],
        "scaled_res_q": result["scaled_res_q"],
        **class_record(result, params["mu_AS"]),
    }


def nacl_cutoff_row(res, F_c0, params):
    j = int(np.argmax(F_c0))
    return {
        **lab_row(res, params),
        "c0_grid_argmax": j, "c0_max": float(F_c0[j]),
        "c0_end": float(F_c0[-1]), "c0_peak_to_end": float(F_c0[j] - F_c0[-1]),
        "c0_strict_interior_peaks": (1 + np.where(
            (F_c0[1:-1] > F_c0[:-2]) & (F_c0[1:-1] > F_c0[2:]))[0]).tolist(),
        "c0_strict_interior_minima": (1 + np.where(
            (F_c0[1:-1] < F_c0[:-2]) & (F_c0[1:-1] < F_c0[2:]))[0]).tolist(),
    }


def run_all():
    out = {
        "interpretation": {
            "class": "Original cutoffs only. These labels are not validated physical assignments.",
            "R3_test": "mu_AS > 0 and legacy_basin_candidate present, even at the wall.",
            "R2_conditions_met": "Logical OR, after R3. Neither shell excess nor time CV enters.",
            "has_amorphous_basin": "Two-sided minimum after the specified peak/drop test. Excludes walls.",
            "c_TS_a_TS": "Reactive occupation means, not transition-state estimates.",
            "E_th": "Ratio of normalized restricted and direct-only fluxes, includes mobilities."
        }
    }

    # -----------------------------------------------------------------------
    # 1. Thin-shell derivative, envelope identity, and large-radius approximation
    # -----------------------------------------------------------------------
    v0, xi, sig_AS, sig_CA, sig_CS, mu_CA = 1.0, 0.48, 0.22, 0.28, 0.95, 1.02
    S_val = 2.0
    mu_AS = math.log(S_val) - mu_CA  # negative, so the bulk amorphous term is unfavorable
    spread = sig_CS - sig_AS - sig_CA  # +0.45
    pref_R = (3.0 * v0 / (4.0 * math.pi)) ** (1.0 / 3.0)
    c_test = 30.0
    r_test = pref_R * (c_test ** (1.0 / 3.0))
    S_crit = (xi / (1.0 - 2.0 * xi / r_test)) * (abs(mu_AS) / v0 + 2.0 * sig_AS / r_test)
    eps = 1e-6
    dFda_num = (composite_dF(c_test, eps, mu_AS, mu_CA, sig_AS, sig_CA, sig_CS, xi, v0)
                - composite_dF(c_test, 0.0, mu_AS, mu_CA, sig_AS, sig_CA, sig_CS, xi, v0)) / eps
    dFda_exact = -mu_AS + v0 * (2.0 * (sig_AS + spread) / r_test - spread / xi)

    def F_eff_peak(lnS):
        mu_as_ = lnS - mu_CA
        a_arr = np.arange(0, 121, dtype=float)
        c_arr = np.arange(0, 140, dtype=float)
        fe = np.empty(len(c_arr))
        a_means = np.empty(len(c_arr))
        for ic, cc in enumerate(c_arr):
            vals = np.array([composite_dF(cc, aa, mu_as_, mu_CA, sig_AS, sig_CA, sig_CS, xi, v0) for aa in a_arr])
            m = vals.min()
            fe[ic] = m - math.log(np.sum(np.exp(-(vals - m))))
            p_a = np.exp(-(vals - m)); p_a /= p_a.sum()
            a_means[ic] = float(np.sum(p_a * a_arr))
        fe -= fe[0]
        ic_s = int(np.argmax(fe))
        return float(fe[ic_s]), float(ic_s), float(a_means[ic_s]), float(a_means[0])

    lnS0, h = math.log(2.0), 1e-4
    Fp, cp, ap, a0p = F_eff_peak(lnS0 + h)
    Fm, cm, am, a0m = F_eff_peak(lnS0 - h)
    F0, c0, a0, a_react = F_eff_peak(lnS0)
    lhs_env = -(Fp - Fm) / (2.0 * h)
    rhs_env = (c0 + a0) - a_react
    # Asymptotic thick-shell test at large c
    c_big = 1000.0
    dh_asymp = xi * math.log((v0 * spread) / (xi * abs(mu_AS)))
    a_grid_big = np.linspace(0.0, 600.0, 6001)
    F_big = [composite_dF(c_big, aa, mu_AS, mu_CA, sig_AS, sig_CA, sig_CS, xi, v0) for aa in a_grid_big]
    a_opt = float(a_grid_big[int(np.argmin(F_big))])
    dh_opt = pref_R * ((c_big + a_opt) ** (1.0 / 3.0) - c_big ** (1.0 / 3.0))

    # Effective tension sigma_eff(r, S) check for r -> inf
    r_big = pref_R * (c_big ** (1.0 / 3.0))
    sig_eff_asymp = sig_CA + sig_AS + (xi * abs(mu_AS) / v0) * (1.0 + math.log(spread / (xi * abs(mu_AS) / v0)))
    A_big = 4.0 * math.pi * r_big * r_big
    sig_eff_num = (min(F_big) + c_big * (mu_AS + mu_CA)) / A_big

    out["theorem1"] = {
        "mu_AS": mu_AS, "mu_CA": mu_CA, "v0": v0, "xi": xi, "sig_AS": sig_AS,
        "sig_CA": sig_CA, "test_c": c_test, "test_S": S_val, "test_eps": eps,
        "envelope_h": h, "envelope_c_minus": cm, "envelope_c_plus": cp,
        "dFda_num": dFda_num, "dFda_exact": dFda_exact,
        "dFda_rel_err": abs(dFda_num - dFda_exact) / abs(dFda_exact),
        "S_spread": spread, "S_crit_c30": S_crit,
        "envelope_lhs": lhs_env, "envelope_rhs": rhs_env,
        "envelope_abs_err": abs(lhs_env - rhs_env),
        "c_star": c0, "a_star": a0, "a_react": a_react, "dF_star": F0,
        "dh_opt_c1000": dh_opt, "dh_asymp": dh_asymp,
        "sig_eff_num_c1000": sig_eff_num, "sig_eff_asymp": sig_eff_asymp,
        "sig_CS": sig_CS,
    }
    print(f"[Thm1] dF/da rel_err={out['theorem1']['dFda_rel_err']:.2e}, env abs_err={out['theorem1']['envelope_abs_err']:.2e}, dF*={F0:.2f}, c*={c0:.0f}, a*={a0:.2f}, dh_opt={dh_opt:.3f} (asymp {dh_asymp:.3f}), sig_eff={sig_eff_num:.3f} (asymp {sig_eff_asymp:.3f}, bare {sig_CS:.3f})")

    # -----------------------------------------------------------------------
    # 2. Product-dynamics control, full reactant slice
    # -----------------------------------------------------------------------
    p_sep = dict(c_max=50, a_max=50, mu_AS=0.0, mu_CA=0.55, sig_AS=0.0, sig_CA=0.0, sig_CS=0.95,
                 xi=None, lam_a=0.08, D_a=5.0, D_ord=0.0, D_dir=1.0)
    L_s, F_s, pi_s, nc_s, na_s, et_s = build_generator(p_sep, dc=1.0, orthogonal_only=True)
    A_full = np.zeros(nc_s * na_s, dtype=bool); A_full[:na_s] = True
    B_full = np.zeros(nc_s * na_s, dtype=bool)
    for i in range(44, nc_s): B_full[i * na_s:(i + 1) * na_s] = True
    res_sep = solve_tpt_masks(L_s, F_s, pi_s, nc_s, na_s, et_s, 1.0, A_full, B_full)
    p_sep_slow = dict(p_sep, D_a=0.02)
    Ls2, Fs2, pis2, ncs2, nas2, ets2 = build_generator(p_sep_slow, dc=1.0, orthogonal_only=True)
    res_sep_slow = solve_tpt_masks(Ls2, Fs2, pis2, ncs2, nas2, ets2, 1.0, A_full, B_full)
    out["theorem2_separable"] = {
        "params_fast": p_sep, "c_B": 44, "A_set": "slice",
        "fast_Da5": {k: v for k, v in res_sep.items() if k != "curves"},
        "slow_Da002": {k: v for k, v in res_sep_slow.items() if k != "curves"},
        "k_ratio_slow_over_fast": res_sep_slow["k_AB"] / res_sep["k_AB"],
    }
    print(f"[Thm2] Sep fast:  E_th={res_sep['E_th']:.12f} A={res_sep['adiabaticity_A']:.12f} eta_q={res_sep['eta_q']:.2e} G_q={res_sep['G_q_eq']:.2e} da_TPE={res_sep['mean_da_tpe']:.2e} L_dyn={res_sep['L_dyn']:.2e} n/c_TS={res_sep['n_over_c_TS']:.2f} tptCV={res_sep['tpt_cv']:.4f} dF*={res_sep['dF_star_eff']:.2f}")
    print(f"[Thm2] Sep slow:  k_ratio={out['theorem2_separable']['k_ratio_slow_over_fast']:.12f} eta_q={res_sep_slow['eta_q']:.2e} L_dyn={res_sep_slow['L_dyn']:.2e}")

    # -----------------------------------------------------------------------
    # 3. Original parameter sets and raw labels
    # -----------------------------------------------------------------------
    regimes_spec = {
        # Separable control on the production grid.
        "R0a_fake_2step_separable": dict(
            c_max=60, a_max=55, mu_AS=0.0, mu_CA=0.72, sig_AS=0.0, sig_CA=0.0, sig_CS=0.68,
            xi=None, lam_a=0.10, D_a=1.0, D_ord=0.0, D_dir=1.0, cat_alpha=0.0
        ),
        # Negative spreading parameter.
        "R0b_nonwetting_1step": dict(
            c_max=60, a_max=55, mu_AS=-0.30, mu_CA=1.22, sig_AS=0.40, sig_CA=0.40, sig_CS=0.68,
            xi=0.45, D_a=2.0, D_ord=0.2, D_dir=1.0, cat_alpha=0.0
        ),
        # Positive spreading parameter and fast shell.
        "R1_thermo_adiabatic_2step": dict(
            c_max=60, a_max=70, mu_AS=-0.30, mu_CA=1.22, sig_AS=0.22, sig_CA=0.28, sig_CS=0.95,
            xi=0.48, D_a=60.0, D_ord=0.5, D_dir=0.2, cat_alpha=0.0
        ),
        # Regime 2a: IDENTICAL FES to R1, slow shell / fast internal ordering (D_a=0.20, D_ord=2.0, D_dir=0.01)
        "R2a_dynamic_slow_shell": dict(
            c_max=60, a_max=70, mu_AS=-0.30, mu_CA=1.22, sig_AS=0.22, sig_CA=0.28, sig_CS=0.95,
            xi=0.48, D_a=0.20, D_ord=2.0, D_dir=0.01, cat_alpha=0.0
        ),
        # Regime 2b: Unstable amorphous, weak wetting, kinetic catalysis of ordering by shell a
        "R2b_dynamic_catalytic": dict(
            c_max=60, a_max=70, mu_AS=-0.20, mu_CA=1.02, sig_AS=0.20, sig_CA=0.36, sig_CS=0.78,
            xi=0.42, D_a=1.0, D_ord=1.0, D_dir=0.05, cat_alpha=40.0, cat_a0=6.0
        ),
        # Positive bulk drive. The historical R3 label comes from a wall.
        "R3_metastable_ripening": dict(
            c_max=60, a_max=70, mu_AS=+0.38, mu_CA=0.54, sig_AS=0.38, sig_CA=0.42, sig_CS=1.05,
            xi=0.45, D_a=2.0, D_ord=0.04, D_dir=0.001, cat_alpha=0.0
        ),
    }

    print("\n=== FINITE CTMC TPT AND SPECTRA (HISTORICAL LABELS) ===")
    print(f"{'Model':26s} {'dF*':>5s} {'c*':>3s} {'a_eq*':>5s} {'a_TS':>5s} {'Int.':>5s} {'E_th':>8s} {'A=J/J1':>7s} {'R_seq':>6s} {'eta_q':>6s} {'G_qEq':>6s} {'daTPE':>6s} {'KL':>5s} {'L_dyn':>6s} {'tptCV':>6s} {'l2/l1':>6s} {'pEdge':>7s} {'Class'}")
    reg_results = {}
    reg_curves = {}
    for name, p in regimes_spec.items():
        L, F, pi, nc, na, et = build_generator(p, dc=1.0, orthogonal_only=False)
        A_m = np.zeros(nc * na, dtype=bool)
        if name == "R0a_fake_2step_separable":
            A_m[:na] = True
        else:
            A_m[0] = True
        B_m = np.zeros(nc * na, dtype=bool)
        for i in range(52, nc):
            B_m[i * na:(i + 1) * na] = True
        r = solve_tpt_masks(L, F, pi, nc, na, et, 1.0, A_m, B_m)
        cls = classify_regime(r, p["mu_AS"])
        reg_curves[name] = r.pop("curves")
        r.update(class_record(r, p["mu_AS"]))
        r["A_set"] = "slice" if A_m[1] else "origin"
        r["c_B"] = 52
        r["params"] = p
        reg_results[name] = r
        eth_s = f"{r['E_th']:.2e}" if r["E_th"] < 1e7 else ">1e7"
        print(f"{name:26s} {r['dF_star_eff']:5.1f} {r['c_star']:3.0f} {r['a_eq_star']:5.1f} {r['a_TS']:5.1f} {str(r['has_amorphous_basin']):>5s} {eth_s:>8s} {r['adiabaticity_A']:7.3f} {r['R_seq']:6.3f} {r['eta_q']:6.3f} {r['G_q_eq']:6.3f} {r['mean_da_tpe']:6.2f} {r['mean_kl_tpe']:5.2f} {r['L_dyn']:6.2f} {r['tpt_cv']:6.3f} {r['eig_ratio']:6.2f} {r['p_edge_amax']:7.1e} {cls}")

    out["regimes"] = reg_results
    out["regime_curves"] = reg_curves

    # A second positive-drive case. Its apparent minimum is also a wall.
    p_r3_deep = dict(c_max=50, a_max=60, mu_AS=+0.45, mu_CA=0.45, sig_AS=0.38, sig_CA=0.65, sig_CS=1.35,
                     xi=0.45, D_a=2.0, D_ord=0.02, D_dir=0.001, cat_alpha=0.0)
    Lr3, Fr3, pir3, ncr3, nar3, etr3 = build_generator(p_r3_deep, dc=1.0, orthogonal_only=False)
    Am3 = np.zeros(ncr3 * nar3, dtype=bool); Am3[0] = True
    Bm3 = np.zeros(ncr3 * nar3, dtype=bool)
    for i in range(42, ncr3): Bm3[i * nar3:(i + 1) * nar3] = True
    rr3 = solve_tpt_masks(Lr3, Fr3, pir3, ncr3, nar3, etr3, 1.0, Am3, Bm3)
    reg_curves["R3b_deep_ripening_basin"] = rr3.pop("curves")
    rr3["params"] = p_r3_deep
    rr3.update(class_record(rr3, p_r3_deep["mu_AS"]))
    rr3.update(A_set="origin", c_B=42)
    out["regimes"]["R3b_deep_ripening_basin"] = rr3
    print(f"{'R3b_deep_ripening_basin':26s} {rr3['dF_star_eff']:5.1f} {rr3['c_star']:3.0f} {rr3['a_eq_star']:5.1f} {rr3['a_TS']:5.1f} {str(rr3['has_amorphous_basin']):>5s} {rr3['E_th']:8.2e} {rr3['adiabaticity_A']:7.3f} {rr3['R_seq']:6.3f} {rr3['eta_q']:6.3f} {rr3['G_q_eq']:6.3f} {rr3['mean_da_tpe']:6.2f} {rr3['mean_kl_tpe']:5.2f} {rr3['L_dyn']:6.2f} {rr3['tpt_cv']:6.3f} {rr3['eig_ratio']:6.2f} {rr3['p_edge_amax']:7.1e} {rr3['class']}")
    print("  R3b legacy peak/drop pair:", rr3["legacy_basin_candidate"])

    # Same energy and identical ordering and direct mobilities. With A a
    # full slice, even the constrained minimization uses the same boundaries.
    base = regimes_spec["R1_thermo_adiabatic_2step"]
    fixed = {}
    for full_slice, A_name in ((False, "origin"), (True, "slice")):
        rows = []
        for da in (0.2, 1.0, 60.0, 600.0, 6000.0):
            p = dict(base, D_a=da)
            rr, _ = solve_control(p, 52, full_slice=full_slice)
            rows.append({**lab_row(rr, p), "J_2D": rr["J_2D"],
                         "J_1D_eff": rr["J_1D_eff"], "dF_star_eff": rr["dF_star_eff"],
                         "c_star": rr["c_star"]})
        fixed[A_name] = rows
        print(f"\n[Fixed F, D_ord and D_dir, A={A_name}]")
        for row in rows:
            print(f"  D_a={row['D_a']:7g} A={row['A']:.6f} k_AB={row['k_AB']:.6g} "
                  f"eta={row['eta_q']:.5f} da={row['da_TPE']:.5f} L={row['L_dyn']:.5f}")
    out["fixed_mobility_control"] = fixed

    # Boundary-set check on the separable product model R0a (whole slice A={c=0}
    # vs singleton A={(0,0)}, both with B={c>=52}). Shows why A={c=0} is required
    # for a core-only committor even with separable F1(c)+F2(a) and product L.
    base_sep = regimes_spec["R0a_fake_2step_separable"]
    sep_bdry = {"params_base": base_sep, "c_B": 52}
    for full_slice, A_name in ((True, "slice"), (False, "origin")):
        rows = []
        for da in (1.0, 0.02, 1e-3, 1e-4):
            p = dict(base_sep, D_a=da)
            L_b, F_b, pi_b, nc_b, na_b, et_b = build_generator(p, dc=1.0, orthogonal_only=True)
            states = np.arange(nc_b * na_b)
            A_b = (states < na_b) if full_slice else (states == 0)
            B_b = states >= (52 * na_b)
            rr = solve_tpt_masks(L_b, F_b, pi_b, nc_b, na_b, et_b, 1.0, A_b, B_b, compute_eigs=False)
            rr.pop("curves")
            I_idx = np.where(~(A_b | B_b))[0]
            B_idx = np.where(B_b)[0]
            qb = np.zeros(nc_b * na_b)
            qb[B_b] = 1.0
            qb[I_idx] = np.clip(
                spla.spsolve(L_b[I_idx, :][:, I_idx].tocsc(), -np.asarray(L_b[I_idx, :][:, B_idx].sum(axis=1)).ravel()),
                0.0, 1.0,
            )
            q2d = qb.reshape(nc_b, na_b)
            cs = int(rr["c_star"])
            sep_bdry["c_star"] = cs
            rows.append({
                **lab_row(rr, p),
                "J_2D": rr["J_2D"], "J_1D_eff": rr["J_1D_eff"],
                "G_q_eq": rr["G_q_eq"], "tpt_mean": rr["tpt_mean"],
                "c_star": rr["c_star"],
                "q_c0_a0": float(q2d[0, 0]),
                "q_c0_a10": float(q2d[0, 10]),
                "q_c0_amax": float(q2d[0, -1]),
                "q_cstar_a0": float(q2d[cs, 0]),
                "q_cstar_a10": float(q2d[cs, 10]),
                "q_cstar_amax": float(q2d[cs, -1]),
            })
        sep_bdry[A_name] = rows
        print(f"\n[Separable product model R0a, A={A_name}]")
        for row in rows:
            print(f"  D_a={row['D_a']:7g} A={row['A']:.6f} eta={row['eta_q']:.5f} "
                  f"G_q={row['G_q_eq']:.5f} da={row['da_TPE']:.4f} L={row['L_dyn']:.4f} "
                  f"q(0,10)={row['q_c0_a10']:.4f} q(c*,0)={row['q_cstar_a0']:.4f} q(c*,max)={row['q_cstar_amax']:.4f}")
    # Matched-mobility (D_a = D_dir = 1) barrierless separable check: even without
    # slow shell diffusion, singleton A={(0,0)} induces strong a-dependence when
    # shell return time to a=0 is comparable to 1/k_AB.
    p_flat = dict(c_max=24, a_max=55, mu_AS=0.0, mu_CA=0.0, sig_AS=0.0, sig_CA=0.0, sig_CS=0.0,
                  xi=None, lam_a=0.10, D_a=1.0, D_ord=0.0, D_dir=1.0, cat_alpha=0.0)
    flat_out = {"params": p_flat, "c_B": 20}
    for full_slice, A_name in ((True, "slice"), (False, "origin")):
        L_f, F_f, pi_f, nc_f, na_f, et_f = build_generator(p_flat, dc=1.0, orthogonal_only=True)
        st_f = np.arange(nc_f * na_f)
        A_f = (st_f < na_f) if full_slice else (st_f == 0)
        B_f = st_f >= (20 * na_f)
        rf = solve_tpt_masks(L_f, F_f, pi_f, nc_f, na_f, et_f, 1.0, A_f, B_f, compute_eigs=False)
        rf.pop("curves")
        I_idx = np.where(~(A_f | B_f))[0]
        B_idx = np.where(B_f)[0]
        qf = np.zeros(nc_f * na_f)
        qf[B_f] = 1.0
        qf[I_idx] = np.clip(
            spla.spsolve(L_f[I_idx, :][:, I_idx].tocsc(), -np.asarray(L_f[I_idx, :][:, B_idx].sum(axis=1)).ravel()),
            0.0, 1.0,
        )
        q2d_f = qf.reshape(nc_f, na_f)
        cs_f = int(rf["c_star"])
        flat_out[A_name] = {
            **lab_row(rf, p_flat),
            "J_2D": rf["J_2D"], "J_1D_eff": rf["J_1D_eff"],
            "G_q_eq": rf["G_q_eq"], "c_star": rf["c_star"],
            "q_c0_a0": float(q2d_f[0, 0]),
            "q_c0_a10": float(q2d_f[0, 10]),
            "q_c0_amax": float(q2d_f[0, -1]),
            "q_cstar_a0": float(q2d_f[cs_f, 0]),
            "q_cstar_a10": float(q2d_f[cs_f, 10]),
            "q_cstar_amax": float(q2d_f[cs_f, -1]),
        }
    sep_bdry["matched_mobility_barrierless"] = flat_out
    out["separable_boundary_check"] = sep_bdry

    # At the barrier of the marginal profile, a mean shell need not imply
    # a downhill change of the free energy at a=0 in a fixed-c slice.
    c_ref = reg_results["R1_thermo_adiabatic_2step"]["c_star"]
    r_ref = (3 * c_ref / (4 * math.pi)) ** (1/3)
    spread_ref = base["sig_CS"] - base["sig_AS"] - base["sig_CA"]
    out["R1_thin_shell_check"] = {
        "c_ref": c_ref, "r_ref": r_ref, "spread": spread_ref,
        "threshold": (base["xi"] / (1 - 2 * base["xi"] / r_ref)
                      * (abs(base["mu_AS"]) + 2 * base["sig_AS"] / r_ref)),
        "derivative": (-base["mu_AS"] + 2 * (base["sig_AS"] + spread_ref) / r_ref
                       - spread_ref / base["xi"]),
    }

    # Theorem 3 exact Rayleigh-Ritz inequality check (orthogonal-only)
    thm3 = {}
    for name, p in regimes_spec.items():
        L, F, pi, nc, na, et = build_generator(p, dc=1.0, orthogonal_only=True)
        Am = np.zeros(nc * na, dtype=bool); Am[:na] = True
        Bm = np.zeros(nc * na, dtype=bool)
        for i in range(52, nc): Bm[i * na:(i + 1) * na] = True
        r = solve_tpt_masks(L, F, pi, nc, na, et, 1.0, Am, Bm, compute_eigs=False, compute_tpt_time=False)
        thm3[name] = {"A": r["adiabaticity_A"], "violated": bool(r["adiabaticity_A"] > 1.0 + 1e-10)}
    out["theorem3_orthogonal"] = thm3
    print(f"\n[Thm3] Orthogonal Rayleigh-Ritz max A = {max(v['A'] for v in thm3.values()):.16f}, violated={any(v['violated'] for v in thm3.values())}")

    # -----------------------------------------------------------------------
    # 4. SUPERSATURATION SWEEP (S < S_A = exp(1.22))
    # -----------------------------------------------------------------------
    print("\n=== SUPERSATURATION SWEEP (S in [1.90, 3.05], S_A = 3.39) ===")
    S_grid = np.linspace(1.90, 3.05, 9)
    sweep_out = {}
    for label, p_base in [
        ("R0b_nonwetting", regimes_spec["R0b_nonwetting_1step"]),
        ("R1_wetting_adiabatic", regimes_spec["R1_thermo_adiabatic_2step"]),
        ("R2a_wetting_slow_shell", regimes_spec["R2a_dynamic_slow_shell"]),
    ]:
        rows = []
        for S in S_grid:
            p = dict(p_base, c_max=65, a_max=85, mu_AS=math.log(S) - p_base["mu_CA"])
            L, F, pi, nc, na, et = build_generator(p, dc=1.0, orthogonal_only=False)
            Am = np.zeros(nc * na, dtype=bool); Am[0] = True
            Bm = np.zeros(nc * na, dtype=bool)
            for i in range(52, nc): Bm[i * na:(i + 1) * na] = True
            r = solve_tpt_masks(L, F, pi, nc, na, et, 1.0, Am, Bm, compute_eigs=False, compute_tpt_time=False)
            rows.append({
                "S": float(S), "lnS": math.log(S), "inv_lnS2": 1.0 / (math.log(S) ** 2),
                "mu_AS": p["mu_AS"], "ln_kAB": math.log(max(r["k_AB"], 1e-300)),
                "ln_k_bare": math.log(max(r["k_bare"], 1e-300)),
                "dF_star_eff": r["dF_star_eff"], "c_star": r["c_star"], "c_B": 52,
                "at_last_slice": r["c_star"] == 51., "c_TS": r["c_TS"], "a_TS": r["a_TS"],
                "a_eq_star": r["a_eq_star"], "E_th": r["E_th"], "A": r["adiabaticity_A"],
                "eta_q": r["eta_q"], "L_dyn": r["L_dyn"], "p_edge_amax": r["p_edge_amax"],
            })
        x = np.array([row["inv_lnS2"] for row in rows])
        y = np.array([row["ln_kAB"] for row in rows])
        yb = np.array([row["ln_k_bare"] for row in rows])
        lin = np.polyfit(x, y, 1)
        quad = np.polyfit(x, y, 2)
        lin_b = np.polyfit(x, yb, 1)
        quad_b = np.polyfit(x, yb, 2)
        rmse = float(np.sqrt(np.mean((y - np.polyval(lin, x)) ** 2)))
        lnS = np.array([row["lnS"] for row in rows])
        dn_obs = np.gradient(y, lnS)
        dn_bare = np.gradient(yb, lnS)
        for k, row in enumerate(rows):
            row["dn_obs"] = float(dn_obs[k])
            row["dn_bare"] = float(dn_bare[k])
        sweep_out[label] = {
            "rows": rows, "lin_slope_b": float(-lin[0]), "quad_coeff": float(quad[0]),
            "bare_quad_coeff": float(quad_b[0]), "lin_rmse": rmse,
        }
        print(f"  {label:24s}: b={-lin[0]:.3f}, quad={quad[0]:.4f} (bare {quad_b[0]:.4f}), rmse={rmse:.4f}, a_TS=[{rows[0]['a_TS']:.2f}->{rows[-1]['a_TS']:.2f}], max_pEdge={max(r['p_edge_amax'] for r in rows):.1e}, dn_obs/bare(S=2.48)={dn_obs[4]/dn_bare[4]:.3f}")
    out["supersaturation_sweep"] = sweep_out

    # -----------------------------------------------------------------------
    # 5. GRID / BOUNDARY / CONTINUUM REFINEMENT CONVERGENCE (R2a)
    # -----------------------------------------------------------------------
    print("\n=== CONVERGENCE TABLE (R2a_dynamic_slow_shell) ===")
    conv = []
    for c_max, a_max, c_B, dc in [
        (45, 55, 38, 1.0),
        (60, 70, 52, 1.0),
        (75, 85, 64, 1.0),
        (60, 70, 52, 0.5),
    ]:
        p = dict(regimes_spec["R2a_dynamic_slow_shell"], c_max=c_max, a_max=a_max)
        L, F, pi, nc, na, et = build_generator(p, dc=dc, orthogonal_only=False)
        Am = np.zeros(nc * na, dtype=bool); Am[0] = True
        Bm = np.zeros(nc * na, dtype=bool)
        i_B = int(round(c_B / dc))
        for i in range(i_B, nc): Bm[i * na:(i + 1) * na] = True
        r = solve_tpt_masks(L, F, pi, nc, na, et, dc, Am, Bm, compute_eigs=(dc == 1.0 and c_max <= 60), compute_tpt_time=True)
        row = {
            "c_max": c_max, "a_max": a_max, "c_B": c_B, "dc": dc, "n_states": nc * na,
            "ln_kAB": math.log(max(r["k_AB"], 1e-300)), "A": r["adiabaticity_A"],
            "R_seq": r["R_seq"], "eta_q": r["eta_q"], "da_TPE": r["mean_da_tpe"],
            "L_dyn": r["L_dyn"], "tpt_cv": r["tpt_cv"], "a_TS": r["a_TS"],
            "res_q": r["res_q"], "bdry_err": r["J_2D_bdry_rel_err"], "p_edge_amax": r["p_edge_amax"],
        }
        conv.append(row)
        print(f"  ({c_max},{a_max},cB={c_B},dc={dc}) N={nc*na:5d}: ln_k={row['ln_kAB']:.4f} A={row['A']:.4f} R_seq={row['R_seq']:.4f} eta_q={row['eta_q']:.4f} da_TPE={row['da_TPE']:.3f} L_dyn={row['L_dyn']:.3f} tptCV={row['tpt_cv']:.4f} bdry={row['bdry_err']:.1e} pEdge={row['p_edge_amax']:.1e}")
    out["convergence"] = conv

    # -----------------------------------------------------------------------
    # 6. Model calculations with published central fit values
    #    (a) Bulutoglu et al. 2022 (PMC9802385) Table 1 + Table 2 — NaCl 15 vs 18 mol/kg
    #    (b) Salvalaglio et al. 2015 (PMC4291617) Table 1 — Urea in water S2 (300 K) & S3 (273 K)
    # -----------------------------------------------------------------------
    kBT_298 = 1.380649e-23 * 298.15
    NA = 6.02214076e23
    v0_ion = 0.024e-27  # JC NaCl volume, 0.024 nm^3 per ion
    nacl_out = {}
    for label, dmu_CS_kJ, sig_CS_mJ, dmu_AS_kJ, sig_AS_mJ, sig_CA_mJ, xi_nm in [
        ("m15_molkg", 3.03, 60.05, -0.63, -3.2, 50.0, 0.079),
        ("m18_molkg", 5.90, 98.40, +3.50, 103.0, 167.0, 0.420),
    ]:
        mu_cs = (dmu_CS_kJ * 1e3 / NA) / kBT_298
        mu_as = (dmu_AS_kJ * 1e3 / NA) / kBT_298
        mu_ca = mu_cs - mu_as
        s_cs = (sig_CS_mJ * 1e-3) * (v0_ion ** (2.0 / 3.0)) / kBT_298
        s_as = (sig_AS_mJ * 1e-3) * (v0_ion ** (2.0 / 3.0)) / kBT_298
        s_ca = (sig_CA_mJ * 1e-3) * (v0_ion ** (2.0 / 3.0)) / kBT_298
        xi_r = (xi_nm * 1e-9) / (v0_ion ** (1.0 / 3.0))
        spread_mJ = sig_CS_mJ - sig_AS_mJ - sig_CA_mJ
        # Evaluate wetting threshold at c = 33 (Table 1 N*_CS for m=15) and c = 20 (for m=18)
        c_ref = 33.0 if label == "m15_molkg" else 20.0
        r_ref = (3.0 * v0_ion * c_ref / (4.0 * math.pi)) ** (1.0 / 3.0)
        xi_m = xi_nm * 1e-9
        dmu_as_vol = (dmu_AS_kJ * 1e3 / NA) / v0_ion
        S_crit_mJ = None
        if dmu_as_vol < 0 and r_ref > 2.0 * xi_m:
            S_crit_mJ = 1e3 * (xi_m / (1.0 - 2.0 * xi_m / r_ref)) * (abs(dmu_as_vol) + 2.0 * sig_AS_mJ * 1e-3 / r_ref)
        # The kinetic coefficients are scenarios, not fitted NaCl mobilities.
        p_nacl = dict(c_max=55, a_max=80, mu_AS=mu_as, mu_CA=mu_ca,
                      sig_AS=s_as, sig_CA=s_ca, sig_CS=s_cs, xi=xi_r,
                      v0=1.0, D_a=1.0, D_ord=1.0, D_dir=0.2, size_scaled_D=True)
        rn, profile = solve_control(p_nacl, 48, full_slice=False, eigs=True)
        sens = {}
        sens_slice = {}
        for tag, da, dd in [("fast_shell", 10.0, 0.2), ("matched", 1.0, 0.2),
                            ("slow_shell", 0.2, 0.05)]:
            ps = dict(p_nacl, D_a=da, D_dir=dd)
            rs = rn if tag == "matched" else solve_control(ps, 48, full_slice=False)[0]
            sens[tag] = lab_row(rs, ps)
            rs_sl = solve_control(ps, 48, full_slice=True)[0]
            sens_slice[tag] = lab_row(rs_sl, ps)

        # Hold all other parameters, masks and grid spacing fixed. Record
        # endpoints separately from interior extrema on the c=0 slice.
        cutoffs = [nacl_cutoff_row(rn, profile, p_nacl)]
        for a_max in (120, 140, 160):
            pc = dict(p_nacl, a_max=a_max)
            rc, prof = solve_control(pc, 48, full_slice=False)
            cutoffs.append(nacl_cutoff_row(rc, prof, pc))

        # The solver switches off the core/shell interaction at c=0.
        # In the reduced length unit v0^(1/3), F(0,a) = -mu_as*a + b*a^(2/3).
        b = (36.0 * math.pi) ** (1.0 / 3.0) * s_as
        stationary = (2.0 * b / (3.0 * mu_as)) ** 3
        nacl_out[label] = {
            "inputs": {"T_K": 298.15, "v0_nm3_per_ion": 0.024,
                       "dmu_CS_kJ_mol_ion": dmu_CS_kJ, "dmu_AS_kJ_mol_ion": dmu_AS_kJ,
                       "sig_CS_mJ_m2": sig_CS_mJ, "sig_AS_mJ_m2": sig_AS_mJ,
                       "sig_CA_mJ_m2": sig_CA_mJ, "xi_nm": xi_nm, "c_ref": c_ref},
            "mu_AS": mu_as, "mu_CA": mu_ca, "mu_CS": mu_cs,
            "spread_mJ_m2": spread_mJ, "S_crit_mJ_m2_at_Nstar": S_crit_mJ,
            "r_star_nm": 1e9 * r_ref,
            "bulk_amorphous_unstable": bool(dmu_AS_kJ < 0),
            "params_matched": p_nacl, "c_B": 48, "A_set": "origin",
            "c0_coefficient_b": b, "c0_stationary_a": stationary,
            "c0_stationary_type": "maximum" if b > 0 else "minimum",
            "c0_F_at_1": float(profile[1]),
            "master_eq_matched": rn,
            **class_record(rn, mu_as),
            "mobility_sensitivity": sens,
            "mobility_sensitivity_slice": sens_slice,
            "matched_cutoff_scan": cutoffs,
        }
        print(f"\n[NaCl {label}] spread={spread_mJ:.2f} S_crit={S_crit_mJ} mJ/m2, "
              f"c=0 stationary a={stationary:.4f}, negative mu_AS={mu_as < 0}")
        for tag, row in sens.items():
            print(f"  {tag:12s} A={row['A']:.4f} eta={row['eta_q']:.4f} "
                  f"da={row['da_TPE']:.3f} L={row['L_dyn']:.4f} KL={row['mean_kl_tpe']:.4f} "
                  f"raw={row['class']} {row['R2_conditions_met']}")
        for row in cutoffs:
            print(f"  a_max={row['a_max']:3d} drop={row['c0_peak_to_end']:.4f} "
                  f"historical={row['class']} two-sided basin={row['has_amorphous_basin']}")
    out["nacl_mapping"] = nacl_out

    # (b) Urea in water (PMC4291617 Table 1), ideal-solution approximation
    R_gas = 8.314462618e-3
    v0_urea = (60.06 / 1.32) * 1e-6 / NA
    alpha_3 = (36.0 * math.pi * v0_urea * v0_urea) ** (1.0 / 3.0)
    urea_out = {}
    for label, T, sp_kJ, x0, xstar, Nstar_paper in [
        ("S2_300K", 300.0, 14.3, 0.086, 0.056, 653),
        ("S3_273K", 273.0, 20.43, 0.086, 0.041, 552),
    ]:
        S_act = x0 / xstar
        lnS = math.log(S_act)
        sig_eff_dim = sp_kJ / (R_gas * T)
        N_star_cnt = (2.0 * sig_eff_dim / (3.0 * lnS)) ** 3
        dF_star_cnt = (4.0 / 27.0) * (sig_eff_dim ** 3) / (lnS ** 2)
        gamma_mJ = 1e3 * (sp_kJ * 1e3 / NA) / alpha_3
        r_star_nm = 1e9 * (3.0 * v0_urea * N_star_cnt / (4.0 * math.pi)) ** (1.0 / 3.0)
        # Reweighted S = 2.5 (Fig. 6 of PMC4291617 / Fig. 17 of Sosso 2016)
        N_star_25 = (2.0 * sig_eff_dim / (3.0 * math.log(2.5))) ** 3
        dF_star_25 = (4.0 / 27.0) * (sig_eff_dim ** 3) / (math.log(2.5) ** 2)
        r_star_25_nm = 1e9 * (3.0 * v0_urea * N_star_25 / (4.0 * math.pi)) ** (1.0 / 3.0)
        # Local thin-shell test at a reference radius with assumed parameters.
        preds = []
        for S_A in [3.0, 4.0, 6.0]:
            for spread_ratio in [0.15, 0.35, 0.55]:
                xi_u = 0.35e-9
                spread_u = spread_ratio * gamma_mJ * 1e-3
                sig_as_u = 0.25 * gamma_mJ * 1e-3
                dmu_as_u = R_gas * T * math.log(2.5 / S_A)
                dmu_as_vol = (dmu_as_u * 1e3 / NA) / v0_urea
                r_m = r_star_25_nm * 1e-9
                S_crit_ratio = (xi_u / (1.0 - 2.0 * xi_u / r_m)) * (abs(dmu_as_vol) + 2.0 * sig_as_u / r_m) / (gamma_mJ * 1e-3)
                dFda = v0_urea * (-dmu_as_vol + 2.0 * (sig_as_u + spread_u) / r_m
                                  - spread_u / xi_u) / (1.380649e-23 * T)
                preds.append({
                    "S_A": S_A, "spread_over_gamma": spread_ratio,
                    "S_crit_over_gamma": S_crit_ratio, "xi_nm": xi_u * 1e9,
                    "sig_AS_over_gamma": 0.25, "dFda_at_zero_kBT": dFda,
                    "downhill_at_zero": bool(dFda < 0),
                })
        urea_out[label] = {
            "T_K": T, "v0_m3": v0_urea, "x0": x0, "x_star": xstar, "S_actual": S_act,
            "sigma_prime_kJ_mol": sp_kJ, "sigma_prime_kBT": sig_eff_dim,
            "gamma_eff_mJ_m2": gamma_mJ, "N_star_paper_Table1": Nstar_paper,
            "N_star_CNT_macroscopic": N_star_cnt, "dF_star_CNT_macroscopic": dF_star_cnt,
            "r_star_nm": r_star_nm, "N_star_at_S2p5": N_star_25, "dF_star_at_S2p5": dF_star_25,
            "r_star_at_S2p5_nm": r_star_25_nm, "wetting_predictions_S2p5": preds,
        }
        print(f"[Urea {label}] S={S_act:.3f}: N*_CNT={N_star_cnt:.1f} vs Table1={Nstar_paper}, dF*={dF_star_cnt:.1f} kBT | at S=2.5: N*={N_star_25:.1f}, dF*={dF_star_25:.1f} kBT, gamma={gamma_mJ:.2f} mJ/m2")
    out["urea_mapping"] = urea_out

    # -----------------------------------------------------------------------
    # 7. Illustrative barrier gaps. Record original grids and mark points
    # outside the intended range or at a truncated c maximum.
    poly_rows = []
    for S in np.linspace(1.45, 2.50, 8):
        mu_as_p = math.log(S) - 0.90
        def dF_star_poly(mu_ca_p, sig_ca_p, sig_cs_p):
            c_arr = np.arange(0, 180, dtype=float)
            a_arr = np.arange(0, 60, dtype=float)
            fe = []
            for cc in c_arr:
                vals = np.array([composite_dF(cc, aa, mu_as_p, mu_ca_p, 0.22, sig_ca_p, sig_cs_p, 0.45) for aa in a_arr])
                m = vals.min()
                fe.append(m - math.log(np.sum(np.exp(-(vals - m)))))
            fe = np.array(fe); fe -= fe[0]
            return float(np.max(fe)), int(np.argmax(fe))
        F_I, ic_I = dF_star_poly(0.95, 0.40, 0.88)
        F_II, ic_II = dF_star_poly(0.87, 0.20, 0.98)
        # Bare CNT barriers (a=0)
        bare_I = [composite_dF(cc, 0.0, mu_as_p, 0.95, 0.22, 0.40, 0.88, 0.45) for cc in range(180)]
        bare_II = [composite_dF(cc, 0.0, mu_as_p, 0.87, 0.22, 0.20, 0.98, 0.45) for cc in range(180)]
        F_I_b, F_II_b = float(max(bare_I)), float(max(bare_II))
        peaks = [ic_I, ic_II, int(np.argmax(bare_I)), int(np.argmax(bare_II))]
        poly_rows.append({"S": float(S), "mu_AS": mu_as_p, "peak_indices": peaks,
                          "unstable_interior": bool(mu_as_p < 0 and min(peaks) > 0 and max(peaks) < 179),
                          "dF_I": F_I, "dF_II": F_II, "dF_II_minus_I": F_II - F_I,
                          "bare_dF_I": F_I_b, "bare_dF_II": F_II_b, "bare_II_minus_I": F_II_b - F_I_b})
    out["polymorph_inversion"] = poly_rows
    print("\n[Polymorph] II-I barrier diff (wetting vs bare CNT):")
    for pr in poly_rows:
        print(f"  S={pr['S']:.2f}: wetting(II-I)={pr['dF_II_minus_I']:+.2f} kBT | bare(II-I)={pr['bare_II_minus_I']:+.2f} kBT")

    # Save 2D FES & committor fields for R0a, R0b, R1, R2a (compact float32)
    npz_d = {}
    for kname in ["R0a_fake_2step_separable", "R0b_nonwetting_1step", "R1_thermo_adiabatic_2step", "R2a_dynamic_slow_shell", "R3_metastable_ripening"]:
        pk = regimes_spec[kname]
        Lk, Fk, pik, nck, nak, etk = build_generator(pk, dc=1.0, orthogonal_only=False)
        Amk = np.zeros(nck * nak, dtype=bool)
        if kname.startswith("R0a"): Amk[:nak] = True
        else: Amk[0] = True
        Bmk = np.zeros(nck * nak, dtype=bool)
        for ii in range(52, nck): Bmk[ii * nak:(ii + 1) * nak] = True
        I_idx = np.where(~(Amk | Bmk))[0]
        B_idx = np.where(Bmk)[0]
        qk = np.zeros(nck * nak); qk[Bmk] = 1.0
        qk[I_idx] = np.clip(spla.spsolve(Lk[I_idx, :][:, I_idx].tocsc(), -np.asarray(Lk[I_idx, :][:, B_idx].sum(axis=1)).ravel()), 0, 1)
        npz_d[kname + "_F"] = (Fk - Fk[0, 0]).astype(np.float32)
        npz_d[kname + "_q"] = qk.reshape(nck, nak).astype(np.float32)
    np.savez_compressed(os.path.join(DATA_DIR, "master_eq_fields.npz"), **npz_d)
    with open(os.path.join(DATA_DIR, "master_eq_results.json"), "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nSaved {DATA_DIR}/master_eq_results.json")


if __name__ == "__main__":
    run_all()
