"""Self-consistent 4-flavor-valence + 1-flavor-doped Hartree solver, direct 2D BZ Cooper-bubble
LGE (no pair-FS linearization), and finite-Q pair-momentum (FFLO/PDW) scanner.
"""
from __future__ import annotations

import numpy as np
from swmc_model import (
    D_INTERLAYER,
    EPS0_E_OVER_V_PER_NM,
    G_PHONON_MONO,
    KB_MEV,
    NE_UNIT,
    SWMcParams,
    build_hamiltonian_batch,
    eig_and_geometry,
    linear_layer_potentials,
)
from gap_solver import c3_unitary


def hartree_qm_sc(
    n: int,
    n_e_1e12: float,
    d_ext_v_per_nm: float,
    eps_r: float = 4.0,
    tau: int = -1,
    params: SWMcParams = SWMcParams(),
    k_max: float = 0.90,
    nk: int = 51,
    mix: float = 0.45,
    max_iter: int = 80,
    tol_ev: float = 1e-6,
    temp_k: float = 1.0,
    val_deg: float = 4.0,
    u_init: np.ndarray | None = None,
) -> dict:
    """Self-consistent layer-resolved Hartree potential for single-flavor (QM) doped RMG.

    Uses exact C3 symmetry (evaluates ONLY the theta in [0, 2pi/3) wedge, 3x speedup!)
    and Anderson/DIIS acceleration (3-5x fewer iterations!).
    1 active flavor holds net excess density n_e; (val_deg - 1) neutral flavors sit at
    charge neutrality (filling bottom n bands and polarizing under u_l to screen D).
    Sign convention: D > 0 -> u_0 > u_{n-1} (matching linear_layer_potentials with V_z > 0).
    """
    n_e = n_e_1e12 * NE_UNIT
    pref_ext = D_INTERLAYER / eps_r  # eV per (V/nm)
    e_over_eps0 = 1.0 / EPS0_E_OVER_V_PER_NM  # 18.095128 V * nm
    kbt = max(temp_k, 0.5) * KB_MEV * 1e-3

    # Exact C3-symmetric polar disk grid on wedge theta in [0, 2pi/3)!
    # Matches Cartesian resolution dk = 2*k_max/(nk-1) with ~3x fewer points!
    n_r = max(14, (nk + 1) // 2)
    dr = k_max / n_r
    rs = (np.arange(n_r, dtype=np.float64) + 0.5) * dr
    n_th_w = 12  # 36 angles total (exact C3); more than enough for smooth layer densities
    dth = (2.0 * np.pi / 3.0) / n_th_w
    ths = (np.arange(n_th_w, dtype=np.float64) + 0.5) * dth
    RR, TH = np.meshgrid(rs, ths, indexing="ij")
    kx_v = (RR * np.cos(TH)).reshape(-1)
    ky_v = (RR * np.sin(TH)).reshape(-1)
    # Factor of 3 for C3 wedge!
    weight_arr = (3.0 * RR * dr * dth / (4.0 * np.pi * np.pi)).reshape(-1)
    n_neutral_k = n * float(np.sum(weight_arr))

    # Neutral reference layer density at u=0 (single flavor)
    H0 = build_hamiltonian_batch(n, kx_v, ky_v, np.zeros(n), tau=tau, params=params)
    _, ev0 = np.linalg.eigh(H0)
    psi2_0 = np.abs(ev0[:, 0::2, :n]) ** 2 + np.abs(ev0[:, 1::2, :n]) ** 2
    layer_ref_1 = np.einsum("k,klm->l", weight_arr, psi2_0)

    if u_init is not None:
        u = np.array(u_init, dtype=np.float64)
        u -= np.mean(u)
    else:
        u = linear_layer_potentials(n, pref_ext * d_ext_v_per_nm / (1.0 + 0.12 * n))

    def fermi(x):
        return 1.0 / (1.0 + np.exp(np.clip(x / kbt, -200.0, 200.0)))

    def solve_mu(evals, target_ne):
        lo = float(np.min(evals[:, n - 1])) - 0.08
        hi = float(np.max(evals[:, min(n + 2, 2 * n - 1)])) + 0.08
        for _ in range(44):
            mid = 0.5 * (lo + hi)
            occ = float(np.sum(weight_arr[:, None] * fermi(evals - mid))) - n_neutral_k
            if occ < target_ne:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def fixed_point_map(u_in: np.ndarray):
        H = build_hamiltonian_batch(n, kx_v, ky_v, u_in, tau=tau, params=params)
        evals, evecs = np.linalg.eigh(H)
        psi2_l = np.abs(evecs[:, 0::2, :]) ** 2 + np.abs(evecs[:, 1::2, :]) ** 2
        mu_ = solve_mu(evals, n_e)
        f_act = fermi(evals - mu_) * weight_arr[:, None]
        dn_act = np.einsum("km,klm->l", f_act, psi2_l) - layer_ref_1
        if val_deg > 1.0:
            mu0_ = solve_mu(evals, 0.0)
            f_neut = fermi(evals - mu0_) * weight_arr[:, None]
            dn_neut = (val_deg - 1.0) * (np.einsum("km,klm->l", f_neut, psi2_l) - layer_ref_1)
        else:
            dn_neut = 0.0
        dn_l = dn_act + dn_neut
        dn_l -= (np.sum(dn_l) - n_e) / n
        cum_dn = np.cumsum(dn_l[:-1]) - 0.5 * n_e
        F_gap = d_ext_v_per_nm + e_over_eps0 * cum_dn
        u_out = np.zeros(n, dtype=np.float64)
        u_out[1:] = -pref_ext * np.cumsum(F_gap)
        u_out -= np.mean(u_out)
        return u_out, dn_l, mu_, evals

    converged = False
    err = np.inf
    mu = 0.0
    val_top = -np.inf
    cond_bot = np.inf
    c2_bot = np.inf
    dn_layer = np.zeros(n, dtype=np.float64)

    # Anderson acceleration (m = 4) for fast convergence even in strongly screening thick stacks!
    m_aa = 4
    hist_u = []
    hist_f = []
    for it in range(max_iter):
        u_new, dn_layer, mu, evals = fixed_point_map(u)
        res = u_new - u
        err = float(np.max(np.abs(res)))
        val_top = float(np.max(evals[:, n - 1]))
        cond_bot = float(np.min(evals[:, n]))
        c2_bot = float(np.min(evals[:, n + 1])) if n + 1 < 2 * n else np.inf
        if err < tol_ev:
            u = u_new
            converged = True
            break
        hist_u.append(u.copy())
        hist_f.append(res.copy())
        if len(hist_u) > m_aa + 1:
            hist_u.pop(0)
            hist_f.pop(0)
        if len(hist_u) >= 2:
            # Solve min || dF c ||_2 using Tikhonov-regularized least squares
            k_aa = len(hist_u) - 1
            dF = np.column_stack([hist_f[j + 1] - hist_f[j] for j in range(k_aa)])
            dU = np.column_stack([hist_u[j + 1] - hist_u[j] for j in range(k_aa)])
            reg = 1e-12 * max(float(np.sum(dF * dF)), 1e-12)
            A = dF.T @ dF + reg * np.eye(k_aa)
            b = dF.T @ hist_f[-1]
            try:
                gam = np.linalg.solve(A, b)
                u_aa = (hist_u[-1] - dU @ gam) + mix * (hist_f[-1] - dF @ gam)
                # Guard against overshoot
                if np.max(np.abs(u_aa - u)) < 0.15:
                    u = u_aa - np.mean(u_aa)
                else:
                    u = u + 0.2 * res
            except np.linalg.LinAlgError:
                u = u + 0.2 * res
        else:
            u = u + min(mix, 0.3) * res

    semimetal = bool(mu < val_top + 2e-4) or bool(val_top > cond_bot - 1e-4)
    c2_occupied = bool(mu > c2_bot - 2e-4)
    return {
        "u": u,
        "dn_layer": dn_layer,
        "mu": float(mu),
        "err": err,
        "converged": converged,
        "iters": it + 1,
        "val_top": val_top,
        "cond_bot": cond_bot,
        "gap_mev": float((cond_bot - val_top) * 1e3),
        "E_F_mev": float((mu - cond_bot) * 1e3),
        "semimetal": semimetal,
        "c2_occupied": c2_occupied,
        "vz_eff_mev": float((u[0] - u[-1]) / max(n - 1, 1) * 1e3),
        "u_outer_mev": float((u[0] - u[-1]) * 1e3),
        "u_drop_surface_mev": float((u[0] - u[1]) * 1e3) if n >= 2 else 0.0,
        "u_drop_bulk_mev": float((u[n // 2 - 1] - u[n // 2]) * 1e3) if n >= 2 else 0.0,
        "eps_r": float(eps_r),
        "val_deg": float(val_deg),
    }


def _c3_cartesian_shell(
    n: int,
    u_layers: np.ndarray,
    mu: float,
    cutoff_ev: float,
    Qx: float = 0.0,
    Qy: float = 0.0,
    k_max: float = 0.65,
    nk: int = 85,
    tau: int = -1,
    params: SWMcParams = SWMcParams(),
    band_idx: int | None = None,
    max_pts_sec: int = 450,
    temp_k: float = 0.05,
) -> dict:
    """Build a 2D active-shell k-grid keeping points where |E(k+Q/2)-mu| < cutoff_ev OR |E(-k+Q/2)-mu| < cutoff_ev.
    For Q = 0, enforces exact C3 orbit structure by building on a triangular/C3-symmetric point cloud
    (exact 1/3 wedge rotated by +-2pi/3) so C3 irreps m = 0, +1, -1 decouple to machine precision!
    """
    if band_idx is None:
        band_idx = n
    # Exact C3-symmetric polar-ring grid (uniform area weight r dr dtheta with 3*n_w angles per ring)
    n_r = max(40, nk // 2)
    n_w = 18  # 54 angles total, exact C3 + exact inversion (n_w even)
    dr = k_max / n_r
    rs = (np.arange(n_r, dtype=np.float64) + 0.5) * dr
    dth = 2.0 * np.pi / (3 * n_w)
    th0 = np.arange(n_w, dtype=np.float64) * dth  # [0, 2pi/3)
    RR, TH0 = np.meshgrid(rs, th0, indexing="ij")
    kx0 = (RR * np.cos(TH0)).reshape(-1)
    ky0 = (RR * np.sin(TH0)).reshape(-1)
    wt0 = (RR * dr * dth / (4.0 * np.pi * np.pi)).reshape(-1)

    def rot(x, y, s):
        a = s * 2.0 * np.pi / 3.0
        c, sn = np.cos(a), np.sin(a)
        return c * x - sn * y, sn * x + c * y

    kx_all = np.concatenate([rot(kx0, ky0, s)[0] for s in range(3)])
    ky_all = np.concatenate([rot(kx0, ky0, s)[1] for s in range(3)])
    wt_all = np.concatenate([wt0, wt0, wt0])
    M0 = len(kx0)

    # Evaluate E(k+Q/2) and E(-k+Q/2)
    gp = eig_and_geometry(n, kx_all + 0.5 * Qx, ky_all + 0.5 * Qy, u_layers, band_idx=band_idx, tau=tau, params=params)
    gm = eig_and_geometry(n, -kx_all + 0.5 * Qx, -ky_all + 0.5 * Qy, u_layers, band_idx=band_idx, tau=tau, params=params)
    xip = gp["E"] - mu
    xim = gm["E"] - mu
    t_ev = max(temp_k, 1e-3) * KB_MEV * 1e-3
    # Exact Matsubara-summed finite-T Cooper susceptibility:
    # chi = [tanh(xi1/(2T)) + tanh(xi2/(2T))] / (2*(xi1 + xi2))
    # Smooth limit when |xi1 + xi2| -> 0: 1 / (4 T cosh^2(xi1/(2T)))
    s_xi = xip + xim
    tp = np.tanh(np.clip(xip / (2.0 * t_ev), -40.0, 40.0))
    tm = np.tanh(np.clip(xim / (2.0 * t_ev), -40.0, 40.0))
    cp = np.cosh(np.clip(xip / (2.0 * t_ev), -40.0, 40.0))
    small = np.abs(s_xi) < 1e-9
    chi = np.where(small, 1.0 / (4.0 * t_ev * cp * cp), (tp + tm) / np.where(small, 1.0, 2.0 * s_xi))
    # Soft energy cutoff |xi_avg| < cutoff_ev
    xi_avg = 0.5 * (np.abs(xip) + np.abs(xim))
    mask_cut = xi_avg <= cutoff_ev
    chi = np.where(mask_cut, np.maximum(chi, 0.0), 0.0)

    if Qx == 0.0 and Qy == 0.0:
        # Keep only active C3 orbits (if ANY of 3 copies is active)
        act_sec = mask_cut[:M0] | mask_cut[M0:2 * M0] | mask_cut[2 * M0:]
        idx_a = np.where(act_sec)[0]
        # Downsample if huge
        if len(idx_a) > max_pts_sec:
            # Keep highest chi * wt points!
            score = chi[idx_a] * wt0[idx_a]
            idx_a = idx_a[np.argsort(score)[-max_pts_sec:]]
        # Build exact C3 indices and inversion map!
        # Wait: for Q=0, check inversion of (r, th0): -k is at (r, th0 + pi) = R^s(r, th0')!
        idx_full = np.concatenate([idx_a, idx_a + M0, idx_a + 2 * M0])
        return {
            "kx": kx_all[idx_full], "ky": ky_all[idx_full],
            "wt": wt_all[idx_full], "chi": chi[idx_full],
            "up": gp["u"][idx_full], "um": gm["u"][idx_full],
            "M_sec": len(idx_a), "N_k": 3 * len(idx_a),
            "Q": (0.0, 0.0),
        }
    else:
        # Keep top points sorted by chi * wt
        idx_a = np.where(mask_cut & (chi * wt_all > 1e-10))[0]
        max_total = 3 * max_pts_sec
        if len(idx_a) > max_total:
            score = chi[idx_a] * wt_all[idx_a]
            idx_a = idx_a[np.argsort(score)[-max_total:]]
        # Guarantee inversion closure of k <-> -k! (exact grid has -k at known index)
        # Re-evaluate symmetrically on pairs (k, -k) by keeping both kx,ky and -kx,-ky!
        kx_p = kx_all[idx_a]
        ky_p = ky_all[idx_a]
        wt_p = wt_all[idx_a]
        # Combine k and -k with half weight each so the set is strictly inversion-closed!
        kx_c = np.concatenate([kx_p, -kx_p])
        ky_c = np.concatenate([ky_p, -ky_p])
        wt_c = 0.5 * np.concatenate([wt_p, wt_p])
        gp2 = eig_and_geometry(n, kx_c + 0.5 * Qx, ky_c + 0.5 * Qy, u_layers, band_idx=band_idx, tau=tau, params=params)
        gm2 = eig_and_geometry(n, -kx_c + 0.5 * Qx, -ky_c + 0.5 * Qy, u_layers, band_idx=band_idx, tau=tau, params=params)
        x1 = gp2["E"] - mu
        x2 = gm2["E"] - mu
        sx = x1 + x2
        t1 = np.tanh(np.clip(x1 / (2.0 * t_ev), -40.0, 40.0))
        t2 = np.tanh(np.clip(x2 / (2.0 * t_ev), -40.0, 40.0))
        c1 = np.cosh(np.clip(x1 / (2.0 * t_ev), -40.0, 40.0))
        sm = np.abs(sx) < 1e-9
        chi2 = np.where(sm, 1.0 / (4.0 * t_ev * c1 * c1), (t1 + t2) / np.where(sm, 1.0, 2.0 * sx))
        chi2 = np.where(0.5 * (np.abs(x1) + np.abs(x2)) <= cutoff_ev, np.maximum(chi2, 0.0), 0.0)
        return {
            "kx": kx_c, "ky": ky_c, "wt": wt_c, "chi": chi2,
            "up": gp2["u"], "um": gm2["u"],
            "n_half": len(kx_p), "N_k": len(kx_c),
            "Q": (float(Qx), float(Qy)),
        }


def solve_static_2d_bz_lge(
    n: int,
    u_layers: np.ndarray,
    mu: float,
    g_ev_nm2: float = G_PHONON_MONO,
    cutoff_ev: float = 0.006,
    temp_k: float = 0.05,
    Qx: float = 0.0,
    Qy: float = 0.0,
    nk: int = 120,
    k_max: float = 0.65,
    tau: int = -1,
    params: SWMcParams = SWMcParams(),
    max_pts: int = 700,
) -> dict:
    """Direct 2D BZ static phonon LGE (NO pair-FS linearization!):
        Delta(k) = (1/A) sum_{k'} g * F_{k+Q/2, k'+Q/2} F_{-k+Q/2, -k'+Q/2} * chi_Q(k') * Delta(k')
    projected strictly onto the odd-parity subspace Delta(-k) = -Delta(k)!
    For Q = 0, also computes C3 irrep m = 0, +1, -1 decomposition of the leading eigenvectors!
    """
    # Use a uniform Cartesian grid on [-k_max, k_max]^2 strictly closed under k <-> -k!
    ks = np.linspace(-k_max, k_max, 2 * (nk // 2) + 1)  # odd so (0,0) and exact -k exist
    dk = ks[1] - ks[0]
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    kx = KX.reshape(-1)
    ky = KY.reshape(-1)
    wt = (dk * dk) / (4.0 * np.pi * np.pi)
    t_ev = max(temp_k, 1e-3) * KB_MEV * 1e-3

    # Evaluate E(k+Q/2) and E(-k+Q/2)
    # Note: for Q=0, evaluate once and invert by reversing flat array!
    if Qx == 0.0 and Qy == 0.0:
        H = build_hamiltonian_batch(n, kx, ky, u_layers, tau=tau, params=params)
        E_p = np.linalg.eigvalsh(H)[:, n]
        E_m = E_p[::-1]
    else:
        E_p = np.linalg.eigvalsh(build_hamiltonian_batch(n, kx + 0.5 * Qx, ky + 0.5 * Qy, u_layers, tau=tau, params=params))[:, n]
        E_m = np.linalg.eigvalsh(build_hamiltonian_batch(n, -kx + 0.5 * Qx, -ky + 0.5 * Qy, u_layers, tau=tau, params=params))[:, n]

    xip = E_p - mu
    xim = E_m - mu
    s_xi = xip + xim
    tp = np.tanh(np.clip(xip / (2.0 * t_ev), -40.0, 40.0))
    tm = np.tanh(np.clip(xim / (2.0 * t_ev), -40.0, 40.0))
    cp = np.cosh(np.clip(xip / (2.0 * t_ev), -40.0, 40.0))
    sm = np.abs(s_xi) < 1e-9
    chi = np.where(sm, 1.0 / (4.0 * t_ev * cp * cp), (tp + tm) / np.where(sm, 1.0, 2.0 * s_xi))
    active = (0.5 * (np.abs(xip) + np.abs(xim)) <= cutoff_ev) & (chi > 0)
    # Enforce inversion closure: if k is active, -k is active
    N_all = len(kx)
    active = active | active[::-1]
    idx = np.where(active)[0]
    if len(idx) == 0:
        return {"lambda_max": 0.0, "N_k": 0, "Q": (Qx, Qy)}

    # Keep only unique (k, -k) pairs with k lexicographically > 0 (exclude k=0 since Delta(0)=0 for odd parity!)
    half = N_all // 2
    idx_pos = idx[idx > half]
    if len(idx_pos) > max_pts:
        # Rank by chi at k and -k
        sc = chi[idx_pos] + chi[N_all - 1 - idx_pos]
        idx_pos = idx_pos[np.argsort(sc)[-max_pts:]]
    idx_neg = N_all - 1 - idx_pos
    M = len(idx_pos)
    idx_full = np.concatenate([idx_pos, idx_neg])
    kx_f, ky_f = kx[idx_full], ky[idx_full]
    chi_f = chi[idx_full]

    # Compute Bloch eigenvectors at k+Q/2 and -k+Q/2
    gp = eig_and_geometry(n, kx_f + 0.5 * Qx, ky_f + 0.5 * Qy, u_layers, tau=tau, params=params)
    gm = eig_and_geometry(n, -kx_f + 0.5 * Qx, -ky_f + 0.5 * Qy, u_layers, tau=tau, params=params)
    up, um = gp["u"], gm["u"]

    # Odd-parity basis: Delta(-k) = -Delta(k), so use orthonormal antisymmetric combinations
    # Let K_full[i, j] = g * wt * <up_i | up_j> <um_i | um_j>
    # Restricting to odd subspace: for i, j in 0..M-1:
    # K_odd[i, j] = g * wt * (K[i, j] - K[i, j+M])  (factor 2 from summing j and j+M cancels 1/sqrt(2)^2!)
    # Check: sum_{j=0}^{2M-1} K_{ij} d_j = sum_{j=0}^{M-1} (K_{ij} - K_{i,j+M}) d_j.
    # Also note for chi: odd-parity symmetric weight chi_odd = 0.5*(chi(k) + chi(-k))?
    # Wait: exact! Multiply by sqrt(chi_i) and notice chi_i = chi(k_i) = chi(-k_i) ONLY when Q=0?
    # No! For general Q, chi(k) = chi(-k) IDENTICALLY because xi_1(-k) = xi_2(k) and xi_2(-k) = xi_1(k),
    # and [tanh(x1/2T)+tanh(x2/2T)]/(2(x1+x2)) is EXACTLY symmetric in (x1, x2)!!
    Fp = np.conj(up[:M]) @ up.T  # (M, 2M)
    Fm = np.conj(um[:M]) @ um.T  # (M, 2M)
    K_half = g_ev_nm2 * wt * Fp * Fm
    K_odd = K_half[:, :M] - K_half[:, M:]
    sw = np.sqrt(chi_f[:M])
    Hm = (sw[:, None] * K_odd) * sw[None, :]
    Hm = 0.5 * (Hm + Hm.conj().T)
    evals, evecs = np.linalg.eigh(Hm)
    lam_max = float(evals[-1])
    # Extract angular harmonic weights & C3 eigenvalue for Q=0
    out = {
        "lambda_max": lam_max,
        "second_lambda": float(evals[-2]) if M > 1 else 0.0,
        "third_lambda": float(evals[-3]) if M > 2 else 0.0,
        "M_half": M,
        "Q": (float(Qx), float(Qy)),
        "sum_chi_wt": float(np.sum(chi_f) * wt),
    }
    if Qx == 0.0 and Qy == 0.0 and lam_max > 0:
        # Smooth outer-layer gauge to classify top 3 modes unambiguously into m=0, +1, -1!
        dom_sub = 0 if float(np.mean(np.abs(up[:, 0]) ** 2)) >= float(np.mean(np.abs(up[:, 2 * n - 1]) ** 2)) else 2 * n - 1
        dmin = float(np.min(np.abs(up[:, dom_sub])))
        if dmin > 1e-3:
            ph = up[:, dom_sub] / np.abs(up[:, dom_sub])
            ph_p, ph_m = ph[:M], ph[M:]
            # Delta_smooth = ph_p * ph_m * Delta_raw (Wait: check sign vs gap_solver.py:
            # u_smooth = u_raw / ph => Delta_smooth = ph_p * ph_m * Delta_raw!)
            gauge_conv = ph_p * ph_m
        else:
            gauge_conv = np.ones(M, dtype=np.complex128)
        th_p = np.arctan2(ky_f[:M], kx_f[:M])
        th_f = np.concatenate([th_p, np.arctan2(ky_f[M:], kx_f[M:])])
        top_modes = []
        for rank in range(min(3, M)):
            ev = evecs[:, -(rank + 1)]
            d_p = (K_odd @ (sw * ev)) * gauge_conv
            d_f = np.concatenate([d_p, -d_p])
            w_f = np.concatenate([chi_f[:M], chi_f[:M]])
            w_f = w_f / np.maximum(np.sum(w_f), 1e-15)
            nrm = np.sqrt(np.sum(w_f * np.abs(d_f) ** 2))
            dn = d_f / max(nrm, 1e-15)
            hw = {int(L): float(np.abs(np.sum(w_f * dn * np.exp(-1j * L * th_f))) ** 2) for L in (-5, -3, -1, 1, 3, 5)}
            # Sum by C3 irrep: m=0 (+-3), m=+1 (+1, -5), m=-1 (-1, +5)
            wm0 = hw[3] + hw[-3]
            wmp = hw[1] + hw[-5]
            wmm = hw[-1] + hw[5]
            mlab = max([(0, wm0), (1, wmp), (-1, wmm)], key=lambda x: x[1])[0]
            top_modes.append({"lambda": float(evals[-(rank + 1)]), "m_label": int(mlab), "harmonics": hw})
        out["top_modes"] = top_modes
        # Best per m among top 3 (rough; for full check also run exact C3 solver!)
        out["winner_m"] = top_modes[0]["m_label"]
        out["m0_in_top3"] = max([t["lambda"] for t in top_modes if t["m_label"] == 0], default=0.0)
        out["p_in_top3"] = max([t["lambda"] for t in top_modes if t["m_label"] in (1, -1)], default=0.0)
    return out


def scan_finite_q_lge(
    n: int,
    u_layers: np.ndarray,
    mu: float,
    g_ev_nm2: float = G_PHONON_MONO,
    cutoff_ev: float = 0.006,
    temp_k: float = 0.05,
    q_max: float = 0.14,
    nq_r: int = 7,
    tau: int = -1,
    params: SWMcParams = SWMcParams(),
    nk: int = 97,
    max_pts: int = 500,
) -> dict:
    """Scan finite center-of-mass pair momentum Q in a C3-fundamental wedge (0, pi/3, + x-axis)
    to test whether FFLO/PDW Q != 0 beats Q = 0 and whether it alters the dominant pairing channel.
    """
    r0 = solve_static_2d_bz_lge(n, u_layers, mu, g_ev_nm2=g_ev_nm2, cutoff_ev=cutoff_ev,
                                temp_k=temp_k, Qx=0.0, Qy=0.0, nk=nk, tau=tau, params=params, max_pts=max_pts)
    lam_q0 = r0["lambda_max"]
    rows = [{"Qx": 0.0, "Qy": 0.0, "Q_mag": 0.0, "lambda_max": lam_q0, "sum_chi_wt": r0.get("sum_chi_wt", 0.0)}]
    best = rows[0]
    # Sample along mirror line (theta=0, +x) and perpendicular/30 deg (theta=pi/6, pi/3)
    for th_deg in (0.0, 30.0, 60.0):
        th = np.deg2rad(th_deg)
        for qm in np.linspace(q_max / nq_r, q_max, nq_r):
            qx, qy = float(qm * np.cos(th)), float(qm * np.sin(th))
            rq = solve_static_2d_bz_lge(n, u_layers, mu, g_ev_nm2=g_ev_nm2, cutoff_ev=cutoff_ev,
                                        temp_k=temp_k, Qx=qx, Qy=qy, nk=nk, tau=tau, params=params, max_pts=max_pts)
            row = {"Qx": qx, "Qy": qy, "Q_mag": float(qm), "theta_deg": th_deg,
                   "lambda_max": rq["lambda_max"], "sum_chi_wt": rq.get("sum_chi_wt", 0.0)}
            rows.append(row)
            if rq["lambda_max"] > best["lambda_max"]:
                best = row
    return {
        "q0": r0,
        "best_Q": best,
        "ratio_bestQ_over_Q0": float(best["lambda_max"] / max(lam_q0, 1e-15)),
        "grid": rows,
    }
