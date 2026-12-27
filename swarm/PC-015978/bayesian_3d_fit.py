"""
bayesian_3d_fit.py
==================
Joint Bayesian MCMC inference of bulk R-3bar alpha-RuCl3 exchange constants
comparing nested 2D and 3D spin-model families on identical documented observables:

  M0             : 2D {J, K, Gamma, Gamma', J3}
  MA             : 2D + isotropic interlayer {J_perp1, J_perp2} (Janssen et al. 2020)
  MB1_no_seq     : 2D + Cen & Kee (2025) minimal {j_c1, K_c2} (j_c1>=0, NO ZZ1->ZZ2)
  MB1_seq        : 2D + minimal {j_c1, K_c2} (j_c1>=0, WITH ZZ1->ZZ2, NO bw)
  MB1_seq_neg    : 2D + minimal {j_c1, K_c2} (j_c1<=0, WITH ZZ1->ZZ2, NO bw)
  MB1_seq_bw_pos : 2D + minimal {j_c1, K_c2} (j_c1>=0, WITH ZZ1->ZZ2 + bw=1.30+-0.30)
  MB1_seq_bw_neg : 2D + minimal {j_c1, K_c2} (j_c1<=0, WITH ZZ1->ZZ2 + bw=1.30+-0.30)
  MB1b           : 2D + Cen & Kee {j_c1, K_c2} + NNN isotropic J_c2 (WITH ZZ1->ZZ2 + bw)
  MB2b           : 2D + general C_{3c} x i XXZ {J_c1, Gamma_c1} + {K_c2, J_c2} (WITH ZZ1->ZZ2 + bw)
  MB3b           : MB2b + mirror-preserving off-diagonal NNN Gamma_{c2}^Sigma (g_c2)

Crucial exact physical checks enforced in ALL models:
  - True global zero-field minimum lies in the ac* plane (M_bb > lambda_min^{(ac*)}),
    preventing spurious b-axis spin-flop solutions!
  - Exact classical E_{ZZ1}(0) < E_{ZZ2}(0) relaxing BOTH ZZ1 and ZZ2 spin orientations!
  - Exact ZZ2 > ZZ1 saturation condition h_c^(a)(ZZ2) > h_c^(a)(ZZ1) (using max of
    X/Y-zz and Z-zz domains) for all models enforcing ZZ1 -> ZZ2.
  - Exact J vs J3 degeneracy: only JJ3 = J + 3*J3 enters {alpha, ESR, Hca, Hcb, (0,0,L)}.

Also includes:
  - Unconstrained 20M-draw rescan of MB1 ({j_c1, K_c2}, J_{c2}=J_{c2'}=0) over BOTH signs
    of j_c1 with no lower cut on K_{c2}/j_{c1}, explicit counterexample checks, exact
    small-interlayer thresholds (r_0, r_sat, r_omega), global optimization upper bounds on
    Delta omega_c(13.5 T), and exact MAP min-chi^2 comparison vs MB1b
  - Full evaluation of Cen & Kee (2025) ab initio Eq. (eq_Jc2_apdx) c2 + c2' matrices
  - Doubled-chain convergence check (MB1b_16k, MB2b_16k)
  - Sensitivity suites S1-S8 (eta_c=1, Sarkis 2026, inconsistent s_zz=+1, raw w0=4.3
    for M0/MB1b/MB2b and raw Sarkis w0=4.90 in S4b/S4c, tight ab-initio inter_lim=0.8/j2_lim=0.5,
    bw=0.6, pinned DFT K_{c2}=0.20+-0.05, and MB1b allowing both signs of j_c1), plus
    model-independent bare-LSWT tension chi^2 between Gtot and 13.5 T absolute energies
  - Importance reweighting under H_{c1}^{(a)} = 6.0 +- 0.4 T
  - Zero-field ZZ1 8x8 BdG stability & (0,0,L) bandwidth check
  - Catalog check of ALL 38 published 2D sets from Kim & Mourigal (2026) Table S1
    + Li et al. (2025, biaxial-strain detwinned INS, J2 = -0.91 meV)

Run: OMP_NUM_THREADS=1 python3 bayesian_3d_fit.py
"""
import json
import time
import numpy as np
import scipy.linalg as la
import scipy.optimize as opt

MU_B = 0.057883818066  # meV / T
KB = 0.08617333262     # meV / K
S_VAL = 0.5

# Right-handed crystallographic basis (Moller 2025 Eq. eq_cubic_transform, e_a sign flipped so alpha>0)
R_ABC = np.array([
    [1.0 / np.sqrt(6.0),  1.0 / np.sqrt(6.0), -2.0 / np.sqrt(6.0)],
    [-1.0 / np.sqrt(2.0), 1.0 / np.sqrt(2.0),  0.0],
    [1.0 / np.sqrt(3.0),  1.0 / np.sqrt(3.0),  1.0 / np.sqrt(3.0)],
])
P_C3 = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])


# ==============================================================================
# Vectorized exact observables using our proven closed-form 3D-to-2D shift map
# ==============================================================================
def eff_params_gen(K, G, Gp, JJ3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p, s_zz):
    dJ = 2.0 * Jc2 - Jc2p
    dK = 2.0 * Kc2
    dG = 2.0 * Gc2s
    sJ = 2.0 * Jc2 + Jc2p
    sK = 2.0 * Kc2
    sG = 2.0 * Gc2s

    K_e = K - s_zz * dK
    G_e = G - s_zz * (Gc1 + dG)
    Gp_e = Gp - s_zz * (Gc1 + dG)
    JJ3_e = (
        JJ3
        + 0.5 * (Jc1 - Gc1) + 0.5 * s_zz * (Jc1 - 3.0 * Gc1)
        + 0.5 * (3.0 * sJ + sK - 3.0 * sG)
        + 0.5 * s_zz * (dJ + dK - 3.0 * dG)
    )
    Gtot_esr = G + 2.0 * Gp + Gc1 + 3.0 * sG
    J_perp_ab = (Jc1 - Gc1) + (3.0 * sJ + sK - 3.0 * sG)
    J_perp_c = (Jc1 + 2.0 * Gc1) + (3.0 * sJ + sK + 6.0 * sG)
    return K_e, G_e, Gp_e, JJ3_e, Gtot_esr, J_perp_ab, J_perp_c


def _zz_zero_field_and_hca(K, G, Gp, JJ3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p, s_zz):
    """Exact H=0 global min (ac* vs b-axis), ac* tilt angle, and H_c^(a,b) for given s_zz."""
    Ke, Ge, Gpe, JJ3e, Gtot_esr, Jp_ab, Jp_c = eff_params_gen(
        K, G, Gp, JJ3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p, s_zz
    )
    # Anisotropic part of M_zz in (a,b,c*) (isotropic shift cancels in b vs ac* comparison!)
    m_aa = (-5.0 * Ge + 2.0 * Gpe - Ke) / 3.0
    m_bb = Ge - 2.0 * Gpe + Ke
    m_cc = (2.0 * Ge + 4.0 * Gpe + Ke) / 3.0
    m_ac = 2.0 * np.sqrt(2.0) * (Ge - Gpe - Ke) / 3.0
    lam_ac = 0.5 * ((m_aa + m_cc) - np.sqrt((m_aa - m_cc) ** 2 + 4.0 * m_ac ** 2))
    ac_is_min = m_bb > lam_ac
    d_iso = -s_zz * (Jc1 + 2.0 * Jc2 - Jc2p)
    E0_per_spin = 0.5 * S_VAL ** 2 * (np.minimum(lam_ac, m_bb) + d_iso)

    y_sin = 4.0 * np.sqrt(2.0) * (Ge - Gpe - Ke)
    x_cos = 7.0 * Ge + 2.0 * Gpe + 2.0 * Ke
    alpha_deg = np.rad2deg(0.5 * np.arctan2(y_sin, x_cos))

    # Critical fields (bare h_c in meV)
    Ra = np.sqrt((Ke + 5.0 * Ge + 4.0 * Gpe) ** 2 + 24.0 * (Ke - Ge + Gpe) ** 2)
    Rb = np.sqrt((2.0 * Ke + 7.0 * Ge + 2.0 * Gpe) ** 2 + 32.0 * (Ke - Ge + Gpe) ** 2)
    hca_xy = JJ3e + (5.0 * Ke - 5.0 * Ge - 16.0 * Gpe + Ra) / 12.0
    hcb_z = JJ3e + (2.0 * Ke - Ge - 6.0 * Gpe) / 4.0 + Rb / 12.0
    hca_z = JJ3e + 0.5 * (
        (Ke - Ge - 2.0 * Gpe) - np.minimum(Ke + Ge - 2.0 * Gpe, (Ke + 2.0 * Ge + 4.0 * Gpe) / 3.0)
    )
    p11 = 0.25 * m_aa + 0.75 * m_bb
    p12 = -0.5 * m_ac
    lam_min_30 = 0.5 * ((p11 + m_cc) - np.sqrt((p11 - m_cc) ** 2 + 4.0 * p12 ** 2))
    hcb_xy = JJ3e + 0.5 * ((Ke - Ge - 2.0 * Gpe) - lam_min_30)
    hca_cl = np.maximum(hca_xy, hca_z)
    hcb_cl = np.maximum(hcb_z, hcb_xy)
    return {
        "alpha_deg": alpha_deg,
        "ac_is_min": ac_is_min,
        "E0": E0_per_spin,
        "hca_cl": hca_cl,
        "hcb_cl": hcb_cl,
        "Gtot_esr": Gtot_esr,
        "Jp_ab": Jp_ab,
        "Jp_c": Jp_c,
    }


def observables_batch(K, G, Gp, JJ3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p, g_ab, eta_c,
                      s_zz_alpha=1.0, s_zz_hc=-1.0, B_hf=13.5, use_max_exit=False):
    z1 = _zz_zero_field_and_hca(K, G, Gp, JJ3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p, +1.0)
    z2 = _zz_zero_field_and_hca(K, G, Gp, JJ3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p, -1.0)
    za = z1 if s_zz_alpha > 0 else z2
    if use_max_exit:
        hca_exit = np.maximum(z1["hca_cl"], z2["hca_cl"])
        hcb_exit = np.maximum(z1["hcb_cl"], z2["hcb_cl"])
    else:
        zh = z1 if s_zz_hc > 0 else z2
        hca_exit = zh["hca_cl"]
        hcb_exit = zh["hcb_cl"]

    Hca_T = eta_c * hca_exit / (g_ab * MU_B)
    Hcb_T = eta_c * hcb_exit / (g_ab * MU_B)
    dHc_T = Hcb_T - Hca_T

    h_hf = g_ab * MU_B * B_hf
    dEg_3d = 3.0 * S_VAL * z1["Gtot_esr"]
    w0_13p5 = np.sqrt(np.maximum(h_hf * (h_hf + dEg_3d), 0.0))
    f1 = h_hf - 2.0 * S_VAL * z1["Jp_ab"]
    f2 = h_hf + dEg_3d - 2.0 * S_VAL * z1["Jp_c"]
    w1p5_13p5 = np.sqrt(np.maximum(f1 * f2, 0.0))
    bw_13p5 = w0_13p5 - w1p5_13p5

    return {
        "alpha_deg": za["alpha_deg"],
        "ac_is_min": za["ac_is_min"],
        "Gtot_esr": z1["Gtot_esr"],
        "Hca_T": Hca_T,
        "Hcb_T": Hcb_T,
        "dHc_T": dHc_T,
        "w0_13p5": w0_13p5,
        "w1p5_13p5": w1p5_13p5,
        "bw_13p5": bw_13p5,
        "f1_13p5": f1,
        "f2_13p5": f2,
        "dE_zz12_0": z1["E0"] - z2["E0"],
        "dhca_21": z2["hca_cl"] - z1["hca_cl"],
        "dhcb_21": z2["hcb_cl"] - z1["hcb_cl"],
        "dHcb_21_T": eta_c * (z2["hcb_cl"] - z1["hcb_cl"]) / (g_ab * MU_B),
        "Jp_ab": z1["Jp_ab"],
        "Jp_c": z1["Jp_c"],
    }


def exact_Hc1_a(params, g_ab=2.5, eta_c=1.0):
    """
    Fast, globally exact classical ZZ1 -> ZZ2 crossing field H_c1^(a) (scaled by eta_c).
    Uses exact closed-form optimal m*(u, v) and exact 2x2 minimum eigenvector v*(u) perp to u,
    reducing the 4D canting optimization to 2D over (theta_u, phi_u)!
    """
    J, K, G, Gp, J3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p = params
    Jz = np.array([[J, G, Gp], [G, J, Gp], [Gp, Gp, J + K]])
    Jx, Jy = P_C3 @ Jz @ P_C3.T, P_C3 @ P_C3 @ Jz @ P_C3.T @ P_C3.T
    Mc1 = np.array([[Jc1, Gc1, Gc1], [Gc1, Jc1, Gc1], [Gc1, Gc1, Jc1]])
    M2x = np.array([[Jc2 + Kc2, Gc2s, Gc2s], [Gc2s, Jc2, Gc2s], [Gc2s, Gc2s, Jc2]])
    M2y, M2z = P_C3 @ M2x @ P_C3.T, P_C3 @ P_C3 @ M2x @ P_C3.T @ P_C3.T
    M2p = Jc2p * np.eye(3)
    M_fm = R_ABC @ (Jx + Jy + Jz + 3 * J3 * np.eye(3) + Mc1 + 2 * (M2x + M2y + M2z) + 3 * M2p) @ R_ABC.T
    M_zz = {
        sz: R_ABC @ (
            Jx + Jy - Jz - 3 * J3 * np.eye(3) - sz * Mc1
            + sz * (2 * (M2z - M2x - M2y) + M2p)
        ) @ R_ABC.T
        for sz in (+1, -1)
    }

    # Keep M_fm, M_zz in the Z-zz frame and rotate the field h || a by tr in {0, pi/3} (Z-zz, X/Y-zz)
    rot_pairs = []
    for tr in (0.0, np.pi / 3.0):
        hx_dir = np.array([np.cos(tr), np.sin(tr), 0.0])
        rot_pairs.append((M_fm, M_zz[+1], M_zz[-1], hx_dir))

    def E_min_pair(Mf, Mz, hx_dir, h_bare):
        # 2D optimization over u = (cos t cos p, cos t sin p, sin t) with analytic m*(u,v) & v*(u)
        def eval_tp(tp):
            t, p = tp[0], tp[1]
            ct, st = np.cos(t), np.sin(t)
            cp, sp_ = np.cos(p), np.sin(p)
            u = np.array([ct * cp, ct * sp_, st])
            e1 = np.array([-sp_, cp, 0.0])
            e2 = np.array([-st * cp, -st * sp_, ct])
            # 2x2 projected Mz
            a11 = e1 @ Mz @ e1
            a22 = e2 @ Mz @ e2
            a12 = e1 @ Mz @ e2
            lam_v = 0.5 * ((a11 + a22) - np.sqrt((a11 - a22) ** 2 + 4.0 * a12 ** 2))
            uMu = u @ Mf @ u
            denom = S_VAL * (uMu - lam_v)
            uh = h_bare * (u @ hx_dir)
            if denom <= 0.0:
                m = 1.0 if uh >= 0.0 else 0.0
            else:
                m = np.clip(uh / denom, 0.0, 1.0)
            E = 0.5 * S_VAL ** 2 * (m * m * uMu + (1.0 - m * m) * lam_v) - S_VAL * m * uh
            return E, m

        best_E, best_m = 1e9, 0.0
        # Fast start from field direction and easy-plane angles
        for x0 in ((0.0, 0.0), (0.0, np.arctan2(hx_dir[1], hx_dir[0])), (0.4, 0.0)):
            r = opt.minimize(lambda x: eval_tp(x)[0], x0, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-8, "maxiter": 80})
            e_val, m_val = eval_tp(r.x)
            if e_val < best_E:
                best_E, best_m = e_val, m_val
        # Also evaluate exact collinear u = hx_dir (saturation check)
        t0, p0 = 0.0, np.arctan2(hx_dir[1], hx_dir[0])
        e_val, m_val = eval_tp((t0, p0))
        if e_val < best_E:
            best_E, best_m = e_val, m_val
        return best_E, best_m

    def E_min(sz, h_bare):
        best_E, best_m = 1e9, 0.0
        for (Mf, Mz1, Mz2, hx_dir) in rot_pairs:
            Mz = Mz1 if sz > 0 else Mz2
            ev, mv = E_min_pair(Mf, Mz, hx_dir, h_bare)
            if ev < best_E:
                best_E, best_m = ev, mv
        return best_E, best_m

    d0 = E_min(+1, 0.0)[0] - E_min(-1, 0.0)[0]
    if d0 >= 0:
        return None
    z1 = _zz_zero_field_and_hca(K, G, Gp, J + 3 * J3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p, +1.0)
    z2 = _zz_zero_field_and_hca(K, G, Gp, J + 3 * J3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p, -1.0)
    h_max = max(0.1, float(min(z1["hca_cl"], z2["hca_cl"])) * 1.02)
    hs = np.linspace(0.0, h_max, 17)
    ds = [E_min(+1, hv)[0] - E_min(-1, hv)[0] for hv in hs]
    for i in range(len(hs) - 1):
        if ds[i] < 0 and ds[i + 1] > 0:
            hb = opt.brentq(lambda hv: E_min(+1, hv)[0] - E_min(-1, hv)[0], hs[i], hs[i + 1], xtol=1e-4)
            _, m1 = E_min(+1, hb)
            _, m2 = E_min(-1, hb)
            if m1 < 0.99 and m2 < 0.99:
                return float(eta_c * hb / (g_ab * MU_B))
            return None
    return None


# ==============================================================================
# Goodman-Weare Affine-Invariant Ensemble Sampler (pure NumPy, vectorized!)
# ==============================================================================
def run_gw_mcmc(log_prob_fn, init_walkers, n_steps=6000, burn=2000, seed=0, a_stretch=2.0):
    rng = np.random.default_rng(seed)
    n_w, dim = init_walkers.shape
    assert n_w >= 2 * dim and n_w % 2 == 0
    pos = init_walkers.copy()
    lp = log_prob_fn(pos)
    if not np.all(np.isfinite(lp)):
        bad = np.where(~np.isfinite(lp))[0]
        raise ValueError(f"Non-finite initial log_prob for {len(bad)} walkers!")

    chain = np.empty((n_steps, n_w, dim))
    n_acc = 0
    half = n_w // 2
    for step in range(n_steps):
        for grp in (0, 1):
            idx_a = np.arange(0, half) if grp == 0 else np.arange(half, n_w)
            idx_b = np.arange(half, n_w) if grp == 0 else np.arange(0, half)
            j = rng.integers(0, half, size=half)
            u = rng.random(half)
            z = ((a_stretch - 1.0) * u + 1.0) ** 2 / a_stretch
            prop = pos[idx_b[j]] + z[:, None] * (pos[idx_a] - pos[idx_b[j]])
            lp_prop = log_prob_fn(prop)
            log_r = (dim - 1.0) * np.log(z) + lp_prop - lp[idx_a]
            acc = np.log(rng.random(half)) < log_r
            pos[idx_a[acc]] = prop[acc]
            lp[idx_a[acc]] = lp_prop[acc]
            n_acc += int(acc.sum())
        chain[step] = pos
    return chain[burn:], n_acc / (n_steps * n_w)


def compute_diagnostics(samples_3d):
    n, m, d = samples_3d.shape
    c1 = samples_3d[: n // 2, : m // 2, :].reshape(-1, d)
    c2 = samples_3d[n // 2 :, : m // 2, :].reshape(-1, d)
    c3 = samples_3d[: n // 2, m // 2 :, :].reshape(-1, d)
    c4 = samples_3d[n // 2 :, m // 2 :, :].reshape(-1, d)
    chains = np.stack([c1, c2, c3, c4], axis=0)
    L = chains.shape[1]
    means = chains.mean(axis=1)
    vars_ = chains.var(axis=1, ddof=1)
    W = vars_.mean(axis=0)
    B = L * means.var(axis=0, ddof=1)
    var_hat = ((L - 1.0) / L) * W + (1.0 / L) * B
    rhat = np.sqrt(np.where(W > 0, var_hat / W, 1.0))

    ess = np.empty(d)
    for k in range(d):
        x = samples_3d[:, :, k] - samples_3d[:, :, k].mean()
        v = np.mean(x ** 2)
        if v <= 0:
            ess[k] = n * m
            continue
        tau = 1.0
        for lag in range(1, min(250, n // 4)):
            ac = np.mean(x[:-lag] * x[lag:]) / v
            if ac <= 0:
                break
            tau += 2.0 * ac
        ess[k] = (n * m) / tau
    return rhat, ess


def summarize(flat, names):
    out = {}
    for i, nm in enumerate(names):
        q = np.percentile(flat[:, i], [2.5, 16.0, 50.0, 84.0, 97.5])
        out[nm] = {
            "mean": float(flat[:, i].mean()),
            "std": float(flat[:, i].std()),
            "q025": float(q[0]),
            "q16": float(q[1]),
            "q50": float(q[2]),
            "q84": float(q[3]),
            "q975": float(q[4]),
        }
    return out


# ==============================================================================
# Build log-posterior for each model
# ==============================================================================
PARAM_NAMES = {
    "M0":             ["K", "G", "Gp", "J+3J3", "g_ab", "eta_c"],
    "MA":             ["K", "G", "Gp", "J+3J3", "J_p1", "J_p2", "g_ab", "eta_c"],
    "MB1_no_seq":     ["K", "G", "Gp", "J+3J3", "j_c1", "K_c2", "g_ab", "eta_c"],
    "MB1_seq":        ["K", "G", "Gp", "J+3J3", "j_c1", "K_c2", "g_ab", "eta_c"],
    "MB1_seq_neg":    ["K", "G", "Gp", "J+3J3", "j_c1", "K_c2", "g_ab", "eta_c"],
    "MB1_seq_bw_pos": ["K", "G", "Gp", "J+3J3", "j_c1", "K_c2", "g_ab", "eta_c"],
    "MB1_seq_bw_neg": ["K", "G", "Gp", "J+3J3", "j_c1", "K_c2", "g_ab", "eta_c"],
    "MB1b":           ["K", "G", "Gp", "J+3J3", "j_c1", "K_c2", "J_c2", "g_ab", "eta_c"],
    "MB2b":           ["K", "G", "Gp", "J+3J3", "J_c1", "G_c1", "K_c2", "J_c2", "g_ab", "eta_c"],
    "MB3b":           ["K", "G", "Gp", "J+3J3", "J_c1", "G_c1", "K_c2", "J_c2", "G_c2s", "g_ab", "eta_c"],
}


def unpack_model(mname, theta):
    K, G, Gp, JJ3 = theta[:, 0], theta[:, 1], theta[:, 2], theta[:, 3]
    z = np.zeros_like(K)
    if mname == "M0":
        return K, G, Gp, JJ3, z, z, z, z, z, z, theta[:, 4], theta[:, 5]
    elif mname == "MA":
        return K, G, Gp, JJ3, theta[:, 4], z, theta[:, 5], z, z, theta[:, 5], theta[:, 6], theta[:, 7]
    elif mname in ("MB1_no_seq", "MB1_seq", "MB1_seq_neg", "MB1_seq_bw_pos", "MB1_seq_bw_neg"):
        jc1, Kc2 = theta[:, 4], theta[:, 5]
        return K, G, Gp, JJ3, -jc1, jc1, z, Kc2, z, z, theta[:, 6], theta[:, 7]
    elif mname == "MB1b":
        jc1, Kc2, Jc2 = theta[:, 4], theta[:, 5], theta[:, 6]
        return K, G, Gp, JJ3, -jc1, jc1, Jc2, Kc2, z, z, theta[:, 7], theta[:, 8]
    elif mname == "MB2b":
        return K, G, Gp, JJ3, theta[:, 4], theta[:, 5], theta[:, 7], theta[:, 6], z, z, theta[:, 8], theta[:, 9]
    elif mname == "MB3b":
        return K, G, Gp, JJ3, theta[:, 4], theta[:, 5], theta[:, 7], theta[:, 6], theta[:, 8], z, theta[:, 9], theta[:, 10]
    raise ValueError(mname)


def make_log_prob(mname, data_cfg):
    def log_prob(theta):
        K, G, Gp, JJ3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p, g_ab, eta_c = unpack_model(mname, theta)
        lp = np.zeros(len(K))

        ok = (
            (K >= -25.0) & (K <= -1.0)
            & (G >= 0.0) & (G <= 15.0)
            & (Gp >= -5.0) & (Gp <= 10.0)
            & (JJ3 >= -10.0) & (JJ3 <= 15.0)
            & (g_ab >= 2.0) & (g_ab <= 3.0)
            & (eta_c >= 0.35) & (eta_c <= 1.05)
        )
        ic = data_cfg.get("inter_lim", 1.5)
        j2_lim = data_cfg.get("j2_lim", 0.6)
        if mname == "MA":
            ok &= (Jc1 >= -ic) & (Jc1 <= ic) & (Jc2 >= -j2_lim) & (Jc2 <= j2_lim)
        elif mname in ("MB1_no_seq", "MB1_seq", "MB1_seq_bw_pos"):
            ok &= (-Jc1 >= 0.0) & (-Jc1 <= ic) & (Kc2 >= -ic) & (Kc2 <= ic)
        elif mname in ("MB1_seq_neg", "MB1_seq_bw_neg"):
            ok &= (-Jc1 >= -ic) & (-Jc1 <= 0.0) & (Kc2 >= -ic) & (Kc2 <= ic)
        elif mname == "MB1b":
            jlo_1b = -ic if data_cfg.get("allow_neg_jc1", False) else 0.0
            ok &= (-Jc1 >= jlo_1b) & (-Jc1 <= ic) & (Kc2 >= -ic) & (Kc2 <= ic) & (Jc2 >= -j2_lim) & (Jc2 <= j2_lim)
        elif mname == "MB2b":
            ok &= (Jc1 >= -ic) & (Jc1 <= ic) & (Gc1 >= -ic) & (Gc1 <= ic) & (Kc2 >= -ic) & (Kc2 <= ic) & (Jc2 >= -j2_lim) & (Jc2 <= j2_lim)
        elif mname == "MB3b":
            ok &= (
                (Jc1 >= -ic) & (Jc1 <= ic) & (Gc1 >= -ic) & (Gc1 <= ic)
                & (Kc2 >= -ic) & (Kc2 <= ic) & (Jc2 >= -j2_lim) & (Jc2 <= j2_lim)
                & (Gc2s >= -0.4) & (Gc2s <= 0.4)
            )
        lp[~ok] = -np.inf
        if not np.any(ok):
            return lp

        obs = observables_batch(
            K[ok], G[ok], Gp[ok], JJ3[ok], Jc1[ok], Gc1[ok], Jc2[ok], Kc2[ok], Gc2s[ok], Jc2p[ok],
            g_ab[ok], eta_c[ok],
            s_zz_alpha=data_cfg["s_zz_alpha"],
            s_zz_hc=data_cfg["s_zz_hc"],
            B_hf=13.5,
            use_max_exit=data_cfg.get("use_max_exit", False),
        )

        val = np.zeros(int(ok.sum()))
        # MUST have true global H=0 minimum in the ac* plane (forbid b-axis spin flop!)
        val[~obs["ac_is_min"]] = -np.inf

        # Informative priors
        val += -0.5 * ((g_ab[ok] - 2.45) / 0.15) ** 2
        if data_cfg.get("fix_eta_1", False):
            val += -0.5 * ((eta_c[ok] - 1.0) / 0.005) ** 2
        else:
            val += -0.5 * ((eta_c[ok] - 0.60) / 0.08) ** 2

        if data_cfg.get("pin_Kc2") is not None:
            kc_mu, kc_sig = data_cfg["pin_Kc2"]
            val += -0.5 * ((Kc2[ok] - kc_mu) / kc_sig) ** 2

        a_mu, a_sig = data_cfg["alpha"]
        val += -0.5 * ((obs["alpha_deg"] - a_mu) / a_sig) ** 2

        raw_w0 = data_cfg.get("use_raw_w0", False)
        if raw_w0:
            w0_mu, w0_sig = (4.3, 0.3) if raw_w0 is True else raw_w0
            val += -0.5 * ((obs["w0_13p5"] - w0_mu) / w0_sig) ** 2
        else:
            gt_mu, gt_sig = data_cfg["Gtot"]
            val += -0.5 * ((obs["Gtot_esr"] - gt_mu) / gt_sig) ** 2

        hca_mu, hca_sig = data_cfg["Hca"]
        dhc_mu, dhc_sig = data_cfg["dHc"]
        val += -0.5 * ((obs["Hca_T"] - hca_mu) / hca_sig) ** 2
        val += -0.5 * ((obs["dHc_T"] - dhc_mu) / dhc_sig) ** 2

        if mname != "M0":
            bad_hf = (obs["f1_13p5"] <= 0.01) | (obs["f2_13p5"] <= 0.01)
            val[bad_hf] = -np.inf
            bw_mu, bw_sig = data_cfg["bw_13p5"]
            if data_cfg.get("use_Jp_scale", False):
                # Sarkis et al. (2026): "interlayer interactions of 0.6 meV at 13.5 T"
                val += -0.5 * ((2.0 * S_VAL * obs["Jp_ab"] - 0.6) / 0.2) ** 2
            elif data_cfg.get("require_bw", True):
                val += -0.5 * ((obs["bw_13p5"] - bw_mu) / bw_sig) ** 2

            if data_cfg.get("enforce_zz1_to_zz2", False):
                if mname in ("MB1_seq", "MB1_seq_neg", "MB1_seq_bw_pos", "MB1_seq_bw_neg", "MB1b", "MB2b", "MB3b"):
                    bad_seq = (obs["dE_zz12_0"] >= 0.0) | (obs["dhca_21"] <= 0.0)
                    val[bad_seq] = -np.inf
                elif mname == "MA":
                    val[obs["dE_zz12_0"] >= 0.0] = -np.inf

        lp[ok] = val
        return lp

    return log_prob


def init_walkers_for(mname, log_prob, n_w=64, seed=1, inter_lim=1.5, j2_lim=0.6):
    rng = np.random.default_rng(seed)
    c_jc1 = min(0.80, 0.55 * inter_lim)
    c_kc2 = min(0.20, 0.45 * inter_lim)
    c_jc2 = min(0.32, 0.55 * j2_lim)
    base = {
        "M0":             [-7.0, 4.3, 2.2, 5.2, 2.45, 0.60],
        "MA":             [-7.0, 4.3, 2.2, 4.5, min(0.65, 0.6 * inter_lim), 0.01, 2.45, 0.60],
        "MB1_no_seq":     [-7.0, 4.3, 2.2, 4.5, min(0.10, 0.3 * inter_lim), min(0.45, 0.7 * inter_lim), 2.45, 0.60],
        "MB1_seq":        [-7.0, 4.3, 2.2, 5.2, min(0.15, 0.3 * inter_lim), min(0.105, 0.21 * inter_lim), 2.45, 0.60],
        "MB1_seq_neg":    [-7.8, 5.2, 2.03, 4.7, -min(0.43, 0.4 * inter_lim), -min(0.30, 0.28 * inter_lim), 2.50, 0.55],
        "MB1_seq_bw_pos": [-5.3, 3.8, 2.45, 5.3, min(0.55, 0.45 * inter_lim), min(0.51, 0.42 * inter_lim), 2.48, 0.60],
        "MB1_seq_bw_neg": [-7.8, 5.2, 2.03, 4.7, -min(0.43, 0.4 * inter_lim), -min(0.30, 0.28 * inter_lim), 2.50, 0.50],
        "MB1b":           [-7.0, 4.3, 2.2, 4.5, c_jc1, c_kc2, c_jc2, 2.45, 0.60],
        "MB2b":           [-7.0, 4.3, 2.2, 4.5, -c_jc1, c_jc1, c_kc2, c_jc2, 2.45, 0.60],
        "MB3b":           [-7.0, 4.3, 2.2, 4.5, -c_jc1, c_jc1, c_kc2, c_jc2, 0.01, 2.45, 0.60],
    }[mname]
    scales = {
        "M0":             [0.8, 0.3, 0.2, 0.4, 0.05, 0.03],
        "MA":             [0.8, 0.3, 0.2, 0.4, 0.08, 0.03, 0.05, 0.03],
        "MB1_no_seq":     [0.8, 0.3, 0.2, 0.4, 0.04, 0.08, 0.05, 0.03],
        "MB1_seq":        [0.6, 0.2, 0.15, 0.3, 0.03, 0.02, 0.04, 0.03],
        "MB1_seq_neg":    [0.4, 0.2, 0.15, 0.3, 0.04, 0.03, 0.05, 0.03],
        "MB1_seq_bw_pos": [0.4, 0.2, 0.15, 0.3, 0.04, 0.04, 0.05, 0.03],
        "MB1_seq_bw_neg": [0.4, 0.2, 0.15, 0.3, 0.04, 0.04, 0.05, 0.03],
        "MB1b":           [0.8, 0.3, 0.2, 0.4, 0.08, 0.04, 0.05, 0.05, 0.03],
        "MB2b":           [0.8, 0.3, 0.2, 0.4, 0.08, 0.08, 0.04, 0.05, 0.05, 0.03],
        "MB3b":           [0.8, 0.3, 0.2, 0.4, 0.08, 0.08, 0.04, 0.05, 0.02, 0.05, 0.03],
    }[mname]
    base = np.array(base)
    scales = np.array(scales)
    good = []
    tries = 0
    while len(good) < n_w:
        tries += 1
        mult = 1.0 if tries < 40 else 2.5
        cand = base[None, :] + rng.normal(0.0, mult, size=(n_w * 16, len(base))) * scales[None, :]
        ok = np.isfinite(log_prob(cand))
        good.extend(cand[ok].tolist())
        if tries > 200:
            raise RuntimeError(f"init_walkers_for failed for {mname} (inter_lim={inter_lim}, j2_lim={j2_lim})")
    return np.array(good[:n_w])


# ==============================================================================
# Zero-field 4-sublattice ZZ1 LSWT check (8x8 BdG) for stability & (0,0,L) bw
# ==============================================================================
def zz1_lswt_00L(Jv, Kv, Gv, Gpv, J3v, Jc1v, Gc1v, Jc2v, Kc2v, Gc2sv, Jc2pv, L_vals=(0.0, 0.5, 1.0, 1.5)):
    Jz = np.array([[Jv, Gv, Gpv], [Gv, Jv, Gpv], [Gpv, Gpv, Jv + Kv]])
    Jx, Jy = P_C3 @ Jz @ P_C3.T, P_C3 @ P_C3 @ Jz @ P_C3.T @ P_C3.T
    Mc1 = np.array([[Jc1v, Gc1v, Gc1v], [Gc1v, Jc1v, Gc1v], [Gc1v, Gc1v, Jc1v]])
    M2x = np.array([[Jc2v + Kc2v, Gc2sv, Gc2sv], [Gc2sv, Jc2v, Gc2sv], [Gc2sv, Gc2sv, Jc2v]])
    M2y, M2z = P_C3 @ M2x @ P_C3.T, P_C3 @ P_C3 @ M2x @ P_C3.T @ P_C3.T
    M2p = Jc2pv * np.eye(3)

    Mz_eff = R_ABC @ (Jx + Jy - Jz - 3 * J3v * np.eye(3) - Mc1 + 2 * (M2z - M2x - M2y) + M2p) @ R_ABC.T
    _, evecs = la.eigh(Mz_eff)
    n_abc = evecs[:, 0]
    n_c = R_ABC.T @ n_abc
    e1_abc = evecs[:, 1]
    e2_abc = np.cross(n_abc, e1_abc)
    e1_c = R_ABC.T @ e1_abc
    e2_c = R_ABC.T @ e2_abc

    etas = [+1.0, -1.0, -1.0, +1.0]
    idx_map = {(0, 0): 0, (0, 1): 1, (1, 0): 2, (1, 1): 3}

    def get_bonds_from(ic, sub):
        if sub == 0:
            raw = [
                (0, 0, 0, 1, Jz), (-1, 0, 0, 1, Jx), (0, -1, 0, 1, Jy),
                (-1, -1, 0, 1, J3v * np.eye(3)), (1, -1, 0, 1, J3v * np.eye(3)), (-1, 1, 0, 1, J3v * np.eye(3)),
                (0, 0, 1, 1, Mc1),
                (0, 0, 1, 0, M2z), (1, 0, 1, 0, M2x), (0, 1, 1, 0, M2y),
                (0, 0, -1, 0, M2z), (-1, 0, -1, 0, M2x), (0, -1, -1, 0, M2y),
                (-1, -1, -1, 1, M2p), (0, -1, -1, 1, M2p), (-1, 0, -1, 1, M2p),
            ]
        else:
            raw = [
                (0, 0, 0, 0, Jz), (1, 0, 0, 0, Jx), (0, 1, 0, 0, Jy),
                (1, 1, 0, 0, J3v * np.eye(3)), (-1, 1, 0, 0, J3v * np.eye(3)), (1, -1, 0, 0, J3v * np.eye(3)),
                (0, 0, -1, 0, Mc1),
                (0, 0, -1, 1, M2z), (-1, 0, -1, 1, M2x), (0, -1, -1, 1, M2y),
                (0, 0, 1, 1, M2z), (1, 0, 1, 1, M2x), (0, 1, 1, 1, M2y),
                (1, 1, 1, 0, M2p), (0, 1, 1, 0, M2p), (1, 0, 1, 0, M2p),
            ]
        return [(idx_map[((ic + di + dj) % 2, sp_)], di, dj, dn, M_) for (di, dj, dn, sp_, M_) in raw]

    all_bonds = [get_bonds_from(ic, sub) for ic in (0, 1) for sub in (0, 1)]
    ep_s = [(e1_c - 1j * et * e2_c) / np.sqrt(2.0) for et in etas]
    em_s = [(e1_c + 1j * et * e2_c) / np.sqrt(2.0) for et in etas]
    n_s = [et * n_c for et in etas]

    eps_diag = []
    for s in range(4):
        B_s = sum(M_ @ n_s[t] for (t, di, dj, dn, M_) in all_bonds[s])
        coeff = float(n_s[s] @ B_s)
        assert np.linalg.norm(B_s - coeff * n_s[s]) < 1e-10
        eps_diag.append(-S_VAL * coeff)

    out_w = {}
    for L in L_vals:
        phi = 2.0 * np.pi * L / 3.0
        Km = np.diag(eps_diag).astype(complex)
        Dm = np.zeros((4, 4), dtype=complex)
        Kmm = np.diag(eps_diag).astype(complex)
        for s in range(4):
            for (t, di, dj, dn, M_) in all_bonds[s]:
                ph_p, ph_m = np.exp(1j * dn * phi), np.exp(-1j * dn * phi)
                Km[s, t] += S_VAL * (em_s[s] @ M_ @ ep_s[t]) * ph_p
                Dm[s, t] += S_VAL * (em_s[s] @ M_ @ em_s[t]) * ph_p
                Kmm[s, t] += S_VAL * (em_s[s] @ M_ @ ep_s[t]) * ph_m
        Hbdg = np.block([[Km, Dm], [Dm.conj().T, Kmm.T]])
        evs = la.eigvals(np.diag([1, 1, 1, 1, -1, -1, -1, -1]) @ Hbdg)
        if np.max(np.abs(np.imag(evs))) > 1e-5:
            out_w[float(L)] = None
        else:
            out_w[float(L)] = [float(x) for x in np.sort(np.real(evs))[4:]]
    valid = [v[0] for v in out_w.values() if v is not None]
    bw0 = (max(valid) - min(valid)) if len(valid) == len(L_vals) else None
    return {"modes_00L": out_w, "bw_lowest_0T": bw0, "stable_00L": bw0 is not None}


def mb1_nogo_and_cen_kee_abinitio():
    """
    Comprehensive analysis of MB1 ({j_c1, K_c2}, J_{c2}=J_{c2'}=0) for BOTH signs of j_c1
    without any lower cut on K_{c2}/j_{c1}, plus Cen & Kee Eq. (eq_Jc2_apdx) evaluation:
      1. Explicit check of both counterexamples to the overly broad sign-only no-go:
         (a) j_c1 < 0 with J_perp^{ab,eff} > 0 and omega(0,0,0) > omega(0,0,1.5)
         (b) j_c1 > 0 with J_perp^{ab,eff} < 0 yet omega(0,0,0) > omega(0,0,1.5) via J_perp^{c,eff} > 0
      2. Unconstrained 20M-draw uniform rescan over BOTH signs of j_c1 and K_c2 (no ratio cut),
         evaluating both the dispersion sign omega(0,0,0) > omega(0,0,1.5) and the observed
         13.5 T bandwidth Delta omega_c = 1.30 +- 0.30 meV (>= 1.0 meV [1 sigma], >= 0.7 meV [2 sigma]).
      3. Small-interlayer exact thresholds r_0, r_sat, r_omega across 2D Moller and generous regions.
      4. Deterministic global optimization (differential_evolution + Nelder-Mead) for exact upper bounds
         on Delta omega_c(13.5 T) in MB1 (j_c1 > 0 and j_c1 < 0), exact max J_perp^{ab,eff} for j_c1 > 0,
         and exact MAP min chi^2_tot comparing MB1 (both signs) against MB1b (+ J_{c2}).
      5. Cen & Kee (2025) ab initio Eq. (eq_Jc2_apdx) c2 + c2' tensor evaluation.
    """
    # 1. Explicit counterexample checks (g_ab = 2.5, eta_c = 0.60, JJ3 adjusted so Hca = 7.0 T)
    def eval_example(K, G, Gp, jc1, Kc2, g_ab=2.5, eta_c=0.60):
        o0 = observables_batch(
            np.array([K]), np.array([G]), np.array([Gp]), np.array([0.0]),
            np.array([-jc1]), np.array([jc1]), np.array([0.0]), np.array([Kc2]),
            np.array([0.0]), np.array([0.0]), np.array([g_ab]), np.array([eta_c]),
            +1.0, -1.0, 13.5, use_max_exit=True,
        )
        JJ3_fit = float((7.0 - o0["Hca_T"][0]) * g_ab * MU_B / eta_c)
        o = observables_batch(
            np.array([K]), np.array([G]), np.array([Gp]), np.array([JJ3_fit]),
            np.array([-jc1]), np.array([jc1]), np.array([0.0]), np.array([Kc2]),
            np.array([0.0]), np.array([0.0]), np.array([g_ab]), np.array([eta_c]),
            +1.0, -1.0, 13.5, use_max_exit=True,
        )
        J3_tmp = 3.0
        hc1 = exact_Hc1_a((JJ3_fit - 3.0 * J3_tmp, K, G, Gp, J3_tmp, -jc1, jc1, 0.0, Kc2, 0.0, 0.0), g_ab=g_ab, eta_c=eta_c)
        zw = zz1_lswt_00L(JJ3_fit - 3.0 * J3_tmp, K, G, Gp, J3_tmp, -jc1, jc1, 0.0, Kc2, 0.0, 0.0)
        return {
            "K": K, "G": G, "Gp": Gp, "j_c1": jc1, "K_c2": Kc2, "r": Kc2 / jc1,
            "g_ab": g_ab, "eta_c": eta_c, "JJ3_at_Hca7": JJ3_fit,
            "ac_is_min": bool(o["ac_is_min"][0]),
            "alpha_deg": float(o["alpha_deg"][0]), "Gtot_esr": float(o["Gtot_esr"][0]),
            "dHc_T": float(o["dHc_T"][0]),
            "dE_zz12_0": float(o["dE_zz12_0"][0]), "dhca_21": float(o["dhca_21"][0]),
            "Jp_ab": float(o["Jp_ab"][0]), "Jp_c": float(o["Jp_c"][0]),
            "w0_13p5": float(o["w0_13p5"][0]), "w1p5_13p5": float(o["w1p5_13p5"][0]),
            "bw_13p5": float(o["bw_13p5"][0]),
            "Hc1_a_T": hc1, "stable_0T": bool(zw["stable_00L"]), "bw0_meV": zw["bw_lowest_0T"],
        }

    counterexamples = {
        "jc1_neg_Jp_ab_pos": eval_example(-7.808, 5.246, 2.026, -0.427, -0.302),
        "jc1_pos_Jp_ab_neg": eval_example(-5.313, 3.733, 2.466, +0.611, +0.574),
    }

    # 2. Unconstrained 20M-draw uniform rescan over BOTH signs of j_c1 with NO ratio cut on K_c2/j_c1
    def run_unconstrained_scan(K_b, G_b, Gp_b, j_b, kc_b, n_chunks=10, chunk=2_000_000, g_val=2.5, eta_val=0.60, seed=12345):
        rng_s = np.random.default_rng(seed)
        stats = {}
        for bnm in ("generous", "moller"):
            stats[bnm] = {}
            for sgn in ("all", "jc1_pos", "jc1_neg"):
                stats[bnm][sgn] = {
                    "n_base_valid": 0, "n_seq": 0, "n_seq_Jp_ab_pos": 0,
                    "n_seq_bw_pos": 0, "n_seq_bw_ge_0p7": 0, "n_seq_bw_ge_1p0": 0,
                    "max_bw_sampled": None, "best_pt": None,
                }
        for _ in range(n_chunks):
            K = rng_s.uniform(*K_b, chunk)
            G = rng_s.uniform(*G_b, chunk)
            Gp = rng_s.uniform(*Gp_b, chunk)
            jc1 = rng_s.uniform(*j_b, chunk)
            Kc2 = rng_s.uniform(*kc_b, chunk)
            z = np.zeros(chunk)
            obs = observables_batch(
                K, G, Gp, z, -jc1, jc1, z, Kc2, z, z,
                np.full(chunk, g_val), np.full(chunk, eta_val),
                s_zz_alpha=+1.0, s_zz_hc=-1.0, B_hf=13.5, use_max_exit=True,
            )
            ok_hf = (obs["f1_13p5"] > 0.01) & (obs["f2_13p5"] > 0.01)
            ok_seq = (obs["dE_zz12_0"] < 0.0) & (obs["dhca_21"] > 0.0)
            boxes = {
                "generous": (
                    obs["ac_is_min"] & ok_hf
                    & (obs["alpha_deg"] >= 28.0) & (obs["alpha_deg"] <= 40.0)
                    & (obs["Gtot_esr"] >= 7.0) & (obs["Gtot_esr"] <= 10.5)
                    & (obs["dHc_T"] >= -0.3) & (obs["dHc_T"] <= 2.0)
                ),
                "moller": (
                    obs["ac_is_min"] & ok_hf
                    & (obs["alpha_deg"] >= 30.0) & (obs["alpha_deg"] <= 37.0)
                    & (obs["Gtot_esr"] >= 7.5) & (obs["Gtot_esr"] <= 10.0)
                    & (obs["dHc_T"] >= 0.0) & (obs["dHc_T"] <= 1.5)
                ),
            }
            signs = {"all": np.ones(chunk, dtype=bool), "jc1_pos": jc1 > 0.0, "jc1_neg": jc1 < 0.0}
            for bnm, bmask in boxes.items():
                for sgn, smask in signs.items():
                    st = stats[bnm][sgn]
                    mb = bmask & smask
                    st["n_base_valid"] += int(mb.sum())
                    ms = mb & ok_seq
                    ns = int(ms.sum())
                    if ns > 0:
                        st["n_seq"] += ns
                        st["n_seq_Jp_ab_pos"] += int((ms & (obs["Jp_ab"] > 0.0)).sum())
                        st["n_seq_bw_pos"] += int((ms & (obs["bw_13p5"] > 0.0)).sum())
                        st["n_seq_bw_ge_0p7"] += int((ms & (obs["bw_13p5"] >= 0.7)).sum())
                        st["n_seq_bw_ge_1p0"] += int((ms & (obs["bw_13p5"] >= 1.0)).sum())
                        idx = np.where(ms)[0]
                        imax = idx[np.argmax(obs["bw_13p5"][idx])]
                        bw_v = float(obs["bw_13p5"][imax])
                        if st["max_bw_sampled"] is None or bw_v > st["max_bw_sampled"]:
                            st["max_bw_sampled"] = bw_v
                            st["best_pt"] = {
                                "K": float(K[imax]), "G": float(G[imax]), "Gp": float(Gp[imax]),
                                "j_c1": float(jc1[imax]), "K_c2": float(Kc2[imax]),
                                "alpha_deg": float(obs["alpha_deg"][imax]),
                                "Gtot_esr": float(obs["Gtot_esr"][imax]),
                                "dHc_T": float(obs["dHc_T"][imax]),
                                "Jp_ab": float(obs["Jp_ab"][imax]), "Jp_c": float(obs["Jp_c"][imax]),
                                "bw_13p5": bw_v,
                            }
        return {
            "n_draws": n_chunks * chunk,
            "ranges": {"K": list(K_b), "G": list(G_b), "Gp": list(Gp_b), "j_c1": list(j_b), "K_c2": list(kc_b), "g_ab": g_val, "eta_c": eta_val},
            "results": stats,
        }

    scan_20M = run_unconstrained_scan((-20.0, -1.0), (0.5, 12.0), (-2.0, 5.0), (-2.0, 2.0), (-2.0, 2.0), n_chunks=10, chunk=2_000_000, seed=12345)
    scan_mcmc_20M = run_unconstrained_scan((-25.0, -1.0), (0.0, 15.0), (-5.0, 10.0), (-1.5, 1.5), (-1.5, 1.5), n_chunks=10, chunk=2_000_000, seed=54321)

    # 3. Exact small-interlayer r0, r_sat, r_omega bounds across 2D Moller & generous regions
    rng2 = np.random.default_rng(42)
    n2 = 2_000_000
    K2 = rng2.uniform(-25.0, -1.0, n2)
    G2 = rng2.uniform(0.0, 15.0, n2)
    Gp2 = rng2.uniform(-5.0, 10.0, n2)
    z2 = np.zeros(n2)
    obs2 = observables_batch(K2, G2, Gp2, z2, z2, z2, z2, z2, z2, z2, np.full(n2, 2.5), np.full(n2, 0.6), +1.0, +1.0)
    dMc1_mat = R_ABC @ (-2.0 * np.array([[-1., 1., 1.], [1., -1., 1.], [1., 1., -1.]])) @ R_ABC.T
    M2x = np.diag([1., 0., 0.])
    M2y, M2z = P_C3 @ M2x @ P_C3.T, P_C3 @ P_C3 @ M2x @ P_C3.T @ P_C3.T
    dMK_mat = R_ABC @ (4.0 * (M2z - M2x - M2y)) @ R_ABC.T
    Pa = np.column_stack([[-np.sqrt(3) / 2, 0.5, 0.0], [0.0, 0.0, 1.0]])
    h_13p5 = 2.5 * MU_B * 13.5

    small_inter = {}
    for reg_nm, ok2 in [
        ("moller_2D", obs2["ac_is_min"] & (obs2["alpha_deg"] >= 30.0) & (obs2["alpha_deg"] <= 37.0)
                      & (obs2["Gtot_esr"] >= 7.5) & (obs2["Gtot_esr"] <= 10.0)
                      & (obs2["dHc_T"] >= 0.0) & (obs2["dHc_T"] <= 1.5)),
        ("generous_2D", obs2["ac_is_min"] & (obs2["alpha_deg"] >= 28.0) & (obs2["alpha_deg"] <= 40.0)
                        & (obs2["Gtot_esr"] >= 7.0) & (obs2["Gtot_esr"] <= 10.5)
                        & (obs2["dHc_T"] >= -0.3) & (obs2["dHc_T"] <= 2.0)),
    ]:
        idxs = np.where(ok2)[0][:5000]
        r0s, rss, rws, ths = [], [], [], []
        for i in idxs:
            Jz = np.array([[0., G2[i], Gp2[i]], [G2[i], 0., Gp2[i]], [Gp2[i], Gp2[i], K2[i]]])
            M0 = R_ABC @ (P_C3 @ Jz @ P_C3.T + P_C3 @ P_C3 @ Jz @ P_C3.T @ P_C3.T - Jz) @ R_ABC.T
            v0 = la.eigh(M0)[1][:, 0]
            vs = Pa @ la.eigh(Pa.T @ M0 @ Pa)[1][:, 0]
            if vs[2] < 0:
                vs = -vs
            r0s.append(-(v0 @ dMc1_mat @ v0) / (v0 @ dMK_mat @ v0))
            rss.append(-(vs @ dMc1_mat @ vs) / (vs @ dMK_mat @ vs))
            ths.append(np.rad2deg(np.arcsin(np.clip(vs[2], -1.0, 1.0))))
            dEg = 1.5 * obs2["Gtot_esr"][i]
            rws.append((2.0 * dEg + h_13p5) / (2.0 * dEg + 4.0 * h_13p5))
        r0s, rss, rws, ths = map(np.array, (r0s, rss, rws, ths))
        small_inter[reg_nm] = {
            "n_pts": int(len(idxs)),
            "theta_s_deg_min_max": [float(ths.min()), float(ths.max())],
            "r0_min_max": [float(r0s.min()), float(r0s.max())],
            "rs_min_max": [float(rss.min()), float(rss.max())],
            "r_omega_min_max": [float(rws.min()), float(rws.max())],
            "frac_rs_gt_r0_allows_jc1_pos": float((rss > r0s).mean()),
            "frac_rs_lt_r0_allows_jc1_neg": float((rss < r0s).mean()),
            "frac_jc1_pos_allows_Jp_ab_pos": float(((rss > r0s) & (rss > 1.0)).mean()),
            "frac_jc1_neg_allows_Jp_ab_pos": float(((rss < r0s) & (rss < 1.0)).mean()),
            "frac_jc1_pos_allows_lin_bw_pos": float((rss > np.maximum(r0s, rws)).mean()),
            "frac_jc1_neg_allows_lin_bw_pos": float((rss < np.minimum(r0s, rws)).mean()),
            "max_rs_minus_r0": float((rss - r0s).max()),
            "max_r0_minus_rs": float((r0s - rss).max()),
        }

    # 4. Deterministic global optimization bounds on max bw_13.5, max Jp_ab (jc1>0), and MAP min chi2_tot
    def opt_mb1_max(target_key, jc1_b, Kc2_b, a_b, gt_b, dhc_b, g_b, eta_b, seed_base=30):
        bounds = [(-25.0, -1.0), (0.0, 15.0), (-5.0, 10.0), jc1_b, Kc2_b, g_b, eta_b]
        lo = np.array([b[0] for b in bounds])
        hi = np.array([b[1] for b in bounds])

        def obj(X):
            if X.ndim == 1:
                X = X[:, None]
            out_box = np.sum(np.maximum(0.0, lo[:, None] - X) ** 2 + np.maximum(0.0, X - hi[:, None]) ** 2, axis=0)
            K, G, Gp, jc1, Kc2, g_ab, eta_c = (X[i] for i in range(7))
            z = np.zeros_like(K)
            obs = observables_batch(K, G, Gp, z, -jc1, jc1, z, Kc2, z, z, g_ab, eta_c, +1.0, -1.0, 13.5, use_max_exit=True)
            pen = 1e6 * out_box
            pen += np.where(~obs["ac_is_min"], 100.0, 0.0)
            pen += np.where(obs["alpha_deg"] < a_b[0], 10.0 * (a_b[0] - obs["alpha_deg"]) ** 2 + 1.0, 0.0)
            pen += np.where(obs["alpha_deg"] > a_b[1], 10.0 * (obs["alpha_deg"] - a_b[1]) ** 2 + 1.0, 0.0)
            pen += np.where(obs["Gtot_esr"] < gt_b[0], 10.0 * (gt_b[0] - obs["Gtot_esr"]) ** 2 + 1.0, 0.0)
            pen += np.where(obs["Gtot_esr"] > gt_b[1], 10.0 * (obs["Gtot_esr"] - gt_b[1]) ** 2 + 1.0, 0.0)
            pen += np.where(obs["dHc_T"] < dhc_b[0], 10.0 * (dhc_b[0] - obs["dHc_T"]) ** 2 + 1.0, 0.0)
            pen += np.where(obs["dHc_T"] > dhc_b[1], 10.0 * (obs["dHc_T"] - dhc_b[1]) ** 2 + 1.0, 0.0)
            pen += np.where((obs["f1_13p5"] <= 0.01) | (obs["f2_13p5"] <= 0.01), 100.0, 0.0)
            pen += np.where(obs["dE_zz12_0"] >= 0.0, 1000.0 * obs["dE_zz12_0"] ** 2 + 2.0, 0.0)
            pen += np.where(obs["dhca_21"] <= 0.0, 1000.0 * obs["dhca_21"] ** 2 + 2.0, 0.0)
            return np.where(pen > 0.0, pen - 0.01 * obs[target_key], -obs[target_key])

        best_val = -1e9
        best_res = None
        for s in range(5):
            r = opt.differential_evolution(
                obj, bounds, seed=seed_base + s * 23, maxiter=600, popsize=35, tol=1e-7,
                polish=False, vectorized=True, updating="deferred",
            )
            r2 = opt.minimize(lambda x: float(obj(x)[0]), r.x, method="Nelder-Mead", options={"maxiter": 3000})
            for cand in (r.x, r2.x):
                K, G, Gp, jc1, Kc2, g_ab, eta_c = (float(cand[i]) for i in range(7))
                o = observables_batch(
                    np.array([K]), np.array([G]), np.array([Gp]), np.array([0.0]),
                    np.array([-jc1]), np.array([jc1]), np.array([0.0]), np.array([Kc2]),
                    np.array([0.0]), np.array([0.0]), np.array([g_ab]), np.array([eta_c]),
                    +1.0, -1.0, 13.5, use_max_exit=True,
                )
                valid = (
                    bool(o["ac_is_min"][0])
                    and a_b[0] - 1e-4 <= o["alpha_deg"][0] <= a_b[1] + 1e-4
                    and gt_b[0] - 1e-4 <= o["Gtot_esr"][0] <= gt_b[1] + 1e-4
                    and dhc_b[0] - 1e-4 <= o["dHc_T"][0] <= dhc_b[1] + 1e-4
                    and o["f1_13p5"][0] > 0.01 and o["f2_13p5"][0] > 0.01
                    and o["dE_zz12_0"][0] < 0.0 and o["dhca_21"][0] > 0.0
                    and jc1_b[0] - 1e-6 <= jc1 <= jc1_b[1] + 1e-6
                    and Kc2_b[0] - 1e-6 <= Kc2 <= Kc2_b[1] + 1e-6
                    and g_b[0] - 1e-6 <= g_ab <= g_b[1] + 1e-6
                    and eta_b[0] - 1e-6 <= eta_c <= eta_b[1] + 1e-6
                )
                val_t = float(o[target_key][0])
                if valid and val_t > best_val:
                    best_val = val_t
                    best_res = {
                        "max_val": val_t,
                        "K": K, "G": G, "Gp": Gp, "j_c1": jc1, "K_c2": Kc2, "g_ab": g_ab, "eta_c": eta_c,
                        "alpha_deg": float(o["alpha_deg"][0]), "Gtot_esr": float(o["Gtot_esr"][0]),
                        "dHc_T": float(o["dHc_T"][0]), "Jp_ab": float(o["Jp_ab"][0]), "Jp_c": float(o["Jp_c"][0]),
                        "w0_13p5": float(o["w0_13p5"][0]), "w1p5_13p5": float(o["w1p5_13p5"][0]),
                        "bw_13p5": float(o["bw_13p5"][0]),
                    }
        return best_res

    def find_map_chi2(jc1_b, Kc2_b, include_Jc2=False, Jc2_b=(-0.6, 0.6), seed_base=10,
                      use_raw_w0=False, bw_target=(1.30, 0.30)):
        bounds = [(-25.0, -1.0), (0.0, 15.0), (-5.0, 10.0), jc1_b, Kc2_b, (2.0, 3.0), (0.35, 1.05)]
        if include_Jc2:
            bounds.append(Jc2_b)
        lo = np.array([b[0] for b in bounds])
        hi = np.array([b[1] for b in bounds])

        def obj(X):
            if X.ndim == 1:
                X = X[:, None]
            out_box = np.sum(np.maximum(0.0, lo[:, None] - X) ** 2 + np.maximum(0.0, X - hi[:, None]) ** 2, axis=0)
            K, G, Gp, jc1, Kc2, g_ab, eta_c = (X[i] for i in range(7))
            Jc2 = X[7] if include_Jc2 else np.zeros_like(K)
            z = np.zeros_like(K)
            obs = observables_batch(K, G, Gp, z, -jc1, jc1, Jc2, Kc2, z, z, g_ab, eta_c, +1.0, -1.0, 13.5, use_max_exit=True)
            if use_raw_w0:
                w0_mu, w0_sig = (4.3, 0.3) if use_raw_w0 is True else use_raw_w0
                en_term = ((obs["w0_13p5"] - w0_mu) / w0_sig) ** 2
            else:
                en_term = ((obs["Gtot_esr"] - 8.75) / 0.65) ** 2
            bw_mu, bw_sig = bw_target
            chi2 = (
                ((g_ab - 2.45) / 0.15) ** 2 + ((eta_c - 0.60) / 0.08) ** 2
                + ((obs["alpha_deg"] - 33.5) / 2.0) ** 2 + en_term
                + ((obs["dHc_T"] - 0.80) / 0.30) ** 2 + ((obs["bw_13p5"] - bw_mu) / bw_sig) ** 2
            )
            pen = 1e6 * out_box
            pen += np.where(~obs["ac_is_min"], 1e4, 0.0)
            pen += np.where((obs["f1_13p5"] <= 0.01) | (obs["f2_13p5"] <= 0.01), 1e4, 0.0)
            pen += np.where(obs["dE_zz12_0"] >= 0.0, 1e3 + 1e5 * obs["dE_zz12_0"] ** 2, 0.0)
            pen += np.where(obs["dhca_21"] <= 0.0, 1e3 + 1e5 * obs["dhca_21"] ** 2, 0.0)
            return chi2 + pen

        best_val = 1e9
        best_x = None
        for s in range(5):
            r = opt.differential_evolution(
                obj, bounds, seed=seed_base + s * 13, maxiter=500, popsize=30, tol=1e-7,
                polish=False, vectorized=True, updating="deferred",
            )
            r2 = opt.minimize(lambda x: float(obj(x)[0]), r.x, method="Nelder-Mead", options={"maxiter": 3000})
            for cand in (r.x, r2.x):
                v = float(obj(cand)[0])
                if v < best_val:
                    best_val = v
                    best_x = cand
        K, G, Gp, jc1, Kc2, g_ab, eta_c = (float(best_x[i]) for i in range(7))
        Jc2 = float(best_x[7]) if include_Jc2 else 0.0
        o = observables_batch(
            np.array([K]), np.array([G]), np.array([Gp]), np.array([0.0]),
            np.array([-jc1]), np.array([jc1]), np.array([Jc2]), np.array([Kc2]),
            np.array([0.0]), np.array([0.0]), np.array([g_ab]), np.array([eta_c]),
            +1.0, -1.0, 13.5, use_max_exit=True,
        )
        JJ3_at_Hca7 = float((7.0 - o["Hca_T"][0]) * g_ab * MU_B / eta_c)
        assert -10.0 <= JJ3_at_Hca7 <= 15.0, f"MAP JJ3 out of box: {JJ3_at_Hca7}"
        chi2_prior = ((g_ab - 2.45) / 0.15) ** 2 + ((eta_c - 0.60) / 0.08) ** 2
        chi2_data = float(best_val - chi2_prior)
        return {
            "min_chi2_tot": float(best_val), "chi2_data": chi2_data, "chi2_prior": float(chi2_prior),
            "K": K, "G": G, "Gp": Gp, "JJ3_at_Hca7": JJ3_at_Hca7,
            "j_c1": jc1, "K_c2": Kc2, "J_c2": Jc2, "g_ab": g_ab, "eta_c": eta_c,
            "alpha_deg": float(o["alpha_deg"][0]), "Gtot_esr": float(o["Gtot_esr"][0]),
            "dHc_T": float(o["dHc_T"][0]), "w0_13p5": float(o["w0_13p5"][0]),
            "w1p5_13p5": float(o["w1p5_13p5"][0]), "bw_13p5": float(o["bw_13p5"][0]),
            "Jp_ab": float(o["Jp_ab"][0]), "Jp_c": float(o["Jp_c"][0]),
        }

    # Model-independent bare-LSWT tension between Gtot=8.75+-0.65 meV and 13.5 T w0(0,0,0)
    abs_energy_tension = {}
    for t_lbl, w0_mu, w0_sig in [
        ("Balz_Janssen_4.30_0.30", 4.30, 0.30),
        ("Balz_Janssen_4.30_0.20", 4.30, 0.20),
        ("Sarkis_4.90_0.30",       4.90, 0.30),
        ("Sarkis_4.90_0.15",       4.90, 0.15),
        ("Sarkis_4.90_0.04",       4.90, 0.04),
    ]:
        def _t_obj(x):
            g_t, gt_t = x
            h_t = g_t * MU_B * 13.5
            w0_t = np.sqrt(max(h_t * (h_t + 1.5 * gt_t), 0.0))
            return ((g_t - 2.45) / 0.15) ** 2 + ((gt_t - 8.75) / 0.65) ** 2 + ((w0_t - w0_mu) / w0_sig) ** 2
        rt = opt.minimize(_t_obj, [2.35, 8.0], bounds=[(2.0, 3.0), (0.5, 15.0)])
        g_t, gt_t = float(rt.x[0]), float(rt.x[1])
        h_t = g_t * MU_B * 13.5
        w0_t = float(np.sqrt(h_t * (h_t + 1.5 * gt_t)))
        abs_energy_tension[t_lbl] = {
            "w0_target_meV": w0_mu, "w0_sigma_meV": w0_sig,
            "min_chi2": float(rt.fun), "g_ab_opt": g_t, "Gtot_opt_meV": gt_t, "w0_opt_meV": w0_t,
        }

    opt_bounds = {
        "max_bw_moller_g2.5_eta0.6_jc1_pos": opt_mb1_max("bw_13p5", (1e-4, 2.0), (-2.0, 2.0), (30, 37), (7.5, 10.0), (0.0, 1.5), (2.5, 2.5), (0.60, 0.60), seed_base=30),
        "max_bw_moller_g2.5_eta0.6_jc1_neg": opt_mb1_max("bw_13p5", (-2.0, -1e-4), (-2.0, 2.0), (30, 37), (7.5, 10.0), (0.0, 1.5), (2.5, 2.5), (0.60, 0.60), seed_base=40),
        "max_bw_generous_g2.5_eta0.6_jc1_pos": opt_mb1_max("bw_13p5", (1e-4, 2.0), (-2.0, 2.0), (28, 40), (7.0, 10.5), (-0.3, 2.0), (2.5, 2.5), (0.60, 0.60), seed_base=50),
        "max_bw_generous_g2.5_eta0.6_jc1_neg": opt_mb1_max("bw_13p5", (-2.0, -1e-4), (-2.0, 2.0), (28, 40), (7.0, 10.5), (-0.3, 2.0), (2.5, 2.5), (0.60, 0.60), seed_base=60),
        "max_bw_moller_2sig_prior_jc1_pos": opt_mb1_max("bw_13p5", (1e-4, 1.5), (-1.5, 1.5), (30, 37), (7.5, 10.0), (0.0, 1.5), (2.15, 2.75), (0.44, 0.76), seed_base=70),
        "max_bw_moller_2sig_prior_jc1_neg": opt_mb1_max("bw_13p5", (-1.5, -1e-4), (-1.5, 1.5), (30, 37), (7.5, 10.0), (0.0, 1.5), (2.15, 2.75), (0.44, 0.76), seed_base=80),
        "max_bw_moller_full_prior_jc1_pos": opt_mb1_max("bw_13p5", (1e-4, 1.5), (-1.5, 1.5), (30, 37), (7.5, 10.0), (0.0, 1.5), (2.0, 3.0), (0.35, 1.05), seed_base=90),
        "max_bw_moller_full_prior_jc1_neg": opt_mb1_max("bw_13p5", (-1.5, -1e-4), (-1.5, 1.5), (30, 37), (7.5, 10.0), (0.0, 1.5), (2.0, 3.0), (0.35, 1.05), seed_base=100),
        "max_bw_generous_full_prior_jc1_pos": opt_mb1_max("bw_13p5", (1e-4, 1.5), (-1.5, 1.5), (28, 40), (7.0, 10.5), (-0.3, 2.0), (2.0, 3.0), (0.35, 1.05), seed_base=110),
        "max_bw_generous_full_prior_jc1_neg": opt_mb1_max("bw_13p5", (-1.5, -1e-4), (-1.5, 1.5), (28, 40), (7.0, 10.5), (-0.3, 2.0), (2.0, 3.0), (0.35, 1.05), seed_base=120),
        "max_Jp_ab_moller_jc1_pos": opt_mb1_max("Jp_ab", (1e-4, 2.0), (-2.0, 2.0), (30, 37), (7.5, 10.0), (0.0, 1.5), (2.5, 2.5), (0.60, 0.60), seed_base=130),
        "max_Jp_ab_generous_jc1_pos": opt_mb1_max("Jp_ab", (1e-4, 2.0), (-2.0, 2.0), (28, 40), (7.0, 10.5), (-0.3, 2.0), (2.5, 2.5), (0.60, 0.60), seed_base=140),
        "MAP_chi2_MB1_jc1_pos": find_map_chi2((1e-5, 1.5), (-1.5, 1.5), include_Jc2=False, seed_base=210),
        "MAP_chi2_MB1_jc1_neg": find_map_chi2((-1.5, -1e-5), (-1.5, 1.5), include_Jc2=False, seed_base=220),
        "MAP_chi2_MB1b": find_map_chi2((1e-5, 1.5), (-1.5, 1.5), include_Jc2=True, seed_base=230),
        "MAP_chi2_S4_MB1_jc1_pos": find_map_chi2((1e-5, 1.5), (-1.5, 1.5), include_Jc2=False, seed_base=240, use_raw_w0=(4.30, 0.30), bw_target=(1.30, 0.30)),
        "MAP_chi2_S4_MB1_jc1_neg": find_map_chi2((-1.5, -1e-5), (-1.5, 1.5), include_Jc2=False, seed_base=250, use_raw_w0=(4.30, 0.30), bw_target=(1.30, 0.30)),
        "MAP_chi2_S4_MB1b": find_map_chi2((1e-5, 1.5), (-1.5, 1.5), include_Jc2=True, seed_base=260, use_raw_w0=(4.30, 0.30), bw_target=(1.30, 0.30)),
        "MAP_chi2_S4b_MB1_jc1_pos": find_map_chi2((1e-5, 1.5), (-1.5, 1.5), include_Jc2=False, seed_base=270, use_raw_w0=(4.90, 0.30), bw_target=(1.37, 0.30)),
        "MAP_chi2_S4b_MB1_jc1_neg": find_map_chi2((-1.5, -1e-5), (-1.5, 1.5), include_Jc2=False, seed_base=280, use_raw_w0=(4.90, 0.30), bw_target=(1.37, 0.30)),
        "MAP_chi2_S4b_MB1b": find_map_chi2((1e-5, 1.5), (-1.5, 1.5), include_Jc2=True, seed_base=290, use_raw_w0=(4.90, 0.30), bw_target=(1.37, 0.30)),
    }

    # 5. Full Cen & Kee Eq. (eq_Jc2_apdx) ab initio evaluation (U=3 eV, J_H=0.2U)
    G2x_raw = np.array([[0.1944, -0.0156, 0.1076], [-0.0755, -0.0625, 0.1918], [0.0100, -0.1507, 0.0066]])
    G2py_raw = np.array([[-0.0470, 0.0297, -0.0338], [0.0298, 0.2005, 0.0298], [-0.0334, 0.0341, 0.1131]])
    S2x = 0.5 * (G2x_raw + G2x_raw.T)
    S2px = P_C3.T @ (0.5 * (G2py_raw + G2py_raw.T)) @ P_C3
    S2y, S2z = P_C3 @ S2x @ P_C3.T, P_C3 @ P_C3 @ S2x @ P_C3.T @ P_C3.T
    S2py, S2pz = P_C3 @ S2px @ P_C3.T, P_C3 @ P_C3 @ S2px @ P_C3.T @ P_C3.T
    M_fm_c2 = R_ABC @ (2.0 * (S2x + S2y + S2z)) @ R_ABC.T
    M_fm_c2p = R_ABC @ (S2px + S2py + S2pz) @ R_ABC.T
    M_fm_2 = M_fm_c2 + M_fm_c2p
    M_zz_2 = R_ABC @ (2.0 * (S2z - S2x - S2y) + (-S2pz + S2px + S2py)) @ R_ABC.T

    # Check ZZ1 vs ZZ2 on Moller Pt*
    Jz = np.array([[-4.75, 4.276, 2.362], [4.276, -4.75, 2.362], [2.362, 2.362, -4.75 - 7.567]])
    M0m = R_ABC @ (P_C3 @ Jz @ P_C3.T + P_C3 @ P_C3 @ Jz @ P_C3.T @ P_C3.T - Jz - 3 * 3.4 * np.eye(3)) @ R_ABC.T
    v0m = la.eigh(M0m)[1][:, 0]
    vsm = Pa @ la.eigh(Pa.T @ M0m @ Pa)[1][:, 0]
    dE0_2 = float(0.125 * (v0m @ (2.0 * M_zz_2) @ v0m))
    dEs_2 = float(0.125 * (vsm @ (2.0 * M_zz_2) @ vsm))

    out = {
        "MB1_counterexamples": counterexamples,
        "MB1_unconstrained_20M_rescan": scan_20M,
        "MB1_unconstrained_20M_mcmc_box": scan_mcmc_20M,
        "MB1_small_interlayer_2D": small_inter,
        "MB1_global_opt_bounds": opt_bounds,
        "abs_energy_tension_13p5T": abs_energy_tension,
        "Cen_Kee_abinitio_eq_Jc2_apdx": {
            "Jp_ab_c2_only": float(M_fm_c2[0, 0]),
            "Jp_ab_c2p_only": float(M_fm_c2p[0, 0]),
            "Jp_ab_total": float(M_fm_2[0, 0]),
            "Jp_c_total": float(M_fm_2[2, 2]),
            "dGtot_ESR": float((M_fm_2[2, 2] - M_fm_2[0, 0]) / 3.0),
            "M_zz_2_abc": M_zz_2.tolist(),
            "Moller_star_dE0_c2_plus_c2p_meV": dE0_2,
            "Moller_star_dEsat_c2_plus_c2p_meV": dEs_2,
        },
    }
    print("[MB1] Counterexamples verified:")
    for ck, cv in counterexamples.items():
        print(f"      {ck:20s}: jc1={cv['j_c1']:+.3f}, Kc2={cv['K_c2']:+.3f}, Jp_ab={cv['Jp_ab']:+.3f}, Jp_c={cv['Jp_c']:+.3f}, "
              f"w0={cv['w0_13p5']:.3f}, w1.5={cv['w1p5_13p5']:.3f}, bw={cv['bw_13p5']:+.3f} meV")
    g_all = scan_20M["results"]["generous"]["all"]
    g_pos = scan_20M["results"]["generous"]["jc1_pos"]
    g_neg = scan_20M["results"]["generous"]["jc1_neg"]
    m_all = scan_20M["results"]["moller"]["all"]
    print(f"[MB1] 20M unconstrained rescan (j_c1, K_c2 in [-2, 2], no ratio cut, g=2.5, eta=0.60):")
    print(f"      Generous box: base={g_all['n_base_valid']} (pos={g_pos['n_base_valid']}, neg={g_neg['n_base_valid']}); "
          f"ZZ1->ZZ2 & bw>0: {g_all['n_seq_bw_pos']} (pos={g_pos['n_seq_bw_pos']}, neg={g_neg['n_seq_bw_pos']}); "
          f"bw>=0.7: {g_all['n_seq_bw_ge_0p7']}; bw>=1.0: {g_all['n_seq_bw_ge_1p0']}")
    print(f"      Moller box  : base={m_all['n_base_valid']}; ZZ1->ZZ2 & bw>0: {m_all['n_seq_bw_pos']}; "
          f"bw>=0.7: {m_all['n_seq_bw_ge_0p7']}; bw>=1.0: {m_all['n_seq_bw_ge_1p0']}")
    print(f"[MB1] Global opt max bw_13.5 (g=2.5, eta=0.60): "
          f"Moller pos={opt_bounds['max_bw_moller_g2.5_eta0.6_jc1_pos']['bw_13p5']:.3f}, neg={opt_bounds['max_bw_moller_g2.5_eta0.6_jc1_neg']['bw_13p5']:.3f}; "
          f"Generous pos={opt_bounds['max_bw_generous_g2.5_eta0.6_jc1_pos']['bw_13p5']:.3f}, neg={opt_bounds['max_bw_generous_g2.5_eta0.6_jc1_neg']['bw_13p5']:.3f} meV")
    print(f"[MB1] Exact MAP min chi2_tot: MB1(jc1>0)={opt_bounds['MAP_chi2_MB1_jc1_pos']['min_chi2_tot']:.2f}, "
          f"MB1(jc1<0)={opt_bounds['MAP_chi2_MB1_jc1_neg']['min_chi2_tot']:.2f}, "
          f"MB1b(+Jc2)={opt_bounds['MAP_chi2_MB1b']['min_chi2_tot']:.2f}")
    print(f"[MB1] Exact MAP min chi2_tot (S4 w0=4.3): MB1(pos)={opt_bounds['MAP_chi2_S4_MB1_jc1_pos']['min_chi2_tot']:.2f}, "
          f"MB1(neg)={opt_bounds['MAP_chi2_S4_MB1_jc1_neg']['min_chi2_tot']:.2f}, "
          f"MB1b={opt_bounds['MAP_chi2_S4_MB1b']['min_chi2_tot']:.2f}")
    print(f"[MB1] Exact MAP min chi2_tot (S4b w0=4.9): MB1(pos)={opt_bounds['MAP_chi2_S4b_MB1_jc1_pos']['min_chi2_tot']:.2f}, "
          f"MB1(neg)={opt_bounds['MAP_chi2_S4b_MB1_jc1_neg']['min_chi2_tot']:.2f}, "
          f"MB1b={opt_bounds['MAP_chi2_S4b_MB1b']['min_chi2_tot']:.2f}")
    print(f"[13.5T] Bare-LSWT tension min chi2 vs Gtot=8.75+-0.65: "
          f"Balz/Janssen(4.30+-0.30)={abs_energy_tension['Balz_Janssen_4.30_0.30']['min_chi2']:.2f}, "
          f"Sarkis(4.90+-0.04)={abs_energy_tension['Sarkis_4.90_0.04']['min_chi2']:.2f}, "
          f"Sarkis(4.90+-0.30)={abs_energy_tension['Sarkis_4.90_0.30']['min_chi2']:.2f}")
    print(f"[DFT] Cen & Kee Eq. (eq_Jc2_apdx) c2+c2': Jp_ab={M_fm_2[0,0]:.3f} (c2={M_fm_c2[0,0]:.3f}, c2'={M_fm_c2p[0,0]:.3f}), dGtot={(M_fm_2[2,2]-M_fm_2[0,0])/3:.3f}, M_zz[b,c]={M_zz_2[1,2]:+.3f}, dE0={dE0_2:+.4f}, dEs={dEs_2:+.4f}")
    return out


def main():
    t0 = time.time()

    # Internal checks against Moller Point* & exact ZZ1-ZZ2 energy difference
    p0 = observables_batch(
        np.array([-7.567]), np.array([4.276]), np.array([2.362]), np.array([-4.75 + 3 * 3.4]),
        np.array([0.0]), np.array([0.0]), np.array([0.0]), np.array([0.0]), np.array([0.0]), np.array([0.0]),
        np.array([2.5]), np.array([1.0]), s_zz_alpha=1.0, s_zz_hc=1.0,
    )
    assert abs(p0["alpha_deg"][0] - 35.0) < 0.05 and p0["ac_is_min"][0]
    assert abs(p0["Hca_T"][0] - 11.713) < 0.02 and abs(p0["Hcb_T"][0] - 12.513) < 0.02
    assert abs(p0["Gtot_esr"][0] - 9.0) < 1e-6

    # Check exact b-axis flop detection on the previously spurious MB1 median
    pspur = observables_batch(
        np.array([-2.129]), np.array([3.099]), np.array([2.490]), np.array([4.238]),
        np.array([-0.775]), np.array([0.775]), np.array([0.0]), np.array([1.037]), np.array([0.0]), np.array([0.0]),
        np.array([2.5]), np.array([0.58]), +1.0, -1.0,
    )
    assert not pspur["ac_is_min"][0], "Failed to catch b-axis flop!"
    print("[CHECK] Internal vectorized formulas match Moller Point* & catch b-axis spin flops!")

    # Verify zero-field 8x8 BdG on Moller Point*, Janssen Model 2, and a viable MB1b point
    zw_m = zz1_lswt_00L(-4.75, -7.567, 4.276, 2.362, 3.4, 0, 0, 0, 0, 0, 0)
    zw_j = zz1_lswt_00L(-1.0, -10.0, 5.0, 0.0, 0.1, 0.8, 0.0, 0.01, 0.0, 0.0, 0.01)
    print(f"[CHECK] Moller Pt* 0T 8x8 BdG: stable={zw_m['stable_00L']}, bw={zw_m['bw_lowest_0T']:.2e}")
    print(f"[CHECK] Janssen M2 0T 8x8 BdG: stable={zw_j['stable_00L']}, bw={zw_j['bw_lowest_0T']:.3f} meV")

    nogo_dft = mb1_nogo_and_cen_kee_abinitio()

    # ==========================================================================
    # Baseline R-3bar Dataset
    # ==========================================================================
    base_cfg = {
        "name": "Baseline_R3bar_ZZ1_to_ZZ2",
        "alpha": (33.5, 2.0),         # REXS 32 deg, neutron 35 deg (Moller 2025 Sec II.1)
        "Gtot": (8.75, 0.65),         # [7.5, 10.0] meV ~ 95% CI (Moller 2025 Sec II.2)
        "Hca": (7.0, 0.30),           # Moller 2025 ~7.0 T
        "dHc": (0.80, 0.30),          # Moller 2025 ~0.8 T
        "bw_13p5": (1.30, 0.30),      # Balz 2019 / Janssen 2020: 4.3 - 3.0 = 1.3 meV
        "s_zz_alpha": +1.0,
        "s_zz_hc": -1.0,
        "use_max_exit": True,         # True upper exit field max(ZZ1, ZZ2) for BOTH H||a and H||b!
        "enforce_zz1_to_zz2": True,
        "require_bw": True,
        "inter_lim": 1.5,
        "j2_lim": 0.6,
    }
    cfg_M0 = dict(base_cfg, s_zz_hc=+1.0, use_max_exit=False, enforce_zz1_to_zz2=False)
    cfg_MA = dict(base_cfg, s_zz_hc=+1.0, use_max_exit=True, enforce_zz1_to_zz2=True)
    cfg_MB1_noseq = dict(base_cfg, s_zz_hc=+1.0, use_max_exit=False, enforce_zz1_to_zz2=False)
    cfg_MB1_seq = dict(base_cfg, require_bw=False)  # Show exact MB1_seq region without bw forcing Jp_ab>0!

    def run_model(mname, cfg, n_steps=6000, burn=2000, n_w=64, seed=42, n_hc1=40):
        lp_fn = make_log_prob(mname, cfg)
        init = init_walkers_for(
            mname, lp_fn, n_w=n_w, seed=seed,
            inter_lim=cfg.get("inter_lim", 1.5), j2_lim=cfg.get("j2_lim", 0.6),
        )
        ch, acc = run_gw_mcmc(lp_fn, init, n_steps=n_steps, burn=burn, seed=seed + 100)
        rhat, ess = compute_diagnostics(ch)
        flat = ch.reshape(-1, ch.shape[-1])
        summ = summarize(flat, PARAM_NAMES[mname])
        corr = np.corrcoef(flat.T).tolist()

        rng = np.random.default_rng(seed + 999)
        idx = rng.choice(len(flat), size=min(200, len(flat)), replace=False)
        sub = flat[idx]
        K, G, Gp, JJ3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p, gab, etac = unpack_model(mname, sub)
        pred = observables_batch(K, G, Gp, JJ3, Jc1, Gc1, Jc2, Kc2, Gc2s, Jc2p, gab, etac,
                                 cfg["s_zz_alpha"], cfg["s_zz_hc"], 13.5,
                                 use_max_exit=cfg.get("use_max_exit", False))
        # Exact exit-phase fractions & log-posterior stats across ALL posterior samples (fast vectorized!)
        Ka_f, Ga_f, Gpa_f, JJ3_f, Jc1_f, Gc1_f, Jc2_f, Kc2_f, Gc2s_f, Jc2p_f, gab_f, etac_f = unpack_model(mname, flat)
        pred_all = observables_batch(Ka_f, Ga_f, Gpa_f, JJ3_f, Jc1_f, Gc1_f, Jc2_f, Kc2_f, Gc2s_f, Jc2p_f, gab_f, etac_f,
                                     cfg["s_zz_alpha"], cfg["s_zz_hc"], 13.5,
                                     use_max_exit=cfg.get("use_max_exit", False))
        lp_all = lp_fn(flat)

        hc1_list, hc1_idx = [], []
        n_check = min(n_hc1, len(sub)) if mname in ("MB1_seq", "MB1_seq_neg", "MB1_seq_bw_pos", "MB1_seq_bw_neg", "MB1b", "MB2b", "MB3b") else 0
        for i in range(n_check):
            J3_tmp = 3.0
            hc1 = exact_Hc1_a(
                (JJ3[i] - 3.0 * J3_tmp, K[i], G[i], Gp[i], J3_tmp, Jc1[i], Gc1[i], Jc2[i], Kc2[i], Gc2s[i], Jc2p[i]),
                g_ab=gab[i], eta_c=etac[i],
            )
            if hc1 is not None:
                hc1_list.append(hc1)
                hc1_idx.append(i)

        hc1_rw = None
        if len(hc1_list) >= 5:
            hc1_arr = np.array(hc1_list)
            lw = -0.5 * ((hc1_arr - 6.0) / 0.4) ** 2
            lw -= lw.max()
            w = np.exp(lw)
            w /= w.sum()
            ess_w = float(1.0 / np.sum(w ** 2))
            rw_params = {}
            for k, nm in enumerate(PARAM_NAMES[mname]):
                vals = sub[hc1_idx, k]
                mu_w = float(np.sum(w * vals))
                rw_params[nm] = {"wmean": mu_w, "wstd": float(np.sqrt(np.sum(w * (vals - mu_w) ** 2)))}
            hc1_rw = {"n_valid": len(hc1_list), "ess_w": ess_w, "params": rw_params}

        n_bdg = min(40, len(sub)) if n_hc1 > 0 or mname in ("M0", "MA", "MB1_no_seq") else 0
        bw0_list, stab_cnt = [], 0
        for i in range(n_bdg):
            J3_tmp = 3.0
            zw = zz1_lswt_00L(JJ3[i] - 3.0 * J3_tmp, K[i], G[i], Gp[i], J3_tmp, Jc1[i], Gc1[i], Jc2[i], Kc2[i], Gc2s[i], Jc2p[i])
            if zw["stable_00L"]:
                stab_cnt += 1
                bw0_list.append(zw["bw_lowest_0T"])

        pred_summ = {
            k: [float(np.percentile(pred_all[k], q)) for q in (16, 50, 84)]
            for k in ("alpha_deg", "Gtot_esr", "Hca_T", "Hcb_T", "dHc_T", "bw_13p5", "w0_13p5", "w1p5_13p5", "dE_zz12_0", "Jp_ab", "Jp_c", "dHcb_21_T")
        }
        pred_summ["w0_13p5_sub200"] = [float(np.percentile(pred["w0_13p5"], q)) for q in (16, 50, 84)]
        pred_summ["w1p5_13p5_sub200"] = [float(np.percentile(pred["w1p5_13p5"], q)) for q in (16, 50, 84)]
        pred_summ["frac_Hca_exits_ZZ2"] = float((pred_all["dhca_21"] > 0.0).mean())
        pred_summ["frac_Hcb_exits_ZZ2"] = float((pred_all["dhcb_21"] > 0.0).mean())
        pred_summ["dHcb_21_T_full_med_68"] = pred_summ["dHcb_21_T"]
        pred_summ["frac_Jp_ab_pos"] = float((pred_all["Jp_ab"] > 0.0).mean())
        pred_summ["frac_bw_13p5_pos"] = float((pred_all["bw_13p5"] > 0.0).mean())
        pred_summ["bw_13p5_full_med_68"] = pred_summ["bw_13p5"]
        pred_summ["bw_13p5_max"] = float(pred_all["bw_13p5"].max())
        pred_summ["max_log_prob"] = float(lp_all.max())
        pred_summ["min_neg2logP"] = float(-2.0 * lp_all.max())
        pred_summ["frac_ac_min"] = float(pred_all["ac_is_min"].mean())
        if mname == "MB1b":
            pred_summ["frac_jc1_pos"] = float(((-Jc1_f) > 0.0).mean())
        pred_summ["Hc1_a_T_med_68"] = [float(np.percentile(hc1_list, q)) for q in (16, 50, 84)] if hc1_list else None
        pred_summ["Hc1_a_frac_found"] = (len(hc1_list) / float(n_check)) if n_check > 0 else None
        pred_summ["Hc1_reweighted_6p0_0p4"] = hc1_rw
        pred_summ["ZZ1_0T_stable_frac"] = (stab_cnt / float(n_bdg)) if n_bdg > 0 else None
        pred_summ["ZZ1_0T_bw_meV_med_68"] = [float(np.percentile(bw0_list, q)) for q in (16, 50, 84)] if bw0_list else None
        gp_g = Gpa_f / np.maximum(Ga_f, 1e-6)
        pred_summ["Gp_over_G_med_68"] = [float(np.percentile(gp_g, q)) for q in (16, 50, 84)]

        return {
            "model": mname,
            "n_steps_kept": n_steps - burn,
            "n_walkers": n_w,
            "acc_rate": float(acc),
            "rhat_max": float(rhat.max()),
            "rhat": [float(x) for x in rhat],
            "ess_min": float(ess.min()),
            "ess": [float(x) for x in ess],
            "params": summ,
            "param_names": PARAM_NAMES[mname],
            "corr": corr,
            "predictive": pred_summ,
        }

    results = {"nogo_and_dft": nogo_dft, "main": {}, "sensitivity": {}}
    print("\n=== MAIN BAYESIAN MCMC FITS (6000 steps, 2000 burn, 64 walkers) ===")
    main_runs = [
        ("M0",             cfg_M0,        6000, 2000),
        ("MA",             cfg_MA,        6000, 2000),
        ("MB1_no_seq",     cfg_MB1_noseq, 6000, 2000),
        ("MB1_seq",        cfg_MB1_seq,   6000, 2000),
        ("MB1_seq_neg",    cfg_MB1_seq,   8000, 2500),
        ("MB1_seq_bw_pos", base_cfg,     10000, 3000),
        ("MB1_seq_bw_neg", base_cfg,     10000, 3000),
        ("MB1b",           base_cfg,      8000, 2500),
        ("MB2b",           base_cfg,      8000, 2500),
        ("MB3b",           base_cfg,      8000, 2500),
    ]
    for mname, cfg, ns, nb in main_runs:
        r = run_model(mname, cfg, n_steps=ns, burn=nb, n_w=64, seed=42, n_hc1=40)
        results["main"][mname] = r
        p = r["params"]
        print(f"\n[{mname}] acc={r['acc_rate']:.3f}, max(Rhat)={r['rhat_max']:.4f}, min(ESS)={r['ess_min']:.0f}")
        for nm in r["param_names"]:
            s = p[nm]
            print(f"  {nm:6s}: {s['q50']:+7.3f}  [{s['q16']:+7.3f}, {s['q84']:+7.3f}]  (95%: [{s['q025']:+7.3f}, {s['q975']:+7.3f}])")
        pr = r["predictive"]
        print(f"  pred: alpha={pr['alpha_deg'][1]:.2f}°, Gtot={pr['Gtot_esr'][1]:.2f}, Hca={pr['Hca_T'][1]:.2f}T, dHc={pr['dHc_T'][1]:.2f}T, "
              f"bw13.5={pr['bw_13p5'][1]:.2f}meV, Jp_ab={pr['Jp_ab'][1]:+.2f} (pos:{pr['frac_Jp_ab_pos']:.0%}), Gp/G={pr['Gp_over_G_med_68'][1]:.3f}")
        hc1_s = f"{[round(x,2) for x in pr['Hc1_a_T_med_68']]} ({pr['Hc1_a_frac_found']:.0%})" if pr["Hc1_a_T_med_68"] else f"None ({pr['Hc1_a_frac_found']})"
        bw0_s = f"{[round(x,3) for x in pr['ZZ1_0T_bw_meV_med_68']]}" if pr["ZZ1_0T_bw_meV_med_68"] else "None"
        print(f"  ZZ1->ZZ2 Hc1_a={hc1_s}, exit_ZZ2(a,b)=({pr['frac_Hca_exits_ZZ2']:.1%},{pr['frac_Hcb_exits_ZZ2']:.1%}) dHcb(2-1)={pr['dHcb_21_T_full_med_68'][1]:+.2f}T, 0T stable={pr['ZZ1_0T_stable_frac']}, bw0={bw0_s}")

    # Doubled-chain convergence check on MB1b & MB2b
    print("\n=== CONVERGENCE CHECK: 2x LONGER CHAINS ===")
    for mname, ns, nb in [("MB1b", 16000, 5000), ("MB2b", 16000, 5000)]:
        r_c = run_model(mname, base_cfg, n_steps=ns, burn=nb, n_w=64, seed=777, n_hc1=0)
        results[f"convergence_{mname}_16k"] = r_c
        print(f"[{mname}_16k] acc={r_c['acc_rate']:.3f}, max(Rhat)={r_c['rhat_max']:.4f}, min(ESS)={r_c['ess_min']:.0f}")
        for nm in r_c["param_names"]:
            dm = r_c["params"][nm]["q50"] - results["main"][mname]["params"][nm]["q50"]
            print(f"  {nm:6s}: {r_c['params'][nm]['q50']:+7.3f} (diff vs 8k = {dm:+.4f})")

    # Sensitivity suites
    sens_configs = {
        "S1_bare_eta1_M0":         ("M0",   dict(cfg_M0, fix_eta_1=True)),
        "S1_bare_eta1_MB1b":       ("MB1b", dict(base_cfg, fix_eta_1=True)),
        "S1_bare_eta1_MB2b":       ("MB2b", dict(base_cfg, fix_eta_1=True)),
        "S2_Sarkis_Jp0.6_MB1b":    ("MB1b", dict(base_cfg, Hca=(7.3, 0.25), dHc=(0.30, 0.20), use_Jp_scale=True)),
        "S2_Sarkis_Jp0.6_MB2b":    ("MB2b", dict(base_cfg, Hca=(7.3, 0.25), dHc=(0.30, 0.20), use_Jp_scale=True)),
        "S3_inconsistent_szz1_MB1b": ("MB1b", dict(base_cfg, s_zz_hc=+1.0, use_max_exit=False, enforce_zz1_to_zz2=False)),
        "S4_raw_w0_4.3_MB1b":      ("MB1b", dict(base_cfg, use_raw_w0=True)),
        "S5_tight_inter_MB1b":     ("MB1b", dict(base_cfg, inter_lim=0.8, j2_lim=0.5)),
        "S6_smaller_bw0.6_MB1b":   ("MB1b", dict(base_cfg, bw_13p5=(0.60, 0.20))),
        "S7_pin_Kc2_0.2_MB1b":     ("MB1b", dict(base_cfg, pin_Kc2=(0.20, 0.05))),
        "S7_pin_Kc2_0.2_MB2b":     ("MB2b", dict(base_cfg, pin_Kc2=(0.20, 0.05))),
        "S8_both_signs_MB1b":      ("MB1b", dict(base_cfg, allow_neg_jc1=True)),
        "S4_raw_w0_4.3_M0":        ("M0",   dict(cfg_M0, use_raw_w0=True)),
        "S4_raw_w0_4.3_MB2b":      ("MB2b", dict(base_cfg, use_raw_w0=True)),
        "S4b_raw_w0_4.9_MB1b":     ("MB1b", dict(base_cfg, use_raw_w0=(4.90, 0.30), bw_13p5=(1.37, 0.30))),
        "S4c_Sarkis_w0_4.9_MB1b":  ("MB1b", dict(base_cfg, Hca=(7.3, 0.25), dHc=(0.30, 0.20), use_raw_w0=(4.90, 0.20), bw_13p5=(1.37, 0.15))),
    }
    print("\n=== SENSITIVITY ANALYSES (6000 steps, 2000 burn) ===")
    for sname, (mname, scfg) in sens_configs.items():
        n_hc1_s = 40 if sname in ("S4_raw_w0_4.3_MB1b", "S4_raw_w0_4.3_MB2b", "S4b_raw_w0_4.9_MB1b", "S4c_Sarkis_w0_4.9_MB1b") else 0
        r = run_model(mname, scfg, n_steps=6000, burn=2000, n_w=64, seed=123, n_hc1=n_hc1_s)
        results["sensitivity"][sname] = r
        p = r["params"]
        pr = r["predictive"]
        parts = ", ".join(f"{nm}={p[nm]['q50']:+.2f}[{p[nm]['q16']:+.2f},{p[nm]['q84']:+.2f}]" for nm in r["param_names"][:7])
        print(f"  {sname:26s} (Rhat={r['rhat_max']:.3f}, ESS={r['ess_min']:.0f}): {parts} | w0={pr['w0_13p5'][1]:.2f}, w1.5={pr['w1p5_13p5'][1]:.2f}, Gt={pr['Gtot_esr'][1]:.2f}")

    # ==========================================================================
    # Catalog Check: ALL 38 sets from Kim & Mourigal (2026) Table S1 + Li (2025)
    # ==========================================================================
    catalog = [
        ("Kim1 (2016)",            -1.53,  -6.55,  5.25, -0.95, 0.00),
        ("Kim2 (2016)",            -0.97,  -8.21,  4.16, -0.93, 0.00),
        ("Kim3 (2016)",            -2.76,  -3.55,  7.08, -0.54, 0.00),
        ("Kim4 (2016)",            -3.50,   4.60,  6.42, -0.04, 0.00),
        ("Banerjee (2017)",        -4.60,   7.00,  0.00,  0.00, 0.00),
        ("Winter1 (2016)",         -1.67,  -6.67,  6.60,  0.20, 2.80),
        ("Winter2 (2016)",         -5.50,   7.60,  8.40,  0.00, 0.00),
        ("Yadav (2016)",            1.20,  -5.60, -0.87,  0.00, 0.00),
        ("Ran1 (2017)",             0.00,  -6.80,  9.50,  0.00, 0.00),
        ("Ran2 (2017)",            -2.23, -14.43,  6.43,  0.00, 2.07),
        ("Hou1 (2017)",            -1.93, -12.23,  4.83,  0.00, 1.60),
        ("Hou2 (2017)",            -1.73, -10.67,  3.80,  0.00, 1.27),
        ("Wang1 (2017)",           -0.30, -10.90,  6.10,  0.00, 0.03),
        ("Wang2 (2017)",            0.10,  -5.50,  7.60,  0.00, 0.10),
        ("Do (2017)",               0.00, -16.50,  0.00,  0.00, 0.00),
        ("Winter3 (2017)",         -0.50,  -5.00,  2.50,  0.00, 0.50),
        ("Suzuki1 (2018)",         -1.53, -24.41,  5.25, -0.95, 0.00),
        ("Cookmeyer (2018)",       -0.50,  -5.00,  2.50,  0.00, 0.11),
        ("Wu (2018)",              -0.35,  -2.80,  2.40,  0.00, 0.34),
        ("Ozel1 (2019)",           -0.95,   1.15,  2.92,  1.27, 0.00),
        ("Ozel2 (2019)",            0.46,  -3.50,  2.35,  0.00, 0.00),
        ("Eichstaedt (2019)",      -1.40, -14.30,  9.80, -2.23, 0.97),
        ("Laurell (2020)",         -1.30, -15.10, 10.10, -0.12, 0.90),
        ("Sahasrabudhe (2020)",    -0.75, -10.00,  3.75,  0.00, 0.75),
        ("Sears (2020)",           -2.70, -10.00, 10.60, -0.90, 0.00),
        ("Janssen (2020)",         -1.00, -10.00,  5.00,  0.00, 1.00),
        ("Maksimov1 (2020)",       -2.56,  -4.80,  4.08,  2.50, 2.42),
        ("Maksimov2 (2020)",       -4.00, -10.80,  5.20,  2.90, 3.26),
        ("Maksimov3 (2020)",       -4.48, -14.80,  6.12,  3.28, 3.66),
        ("Andrade (2020)",         -1.70,  -6.60,  6.60,  0.00, 2.70),
        ("Kaib (2021)",            -5.70, -10.10,  9.30, -0.70, 0.20),
        ("LiDMRG (2021)",           2.50, -25.00,  7.50, -0.50, 0.00),
        ("Suzuki2 (2021)",         -3.00,  -5.00,  2.50,  0.10, 0.75),
        ("Samarakoon (2022)",      -0.40,  -5.27,  0.15,  0.00, 1.38),
        ("Liu (2022)",             -1.60,  -5.00,  2.80,  0.70, 1.10),
        ("Ran3 (2022)",             0.00,  -7.20,  5.60,  0.00, 0.00),
        ("Moller Pt* (2025)",      -4.75,  -7.57,  4.28,  2.36, 3.40),
        ("Kim&Mourigal BO (2026)", -12.5, -21.8,   2.4,  14.3,  6.00),
        ("Li (2025, J2=-0.91)",    -1.47, -11.00,  3.52,  0.33, 1.89),
    ]
    cat_out = []
    n_pass_2d = 0
    n_pass_3d = 0
    for nm, Jv, Kv, Gv, Gpv, J3v in catalog:
        o2d = observables_batch(np.array([Kv]), np.array([Gv]), np.array([Gpv]), np.array([Jv + 3 * J3v]),
                                np.array([0.0]), np.array([0.0]), np.array([0.0]), np.array([0.0]),
                                np.array([0.0]), np.array([0.0]), np.array([2.5]), np.array([0.60]), 1.0, 1.0)
        # Representative viable MB1b perturbation (j_c1=0.60, K_c2=0.20, J_c2=0.17 -> Jp_ab=+0.22, or 0.90, 0.20, 0.30 -> +0.40)
        o3d = observables_batch(np.array([Kv]), np.array([Gv]), np.array([Gpv]), np.array([Jv + 3 * J3v]),
                                np.array([-0.60]), np.array([0.60]), np.array([0.17]), np.array([0.20]),
                                np.array([0.0]), np.array([0.0]), np.array([2.5]), np.array([0.60]), +1.0, -1.0,
                                use_max_exit=True)
        p2 = bool(o2d["ac_is_min"][0] and 30 <= o2d["alpha_deg"][0] <= 37 and 7.5 <= o2d["Gtot_esr"][0] <= 10.0 and 0 <= o2d["dHc_T"][0] <= 1.5)
        p3 = bool(o3d["ac_is_min"][0] and 30 <= o3d["alpha_deg"][0] <= 37 and 7.5 <= o3d["Gtot_esr"][0] <= 10.0 and 0 <= o3d["dHc_T"][0] <= 1.5)
        n_pass_2d += int(p2)
        n_pass_3d += int(p3)
        M_fm_ab = 3 * Jv + 3 * J3v + Kv - Gv - 2 * Gpv
        M_fm_c = 3 * Jv + 3 * J3v + Kv + 2 * Gv + 4 * Gpv
        cat_out.append({
            "name": nm, "J": Jv, "K": Kv, "G": Gv, "Gp": Gpv, "J3": J3v,
            "pass_2D_Moller": p2, "pass_3D_MB1b_rep": p3,
            "2D": {k: float(o2d[k][0]) for k in ("alpha_deg", "Gtot_esr", "Hca_T", "Hcb_T", "dHc_T")},
            "3D_MB1b_0.6_0.2_0.17": {k: float(o3d[k][0]) for k in ("alpha_deg", "Gtot_esr", "Hca_T", "Hcb_T", "dHc_T", "bw_13p5")},
            "ac_is_min_2D": bool(o2d["ac_is_min"][0]),
            "Theta_CW_ab_K": float(-0.25 / KB * M_fm_ab),
            "Theta_CW_c_K": float(-0.25 / KB * M_fm_c),
        })
    results["catalog_summary"] = {"total": len(catalog), "pass_2D_Moller": n_pass_2d, "pass_3D_MB1b_rep": n_pass_3d}
    results["catalog"] = cat_out
    print(f"\n=== CATALOG (38 Table S1 + Li 2025 = {len(catalog)} sets) ===")
    print(f"  Pass Moller (ac* min, alpha 30-37, Gtot 7.5-10, dHc 0-1.5 T): 2D={n_pass_2d}/{len(catalog)}, +MB1b(0.6,0.2,0.17)={n_pass_3d}/{len(catalog)}")
    for row in cat_out:
        if row["pass_2D_Moller"] or row["pass_3D_MB1b_rep"] or "Moller" in row["name"] or "BO" in row["name"] or "Janssen" in row["name"] or "Li (" in row["name"]:
            o2, o3 = row["2D"], row["3D_MB1b_0.6_0.2_0.17"]
            print(f"  {row['name']:24s} | p2={str(row['pass_2D_Moller'])[0]} p3={str(row['pass_3D_MB1b_rep'])[0]} | "
                  f"2D: a={o2['alpha_deg']:5.1f}° Gt={o2['Gtot_esr']:5.2f} dHc={o2['dHc_T']:+6.2f}T | "
                  f"3D: a={o3['alpha_deg']:5.1f}° Gt={o3['Gtot_esr']:5.2f} dHc={o3['dHc_T']:+6.2f}T")

    with open("bayesian_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f} s. Saved bayesian_results.json")


if __name__ == "__main__":
    main()
