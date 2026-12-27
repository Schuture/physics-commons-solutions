"""Independent correlated-electron solvers for the bilayer two-orbital model of La3Ni2O7.

Solvers implemented (all paramagnetic, 1 CPU core, exact mirror × C4 symmetry in BA basis):
  1. solve_hf          : Self-consistent Hartree-Fock (supports dc_mode: none, hf_bare, hf_sc).
  2. solve_risb        : Rotationally invariant slave-boson (Gutzwiller) saddle
                         in both 'dimer' (2-site, 4 correlated + 4 bath = 8 modes/spin)
                         and 'single' (1-site, 2 correlated + 2 bath = 4 modes/spin) modes.
                         Ground-state embedding and Fermi-smoothed QP occupations.
  3. solve_ed_cdmft    : Finite-T Exact-Diagonalization Cluster DMFT ('dimer', Nb=0,4,6,8)
                         and single-site ED-DMFT ('single', Nb=4,6) with full Kanamori
                         or density-density interaction and truncated thermal averaging.

All energies in eV. Total filling n_tot = 3.0 per bilayer Ni dimer (1.5 e_g / Ni).
"""
from __future__ import annotations
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq, minimize

from models import (
    make_kgrid_2d_irred,
    make_kgrid_3d_irred,
    build_hk_ba_2d,
    build_hk_ba_3d,
    local_h0_ba,
)
from fock import (
    SectorBasis,
    build_kanamori_terms_ba,
    _canon_terms,
    _popcount_parity,
    lanczos_green_matsubara,
)

ODD_MASK_4 = (1 << 2) | (1 << 3)  # x-, z- have odd mirror parity


def _build_single_site_kanamori_terms(U: float, J: float, Up: float | None = None, kanamori: bool = True):
    """On-site Kanamori interaction on a single Ni site (0: x, 1: z)."""
    if Up is None:
        Up = U - 2.0 * J
    Jsf = J if kanamori else 0.0
    Jph = J if kanamori else 0.0
    raw = [
        (U, (0, 0), (0, 1), (0, 1), (0, 0)),
        (U, (1, 0), (1, 1), (1, 1), (1, 0)),
        (Up, (0, 0), (1, 1), (1, 1), (0, 0)),
        (Up, (1, 0), (0, 1), (0, 1), (1, 0)),
        (Up - J, (0, 0), (1, 0), (1, 0), (0, 0)),
        (Up - J, (0, 1), (1, 1), (1, 1), (0, 1)),
    ]
    if Jsf != 0.0:
        raw.append((-Jsf, (0, 0), (1, 1), (1, 0), (0, 1)))
        raw.append((-Jsf, (1, 0), (0, 1), (0, 0), (1, 1)))
    if Jph != 0.0:
        raw.append((Jph, (0, 0), (0, 1), (1, 1), (1, 0)))
        raw.append((Jph, (1, 0), (1, 1), (0, 1), (0, 0)))
    return _canon_terms(raw)


def hf_self_energy(n_x: float, n_z: float, U: float, J: float, Up: float | None = None) -> tuple[float, float]:
    """Paramagnetic Hartree-Fock self-energy (Sigma_x, Sigma_z) for Kanamori interaction.
    n_x, n_z are TOTAL occupations per Ni site (both spins combined, 0 <= n <= 2).
    """
    if Up is None:
        Up = U - 2.0 * J
    sx = 0.5 * U * n_x + (Up - 0.5 * J) * n_z
    sz = 0.5 * U * n_z + (Up - 0.5 * J) * n_x
    return float(sx), float(sz)


def _get_hk_w(p: dict, nk: int, nkz: int):
    if nkz == 0:
        kx, ky, w = make_kgrid_2d_irred(nk)
        H = build_hk_ba_2d(p, kx, ky)
        kz_list = np.array([0.0])
    else:
        kx, ky, kz, w = make_kgrid_3d_irred(nk, nkz)
        H = build_hk_ba_3d(p, kx, ky, kz)
        kz_list = np.linspace(0.0, np.pi, nkz // 2 + 1)
    return H, w, kz_list


def _fermi(x: np.ndarray, beta: float) -> np.ndarray:
    if beta > 1e4:
        return (x <= 0.0).astype(np.float64)
    z = np.clip(beta * x, -500.0, 500.0)
    return 1.0 / (np.exp(z) + 1.0)


def _eM_zp_from_sigma(p: dict, mu: float, re_sig_zp: float, nkz: int = 0) -> tuple[float, tuple[float, float]]:
    """At M=(pi,pi), x± and z± decouple identically (V=Vp=t_ib1=0).
    Returns eM_zp at kz=0 and (min, max) over kz in [0, pi].
    """
    kz_list = np.array([0.0]) if nkz == 0 else np.linspace(0.0, np.pi, max(17, nkz + 1))
    # Diagonal z+ element at M: Tz(M) + tpz + 2*t_ibc_z*cos(kz) + 2*t_ibc_AB_z*cos(kz)
    Tz_M = -4.0 * p["t1z"] + 4.0 * p["t2z"] + p["ez"]
    e_kz = Tz_M + p["tpz"] + 2.0 * (p["t_ibc_z"] + p["t_ibc_AB_z"]) * np.cos(kz_list) + re_sig_zp - mu
    return float(e_kz[0]), (float(e_kz.min()), float(e_kz.max()))


def solve_hf(
    p: dict,
    U: float,
    J: float,
    Up: float | None = None,
    n_tot: float = 3.0,
    nk: int = 64,
    nkz: int = 0,
    beta: float = 145.0,
    dc_mode: str = "none",
    tol: float = 1e-9,
    max_iter: int = 200,
) -> dict:
    """Self-consistent paramagnetic Hartree-Fock."""
    if Up is None:
        Up = U - 2.0 * J
    H0, w, _ = _get_hk_w(p, nk, nkz)

    def get_obs(sig_x, sig_z):
        H = H0.copy()
        H[:, 0, 0] += sig_x
        H[:, 2, 2] += sig_x
        H[:, 1, 1] += sig_z
        H[:, 3, 3] += sig_z
        ev, vec = np.linalg.eigh(H)
        mu = brentq(lambda m: 2.0 * np.sum(w[:, None] * _fermi(ev - m, beta)) - n_tot, ev.min() - 1.0, ev.max() + 1.0, xtol=1e-12)
        f = _fermi(ev - mu, beta)
        n_orb = 2.0 * np.einsum("k,kob,kb->o", w, np.abs(vec) ** 2, f)
        nx = 0.5 * (n_orb[0] + n_orb[2])
        nz = 0.5 * (n_orb[1] + n_orb[3])
        return mu, n_orb, float(nx), float(nz)

    mu0, _, nx0, nz0 = get_obs(0.0, 0.0)
    dc_x0, dc_z0 = hf_self_energy(nx0, nz0, U, J, Up) if dc_mode == "hf_bare" else (0.0, 0.0)
    nx, nz = nx0, nz0
    sx = sz = 0.0
    for it in range(max_iter):
        sx_new, sz_new = hf_self_energy(nx, nz, U, J, Up)
        if dc_mode == "hf_bare":
            sx_new -= dc_x0
            sz_new -= dc_z0
        elif dc_mode == "hf_sc":
            sx_new = sz_new = 0.0
        sx = 0.5 * sx + 0.5 * sx_new
        sz = 0.5 * sz + 0.5 * sz_new
        mu, n_orb, nx_n, nz_n = get_obs(sx, sz)
        if abs(nx_n - nx) + abs(nz_n - nz) < tol:
            nx, nz = nx_n, nz_n
            break
        nx, nz = nx_n, nz_n
    eM, eM_range = _eM_zp_from_sigma(p, mu, sz, nkz)
    return dict(
        solver="HF",
        U=U, J=J, Up=Up, beta=beta, dc_mode=dc_mode,
        mu=float(mu), n_x=float(nx), n_z=float(nz), n_orb=n_orb.tolist(),
        sig_x=float(sx), sig_z=float(sz),
        d_sig_xz=float(sx - sz),
        eM_zp=eM, eM_zp_range=eM_range,
        gamma_present=(eM > 0.0),
        iters=it + 1,
    )


def solve_risb(
    p: dict,
    U: float,
    J: float,
    Up: float | None = None,
    kanamori: bool = True,
    mode: str = "dimer",
    n_tot: float = 3.0,
    nk: int = 48,
    nkz: int = 0,
    beta: float = 145.0,
    dc_mode: str = "none",
    d_dc_xz: float = 0.0,
    tol: float = 1e-8,
    max_iter: int = 200,
    R_init: np.ndarray | None = None,
    Lam_init: np.ndarray | None = None,
    mix: float = 0.4,
    mu_emb_init: float | None = None,
) -> dict:
    """Rotationally invariant slave-boson (Gutzwiller) solver via root-finding.

    Solves the Lanata et al. (PRX 5, 011008, 2015) saddle-point equations:
      <Phi| d_l† f_l |Phi> = R_l * sqrt(dp_l * (1 - dp_l))
      <Phi| f_l† f_l |Phi> = 1 - dp_l
    fixing the global gauge Lam_0 = h_loc_0 (since shifting all Lam_l by c shifts
    mu by c and E_f = -Lam_c by c, leaving all physics invariant).
    The embedded physical occupation can differ from the QP occupation.
    We report max|<d_l† d_l> - dp_l| explicitly as a consistency check!

    Note: beta=145.0 (~80 K) smoothly matches Ryee et al. / Zhou et al. 2026;
    use beta=1e4 for sharp T=0 (with slightly looser root tol if Fermi step).
    """
    from scipy.optimize import root

    if Up is None:
        Up = U - 2.0 * J
    H0, w, kz_list = _get_hk_w(p, nk, nkz)
    h_loc_avg = np.einsum("k,kij->ij", w, H0)
    h_loc = np.real(np.diag(h_loc_avg)).copy()
    if mode == "single":
        # Crucial: in single-site RISB, interlayer hopping t_perp_z is nonlocal between sites A and B,
        # so it MUST stay in eps_t (just like single-site DMFT includes t_perp_z in Delta_z(iwn)!).
        h_loc_s = np.array([0.5 * (h_loc[0] + h_loc[2]), 0.5 * (h_loc[1] + h_loc[3]),
                            0.5 * (h_loc[0] + h_loc[2]), 0.5 * (h_loc[1] + h_loc[3])])
        eps_t = H0 - np.diag(h_loc_s)[None, :, :]
        h_loc = h_loc_s
    else:
        eps_t = H0 - np.diag(h_loc)[None, :, :]

    # Bare U=0 occupations for hf_bare DC
    ev0, vec0 = np.linalg.eigh(H0)
    mu0 = brentq(lambda m: 2.0 * np.sum(w[:, None] * _fermi(ev0 - m, beta)) - n_tot, ev0.min() - 1.0, ev0.max() + 1.0, xtol=1e-12)
    f0 = _fermi(ev0 - mu0, beta)
    n_orb0 = 2.0 * np.einsum("k,kob,kb->o", w, np.abs(vec0) ** 2, f0)
    nx0, nz0 = 0.5 * (n_orb0[0] + n_orb0[2]), 0.5 * (n_orb0[1] + n_orb0[3])
    dc_x0, dc_z0 = hf_self_energy(nx0, nz0, U, J, Up) if dc_mode == "hf_bare" else (0.0, 0.0)

    if mode == "dimer":
        M = 8
        odd_mask = (1 << 2) | (1 << 3) | (1 << 6) | (1 << 7)
        terms = build_kanamori_terms_ba(U, J, Up, kanamori=kanamori)
        bases = [SectorBasis(M, 4, 4, parity=par, odd_mask=odd_mask) for par in (0, 1)]
        H_ints = [b.build_interaction_csr(terms) for b in bases]
    elif mode == "single":
        M = 4
        terms = _build_single_site_kanamori_terms(U, J, Up, kanamori=kanamori)
        bases = [SectorBasis(M, 2, 2, parity=None, odd_mask=0)]
        H_ints = [bases[0].build_interaction_csr(terms)]
    else:
        raise ValueError(mode)

    v_cache = [None, None]
    last_info = {}

    def unpack(x):
        if mode == "dimer":
            R = np.clip(x[:4], 1e-4, 1.05)
            # Gauge: fix Lam[0] = h_loc[0]; x[4:7] = Lam[1:4]; x[7] = mu_emb (chemical potential inside H_emb!)
            Lam = np.array([h_loc[0], x[4], x[5], x[6]], dtype=np.float64)
            mu_emb = float(x[7])
        else:
            Rx, Rz = np.clip(x[0], 1e-4, 1.05), np.clip(x[1], 1e-4, 1.05)
            R = np.array([Rx, Rz, Rx, Rz])
            dz = x[2]
            Lam = h_loc + np.array([0.0, dz, 0.0, dz], dtype=np.float64)
            mu_emb = float(x[3])
        return R, Lam, mu_emb

    def residual(x):
        R, Lam, mu_emb = unpack(x)
        Hqp = eps_t * (R[:, None] * R[None, :])[None, :, :]
        Hqp[:, np.arange(4), np.arange(4)] += Lam[None, :]
        ev, vec = np.linalg.eigh(Hqp)
        mu = brentq(lambda m: 2.0 * np.sum(w[:, None] * _fermi(ev - m, beta)) - n_tot, ev.min() - 2.0, ev.max() + 2.0, xtol=1e-12)
        f = _fermi(ev - mu, beta)
        dp = np.clip(np.einsum("k,klb,kb->l", w, np.abs(vec) ** 2, f), 1e-6, 1.0 - 1e-6)
        ev_rho = np.einsum("k,klb,kb->l", w, np.abs(vec) ** 2, ev * f)
        tR = (ev_rho - Lam * dp) / np.maximum(np.abs(R), 1e-6)
        sq = np.sqrt(dp * (1.0 - dp))
        D = tR / sq
        # Exact Lanata (2015) Lagrange multiplier: Lam_c uses (Lam - mu) and H_emb uses (h_loc_eff - mu_emb).
        # Because shifting mu_emb adjusts total N_d on the impurity (which is NOT fixed by Lam[0]=h_loc[0]!),
        # all 4 nf_imp == 1 - dp equations are independent!
        Lam_c = -(Lam - mu) + D * R * (2.0 * dp - 1.0) / sq

        nx = 0.5 * (2.0 * dp[0] + 2.0 * dp[2])
        nz = 0.5 * (2.0 * dp[1] + 2.0 * dp[3])
        if dc_mode == "hf_sc":
            dc_x, dc_z = hf_self_energy(nx, nz, U, J, Up)
        elif dc_mode == "hf_bare":
            dc_x, dc_z = dc_x0, dc_z0
        else:
            dc_x = dc_z = 0.0
        dc_vec = np.array([dc_x + 0.5 * d_dc_xz, dc_z - 0.5 * d_dc_xz, dc_x + 0.5 * d_dc_xz, dc_z - 0.5 * d_dc_xz])
        h_loc_eff = h_loc - dc_vec - mu_emb

        if mode == "dimer":
            h_emb = np.zeros((8, 8), dtype=np.float64)
            for l in range(4):
                h_emb[l, l] = h_loc_eff[l]
                h_emb[4 + l, 4 + l] = -Lam_c[l]
                h_emb[l, 4 + l] = h_emb[4 + l, l] = D[l]
            best_E = 1e99; second_E = 1e99; best_v = None; best_b = None; best_par = 0
            for par in (0, 1):
                b = bases[par]
                He = b.build_onebody_csr(h_emb) + H_ints[par]
                evals_e, evecs_e = spla.eigsh(He, k=2, which="SA", v0=v_cache[par], tol=1e-11)
                idx = np.argsort(evals_e)
                e0, v0 = float(evals_e[idx[0]]), evecs_e[:, idx[0]]
                e1 = float(evals_e[idx[1]])
                v_cache[par] = v0
                if e0 < best_E:
                    second_E = min(second_E, best_E, e1)
                    best_E, best_v, best_b, best_par = e0, v0, b, par
                else:
                    second_E = min(second_E, e0)
            rdm = best_b.onebody_rdm_up(best_v, orbs=list(range(8)))
            nd_imp = np.real(np.diag(rdm)[:4])
            nf_imp = np.real(np.diag(rdm)[4:])
            df_imp = np.real(np.array([rdm[l, 4 + l] for l in range(4)]))
            # 8 independent equations for 8 unknowns (R0..3, Lam1..3, mu_emb)!
            res_df = df_imp - R * sq
            res_nf = nf_imp - (1.0 - dp)
            res = np.concatenate([res_df, res_nf])
            last_info.update(
                R=R, Lam=Lam, mu=mu, mu_emb=mu_emb, dp=dp, ev=ev, nd_imp=nd_imp, nf_imp=nf_imp,
                df_imp=df_imp, Lam_c=Lam_c, D=D, e_emb=best_E, gap_emb=second_E - best_E,
                parity=best_par, res=res,
            )
            return res
        else:
            h_site_loc = np.array([0.5 * (h_loc_eff[0] + h_loc_eff[2]), 0.5 * (h_loc_eff[1] + h_loc_eff[3])])
            h_site_bare = np.array([0.5 * (h_loc[0] + h_loc[2]), 0.5 * (h_loc[1] + h_loc[3])])
            dp_s = np.array([0.5 * (dp[0] + dp[2]), 0.5 * (dp[1] + dp[3])])
            sq_s = np.sqrt(dp_s * (1.0 - dp_s))
            R_s = R[:2]
            tR_s = np.array([0.5 * (tR[0] + tR[2]), 0.5 * (tR[1] + tR[3])])
            Lam_s = h_site_bare + np.array([0.0, Lam[1] - h_loc[1]]) - mu
            D_s = tR_s / sq_s
            Lam_c_s = -Lam_s + D_s * R_s * (2.0 * dp_s - 1.0) / sq_s
            h_emb = np.zeros((4, 4), dtype=np.float64)
            for l in range(2):
                h_emb[l, l] = h_site_loc[l]
                h_emb[2 + l, 2 + l] = -Lam_c_s[l]
                h_emb[l, 2 + l] = h_emb[2 + l, l] = D_s[l]
            He = (bases[0].build_onebody_csr(h_emb) + H_ints[0]).toarray()
            evals_e, evecs_e = np.linalg.eigh(He)
            v0 = evecs_e[:, 0]
            rdm = bases[0].onebody_rdm_up(v0, orbs=[0, 1, 2, 3])
            nd_s = np.real(np.diag(rdm)[:2])
            nf_s = np.real(np.diag(rdm)[2:])
            df_s = np.real(np.array([rdm[0, 2], rdm[1, 3]]))
            res = np.array([df_s[0] - R_s[0] * sq_s[0], df_s[1] - R_s[1] * sq_s[1],
                            nf_s[0] - (1.0 - dp_s[0]), nf_s[1] - (1.0 - dp_s[1])])
            last_info.update(
                R=R, Lam=Lam, mu=mu, mu_emb=mu_emb, dp=dp, ev=ev,
                nd_imp=np.array([nd_s[0], nd_s[1], nd_s[0], nd_s[1]]),
                nf_imp=np.array([nf_s[0], nf_s[1], nf_s[0], nf_s[1]]),
                df_imp=np.array([df_s[0], df_s[1], df_s[0], df_s[1]]),
                Lam_c=np.array([Lam_c_s[0], Lam_c_s[1], Lam_c_s[0], Lam_c_s[1]]),
                D=np.array([D_s[0], D_s[1], D_s[0], D_s[1]]),
                e_emb=float(evals_e[0]), gap_emb=float(evals_e[1] - evals_e[0]),
                parity=-1, res=res,
            )
            return res

    # Initial guess (with smart HF guess for mu_emb!)
    if R_init is None:
        R0 = np.array([0.9, 0.85, 0.9, 0.85]) if U > 0 else np.ones(4)
    else:
        R0 = np.asarray(R_init, dtype=np.float64)
    if Lam_init is None:
        L0 = h_loc.copy()
    else:
        L0 = np.asarray(Lam_init, dtype=np.float64)
    sx0, sz0 = hf_self_energy(nx0, nz0, U, J, Up)
    if dc_mode == "hf_bare":
        sx0 = sz0 = 0.0
    elif dc_mode == "hf_sc":
        sx0 = sz0 = 0.0
    mu_emb0 = mu0 + 0.5 * (sx0 + sz0) if mu_emb_init is None else mu_emb_init

    if mode == "dimer":
        L0 = L0 - (L0[0] - h_loc[0])
        x0 = np.array([R0[0], R0[1], R0[2], R0[3], L0[1], L0[2], L0[3], mu_emb0], dtype=np.float64)
    else:
        x0 = np.array([0.5 * (R0[0] + R0[2]), 0.5 * (R0[1] + R0[3]), (L0[1] - h_loc[1]) - (L0[0] - h_loc[0]), mu_emb0], dtype=np.float64)

    sol = root(residual, x0, method="hybr", tol=tol, options={"maxfev": max_iter * 8})
    # Evaluate once at sol.x to ensure last_info matches sol.x exactly
    r_final = residual(sol.x)
    err = float(np.max(np.abs(r_final)))
    converged = err < max(tol * 100.0, 1e-6)
    if not converged:
        # Retry with LM from same x0 (or slightly smaller R)
        x_alt = x0.copy()
        x_alt[: (4 if mode == "dimer" else 2)] *= 0.75
        sol2 = root(residual, x_alt, method="lm", tol=tol, options={"maxiter": max_iter * 8})
        r2 = residual(sol2.x)
        if float(np.max(np.abs(r2))) < err:
            sol, r_final, err = sol2, r2, float(np.max(np.abs(r2)))
            converged = err < max(tol * 100.0, 1e-6)
        else:
            # LM left last_info at the rejected trial. Restore the chosen root.
            r_final = residual(sol.x)
            err = float(np.max(np.abs(r_final)))
            converged = err < max(tol * 100.0, 1e-6)

    R = last_info["R"]
    Lam = last_info["Lam"]
    mu = last_info["mu"]
    dp = last_info["dp"]
    ev = last_info["ev"]
    nd_imp = last_info["nd_imp"]
    Z = R ** 2
    err_n = float(np.max(np.abs(nd_imp - dp)))
    sig_eff = (Lam - mu) / np.maximum(Z, 1e-8) - h_loc
    Tz_M = -4.0 * p["t1z"] + 4.0 * p["t2z"] + p["ez"]
    eps_t_zp_M = (Tz_M + p["tpz"]) - h_loc[1]
    eM_qp_kz = Z[1] * (eps_t_zp_M + 2.0 * (p["t_ibc_z"] + p["t_ibc_AB_z"]) * np.cos(kz_list)) + (Lam[1] - mu)
    eM_phys_kz = eM_qp_kz / max(Z[1], 1e-8)
    e_band0_max_qp = float(ev[:, 0].max() - mu)

    return dict(
        solver=f"RISB-{mode}", beta=beta,
        U=U, J=J, Up=Up, kanamori=kanamori, dc_mode=dc_mode, d_dc_xz=d_dc_xz,
        converged=converged, iters=int(sol.nfev), err=err, err_n=err_n,
        mu=float(mu),
        R=R.tolist(), Z=Z.tolist(), Lam=Lam.tolist(), mu_emb=float(last_info["mu_emb"]),
        n_orb_ba=(2.0 * dp).tolist(),
        nd_imp_ba=(2.0 * nd_imp).tolist(),
        nf_imp_ba=(2.0 * last_info["nf_imp"]).tolist(),
        n_x=float(dp[0] + dp[2]),
        n_z=float(dp[1] + dp[3]),
        sig_eff_minus_mu=sig_eff.tolist(),
        d_sig_z_pm=float(sig_eff[3] - sig_eff[1]),
        d_sig_x_pm=float(sig_eff[2] - sig_eff[0]),
        d_sig_xz=float(0.5 * (sig_eff[0] + sig_eff[2]) - 0.5 * (sig_eff[1] + sig_eff[3])),
        eM_qp=float(eM_qp_kz[0]),
        eM_phys=float(eM_phys_kz[0]),
        eM_phys_range=(float(eM_phys_kz.min()), float(eM_phys_kz.max())),
        e_band0_max_qp=e_band0_max_qp,
        gamma_present=bool(eM_qp_kz[0] > 0.0),
        e_emb=float(last_info["e_emb"]),
        gap_emb=float(last_info["gap_emb"]),
        parity=int(last_info["parity"]),
    )


def _compute_gloc_matsubara(H0: np.ndarray, w: np.ndarray, mu: float, iwn: np.ndarray, Sigma: np.ndarray) -> np.ndarray:
    """Compute diagonal local Green's function G_loc[o, n] for o in 0..3, n in 0..Nw-1.

    Uses exact 2x2 real-symmetric analytical inverse for 2D models (ultra-fast!),
    and batched 4x4 Hermitian inverse for 3D I4/mmm models.
    """
    Nw = len(iwn)
    # Check if block-diagonal (2D)
    is_2d = (np.max(np.abs(H0[:, :2, 2:])) < 1e-14)
    Gloc = np.zeros((4, Nw), dtype=np.complex128)
    if is_2d:
        for blk, (i0, i1) in enumerate(((0, 1), (2, 3))):
            h00 = H0[:, i0, i0][:, None]  # (Nk, 1)
            h11 = H0[:, i1, i1][:, None]
            h01 = np.real(H0[:, i0, i1])[:, None]
            z0 = (iwn + mu - Sigma[i0])[None, :] - h00  # (Nk, Nw)
            z1 = (iwn + mu - Sigma[i1])[None, :] - h11
            det = z0 * z1 - h01 ** 2
            Gloc[i0] = w @ (z1 / det)
            Gloc[i1] = w @ (z0 / det)
    else:
        for n in range(Nw):
            M = -H0.copy()
            diag = iwn[n] + mu - Sigma[:, n]
            for o in range(4):
                M[:, o, o] += diag[o]
            # Vectorized 4x4 inverse in numpy
            Minv = np.linalg.inv(M)
            Gloc[:, n] = np.einsum("k,koo->o", w, Minv)
    return Gloc


def _lattice_filling_from_gloc(Gloc: np.ndarray, iwn: np.ndarray, beta: float, tail_c: np.ndarray) -> float:
    """Tail-corrected Matsubara sum for total filling n_tot = sum_{o=0..3, σ} n_{oσ}."""
    # Exact sum for 1/(iwn - c): f(c) = 1/(exp(beta*c) + 1)
    # sum_{n>=0} 2 Re [1/(iwn - c)] = -beta/2 * tanh(beta*c/2) = beta * (f(c) - 1/2)
    # So n_{oσ} = f(c_o) + (2/beta) * sum_{n>=0} Re[ G_o(iwn) - 1/(iwn - c_o) ]
    f_c = _fermi(tail_c, beta)
    inv_tail = 1.0 / (iwn[None, :] - tail_c[:, None])
    n_o = f_c + (2.0 / beta) * np.sum(np.real(Gloc - inv_tail), axis=1)
    return float(2.0 * np.sum(n_o))


def _fit_bath_orbital(iwn: np.ndarray, delta_target: np.ndarray, n_bath: int, weight_pow: float = 1.0,
                      init_params: np.ndarray | None = None, n_fit: int = 80, seed: int = 0):
    """Fit single-orbital bath hybridization Delta_bath(iwn) = sum_b V_b^2 / (iwn - e_b)."""
    if n_bath == 0:
        return np.empty(0), np.empty(0), 0.0
    wn_f = iwn[:n_fit]
    dt = delta_target[:n_fit]
    weights = (wn_f.imag) ** (-weight_pow)
    weights /= weights.sum()

    def obj(x):
        eb = x[:n_bath]
        vb = x[n_bath:]
        db = np.sum((vb[:, None] ** 2) / (wn_f[None, :] - eb[:, None]), axis=0)
        diff = db - dt
        return float(np.sum(weights * (diff.real ** 2 + diff.imag ** 2)))

    def grad(x):
        eb = x[:n_bath]
        vb = x[n_bath:]
        inv = 1.0 / (wn_f[None, :] - eb[:, None])  # (nb, nf)
        db = np.sum((vb[:, None] ** 2) * inv, axis=0)
        diff = db - dt
        # d(db)/d(vb) = 2*vb*inv; d(db)/d(eb) = vb^2 * inv^2
        ge = np.sum(2.0 * weights[None, :] * (diff.real[None, :] * (vb[:, None] ** 2 * (inv ** 2).real)
                                                + diff.imag[None, :] * (vb[:, None] ** 2 * (inv ** 2).imag)), axis=1)
        gv = np.sum(2.0 * weights[None, :] * (diff.real[None, :] * (2.0 * vb[:, None] * inv.real)
                                                + diff.imag[None, :] * (2.0 * vb[:, None] * inv.imag)), axis=1)
        return np.concatenate([ge, gv])

    bounds = [(-6.0, 6.0)] * n_bath + [(-3.0, 3.0)] * n_bath
    best_res = None
    starts = []
    if init_params is not None and len(init_params) == 2 * n_bath:
        starts.append(init_params)
    # Deterministic spread + small restart
    rng = np.random.default_rng(seed)
    e0 = np.linspace(-1.0, 1.0, n_bath) if n_bath > 1 else np.array([0.0])
    v0 = np.full(n_bath, 0.4)
    starts.append(np.concatenate([e0, v0]))
    if init_params is None:
        starts.append(np.concatenate([rng.uniform(-1.5, 1.5, n_bath), rng.uniform(0.2, 0.8, n_bath)]))
    for x0 in starts:
        res = minimize(obj, x0, jac=grad, method="L-BFGS-B", bounds=bounds, options={"ftol": 1e-13, "gtol": 1e-9, "maxiter": 400})
        if best_res is None or res.fun < best_res.fun:
            best_res = res
    x = best_res.x
    # Sort by energy for reproducibility
    order = np.argsort(x[:n_bath])
    eb = x[:n_bath][order]
    vb = np.abs(x[n_bath:][order])
    return eb, vb, float(best_res.fun)


def _orbital_parity_indices(basis, mask):
    """Indices of the two (-1)^N_mask subspaces in a fixed mirror sector."""
    parity = np.empty(basis.dim, dtype=np.int8)
    for _, _, ua, da, off in basis.blocks:
        up = _popcount_parity(ua, mask)
        dn = _popcount_parity(da, mask)
        parity[off:off + len(up)*len(dn)] = (up[:, None] ^ dn).ravel()
    return [np.flatnonzero(parity == v) for v in (0, 1)]


def _ed_impurity_green(
    h_imp: np.ndarray,
    H_int_terms,
    n_corr: int,
    odd_mask: int | None,
    iwn: np.ndarray,
    beta: float,
    use_boltzmann: bool = True,
    k_states: int = 8,
    boltz_cut: float = 14.0,
    sector_hint: tuple | None = None,
    max_lanczos: int = 120,
    basis_cache: dict | None = None,
    hint_cache: dict | None = None,
    orbital_mask: int | None = None,
    odd_states: int = 4,
    weight_cut: float = 1.e-4,
):
    """Solve finite impurity cluster (n_corr + n_bath modes/spin) and return G_imp[n_corr, Nw], info."""
    M = h_imp.shape[0]
    use_parity = (odd_mask is not None)
    par_list = (0, 1) if use_parity else (None,)

    if basis_cache is None:
        basis_cache = {}
    if hint_cache is None:
        hint_cache = {}

    def get_basis_and_hint(nu, nd, par):
        key = (M, nu, nd, par, odd_mask)
        if key not in basis_cache:
            b = SectorBasis(M, nu, nd, parity=par, odd_mask=odd_mask or 0)
            basis_cache[key] = b
            if b.dim > 0 and b.dim < 100000:
                hint_cache[key] = b.build_interaction_csr(H_int_terms)
            else:
                hint_cache[key] = None
        b = basis_cache[key]
        Hi = hint_cache[key]
        if Hi is None and b.dim > 0:
            Hi = b.build_interaction_csr(H_int_terms)
        return b, Hi

    # Start with equal spin counts 1..M-1. Later center the search
    # on the previous low-energy sector.
    if sector_hint is None:
        nu_list = list(range(max(0, 1), M))
    else:
        nu0 = sector_hint[0]
        nu_list = [n for n in (nu0 - 1, nu0, nu0 + 1) if 0 <= n <= M]

    E_min_global = 1e99

    # First pass: find ground-state energy across candidate paramagnetic sectors
    sector_data = {}
    for nu in nu_list:
        nd = nu
        for par in par_list:
            b, Hi = get_basis_and_hint(nu, nd, par)
            if b.dim == 0:
                continue
            H = b.build_onebody_csr(h_imp) + Hi
            if b.dim <= 64:
                evals, evecs = np.linalg.eigh(H.toarray())
                k_got = min(len(evals), k_states)
                evals = evals[:k_got]
                evecs = evecs[:, :k_got]
            else:
                k_req = min(k_states if use_boltzmann else 2, b.dim - 2)
                evals, evecs = spla.eigsh(H, k=k_req, which="SA", tol=1e-9, maxiter=2000)
                idx = np.argsort(evals)
                evals = evals[idx]
                evecs = evecs[:, idx]
            sector_data[(nu, nd, par)] = (evals, evecs, b, H)
            if evals[0] < E_min_global:
                E_min_global = float(evals[0])

    # Collect thermally active states with beta*(E - E_min_global) <= boltz_cut
    active = []
    max_ex_weight = 0.0
    for (nu, nd, par), (evals, evecs, b, H) in sector_data.items():
        for j, E in enumerate(evals):
            dE = float(E) - E_min_global
            if (not use_boltzmann and dE < 1e-8) or (use_boltzmann and beta * dE <= boltz_cut):
                active.append((float(E), evecs[:, j], nu, nd, par, b, H))
        if use_boltzmann and len(evals) == k_states:
            max_ex_weight = max(max_ex_weight, float(np.exp(-beta * (evals[-1] - E_min_global))))

    # From the second iteration also include odd charges adjacent to
    # the lowest even sector, with both spin projections.
    if sector_hint is not None:
        nu_gs = max(active, key=lambda x: -x[0])[2]
        for (nu, nd) in ((nu_gs + 1, nu_gs), (nu_gs, nu_gs + 1), (nu_gs - 1, nu_gs), (nu_gs, nu_gs - 1)):
            if not (0 <= nu <= M and 0 <= nd <= M):
                continue
            for par in par_list:
                b, Hi = get_basis_and_hint(nu, nd, par)
                if b.dim == 0:
                    continue
                H = b.build_onebody_csr(h_imp) + Hi
                if b.dim <= 64:
                    evals, evecs = np.linalg.eigh(H.toarray())
                    evals, evecs = evals[:min(len(evals), k_states)], evecs[:, :min(len(evals), k_states)]
                else:
                    k_req = min(odd_states if use_boltzmann else 1, b.dim - 2)
                    evals, evecs = spla.eigsh(H, k=k_req, which="SA", tol=1e-9, maxiter=2000)
                    idx = np.argsort(evals)
                    evals, evecs = evals[idx], evecs[:, idx]
                if evals[0] < E_min_global - 1e-8:
                    # Rescale global min!
                    E_min_global = float(evals[0])
                for j, E in enumerate(evals):
                    dE = float(E) - E_min_global
                    if (not use_boltzmann and dE < 1e-8) or (use_boltzmann and beta * dE <= boltz_cut):
                        active.append((float(E), evecs[:, j], nu, nd, par, b, H))

    # Re-filter after possible E_min update
    active = [st for st in active if (not use_boltzmann and st[0] - E_min_global < 1e-8) or (use_boltzmann and beta * (st[0] - E_min_global) <= boltz_cut)]
    weights = np.array([np.exp(-beta * (st[0] - E_min_global)) if use_boltzmann else 1.0 for st in active], dtype=np.float64)
    Z_part = float(weights.sum())
    weights /= Z_part

    # Compute G_imp[orb, n] and impurity occupations n_imp[orb]
    G_imp = np.zeros((n_corr, len(iwn)), dtype=np.complex128)
    n_imp_up = np.zeros(n_corr, dtype=np.float64)
    H_cache_adj = {}

    def get_adj_H(nu, nd, par):
        key = (nu, nd, par)
        if key not in H_cache_adj:
            if key in sector_data:
                H_cache_adj[key] = (sector_data[key][2], sector_data[key][3])
            else:
                b, Hi = get_basis_and_hint(nu, nd, par)
                if b.dim == 0:
                    return None, None
                H = b.build_onebody_csr(h_imp) + Hi
                H_cache_adj[key] = (b, H)
        return H_cache_adj[key]

    # Optional speedup. With a diagonal bath and Kanamori interaction the
    # number of x electrons (including x baths) changes only by even integers.
    # Split only the resolvent, leaving the thermal-state selection unchanged.
    projected = {}

    def green(bt, Ht, v, E, sign):
        if orbital_mask is None:
            return lanczos_green_matsubara(Ht, v, E, sign, iwn, max_iter=max_lanczos)
        if bt not in projected:
            parts = _orbital_parity_indices(bt, orbital_mask)
            blocks = [(ix, Ht[ix, :][:, ix]) for ix in parts if ix.size]
            # Cross-block matrix elements must vanish before projection.
            assert sum(block.count_nonzero() for ix, block in blocks) == Ht.count_nonzero()
            projected[bt] = blocks
        return sum(lanczos_green_matsubara(block, v[ix], E, sign, iwn,
                                            max_iter=max_lanczos)
                   for ix, block in projected[bt])

    for wt, (E, vec, nu, nd, par, b, H) in zip(weights, active):
        if wt < weight_cut:
            continue
        # Impurity occupation
        rdm_diag = np.real(np.diag(b.onebody_rdm_up(vec, orbs=list(range(n_corr)))))
        n_imp_up += wt * rdm_diag
        for orb in range(n_corr):
            orb_par = 0 if (not use_parity or not ((odd_mask >> orb) & 1)) else 1
            tpar = (par ^ orb_par) if use_parity else None
            # Particle addition: c_{orb, up}† |vec> -> (nu+1, nd, tpar)
            if nu + 1 <= M:
                bt, Ht = get_adj_H(nu + 1, nd, tpar)
                if bt is not None and bt.dim > 0:
                    vp = b.apply_cdag_up(bt, orb, vec)
                    G_imp[orb] += wt * green(bt, Ht, vp, E, +1)
            # Hole addition: c_{orb, up} |vec> -> (nu-1, nd, tpar)
            if nu - 1 >= 0:
                bt, Ht = get_adj_H(nu - 1, nd, tpar)
                if bt is not None and bt.dim > 0:
                    vh = b.apply_c_up(bt, orb, vec)
                    G_imp[orb] += wt * green(bt, Ht, vh, E, -1)

    gs = min(active, key=lambda x: x[0])
    info = dict(
        E0=E_min_global,
        n_active=len(active),
        gs_sector=(gs[2], gs[3], gs[4]),
        max_ex_weight=max_ex_weight,
        n_imp_orb=(2.0 * n_imp_up).tolist(),
    )
    return G_imp, info


def solve_ed_cdmft(
    p: dict,
    U: float,
    J: float,
    Up: float | None = None,
    kanamori: bool = True,
    mode: str = "dimer",
    bath_counts: tuple[int, ...] | None = None,
    beta: float = 145.0,
    n_tot: float = 3.0,
    nk: int = 40,
    nkz: int = 0,
    n_iw: int = 200,
    n_fit: int = 80,
    weight_pow: float = 1.0,
    dc_mode: str = "none",
    d_dc_xz: float = 0.0,
    use_boltzmann: bool = True,
    k_states: int = 8,
    max_iter: int = 30,
    mix: float = 0.5,
    tol: float = 5e-4,
    bath_init=None,
    sigma_init: np.ndarray | None = None,
    mu_init: float | None = None,
    iteration_hook=None,
    split_resolvent: bool = False,
    impurity_solver=None,
    sigma_mixer=None,
) -> dict:
    """Finite-T Exact-Diagonalization Cluster DMFT (mode='dimer') or single-site DMFT (mode='single').

    bath_counts for 'dimer': tuple of 4 ints (n_x+, n_z+, n_x-, n_z-), e.g.:
      (0,0,0,0) -> Hubbard-I (exact dimer atomic self-energy)
      (1,1,1,1) -> Nb=4, M=8 modes/spin
      (1,2,1,2) -> Nb=6, M=10 modes/spin
      (2,2,2,2) -> Nb=8, M=12 modes/spin
    bath_counts for 'single': tuple of 2 ints (n_x, n_z), e.g. (2,2) or (3,3).
    """
    if Up is None:
        Up = U - 2.0 * J
    if bath_counts is None:
        bath_counts = (1, 1, 1, 1) if mode == "dimer" else (2, 2)
    iwn = 1j * (2.0 * np.arange(n_iw) + 1.0) * np.pi / beta
    H0, w, kz_list = _get_hk_w(p, nk, nkz)
    h_loc = np.real(np.diag(np.einsum("k,kij->ij", w, H0))).copy()

    # Bare U=0 properties for DC and initialization
    ev0, vec0 = np.linalg.eigh(H0)
    mu0 = brentq(lambda m: 2.0 * np.sum(w[:, None] * _fermi(ev0 - m, beta)) - n_tot, ev0.min() - 1.0, ev0.max() + 1.0, xtol=1e-12)
    f0 = _fermi(ev0 - mu0, beta)
    n_orb0 = 2.0 * np.einsum("k,kob,kb->o", w, np.abs(vec0) ** 2, f0)
    nx0, nz0 = 0.5 * (n_orb0[0] + n_orb0[2]), 0.5 * (n_orb0[1] + n_orb0[3])
    dc_x0, dc_z0 = hf_self_energy(nx0, nz0, U, J, Up) if dc_mode == "hf_bare" else (0.0, 0.0)

    if mode == "dimer":
        n_corr = 4
        nb_tot = sum(bath_counts)
        M = n_corr + nb_tot
        # Parity mask: x-(2), z-(3), plus bath orbitals belonging to x-(2) or z-(3)
        odd_mask = (1 << 2) | (1 << 3)
        idx = n_corr
        bath_orb_map = []
        for orb, nb in enumerate(bath_counts):
            for _ in range(nb):
                bath_orb_map.append(orb)
                if orb in (2, 3):
                    odd_mask |= (1 << idx)
                idx += 1
        H_int_terms = build_kanamori_terms_ba(U, J, Up, kanamori=kanamori)
        # Initial total particle number per spin ~ 1.5 (cluster) + 0.5*nb_tot (bath)
        n_hint = int(round(1.5 + 0.5 * nb_tot))
    elif mode == "single":
        n_corr = 2
        nb_tot = sum(bath_counts)
        M = n_corr + nb_tot
        odd_mask = None
        bath_orb_map = []
        for orb, nb in enumerate(bath_counts):
            bath_orb_map.extend([orb] * nb)
        H_int_terms = _build_single_site_kanamori_terms(U, J, Up, kanamori=kanamori)
        n_hint = int(round(0.75 + 0.5 * nb_tot))
    else:
        raise ValueError(mode)

    # Bit i is set when mode i belongs to an x orbital or one of its baths.
    orbital_mask = sum(1 << i for i, o in enumerate(list(range(n_corr)) + bath_orb_map)
                       if o % 2 == 0) if split_resolvent else None

    # Initialize self-energy and chemical potential
    if sigma_init is not None:
        Sigma = sigma_init.copy()
    else:
        sx0, sz0 = hf_self_energy(nx0, nz0, U, J, Up)
        if dc_mode == "hf_bare":
            sx0 -= dc_x0; sz0 -= dc_z0
        elif dc_mode == "hf_sc":
            sx0 = sz0 = 0.0
        Sigma = np.zeros((4, n_iw), dtype=np.complex128)
        Sigma[0] = sx0 + 0.5 * d_dc_xz
        Sigma[2] = sx0 + 0.5 * d_dc_xz
        Sigma[1] = sz0 - 0.5 * d_dc_xz
        Sigma[3] = sz0 - 0.5 * d_dc_xz
    mu = float(mu0 + 0.5 * (Sigma[0, -1].real + Sigma[1, -1].real)) if mu_init is None else mu_init

    bath_params = [None] * n_corr if bath_init is None else list(bath_init)
    basis_cache = {}
    hint_cache = {}
    sector_hint = (n_hint, n_hint, 0)
    fit_errs = np.zeros(n_corr)
    converged = False
    err = 1e9
    imp_info = {}
    Gloc = np.zeros((4, n_iw), dtype=np.complex128)
    Gimp = np.zeros((n_corr, n_iw), dtype=np.complex128)
    nx, nz = nx0, nz0

    for it in range(max_iter):
        # 1. Adjust mu to match exact lattice filling n_tot = 3.0
        tail_c = h_loc + np.real(Sigma[:, -1])
        def n_diff(m_try):
            Gl = _compute_gloc_matsubara(H0, w, m_try, iwn, Sigma)
            return _lattice_filling_from_gloc(Gl, iwn, beta, tail_c - m_try) - n_tot
        mu = brentq(n_diff, mu - 1.5, mu + 1.5, xtol=1e-6)
        Gloc = _compute_gloc_matsubara(H0, w, mu, iwn, Sigma)
        n_lat_orb = 2.0 * (
            _fermi(tail_c - mu, beta)
            + (2.0 / beta) * np.sum(np.real(Gloc - 1.0 / (iwn[None, :] - (tail_c - mu)[:, None])), axis=1)
        )
        nx = 0.5 * (n_lat_orb[0] + n_lat_orb[2])
        nz = 0.5 * (n_lat_orb[1] + n_lat_orb[3])

        # Double counting
        if dc_mode == "hf_sc":
            dc_x, dc_z = hf_self_energy(nx, nz, U, J, Up)
        elif dc_mode == "hf_bare":
            dc_x, dc_z = dc_x0, dc_z0
        else:
            dc_x = dc_z = 0.0
        dc_vec = np.array([dc_x + 0.5 * d_dc_xz, dc_z - 0.5 * d_dc_xz, dc_x + 0.5 * d_dc_xz, dc_z - 0.5 * d_dc_xz])

        # 2. Compute Weiss field G0^{-1} and hybridization Delta(iwn)
        if mode == "dimer":
            Gl_imp = Gloc
            Sig_imp = Sigma
            hl_imp = h_loc - dc_vec
        else:
            Gl_imp = np.array([0.5 * (Gloc[0] + Gloc[2]), 0.5 * (Gloc[1] + Gloc[3])])
            Sig_imp = np.array([0.5 * (Sigma[0] + Sigma[2]), 0.5 * (Sigma[1] + Sigma[3])])
            hl_imp = np.array([0.5 * (h_loc[0] + h_loc[2]) - dc_vec[0], 0.5 * (h_loc[1] + h_loc[3]) - dc_vec[1]])

        # With Sigma_lat = Sigma_raw_imp - dc and h_imp = h_loc - dc,
        # Delta = iw + mu - h_loc - Sigma_lat - Gloc^{-1}.
        # G0_inv below is in the lattice convention.
        hl_bare = h_loc if mode == "dimer" else np.array([0.5 * (h_loc[0] + h_loc[2]), 0.5 * (h_loc[1] + h_loc[3])])
        G0_inv = 1.0 / Gl_imp + Sig_imp
        Delta_target = (iwn[None, :] + mu - hl_bare[:, None]) - G0_inv

        # 3. Fit bath parameters
        h_imp = np.zeros((M, M), dtype=np.float64)
        for o in range(n_corr):
            h_imp[o, o] = hl_imp[o] - mu
        idx = n_corr
        Delta_bath = np.zeros_like(Delta_target)
        for o in range(n_corr):
            nb = bath_counts[o]
            if nb > 0:
                eb, vb, ferr = _fit_bath_orbital(
                    iwn, Delta_target[o], nb, weight_pow=weight_pow,
                    init_params=bath_params[o], n_fit=min(n_fit, n_iw), seed=100 * it + o,
                )
                bath_params[o] = np.concatenate([eb, vb])
                fit_errs[o] = ferr
                for j in range(nb):
                    h_imp[idx, idx] = eb[j]
                    h_imp[o, idx] = h_imp[idx, o] = vb[j]
                    idx += 1
                Delta_bath[o] = np.sum((vb[:, None] ** 2) / (iwn[None, :] - eb[:, None]), axis=0)

        # 4. Solve impurity with exact diagonalization
        impurity_fn = impurity_solver or _ed_impurity_green
        Gimp, imp_info = impurity_fn(
            h_imp, H_int_terms, n_corr, odd_mask, iwn, beta,
            use_boltzmann=use_boltzmann, k_states=k_states,
            sector_hint=None if it == 0 else sector_hint,
            basis_cache=basis_cache,
            hint_cache=hint_cache, orbital_mask=orbital_mask,
        )
        sector_hint = imp_info["gs_sector"]

        # 5. Dyson equation: Sigma_raw_imp = G0_bath^{-1} - G_imp^{-1}, then Sigma_lat = Sigma_raw_imp - dc_vec
        G0_bath_inv = iwn[None, :] + mu - hl_imp[:, None] - Delta_bath
        Sigma_raw_new = G0_bath_inv - 1.0 / Gimp
        if mode == "dimer":
            Sigma_new = Sigma_raw_new - dc_vec[:, None]
        else:
            Sigma_new = np.array([
                Sigma_raw_new[0] - dc_vec[0],
                Sigma_raw_new[1] - dc_vec[1],
                Sigma_raw_new[0] - dc_vec[2],
                Sigma_raw_new[1] - dc_vec[3],
            ])

        # Convergence metric on first 20 Matsubara frequencies
        err = float(np.max(np.abs(Sigma_new[:, :20] - Sigma[:, :20])))
        if iteration_hook is not None:
            # The input lattice and current impurity belong to the same unmixed step.
            re0 = np.polyfit(iwn[:3].imag**2, Sigma[1, :3].real, 1)[1]
            iteration_hook(dict(
                it=it + 1, err=err, mu=float(mu), n_lat=sum(n_lat_orb),
                n_imp=sum(imp_info["n_imp_orb"]), gs=list(sector_hint),
                n_active=imp_info["n_active"], fit_errs=fit_errs.tolist(),
                eM_in=_eM_zp_from_sigma(p, mu, re0, nkz)[0],
            ))
        if sigma_mixer is None:
            Sigma = (1.0 - mix) * Sigma + mix * Sigma_new
        else:
            Sigma = sigma_mixer(Sigma, Sigma_new, mix)
        if err < tol and it >= 3:
            converged = True
            break

    # Evaluate the final mixed iterate, even if the stopping test failed.
    tail_c = h_loc + np.real(Sigma[:, -1])
    mu = brentq(lambda m: _lattice_filling_from_gloc(_compute_gloc_matsubara(H0, w, m, iwn, Sigma), iwn, beta, tail_c - m) - n_tot, mu - 1.5, mu + 1.5, xtol=1e-6)
    Gloc = _compute_gloc_matsubara(H0, w, mu, iwn, Sigma)
    n_lat_orb = 2.0 * (
        _fermi(tail_c - mu, beta)
        + (2.0 / beta) * np.sum(np.real(Gloc - 1.0 / (iwn[None, :] - (tail_c - mu)[:, None])), axis=1)
    )
    nx = float(0.5 * (n_lat_orb[0] + n_lat_orb[2]))
    nz = float(0.5 * (n_lat_orb[1] + n_lat_orb[3]))

    # Quasiparticle weight Z_l and extrapolated ReSigma_l(0) (linear & quadratic in wn!)
    wn = iwn.imag
    Z = np.zeros(4)
    re_sig_0 = np.zeros(4)
    im_sig_0 = np.zeros(4)
    for o in range(4):
        # 2-point linear extrapolation from iwn[0], iwn[1]
        slope_im = (Sigma[o, 1].imag - Sigma[o, 0].imag) / (wn[1] - wn[0])
        im0 = Sigma[o, 0].imag - slope_im * wn[0]
        # Note: if Fermi liquid, im0 ~ 0 and dImSigma/dwn = slope_im <= 0; use Sigma(iwn0)/wn0 for standard Z
        Z[o] = 1.0 / max(1.0 - Sigma[o, 0].imag / wn[0], 1e-6)
        # Quadratic fit on ReSigma(iwn) vs wn^2 (even in wn!)
        c_quad = np.polyfit(wn[:3] ** 2, Sigma[o, :3].real, deg=1)
        re_sig_0[o] = float(c_quad[1])
        im_sig_0[o] = float(im0)

    # M-point z+ bonding band diagnostics (at kz=0 and full kz range):
    eM_iw0, eM_iw0_range = _eM_zp_from_sigma(p, mu, float(Sigma[1, 0].real), nkz)
    eM_0, eM_0_range = _eM_zp_from_sigma(p, mu, float(re_sig_0[1]), nkz)
    # Direct Green's function at M, kz=0: G_z+(M, iwn) = 1 / (iwn + mu - (Tz(M)+tpz) - Sigma_z+(iwn))
    Tz_M = -4.0 * p["t1z"] + 4.0 * p["t2z"] + p["ez"]
    e_bare_M = Tz_M + p["tpz"] + 2.0 * (p["t_ibc_z"] + p["t_ibc_AB_z"])
    GM_zp = 1.0 / (iwn + mu - e_bare_M - Sigma[1])
    A_M_w0_proxy = float(-GM_zp[0].imag / np.pi)
    re_GM_iw0 = float(GM_zp[0].real)
    # Legacy gamma_present is only the sign of the extrapolated diagnostic.
    # It does not test convergence or the quality of the discrete bath.
    return dict(
        solver=f"ED-{mode}",
        U=U, J=J, Up=Up, kanamori=kanamori, dc_mode=dc_mode, d_dc_xz=d_dc_xz,
        bath_counts=list(bath_counts), beta=beta,
        converged=converged, iters=it + 1, err=err,
        mu=float(mu),
        n_x=nx, n_z=nz, n_orb_ba=n_lat_orb.tolist(),
        n_imp_orb=imp_info["n_imp_orb"],
        gs_sector=list(imp_info["gs_sector"]),
        n_active=imp_info["n_active"],
        max_ex_weight=imp_info["max_ex_weight"],
        fit_errs=fit_errs.tolist(),
        Z=Z.tolist(),
        re_sig_iw0=np.real(Sigma[:, 0]).tolist(),
        im_sig_iw0=np.imag(Sigma[:, 0]).tolist(),
        re_sig_0=re_sig_0.tolist(),
        im_sig_0=im_sig_0.tolist(),
        re_sig_hf=np.real(Sigma[:, -1]).tolist(),
        d_sig_z_pm_iw0=float(Sigma[3, 0].real - Sigma[1, 0].real),
        d_sig_z_pm_0=float(re_sig_0[3] - re_sig_0[1]),
        d_sig_x_pm_iw0=float(Sigma[2, 0].real - Sigma[0, 0].real),
        d_sig_hf_xz=float(0.5 * (Sigma[0, -1].real + Sigma[2, -1].real) - 0.5 * (Sigma[1, -1].real + Sigma[3, -1].real)),
        eM_zp_iw0=eM_iw0, eM_zp_iw0_range=eM_iw0_range,
        eM_zp_0=eM_0, eM_zp_0_range=eM_0_range,
        re_GM_iw0=re_GM_iw0,
        A_M_w0_proxy=A_M_w0_proxy,
        gamma_present=bool(eM_0 > 0.0),
        _Sigma=Sigma, _bath_params=bath_params, _iwn=iwn,
    )
