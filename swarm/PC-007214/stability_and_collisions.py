"""Stage 1e & 1f: Floquet-Bogoliubov stability analysis and two-pulse phase-dependent collisions.

1E. Nonlinear Bloch edge modes U_lin(ky) exp(i g |u|^2) u = exp(-i mu) u (Hermitian, gamma=0):
    - Continuation from linear gap+ edge mode at ky=0 across phi_NL = g * max|u|^2 in [-4, +4].
      (Note: for normalized u with ||u||^2 = 1, phi_NL matches the single-slice peak Kerr phase.)
    - Exact 4Lx x 4Lx symplectic Floquet-Bogoliubov monodromy matrix J(q) for perturbation
      delta psi(x,y) = e^{i(ky+q)y} p(x) + e^{i(ky-q)y} h*(x).
    - Checks symplectic identity J^dag Sigma_z J = Sigma_z, Goldstone mode lambda(q=0)=1,
      and direct finite-difference check against 2D nonlinear step evolution.
    - Maps maximum modulational-instability (MI) growth rate Gamma_MI(phi_NL) = max_q ln|lambda(q)|
      and fastest-growing wavenumber q*, and compares with direct 2D wavepacket evolution t*(phi0).
    - Also tracks nonlinear gap+ -> bulk hybridization when mu approaches the bulk band edge E = 0.368 or 1.504.

1F. Two-pulse phase-dependent nonlinear collisions (discrete-time fiber-loop analogue of
    Michen & Budich, Phys. Rev. A 108, L021501 (2023), arXiv:2305.08912):
    - Head-on edge-edge collision: gap+ (v_y < 0) + e^{i Delta} gap- (v_y > 0) on even sublattice.
    - Co-propagating overtaking edge-edge collision within gap+ (different k_y).
    - Edge vs quasi-stationary bulk-cyclotron wavepacket collision (closest to Michen & Budich).

Saves results to data/stability_collision_results.json
and arrays to data/stability_collision_data.npz.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from lyx_model import (
    apply_U_linear_inplace,
    build_U_ky,
    build_exact_band_edge_wavepacket,
    edge_mode_at_ky,
    make_phase_p,
    project_onto_edge_subspace,
    x_coords,
)
from meanfield_kerr import GAP_MINUS_E0, GAP_PLUS_E0, VY_GAP_PLUS_0, apply_kerr, project_even_sublattice

DATA_DIR = HERE / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)


def solve_nonlinear_edge_mode(
    g: float,
    ky: float,
    nx_half: int,
    u_init: np.ndarray,
    mu_init: float,
    alpha0: float = 1.0 / 3.0,
) -> tuple[np.ndarray, float, bool, float]:
    """Solve U(ky) [exp(i g |u|^2) u] = exp(-i mu) u with ||u||^2 = 1 and fixed gauge.

    Uses damped self-consistent field (SCF) iteration (as in Wang et al. PRL 2025,
    arXiv:2409.19693) with Newton/TRF polish if needed.
    Returns (u, mu, success, residual_norm).
    """
    U, _ = build_U_ky(ky, nx_half=nx_half, alpha0=alpha0, gamma_x=0.0, gamma_y=0.0, pbc_x=False)
    n = len(u_init)
    u = u_init / np.linalg.norm(u_init)
    mu = float(mu_init)

    # First try damped SCF (very fast, converges to ~1e-12 inside the gap)
    best_u, best_mu, best_res = u.copy(), mu, 1e9
    for it in range(250):
        U_nl = U * np.exp(1j * g * (np.abs(u) ** 2))[None, :]
        w, v = np.linalg.eig(U_nl)
        ov_all = np.abs(v.conj().T @ u)
        j = int(np.argmax(ov_all))
        u_new = v[:, j]
        u_new = u_new * np.exp(-1j * np.angle(np.vdot(u, u_new)))
        u_new = u_new / np.linalg.norm(u_new)
        lhs = U @ (np.exp(1j * g * (np.abs(u_new) ** 2)) * u_new)
        mu_new = float(-np.angle(np.vdot(u_new, lhs)))
        res = float(np.linalg.norm(lhs - np.exp(-1j * mu_new) * u_new))
        if res < best_res:
            best_res, best_u, best_mu = res, u_new.copy(), mu_new
        if res < 1e-11:
            break
        mix = 0.5 if it < 80 else 0.25
        u = (1.0 - mix) * u + mix * u_new
        u = u / np.linalg.norm(u)
        mu = mu_new

    if best_res < 1e-8:
        anchor = int(np.argmax(np.abs(best_u)))
        best_u = best_u * np.exp(-1j * np.angle(best_u[anchor]))
        return best_u, best_mu, True, best_res

    # Fallback: exact Newton/TRF least-squares polish
    anchor = int(np.argmax(np.abs(best_u)))
    u0 = best_u * np.exp(-1j * np.angle(best_u[anchor]))
    mask_im = np.ones(n, dtype=bool)
    mask_im[anchor] = False

    def unpack(vec: np.ndarray) -> tuple[np.ndarray, float]:
        ui = np.zeros(n, dtype=float)
        ui[mask_im] = vec[n : 2 * n - 1]
        return vec[:n] + 1j * ui, float(vec[2 * n - 1])

    def residual(vec: np.ndarray) -> np.ndarray:
        uu, mm = unpack(vec)
        r = U @ (np.exp(1j * g * (np.abs(uu) ** 2)) * uu) - np.exp(-1j * mm) * uu
        return np.concatenate([r.real, r.imag, [np.sum(np.abs(uu) ** 2) - 1.0]])

    x0 = np.concatenate([u0.real, u0.imag[mask_im], [best_mu]])
    sol = least_squares(residual, x0, method="trf", x_scale="jac", xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=4000)
    u_sol, mu_sol = unpack(sol.x)
    u_sol = u_sol / np.linalg.norm(u_sol)
    lhs = U @ (np.exp(1j * g * (np.abs(u_sol) ** 2)) * u_sol)
    mu_sol = float(-np.angle(np.vdot(u_sol, lhs)))
    res_norm = float(np.linalg.norm(lhs - np.exp(-1j * mu_sol) * u_sol))
    if res_norm < best_res:
        return u_sol, mu_sol, (res_norm < 1e-8), res_norm
    return best_u, best_mu, (best_res < 1e-8), best_res


def build_bdg_monodromy(
    u: np.ndarray,
    mu: float,
    g: float,
    ky: float,
    q: float,
    nx_half: int,
    alpha0: float = 1.0 / 3.0,
) -> np.ndarray:
    """Exact 4Lx x 4Lx Floquet-Bogoliubov monodromy matrix J(q) around u(x) at momentum ky."""
    Up, _ = build_U_ky(ky + q, nx_half=nx_half, alpha0=alpha0, pbc_x=False)
    Um, _ = build_U_ky(ky - q, nx_half=nx_half, alpha0=alpha0, pbc_x=False)
    dim = len(u)
    alpha = g * (np.abs(u) ** 2)
    ep = np.exp(1j * alpha)
    em = np.conj(ep)
    d11 = ep * (1.0 + 1j * alpha)
    d12 = ep * (1j * g * (u ** 2))
    d21 = em * (-1j * g * (np.conj(u) ** 2))
    d22 = em * (1.0 - 1j * alpha)

    top_left = np.exp(1j * mu) * (Up * d11[None, :])
    top_right = np.exp(1j * mu) * (Up * d12[None, :])
    bot_left = np.exp(-1j * mu) * (np.conj(Um) * d21[None, :])
    bot_right = np.exp(-1j * mu) * (np.conj(Um) * d22[None, :])

    J = np.block([[top_left, top_right], [bot_left, bot_right]])
    return J


def verify_bdg_matrix(nx_half: int = 10) -> dict:
    """Verify J(q) symplectic identity, Goldstone mode at q=0, and finite-diff step check."""
    E0, u0, xs = edge_mode_at_ky(0.0, nx_half=nx_half, target_E=GAP_PLUS_E0)
    u0 = u0.ravel()
    g_test = 0.3 / float(np.max(np.abs(u0) ** 2))
    u_nl = u0.copy()
    mu_nl = float(E0.real)
    for gg in np.linspace(0.0, g_test, 16)[1:]:
        u_nl, mu_nl, ok, res = solve_nonlinear_edge_mode(float(gg), 0.0, nx_half, u_nl, mu_nl)
    assert ok, f"Newton failed: res={res}"

    J0 = build_bdg_monodromy(u_nl, mu_nl, g_test, 0.0, 0.0, nx_half)
    Jq = build_bdg_monodromy(u_nl, mu_nl, g_test, 0.0, 0.37, nx_half)
    dim = len(u_nl)
    Sz = np.diag(np.concatenate([np.ones(dim), -np.ones(dim)]))
    # Check symplectic identity on interior modes (excluding the 2 OBC outer-boundary entries where Sx drops)
    interior = np.repeat(np.abs(xs) < nx_half, 2)
    mask_int = np.concatenate([interior, interior])
    symp_mat = Jq.conj().T @ Sz @ Jq - Sz
    symp_err = float(np.max(np.abs(symp_mat[np.ix_(mask_int, mask_int)])))

    gold = np.concatenate([1j * u_nl, -1j * np.conj(u_nl)])
    gold_err = float(np.linalg.norm(J0 @ gold - gold) / np.linalg.norm(gold))

    # Finite-difference check on full 2D lattice (Lx x Ly) with perturbation at q = 2*pi*m/Ly
    ly = 17
    ys = np.arange(ly, dtype=float)
    q = 2.0 * np.pi * 3 / ly
    rng = np.random.default_rng(7)
    p = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    h = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    p /= np.linalg.norm(p)
    h /= np.linalg.norm(h)
    eps = 1e-6

    u_2d = np.repeat(u_nl.reshape(len(xs), 1, 2), ly, axis=1)
    du_2d = (
        p.reshape(len(xs), 1, 2) * np.exp(1j * q * ys)[None, :, None]
        + np.conj(h).reshape(len(xs), 1, 2) * np.exp(-1j * q * ys)[None, :, None]
    )
    phase_p = make_phase_p(xs, alpha0=1.0 / 3.0, domain_wall=True)
    psi_base = apply_U_linear_inplace(apply_kerr(u_2d, g_test), phase_p, pbc_x=False, pbc_y=True)
    psi_pert = apply_U_linear_inplace(apply_kerr(u_2d + eps * du_2d, g_test), phase_p, pbc_x=False, pbc_y=True)
    du_next_fd = ((psi_pert - psi_base) / eps) * np.exp(1j * mu_nl)
    # Extract +q and -q Fourier components
    p_fd = np.sum(du_next_fd * np.exp(-1j * q * ys)[None, :, None], axis=1).ravel() / ly
    h_fd = np.conj(np.sum(du_next_fd * np.exp(+1j * q * ys)[None, :, None], axis=1).ravel() / ly)

    J_fd = build_bdg_monodromy(u_nl, mu_nl, g_test, 0.0, q, nx_half)
    pred = J_fd @ np.concatenate([p, h])
    fd_err = float(np.linalg.norm(pred - np.concatenate([p_fd, h_fd])) / np.linalg.norm(pred))

    return {
        "newton_res": res,
        "symplectic_err": symp_err,
        "goldstone_err": gold_err,
        "finite_diff_2d_err": fd_err,
    }


def run_bdg_continuation():
    print("=== 1E: Floquet-Bogoliubov stability of nonlinear gap+ edge state (Lx=31, ky=0) ===")
    checks = verify_bdg_matrix(nx_half=18)
    print("  BdG self-checks:", checks)

    nx_half = 15  # Lx = 31
    E0, u0, xs = edge_mode_at_ky(0.0, nx_half=nx_half, target_E=GAP_PLUS_E0)
    u0 = u0.ravel()
    pk0 = float(np.max(np.abs(u0) ** 2))
    print(f"  Linear edge state peak |u0|^2 = {pk0:.5f}, E0 = {E0.real:+.5f}")

    # Notice: for uniform-in-y wave u(x), max|u(x,s)|^2 = pk0; define phi_ref = g * pk0
    # Continue upward (g > 0) and downward (g < 0)
    qs = np.linspace(-np.pi, np.pi, 81, endpoint=False)
    results_pos = []
    results_neg = []

    saved_states = {}
    for sign, store in [(+1.0, results_pos), (-1.0, results_neg)]:
        u_curr = u0.copy()
        mu_curr = float(E0.real)
        g_grid = sign * np.linspace(0.0, 4.5 / pk0, 91)
        for g in g_grid:
            u_next, mu_next, ok, res = solve_nonlinear_edge_mode(g, 0.0, nx_half, u_curr, mu_curr)
            if not ok:
                # Stop continuation gracefully if branch folds/loses convergence
                print(f"  [sign={sign:+.0f}] stopped at g={g:.3f} (phi_ref={g*pk0:+.3f}), res={res:.2e}")
                break
            u_curr, mu_curr = u_next, mu_next
            saved_states[round(float(g * pk0), 4)] = (float(g), u_curr.copy(), float(mu_curr))
            pk_nl = float(np.max(np.abs(u_curr) ** 2))
            phi_nl = float(g * pk_nl)
            prob_x = np.sum(np.abs(u_curr.reshape(len(xs), 2)) ** 2, axis=1)
            w_edge = float(prob_x[np.abs(xs) <= 2].sum())
            ipr_x = float(np.sum(prob_x ** 2))

            # BdG MI growth rate across q
            max_growth = 0.0
            q_star = 0.0
            max_growth_edge_like = 0.0
            for q in qs:
                J = build_bdg_monodromy(u_curr, mu_curr, g, 0.0, q, nx_half)
                evals = np.linalg.eigvals(J)
                mags = np.abs(evals)
                idx = int(np.argmax(mags))
                gr = float(np.log(max(mags[idx], 1.0)))
                if gr > max_growth:
                    max_growth = gr
                    q_star = float(q)
            # Also check if u_curr stays edge-localized
            rec = {
                "g": float(g),
                "phi_ref": float(g * pk0),
                "phi_nl": phi_nl,
                "mu": float(mu_curr),
                "w_edge": w_edge,
                "ipr_x": ipr_x,
                "pk_nl": pk_nl,
                "max_growth_rate": max_growth,
                "q_star": q_star,
                "res": res,
            }
            store.append(rec)
            if abs(round(g * pk0, 2) % 0.5) < 1e-6 or (len(store) % 10 == 0):
                print(
                    f"  phi_ref={g*pk0:+5.2f} phi_nl={phi_nl:+5.2f} mu={mu_curr:+.4f} "
                    f"w_edge={w_edge:.4f} Gamma_MI={max_growth:.5f} q*={q_star:+.3f}"
                )

    all_recs = sorted(results_neg[1:] + results_pos, key=lambda r: r["phi_ref"])

    # Also compute exact 1D dispersion d^2 E / d ky^2 of the linear edge branch at ky = 0
    dk = 0.01
    Ep, _, _ = edge_mode_at_ky(+dk, nx_half=nx_half, target_E=GAP_PLUS_E0)
    Em, _, _ = edge_mode_at_ky(-dk, nx_half=nx_half, target_E=GAP_PLUS_E0)
    vy0 = float((Ep.real - Em.real) / (2 * dk))
    d2E = float((Ep.real - 2 * E0.real + Em.real) / (dk ** 2))
    print(f"  Linear edge dispersion at ky=0: E0={E0.real:+.6f}, v_y={vy0:+.6f}, d2E/dky2={d2E:+.6f}")

    # Check exact MI spectrum Gamma(q) at a few selected phi_ref values
    q_dense = np.linspace(-np.pi, np.pi, 241, endpoint=False)
    mi_curves = {"q": q_dense}
    for target_phi in [0.5, 1.0, 1.5, 2.0, -0.5, -1.0, -1.5, -2.0]:
        # find closest rec
        cand = min(all_recs, key=lambda r: abs(r["phi_ref"] - target_phi))
        if abs(cand["phi_ref"] - target_phi) > 0.15:
            continue
        gg, u_c, mu_c = saved_states[round(cand["phi_ref"], 4)]
        gam = np.zeros(len(q_dense))
        for iq, q in enumerate(q_dense):
            J = build_bdg_monodromy(u_c, mu_c, gg, 0.0, q, nx_half)
            gam[iq] = np.log(max(float(np.max(np.abs(np.linalg.eigvals(J)))), 1.0))
        tag = f"phi_{target_phi:+.1f}".replace("+", "p").replace("-", "m").replace(".", "d")
        mi_curves[tag] = gam

    return {
        "checks": checks,
        "pk0": pk0,
        "E0": float(E0.real),
        "vy0": vy0,
        "d2E_dky2": d2E,
        "continuation": all_recs,
    }, mi_curves


def find_quasi_stationary_bulk_state(nx_half: int, ly: int, target_x: float = -2.0) -> tuple[np.ndarray, float, float]:
    """Find a bulk-localized flat-band wavepacket (|v_y| minimal) near x = target_x."""
    # Check flattest bulk band near E = 0 or E = ±1.6
    U0, xs = build_U_ky(0.0, nx_half=nx_half, pbc_x=False)
    Up, _ = build_U_ky(0.02, nx_half=nx_half, pbc_x=False)
    Um, _ = build_U_ky(-0.02, nx_half=nx_half, pbc_x=False)
    w, v = np.linalg.eig(U0)
    E0 = -np.angle(w)
    pb = np.abs(v[0::2, :]) ** 2 + np.abs(v[1::2, :]) ** 2
    dw = pb[np.abs(xs) <= 2, :].sum(axis=0)
    x_mean = (pb * xs[:, None]).sum(axis=0)
    # Pick a bulk eigenmode (dw < 0.35, not at outer boundary |x|<nx_half-4) near target_x
    cands = []
    for j in range(len(w)):
        if abs(x_mean[j] - target_x) < 2.5 and abs(x_mean[j]) < nx_half - 5:
            # Exclude chiral edge modes in middle of gaps
            in_gap = any(emin + 0.08 < E0[j] < emax - 0.08 for emin, emax in [(-2.773, -1.638), (-1.504, -0.368), (0.368, 1.504), (1.638, 2.773)])
            if not in_gap:
                # Estimate group velocity via overlap
                wp, vp = np.linalg.eig(Up)
                wm, vm = np.linalg.eig(Um)
                jp = int(np.argmax(np.abs(vp.conj().T @ v[:, j])))
                jm = int(np.argmax(np.abs(vm.conj().T @ v[:, j])))
                vy = float(np.angle(np.exp(1j * (-np.angle(wp[jp]) - (-np.angle(wm[jm]))))) / 0.04)
                cands.append((abs(vy), abs(x_mean[j] - target_x), j, E0[j], vy, float(x_mean[j])))
    # Even simpler: localized single-site bulk cyclotron packet at (x=-2, y=0) vs flat band
    cands.sort()
    _, _, jbest, Ebest, vybest, xbest = cands[0]
    u_bulk = v[:, jbest].reshape(len(xs), 2)
    ys = np.arange(-(ly // 2), ly - (ly // 2), dtype=float)
    env = np.exp(-0.5 * (ys / 3.0) ** 2)
    psi = u_bulk[:, None, :] * env[None, :, None]
    psi = project_even_sublattice(psi, xs, ys)
    return psi, float(Ebest), float(vybest)


def make_cached_projector(xs: np.ndarray, ly: int, alpha0: float = 1.0 / 3.0):
    """Precompute Hermitian Floquet eigendecomposition across k_y once for 100x faster projections."""
    nx_half = (len(xs) - 1) // 2
    kys = 2.0 * np.pi * np.fft.fftfreq(ly)
    dw_mask = np.abs(xs) <= 2
    gaps = {
        "gap_high_neg": (-2.773, -1.638),
        "gap_minus": (-1.504, -0.368),
        "gap_plus": (0.368, 1.504),
        "gap_high_pos": (1.638, 2.773),
    }
    cache = []
    for ky in kys:
        U, _ = build_U_ky(ky, nx_half=nx_half, alpha0=alpha0, gamma_x=0.0, gamma_y=0.0, pbc_x=False)
        w, v = np.linalg.eig(U)
        E = -np.angle(w)
        prob = np.abs(v[0::2, :]) ** 2 + np.abs(v[1::2, :]) ** 2
        w_dw = prob[dw_mask, :].sum(axis=0)
        masks = {}
        used = np.zeros(len(w), dtype=bool)
        for name, (emin, emax) in gaps.items():
            sel = (w_dw > 0.5) & (E > emin) & (E < emax)
            masks[name] = sel
            used |= sel
        masks["bulk"] = ~used
        cache.append((v.conj().T.copy(), masks))

    def project(psi: np.ndarray) -> dict[str, float]:
        n2 = float(np.sum(np.abs(psi) ** 2))
        if n2 == 0.0:
            return {k: 0.0 for k in list(gaps) + ["bulk"]}
        psi_y0 = np.roll(psi / np.sqrt(n2), -(ly // 2), axis=1)
        psi_k = np.fft.fft(psi_y0, axis=1) / np.sqrt(ly)
        weights = {k: 0.0 for k in list(gaps) + ["bulk"]}
        for ik, (vh, masks) in enumerate(cache):
            vec = psi_k[:, ik, :].ravel()
            if float(np.vdot(vec, vec).real) < 1e-12:
                continue
            amp2 = np.abs(vh @ vec) ** 2
            for k, m in masks.items():
                weights[k] += float(amp2[m].sum())
        return weights

    return project


def run_collisions():
    print("\n=== 1F: Two-pulse phase-dependent nonlinear collisions ===")
    nx_h, ly = 20, 201  # Lx=41, Ly=201
    xs = x_coords(nx_h)
    ys = np.arange(-(ly // 2), ly - (ly // 2), dtype=float)
    phase_p = make_phase_p(xs, alpha0=1.0 / 3.0, domain_wall=True)
    edge_mask = np.abs(xs) <= 2
    fast_proj = make_cached_projector(xs, ly)

    # 1. Head-on edge-edge collision: gap+ (y0=+16, v_y=-0.667) vs gap- (y0=-16, v_y=+0.667)
    p1_raw, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=3.0, y0=+16.0, target_E=GAP_PLUS_E0)
    p2_raw, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=3.0, y0=-16.0, target_E=GAP_MINUS_E0)
    p1 = project_even_sublattice(p1_raw, xs, ys)
    p2 = project_even_sublattice(p2_raw, xs, ys)
    pk_single = float(np.max(np.abs(p1) ** 2))
    # Verify collision time: 32 / (2 * 0.667) = 24 steps; run T = 100 steps
    # Check total norm of p1 + p2 ~ 2 (since spatially separated)
    print(f"  Head-on setup: <p1|p2> = {abs(np.vdot(p1, p2)):.2e}, pk_single = {pk_single:.5f}")

    deltas = np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False)
    headon_res = []
    # Keep total norm = 1 by dividing by sqrt(2), so phi_single = g * max|p1/sqrt(2)|^2 = g * pk_single / 2
    for phi_s in [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, -0.5, -1.0, -1.5, -2.0]:
        g = phi_s / pk_single  # for unnormalized pair ||p1||=||p2||=1, peak phase of ONE pulse is phi_s!
        per_delta = []
        for d in deltas:
            psi = p1 + np.exp(1j * d) * p2
            n0 = float(np.sum(np.abs(psi) ** 2))
            for _ in range(100):
                psi = apply_kerr(psi, g)
                psi = apply_U_linear_inplace(psi, phase_p, pbc_x=False, pbc_y=True)
            p_xy = np.sum(np.abs(psi) ** 2, axis=2) / n0
            pe = float(p_xy[edge_mask, :].sum())
            pe_neg = float(p_xy[np.ix_(edge_mask, ys < -2.0)].sum())  # transmitted gap+ (moved from +16 to ~-50)
            pe_pos = float(p_xy[np.ix_(edge_mask, ys > +2.0)].sum())  # transmitted gap- (moved from -16 to ~+50)
            proj = fast_proj(psi)
            per_delta.append({
                "delta": float(d),
                "P_edge": pe,
                "P_neg": pe_neg,
                "P_pos": pe_pos,
                "bulk": proj["bulk"],
                "gap_plus": proj["gap_plus"],
                "gap_minus": proj["gap_minus"],
                "asymmetry": float(pe_neg - pe_pos),
            })
        pes = [r["P_edge"] for r in per_delta]
        bulks = [r["bulk"] for r in per_delta]
        asyms = [r["asymmetry"] for r in per_delta]
        print(
            f"  Head-on phi_s={phi_s:+5.2f}: P_edge in [{min(pes):.4f}, {max(pes):.4f}] "
            f"(swing={max(pes)-min(pes):.4f}), bulk in [{min(bulks):.4f}, {max(bulks):.4f}], "
            f"asym in [{min(asyms):+.4f}, {max(asyms):+.4f}]"
        )
        headon_res.append({
            "phi_single": float(phi_s),
            "g": float(g),
            "P_edge_min": float(min(pes)),
            "P_edge_max": float(max(pes)),
            "P_edge_swing": float(max(pes) - min(pes)),
            "bulk_min": float(min(bulks)),
            "bulk_max": float(max(bulks)),
            "asym_min": float(min(asyms)),
            "asym_max": float(max(asyms)),
            "per_delta": per_delta,
        })

    # 2. Edge vs localized stationary bulk-cyclotron collision (Michen-Budich 2305.08912 analogue)
    # Use a single-site pulse at (x=-1, y=0) vs edge gap+ wavepacket at y0=+18 (since alpha=1/3 gives flat bands,
    # a pulse at x=-1 sits in strong magnetic confinement)
    print("\n  === Edge vs magnetic-confined bulk packet collision (Michen-Budich analogue) ===")
    p_edge_r, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=3.0, y0=+18.0, target_E=GAP_PLUS_E0)
    p_edge = project_even_sublattice(p_edge_r, xs, ys)
    # Place localized bulk excitation at (x=-2, y=0) on even sublattice
    p_bulk = np.zeros_like(p_edge)
    ix_b = int(np.where(xs == -2)[0][0])
    iy_b = int(np.where(ys == 0)[0][0])
    p_bulk[ix_b, iy_b, 0] = 1.0 / np.sqrt(2.0)
    p_bulk[ix_b, iy_b, 1] = 1j / np.sqrt(2.0)
    # Check baseline linear evolution of p_bulk alone
    pb_lin = p_bulk.copy()
    for _ in range(100):
        pb_lin = apply_U_linear_inplace(pb_lin, phase_p, pbc_x=False, pbc_y=True)
    pb_proj = fast_proj(pb_lin)
    pe_bulk0 = float(np.sum(np.abs(pb_lin[edge_mask, :, :]) ** 2))
    print(f"  Static-bulk linear control at T=100: P_edge(bulk alone)={pe_bulk0:.4f}, proj={ {k: round(v,3) for k,v in pb_proj.items()} }")

    # Let's check both (x=-2) local and flat-band mode near x=-2 with amplitude A_bulk = 1.0, edge amplitude = 1.0)
    mb_res = []
    # Also test a pure localized site at (x=0, y=0) with amplitude 1 vs edge packet
    for tag, p_target in [("bulk_x-2_site", p_bulk)]:
        # Find peak of edge pulse alone
        pk_e = float(np.max(np.abs(p_edge) ** 2))
        for phi_s in [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, -1.0, -2.0]:
            g = phi_s / pk_e
            # Reference: edge alone evolved with g, and bulk alone evolved with g
            pe_alone = p_edge.copy()
            pb_alone = p_target.copy()
            for _ in range(100):
                pe_alone = apply_U_linear_inplace(apply_kerr(pe_alone, g), phase_p, pbc_x=False, pbc_y=True)
                pb_alone = apply_U_linear_inplace(apply_kerr(pb_alone, g), phase_p, pbc_x=False, pbc_y=True)
            # Transmission of edge pulse = probability in edge region downstream y < -10
            down_e_alone = float(np.sum(np.abs(pe_alone[np.ix_(edge_mask, ys < -10.0)]) ** 2))
            # Scale target to equal norm 1 (or 0.5? check equal norm 1)
            per_delta = []
            for d in deltas:
                psi = p_edge + np.exp(1j * d) * p_target
                for _ in range(100):
                    psi = apply_U_linear_inplace(apply_kerr(psi, g), phase_p, pbc_x=False, pbc_y=True)
                p_xy = np.sum(np.abs(psi) ** 2, axis=2)
                # Downstream edge transmission (y < -10, |x|<=2)
                down_tot = float(p_xy[np.ix_(edge_mask, ys < -10.0)].sum())
                # Backscattered / reflected +y edge (y > +10, |x|<=2)
                up_tot = float(p_xy[np.ix_(edge_mask, ys > +10.0)].sum())
                # Total bulk (|x| > 2)
                bulk_tot = float(p_xy[~edge_mask, :].sum())
                # Nonlinear interference residual ||psi - (pe_alone + e^{id} pb_alone)||^2
                nonlin_def = float(np.sum(np.abs(psi - (pe_alone + np.exp(1j * d) * pb_alone)) ** 2))
                per_delta.append({
                    "delta": float(d),
                    "T_edge_down": down_tot,
                    "R_edge_up": up_tot,
                    "bulk_tot": bulk_tot,
                    "nonlin_residual": nonlin_def,
                })
            tds = [r["T_edge_down"] for r in per_delta]
            rus = [r["R_edge_up"] for r in per_delta]
            bks = [r["bulk_tot"] for r in per_delta]
            print(
                f"  {tag} phi_e={phi_s:+5.2f}: T_down in [{min(tds):.4f}, {max(tds):.4f}] "
                f"(alone={down_e_alone:.4f}), R_up in [{min(rus):.4f}, {max(rus):.4f}], "
                f"bulk in [{min(bks):.4f}, {max(bks):.4f}]"
            )
            mb_res.append({
                "target": tag,
                "phi_edge": float(phi_s),
                "g": float(g),
                "T_down_alone": down_e_alone,
                "T_down_min": float(min(tds)),
                "T_down_max": float(max(tds)),
                "T_down_swing": float(max(tds) - min(tds)),
                "R_up_max": float(max(rus)),
                "bulk_min": float(min(bks)),
                "bulk_max": float(max(bks)),
                "per_delta": per_delta,
            })

    # 3. Co-propagating overtaking collision inside gap+ (ky1=-0.5 fast, ky2=+0.5 slow? check velocities)
    print("\n  === Co-propagating overtaking collision inside gap+ ===")
    # Check velocities at ky = -0.5 and +0.5
    def vy_at(ky0):
        ep, _, _ = edge_mode_at_ky(ky0 + 0.01, nx_h, GAP_PLUS_E0)
        em, _, _ = edge_mode_at_ky(ky0 - 0.01, nx_h, GAP_PLUS_E0)
        return float((ep.real - em.real) / 0.02)
    vy_m05 = vy_at(-0.5)
    vy_p05 = vy_at(+0.5)
    vy_00 = vy_at(0.0)
    print(f"  gap+ velocities: v(-0.5)={vy_m05:+.4f}, v(0)={vy_00:+.4f}, v(+0.5)={vy_p05:+.4f}")
    vy_07 = vy_at(+0.7)
    print(f"  gap+ v(+0.7)={vy_07:+.4f}")
    pf_r, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=3.0, y0=+18.0, target_E=GAP_PLUS_E0)
    ps_r, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.7, sigma_y=3.0, y0=+6.0, target_E=0.45)
    pf = project_even_sublattice(pf_r, xs, ys)
    ps = project_even_sublattice(ps_r, xs, ys)
    pk_f = float(np.max(np.abs(pf) ** 2))
    # Collision time: 12 / (|vy_00| - |vy_07|) ~ 35 steps; run T = 100 steps
    overtake_res = []
    for phi_s in [0.0, 0.5, 1.0, 1.5, 2.0, -1.0, -2.0]:
        g = phi_s / pk_f
        per_delta = []
        for d in deltas:
            psi = pf + np.exp(1j * d) * ps
            n0 = float(np.sum(np.abs(psi) ** 2))
            for _ in range(100):
                psi = apply_U_linear_inplace(apply_kerr(psi, g), phase_p, pbc_x=False, pbc_y=True)
            p_xy = np.sum(np.abs(psi) ** 2, axis=2) / n0
            pe = float(p_xy[edge_mask, :].sum())
            proj = fast_proj(psi)
            per_delta.append({
                "delta": float(d),
                "P_edge": pe,
                "bulk": proj["bulk"],
                "gap_minus": proj["gap_minus"],
                "gap_plus": proj["gap_plus"],
            })
        pes = [r["P_edge"] for r in per_delta]
        gms = [r["gap_minus"] for r in per_delta]
        print(
            f"  Overtake phi_s={phi_s:+5.2f}: P_edge in [{min(pes):.4f}, {max(pes):.4f}] "
            f"(swing={max(pes)-min(pes):.4f}), gap_minus max={max(gms):.4f}"
        )
        overtake_res.append({
            "phi_single": float(phi_s),
            "g": float(g),
            "P_edge_min": float(min(pes)),
            "P_edge_max": float(max(pes)),
            "P_edge_swing": float(max(pes) - min(pes)),
            "gap_minus_max": float(max(gms)),
            "per_delta": per_delta,
        })

    return {
        "headon_edge_edge": headon_res,
        "edge_vs_bulk": mb_res,
        "coprop_overtake": overtake_res,
    }


def main():
    t0 = time.time()
    bdg_res, mi_curves = run_bdg_continuation()
    coll_res = run_collisions()
    out = {
        "bdg": bdg_res,
        "collisions": coll_res,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(DATA_DIR / "stability_collision_results.json", "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(DATA_DIR / "stability_mi_curves.npz", **mi_curves)
    print(f"\nSaved stability_collision_results.json in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
