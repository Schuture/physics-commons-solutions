"""Targeted polish & cross-verification checks closing all 6 audit items from run_all_experiments.py."""
import json, os, sys
import numpy as np
from scipy.linalg import eigh, null_space
from scipy.special import jv, hankel1

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
sys.path.insert(0, HERE)
from certified_bounds import (
    sym, asym, _star, solve_dual_certified, solve_dual_clarabel_check,
    solve_real_power_glob, build_1d_G0, build_disk_blocks,
    build_2d_tm_dda, build_2d_te_dda, smatrix_1d,
)

K0 = 2.0 * np.pi


def load(n):
    with open(os.path.join(DATA, n)) as f:
        return json.load(f)


def save(n, o):
    with open(os.path.join(DATA, n), "w") as f:
        json.dump(o, f, indent=2)


def main():
    out = {}

    # 1. Exact 1D critical-coupled asymmetric Bragg defect cavity catch-up for chi = 4 + 1e-4i!
    print("=== [1] 1D CATCH-UP WITH EXACT ASYMMETRIC BRAGG DEFECT CAVITY (chi = 4 + 1e-4i) ===")
    chi = 4.0 + 1e-4j
    n_re = np.sqrt(1.0 + chi).real
    d1 = 0.25 / n_re
    d0 = 0.25
    per = d1 + d0
    catchup = []
    for L_max in [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0]:
        best_A = 0.0
        best_cfg = None
        max_tot = int(np.floor((L_max - 0.1) / per))
        for nf in range(0, min(max_tot + 1, 14)):
            for nb in range(nf, min(max_tot - nf + 1, 18)):
                rem = L_max - (nf + nb) * per
                if rem < d0 * 0.5:
                    continue
                # Try both air-defect (around 0.5*1.0) and diel-defect (around 0.5/n_re) and quarter-wave
                for d_type, dc_nom in [("diel", 0.5 / n_re), ("air", 0.5), ("diel1", 1.0 / n_re), ("diel_qw", 0.25 / n_re)]:
                    if dc_nom > rem + 0.05:
                        continue
                    dc_lo = max(0.01, dc_nom - 0.04)
                    dc_hi = min(rem, dc_nom + 0.04)
                    if dc_hi <= dc_lo:
                        continue
                    # Also vary d1 slightly (or keep exact quarter-wave!)
                    for dc in np.linspace(dc_lo, dc_hi, 121):
                        eps_cav = (1.0 + chi) if d_type.startswith("diel") else 1.0
                        S = (0.0 + 0j, 1.0 + 0j, 1.0 + 0j, 0.0 + 0j)
                        # Helper: fast single-layer S-matrix
                        def add_layer(S_in, eps_j, dx_j):
                            nn = np.sqrt(eps_j + 0j)
                            if nn.imag < 0: nn = -nn
                            r0 = (1.0 - nn) / (1.0 + nn)
                            p = np.exp(1j * nn * K0 * dx_j)
                            den = 1.0 - r0 * r0 * p * p
                            return _star(S_in, (r0 * (1.0 - p * p) / den, (1.0 - r0 * r0) * p / den,
                                                (1.0 - r0 * r0) * p / den, r0 * (1.0 - p * p) / den))
                        for _ in range(nf):
                            S = add_layer(S, 1.0 + chi, d1)
                            S = add_layer(S, 1.0, d0)
                        S = add_layer(S, eps_cav, dc)
                        for _ in range(nb):
                            S = add_layer(S, 1.0, d0)
                            S = add_layer(S, 1.0 + chi, d1)
                        A = 1.0 - float(abs(S[0]) ** 2) - float(abs(S[2]) ** 2)
                        if A > best_A:
                            best_A = A
                            L_used = (nf + nb) * per + dc
                            best_cfg = {"nf": nf, "nb": nb, "d_type": d_type, "dc": float(dc), "L_used": float(L_used)}
        # Fine polish dc around best_cfg!
        if best_cfg is not None:
            nf, nb, d_type, dc0 = best_cfg["nf"], best_cfg["nb"], best_cfg["d_type"], best_cfg["dc"]
            rem = L_max - (nf + nb) * per
            eps_cav = (1.0 + chi) if d_type.startswith("diel") else 1.0
            def eval_dc(dc):
                S = (0.0 + 0j, 1.0 + 0j, 1.0 + 0j, 0.0 + 0j)
                def add_l(S_in, ej, dxj):
                    nn = np.sqrt(ej + 0j)
                    if nn.imag < 0: nn = -nn
                    r0 = (1.0 - nn) / (1.0 + nn)
                    p = np.exp(1j * nn * K0 * dxj)
                    den = 1.0 - r0 * r0 * p * p
                    return _star(S_in, (r0 * (1.0 - p * p) / den, (1.0 - r0 * r0) * p / den,
                                        (1.0 - r0 * r0) * p / den, r0 * (1.0 - p * p) / den))
                for _ in range(nf):
                    S = add_l(S, 1.0 + chi, d1); S = add_l(S, 1.0, d0)
                S = add_l(S, eps_cav, dc)
                for _ in range(nb):
                    S = add_l(S, 1.0, d0); S = add_l(S, 1.0 + chi, d1)
                return 1.0 - float(abs(S[0]) ** 2) - float(abs(S[2]) ** 2)
            # Multi-scale golden polish to resolve linewidth ~ 1/Q_abs ~ 2e-5!
            lo_d, hi_d = max(0.005, dc0 - 0.003), min(rem, dc0 + 0.003)
            for _ in range(4):
                grid = np.linspace(lo_d, hi_d, 201)
                vals = [eval_dc(g) for g in grid]
                i0 = int(np.argmax(vals))
                if vals[i0] > best_A:
                    best_A = vals[i0]
                    best_cfg["dc"] = float(grid[i0])
                    best_cfg["L_used"] = float((nf + nb) * per + grid[i0])
                step = grid[1] - grid[0]
                lo_d, hi_d = max(0.005, grid[i0] - 2 * step), min(rem, grid[i0] + 2 * step)
        print(f"  L_max={L_max:4.1f}: P_best={best_A:.6f}  cfg={best_cfg}")
        catchup.append({"L": L_max, "P_best": best_A, "cfg": best_cfg})
    out["1d_catchup_bragg_exact"] = catchup

    # 2. Fix 2D TM square vlowloss_diel (use o = 1j*K0*s, O = K0*Asym(G0) AND compare real-power bound!)
    print("\n=== [2] 2D TM SQUARE vlowloss_diel (chi=4+1e-4i) RE-CHECK (exact B_glob vs B_loc) ===")
    sq_fix = []
    chi_v = 4.0 + 1e-4j
    b_v = float(np.imag(np.conj(1.0 / chi_v)))
    for L, nx in [(0.4, 6), (0.6, 6), (0.8, 6), (1.0, 6), (1.5, 6), (0.8, 8)]:
        h = L / nx
        xs = -L / 2 + (np.arange(nx) + 0.5) * h
        X, Y = np.meshgrid(xs, xs, indexing='ij')
        coords = np.column_stack([X.ravel(), Y.ravel()])
        N = len(coords)
        G0, _ = build_2d_tm_dda(coords, h, K0)
        U = np.conj(1.0 / chi_v) * np.eye(N) - G0.conj().T
        s = h * np.exp(1j * K0 * coords[:, 0])
        AG = sym(asym(G0))
        o1, O1 = 1j * (K0 / L) * s, (K0 / L) * AG
        o2, O2 = np.zeros(N, dtype=np.complex128), -(K0 / L) * b_v * np.eye(N, dtype=np.complex128)
        b_rp, _, _ = solve_real_power_glob([U], [s], [o1], [O1])
        bg1 = solve_dual_certified([U], [s], [o1], [O1], [np.ones(N)])
        bg2 = solve_dual_certified([U], [s], [o2], [O2], [np.ones(N)])
        bg_b = min(bg1["bound"], bg2["bound"], b_rp)
        # Wait: note b_rp >= B_glob ALWAYS! Check!
        P_pix = [np.eye(N)[j] for j in range(N)]
        bl1 = solve_dual_certified([U], [s], [o1], [O1], P_pix,
                                   barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-7, 0.0), max_iter=100)
        bl2 = solve_dual_certified([U], [s], [o2], [O2], P_pix,
                                   barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-7, 0.0), max_iter=100)
        bl_b = min(bg_b, bl1["bound"], bl2["bound"])
        p_sol = np.linalg.solve(np.eye(N) / chi_v - G0, s)
        p_u = (K0 / L) * float(np.imag(np.vdot(s, p_sol)) - np.real(np.vdot(p_sol, AG @ p_sol)))
        # Dark mode mu_minus
        ea, ua = eigh(AG)
        idx = np.where(ea <= 1e-3 * b_v)[0]
        if len(idx) > 0:
            SG_q = sym(ua[:, idx].conj().T @ sym(G0.real) @ ua[:, idx])
            mu_m = float(np.linalg.eigvalsh(SG_q)[-1]) - float(np.real(np.conj(1.0 / chi_v)))
        else:
            mu_m = np.nan
        print(f"  L={L:.1f} nx={nx}: B_rp={b_rp:.4f} Bg={bg_b:.4f} Bl_pix={bl_b:.4f} Pu={p_u:.5f} Bg/Bl={bg_b/max(bl_b,1e-12):.2f} mu-={mu_m:+.4f} dark={len(idx)}")
        sq_fix.append({"L": L, "nx": nx, "B_rp": b_rp, "B_glob": bg_b, "B_loc_pix": bl_b, "P_unif": p_u,
                       "Bg_over_Bl": bg_b / max(bl_b, 1e-12), "mu_minus": mu_m, "dark_dim": int(len(idx))})
    out["2d_tm_square_vlowloss_fixed"] = sq_fix

    # 3. Exact Theorem 1 primal-feasible witness on 1D slab chi = 4 + 1e-4i!
    print("\n=== [3] EXACT THEOREM 1 PRIMAL-FEASIBLE WITNESS (1D slab, chi=4+1e-4i) ===")
    wits = []
    for L in [0.80, 1.00, 1.50, 2.00]:
        N = 32
        G0, xs, dx, sf, _ = build_1d_G0(L, N, K0)
        U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
        b = float(np.imag(np.conj(1.0 / chi)))
        a = float(np.real(np.conj(1.0 / chi)))
        s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs)
        AG = sym(asym(G0))
        SG = sym(G0.real)
        # In 1D, exact B_glob^real = 1.0 is attained by:
        #   p0 = i * (u_s / (2*rho_eff))  where u_s = s / ||s||!
        # Check: Im(s^H p0) = ||s||/(2*rho_eff), p0^H Asym(G0) p0 = ||s||^2 * (u_s^H AG u_s) / (4*rho_eff^2)
        # Choose c_s so P_abs = K0*(Im(s^H p0) - p0^H AG p0) = 1.0:
        # Since in 1D AG = (k0/4)*(u_+ u_+^H + u_- u_-^H), take p_rad = (2/k0) * i * s / ||s||^2!
        # Check! Im(s^H p_rad) = 2/k0 => K0*Im(s^H p_rad) = 2.0!
        # And p_rad^H AG p_rad = (4/k0^2) * (s^H AG s) / ||s||^4 = (4/k0^2)*(k0/4) = 1/k0 (since s is proportional to u_+!)
        # Wait: exact! K0 * (2/k0 - 1/k0) = 1.0!
        # Now let p_0 = alpha_r * i * s!
        rho_s = float(np.real(np.vdot(s, AG @ s))) / float(np.vdot(s, s).real)
        alpha_r = 1.0 / (2.0 * rho_s)
        p0 = 1j * alpha_r * s
        P_ext = float(np.imag(np.vdot(s, p0)))
        P_sca = float(np.real(np.vdot(p0, AG @ p0)))
        P_abs0 = K0 * (P_ext - P_sca)
        # Now find orthogonal dark modes v_1, v_2 in ker(AG) perp s (and v_1 perp p0, v_2 perp p0)!
        # Exact nullspace of [u_+, u_-] (the two plane waves e^{+ik0 x}, e^{-ik0 x}!)
        S_rad = np.column_stack([np.sqrt(dx)*sf*np.exp(1j*K0*xs), np.sqrt(dx)*sf*np.exp(-1j*K0*xs)])
        Q = null_space(S_rad.conj().T)
        SU_q = sym(Q.conj().T @ sym(U) @ Q)
        eu, uu = eigh(SU_q)
        mu_plus = float(eu[-1])
        mu_minus = -float(eu[0])
        # Compute real-power surplus available for dark modes: (P_ext - P_sca) - b*||p0||^2
        # Scale p0 by eta in (0, 1]: p = eta*p0 + t*v
        # Real constraint: eta*P_ext = eta^2*(P_sca + b*||p0||^2) + |t|^2*b  =>  |t|^2 = [eta*P_ext - eta^2*(P_sca + b*||p0||^2)] / b
        # Reactive constraint: eta*Re(s^H p0) = eta^2*p0^H Sym(U) p0 + |t|^2*lam_v (phase of t kills cross term!)
        R0 = float(np.real(np.vdot(s, p0)))
        A_reac = float(np.real(np.vdot(p0, sym(U) @ p0)))
        P_tot0 = P_sca + b * float(np.vdot(p0, p0).real)
        # Since R0 = 0 (p0 = i*alpha_r*s!), we need |t|^2 * lam_v = -eta^2 * A_reac!
        if A_reac > 0:
            lam_v = float(eu[0]); v = Q @ uu[:, 0]
        else:
            lam_v = float(eu[-1]); v = Q @ uu[:, -1]
        cross = np.vdot(v, sym(U) @ p0)
        phase_t = 1j * (cross / abs(cross)) if abs(cross) > 1e-15 else 1.0
        # Solve: eta * (P_ext - (lam_v/b)*P_tot0 + A_reac) = ?
        # Exact: (P_ext - eta*P_tot0)/b * lam_v = -eta*A_reac  =>  eta = (lam_v*P_ext/b) / (lam_v*P_tot0/b - A_reac)
        eta = (lam_v * P_ext / b) / (lam_v * P_tot0 / b - A_reac)
        t_sq = (eta * P_ext - eta * eta * P_tot0) / b
        p_w = eta * p0 + np.sqrt(max(t_sq, 0.0)) * phase_t * v
        c_val = np.vdot(s, p_w) - np.vdot(p_w, U @ p_w)
        A_w = K0 * float(np.imag(np.vdot(s, p_w)) - np.real(np.vdot(p_w, AG @ p_w)))
        print(f"  L={L:.2f}: A_w={A_w:.8f} (eta={eta:.6f}, mu+={mu_plus:+.4f}, mu-={mu_minus:+.4f}) |c_real|={abs(c_val.imag):.2e} |c_reac|={abs(c_val.real):.2e} ||p_dark||/||p0||={np.sqrt(t_sq)/np.linalg.norm(p0):.4f}")
        wits.append({"L": L, "A_witness": A_w, "eta": float(eta), "mu_plus": mu_plus, "mu_minus": mu_minus,
                     "c_real": float(c_val.imag), "c_reac": float(c_val.real),
                     "dark_ratio": float(np.sqrt(t_sq) / np.linalg.norm(p0))})
    out["thm1_1d_witness"] = wits

    # 4. Also check 2D TE real-space L=0.80, d=0.03, nx=8 AND L=0.80, d=0.03, chi=5+1e-4j with CLARABEL cross-check!
    print("\n=== [4] 2D TE REAL-SPACE FINE MESH CHECK (L=0.80, d=0.03, nx=6 & 8) ===")
    te_chk = []
    for nx in [6, 8]:
        L, d_dip, chi_t = 0.80, 0.03, 5.0 + 1e-2j
        h = L / nx
        xs = -L / 2 + (np.arange(nx) + 0.5) * h
        X, Y = np.meshgrid(xs, xs, indexing='ij')
        coords = np.column_stack([X.ravel(), Y.ravel()])
        N = len(coords)
        G0, clip = build_2d_te_dda(coords, h, K0)
        rd = np.array([-L / 2 - d_dip, 0.0])
        dist = np.linalg.norm(coords - rd[None, :], axis=1)
        H0 = hankel1(0, K0 * dist); H1 = hankel1(1, K0 * dist)
        c1 = (0.25j * h) * (K0 ** 2 * H0 - (K0 / dist) * H1)
        c2 = (0.25j * h) * (-K0 ** 2 * H0 + (2.0 * K0 / dist) * H1)
        rx = (coords[:, 0] - rd[0]) / dist; ry = (coords[:, 1] - rd[1]) / dist
        s = np.concatenate([c1 + c2 * rx * rx, c2 * rx * ry])
        o = (8.0j / K0 ** 2) * np.conj(s)
        O = np.zeros((2 * N, 2 * N), dtype=np.complex128)
        U = np.conj(1.0 / chi_t) * np.eye(2 * N) - G0.conj().T
        P_pix = [np.concatenate([np.eye(N)[j], np.eye(N)[j]]) for j in range(N)]
        bg = solve_dual_certified([U], [s], [o], [O], [np.ones(2 * N)], c0=1.0)
        bl = solve_dual_certified([U], [s], [o], [O], P_pix, c0=1.0,
                                  barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 0.0), max_iter=150)
        p_sol = np.linalg.solve(np.eye(2 * N) / chi_t - G0, s)
        pu = 1.0 + (8.0 / K0 ** 2) * float(np.imag(np.dot(s, p_sol)))
        print(f"  L=0.80 nx={nx} (h={h:.3f}): Bg={bg['bound']:.3f} Bl_pix={min(bg['bound'], bl['bound']):.3f} Pu={pu:.3f} Bg/Bl={bg['bound']/min(bg['bound'],bl['bound']):.2f} clip={clip:.1e}")
        te_chk.append({"nx": nx, "h": h, "B_glob": bg["bound"], "B_loc_pix": min(bg["bound"], bl["bound"]), "P_unif": pu, "clip": clip})
    out["2d_te_fine_check"] = te_chk

    # 5. Clean CLARABEL cross-check on 1D abs (L=0.50 & L=0.75, chi=4+1e-2j, N=16) using o=1j*K0*s, O=K0*Asym(G0)!
    print("\n=== [5] CLARABEL CROSS-CHECK (1D abs chi=4+0.01i, N=16) ===")
    clar = []
    for L in [0.50, 0.75]:
        N = 16
        chi1 = 4.0 + 1e-2j
        b1 = float(np.imag(np.conj(1.0 / chi1)))
        G0, xs, dx, sf, _ = build_1d_G0(L, N, K0)
        U = np.conj(1.0 / chi1) * np.eye(N) - G0.conj().T
        s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs)
        o, O = 1j * K0 * s, K0 * sym(asym(G0))
        P_pix = [np.eye(N)[j] for j in range(N)]
        ng = solve_dual_certified([U], [s], [np.zeros(N)], [-K0 * b1 * np.eye(N)], [np.ones(N)])
        cg = solve_dual_clarabel_check([U], [s], [o], [O], [np.ones(N)], tol=1e-9)
        nl = solve_dual_certified([U], [s], [np.zeros(N)], [-K0 * b1 * np.eye(N)], P_pix)
        cl = solve_dual_clarabel_check([U], [s], [o], [O], P_pix, tol=1e-9)
        print(f"  L={L:.2f}: Glob Newton={ng['bound']:.6f} vs Clar_t={cg['t_val']:.6f} ({cg['status']}) | Loc Newton={nl['bound']:.6f} vs Clar_t={cl['t_val']:.6f} ({cl['status']})")
        clar.append({"L": L, "N": N, "g_newton": ng["bound"], "g_clar_t": cg["t_val"], "g_clar_cert": cg["bound"],
                     "l_newton": nl["bound"], "l_clar_t": cl["t_val"], "l_clar_cert": cl["bound"], "status_l": cl["status"]})
    out["clarabel_1d_clean"] = clar

    # 6. Check 1D vlowloss_diel L=1.00 pixel-level B_loc using CLARABEL (was 0.373 from Newton; verify true value!)
    print("\n=== [6] 1D vlowloss_diel (4+1e-4i) L=0.75, 1.00, 1.50 pixel-level B_loc check ===")
    s1_fix = []
    for L in [0.75, 1.00, 1.50]:
        N = 16
        G0, xs, dx, sf, _ = build_1d_G0(L, N, K0)
        U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
        s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs)
        o, O = 1j * K0 * s, K0 * sym(asym(G0))
        b = float(np.imag(np.conj(1.0 / chi)))
        P_pix = [np.eye(N)[j] for j in range(N)]
        # Also try o = 1j*K0*s, O = K0*Asym(G0) with Newton + CLARABEL!
        nl_a = solve_dual_certified([U], [s], [o], [O], P_pix,
                                    barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8, 0.0), max_iter=150)
        nl_b = solve_dual_certified([U], [s], [np.zeros(N)], [-K0 * b * np.eye(N)], P_pix,
                                    barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8, 0.0), max_iter=150)
        cl = solve_dual_clarabel_check([U], [s], [o], [O], P_pix, tol=1e-9)
        print(f"  L={L:.2f}: nl_a={nl_a['bound']:.6f} nl_b={nl_b['bound']:.6f} clar_t={cl.get('t_val', np.nan):.6f} clar_cert={cl['bound']:.6f} ({cl['status']})")
        s1_fix.append({"L": L, "nl_a": nl_a["bound"], "nl_b": nl_b["bound"], "clar_t": cl.get("t_val", None), "clar_cert": cl["bound"], "status": cl["status"]})
    out["1d_vlowloss_loc_check"] = s1_fix

    # 7. Exact-Gram 2D TM square (chi=4+1e-4i) eliminating Im(G0) quadrature nullspace leak
    print("\n=== [7] EXACT GRAM 2D TM SQUARE (chi = 4 + 1e-4i) ===")
    b_ch = float(np.imag(np.conj(1.0 / chi)))
    a_ch = float(np.real(np.conj(1.0 / chi)))
    sq_exact = []
    for L, nx in [(0.4, 6), (0.6, 6), (0.8, 6), (1.0, 6), (1.5, 6), (0.8, 8)]:
        h = L / nx
        xs_q = -L / 2 + (np.arange(nx) + 0.5) * h
        X, Y = np.meshgrid(xs_q, xs_q, indexing='ij')
        coords = np.column_stack([X.ravel(), Y.ravel()])
        N = len(coords)
        diff = coords[:, None, :] - coords[None, :, :]
        r = np.sqrt(diff[..., 0] ** 2 + diff[..., 1] ** 2)
        mask = r > 0
        G_re = np.zeros((N, N), dtype=np.complex128)
        G_re[mask] = -(0.25 * K0 ** 2 * h ** 2) * np.imag(hankel1(0, K0 * r[mask]))
        z_s = K0 * h / np.sqrt(np.pi)
        np.fill_diagonal(G_re, np.real(0.5j * np.pi * z_s * hankel1(1, z_s) - 1.0))
        G_re = 0.5 * (G_re + G_re.T)
        M_th = max(48, int(2 * K0 * L) + 32)
        thetas = np.linspace(0.0, 2.0 * np.pi, M_th, endpoint=False)
        phase = K0 * (coords[:, 0:1] * np.cos(thetas)[None, :] + coords[:, 1:2] * np.sin(thetas)[None, :])
        F = np.sqrt(0.25 * K0 ** 2 * h ** 2 / M_th) * np.exp(1j * phase)
        G_im = 0.5 * ((F @ F.conj().T) + (F @ F.conj().T).conj().T)
        J0_ex = np.where(mask, 0.25 * K0 ** 2 * h ** 2 * np.real(hankel1(0, K0 * r)), 0.25 * K0 ** 2 * h ** 2)
        err_j0 = float(np.max(np.abs(G_im - J0_ex)) / np.max(np.abs(J0_ex)))
        G0 = G_re + 1j * G_im
        U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
        s = h * np.exp(1j * K0 * coords[:, 0])
        AG = sym(asym(G0))
        o1, O1 = 1j * (K0 / L) * s, (K0 / L) * AG
        o2, O2 = np.zeros(N, dtype=np.complex128), -(K0 / L) * b_ch * np.eye(N, dtype=np.complex128)
        b_rp, _, _ = solve_real_power_glob([U], [s], [o1], [O1])
        bg1 = solve_dual_certified([U], [s], [o1], [O1], [np.ones(N)])
        bg2 = solve_dual_certified([U], [s], [o2], [O2], [np.ones(N)])
        bg_b = min(bg1["bound"], bg2["bound"], b_rp)
        P_pix = [np.eye(N)[j] for j in range(N)]
        bl1 = solve_dual_certified([U], [s], [o1], [O1], P_pix, barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-7, 0.0), max_iter=120)
        bl2 = solve_dual_certified([U], [s], [o2], [O2], P_pix, barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-7, 0.0), max_iter=120)
        bl_b = min(bg_b, bl1["bound"], bl2["bound"])
        p_sol = np.linalg.solve(np.eye(N) / chi - G0, s)
        p_u = (K0 / L) * float(np.imag(np.vdot(s, p_sol)) - np.real(np.vdot(p_sol, AG @ p_sol)))
        ea, ua = eigh(AG)
        idx = np.where(ea <= 1e-3 * b_ch)[0]
        mu_m = float(np.linalg.eigvalsh(sym(ua[:, idx].conj().T @ sym(G0.real) @ ua[:, idx]))[-1]) - a_ch if len(idx) > 0 else np.nan
        print(f"  L={L:.1f} nx={nx}: err_J0={err_j0:.1e} B_rp={b_rp:.4f} Bg={bg_b:.4f} Bl_pix={bl_b:.4f} Pu={p_u:.5f} Bg/Bl={bg_b/max(bl_b,1e-12):.2f} mu-={mu_m:+.4f}")
        sq_exact.append({"L": L, "nx": nx, "err_J0": err_j0, "B_rp": b_rp, "B_glob": bg_b, "B_loc_pix": bl_b,
                         "P_unif": p_u, "Bg_over_Bl": bg_b / max(bl_b, 1e-12), "mu_minus": mu_m, "dark_dim": int(len(idx))})
    out["2d_tm_square_exact_gram"] = sq_exact

    # 8. Exact equality (eta=1) Theorem 1 primal-feasible witness (1D slab, chi=4+1e-4i)
    print("\n=== [8] EXACT EQUALITY (eta=1) THEOREM 1 WITNESS (1D slab, chi=4+1e-4i) ===")
    wits_eq = []
    for L in [0.75, 0.80, 1.00, 1.50, 2.00]:
        N = 32
        G0, xs_w, dx, sf, _ = build_1d_G0(L, N, K0)
        U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
        s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs_w)
        AG = sym(asym(G0))
        alpha_r = float(np.vdot(s, s).real) / (2.0 * float(np.real(np.vdot(s, AG @ s))))
        p0 = 1j * alpha_r * s
        P_ext = float(np.imag(np.vdot(s, p0)))
        P_sca = float(np.real(np.vdot(p0, AG @ p0)))
        P_surplus = P_ext - P_sca - b_ch * float(np.vdot(p0, p0).real)
        A_reac = float(np.real(np.vdot(p0, sym(U) @ p0)))
        S_rad = np.column_stack([np.sqrt(dx) * sf * np.exp(1j * K0 * xs_w), np.sqrt(dx) * sf * np.exp(-1j * K0 * xs_w)])
        Q = null_space(S_rad.conj().T)
        SU_q = sym(Q.conj().T @ sym(U) @ Q)
        eu, uu = eigh(SU_q)
        mu_plus = float(eu[-1]); mu_minus = -float(eu[0])
        v1 = Q @ uu[:, -1]; v2 = Q @ uu[:, 0]
        S_tot = P_surplus / b_ch
        t1_sq = (-A_reac + mu_minus * S_tot) / (mu_plus + mu_minus)
        t2_sq = S_tot - t1_sq
        if t1_sq >= 0 and t2_sq >= 0:
            c1 = np.vdot(v1, sym(U) @ p0); c2 = np.vdot(v2, sym(U) @ p0)
            ph1 = 1j * (c1 / abs(c1)) if abs(c1) > 1e-15 else 1.0
            ph2 = 1j * (c2 / abs(c2)) if abs(c2) > 1e-15 else 1.0
            p_w = p0 + np.sqrt(t1_sq) * ph1 * v1 + np.sqrt(t2_sq) * ph2 * v2
            c_val = np.vdot(s, p_w) - np.vdot(p_w, U @ p_w)
            A_w = K0 * float(np.imag(np.vdot(s, p_w)) - np.real(np.vdot(p_w, AG @ p_w)))
            print(f"  L={L:.2f}: A_w={A_w:.12f} |c_real|={abs(c_val.imag):.2e} |c_reac|={abs(c_val.real):.2e}")
            wits_eq.append({"L": L, "A_w": A_w, "feasible": True, "c_real": float(c_val.imag),
                            "c_reac": float(c_val.real), "t1_sq": float(t1_sq), "t2_sq": float(t2_sq),
                            "mu_plus": mu_plus, "mu_minus": mu_minus})
        else:
            wits_eq.append({"L": L, "feasible": False})
    out["thm1_1d_witness_exact_eq"] = wits_eq

    save("suite_polish.json", out)
    print("\nSaved data/suite_polish.json")


if __name__ == "__main__":
    main()
