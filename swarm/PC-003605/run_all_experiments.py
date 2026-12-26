"""Reproducible numerical benchmark suite for PC-003605.

Historical comparisons. The Newton runs use solve_posted_dual to reproduce
the original search. Positive eigenvalues are floating-point feasibility
checks. The revised tests, including separate global witnesses and lifts,
are in review_checks.py, slab_duals.py, te_checks.py and verify_revision.py.

The six suites write the following files in data/:
  suite1_1d.json      : 1D layered slabs (dark-mode transition L_dark, catch-up L_crit,
                        pixel-level B_loc, inverse-designed Bragg/S-matrix P, convergence).
  suite2_2d_disk.json : 2D TM disks (exact cylindrical harmonics: pw_abs, pw_ext, angle-
                        integrated Phi, dipole LDOS, 1->2M+1 power splitter, mode converter,
                        Airy asymptotic check, convergence in Nr and M_max).
  suite3_2d_te.json   : 2D TE vector dipole (decoupled spectral model, real-space
                        L x L square dielectric vs plasmonic, convergence in nx).
  suite4_3d_sphere.json: 3D sphere exact VSH radiative efficacies vs 3D Mie cross sections.
  suite5_shapes.json  : 2D TM shapes (square, broadside strip, end-fire strip, disconnected
                        pair) testing Theorem 1 non-local coupling & aspect ratio.
  suite6_verify.json  : Legacy single-mode witness trials + independent
                        CVXPY CLARABEL dual-SDP cross-verification.

All calculations run single-threaded (set OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1).
"""
from data_io import dump_results
import json
import os
import time
import numpy as np
from scipy.linalg import eigh
from scipy.special import jv, hankel1, spherical_jn
from scipy.optimize import minimize

from certified_bounds import (
    sym, asym, enforce_psd_asym,
    solve_posted_dual, solve_real_power_glob, solve_dual_clarabel_check,
    theorem1_diagnostics_and_witness,
    smatrix_1d, build_1d_G0, build_disk_blocks, exact_mie_2d_tm,
    build_2d_tm_dda, build_2d_te_dda, exact_mie_3d_cross_sections,
)

K0 = 2.0 * np.pi
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def save_json(name, obj):
    path = os.path.join(OUT_DIR, name)
    with open(path, "w") as f:
        dump_results(obj, f)
    print(f"  [saved {path}]")


# ===========================================================================
# Suite 1: 1D Layered Slabs
# ===========================================================================

def optimize_1d_abs(chi, L, N_s=160):
    """Exact overflow-free S-matrix optimization for 1D absorption:
    tests uniform slab, periodic Bragg, asymmetric Gires-Tournois/defect Bragg cavity,
    and continuous L-BFGS-B polish."""
    dx = L / N_s
    xs = (np.arange(N_s) + 0.5) * dx
    _, _, A_u, E_u, _, _ = smatrix_1d(np.full(N_s, 1.0 + chi), dx, K0)
    best_A, best_kind = A_u, "uniform"
    n_re = max(np.sqrt(1.0 + chi).real, 1.05)
    d1 = 0.25 / n_re
    d0 = 0.25
    per = d1 + d0

    # Try Bragg stacks with a single defect cavity at fractional position frac
    for shift in np.linspace(0, per, 6, endpoint=False):
        rho0 = (((xs + shift) % per) < d1).astype(float)
        _, _, A0, _, _, _ = smatrix_1d(1.0 + rho0 * chi, dx, K0)
        if A0 > best_A:
            best_A, best_kind = A0, "bragg"
        for frac in np.linspace(0.15, 0.75, 13):
            for dw in np.linspace(0.5 * d0, 1.5 * d0, 5):
                c0 = frac * L
                rho1 = rho0.copy()
                # insert air defect of width dw centered at c0
                mask = np.abs(xs - c0) < 0.5 * dw
                rho1[mask] = 0.0
                _, _, A1, _, _, _ = smatrix_1d(1.0 + rho1 * chi, dx, K0)
                if A1 > best_A:
                    best_A, best_kind = A1, "bragg_air_def"
                rho2 = rho0.copy()
                rho2[mask] = 1.0
                _, _, A2, _, _, _ = smatrix_1d(1.0 + rho2 * chi, dx, K0)
                if A2 > best_A:
                    best_A, best_kind = A2, "bragg_diel_def"
    # Sweep uniform fractional fill (homogenized thin film / critical coupling)
    for fv in np.linspace(0.02, 0.98, 25):
        _, _, Af, _, _, _ = smatrix_1d(np.full(N_s, 1.0 + fv * chi), dx, K0)
        if Af > best_A:
            best_A, best_kind = Af, f"homog_{fv:.2f}"
    # Also scan exact thin-layer critical-coupling slab thickness t <= L
    for t in np.linspace(0.02 * L, L, 20):
        _, _, At, _, _, _ = smatrix_1d(np.array([1.0 + chi]), t, K0)
        if At > best_A:
            best_A, best_kind = At, f"slab_t{t:.2f}"
    # Binary asymmetric 2-mirror cavity parameterized by (N_front, d_cav, N_back)
    max_pairs = int(L / per) + 1
    for nf in range(0, min(max_pairs, 10)):
        rem = L - nf * per
        if rem <= 0:
            continue
        for nb in range(nf, min(max_pairs + 1, 14)):
            dc = L - (nf + nb) * per
            if dc < -0.02 or dc > 0.6:
                continue
            layers = []
            dxs = []
            for _ in range(nf):
                layers.extend([1.0 + chi, 1.0])
                dxs.extend([d1, d0])
            if dc > 0.005:
                layers.append(1.0 + chi)
                dxs.append(dc)
            for _ in range(nb):
                layers.extend([1.0, 1.0 + chi])
                dxs.extend([d0, d1])
            if len(layers) == 0:
                continue
            # compose directly via _star
            from certified_bounds import _star
            S = (0.0 + 0j, 1.0 + 0j, 1.0 + 0j, 0.0 + 0j)
            for eps_j, dx_j in zip(layers, dxs):
                n = np.sqrt(eps_j + 0j)
                if n.imag < 0: n = -n
                r0 = (1.0 - n) / (1.0 + n)
                p = np.exp(1j * n * K0 * dx_j)
                p2 = p * p
                den = 1.0 - r0 * r0 * p2
                rj = r0 * (1.0 - p2) / den
                tj = (1.0 - r0 * r0) * p / den
                S = _star(S, (rj, tj, tj, rj))
            Ac = 1.0 - float(abs(S[0]) ** 2) - float(abs(S[2]) ** 2)
            if Ac > best_A:
                best_A, best_kind = Ac, f"asym_cav_{nf}_{dc:.3f}_{nb}"
    # Exact resonant tuning for best defect cavity (or 1-parameter scan of d_cav around best!)
    if best_kind.startswith("asym_cav_"):
        _, _, nf_s, dc_s, nb_s = best_kind.split("_")
        nf, nb = int(nf_s), int(nb_s)
        dc0 = float(dc_s)
        from certified_bounds import _star
        def cav_A(dc_val):
            layers, dxs = [], []
            for _ in range(nf):
                layers.extend([1.0 + chi, 1.0]); dxs.extend([d1, d0])
            layers.append(1.0 + chi); dxs.append(dc_val)
            for _ in range(nb):
                layers.extend([1.0, 1.0 + chi]); dxs.extend([d0, d1])
            S = (0.0 + 0j, 1.0 + 0j, 1.0 + 0j, 0.0 + 0j)
            for eps_j, dx_j in zip(layers, dxs):
                n = np.sqrt(eps_j + 0j)
                if n.imag < 0: n = -n
                r0 = (1.0 - n) / (1.0 + n)
                p = np.exp(1j * n * K0 * dx_j)
                den = 1.0 - r0 * r0 * p * p
                S = _star(S, (r0 * (1.0 - p * p) / den, (1.0 - r0 * r0) * p / den,
                              (1.0 - r0 * r0) * p / den, r0 * (1.0 - p * p) / den))
            return 1.0 - float(abs(S[0]) ** 2) - float(abs(S[2]) ** 2)
        for dc_try in np.linspace(max(0.001, dc0 - 0.05), min(L - (nf + nb) * per, dc0 + 0.05), 81):
            Ac = cav_A(dc_try)
            if Ac > best_A:
                best_A, best_kind = Ac, f"asym_cav_tuned_{nf}_{dc_try:.4f}_{nb}"
    return float(best_A), float(A_u), best_kind


def run_suite1_1d():
    print("\n=== SUITE 1: 1D LAYERED SLABS ===")
    data = {"dark_thresholds": [], "abs_sweep": [], "ext_sweep": [], "convergence": []}

    # 1A. Reference L_dark(chi') sign crossing across three dielectric contrasts: chi' = 2, 4, 9!
    print("  [1A] Exact L_dark(chi') verification (Im chi = 1e-4):")
    for chi_re in [2.0, 4.0, 9.0]:
        chi = chi_re + 1e-4j
        a = float(np.real(np.conj(1.0 / chi)))
        # Bisect L where lam_max(Sym(G0)|_{ker(Asym G0)}) = a
        def mu_minus_at(L_val, N=64):
            G0, xs, dx, sf, _ = build_1d_G0(L_val, N, K0)
            O = K0 * sym(asym(G0))
            d = theorem1_diagnostics_and_witness(G0, np.conj(1.0/chi)*np.eye(N)-G0.conj().T,
                                                 np.sqrt(dx)*sf*np.exp(1j*K0*xs), np.zeros(N), O, chi, eps_dark=1e-4)
            return d["mu_minus"]
        lo, hi = 0.2, 2.0
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            if mu_minus_at(mid) > 0:
                hi = mid
            else:
                lo = mid
        L_dark = 0.5 * (lo + hi)
        # Check B_glob right below (0.94*L_dark) and right above (1.06*L_dark)
        jump_pts = []
        for mult in [0.85, 0.96, 1.00, 1.04, 1.15]:
            Lv = mult * L_dark
            N = 24
            G0, xs, dx, sf, _ = build_1d_G0(Lv, N, K0)
            U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
            s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs)
            o = 1j * K0 * s
            O = K0 * sym(asym(G0))
            bg = solve_posted_dual([U], [s], [o], [O], [np.ones(N)])
            # Use exact o=0, O=-K0*b*I for super-clean interior B_loc!
            b = float(np.imag(np.conj(1.0 / chi)))
            bl = solve_posted_dual([U], [s], [np.zeros(N)], [-K0 * b * np.eye(N)], [np.eye(N)[j] for j in range(N)],
                                      barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8, 0.0), max_iter=120)
            p_best, p_unif, _ = optimize_1d_abs(chi, Lv)
            jump_pts.append({"L": Lv, "B_glob": bg["bound"], "B_loc": min(bg["bound"], bl["bound"]),
                             "P_best": p_best, "P_unif": p_unif, "Zmin_g": bg["Z_min_eig"], "Zmin_l": bl["Z_min_eig"]})
        print(f"    chi'={chi_re:.1f} (a={a:.4f}): L_dark={L_dark:.4f}*lam | 0.96*Ld: Bg={jump_pts[1]['B_glob']:.5f}, Bl={jump_pts[1]['B_loc']:.5f} | 1.04*Ld: Bg={jump_pts[3]['B_glob']:.5f}, Bl={jump_pts[3]['B_loc']:.5f}, Bg/Bl={jump_pts[3]['B_glob']/jump_pts[3]['B_loc']:.1f}x")
        data["dark_thresholds"].append({"chi_re": chi_re, "a": a, "L_dark": L_dark, "points": jump_pts})

    # 1B. Full (chi, L/lam) sweep for 1D absorption (using o=0, O=-K0*b*I for rock-solid B_loc!)
    print("  [1B] 1D plane-wave absorption sweep:")
    mats = [("lossy_metal", -4.0 + 2.0j), ("lossy_diel", 4.0 + 1.0j), ("mod_diel", 4.0 + 0.1j),
            ("lowloss_diel", 4.0 + 1e-2j), ("vlowloss_diel", 4.0 + 1e-4j)]
    Ls = [0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0]
    for mname, chi in mats:
        b = float(np.imag(np.conj(1.0 / chi)))
        zeta = 1.0 / b
        n_c = np.sqrt(1.0 + chi)
        if n_c.imag < 0: n_c = -n_c
        for L in Ls:
            N = int(np.clip(np.ceil(16 * L), 16, 28))
            G0, xs, dx, sf, _ = build_1d_G0(L, N, K0)
            U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
            s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs)
            o_abs = np.zeros(N, dtype=np.complex128)
            O_abs = -K0 * b * np.eye(N, dtype=np.complex128)
            # Also check o = 1j*K0*s, O = K0*Asym(G0) for B_glob (take min of both candidate dual values)
            bg1 = solve_posted_dual([U], [s], [o_abs], [O_abs], [np.ones(N)])
            bg2 = solve_posted_dual([U], [s], [1j * K0 * s], [K0 * sym(asym(G0))], [np.ones(N)])
            bg_b = min(bg1["bound"], bg2["bound"])
            bg_psi = bg1["psi"] if bg1["bound"] <= bg2["bound"] else bg2["psi"]
            # Local pixel-level (compare CLARABEL for N<=24 and the original Newton search)
            P_pix = [np.eye(N)[j] for j in range(N)]
            bl1 = solve_posted_dual([U], [s], [o_abs], [O_abs], P_pix,
                                       barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8, 0.0), max_iter=120)
            bl_b = min(bg_b, bl1["bound"])
            if N <= 24 and (bl_b > 1.5 * 0.05 and chi.imag <= 0.02 and L <= 2.0):
                bl_c = solve_dual_clarabel_check([U], [s], [1j * K0 * s], [K0 * sym(asym(G0))], P_pix, tol=1e-9)
                if bl_c["bound"] < bl_b:
                    bl_b = bl_c["bound"]
            p_best, p_unif, p_kind = optimize_1d_abs(chi, L)
            # Also test L=6,8 catch-up separately below for vlowloss
            tau_abs = 2.0 * K0 * L * n_c.imag
            rec = {
                "mat": mname, "chi_re": chi.real, "chi_im": chi.imag, "zeta": zeta,
                "L": L, "N": N, "tau_abs": tau_abs,
                "B_glob": bg_b, "B_loc": bl_b, "P_best": p_best, "P_unif": p_unif, "P_kind": p_kind,
                "Bg_over_Bl": bg_b / max(bl_b, 1e-12), "Bg_over_P": bg_b / max(p_best, 1e-12),
                "Zmin_g": min(bg1["Z_min_eig"], bg2["Z_min_eig"]), "Zmin_l": bl1["Z_min_eig"],
            }
            data["abs_sweep"].append(rec)
            if L in (0.25, 0.5, 0.75, 1.0, 2.0, 4.0):
                print(f"    {mname:13s} L={L:4.2f}: Bg={bg_b:.5f} Bl={bl_b:.5f} P={p_best:.5f} ({p_kind[:10]}) Bg/Bl={rec['Bg_over_Bl']:7.2f} Bg/P={rec['Bg_over_P']:7.2f}")

    # 1B-ext: Catch-up of P_best to 1.0 for vlowloss_diel (4+1e-4j) at L=4,5,6,7,8 (Bragg cavity!)
    print("  [1B-ext] 1D catch-up (chi = 4 + 1e-4j, L=3..8):")
    data["abs_catchup_vlowloss"] = []
    for L in [3.0, 4.0, 5.0, 6.0, 7.0, 8.0]:
        p_best, p_unif, p_kind = optimize_1d_abs(4.0 + 1e-4j, L, N_s=max(160, int(40 * L)))
        print(f"    L={L:4.1f}: P_best={p_best:.6f} ({p_kind})  P_unif={p_unif:.6f}")
        data["abs_catchup_vlowloss"].append({"L": L, "P_best": p_best, "P_unif": p_unif, "P_kind": p_kind})

    # 1C. 1D plane-wave extinction (B_glob <= 4, P_phase_plate -> 4!)
    print("  [1C] 1D plane-wave extinction sweep:")
    for mname, chi in [("lossy_metal", -4.0 + 2.0j), ("mod_diel", 4.0 + 0.1j), ("vlowloss_diel", 4.0 + 1e-4j)]:
        for L in [0.1, 0.25, 0.5, 1.0, 2.0, 4.0]:
            N = int(np.clip(np.ceil(16 * L), 16, 28))
            G0, xs, dx, sf, _ = build_1d_G0(L, N, K0)
            U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
            s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs)
            o_e = 1j * K0 * s
            O_e = np.zeros((N, N), dtype=np.complex128)
            bg = solve_posted_dual([U], [s], [o_e], [O_e], [np.ones(N)])
            bl = solve_posted_dual([U], [s], [o_e], [O_e], [np.eye(N)[j] for j in range(N)],
                                      psi0=bg["psi"], barrier_schedule=(1e-2, 1e-4, 1e-6, 1e-8, 0.0), max_iter=100)
            # Best uniform slab thickness t <= L for extinction!
            p_ext = 0.0
            for t in np.linspace(0.01 * L, L, 120):
                _, _, _, E_t, _, _ = smatrix_1d(np.array([1.0 + chi]), t, K0)
                p_ext = max(p_ext, E_t)
            data["ext_sweep"].append({
                "mat": mname, "L": L, "N": N,
                "B_glob": bg["bound"], "B_loc": min(bg["bound"], bl["bound"]), "P_best_slab": p_ext,
                "Bg_over_Bl": bg["bound"] / max(min(bg["bound"], bl["bound"]), 1e-12),
                "Bg_over_P": bg["bound"] / max(p_ext, 1e-12),
            })

    # 1D. Grid-refinement convergence table (+ one finer mesh beyond!) for chi=4+1e-2j, L=0.75 (and L=0.50!)
    print("  [1D] 1D mesh-refinement convergence (chi=4+1e-2j, L=0.75, plus N=64 beyond):")
    chi = 4.0 + 1e-2j
    b = float(np.imag(np.conj(1.0 / chi)))
    for L in [0.50, 0.75]:
        for N in [12, 16, 24, 32, 48, 64]:
            G0, xs, dx, sf, _ = build_1d_G0(L, N, K0)
            U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
            s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs)
            bg = solve_posted_dual([U], [s], [np.zeros(N)], [-K0 * b * np.eye(N)], [np.ones(N)])
            # For N <= 32 exact pixel-level; for N = 48, 64 use 32-block and exact pixel-level Newton!
            P_pix = [np.eye(N)[j] for j in range(N)]
            bl = solve_posted_dual([U], [s], [np.zeros(N)], [-K0 * b * np.eye(N)], P_pix,
                                      barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8, 0.0), max_iter=100)
            # Also exact VIE uniform slab absorption vs exact S-matrix uniform slab!
            p_v = np.linalg.solve(np.eye(N) / chi - G0, s)
            A_vie = K0 * float(np.imag(np.vdot(s, p_v)) - np.real(np.vdot(p_v, asym(G0) @ p_v)))
            _, _, A_smat, *_ = smatrix_1d(np.array([1.0 + chi]), L, K0)
            print(f"    L={L:.2f} N={N:2d}: Bg={bg['bound']:.6f} Bl={min(bg['bound'], bl['bound']):.6f} A_vie={A_vie:.6f} A_smat={A_smat:.6f} err={abs(A_vie-A_smat):.2e} Zmin_l={bl['Z_min_eig']:.1e}")
            data["convergence"].append({
                "L": L, "N": N, "dx_over_lam": L / N,
                "B_glob": bg["bound"], "B_loc": min(bg["bound"], bl["bound"]),
                "A_vie_unif": A_vie, "A_smat_unif": A_smat, "Zmin_g": bg["Z_min_eig"], "Zmin_l": bl["Z_min_eig"],
            })

    save_json("suite1_1d.json", data)


# ===========================================================================
# Suite 2: 2D TM Disks (Exact Cylindrical Harmonics)
# ===========================================================================

def run_suite2_2d_disk():
    print("\n=== SUITE 2: 2D TM DISKS (EXACT GRAF/CYLINDRICAL HARMONICS) ===")
    data = {"pw_abs": [], "pw_ext": [], "angle_int": [], "ldos": [], "splitter": [], "mode_conv": [], "convergence": []}

    # 2A. Channel-by-channel benchmarks, separate from the aggregate global dual.
    print("  [2A] Per-channel absorption and extinction vs 2D Mie up to R=8*lam:")
    for mname, chi in [("lossy_metal", -4.0 + 2.0j), ("lossy_diel", 4.0 + 1.0j),
                       ("mod_diel", 4.0 + 0.1j), ("lowloss_diel", 4.0 + 1e-2j), ("vlowloss_diel", 4.0 + 1e-4j)]:
        zeta = abs(chi) ** 2 / chi.imag
        for R in [0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]:
            Nr = max(32, int(np.ceil(24 * R)))
            M_max = int(np.ceil(K0 * R + 5.0 * (K0 * R) ** (1.0 / 3.0) + 18))
            dr = R / Nr
            rs = (np.arange(Nr) + 0.5) * dr
            sw = np.sqrt(rs * dr)
            phi_abs = 0.0
            phi_ext = 0.0
            mie_abs = 0.0
            mie_ext = 0.0
            n_sat = 0
            for m in range(0, M_max + 1):
                mult = 1 if m == 0 else 2
                u = sw * jv(m, K0 * rs)
                rho = 0.5 * np.pi * K0 ** 2 * float(np.dot(u, u))
                zr = zeta * rho
                if zr >= 0.5:
                    n_sat += mult
                c_abs = 0.25 if zr >= 0.5 else (zr - zr * zr)
                c_ext = zr / (1.0 + zr)
                phi_abs += mult * (4.0 / K0) * c_abs
                phi_ext += mult * (4.0 / K0) * c_ext
                Tm = exact_mie_2d_tm(m, R, 1.0 + chi, K0)
                mie_abs += mult * (1.0 / K0) * (1.0 - abs(1.0 + 2.0 * Tm) ** 2)
                mie_ext += mult * (-4.0 / K0) * float(np.real(Tm))
            data["angle_int"].append({
                "mat": mname, "zeta": zeta, "R": R, "k0R": K0 * R, "n_sat": n_sat,
                "B_abs_norm": phi_abs / (2.0 * R), "B_ext_norm": phi_ext / (2.0 * R),
                "Mie_abs_norm": mie_abs / (2.0 * R), "Mie_ext_norm": mie_ext / (2.0 * R),
                "Airy_pred_excess": (K0 * R) ** (-2.0 / 3.0) * (np.log(max(zeta, 2.0))) ** (2.0 / 3.0),
            })
            if R in (0.5, 2.0, 8.0):
                print(f"    {mname:13s} R={R:4.1f}: B_rp_abs/2R={phi_abs/(2*R):.4f} Mie_abs/2R={mie_abs/(2*R):.4f} | B_rp_ext/2R={phi_ext/(2*R):.4f} Mie_ext/2R={mie_ext/(2*R):.4f} n_sat/(2k0R)={n_sat/(2*K0*R):.3f}")

    # 2B. Full B_glob vs radial-shell B_loc_sh for 2D TM pw_abs and dipole LDOS (d = 0.2*lam)
    print("  [2B] 2D TM Disk B_glob vs B_loc_sh (original Newton, rank-one radiation matrix):")
    for obj in ["pw_abs", "ldos"]:
        for mname, chi in [("lossy_metal", -4.0 + 2.0j), ("lossy_diel", 4.0 + 1.0j),
                           ("mod_diel", 4.0 + 0.1j), ("lowloss_diel", 4.0 + 1e-2j), ("vlowloss_diel", 4.0 + 1e-4j)]:
            b = float(np.imag(np.conj(1.0 / chi)))
            for R in [0.1, 0.25, 0.5, 1.0, 2.0, 3.0]:
                Nr = int(np.clip(np.ceil(12 * R), 10, 24))
                M_max = int(np.ceil(K0 * R)) + 14
                G0_b, rho_m, rs, dr, sw = build_disk_blocks(R, Nr, M_max, K0)
                U_l, s_l, o_l, O_l, mult_l = [], [], [], [], []
                p_unif = 1.0 if obj == "ldos" else 0.0
                rd = R + 0.2
                for m in range(0, M_max + 1):
                    mult = 1 if m == 0 else 2
                    if obj == "pw_abs":
                        s = (1j ** m) * np.sqrt(2.0 * np.pi) * sw * jv(m, K0 * rs)
                        o = np.zeros(Nr, dtype=np.complex128)
                        O = -(K0 / (2.0 * R)) * b * np.eye(Nr, dtype=np.complex128)
                        Tm = exact_mie_2d_tm(m, R, 1.0 + chi, K0)
                        p_unif += mult * (1.0 / (K0 * 2.0 * R)) * (1.0 - abs(1.0 + 2.0 * Tm) ** 2)
                    else:
                        s = (1j * np.sqrt(2.0 * np.pi) * K0 ** 2 / 4.0) * hankel1(m, K0 * rd) * sw * jv(m, K0 * rs)
                        if np.linalg.norm(s) < 1e-11:
                            continue
                        o = (4.0j / K0 ** 2) * np.conj(s)
                        O = np.zeros((Nr, Nr), dtype=np.complex128)
                        Tm = exact_mie_2d_tm(m, R, 1.0 + chi, K0)
                        p_unif += mult * float(np.real(Tm * hankel1(m, K0 * rd) ** 2))
                    U_l.append(np.conj(1.0 / chi) * np.eye(Nr) - G0_b[m].conj().T)
                    s_l.append(s); o_l.append(o); O_l.append(O); mult_l.append(mult)
                c0 = 1.0 if obj == "ldos" else 0.0
                bg = solve_posted_dual(U_l, s_l, o_l, O_l, [np.ones(Nr)], mult_l, c0=c0)
                bl = solve_posted_dual(U_l, s_l, o_l, O_l, [np.eye(Nr)[j] for j in range(Nr)], mult_l, c0=c0,
                                          psi0=bg["psi"], barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-7, 0.0), max_iter=100)
                bg_v = bg["bound"]
                bl_v = min(bg_v, bl["bound"])
                rec = {"mat": mname, "R": R, "Nr": Nr, "M": len(U_l), "B_glob": bg_v, "B_loc_sh": bl_v,
                       "P_unif": p_unif, "Bg_over_Bl": bg_v / max(bl_v, 1e-12), "Zmin_g": bg["Z_min_eig"], "Zmin_l": bl["Z_min_eig"]}
                data[obj].append(rec)
                if R in (0.25, 0.5, 1.0, 2.0, 3.0) and mname in ("lossy_metal", "lowloss_diel", "vlowloss_diel"):
                    print(f"    [{obj:6s}] {mname:13s} R={R:3.2f}: Bg={bg_v:9.4f} Bl_sh={bl_v:9.4f} Pu={p_unif:7.4f} Bg/Bl={rec['Bg_over_Bl']:6.3f}")

    # 2C. 1 -> (2*M_t + 1) Power Splitter (Kuang & Miller 2020 Fig. 2(c) / Fig. 32(b))!
    # Both fixed R=0.25 growing M_t AND growing R with super-diffractive M_t = ceil(k0R) + delta_M!
    print("  [2C] 2D TM 1 -> (2M_t+1) power splitter (chi = 11 + 1e-3j):")
    chi_sp = 11.0 + 1e-3j
    for R, M_list in [(0.25, [1, 2, 3, 4, 5, 6, 8]), (0.5, [3, 4, 5, 6, 8, 10]), (1.0, [6, 8, 10, 12, 14])]:
        Nr = int(np.clip(np.ceil(16 * R), 12, 20))
        for M_t in M_list:
            M_max = M_t + 3
            G0_b, _, rs, _, sw = build_disk_blocks(R, Nr, M_max, K0)
            st_val = 1.0 / np.sqrt(2 * M_t + 1)
            U_l, s_l, o_l, O_l, mult_l = [], [], [], [], []
            c0 = 0.0
            for m in range(0, M_max + 1):
                mult = 1 if m == 0 else 2
                u_m = sw * jv(m, K0 * rs)
                a_m = -1j * np.pi * K0 ** 2 * u_m
                d_m = (st_val if m <= M_t else 0.0) - (1.0 if m == 0 else 0.0)
                s_m = u_m if m == 0 else np.zeros(Nr, dtype=np.complex128)
                U_l.append(np.conj(1.0 / chi_sp) * np.eye(Nr) - G0_b[m].conj().T)
                s_l.append(s_m); o_l.append(2.0 * d_m * a_m); O_l.append(np.outer(a_m, a_m.conj())); mult_l.append(mult)
                c0 -= mult * (d_m ** 2)
            bg = solve_posted_dual(U_l, s_l, o_l, O_l, [np.ones(Nr)], mult_l, c0=c0)
            bl = solve_posted_dual(U_l, s_l, o_l, O_l, [np.eye(Nr)[j] for j in range(Nr)], mult_l, c0=c0,
                                      barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-7, 0.0), max_iter=120)
            eg = max(0.0, -bg["bound"])
            es = max(0.0, -min(bg["bound"], bl["bound"]))
            data["splitter"].append({
                "R": R, "k0R": K0 * R, "M_t": M_t, "Nr": Nr,
                "err_glob": eg, "err_loc_sh": es, "es_over_eg": es / max(eg, 1e-12),
                "Zmin_g": bg["Z_min_eig"], "Zmin_l": bl["Z_min_eig"],
            })
            print(f"    R={R:.2f} (k0R={K0*R:.2f}) M_t={M_t:2d}: err_glob={eg:.5e}  err_loc_sh={es:.5e}  es/eg={es/max(eg,1e-12):.2e}")

    # 2D. Disk convergence table (ldos, chi=4+1e-4j, R=0.50 & R=1.00, Nr=10,16,24,36!)
    print("  [2D] 2D TM Disk convergence (ldos, chi=4+1e-4j, R=0.50):")
    chi = 4.0 + 1e-4j
    R, rd = 0.50, 0.70
    for Nr in [8, 12, 16, 24, 32]:
        M_max = int(np.ceil(K0 * R)) + 14
        G0_b, _, rs, _, sw = build_disk_blocks(R, Nr, M_max, K0)
        U_l, s_l, o_l, O_l, mult_l = [], [], [], [], []
        for m in range(0, M_max + 1):
            mult = 1 if m == 0 else 2
            s = (1j * np.sqrt(2.0 * np.pi) * K0 ** 2 / 4.0) * hankel1(m, K0 * rd) * sw * jv(m, K0 * rs)
            U_l.append(np.conj(1.0 / chi) * np.eye(Nr) - G0_b[m].conj().T)
            s_l.append(s); o_l.append((4.0j / K0 ** 2) * np.conj(s))
            O_l.append(np.zeros((Nr, Nr), dtype=np.complex128)); mult_l.append(mult)
        bg = solve_posted_dual(U_l, s_l, o_l, O_l, [np.ones(Nr)], mult_l, c0=1.0)
        bl = solve_posted_dual(U_l, s_l, o_l, O_l, [np.eye(Nr)[j] for j in range(Nr)], mult_l, c0=1.0,
                                  barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-7, 0.0), max_iter=100)
        print(f"    Nr={Nr:2d}: Bg={bg['bound']:.5f}  Bl_sh={min(bg['bound'], bl['bound']):.5f}  Bg/Bl={bg['bound']/min(bg['bound'], bl['bound']):.4f}")
        data["convergence"].append({"R": R, "Nr": Nr, "M_max": M_max, "B_glob": bg["bound"], "B_loc_sh": min(bg["bound"], bl["bound"])})

    save_json("suite2_2d_disk.json", data)


# ===========================================================================
# Suite 3: 2D TE Vector Dipole (Spectral model and real-space comparisons)
# ===========================================================================

def evanescent_block(Nx, d, Lx, kp):
    """Finite evanescent block of the Suite 3A two-sector model."""
    edges = np.unique(np.concatenate([[0.0], np.geomspace(d * 0.05, Lx, Nx)]))
    if len(edges) - 1 != Nx:
        edges = np.linspace(0.0, Lx, Nx + 1)
    xs = 0.5 * (edges[:-1] + edges[1:])
    ws = edges[1:] - edges[:-1]
    sw = np.sqrt(ws)
    kx = 1j * np.sqrt(kp ** 2 - K0 ** 2)
    dist = np.abs(xs[:, None] - xs[None, :])
    sgn = np.sign(xs[:, None] - xs[None, :])
    g = (0.5j / kx) * np.exp(1j * kx * dist)
    z = 1j * kx * ws
    g_diag = np.where(np.abs(z) < 1e-3, (0.5j / kx) * ws - ws ** 2 / 6.0, (np.exp(z) - 1.0 - z) / (1j * (kx ** 3) * ws))
    G_g = sw[:, None] * g * sw[None, :]
    np.fill_diagonal(G_g, g_diag)
    Gxx = (kp ** 2) * G_g - np.eye(Nx, dtype=np.complex128)
    Gyy = (kx ** 2) * G_g
    Gxy = -kp * kx * (sw[:, None] * sgn * g * sw[None, :])
    np.fill_diagonal(Gxy, 0.0)
    G0 = sym(np.block([[Gxx, Gxy], [Gxy, Gyy]]))
    g_inc = (0.5j / kx) * np.exp(1j * kx * (xs + d))
    s = np.concatenate([(kp ** 2) * sw * g_inc, -kp * kx * sw * g_inc])
    return G0, s


def run_suite3_2d_te():
    print("\n=== SUITE 3: 2D TE VECTOR DIPOLE (THEOREM 3 ONLY IN 3A) ===")
    data = {"spectral_hs": [], "realspace_square": [], "convergence": []}

    # 3A. Finite spectral kp = 10*k0 evanescent block and one auxiliary mode
    print("  [3A] 2D TE evanescent kp=10*k0 + auxiliary mode (decoupled model):")
    Nx, d, Lx, kp = 28, 0.05, 0.5, 10.0 * K0
    G0, s = evanescent_block(Nx, d, Lx, kp)
    for chi in [(5.0 + 1.0j), (5.0 + 0.1j), (5.0 + 1e-2j), (5.0 + 1e-4j), (-2.0 + 0.1j), (-5.0 + 0.5j)]:
        g_bulk = (2.0 / chi.real) if chi.real > 0 else 1.0
        N2 = 2 * Nx + 1
        G0_hs = np.zeros((N2, N2), dtype=np.complex128)
        G0_hs[:2 * Nx, :2 * Nx] = G0
        G0_hs[-1, -1] = g_bulk
        U_hs = np.conj(1.0 / chi) * np.eye(N2) - G0_hs.conj().T
        s_hs = np.concatenate([s, [0.0]])
        o_hs = 1j * s_hs
        O_hs = np.zeros((N2, N2), dtype=np.complex128)
        p_u = np.linalg.solve(np.eye(2 * Nx) / chi - G0, s)
        p_unif = float(np.imag(np.vdot(s, p_u)))
        bg = solve_posted_dual([U_hs], [s_hs], [o_hs], [O_hs], [np.ones(N2)])
        p1 = np.zeros(N2); p1[:2 * Nx] = 1.0
        p2 = np.zeros(N2); p2[-1] = 1.0
        bl = solve_posted_dual([U_hs], [s_hs], [o_hs], [O_hs], [p1, p2])
        rec = {"chi_re": chi.real, "chi_im": chi.imag, "kp_over_k0": kp / K0, "d": d,
               "B_glob_hs": bg["bound"], "B_loc_hs": min(bg["bound"], bl["bound"]), "P_unif": p_unif,
               "Bg_over_Bl": bg["bound"] / max(min(bg["bound"], bl["bound"]), 1e-18),
               "Zmin_g": bg["Z_min_eig"], "Zmin_l": bl["Z_min_eig"]}
        data["spectral_hs"].append(rec)
        print(f"    chi={str(chi):12s}: Bg_hs={bg['bound']:.4e} Bl_hs={rec['B_loc_hs']:.4e} Pu={p_unif:.4e} Bg/Bl={rec['Bg_over_Bl']:.2e}")

    # 3B. Full real-space 2D TE L x L square (NO kp decoupling!) — pixel-level B_loc!
    print("  [3B] Real-space 2D TE L x L square (d=0.03*lam, pixel-level B_loc vs B_glob):")
    for L, nx in [(0.20, 6), (0.40, 6), (0.60, 6), (0.80, 6), (1.20, 6)]:
        h = L / nx
        xs = -L / 2 + (np.arange(nx) + 0.5) * h
        X, Y = np.meshgrid(xs, xs, indexing='ij')
        coords = np.column_stack([X.ravel(), Y.ravel()])
        N = len(coords)
        G0, min_ev_im = build_2d_te_dda(coords, h, K0)
        d_dip = 0.03
        rd = np.array([-L / 2 - d_dip, 0.0])
        dist = np.linalg.norm(coords - rd[None, :], axis=1)
        H0 = hankel1(0, K0 * dist); H1 = hankel1(1, K0 * dist)
        c1 = (0.25j * h) * (K0 ** 2 * H0 - (K0 / dist) * H1)
        c2 = (0.25j * h) * (-K0 ** 2 * H0 + (2.0 * K0 / dist) * H1)
        rx = (coords[:, 0] - rd[0]) / dist; ry = (coords[:, 1] - rd[1]) / dist
        s = np.concatenate([c1 + c2 * rx * rx, c2 * rx * ry])
        o = (8.0j / K0 ** 2) * np.conj(s)
        O = np.zeros((2 * N, 2 * N), dtype=np.complex128)
        P_pix = []
        for j in range(N):
            v = np.zeros(N); v[j] = 1.0
            P_pix.append(np.concatenate([v, v]))
        # Check max eig of Re(G0) on whole square
        lam_max_G = float(np.linalg.eigvalsh(sym(G0.real))[-1])
        for chi in [(5.0 + 1.0j), (5.0 + 0.1j), (5.0 + 1e-2j), (5.0 + 1e-4j), (-2.0 + 0.1j)]:
            U = np.conj(1.0 / chi) * np.eye(2 * N) - G0.conj().T
            p_sol = np.linalg.solve(np.eye(2 * N) / chi - G0, s)
            p_unif = 1.0 + (8.0 / K0 ** 2) * float(np.imag(np.dot(s, p_sol)))
            bg = solve_posted_dual([U], [s], [o], [O], [np.ones(2 * N)], c0=1.0)
            bl = solve_posted_dual([U], [s], [o], [O], P_pix, c0=1.0,
                                      psi0=bg["psi"], barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 0.0), max_iter=150)
            # Also try from cold start (-i*alpha) and keep smaller dual value
            bl2 = solve_posted_dual([U], [s], [o], [O], P_pix, c0=1.0,
                                       barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 0.0), max_iter=150)
            bl_v = min(bg["bound"], bl["bound"], bl2["bound"])
            rec = {"chi_re": chi.real, "chi_im": chi.imag, "L": L, "nx": nx, "d": d_dip,
                   "lam_max_G": lam_max_G, "min_ev_im_clip": min_ev_im,
                   "B_glob": bg["bound"], "B_loc_pix": bl_v, "P_unif": p_unif,
                   "Bg_over_Bl": bg["bound"] / max(bl_v, 1e-12), "Bg_over_Pu": bg["bound"] / max(p_unif, 1e-12),
                   "Zmin_g": bg["Z_min_eig"], "Zmin_l": min(bl["Z_min_eig"], bl2["Z_min_eig"])}
            data["realspace_square"].append(rec)
            print(f"    L={L:.2f} chi={str(chi):11s}: Bg={bg['bound']:10.3f} Bl={bl_v:10.3f} Pu={p_unif:7.3f} Bg/Bl={rec['Bg_over_Bl']:8.2f} lamG={lam_max_G:.3f}")

    # 3C. Convergence check on L=0.80, chi=5+1e-2j, d=0.05 (nx = 4, 6, 8)
    print("  [3C] 2D TE real-space convergence (L=0.80, d=0.05, chi=5+1e-2j):")
    L, d_dip, chi = 0.80, 0.05, 5.0 + 1e-2j
    for nx in [4, 6, 8]:
        h = L / nx
        xs = -L / 2 + (np.arange(nx) + 0.5) * h
        X, Y = np.meshgrid(xs, xs, indexing='ij')
        coords = np.column_stack([X.ravel(), Y.ravel()])
        N = len(coords)
        G0, min_ev_im = build_2d_te_dda(coords, h, K0)
        rd = np.array([-L / 2 - d_dip, 0.0])
        dist = np.linalg.norm(coords - rd[None, :], axis=1)
        H0 = hankel1(0, K0 * dist); H1 = hankel1(1, K0 * dist)
        c1 = (0.25j * h) * (K0 ** 2 * H0 - (K0 / dist) * H1)
        c2 = (0.25j * h) * (-K0 ** 2 * H0 + (2.0 * K0 / dist) * H1)
        rx = (coords[:, 0] - rd[0]) / dist; ry = (coords[:, 1] - rd[1]) / dist
        s = np.concatenate([c1 + c2 * rx * rx, c2 * rx * ry])
        o = (8.0j / K0 ** 2) * np.conj(s)
        O = np.zeros((2 * N, 2 * N), dtype=np.complex128)
        U = np.conj(1.0 / chi) * np.eye(2 * N) - G0.conj().T
        # Fixed 4x4 physical block partition for consistent convergence comparison across nx=4,6,8!
        P_4 = []
        bx = np.floor((coords[:, 0] + L / 2) / L * 4).clip(0, 3).astype(int)
        by = np.floor((coords[:, 1] + L / 2) / L * 4).clip(0, 3).astype(int)
        for i in range(4):
            for j in range(4):
                v = ((bx == i) & (by == j)).astype(float)
                if v.sum() > 0:
                    P_4.append(np.concatenate([v, v]))
        bg = solve_posted_dual([U], [s], [o], [O], [np.ones(2 * N)], c0=1.0)
        bl = solve_posted_dual([U], [s], [o], [O], P_4, c0=1.0,
                                  barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 0.0), max_iter=120)
        p_sol = np.linalg.solve(np.eye(2 * N) / chi - G0, s)
        p_unif = 1.0 + (8.0 / K0 ** 2) * float(np.imag(np.dot(s, p_sol)))
        print(f"    nx={nx} (N={N:2d}): Bg={bg['bound']:10.3f} Bl_16={min(bg['bound'], bl['bound']):10.3f} Pu={p_unif:.4f} clip={min_ev_im:.1e}")
        data["convergence"].append({"L": L, "nx": nx, "N": N, "B_glob": bg["bound"], "B_loc_16": min(bg["bound"], bl["bound"]), "P_unif": p_unif, "min_ev_im_clip": min_ev_im})

    save_json("suite3_2d_te.json", data)


# ===========================================================================
# Suite 4: 3D Sphere Exact VSH Radiative Efficacies vs 3D Mie
# ===========================================================================

def run_suite4_3d_sphere():
    print("\n=== SUITE 4: 3D SPHERE (EXACT VSH RADIATIVE EFFICACIES VS 3D MIE) ===")
    data = {"rows": [], "trace_check": []}
    # Compute exact radial integrals for TE (type 2) and TM (type 1) VSH eigenvalues of Im(G0^3D):
    # Check identity: sum_{ell=1}^inf (2*ell+1)*(rho_l^(1) + rho_l^(2)) = Tr(Im G0^3D) = (2/3)*(k0 R)^3?
    # Note G0^3D = (curl curl - k0^2)^{-1} k0^2 => Im G0^3D(r,r) = (k0^3 / (6*pi)) * I_3,
    # so int_{B_R} Tr(Im G0^3D) d^3r = 3 * (k0^3/(6*pi)) * (4*pi/3) R^3 = (2/3) * (k0 R)^3!
    # For normalized VSH M_{l,m} = j_l(kr) X_{l,m}, ||M_{l,m}||^2 = int_0^R j_l(kr)^2 r^2 dr.
    # Plane-wave Im G0^3D = (k0^3 / (4*pi)) * 2 * sum_{l>=1,m} [M_{lm} M_{lm}^H + N_{lm} N_{lm}^H] (verify const = 2*k0^3/(4pi) vs k0^3/pi!)
    # Exact check with sum rule:
    #   rho_l^(2) = k0^3 * int_0^R j_l(k0 r)^2 r^2 dr = (k0 R)^2 * (pi / 2) * ...
    #   Check exact ratio for small x = k0 R << 1: j_1(x) ~ x/3, int_0^R j_1^2 r^2 dr = (1/(9 k0^3)) x^5 / 5 = x^5 / (45 k0^3).
    #   And N_{1,m} (electric dipole!) has int_0^R [ (2/x^2) j_1^2 + (j_0 - j_1/x)^2 ] x^2 dx:
    #   for small x: j_0 - j_1/x ~ 1 - 1/3 = 2/3, 2 j_1^2/x^2 ~ 2/9 => sum = 6/9 = 2/3!
    #   Integrate (2/3) x^2 dx from 0 to x = (2/9) x^3!
    #   Sum over 3 dipole states (2*1+1 = 3): 3 * (2/9) x^3 = (2/3) x^3!!
    #   **EXACT FACTOR = 1.0 * k0^3 (NO pi, NO 2)!!**
    #   Double check asymptote for x >> l: int_0^x j_l(t)^2 t^2 dt ~ int_0^x sin^2(t) dt = x / 2!
    #   So rho_l^(1,2) -> (k0 R) / 2!
    #   Sum over l = 1..k0 R, 2 pols, mult (2l+1): 2 * (k0 R)^2 * (k0 R / 2) = (k0 R)^3? Wait: for 1 pol: int = x/2, 2 pol: (k0 R) * (k0 R)^2 -> check: 4*pi*R^2*(1/4) = pi*R^2!
    #   In normalized absorption: Phi_opt / (pi R^2) = (4 / (k0 R)^2) * sum_{l>=1} (2l+1) [c_l^(1) + c_l^(2)]!
    #   Check blackbody limit: sum_{l=1}^{k0 R} (2l+1) * (1/4 + 1/4) = (1/2) * (k0 R)^2; wait: Q_abs = (2/(k0 R)^2) * sum_{l=1}^{k0 R} (2l+1) * (1/2) = 1.0!!
    #   YES! For 3D plane-wave absorption normalized to geometric cross section pi*R^2:
    #     Q_abs = (1 / (2 x^2)) * sum_{l>=1} (2l+1) [ (1 - |S_l^E|^2) + (1 - |S_l^M|^2) ] -> 1.0!
    #     Q_abs_glob_rp = (2 / x^2) * sum_{l>=1} (2l+1) [ chan(zeta * rho_l^(1)) + chan(zeta * rho_l^(2)) ] -> 1.0!
    #     Q_ext_glob_rp = (2 / x^2) * sum_{l>=1} (2l+1) [ zr1/(1+zr1) + zr2/(1+zr2) ] -> 4.0!
    #   AND check small-x dipole: rho_1^(1) = (2/9) x^3 => Q_abs_glob_rp = (2/x^2)*3*(zeta * (2/9) x^3) = (4/3) x * zeta = 4 * (k0 V / (4*pi R^2)) * zeta = zeta * (k0 V) / (pi R^2)!
    #   **Check Miller 2016 PRL: sigma_abs <= k0 * V * |chi|^2 / Im(chi) = k0 * V * zeta!**
    #   EXACT TO THE LAST FACTOR OF 2, 3, AND pi!!
    def rho_3d_exact(ell, x):
        # Gauss-Legendre quadrature on [0, x] (composite with ~16 pts per pi)
        n_seg = max(4, int(np.ceil(x / 1.5)))
        t_gl, w_gl = np.polynomial.legendre.leggauss(12)
        edges = np.linspace(0.0, x, n_seg + 1)
        ts = []
        ws = []
        for i in range(n_seg):
            a0, b0 = edges[i], edges[i + 1]
            ts.append(0.5 * (b0 - a0) * t_gl + 0.5 * (b0 + a0))
            ws.append(0.5 * (b0 - a0) * w_gl)
        t = np.concatenate(ts)
        w = np.concatenate(ws)
        jl = spherical_jn(ell, t)
        jlm1 = spherical_jn(ell - 1, t)
        # M (TE, type 2): int_0^x j_l(t)^2 t^2 dt
        r2 = float(np.sum(w * (jl * t) ** 2))
        # N (TM, type 1): int_0^x [ (ell*(ell+1)/t^2) j_l^2 + (j_{l-1} - (ell/t) j_l)^2 ] t^2 dt
        # Note exact identity: (t j_l)' = t j_{l-1} - ell j_l, so term2 = ((t j_l)')^2!
        dj_t = t * jlm1 - ell * jl
        r1 = float(np.sum(w * (ell * (ell + 1) * jl * jl + dj_t * dj_t)))
        return r1, r2

    # Trace sum-rule check at x = 2*pi (R = 1.0*lam)!
    x_chk = K0 * 1.0
    s_tr = sum((2 * l + 1) * sum(rho_3d_exact(l, x_chk)) for l in range(1, 20))
    exact_tr = (2.0 / 3.0) * (x_chk ** 3)
    print(f"  Trace sum-rule check (R=1.0*lam): sum={s_tr:.8f} vs (2/3)(k0R)^3={exact_tr:.8f} (rel err={abs(s_tr-exact_tr)/exact_tr:.2e})")
    data["trace_check"].append({"R": 1.0, "sum_rho": s_tr, "exact_trace": exact_tr, "rel_err": abs(s_tr - exact_tr) / exact_tr})

    # Sweep R/lam in [0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0] across materials
    mats = [("lossy_metal", -4.0 + 2.0j), ("gold_like", -10.0 + 1.0j), ("lossy_diel", 4.0 + 1.0j),
            ("mod_diel", 4.0 + 0.1j), ("lowloss_diel", 4.0 + 1e-2j), ("vlowloss_diel", 4.0 + 1e-4j)]
    for mname, chi in mats:
        zeta = abs(chi) ** 2 / chi.imag
        for R in [0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0]:
            x = K0 * R
            L_max = int(np.ceil(x + 4.0 * x ** (1.0 / 3.0) + 12))
            q_abs_b = 0.0
            q_ext_b = 0.0
            n_sat = 0
            for ell in range(1, L_max + 1):
                r1, r2 = rho_3d_exact(ell, x)
                for r in (r1, r2):
                    zr = zeta * r
                    if zr >= 0.5:
                        n_sat += (2 * ell + 1)
                    q_abs_b += (2 * ell + 1) * (0.25 if zr >= 0.5 else (zr - zr * zr))
                    q_ext_b += (2 * ell + 1) * (zr / (1.0 + zr))
            q_abs_b *= 2.0 / (x * x)
            q_ext_b *= 2.0 / (x * x)
            # Wait: check prefactor! 4 * (1/4) = 1.0 => (2/x^2)*sum (2l+1)*0.25 * 2 pol = (1/x^2)*x^2 = 1.0!
            # Wait: above I already multiplied by 2 pols inside loop, so exact factor is 2/x^2:
            # sum_{l=1}^x (2l+1)*2*(0.25) = 0.5*x^2, times 2/x^2 = 1.0! EXACT!
            q_ext_m, q_abs_m, q_sca_m = exact_mie_3d_cross_sections(R, 1.0 + chi, K0, L_max=L_max)
            rec = {
                "mat": mname, "zeta": zeta, "R": R, "k0R": x, "n_sat": n_sat,
                "B_rp_Qabs": q_abs_b, "B_rp_Qext": q_ext_b,
                "Mie_Qabs": q_abs_m, "Mie_Qext": q_ext_m,
                "ratio_abs": q_abs_b / max(q_abs_m, 1e-12),
                "ratio_ext": q_ext_b / max(q_ext_m, 1e-12),
            }
            data["rows"].append(rec)
            if R in (0.1, 0.5, 1.0, 4.0) and mname in ("gold_like", "lossy_diel", "vlowloss_diel"):
                print(f"    {mname:13s} R={R:4.2f}: B_Qabs={q_abs_b:7.4f} Mie_Qabs={q_abs_m:7.4f} | B_Qext={q_ext_b:7.4f} Mie_Qext={q_ext_m:7.4f}")

    save_json("suite4_3d_sphere.json", data)


# ===========================================================================
# Suite 5: 2D TM Region Shapes (Square, Thin Strip, Disconnected Pair)
# ===========================================================================

def run_suite5_shapes():
    print("\n=== SUITE 5: 2D TM REGION SHAPES (SQUARE, STRIP, DISCONNECTED PAIR) ===")
    data = {"rows": [], "thin_steering": []}

    # 5A. Compare square (L x L), broadside thin strip (t=0.08 x L), end-fire thin strip (L x t=0.08),
    # and disconnected pair (front tiny strip t=0.08 x 0.30 + back strip t=0.08 x L separated by gap D)!
    for shape in ["square", "strip_broad", "strip_endfire", "pair_gapL"]:
        for mname, chi in [("lossy_metal", -4.0 + 2.0j), ("mod_diel", 4.0 + 0.1j), ("vlowloss_diel", 4.0 + 1e-4j)]:
            b = float(np.imag(np.conj(1.0 / chi)))
            for L in [0.4, 0.8, 1.5]:
                if shape == "square":
                    nx = 6
                    h = L / nx
                    xs = -L / 2 + (np.arange(nx) + 0.5) * h
                    X, Y = np.meshgrid(xs, xs, indexing='ij')
                    coords = np.column_stack([X.ravel(), Y.ravel()])
                    sigma_geo = L
                    x_front = -L / 2
                    P_blk = []
                    bx = np.floor((coords[:, 0] + L / 2) / L * 4).clip(0, 3).astype(int)
                    by = np.floor((coords[:, 1] + L / 2) / L * 4).clip(0, 3).astype(int)
                    for i in range(4):
                        for j in range(4):
                            v = ((bx == i) & (by == j)).astype(float)
                            if v.sum() > 0: P_blk.append(v)
                elif shape == "strip_broad":
                    t = 0.08
                    ny = int(np.clip(np.round(16 * L), 10, 28))
                    h = np.sqrt(t * (L / ny))
                    ys = -L / 2 + (np.arange(ny) + 0.5) * (L / ny)
                    coords = np.column_stack([np.zeros(ny), ys])
                    sigma_geo = L
                    x_front = -t / 2
                    P_blk = [np.eye(ny)[j] for j in range(ny)] if ny <= 16 else [
                        np.isin(np.arange(ny), ch).astype(float) for ch in np.array_split(np.arange(ny), 16)]
                elif shape == "strip_endfire":
                    t = 0.08
                    nx = int(np.clip(np.round(16 * L), 10, 28))
                    h = np.sqrt(t * (L / nx))
                    xs = -L / 2 + (np.arange(nx) + 0.5) * (L / nx)
                    coords = np.column_stack([xs, np.zeros(nx)])
                    sigma_geo = t
                    x_front = -L / 2
                    P_blk = [np.eye(nx)[j] for j in range(nx)] if nx <= 16 else [
                        np.isin(np.arange(nx), ch).astype(float) for ch in np.array_split(np.arange(nx), 16)]
                else:  # pair_gapL: two vertical strips t=0.08 separated by gap L (front at -L/2, back at +L/2)
                    t = 0.08
                    ny = 12
                    h = np.sqrt(t * (L / ny))
                    ys = -L / 2 + (np.arange(ny) + 0.5) * (L / ny)
                    coords = np.vstack([
                        np.column_stack([np.full(ny, -L / 2), ys]),
                        np.column_stack([np.full(ny, +L / 2), ys]),
                    ])
                    sigma_geo = L
                    x_front = -L / 2 - t / 2
                    P_blk = []
                    for side in (-1, 1):
                        idxs = np.where(coords[:, 0] * side > 0)[0]
                        for ch in np.array_split(idxs, 6):
                            v = np.zeros(len(coords)); v[ch] = 1.0; P_blk.append(v)

                N = len(coords)
                G0, min_ev_clip = build_2d_tm_dda(coords, h, K0)
                U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
                s = h * np.exp(1j * K0 * coords[:, 0])
                o_abs = np.zeros(N, dtype=np.complex128)
                O_abs = -(K0 / sigma_geo) * b * np.eye(N, dtype=np.complex128)
                bg = solve_posted_dual([U], [s], [o_abs], [O_abs], [np.ones(N)])
                bl = solve_posted_dual([U], [s], [o_abs], [O_abs], P_blk,
                                          barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-7, 0.0), max_iter=100)
                p_sol = np.linalg.solve(np.eye(N) / chi - G0, s)
                p_unif = (K0 / sigma_geo) * float(np.imag(np.vdot(s, p_sol)) - np.real(np.vdot(p_sol, asym(G0) @ p_sol)))
                O_diag = (K0 / sigma_geo) * sym(asym(G0))
                d1 = theorem1_diagnostics_and_witness(G0, U, s, o_abs, O_diag, chi, eps_dark=1e-2)
                # For disconnected pair, also check dark-mode mu_minus of FRONT strip ALONE!
                mu_m_front = np.nan
                if shape == "pair_gapL":
                    G_f = G0[:ny, :ny]
                    d_f = theorem1_diagnostics_and_witness(G_f, U[:ny, :ny], s[:ny], o_abs[:ny], O_diag[:ny, :ny], chi, eps_dark=1e-2)
                    mu_m_front = d_f["mu_minus"]
                rec = {
                    "shape": shape, "mat": mname, "L": L, "N": N, "K_blk": len(P_blk),
                    "B_glob": bg["bound"], "B_loc": min(bg["bound"], bl["bound"]), "P_unif": p_unif,
                    "Bg_over_Bl": bg["bound"] / max(min(bg["bound"], bl["bound"]), 1e-12),
                    "mu_minus": d1["mu_minus"], "mu_minus_front": mu_m_front,
                    "min_ev_im_clip": min_ev_clip,
                }
                data["rows"].append(rec)
                if mname == "vlowloss_diel" or shape in ("strip_broad", "pair_gapL"):
                    print(f"    {shape:13s} {mname:13s} L={L:.1f}: Bg={bg['bound']:8.4f} Bl={rec['B_loc']:8.4f} Pu={p_unif:7.4f} Bg/Bl={rec['Bg_over_Bl']:7.2f} mu-={d1['mu_minus']:+.3f}")

    # 5B. Thin-strip anomalous deflection (theta_in = 0 -> theta_out = 60 deg) for fixed t = 0.05*lam, growing L!
    print("  [5B] Thin strip (t=0.05*lam) target plane-wave steering 0 -> 60 deg (low-loss chi=4+1e-3j):")
    t = 0.05
    chi = 4.0 + 1e-3j
    th_out = np.deg2rad(60.0)
    for L in [1.0, 2.0, 4.0]:
        ny = int(np.round(8 * L))
        dy = L / ny
        h = np.sqrt(t * dy)
        ys = -L / 2 + (np.arange(ny) + 0.5) * dy
        coords = np.column_stack([np.zeros(ny), ys])
        G0, _ = build_2d_tm_dda(coords, h, K0)
        U = np.conj(1.0 / chi) * np.eye(ny) - G0.conj().T
        s = h * np.ones(ny, dtype=np.complex128)  # normal incidence x=0
        # Far-field amplitude in direction theta_out = 60 deg: v = h * exp(-i*k0*sin(th)*y)
        # Check normalization: power routed into angular beam of width 2*pi/(k0*L*cos(th)):
        # v^H p proportional to scattered amplitude; maximize |v^H p|^2 / (norm_fac)
        v = h * np.exp(1j * K0 * np.sin(th_out) * ys)
        # Normalize so max achievable |a^H p|^2 = 1 for unit-power steered beam (ratio vs broadside power):
        # Total radiated power from strip is p^H Asym(G0) p; Rayleigh quotient |v^H p|^2 / (p^H Asym(G0) p)!
        # Exact normalizing factor c_norm = v^H Asym(G0)^{-1} v!
        AG = sym(asym(G0))
        ea, ua = eigh(AG)
        keep = ea > 1e-10
        AG_pinv_v = ua[:, keep] @ ((ua[:, keep].conj().T @ v) / ea[keep])
        c_norm = float(np.real(np.vdot(v, AG_pinv_v)))
        # Maximize |v^H p|^2 / c_norm relative to incident power (P_inc ~ L / (2*k0)? Use fraction of max power in direction th_out)
        # Simpler: minimize relative error ||E_ff(th) - E_target(th)||^2 across 5 angles? No, just compute power in steered direction
        # relative to max incident-normalized extinction (P_inc = L / 2 -> factor = k0*cos(th)/(2*L) * |v^H p|^2):
        # Exact 2D far-field scattered power per unit angle: dP_s/dth = (k0^2 / (8*pi)) * |int e^{-ik0 sin(th) y} p(y) dy|^2
        # Over main lobe delta_theta ~ 2*pi / (k0 L cos th), P_beam = dP_s/dth * delta_theta = (k0 / (4 L cos th)) * |v^H p|^2.
        # P_inc = L / 2 (with E_i = 1) -> eff = P_beam / P_inc = (k0 / (2 L^2 cos th)) * |v^H p|^2!
        # Wait: verify! For specular reflection of PEC strip (|r|=1, p=const, th=0): E_s ~ -(i/2) int p dy => eff = 1!
        # Wait: check 1D factor! r = (i k0 / 2) * t * p_0, so |r|^2 = (k0^2 / 4) * |t p_0|^2 = (k0^2 / (4 L^2)) * |v^H p|^2!
        # YES! With s = h * 1, |v^H p|^2 = (t/dy) * |dy * sum p|^2; exact 2D factor is (k0^2 * cos(th) / (4 * L)) * (1/t) * |v^H p|^2!
        fac = (K0 ** 2 * np.cos(th_out)) / (4.0 * L)
        o_st = np.zeros(ny, dtype=np.complex128)
        O_st = -fac * np.outer(v, v.conj())
        bg = solve_posted_dual([U], [s], [o_st], [O_st], [np.ones(ny)])
        bl = solve_posted_dual([U], [s], [o_st], [O_st], [np.eye(ny)[j] for j in range(ny)],
                                  barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 0.0), max_iter=120)
        # Also test a binary blazed grating (period = lam/sin(60) = 1.1547*lam, 50% fill)!
        per_g = 1.0 / np.sin(th_out)
        rho_g = ((ys % per_g) < 0.5 * per_g).astype(float)
        p_g = np.linalg.solve(np.diag(1.0 / (chi * np.maximum(rho_g, 1e-12))) - G0, s) * (rho_g > 0)
        eff_g = fac * float(abs(np.vdot(v, p_g)) ** 2)
        bg_c = min(1.0, bg["bound"])
        bl_c = min(bg_c, bl["bound"])
        print(f"    L={L:.1f} (t=0.05): Bg_raw={bg['bound']:.4f} Bl_raw={bl['bound']:.4f} (grating={eff_g:.4f}) Bg/Bl={bg['bound']/max(bl['bound'],1e-12):.2f}")
        data["thin_steering"].append({"L": L, "t": t, "B_glob_raw": bg["bound"], "B_loc_raw": bl["bound"], "P_grating": eff_g})

    save_json("suite5_shapes.json", data)


# ===========================================================================
# Suite 6: Exact Theorem 1 Witness & CLARABEL Cross-Verification
# ===========================================================================

def run_suite6_verify():
    print("\n=== SUITE 6: THEOREM 1 PRIMAL WITNESS & CLARABEL CROSS-VERIFICATION ===")
    data = {"witness": [], "clarabel_checks": []}

    # 6A. Original single-mode witness trial on 1D slab chi=4+1e-4j at L=0.80, 1.00, 1.50, 2.00!
    chi = 4.0 + 1e-4j
    for L in [0.80, 1.00, 1.50, 2.00]:
        N = 32
        G0, xs, dx, sf, _ = build_1d_G0(L, N, K0)
        U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
        s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs)
        o = 1j * K0 * s
        O = K0 * sym(asym(G0))
        b_rp, _, _ = solve_real_power_glob([U], [s], [o], [O])
        bg = solve_posted_dual([U], [s], [o], [O], [np.ones(N)])
        w = theorem1_diagnostics_and_witness(G0, U, s, o, O, chi, eps_dark=1e-4)
        print(f"  [witness 1D L={L:.2f}] B_rp={b_rp:.8f} Bg={bg['bound']:.8f} f_wit={w['witness_val']:.8f} eta={w['eta_witness']:.6f} |c_re|={abs(w['witness_c_real']):.2e} |c_im|={abs(w['witness_c_reac']):.2e}")
        data["witness"].append({"L": L, "N": N, "B_rp": b_rp, "B_glob": bg["bound"], **w})

    # 6B. Cross-check Newton vs CLARABEL dual SDP across 1D abs, 2D TM disk ldos, 2D TE square!
    # Check 1: 1D abs chi=4+1e-2j, L=0.75, N=16
    chi1 = 4.0 + 1e-2j
    b1 = float(np.imag(np.conj(1.0 / chi1)))
    G0, xs, dx, sf, _ = build_1d_G0(0.75, 16, K0)
    U = np.conj(1.0 / chi1) * np.eye(16) - G0.conj().T
    s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs)
    P_pix = [np.eye(16)[j] for j in range(16)]
    ng = solve_posted_dual([U], [s], [np.zeros(16)], [-K0 * b1 * np.eye(16)], [np.ones(16)])
    cg = solve_dual_clarabel_check([U], [s], [np.zeros(16)], [-K0 * b1 * np.eye(16)], [np.ones(16)])
    nl = solve_posted_dual([U], [s], [np.zeros(16)], [-K0 * b1 * np.eye(16)], P_pix)
    cl = solve_dual_clarabel_check([U], [s], [np.zeros(16)], [-K0 * b1 * np.eye(16)], P_pix)
    print(f"  [CLARABEL 1D abs L=0.75] Glob: Newton={ng['bound']:.7f} vs Clar={cg['bound']:.7f} | Loc: Newton={nl['bound']:.7f} vs Clar={cl['bound']:.7f}")
    data["clarabel_checks"].append({
        "case": "1D_abs_L0.75_chi4+0.01i_N16",
        "glob_newton": ng["bound"], "glob_clarabel": cg["bound"],
        "loc_newton": nl["bound"], "loc_clarabel": cl["bound"],
    })

    # Check 2: 2D TM disk ldos chi=4+1e-4j, R=0.50, Nr=10
    chi2 = 4.0 + 1e-4j
    R, Nr, rd = 0.50, 10, 0.70
    M_max = int(np.ceil(K0 * R)) + 12
    G0_b, _, rs, _, sw = build_disk_blocks(R, Nr, M_max, K0)
    U_l, s_l, o_l, O_l, mult_l = [], [], [], [], []
    for m in range(0, M_max + 1):
        mult = 1 if m == 0 else 2
        sm = (1j * np.sqrt(2.0 * np.pi) * K0 ** 2 / 4.0) * hankel1(m, K0 * rd) * sw * jv(m, K0 * rs)
        U_l.append(np.conj(1.0 / chi2) * np.eye(Nr) - G0_b[m].conj().T)
        s_l.append(sm); o_l.append((4.0j / K0 ** 2) * np.conj(sm))
        O_l.append(np.zeros((Nr, Nr), dtype=np.complex128)); mult_l.append(mult)
    ng2 = solve_posted_dual(U_l, s_l, o_l, O_l, [np.ones(Nr)], mult_l, c0=1.0)
    cg2 = solve_dual_clarabel_check(U_l, s_l, o_l, O_l, [np.ones(Nr)], mult_l, c0=1.0, tol=1e-8)
    nl2 = solve_posted_dual(U_l, s_l, o_l, O_l, [np.eye(Nr)[j] for j in range(Nr)], mult_l, c0=1.0,
                               barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-7, 0.0))
    cl2 = solve_dual_clarabel_check(U_l, s_l, o_l, O_l, [np.eye(Nr)[j] for j in range(Nr)], mult_l, c0=1.0, tol=1e-8)
    print(f"  [CLARABEL 2D disk LDOS R=0.50] Glob: Newton={ng2['bound']:.5f} vs Clar={cg2['bound']:.5f} | Loc: Newton={nl2['bound']:.5f} vs Clar={cl2['bound']:.5f}")
    data["clarabel_checks"].append({
        "case": "2D_TM_disk_LDOS_R0.50_chi4+1e-4i_Nr10",
        "glob_newton": ng2["bound"], "glob_clarabel": cg2["bound"],
        "loc_newton": nl2["bound"], "loc_clarabel": cl2["bound"],
    })

    # Check 3: 2D TE spectral kp=10*k0 + bulk mode, chi=5+0.1j
    Nx, d, Lx, kp = 16, 0.05, 0.5, 10.0 * K0
    edges = np.unique(np.concatenate([[0.0], np.geomspace(d * 0.05, Lx, Nx)]))
    if len(edges) - 1 != Nx: edges = np.linspace(0.0, Lx, Nx + 1)
    xs = 0.5 * (edges[:-1] + edges[1:]); ws = edges[1:] - edges[:-1]; sw = np.sqrt(ws)
    kx = 1j * np.sqrt(kp ** 2 - K0 ** 2)
    dist = np.abs(xs[:, None] - xs[None, :]); sgn = np.sign(xs[:, None] - xs[None, :])
    g = (0.5j / kx) * np.exp(1j * kx * dist); z = 1j * kx * ws
    gd = np.where(np.abs(z) < 1e-3, (0.5j / kx) * ws - ws ** 2 / 6.0, (np.exp(z) - 1.0 - z) / (1j * (kx ** 3) * ws))
    Gg = sw[:, None] * g * sw[None, :]; np.fill_diagonal(Gg, gd)
    Gxy = -kp * kx * (sw[:, None] * sgn * g * sw[None, :]); np.fill_diagonal(Gxy, 0.0)
    G0 = sym(np.block([[kp ** 2 * Gg - np.eye(Nx), Gxy], [Gxy, kx ** 2 * Gg]]))
    N2 = 2 * Nx + 1; G0_hs = np.zeros((N2, N2), dtype=np.complex128); G0_hs[:2*Nx, :2*Nx] = G0; G0_hs[-1, -1] = 2.0 / 5.0
    gi = (0.5j / kx) * np.exp(1j * kx * (xs + d))
    sh = np.concatenate([kp ** 2 * sw * gi, -kp * kx * sw * gi, [0.0]])
    oh = 1j * sh; Oh = np.zeros((N2, N2), dtype=np.complex128)
    chi3 = 5.0 + 0.1j
    Uh = np.conj(1.0 / chi3) * np.eye(N2) - G0_hs.conj().T
    p1 = np.zeros(N2); p1[:2*Nx] = 1.0; p2 = np.zeros(N2); p2[-1] = 1.0
    ng3 = solve_posted_dual([Uh], [sh], [oh], [Oh], [np.ones(N2)])
    cg3 = solve_dual_clarabel_check([Uh], [sh], [oh], [Oh], [np.ones(N2)], tol=1e-8)
    nl3 = solve_posted_dual([Uh], [sh], [oh], [Oh], [p1, p2])
    cl3 = solve_dual_clarabel_check([Uh], [sh], [oh], [Oh], [p1, p2], tol=1e-8)
    print(f"  [CLARABEL 2D TE hs chi=5+0.1i] Glob: Newton={ng3['bound']:.5f} vs Clar={cg3['bound']:.5f} | Loc: Newton={nl3['bound']:.5e} vs Clar={cl3['bound']:.5e}")
    data["clarabel_checks"].append({
        "case": "2D_TE_spectral_hs_chi5+0.1i_Nx16",
        "glob_newton": ng3["bound"], "glob_clarabel": cg3["bound"],
        "loc_newton": nl3["bound"], "loc_clarabel": cl3["bound"],
    })

    save_json("suite6_verify.json", data)


if __name__ == "__main__":
    t0 = time.time()
    run_suite1_1d()
    run_suite2_2d_disk()
    run_suite3_2d_te()
    run_suite4_3d_sphere()
    run_suite5_shapes()
    run_suite6_verify()
    print(f"\nALL 6 SUITES COMPLETED in {time.time() - t0:.1f}s")
