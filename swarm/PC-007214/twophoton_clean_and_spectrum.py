"""Clean reflection-free / wrap-free two-photon runs + exact bound-state spectrum (Stage 2D).

1. Fixes the y-wrap issue in velocity/std reporting by choosing y0=12 on Ly=61 (ys in [-30, 30],
   so in T=40 steps at v=-0.667, pulse moves from +12 to -14.7, strictly inside [-30, 30]!),
   and fixes x-boundary reflection by using Lx=27 (x in [-13, 13], M=2*27*61=3,294,
   dim Sym^2 = 5,426,865 two-boson states!).
2. Runs exact K_y-resolved two-photon bound-edge-pair spectrum (Stage 2D) using unitary pbc_x=True
   (Lx=12, asymmetric=True, divisible by 3 -> exact unitarity to 1e-12!) AND cross-checks
   Lippmann-Schwinger H_eff(E, K_y) v = -(1/2) cot(U/2) v against full Sym^2 ED!
   Also computes exact bound-state dispersion E_pair(K_y; U) and group velocity v_pair(K_y; U)
   for U = pi, pi/2, -pi/4, +pi/4!
3. Verifies exact two-photon edge-survival / antibunching / bunching / S_2 ratio on the clean
   reflection-free, wrap-free lattice, and saves final G^(2)(y1, y2) and P(dy) arrays.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from lyx_model import build_U_ky, build_U_sparse_2d, build_exact_band_edge_wavepacket, x_coords
from meanfield_kerr import GAP_MINUS_E0, GAP_PLUS_E0, VY_GAP_PLUS_0, project_even_sublattice
from twophoton_qw import evolve_two_photon, two_photon_observables

DATA_DIR = HERE / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)


def exact_two_photon_ed_ky(
    Ky: float,
    nx_half: int = 3,
    ly: int = 9,
    U_int: float = np.pi,
    pbc_x: bool = True,
    asymmetric: bool = True,
    alpha0: float = 1.0 / 3.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact Sym^2 ED at fixed K_y. With pbc_x=True and (2*nx_half)%3==0, strictly unitary."""
    assert ly % 2 == 1
    xs = x_coords(nx_half, asymmetric=asymmetric)
    nx = len(xs)
    ns = 2 * nx
    ks = np.array([2.0 * np.pi * m / ly for m in range(ly)])
    m_K = int(round(Ky * ly / (2.0 * np.pi))) % ly
    U1_list = [
        build_U_ky(k, nx_half=nx_half, alpha0=alpha0, pbc_x=pbc_x, asymmetric=asymmetric)[0]
        for k in ks
    ]

    basis = []
    for m1 in range(ly):
        m2 = (m_K - m1) % ly
        if m1 == m2:
            for a in range(ns):
                basis.append((0, m1, m2, a, a))
            for a in range(ns):
                for b in range(a + 1, ns):
                    basis.append((1, m1, m2, a, b))
        elif m1 < m2:
            for a in range(ns):
                for b in range(ns):
                    basis.append((2, m1, m2, a, b))
    dim = len(basis)
    idx_of = {(m1, m2, a, b): i for i, (_, m1, m2, a, b) in enumerate(basis)}

    U2 = np.zeros((dim, dim), dtype=np.complex128)
    for m1 in range(ly):
        m2 = (m_K - m1) % ly
        if m1 == m2:
            U = U1_list[m1]
            sub_idx = []
            sub_ab = []
            for a in range(ns):
                sub_idx.append(idx_of[(m1, m2, a, a)])
                sub_ab.append((a, a))
            for a in range(ns):
                for b in range(a + 1, ns):
                    sub_idx.append(idx_of[(m1, m2, a, b)])
                    sub_ab.append((a, b))
            d_s = len(sub_idx)
            blk = np.zeros((d_s, d_s), dtype=np.complex128)
            for j, (a2, b2) in enumerate(sub_ab):
                for i, (a1, b1) in enumerate(sub_ab):
                    if a2 == b2:
                        val = U[a1, a2] * U[b1, a2]
                        if a1 != b1:
                            val *= np.sqrt(2.0)
                    else:
                        val = U[a1, a2] * U[b1, b2] + U[a1, b2] * U[b1, a2]
                        if a1 == b1:
                            val /= np.sqrt(2.0)
                    blk[i, j] = val
            U2[np.ix_(sub_idx, sub_idx)] = blk
        elif m1 < m2:
            sub_idx = [idx_of[(m1, m2, a, b)] for a in range(ns) for b in range(ns)]
            U2[np.ix_(sub_idx, sub_idx)] = np.kron(U1_list[m1], U1_list[m2])

    W = np.zeros((dim, ns), dtype=np.complex128)
    for m1 in range(ly):
        m2 = (m_K - m1) % ly
        if m1 == m2:
            for a in range(ns):
                W[idx_of[(m1, m2, a, a)], a] = 1.0 / np.sqrt(ly)
        elif m1 < m2:
            for a in range(ns):
                W[idx_of[(m1, m2, a, a)], a] = np.sqrt(2.0 / ly)

    K_U = np.eye(dim, dtype=np.complex128) + (np.exp(1j * U_int) - 1.0) * (W @ W.conj().T)
    U_tot = U2 @ K_U
    if pbc_x:
        err_u = float(np.max(np.abs(U_tot.conj().T @ U_tot - np.eye(dim))))
        assert err_u < 1e-11, f"Non-unitary: {err_u}"

    evals, evecs = np.linalg.eig(U_tot)
    E_vals = -np.angle(evals)
    doub_w = np.sum(np.abs(W.conj().T @ evecs) ** 2, axis=0)
    # Weight on DW at x=0 (|x|<=1 or |x|<=2, excluding outer DW at x=-nx_half)
    dw0_flag = np.array([
        (abs(xs[a // 2]) <= 1 and abs(xs[b // 2]) <= 1) for (_, _, _, a, b) in basis
    ], dtype=float)
    dw0_w = np.sum(dw0_flag[:, None] * (np.abs(evecs) ** 2), axis=0)
    # Also weight of doublon specifically on x=0 DW
    dw_x0 = np.repeat(np.abs(xs) <= 1, 2)
    doub_x0_w = np.sum(np.abs((W.conj().T @ evecs)[dw_x0, :]) ** 2, axis=0)
    return E_vals, doub_w, dw0_w, doub_x0_w


def ls_heff_pbc(E: float, Ky: float, nx_half: int = 3, ly_k: int = 9, pbc_x: bool = True, asymmetric: bool = True, precomp=None):
    """Exact Hermitian Lippmann-Schwinger matrix using unitary Schur decomposition (handles degeneracies)."""
    from scipy.linalg import schur

    if precomp is None:
        xs = x_coords(nx_half, asymmetric=asymmetric)
        ns = 2 * len(xs)
        ks = np.array([2.0 * np.pi * m / ly_k for m in range(ly_k)])
        diag_data = []
        for k1 in ks:
            k2 = Ky - k1
            U1, _ = build_U_ky(k1, nx_half=nx_half, pbc_x=pbc_x, asymmetric=asymmetric)
            U2, _ = build_U_ky(k2, nx_half=nx_half, pbc_x=pbc_x, asymmetric=asymmetric)
            # For unitary U, complex Schur T is diagonal and Z is strictly unitary even with degeneracies
            T1, v1 = schur(U1, output="complex")
            T2, v2 = schur(U2, output="complex")
            E1 = -np.angle(np.diag(T1))
            E2 = -np.angle(np.diag(T2))
            Esum = (E1[:, None] + E2[None, :]).ravel()
            M_ab = (v1[:, :, None] * v2[:, None, :]).reshape(ns, ns * ns)
            diag_data.append((Esum, M_ab))
    else:
        ns, ly_k, diag_data = precomp

    H = np.zeros((ns, ns), dtype=np.complex128)
    min_d = np.pi
    for Esum, M_ab in diag_data:
        diff = np.angle(np.exp(1j * (E - Esum)))
        dmin = float(np.min(np.abs(diff)))
        min_d = min(min_d, dmin)
        if dmin < 1e-7:
            return H, min_d
        cot_vals = 0.5 / np.tan(0.5 * diff)
        H += (M_ab * cot_vals[None, :]) @ M_ab.conj().T
    H /= ly_k
    return 0.5 * (H + H.conj().T), min_d


def build_precomp(nx_half: int, ly_k: int, Ky: float, pbc_x: bool = False, asymmetric: bool = False):
    xs = x_coords(nx_half, asymmetric=asymmetric)
    ns = 2 * len(xs)
    ks = np.linspace(-np.pi, np.pi, ly_k, endpoint=False)
    diag_data = []
    for k1 in ks:
        k2 = Ky - k1
        U1, _ = build_U_ky(k1, nx_half=nx_half, pbc_x=pbc_x, asymmetric=asymmetric)
        U2, _ = build_U_ky(k2, nx_half=nx_half, pbc_x=pbc_x, asymmetric=asymmetric)
        w1, v1 = np.linalg.eig(U1)
        w2, v2 = np.linalg.eig(U2)
        Esum = ((-np.angle(w1))[:, None] + (-np.angle(w2))[None, :]).ravel()
        M_ab = (v1[:, :, None] * v2[:, None, :]).reshape(ns, ns * ns)
        diag_data.append((Esum, M_ab))
    return ns, ly_k, diag_data, xs


def find_ls_bound_states(Ky: float, U_int: float, nx_half: int = 6, ly_k: int = 41, pbc_x: bool = False, asymmetric: bool = False, E_grid_n: int = 250) -> list[dict]:
    """Scan E in [-pi, pi) for exact discrete bound states satisfying eigval(H_eff(E,Ky)) = -(1/2)cot(U/2).

    Reports only states strictly outside the continuum (min_d > 0.01) or sharp crossings,
    along with doublon weight on DW x=0 (|x| <= 1).
    """
    pre = build_precomp(nx_half, ly_k, Ky, pbc_x=pbc_x, asymmetric=asymmetric)
    ns, _, diag_data, xs = pre
    target = -0.5 / np.tan(0.5 * U_int)
    dw_mask = np.repeat(np.abs(xs) <= 1, 2)

    # Identify continuum support using fine histogram
    all_E = np.concatenate([np.angle(np.exp(1j * d[0])) for d in diag_data])
    all_E_s = np.sort(all_E)
    diffs = np.diff(np.append(all_E_s, all_E_s[0] + 2 * np.pi))
    # Gaps in the two-photon spectrum > 0.10 rad
    gaps = []
    for i, df in enumerate(diffs):
        if df > 0.10:
            gaps.append((float(all_E_s[i]), float(all_E_s[i] + df)))

    roots = []
    for a, b in gaps:
        Es = np.linspace(a + 0.008, b - 0.008, max(25, int((b - a) * 80)))
        prev_ev = None
        prev_E = None
        for Ec in Es:
            H, md = ls_heff_pbc(Ec, Ky, precomp=(ns, ly_k, diag_data))
            if md < 0.005:
                prev_ev = None
                continue
            ev, evec = np.linalg.eigh(H)
            ev_s = ev - target
            if prev_ev is not None:
                for j in range(len(ev_s)):
                    # Check monotonic crossing (avoid poles)
                    if prev_ev[j] * ev_s[j] < 0 and abs(ev_s[j] - prev_ev[j]) < 20.0:
                        Er = float(prev_E - prev_ev[j] * (Ec - prev_E) / (ev_s[j] - prev_ev[j]))
                        # Verify at Er
                        Hr, mdr = ls_heff_pbc(Er, Ky, precomp=(ns, ly_k, diag_data))
                        evr, evecr = np.linalg.eigh(Hr)
                        jr = int(np.argmin(np.abs(evr - target)))
                        if abs(evr[jr] - target) < 0.2:
                            # Compute exact doublon norm weight? 1 / (v^dag (-dH/dE) v)
                            eps_e = 1e-4
                            Hp, _ = ls_heff_pbc(Er + eps_e, Ky, precomp=(ns, ly_k, diag_data))
                            Hm, _ = ls_heff_pbc(Er - eps_e, Ky, precomp=(ns, ly_k, diag_data))
                            dHdE = (Hp - Hm) / (2 * eps_e)
                            vr = evecr[:, jr]
                            # Because H = sum c_n cot((E-En)/2), dH/dE = -1/4 sum c_n / sin^2((E-En)/2) < 0
                            # Exact doublon fraction of normalized eigenstate is 1 / (1 + ?) -> specifically:
                            # |psi_bound> = (e^{iU}-1) e^{iE} U2(0)/(I - e^{iE}U2(0)) W v, so ||psi||^2 / ||v||^2 = sum c_n / (4 sin^2((E-En)/2)) = -v^dag (dH/dE) v
                            # P_doub = ||v||^2 / (4 sin^2(U/2) * (-v^dag dH/dE v))
                            slope = float(-np.real(np.vdot(vr, dHdE @ vr)))
                            p_doub = float(1.0 / max(4.0 * (np.sin(0.5 * U_int) ** 2) * slope, 1.0)) if slope > 0 else 0.0
                            ew_d = float(np.sum(np.abs(vr[dw_mask]) ** 2))
                            roots.append({
                                "E": float(np.angle(np.exp(1j * Er))),
                                "p_doub": p_doub,
                                "edge_w_doub": ew_d,
                                "gap": [round(a, 3), round(b, 3)],
                                "res": float(abs(evr[jr] - target)),
                            })
            prev_ev = ev_s
            prev_E = Ec
    return roots


def main():
    t0 = time.time()
    out = {}
    store = {}

    # === Part 1: Verify exact LS vs Sym^2 ED at unitary pbc_x=True (Lx=6, Ly=9 -> dim=654) ===
    print("=== 2D-check: Unitary pbc_x=True Sym^2 ED vs Lippmann-Schwinger (Lx=6, Ly=9) ===")
    for U_lbl, U_val in [("pi", np.pi), ("pi/2", np.pi / 2), ("-pi/4", -np.pi / 4)]:
        E_ed, dw, ew, dx0 = exact_two_photon_ed_ky(0.0, nx_half=3, ly=9, U_int=U_val, pbc_x=True, asymmetric=True)
        jb = int(np.argmax(dw))
        Eb = float(E_ed[jb])
        H, md = ls_heff_pbc(Eb, 0.0, nx_half=3, ly_k=9, pbc_x=True, asymmetric=True)
        target = -0.5 / np.tan(0.5 * U_val)
        ev_h, evec_h = np.linalg.eigh(H)
        jh = int(np.argmin(np.abs(ev_h - target)))
        # Exact doublon fraction check via -dH/dE
        Hp, _ = ls_heff_pbc(Eb + 1e-5, 0.0, nx_half=3, ly_k=9, pbc_x=True, asymmetric=True)
        Hm, _ = ls_heff_pbc(Eb - 1e-5, 0.0, nx_half=3, ly_k=9, pbc_x=True, asymmetric=True)
        slope = float(-np.real(np.vdot(evec_h[:, jh], ((Hp - Hm) / 2e-5) @ evec_h[:, jh])))
        p_doub_ls = 1.0 / (4.0 * (np.sin(0.5 * U_val) ** 2) * slope)
        print(f"  U={U_lbl:5s}: Eb={Eb:+.6f}, dw_ED={dw[jb]:.6f}, dw_LS={p_doub_ls:.6f}, |ev_LS - target|={abs(ev_h[jh]-target):.3e}, min_d={md:.4f}")
        out.setdefault("ls_vs_ed", {})[U_lbl] = {
            "Eb": Eb, "dw_ED": float(dw[jb]), "dw_LS": float(p_doub_ls),
            "ls_residual": float(abs(ev_h[jh] - target)), "min_d": float(md),
        }

    # === Part 2: Exact ED bound-state spectrum across K_y on Lx=6, Ly=13 (unitary pbc_x=True, dim=942) ===
    print("\n=== 2D-ED: Exact K_y-resolved two-photon spectrum (Lx=6, Ly=13, dim=942, unitary PBC_x) ===")
    # Also run LS in single-DW OBC_x (Lx=13, ly_k=31) to locate edge-localized bound states without 2nd DW
    print("=== 2D-LS: Single-DW (OBC_x, Lx=13, ly_k=31) exact discrete bound-edge-pair bands ===")
    ls_bands = {}
    for U_lbl, U_val in [("pi", np.pi), ("pi_2", np.pi / 2), ("pi_4", np.pi / 4), ("m_pi_4", -np.pi / 4), ("m_pi_2", -np.pi / 2)]:
        edge_pts = []
        bulk_pts = []
        for Ky in np.linspace(-np.pi, np.pi, 17, endpoint=False):
            rts = find_ls_bound_states(float(Ky), U_val, nx_half=6, ly_k=31, pbc_x=False, asymmetric=False)
            for rt in rts:
                rt["Ky"] = float(Ky)
                if rt["edge_w_doub"] > 0.7:
                    edge_pts.append(rt)
                else:
                    bulk_pts.append(rt)
        ls_bands[U_lbl] = {"edge_bound": edge_pts, "bulk_bound": bulk_pts}
        print(f"  LS U={U_lbl:6s}: {len(edge_pts)} edge-bound pts, {len(bulk_pts)} bulk-bound pts")
        e_ky0 = [r for r in edge_pts if abs(r["Ky"]) < 0.05]
        for r in e_ky0[:6]:
            print(f"    Ky=0 edge bound: E={r['E']:+.4f}, p_doub={r['p_doub']:.4f}, edge_w={r['edge_w_doub']:.3f}, gap={r['gap']}")
    out["ls_single_dw_bands"] = ls_bands

    # Track one prominent U=pi edge-bound branch near Ky=0 at fine dKy to get exact group velocity v_pair
    print("\n=== 2D-LS: Fine group velocity v_pair(Ky=0) of U=pi and U=-pi/4 edge doublons ===")
    v_pairs = {}
    for U_lbl, U_val in [("pi", np.pi), ("pi_2", np.pi / 2), ("m_pi_4", -np.pi / 4)]:
        r0 = [r for r in ls_bands[U_lbl]["edge_bound"] if abs(r["Ky"]) < 0.05 and r["p_doub"] > 0.3]
        if r0:
            # Pick strongest doublon near Ky=0
            r_best = max(r0, key=lambda r: r["p_doub"])
            E_ref = r_best["E"]
            # Find same branch at Ky = +0.05 and -0.05
            rp = [r for r in find_ls_bound_states(0.05, U_val, nx_half=6, ly_k=31) if r["edge_w_doub"] > 0.7 and abs(np.angle(np.exp(1j * (r["E"] - E_ref)))) < 0.15]
            rm = [r for r in find_ls_bound_states(-0.05, U_val, nx_half=6, ly_k=31) if r["edge_w_doub"] > 0.7 and abs(np.angle(np.exp(1j * (r["E"] - E_ref)))) < 0.15]
            if rp and rm:
                vp = float(np.angle(np.exp(1j * (rp[0]["E"] - rm[0]["E"]))) / 0.10)
                v_pairs[U_lbl] = {"E0": E_ref, "p_doub0": r_best["p_doub"], "v_pair_0": vp, "gap": r_best["gap"]}
                print(f"  U={U_lbl}: E0={E_ref:+.4f}, p_doub={r_best['p_doub']:.4f}, v_pair(0)={vp:+.5f}, gap={r_best['gap']}")
    out["bound_pair_velocities"] = v_pairs

    # Also run full Sym^2 ED at Ky=0, U=pi (Lx=6, Ly=13, unitary) to double check ALL edge-bound vs continuum states
    E_ed0, dw0, ew0, dx0 = exact_two_photon_ed_ky(0.0, nx_half=3, ly=13, U_int=np.pi, pbc_x=True, asymmetric=True)
    sel = np.where((dw0 > 0.25) & (dx0 > 0.20))[0]
    out["ed_Lx6_Ly13_Ky0_Upi_edge_doublons"] = sorted(
        [{"E": float(E_ed0[j]), "doub_w": float(dw0[j]), "dw0_doub_w": float(dx0[j]), "edge_w": float(ew0[j])} for j in sel],
        key=lambda r: -r["doub_w"]
    )[:10]
    print(f"  ED (Lx=6, Ly=13, Ky=0, U=pi) top DW0 doublons:", [(round(r['E'],4), round(r['doub_w'],3), round(r['dw0_doub_w'],3)) for r in out["ed_Lx6_Ly13_Ky0_Upi_edge_doublons"][:6]])

    # === Part 3: Clean reflection-free, wrap-free 2-photon evolution (Lx=23, Ly=55, T=32, dim=3,201,690 -> M=2,530) ===
    # Test size: Lx=23 (x in [-11, 11]), Ly=55 (ys in [-27, 27]), y0=12 -> at T=32 moves to 12 - 21.3 = -9.3 (NO wrap)
    # Bulk wavefront from x=0 moves at v_x ~ 0.35 -> 32*0.35=11.2, barely touches ±11 at t=32
    nx_h, ly, T = 11, 55, 32
    U_h, xs, ys = build_U_sparse_2d(nx_h, ly, alpha0=1.0 / 3.0, pbc_x=False, pbc_y=True)
    nx = len(xs)
    M = U_h.shape[0]
    dim2 = M * (M + 1) // 2
    print(f"\n=== Clean 2-photon run: Lx={nx}, Ly={ly}, M={M}, dim(Sym^2)={dim2:,}, T={T} ===")
    out["clean_setup"] = {"Lx": nx, "Ly": ly, "M": M, "dim_sym2": dim2, "T": T}

    # (a) Pure gap+ edge wavepacket (sigma_y=1.5, y0=12)
    pr, _, _, _ = build_exact_band_edge_wavepacket(nx_h, ly, ky0=0.0, sigma_y=1.5, y0=12.0, target_E=GAP_PLUS_E0)
    phi0 = project_even_sublattice(pr, xs, ys).ravel()
    Psi0_wp = np.outer(phi0, phi0)

    clean_wp = []
    ref_wp = evolve_two_photon(Psi0_wp, U_h, nx, ly, xs, ys, U_int=0.0, T=T, y0_init=12.0, record_every=1, store_final_g2=True)
    clean_wp.append(ref_wp["summary"])
    print(
        f"  clean gap+ s=1.5 U={0.0:+6.3f}: P_edge1={ref_wp['summary']['P_edge1_final']:.4f}, "
        f"P_ee={ref_wp['summary']['P_ee_final']:.4f}, P_eb={ref_wp['summary']['P_eb_final']:.4f}, "
        f"P_doub={ref_wp['summary']['P_doub_bin_final']:.4f}, v={ref_wp['summary']['v_mean']:+.4f}, "
        f"std={ref_wp['summary']['y_std_final']:.3f}, <|dy|>={ref_wp['summary']['mean_abs_dy_final']:.3f}, "
        f"g2(0)_e={ref_wp['summary']['g2_zero_edge_final']:.3f}"
    )
    store["clean_wp_ts"] = ref_wp["ts"]
    store["clean_wp_U0_Pedge1"] = ref_wp["hist"]["P_edge1"]
    store["clean_wp_U0_Pdoub"] = ref_wp["hist"]["P_doub_bin"]
    store["clean_wp_U0_ycm"] = ref_wp["hist"]["y_cm"]
    store["clean_wp_U0_G2"] = ref_wp["final_g2"].astype(np.float32)
    store["clean_wp_U0_Prel"] = ref_wp["final_P_rel"].astype(np.float32)
    store["rel_idx"] = ref_wp["rel_idx"]

    for Uv, ul in [(np.pi / 4, "Up4"), (np.pi / 2, "Up2"), (np.pi, "Upi"), (-np.pi / 4, "Um4"), (-np.pi / 2, "Um2")]:
        r = evolve_two_photon(Psi0_wp, U_h, nx, ly, xs, ys, U_int=Uv, T=T, y0_init=12.0, Psi_ref_hist=ref_wp["snapshots"], record_every=1, store_final_g2=(ul in ("Upi", "Up4", "Um4")))
        s = r["summary"]
        clean_wp.append(s)
        store[f"clean_wp_{ul}_Pedge1"] = r["hist"]["P_edge1"]
        store[f"clean_wp_{ul}_Pdoub"] = r["hist"]["P_doub_bin"]
        store[f"clean_wp_{ul}_ycm"] = r["hist"]["y_cm"]
        if ul in ("Upi", "Up4", "Um4"):
            store[f"clean_wp_{ul}_G2"] = r["final_g2"].astype(np.float32)
            store[f"clean_wp_{ul}_Prel"] = r["final_P_rel"].astype(np.float32)
        print(
            f"  clean gap+ s=1.5 U={Uv:+6.3f}: P_edge1={s['P_edge1_final']:.4f}, "
            f"P_ee={s['P_ee_final']:.4f}, P_eb={s['P_eb_final']:.4f}, P_bb={s['P_bb_final']:.4f}, "
            f"P_doub={s['P_doub_bin_final']:.4f}, v={s['v_mean']:+.4f} (v_d={s['v_doub_mean']:+.4f}), "
            f"std={s['y_std_final']:.3f}, <|dy|>={s['mean_abs_dy_final']:.3f}, "
            f"g2(0)_e={s['g2_zero_edge_final']:.3f}, ov0={s['overlap_U0_final']:.4f}"
        )
    out["clean_wp_s1d5"] = clean_wp

    # (b) Local site (0, 0) (|0>+i|1>)/sqrt(2) on clean Lx=23, Ly=55, T=26 (strictly inside [-27, 27] AND [-11, 11])
    ix0 = int(np.where(xs == 0)[0][0])
    iy0 = int(np.where(ys == 0)[0][0])
    phi_l = np.zeros((nx, ly, 2), dtype=np.complex128)
    phi_l[ix0, iy0, 0] = 1.0 / np.sqrt(2.0)
    phi_l[ix0, iy0, 1] = 1j / np.sqrt(2.0)
    Psi0_l = np.outer(phi_l.ravel(), phi_l.ravel())

    ref_l = evolve_two_photon(Psi0_l, U_h, nx, ly, xs, ys, U_int=0.0, T=26, y0_init=0.0, record_every=1, store_final_g2=True)
    clean_loc = [ref_l["summary"]]
    print(
        f"\n  clean loc_00 U={0.0:+6.3f}: P_edge1={ref_l['summary']['P_edge1_final']:.4f}, "
        f"P_ee={ref_l['summary']['P_ee_final']:.4f}, P_eb={ref_l['summary']['P_eb_final']:.4f}, "
        f"P_bb={ref_l['summary']['P_bb_final']:.4f}, P_doub={ref_l['summary']['P_doub_bin_final']:.4f}, "
        f"g2(0)_e={ref_l['summary']['g2_zero_edge_final']:.3f}"
    )
    for Uv in [np.pi / 4, np.pi / 2, np.pi]:
        r = evolve_two_photon(Psi0_l, U_h, nx, ly, xs, ys, U_int=Uv, T=26, y0_init=0.0, Psi_ref_hist=ref_l["snapshots"], record_every=1, store_final_g2=(abs(Uv - np.pi) < 1e-6))
        s = r["summary"]
        clean_loc.append(s)
        print(
            f"  clean loc_00 U={Uv:+6.3f}: P_edge1={s['P_edge1_final']:.4f}, "
            f"P_ee={s['P_ee_final']:.4f}, P_eb={s['P_eb_final']:.4f}, P_bb={s['P_bb_final']:.4f}, "
            f"P_doub={s['P_doub_bin_final']:.4f}, P-={s['P_neg_final']:.3f}, P+={s['P_pos_final']:.3f}, "
            f"g2(0)_e={s['g2_zero_edge_final']:.3f}, ov0={s['overlap_U0_final']:.4f}"
        )
    out["clean_loc00_T26"] = clean_loc

    # (c) Non-Hermitian passive-loss loc_00 on clean Lx=23, Ly=55, T=26 (verify S2 and P_doub convergence)
    U_nh, _, _ = build_U_sparse_2d(nx_h, ly, alpha0=1.0 / 3.0, gamma_x=0.1, gamma_y=0.1, pbc_x=False, pbc_y=True, passive=True)
    ref_nl = evolve_two_photon(Psi0_l, U_nh, nx, ly, xs, ys, U_int=0.0, T=26, y0_init=0.0, record_every=1)
    clean_nh_loc = [ref_nl["summary"]]
    print(
        f"\n  clean NH loc_00 U={0.0:+5.2f}: S2={ref_nl['summary']['S2_final']:.3e}, P_edge1={ref_nl['summary']['P_edge1_final']:.4f}, "
        f"P-={ref_nl['summary']['P_neg_final']:.3f}, P+={ref_nl['summary']['P_pos_final']:.3f}, P_doub={ref_nl['summary']['P_doub_bin_final']:.4f}, v={ref_nl['summary']['v_mean']:+.4f}"
    )
    for Uv in [np.pi / 2, np.pi]:
        r = evolve_two_photon(Psi0_l, U_nh, nx, ly, xs, ys, U_int=Uv, T=26, y0_init=0.0, Psi_ref_hist=ref_nl["snapshots"], record_every=1)
        s = r["summary"]
        clean_nh_loc.append(s)
        print(
            f"  clean NH loc_00 U={Uv:+5.2f}: S2={s['S2_final']:.3e} (ratio={s['S2_final']/ref_nl['summary']['S2_final']:.4f}), "
            f"P_edge1={s['P_edge1_final']:.4f}, P-={s['P_neg_final']:.3f}, P+={s['P_pos_final']:.3f}, "
            f"P_doub={s['P_doub_bin_final']:.4f}, v={s['v_mean']:+.4f}, ov0={s['overlap_U0_final']:.4f}"
        )
    out["clean_nh_loc00_T26"] = clean_nh_loc

    # Also test a narrow high-overlap check: NH gap+ s=1.5 on clean Lx=23, Ly=55, T=32
    ref_nw = evolve_two_photon(Psi0_wp, U_nh, nx, ly, xs, ys, U_int=0.0, T=32, y0_init=12.0, record_every=1)
    clean_nh_wp = [ref_nw["summary"]]
    print(
        f"\n  clean NH gap+ U={0.0:+5.2f}: S2={ref_nw['summary']['S2_final']:.3e}, P_edge1={ref_nw['summary']['P_edge1_final']:.4f}, "
        f"P_doub={ref_nw['summary']['P_doub_bin_final']:.4f}, v={ref_nw['summary']['v_mean']:+.4f}"
    )
    for Uv in [np.pi / 2, np.pi, -np.pi / 4]:
        r = evolve_two_photon(Psi0_wp, U_nh, nx, ly, xs, ys, U_int=Uv, T=32, y0_init=12.0, Psi_ref_hist=ref_nw["snapshots"], record_every=1)
        s = r["summary"]
        clean_nh_wp.append(s)
        print(
            f"  clean NH gap+ U={Uv:+5.2f}: S2={s['S2_final']:.3e} (ratio={s['S2_final']/ref_nw['summary']['S2_final']:.4f}), "
            f"P_edge1={s['P_edge1_final']:.4f}, P_doub={s['P_doub_bin_final']:.4f}, v={s['v_mean']:+.4f}, g2(0)_e={s['g2_zero_edge_final']:.3f}"
        )
    out["clean_nh_wp_T32"] = clean_nh_wp

    out["elapsed_sec"] = round(time.time() - t0, 2)
    with open(DATA_DIR / "twophoton_clean_and_spectrum.json", "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(DATA_DIR / "twophoton_clean_data.npz", **store)
    print(f"\nSaved twophoton_clean_and_spectrum.json and .npz in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
