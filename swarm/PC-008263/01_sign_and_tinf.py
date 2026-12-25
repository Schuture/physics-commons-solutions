"""PC-008263 Script 1: Sign-convention audit, exact skewed-kagome band structure,
Cu-emptying threshold, bare q=0 Theta_II susceptibility, and rigorous t'->inf bound.

Run with:
    OMP_NUM_THREADS=1 python3 submission/PC-008263/01_sign_and_tinf.py
"""
import json
import numpy as np

T_PD = 1.5
DELTA = 3.6
U_DD = 10.5
U_PP = 4.0
V_PD = 1.2
N_H = 1.125  # 12.5% hole doping (1.125 holes/CuO2 cell)


def hk_skew(kx, ky, t_prime, s=1, t_110=0.0, phi=0.0):
    """3-orbital skewed-kagome Bloch Hamiltonian in the hole representation.
    Basis: (d at R, px at R+(1/2,0), py at R+(0,1/2)).
    s = +1: Kung et al. (arXiv:1408.6231 Eq. (1)) direct O-O (-t', 0-flux triangle).
    s = -1: Weber et al. (arXiv:1305.7275) reversed O-O (+t', pi-flux triangle).
    phi = dphi / 3 is the staggered-flux phase (NE triangle CCW: d->px->py->d).
    """
    H = np.zeros((3, 3), dtype=np.complex128)
    H[1, 1] = DELTA
    H[2, 2] = DELTA
    ep = np.exp(1j * phi)
    em = np.exp(-1j * phi)
    H[0, 1] = -T_PD * em * (1.0 + np.exp(-1j * kx))
    H[1, 0] = np.conj(H[0, 1])
    H[0, 2] = -T_PD * ep * (1.0 + np.exp(-1j * ky))
    H[2, 0] = np.conj(H[0, 2])
    H[1, 2] = -s * t_prime * em * (1.0 + np.exp(1j * (kx - ky))) - s * t_110 * (
        np.exp(1j * kx) + np.exp(-1j * ky)
    )
    H[2, 1] = np.conj(H[1, 2])
    return H


def main():
    out = {}
    print("=== 1. Single-triangle eigenvalues (t_pd=1.5, t_pp=0.65, Delta=3.6 eV) ===")
    tri = {}
    for label, s in [("kung_direct", +1), ("weber_reversed", -1)]:
        H_tri = np.array([
            [0.0, -T_PD, -T_PD],
            [-T_PD, DELTA, -s * 0.65],
            [-T_PD, -s * 0.65, DELTA],
        ])
        ev = np.linalg.eigvalsh(H_tri)
        prod = float((-T_PD) * (-s * 0.65) * (-T_PD))
        tri[label] = {"eigenvalues_eV": [round(float(x), 6) for x in ev], "product_eV3": round(prod, 6)}
        print(f"  {label:16s}: {np.round(ev, 5)}  (P_tri = {prod:+.4f} eV^3)")
    out["single_triangle"] = tri

    # Verify checkerboard gauge equivalence on undistorted square lattice:
    # Start from Slater-Koster hole gauge:
    #   d(R)->px(R): -t_pd, d(R)->px(R-x): +t_pd, d(R)->py(R): +t_pd, d(R)->py(R-y): -t_pd
    #   px(R)->py(R): +t_pp, px(R)->py(R-y): -t_pp, px(R-x)->py(R): -t_pp, px(R-x)->py(R-y): +t_pp
    # Gauge g_d(R)=(-1)^(Rx+Ry), g_px(R)=(-1)^(Rx+Ry), g_py(R)=-(-1)^(Rx+Ry)
    def g_d(x, y): return (-1) ** (x + y)
    def g_px(x, y): return (-1) ** (x + y)
    def g_py(x, y): return -((-1) ** (x + y))
    for x in range(2):
        for y in range(2):
            assert g_d(x, y) * (-1) * g_px(x, y) == -1
            assert g_d(x, y) * (+1) * g_px(x - 1, y) == -1
            assert g_d(x, y) * (+1) * g_py(x, y) == -1
            assert g_d(x, y) * (-1) * g_py(x, y - 1) == -1
            assert g_px(x, y) * (+1) * g_py(x, y) == -1
            assert g_px(x, y) * (-1) * g_py(x, y - 1) == -1
            assert g_px(x - 1, y) * (-1) * g_py(x, y) == -1
            assert g_px(x - 1, y) * (+1) * g_py(x, y - 1) == -1
    print("  Verified exact checkerboard gauge mapping Slater-Koster hole signs -> uniform (-t_pd, -t_pp).")

    # Verify exact 1D chain dispersion on O-O sublattice (t_pd=0)
    kF_1d = 0.25 * N_H * np.pi
    tp_c_nonint = DELTA / (2.0 * np.cos(kF_1d))
    tp_c_int = (DELTA + U_PP) / (2.0 * np.cos(kF_1d))
    print(f"\n=== 2. Exact 1D O-O chain emptying thresholds (n_h={N_H}) ===")
    print(f"  k_F = {kF_1d/np.pi:.5f}*pi, cos(k_F) = {np.cos(kF_1d):.6f}")
    print(f"  t'_c (noninteracting) = {tp_c_nonint:.4f} eV")
    print(f"  t'_c (with U_pp={U_PP} upper bound) = {tp_c_int:.4f} eV")
    out["thresholds"] = {
        "kF_over_pi": float(kF_1d / np.pi),
        "cos_kF": float(np.cos(kF_1d)),
        "tp_c_nonint_eV": float(tp_c_nonint),
        "tp_c_Upp_bound_eV": float(tp_c_int),
    }

    # Check noninteracting band scan (L=48) and rigorous t'->inf bound on n_d
    L = 48
    ks = np.linspace(0, 2 * np.pi, L, endpoint=False)
    k_grid = np.array([(kx, ky) for kx in ks for ky in ks])
    Nk = len(k_grid)
    n_occ = int(round(N_H * Nk / 2.0))
    tp_list = [0.65, 1.0, 1.5, 2.0, 2.5, 2.8, 3.0, 3.5, 4.0, 6.0, 8.0, 10.0, 12.0, 20.0]
    scan = {}
    for s, lab in [(+1, "kung_direct"), (-1, "weber_reversed")]:
        print(f"\n=== 3. Noninteracting skewed kagome ({lab}, L={L}) ===")
        print("     t'       mu      n_d      n_p   chi_dphi  nd_bound_elem  nd_bound_LW")
        rows = []
        phi0 = 1e-3
        for tp in tp_list:
            ws = np.empty((Nk, 3))
            vs = np.empty((Nk, 3, 3), dtype=np.complex128)
            wp = np.empty((Nk, 3))
            wm = np.empty((Nk, 3))
            for i, (kx, ky) in enumerate(k_grid):
                w, v = np.linalg.eigh(hk_skew(kx, ky, tp, s=s))
                ws[i], vs[i] = w, v
                wp[i] = np.linalg.eigvalsh(hk_skew(kx, ky, tp, s=s, phi=phi0))
                wm[i] = np.linalg.eigvalsh(hk_skew(kx, ky, tp, s=s, phi=-phi0))
            flat = np.sort(ws.ravel())
            mu = float(0.5 * (flat[n_occ - 1] + flat[n_occ]))
            occ = (ws < mu).astype(float)
            n_d = float(2.0 * np.sum(occ * np.abs(vs[:, 0, :]) ** 2) / Nk)
            n_p = float(2.0 * np.sum(occ * (np.abs(vs[:, 1, :]) ** 2 + np.abs(vs[:, 2, :]) ** 2)) / Nk)
            e0 = 2.0 * np.sum(flat[:n_occ]) / Nk
            ep = 2.0 * np.sum(np.sort(wp.ravel())[:n_occ]) / Nk
            em = 2.0 * np.sum(np.sort(wm.ravel())[:n_occ]) / Nk
            chi_dphi = float(-(ep - 2.0 * e0 + em) / (9.0 * phi0 ** 2))
            gam = 2.0 * tp * np.cos(kF_1d) - DELTA
            gam_lw = 2.0 * tp * np.cos(kF_1d) - DELTA - U_PP
            b_elem = float(min(N_H, (N_H ** 2 * U_PP) / (4.0 * gam) + (32.0 * T_PD ** 2 * N_H) / (gam ** 2))) if gam > 0 else None
            b_lw = float(min(N_H, (32.0 * T_PD ** 2 * N_H) / (gam_lw ** 2))) if gam_lw > 0 else None
            rows.append({
                "t_prime": tp, "mu": round(mu, 6), "n_d": round(n_d, 6), "n_p": round(n_p, 6),
                "chi_dphi": round(chi_dphi, 6),
                "nd_bound_elem": round(b_elem, 6) if b_elem is not None else None,
                "nd_bound_LW": round(b_lw, 6) if b_lw is not None else None,
            })
            be_s = f"{b_elem:14.5f}" if b_elem is not None else "           N/A"
            bl_s = f"{b_lw:12.5f}" if b_lw is not None else "         N/A"
            print(f"  {tp:5.2f} {mu:8.4f} {n_d:8.5f} {n_p:8.5f} {chi_dphi:+10.4f} {be_s} {bl_s}")
        scan[lab] = rows
    out["nonint_scan"] = scan

    with open("submission/PC-008263/data_01_sign_and_tinf.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-008263/data_01_sign_and_tinf.json")


if __name__ == "__main__":
    main()
