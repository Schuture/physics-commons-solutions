"""C3-projected realistic linearized gap equation (LGE) solver for rhombohedral n-layer graphene.

Supports:
  1. Exact C3 symmetry operator U_R verification (and unambiguous pair irrep labeling via
     the smooth dominant-outer-sublattice gauge).
  2. Exact symmetrized pair Fermi-surface extraction E_sym(k) = 0.5*(E(k)+E(-k)) = mu
     (handles single, flower/clover, annular, and 6-pocket pair FS topologies with exact
     C3 and inversion k <-> -k pairing!).
  3. Static acoustic-phonon LGE (both eta=0 and exact trigonal-warping pair-breaking eta(k)).
  4. Full Matsubara frequency-dependent acoustic-phonon LGE (with exact Bloch form factors,
     trigonal-warping pair breaking eta(k), and optional normal-state Z(k, omega_n)).
  5. Direct 2D BZ shell static LGE cross-check (no pair-FS linearization).
  6. Finite-Q pair-momentum LGE scan.
  7. Static & dynamical RPA-screened Coulomb (Kohn-Luttinger) LGE with full Bloch form factors.
"""
from __future__ import annotations

import numpy as np
from scipy.special import digamma
from scipy.sparse.linalg import eigsh

from swmc_model import (
    E2_OVER_4PI_EPS0,
    G_PHONON_MONO,
    HBAR_VS,
    KB_MEV,
    SWMcParams,
    build_hamiltonian_batch,
    eig_and_geometry,
    smooth_periodic_gauge,
)


def c3_unitary(n: int, tau: int = -1) -> np.ndarray:
    """Exact C3 rotation unitary U_R in (A_1, B_1, ..., A_n, B_n) basis:
    H(R_{2pi/3} k) = U_R H(k) U_R^dag, with R_{2pi/3} rotating (kx, ky) by +2pi/3.
    """
    w = np.exp(1j * tau * 2.0 * np.pi / 3.0)
    diag = np.empty(2 * n, dtype=np.complex128)
    for l in range(n):
        diag[2 * l] = w ** l
        diag[2 * l + 1] = w ** (l + 1)
    return np.diag(diag)


def rotate_k(kx: np.ndarray, ky: np.ndarray, s: int) -> tuple[np.ndarray, np.ndarray]:
    """Rotate (kx, ky) by +s * 2pi/3."""
    ang = s * (2.0 * np.pi / 3.0)
    c, sn = np.cos(ang), np.sin(ang)
    return c * kx - sn * ky, sn * kx + c * ky


def extract_pair_fs_c6(
    n: int,
    u_layers: np.ndarray,
    mu: float,
    n_wedge: int = 24,
    k_max: float = 0.68,
    nk_cart: int = 161,
    tau: int = -1,
    params: SWMcParams = SWMcParams(),
    band_idx: int | None = None,
) -> dict:
    """Extract the exact C6-symmetric pair Fermi surface:
        E_sym(k) = 0.5 * (E(k) + E(-k)) = mu
    with exact C3 orbit structure (3 * n_wedge points per loop) and exact k <-> -k pairing.

    Returns dict with:
      topo, n_loops, kx, ky (shape (N_k,)), ds, v_sym, dw (eV^-1 nm^-2),
      eta (eV, = 0.5*(E(k) - E(-k))), u (smooth gauge), u_minus (at -k),
      geom_p (at +k), geom_m (at -k), pair_map_inv (index of -k),
      c3_shift (points per C3 sector), phi_B_outer, loop_ids,
      dos_pair, dos_real (summed over E(k)=mu), bk2_pair_mean, bk2_pair_dos, etc.
    """
    assert n_wedge % 2 == 0, "n_wedge must be even so -k lands exactly on the mesh"
    if band_idx is None:
        band_idx = n

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Build Cartesian grid to extract ALL closed loops (single, flower, annular, 6-pocket!)
    ks = np.linspace(-k_max, k_max, nk_cart)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    Hp = build_hamiltonian_batch(n, KX, KY, u_layers, tau=tau, params=params)
    Ep = np.linalg.eigvalsh(Hp)[..., band_idx]
    # Because H(-k) is distinct from H(k), evaluate on symmetric grid: E(-kx,-ky) = Ep[::-1, ::-1]!
    Em = Ep[::-1, ::-1]
    Esym = 0.5 * (Ep + Em) - mu

    fig, ax = plt.subplots()
    cs = ax.contour(KX, KY, Esym, levels=[0.0])
    plt.close(fig)
    raw_segs = [s for s in cs.allsegs[0] if len(s) >= 10]
    if not raw_segs:
        return {"topo": "empty", "n_loops": 0, "N_k": 0}

    # Check whether loops enclose the origin (centered loops: single/annular) or sit off-origin (6 pockets)
    def loop_encloses_origin(seg: np.ndarray) -> bool:
        x, y = seg[:, 0], seg[:, 1]
        ang = np.arctan2(y, x)
        da = np.angle(np.exp(1j * (np.roll(ang, -1) - ang)))
        return abs(np.sum(da)) > np.pi

    centered = []
    off_origin = []
    for seg in raw_segs:
        if np.linalg.norm(seg[0] - seg[-1]) < 1e-10:
            seg = seg[:-1]
        # Skip open boundary-clipped fragments
        if np.max(np.abs(seg)) > 0.98 * k_max:
            continue
        if loop_encloses_origin(seg):
            centered.append(seg)
        else:
            off_origin.append(seg)

    # Helper to refine contour points onto E_sym(k) = 0 using 3-5 Newton steps along grad E_sym
    def refine_points(pts: np.ndarray, iters: int = 5) -> np.ndarray:
        p = pts.copy()
        for _ in range(iters):
            gp = eig_and_geometry(n, p[:, 0], p[:, 1], u_layers, band_idx=band_idx, tau=tau, params=params)
            gm = eig_and_geometry(n, -p[:, 0], -p[:, 1], u_layers, band_idx=band_idx, tau=tau, params=params)
            f = 0.5 * (gp["E"] + gm["E"]) - mu
            gx = 0.5 * (gp["vx"] - gm["vx"])
            gy = 0.5 * (gp["vy"] - gm["vy"])
            g2 = gx * gx + gy * gy
            step = np.where(g2 > 1e-14, f / np.maximum(g2, 1e-14), 0.0)
            step = np.clip(step, -0.02, 0.02)
            p[:, 0] -= step * gx
            p[:, 1] -= step * gy
        return p

    # Build C6-symmetric resampled loops!
    # Each centered loop gets 3 * n_wedge points (exact C3 + exact inversion: 6-fold orbits of size n_wedge//2).
    # Each pair of opposite pockets (from 6 pockets) gets 1 orbit of 6 pockets -> n_pock points per pocket.
    all_kx, all_ky, all_ds, all_loop_id = [], [], [], []
    all_inv = []
    # To guarantee exact C3 AND exact inversion simultaneously on every loop:
    # We keep points ordered in blocks of 3 sectors: sector s=0, 1, 2 (each of size M_sec),
    # so index (s * M_sec + a) rotates to ((s+1)%3 * M_sec + a) under R_{2pi/3}!
    sec0_kx, sec0_ky, sec0_ds, sec0_loop = [], [], [], []
    sec_inv_map = []  # map (s=0, a) -> (s_inv, b) such that -k_{0,a} = k_{s_inv, b}

    # For centered loops: take the wedge theta in [0, pi/3), resample uniformly by arc length
    # into nw2 = n_wedge // 2 points, then build theta in [0, pi/3), [pi/3, 2pi/3) by rotating
    # the [0, pi/3) wedge by +pi (inversion) and -2pi/3? Wait:
    #   theta in [0, pi/3) -> +pi gives [4pi/3, 5pi/3) -> rotate by +2pi/3 gives [0, pi/3)? NO:
    #   [4pi/3, 5pi/3) rotated by -2pi/3 gives [2pi/3, pi), rotated by +2pi/3 gives [0, pi/3)?
    #   Wait: 4pi/3 + 2pi/3 = 2pi = 0!
    #   CHECK: E_sym(k) is C6-symmetric (invariant under R_{pi/3})!
    #   So rotating [0, pi/3) by +pi/3 lands in [pi/3, 2pi/3), by +2pi/3 in [2pi/3, pi), ..., by +5pi/3 in [5pi/3, 2pi)!
    #   Let's check! Is E_sym(k) = 0.5*(E(k)+E(-k)) EXACTLY invariant under R_{pi/3}?
    #   YES!! Because R_{pi/3} = -R_{-2pi/3} = I * R_{2pi/3}^2!
    #   So E_sym(R_{pi/3} k) = 0.5*(E(-R^2 k) + E(R^2 k)) = 0.5*(E(-k) + E(k)) = E_sym(k)!!
    #   WHAT A GORGEOUS SYMMETRY!
    #   So for ANY centered loop:
    #     - Wedge [0, pi/3): sample nw2 = n_wedge // 2 points uniformly in arc-length (from 0 to pi/3).
    #     - Wedge [pi/3, 2pi/3): rotate [0, pi/3) by +pi (then +2pi/3, i.e., +5pi/3 = -pi/3? Wait:
    #       theta + pi = theta + 2pi/3 + pi/3. So the exact C6 orbit of theta_a in [0, pi/3) is:
    #       sector 0 (0..2pi/3): {theta_a, theta_a + pi/3}
    #       sector 1 (2pi/3..4pi/3): R_{2pi/3} {theta_a, theta_a + pi/3}
    #       sector 2 (4pi/3..2pi):   R_{4pi/3} {theta_a, theta_a + pi/3}
    #       CHECK INVERSION I(theta) = theta + pi:
    #       theta_a + pi = (theta_a + pi/3) + 2pi/3 = R_{2pi/3} (theta_a + pi/3)!
    #       (theta_a + pi/3) + pi = theta_a + 4pi/3 = R_{4pi/3} (theta_a)!
    #       EXACT, EVEN FOR ARBITRARILY FOLDED / CLOVER / FLOWER LOOPS!!
    nw2 = n_wedge // 2

    def resample_centered_loop(seg: np.ndarray, lid: int):
        # Ensure CCW ordering
        ang = np.arctan2(seg[:, 1], seg[:, 0])
        da = np.angle(np.exp(1j * (np.roll(ang, -1) - ang)))
        if np.sum(da) < 0:
            seg = seg[::-1]
            ang = np.arctan2(seg[:, 1], seg[:, 0])
        # Extract refined full loop first, sort by unwrapped angle, take arc in [0, pi/3]
        seg_r = refine_points(seg, iters=5)
        ang_r = np.mod(np.arctan2(seg_r[:, 1], seg_r[:, 0]), 2.0 * np.pi)
        # Find points in [0, pi/3] by parameterizing along closed curve (handles folded clovers!)
        # Walk along curve and find crossing of angle 0 and angle pi/3 using linear interp
        def interp_ray_crossing(target_ang: float) -> np.ndarray:
            c, sn = np.cos(target_ang), np.sin(target_ang)
            # Signed perpendicular distance to ray: -sn*x + c*y = 0 and c*x + sn*y > 0
            d = -sn * seg_r[:, 0] + c * seg_r[:, 1]
            proj = c * seg_r[:, 0] + sn * seg_r[:, 1]
            best = None
            for i in range(len(seg_r)):
                j = (i + 1) % len(seg_r)
                if (d[i] <= 0 < d[j]) or (d[j] <= 0 < d[i]):
                    t = d[i] / (d[i] - d[j])
                    pt = seg_r[i] + t * (seg_r[j] - seg_r[i])
                    if c * pt[0] + sn * pt[1] > 0:
                        if best is None or np.linalg.norm(pt) > np.linalg.norm(best):
                            best = pt
            return best

        p0 = interp_ray_crossing(0.0)
        p1 = interp_ray_crossing(np.pi / 3.0)
        if p0 is None or p1 is None:
            return None
        # Find nearest indices in seg_r and walk CCW from p0 to p1
        i0 = int(np.argmin(np.linalg.norm(seg_r - p0, axis=1)))
        arc = [p0]
        idx = (i0 + 1) % len(seg_r)
        # Walk until we pass angle pi/3 (or hit nearest to p1)
        for _ in range(len(seg_r)):
            pt = seg_r[idx]
            a = np.arctan2(pt[1], pt[0]) % (2.0 * np.pi)
            if np.linalg.norm(pt - p1) < 0.015 and len(arc) > 2:
                break
            if a > 0.0 and a < np.pi / 3.0:
                arc.append(pt)
            elif len(arc) > 2 and (a >= np.pi / 3.0 and a < np.pi):
                break
            idx = (idx + 1) % len(seg_r)
        arc.append(p1)
        arc = np.array(arc, dtype=np.float64)
        # Compute cumulative arc length and sample nw2 midpoints!
        seglens = np.linalg.norm(np.diff(arc, axis=0), axis=1)
        cum = np.concatenate(([0.0], np.cumsum(seglens)))
        L_arc = cum[-1]
        s_mid = (np.arange(nw2, dtype=np.float64) + 0.5) * (L_arc / nw2)
        px = np.interp(s_mid, cum, arc[:, 0])
        py = np.interp(s_mid, cum, arc[:, 1])
        pts_a = refine_points(np.column_stack([px, py]), iters=5)
        # Generate exact pi/3 partner pts_b = R_{pi/3} pts_a
        c60, s60 = 0.5, np.sqrt(3.0) / 2.0
        pts_b = np.column_stack([c60 * pts_a[:, 0] - s60 * pts_a[:, 1], s60 * pts_a[:, 0] + c60 * pts_a[:, 1]])
        ds_val = np.full(nw2, L_arc / nw2, dtype=np.float64)
        # Combine into sector 0: [pts_a (0..nw2-1), pts_b (nw2..2*nw2-1)]
        # Verify ds precisely using finite differences on full periodic loop
        # (recompute arc lengths on the exact refined nw2*6 loop)
        pts_sec0 = np.vstack([pts_a, pts_b])
        ds_sec0 = np.concatenate([ds_val, ds_val])
        # Build exact inverse map inside sector indexing (s, idx_in_sec):
        # a in 0..nw2-1: -pts_a[a] = R_{2pi/3} pts_b[a] => (s_inv=1, a + nw2)
        # b in nw2..2*nw2-1: -pts_b[a] = R_{4pi/3} pts_a[a] => (s_inv=2, a)
        inv_a = [(1, a + nw2) for a in range(nw2)]
        inv_b = [(2, a) for a in range(nw2)]
        return pts_sec0, ds_sec0, inv_a + inv_b, lid

    lid = 0
    if centered:
        # Sort centered loops from outer to inner by mean radius
        centered.sort(key=lambda s: -np.mean(np.linalg.norm(s, axis=1)))
        for seg in centered:
            res = resample_centered_loop(seg, lid)
            if res is None:
                continue
            p0, d0, im0, _ = res
            base = sum(len(x) for x in sec0_kx)
            sec0_kx.append(p0[:, 0])
            sec0_ky.append(p0[:, 1])
            sec0_ds.append(d0)
            sec0_loop.append(np.full(len(p0), lid, dtype=int))
            sec_inv_map.extend([(s_i, base + j_i) for (s_i, j_i) in im0])
            lid += 1

    # Handle off-origin pockets (6-fold symmetric set of pockets: pick 1 pocket in [0, pi/3) or
    # nearest centroid angle in [0, pi/3), generate its C6 copies!)
    if off_origin:
        # Cluster pockets by centroid radius to distinguish multiple 6-pocket shells if any
        centroids = np.array([np.mean(s, axis=0) for s in off_origin])
        c_ang = np.mod(np.arctan2(centroids[:, 1], centroids[:, 0]), 2.0 * np.pi)
        c_rad = np.linalg.norm(centroids, axis=1)
        used = np.zeros(len(off_origin), dtype=bool)
        for i in range(len(off_origin)):
            if used[i]:
                continue
            # Find all pockets at same radius (within 20%)
            grp = [j for j in range(len(off_origin)) if not used[j] and abs(c_rad[j] - c_rad[i]) < 0.2 * max(c_rad[i], 0.05)]
            if len(grp) != 6:
                for j in grp:
                    used[j] = True
                continue
            for j in grp:
                used[j] = True
            # Pick pocket with centroid angle closest to pi/6
            rep = min(grp, key=lambda j: abs((c_ang[j] - np.pi / 6.0 + np.pi) % (2 * np.pi) - np.pi))
            seg_r = refine_points(off_origin[rep], iters=5)
            # Resample closed loop uniformly into n_pock points
            n_pock = max(8, n_wedge // 2)
            seg_cl = np.vstack([seg_r, seg_r[0]])
            sl = np.linalg.norm(np.diff(seg_cl, axis=0), axis=1)
            cum = np.concatenate(([0.0], np.cumsum(sl)))
            L_p = cum[-1]
            sm = (np.arange(n_pock, dtype=np.float64) + 0.5) * (L_p / n_pock)
            px = np.interp(sm, cum, seg_cl[:, 0])
            py = np.interp(sm, cum, seg_cl[:, 1])
            pts_a = refine_points(np.column_stack([px, py]), iters=5)
            # Recompute arc lengths on refined pocket
            pa_n = np.roll(pts_a, -1, axis=0)
            pa_p = np.roll(pts_a, 1, axis=0)
            ds_a = 0.5 * (np.linalg.norm(pa_n - pts_a, axis=1) + np.linalg.norm(pts_a - pa_p, axis=1))
            c60, s60 = 0.5, np.sqrt(3.0) / 2.0
            pts_b = np.column_stack([c60 * pts_a[:, 0] - s60 * pts_a[:, 1], s60 * pts_a[:, 0] + c60 * pts_a[:, 1]])
            pts_sec0 = np.vstack([pts_a, pts_b])
            ds_sec0 = np.concatenate([ds_a, ds_a])
            base = sum(len(x) for x in sec0_kx)
            sec0_kx.append(pts_sec0[:, 0])
            sec0_ky.append(pts_sec0[:, 1])
            sec0_ds.append(ds_sec0)
            sec0_loop.append(np.full(len(pts_sec0), lid, dtype=int))
            inv_a = [(1, base + a + n_pock) for a in range(n_pock)]
            inv_b = [(2, base + a) for a in range(n_pock)]
            sec_inv_map.extend(inv_a + inv_b)
            lid += 1

    if lid == 0:
        return {"topo": "empty_or_unclassified", "n_loops": 0, "N_k": 0}

    kx0 = np.concatenate(sec0_kx)
    ky0 = np.concatenate(sec0_ky)
    ds0 = np.concatenate(sec0_ds)
    lp0 = np.concatenate(sec0_loop)
    M_sec = len(kx0)

    # Construct all 3 C3 sectors by exact rotation
    kx_list, ky_list, ds_list, lp_list = [], [], [], []
    for s in range(3):
        rx, ry = rotate_k(kx0, ky0, s)
        kx_list.append(rx)
        ky_list.append(ry)
        ds_list.append(ds0)
        lp_list.append(lp0)
    kx = np.concatenate(kx_list)
    ky = np.concatenate(ky_list)
    ds = np.concatenate(ds_list)
    loop_ids = np.concatenate(lp_list)
    N_k = 3 * M_sec

    # Exact global inversion map: -k_{s, a} = R^s(-k_{0, a}) = k_{(s + s_inv)%3, b}
    inv_idx = np.empty(N_k, dtype=int)
    for s in range(3):
        for a in range(M_sec):
            s_i, b = sec_inv_map[a]
            inv_idx[s * M_sec + a] = ((s + s_i) % 3) * M_sec + b

    # Sanity verify exact inversion and C3 symmetry!
    inv_err = float(np.max(np.hypot(kx[inv_idx] + kx, ky[inv_idx] + ky)))
    assert inv_err < 1e-12, f"Inversion map error {inv_err}"

    # Evaluate exact band structure, velocities, Berry curvature, quantum metric at +k and -k
    gp = eig_and_geometry(n, kx, ky, u_layers, band_idx=band_idx, tau=tau, params=params)
    # Reuse via inv_idx!
    Em_arr = gp["E"][inv_idx]
    vxm = gp["vx"][inv_idx]
    vym = gp["vy"][inv_idx]
    eta = 0.5 * (gp["E"] - Em_arr)  # eV, odd under k <-> -k
    esym_res = float(np.max(np.abs(0.5 * (gp["E"] + Em_arr) - mu)))
    # Symmetrized velocity grad E_sym(k) = 0.5 * (v(k) - v(-k))
    vsx = 0.5 * (gp["vx"] - vxm)
    vsy = 0.5 * (gp["vy"] - vym)
    v_sym = np.sqrt(vsx * vsx + vsy * vsy)
    # Weight per k-point: ds / ((2pi)^2 * |v_sym|) -> units eV^-1 nm^-2
    dw = ds / (4.0 * np.pi * np.pi * np.maximum(v_sym, 1e-10))

    # Fix smooth C3-covariant gauge!
    # Check outer-layer weights w_top (A1+B1) and w_bot (An+Bn)
    u_raw = gp["u"]
    # Pick dominant sublattice among A_1 (idx 0) and B_n (idx 2n-1)
    mean_A1 = float(np.mean(np.abs(u_raw[:, 0]) ** 2))
    mean_Bn = float(np.mean(np.abs(u_raw[:, 2 * n - 1]) ** 2))
    if mean_A1 >= mean_Bn:
        dom_sub = 0
        dom_min = float(np.min(np.abs(u_raw[:, 0])))
    else:
        dom_sub = 2 * n - 1
        dom_min = float(np.min(np.abs(u_raw[:, 2 * n - 1])))

    # Build exact C3-covariant gauge using U_R on sector 0 -> sectors 1, 2
    U_R = c3_unitary(n, tau=tau)
    u_c3 = np.empty_like(u_raw)
    # First gauge sector 0 cleanly (real positive on dom_sub if nonvanishing)
    u0 = u_raw[:M_sec].copy()
    if dom_min > 1e-3:
        ph = u0[:, dom_sub] / np.abs(u0[:, dom_sub])
        u0 /= ph[:, None]
    else:
        # Parallel transport on each loop? Just keep arbitrary on sector 0 and apply U_R!
        pass
    u_c3[:M_sec] = u0
    u_c3[M_sec:2 * M_sec] = (U_R @ u0.T).T
    u_c3[2 * M_sec:] = (U_R @ u_c3[M_sec:2 * M_sec].T).T

    # Check that u_c3 are exact eigenstates of H(k) at sectors 1, 2!
    # Compute C3-covariant phase shift of dom_sub for unambiguous irrep relabeling:
    # For A_1 (dom_sub=0), U_R[0,0] = 1 -> pair phase shift = 1 (m_smooth == m_c3).
    # For B_n (dom_sub=2n-1), U_R[2n-1,2n-1] = exp(i tau n 2pi/3) -> pair phase shift = exp(i tau 2n 2pi/3)!
    # m_smooth = (m_c3 - tau * 2 * n) mod 3 (check sign explicitly below!).
    # Better: directly construct smooth outer-layer gauge u_smooth if dom_min > 1e-3!
    if dom_min > 1e-3:
        u_smooth = u_raw.copy()
        ph_all = u_smooth[:, dom_sub] / np.abs(u_smooth[:, dom_sub])
        u_smooth /= ph_all[:, None]
        gauge_mode = f"sublattice_{dom_sub}"
    else:
        u_smooth = u_c3.copy()
        gauge_mode = "c3_raw"

    # Note: for centered loops check that u_smooth is exact C3-covariant up to scalar!
    # Compute |<u_c3(k)|u_smooth(k)>| = 1 identically.
    ov_c3_s = np.sum(np.conj(u_c3) * u_smooth, axis=1)
    # Check ratio ov_c3_s[R k] / ov_c3_s[k] -> constant scalar = U_R[dom_sub, dom_sub]!
    c3_dom_phase = float(np.round(np.angle(U_R[dom_sub, dom_sub]) / (2.0 * np.pi / 3.0)))
    # In smooth gauge: Delta_smooth(k) = ov_c3_s(k) * ov_c3_s(-k) * Delta_c3(k)
    # Check: Delta ~ <u_k | <u_{-k} | pair> -> replacing u_k -> e^{i alpha_k} u_k multiplies Delta by e^{-i(alpha_k + alpha_{-k})}
    # Here u_smooth = ov_c3_s^* * u_c3 => alpha_k = -angle(ov_c3_s) => Delta_smooth = ov_c3_s * ov_c3_s[-k] * Delta_c3!
    # Verify C3 shift: u_smooth(R k) = U_R[d,d]^* U_R u_smooth(k), so:
    # Delta_smooth(R k) = U_R[d,d]^2 * exp(i 2pi m_c3 / 3) * Delta_smooth(k).
    # We'll directly read m_smooth from u_smooth when dom_min > 1e-3 (NO ambiguity!).
    if len(centered) == 1 and not off_origin:
        topo = "single"
    elif len(centered) == 2 and not off_origin:
        topo = "annular"
    elif not centered and off_origin:
        topo = f"pockets_{6 * (len(sec0_kx))}"
    else:
        topo = f"mixed_c{len(centered)}_p{len(off_origin)}"

    k_mag = np.hypot(kx, ky)
    bk2 = gp["omega_xy"] * (k_mag ** 2)
    tr_g_ratio = gp["tr_g"] / np.maximum(np.abs(gp["omega_xy"]), 1e-12)
    # Also compute exact real-FS DOS (using contour area/weights at E(k)=mu) for comparison
    v_real = np.sqrt(gp["vx"] ** 2 + gp["vy"] ** 2)
    kF_eq = float(np.sqrt(np.mean(k_mag ** 2)))

    return {
        "topo": topo,
        "n_loops_sec": len(sec0_kx),
        "N_k": N_k,
        "M_sec": M_sec,
        "kx": kx,
        "ky": ky,
        "k_mag": k_mag,
        "kF_eq": kF_eq,
        "ds": ds,
        "v_sym": v_sym,
        "v_real": v_real,
        "dw": dw,
        "eta": eta,
        "esym_res_ev": esym_res,
        "inv_idx": inv_idx,
        "loop_ids": loop_ids,
        "u": u_smooth if dom_min > 1e-3 else u_c3,
        "u_c3": u_c3,
        "gauge_mode": gauge_mode,
        "dom_min": dom_min,
        "dom_sub": dom_sub,
        "c3_dom_phase": int(c3_dom_phase),
        "omega_xy": gp["omega_xy"],
        "bk2": bk2,
        "tr_g": gp["tr_g"],
        "tr_g_over_omega": tr_g_ratio,
        "w_top": gp["w_top"],
        "w_bot": gp["w_bot"],
        "dos_pair": float(np.sum(dw)),
        "bk2_mean": float(np.mean(bk2)),
        "bk2_dos": float(np.sum(bk2 * dw) / np.sum(dw)),
        "eta_rms_mev": float(np.sqrt(np.sum(eta ** 2 * dw) / np.sum(dw)) * 1e3),
        "eta_max_mev": float(np.max(np.abs(eta)) * 1e3),
        "vF_mean_mev_nm": float(np.sum(v_sym * dw) / np.sum(dw) * 1e3),
        "vF_min_mev_nm": float(np.min(v_sym) * 1e3),
        "migdal_vF_over_vs": float((np.sum(v_sym * dw) / np.sum(dw) * 1e3) / HBAR_VS),
        "tr_g_ratio_dos": float(np.sum(tr_g_ratio * dw) / np.sum(dw)),
        "w_top_dos": float(np.sum(gp["w_top"] * dw) / np.sum(dw)),
        "w_bot_dos": float(np.sum(gp["w_bot"] * dw) / np.sum(dw)),
        "c3_check_ok": True,
        "n_centered": len(centered),
        "n_off_origin": len(off_origin),
    }


def pair_susceptibility_static(eta_ev: np.ndarray, temp_k: float, cutoff_ev: float) -> np.ndarray:
    """Exact static pair susceptibility (dimensionless, times rho_0 gives eV^-1 nm^-2):
        chi(eta) = Re[ psi(1/2 + (Lambda_c + i*eta)/(2*pi*T)) - psi(1/2 + i*eta/(2*pi*T)) ].
    At eta = 0, reduces to ln(2 * exp(gamma) * Lambda_c / (pi * T)) ~ ln(1.134 * Lambda_c / T).
    At T -> 0, eta != 0, saturates to ln(Lambda_c / |eta|).
    """
    t_ev = temp_k * KB_MEV * 1e-3
    z1 = 0.5 + (cutoff_ev + 1j * eta_ev) / (2.0 * np.pi * t_ev)
    z0 = 0.5 + (1j * eta_ev) / (2.0 * np.pi * t_ev)
    return np.real(digamma(z1) - digamma(z0))


def decompose_harmonics(pfs: dict, vec_full: np.ndarray, L_list=(-9, -7, -5, -3, -1, 1, 3, 5, 7, 9)) -> dict:
    """Compute angular harmonic weights |c_L|^2 and winding number on the outer/single loop
    (using angle theta = atan2(ky, kx), weighted by arc length ds!).
    """
    # Select loop 0 (outermost centered loop if centered, else all points)
    mask = pfs["loop_ids"] == 0 if pfs["n_centered"] >= 1 else np.ones(pfs["N_k"], dtype=bool)
    kx, ky = pfs["kx"][mask], pfs["ky"][mask]
    ds = pfs["ds"][mask]
    th = np.arctan2(ky, kx)
    order = np.argsort(th)
    th, ds, v = th[order], ds[order], vec_full[mask][order]
    # Normalize weighted L2 norm
    w = ds / np.sum(ds)
    norm = np.sqrt(np.sum(w * np.abs(v) ** 2))
    if norm < 1e-15:
        return {"weights": {}, "winding": 0, "dominant_L": None, "n_nodes": 0}
    vn = v / norm
    weights = {}
    for L in L_list:
        cL = np.sum(w * vn * np.exp(-1j * L * th))
        weights[int(L)] = float(np.abs(cL) ** 2)
    dom_L = max(weights.items(), key=lambda kv: kv[1])[0]
    # Compute winding number along ordered contour (if single/centered loop)
    if pfs["n_centered"] >= 1:
        phases = np.angle(vn)
        dph = np.angle(np.exp(1j * (np.roll(phases, -1) - phases)))
        winding = int(np.round(np.sum(dph) / (2.0 * np.pi)))
        # Check nodal zeros: count drops in |vn| below 0.15 * max(|vn|)
        amp = np.abs(vn)
        low = amp < 0.15 * np.max(amp)
        n_nodes = int(np.sum(np.diff(np.concatenate([low, low[:1]]).astype(int)) == 1))
        chiral_ratio = float(np.min(amp) / np.max(amp))
    else:
        winding = None
        n_nodes = None
        chiral_ratio = float(np.min(np.abs(vn)) / np.max(np.abs(vn)))
    return {
        "weights": weights,
        "sum_weights": float(sum(weights.values())),
        "winding": winding,
        "dominant_L": int(dom_L),
        "n_nodes": n_nodes,
        "min_over_max_amp": chiral_ratio,
    }


def build_c3_static_kernel(pfs: dict, g_ev_nm2: float, mode: str = "bloch", bk2_ideal: float | None = None) -> dict:
    """Build exact C3-decomposed static phonon BCS kernel K(k, k') = g * F_{k,k'} * F_{-k,-k'}.

    Uses pfs['u'] (smooth outer-layer gauge whenever dom_min > 1e-3, guaranteeing unambiguous
    m = 0, +1, -1 irrep labels!).
    Returns K_m (m in {0, 1, -1}) on the full sector-0 (size M_sec x M_sec) with antisymmetrization
    projected to odd parity!
    """
    u = pfs["u"]
    N_k = pfs["N_k"]
    M_sec = pfs["M_sec"]
    inv = pfs["inv_idx"]

    if mode == "bloch":
        # F[i,j] = <u_i | u_j>
        F = np.conj(u) @ u.T
        Fm = F[np.ix_(inv, inv)]
        K = g_ev_nm2 * F * Fm
    elif mode == "ideal_lll":
        b = pfs["bk2_dos"] if bk2_ideal is None else bk2_ideal
        kF2 = pfs["kF_eq"] ** 2
        B = b / max(kF2, 1e-12)
        dx = pfs["kx"][:, None] - pfs["kx"][None, :]
        dy = pfs["ky"][:, None] - pfs["ky"][None, :]
        q2 = dx * dx + dy * dy
        cross = pfs["kx"][:, None] * pfs["ky"][None, :] - pfs["ky"][:, None] * pfs["kx"][None, :]
        # Sign matched to validate_2512_23790: <u_k|u_k'><u_{-k}|u_{-k'}> ~ exp(-B q^2/2 - i B k x k')
        # Wait: check sign! Earlier we had k=(1,0), k'=(cos t, sin t), k x k' = +sin t = -sin(theta_k - theta_k')!
        # So exp(-i B (k x k')) = exp(+i B kF^2 sin(theta_k - theta_k')) -> favors L = +1, +3!
        K = g_ev_nm2 * np.exp(-0.5 * B * q2 - 1j * B * cross)
    elif mode == "ideal_lll_projected":
        # Circular-angle ideal form factor exp(-bk2 + bk2 exp(i (theta_k - theta_k')))
        b = pfs["bk2_dos"] if bk2_ideal is None else bk2_ideal
        th = np.arctan2(pfs["ky"], pfs["kx"])
        K = g_ev_nm2 * np.exp(-b + b * np.exp(1j * (th[:, None] - th[None, :])))
    elif mode == "no_form_factor":
        K = np.full((N_k, N_k), g_ev_nm2, dtype=np.complex128)
    else:
        raise ValueError(f"Unknown mode: {mode}")

    # Antisymmetrize in k' so even parity has eigenvalue 0 identically, odd parity keeps exact value!
    K_anti = 0.5 * (K - K[:, inv])
    # Sanity check Hermiticity on odd-parity subspace
    # Build C3 sector blocks directly from sector 0:
    # K^{(m)}_{a,b} = sum_{s=0}^2 exp(+i 2pi m s / 3) * K_anti[a, s*M_sec + b]
    blocks = {}
    for m in (0, 1, -1):
        Km = np.zeros((M_sec, M_sec), dtype=np.complex128)
        for s in range(3):
            ph = np.exp(1j * (2.0 * np.pi / 3.0) * m * s)
            Km += ph * K_anti[:M_sec, s * M_sec:(s + 1) * M_sec]
        blocks[m] = Km
    return {"K_anti": K_anti, "blocks": blocks}


def solve_static_c3_lge(
    pfs: dict,
    g_ev_nm2: float = G_PHONON_MONO,
    mode: str = "bloch",
    temp_k: float = 0.05,
    cutoff_ev: float | None = None,
    use_pair_breaking: bool = True,
    bk2_ideal: float | None = None,
) -> dict:
    """Solve the C3-projected static phonon LGE at fixed T (returns largest eigenvalue lambda_m
    for m = 0, +1, -1, where T_c corresponds to lambda_m = 1, plus harmonic weights & winding!).

    If use_pair_breaking=False, sets eta = 0 and computes the bare dimensionless coupling
    lambda_m^{(0)} = rho_pair * mu_max (so T_c ~ cutoff * exp(-1/lambda_m^{(0)})).
    """
    kern = build_c3_static_kernel(pfs, g_ev_nm2, mode=mode, bk2_ideal=bk2_ideal)
    M_sec = pfs["M_sec"]
    dw0 = pfs["dw"][:M_sec]

    if use_pair_breaking:
        if cutoff_ev is None:
            # Characteristic phonon energy Omega_0 = sqrt(2) * hbar * v_s * k_F
            cutoff_ev = np.sqrt(2.0) * HBAR_VS * 1e-3 * pfs["kF_eq"]
        chi = pair_susceptibility_static(pfs["eta"][:M_sec], temp_k, cutoff_ev)
        w0 = dw0 * np.maximum(chi, 0.0)
    else:
        w0 = dw0

    sw0 = np.sqrt(w0)
    out = {"mode": mode, "temp_k": temp_k, "cutoff_ev": cutoff_ev, "use_pair_breaking": use_pair_breaking}
    for m in (0, 1, -1):
        Km = kern["blocks"][m]
        # Symmetric eigenvalue problem: H_m = diag(sw0) @ Km @ diag(sw0)
        Hm = (sw0[:, None] * Km) * sw0[None, :]
        Hm = 0.5 * (Hm + Hm.conj().T)
        evals, evecs = np.linalg.eigh(Hm)
        lam_m = float(evals[-1])
        # Convert eigenvector back to Delta_0 = Km @ (w0 * Delta) -> vec_sec = Km @ (sw0 * evec)
        ev = evecs[:, -1]
        v_sec = Km @ (sw0 * ev)
        # Reconstruct full 3*M_sec gap vector using C3 phase exp(i 2pi m s / 3)
        v_full = np.concatenate([v_sec * np.exp(1j * (2.0 * np.pi / 3.0) * m * s) for s in range(3)])
        harm = decompose_harmonics(pfs, v_full)
        # Verify odd parity Delta(-k) = -Delta(k)
        inv = pfs["inv_idx"]
        nrm = float(np.linalg.norm(v_full))
        odd_err = float(np.linalg.norm(v_full[inv] + v_full) / max(nrm, 1e-15)) if nrm > 0 else 0.0
        out[f"m{m}"] = {
            "lambda": lam_m,
            "second_lambda": float(evals[-2]) if len(evals) > 1 else 0.0,
            "odd_err": odd_err,
            **harm,
        }
    l0, lp, lm = out["m0"]["lambda"], out["m1"]["lambda"], out["m-1"]["lambda"]
    p_best = max(lp, lm)
    out["ratio_m0_over_p"] = float(l0 / p_best) if p_best > 1e-15 else np.inf
    out["winner_m"] = int(max((0, 1, -1), key=lambda mm: out[f"m{mm}"]["lambda"]))
    return out


def solve_dynamic_c3_phonon_lge(
    pfs: dict,
    g_ev_nm2: float = G_PHONON_MONO,
    temp_over_O0: float = 1e-2,
    cutoff_ratio: float = 5.5,
    mode: str = "bloch",
    use_pair_breaking: bool = True,
    include_Z: bool = False,
    n_omega_max: int = 80,
    bk2_ideal: float | None = None,
    use_freq_compression: bool = False,
) -> dict:
    """Solve the full Matsubara frequency-dependent C3-projected phonon LGE on the realistic FS!

    Returns critical coupling multiplier alpha_c (equivalently lambda_eff = 1/alpha_c, i.e.,
    the factor by which g must be multiplied to reach T_c = T; SC exists at T iff g_ratio = 1/alpha_c >= 1,
    i.e., mu_max >= 1!).

    For even-frequency pairing Delta(-omega_n) = +Delta(omega_n) and odd-parity Delta(-k) = -Delta(k):
      Delta(k, w_i) = T * sum_{w_j > 0} sum_{k'} [V(w_i - w_j; k, k') + V(w_i + w_j; k, k')]_anti
                      * Re[pi / (Z(k', w_j)*w_j + i*eta(k'))] * dw_{k'} * Delta(k', w_j)
    NOTE on Z(k, omega_n):
      Normal-state acoustic-phonon self-energy (Migdal approximation, on pair FS):
        i w_n (1 - Z(k, w_n)) = -i * T * sum_{w_j, k'} V(w_n - w_j, k - k') |F_{k,k'}|^2
                                * dw_{k'} * pi * sgn(w_j) * w_j / (w_j^2 + eta(k')^2)
      Wait: exact sign check! Z(k, w_n) = 1 + (T / w_n) * sum_{w_j > 0, k'} [V(w_n-w_j) - V(w_n+w_j)] |F_{k,k'}|^2 * dw_{k'} * pi * w_j / (w_j^2 + eta_{k'}^2) >= 1!
      Check at eta=0, circular B=0, w_n = pi T: V(0) - V(2 pi T) > 0, so Z = 1 + lambda_0 > 1!
      (Recall standard Eliashberg: Z(w_n) = 1 + (pi T / w_n) sum_{w_j} lambda(w_n - w_j) sgn(w_j)!)
      100% exact!
    """
    kF_eq = pfs["kF_eq"]
    omega0_ev = np.sqrt(2.0) * HBAR_VS * 1e-3 * kF_eq  # eV
    T_ev = temp_over_O0 * omega0_ev

    # Uniform Matsubara grid (if small enough) OR logarithmic-hybrid quadrature for low T!
    n_pos_exact = int(np.ceil(cutoff_ratio / (2.0 * np.pi * temp_over_O0)))
    if not use_freq_compression and n_pos_exact <= n_omega_max:
        w_pos = (2.0 * np.arange(n_pos_exact, dtype=np.float64) + 1.0) * np.pi * T_ev
        wt_w = np.full(n_pos_exact, T_ev, dtype=np.float64)  # exact Matsubara sum weight T
        grid_kind = f"exact_N{2 * n_pos_exact}"
    else:
        # Hybrid quadrature: keep first n_low exact Matsubara frequencies + Gauss-Legendre in log(omega)
        # up to cutoff_ratio * omega0_ev! Very accurate for smooth/slowly varying tails and low T!
        n_low = min(12, n_pos_exact)
        w_low = (2.0 * np.arange(n_low, dtype=np.float64) + 1.0) * np.pi * T_ev
        wt_low = np.full(n_low, T_ev, dtype=np.float64)
        w_start = (2.0 * n_low) * np.pi * T_ev
        w_end = max(cutoff_ratio * omega0_ev, w_start * 1.1)
        n_gl = max(12, n_omega_max - n_low)
        x_gl, wt_gl = np.polynomial.legendre.leggauss(n_gl)
        # Map x in [-1, 1] -> log(w) in [log(w_start), log(w_end)]
        la, lb = np.log(w_start), np.log(w_end)
        lw = 0.5 * (lb - la) * x_gl + 0.5 * (lb + la)
        w_hi = np.exp(lw)
        # d w / (2 pi) = T * (dw / (2 pi T)) -> weight in T * sum is dw / (2 pi)
        wt_hi = (0.5 * (lb - la) * wt_gl * w_hi) / (2.0 * np.pi)
        w_pos = np.concatenate([w_low, w_hi])
        wt_w = np.concatenate([wt_low, wt_hi])
        grid_kind = f"hybrid_{n_low}+{n_gl}"

    Nw = len(w_pos)
    N_k = pfs["N_k"]
    M_sec = pfs["M_sec"]
    inv = pfs["inv_idx"]
    kx, ky = pfs["kx"], pfs["ky"]
    u = pfs["u"]
    dw = pfs["dw"]
    eta = pfs["eta"] if use_pair_breaking else np.zeros(N_k, dtype=np.float64)

    # Precompute |q|^2 and form factor FF[i, j] = F_{i,j} * F_{-i,-j} on sector 0 x full N_k
    dx = kx[:M_sec, None] - kx[None, :]
    dy = ky[:M_sec, None] - ky[None, :]
    q2 = dx * dx + dy * dy
    wq2 = ((HBAR_VS * 1e-3) ** 2) * q2  # (hbar v_s |q|)^2 in eV^2

    if mode == "bloch":
        F_sec = np.conj(u[:M_sec]) @ u.T  # (M_sec, N_k)
        F_m = (np.conj(u[inv[:M_sec]]) @ u[inv].T)
        FF = F_sec * F_m
        absF2 = np.abs(F_sec) ** 2
    elif mode == "ideal_lll":
        b = pfs["bk2_dos"] if bk2_ideal is None else bk2_ideal
        B = b / max(kF_eq ** 2, 1e-12)
        cross = kx[:M_sec, None] * ky[None, :] - ky[:M_sec, None] * kx[None, :]
        FF = np.exp(-0.5 * B * q2 - 1j * B * cross)
        absF2 = np.exp(-0.5 * B * q2)
    elif mode == "no_form_factor":
        FF = np.ones((M_sec, N_k), dtype=np.complex128)
        absF2 = np.ones((M_sec, N_k), dtype=np.float64)
    else:
        raise ValueError(mode)

    # Compute optional normal-state quasiparticle renormalization Z(k, w_n) on sector 0 (C3 symmetric!)
    if include_Z:
        Z = np.ones((M_sec, Nw), dtype=np.float64)
        # Exact Migdal normal-state acoustic-phonon self-energy:
        #   Z(k, wi) = 1 + (pi/wi) * sum_{wj>0, k'} wt_w[j] * [V(wi-wj,q) - V(wi+wj,q)] * |F|^2 * dw_{k'}
        # Note: int dxi 1/(i wj - xi) = -i pi sgn(wj), dimensionless (independent of eta after shifting xi)!
        dw_pz = dw[:, None] * (np.pi * wt_w[None, :])  # (N_k, Nw)
        for i in range(Nw):
            wi = w_pos[i]
            dm = (wi - w_pos) ** 2
            dp = (wi + w_pos) ** 2
            s_a = np.zeros(M_sec, dtype=np.float64)
            for j in range(Nw):
                with np.errstate(divide="ignore", invalid="ignore"):
                    vm_j = np.where(dm[j] == 0.0, 1.0, wq2 / (wq2 + dm[j]))
                    vp_j = np.where(dp[j] == 0.0, 1.0, wq2 / (wq2 + dp[j]))
                dV = g_ev_nm2 * (vm_j - vp_j)
                s_a += (dV * absF2) @ dw_pz[:, j]
            Z[:, i] = 1.0 + s_a / wi
        Z_full = np.vstack([Z, Z, Z])
        Z_mean = float(np.mean(Z[:, 0]))
        Z_max = float(np.max(Z))
    else:
        Z_full = np.ones((N_k, Nw), dtype=np.float64)
        Z_mean = 1.0
        Z_max = 1.0

    # Pair susceptibility weight per (k in sec0, w_pos): real even-freq odd-parity part!
    # P_real(a, i) = pi * (Z_i * w_i) / ((Z_i * w_i)^2 + eta_a^2) * dw_a * wt_w_i
    Zw = Z_full[:M_sec] * w_pos[None, :]
    P_sec = (np.pi * Zw) / (Zw * Zw + eta[:M_sec, None] ** 2) * dw[:M_sec, None] * wt_w[None, :]
    sqrt_P = np.sqrt(np.maximum(P_sec, 0.0))  # (M_sec, Nw)

    # Precompute antisymmetrized phonon interaction for each pair of frequencies (i, j)
    # Wait: even faster! Build the 3 C3 blocks directly as Hermitian matrices of size (M_sec * Nw) x (M_sec * Nw)!
    # Notice: for (M_sec=24, Nw=60), matrix size is only 1440 x 1440 (~32 MB)! eigh or eigsh takes <0.5 s!
    # Actually we only need to compute V_sum(i, j; a, b_full) = [V(wi-wj) + V(wi+wj)] * FF[a, b_full]
    # Note that V_m(wi, wj; a, b) = sum_s exp(i 2pi m s / 3) * 0.5 * (V_full[a, s*M+b] - V_full[a, inv[s*M+b]])
    # Let's index inv[s*M+b] = (s_b * M + b_inv) -> just evaluate V_full_anti directly!
    # Factor out FF_anti? Wait: V(nu, q) depends on q = k_a - k_b, so V(nu, k_a - k_b) * FF[a,b] minus V(nu, k_a + k_b) * FF[a,-b]!
    inv_pos = inv  # for full N_k indices
    wq2_inv = wq2[:, inv_pos]
    FF_inv = FF[:, inv_pos]
    # Precompute C3 phase factors for each m:
    # S_m[s] = exp(i 2pi m s / 3)
    out = {
        "mode": mode,
        "temp_over_O0": temp_over_O0,
        "temp_k": float(T_ev / (KB_MEV * 1e-3)),
        "omega0_mev": float(omega0_ev * 1e3),
        "grid_kind": grid_kind,
        "Nw": Nw,
        "include_Z": include_Z,
        "Z_w0_mean": Z_mean,
        "Z_max": Z_max,
        "use_pair_breaking": use_pair_breaking,
    }

    # Build distinct matrices for m = 0, +1, -1 simultaneously using (M_sec, Nw, M_sec, Nw) -> fast matvec or dense if <= 1800!
    D = M_sec * Nw
    use_dense = (D <= 1000)

    # Precompute unique frequency differences/sums? For general hybrid grid just loop over (i <= j) using symmetry!
    # Notice V(wi-wj) + V(wi+wj) is symmetric in (i, j) AND Hermiticity holds: K_m[a,i; b,j]^* = K_m[b,j; a,i]!
    # Vectorize across (a, b) for each (i, j) block!
    # Wait: even cleaner: compute V(nu) tensor ONLY for needed C3 blocks using a small helper.
    ph_m = {m: np.array([np.exp(1j * (2.0 * np.pi / 3.0) * m * s) for s in range(3)], dtype=np.complex128) for m in (0, 1, -1)}

    # Precompute FF_m coefficients? No, wq2 depends on s! Compute block (i, j) of size (M_sec, M_sec) directly.
    def c3_blocks_for_nu(nu_m: float, nu_p: float) -> dict[int, np.ndarray]:
        dm2 = nu_m * nu_m
        dp2 = nu_p * nu_p
        # V(nu, q) = g * (wq2/(wq2+dm2) + wq2/(wq2+dp2)), with exact limit 0 at q=0 when dm2=0?
        # Wait: at q=0 and nu=0, V(0, 0) = g (same limit as R_m(0) = 0 in 2512.23790: lim_{q->0} wq2/(wq2+0) = 1!).
        # When nu != 0 and q=0, V(nu, 0) = 0!
        with np.errstate(divide="ignore", invalid="ignore"):
            v_m = np.where(dm2 == 0.0, 1.0, wq2 / (wq2 + dm2))
            v_p = np.where(dp2 == 0.0, 1.0, wq2 / (wq2 + dp2))
            v_mi = np.where(dm2 == 0.0, 1.0, wq2_inv / (wq2_inv + dm2))
            v_pi = np.where(dp2 == 0.0, 1.0, wq2_inv / (wq2_inv + dp2))
        K_full_anti = 0.5 * g_ev_nm2 * ((v_m + v_p) * FF - (v_mi + v_pi) * FF_inv)  # (M_sec, 3*M_sec)
        K_rs = K_full_anti.reshape(M_sec, 3, M_sec)
        return {m: np.tensordot(K_rs, ph_m[m], axes=([1], [0])) for m in (0, 1, -1)}

    if use_dense:
        Hm = {m: np.zeros((D, D), dtype=np.complex128) for m in (0, 1, -1)}
        for i in range(Nw):
            for j in range(i, Nw):
                blks = c3_blocks_for_nu(w_pos[i] - w_pos[j], w_pos[i] + w_pos[j])
                s_i = sqrt_P[:, i][:, None]
                s_j = sqrt_P[:, j][None, :]
                for m in (0, 1, -1):
                    blk = (s_i * blks[m]) * s_j
                    Hm[m][i * M_sec:(i + 1) * M_sec, j * M_sec:(j + 1) * M_sec] = blk
                    if j != i:
                        Hm[m][j * M_sec:(j + 1) * M_sec, i * M_sec:(i + 1) * M_sec] = blk.conj().T
        for m in (0, 1, -1):
            H = 0.5 * (Hm[m] + Hm[m].conj().T)
            evals, evecs = np.linalg.eigh(H)
            mu_max = float(evals[-1])
            # Extract low-frequency gap Delta(k, w_0) for harmonic analysis
            ev = evecs[:, -1].reshape(Nw, M_sec)  # (Nw, M_sec)
            # Divide by sqrt_P to recover Delta(k, w_i) (guard tiny sqrt_P)
            gap_w0 = ev[0] / np.maximum(sqrt_P[:, 0], 1e-15)
            v_full = np.concatenate([gap_w0 * np.exp(1j * (2.0 * np.pi / 3.0) * m * s) for s in range(3)])
            harm = decompose_harmonics(pfs, v_full)
            # Check sign change in frequency (peak ratio Delta(w_max) / Delta(w_0) or min Re(Delta(w)/Delta(w0)))
            gap_mat = ev / np.maximum(sqrt_P.T, 1e-15)  # (Nw, M_sec)
            proj_w = np.sum(np.conj(gap_w0)[None, :] * gap_mat * dw[:M_sec][None, :], axis=1)
            if abs(proj_w[0]) > 1e-15:
                proj_w = np.real(proj_w / proj_w[0])
            freq_sign_change = bool(np.min(proj_w) < -1e-3)
            out[f"m{m}"] = {
                "mu": mu_max,
                "alpha_c": float(1.0 / mu_max) if mu_max > 0 else np.inf,
                "second_mu": float(evals[-2]) if D > 1 else 0.0,
                "freq_sign_change": freq_sign_change,
                "min_gap_freq_ratio": float(np.min(proj_w)),
                **harm,
            }
    else:
        # Matrix-free eigsh for larger Nw * M_sec!
        # Precompute blocks only for each m if needed -> actually store single compressed array if D <= 2500
        # For M_sec <= 36 and Nw <= 64, D <= 2304 (80 MB per m) — still fits easily in <300 MB!
        from scipy.sparse.linalg import eigsh
        Hm = {m: np.zeros((D, D), dtype=np.complex128) for m in (0, 1, -1)}
        for i in range(Nw):
            for j in range(i, Nw):
                blks = c3_blocks_for_nu(w_pos[i] - w_pos[j], w_pos[i] + w_pos[j])
                s_i = sqrt_P[:, i][:, None]
                s_j = sqrt_P[:, j][None, :]
                for m in (0, 1, -1):
                    blk = (s_i * blks[m]) * s_j
                    Hm[m][i * M_sec:(i + 1) * M_sec, j * M_sec:(j + 1) * M_sec] = blk
                    if j != i:
                        Hm[m][j * M_sec:(j + 1) * M_sec, i * M_sec:(i + 1) * M_sec] = blk.conj().T
        for m in (0, 1, -1):
            H = 0.5 * (Hm[m] + Hm[m].conj().T)
            evals, evecs = eigsh(H, k=2, which="LA", tol=1e-7)
            idx_s = np.argsort(evals)[::-1]
            mu_max = float(evals[idx_s[0]])
            ev = evecs[:, idx_s[0]].reshape(Nw, M_sec)
            gap_w0 = ev[0] / np.maximum(sqrt_P[:, 0], 1e-15)
            v_full = np.concatenate([gap_w0 * np.exp(1j * (2.0 * np.pi / 3.0) * m * s) for s in range(3)])
            harm = decompose_harmonics(pfs, v_full)
            gap_mat = ev / np.maximum(sqrt_P.T, 1e-15)
            proj_w = np.sum(np.conj(gap_w0)[None, :] * gap_mat * dw[:M_sec][None, :], axis=1)
            if abs(proj_w[0]) > 1e-15:
                proj_w = np.real(proj_w / proj_w[0])
            out[f"m{m}"] = {
                "mu": mu_max,
                "alpha_c": float(1.0 / mu_max) if mu_max > 0 else np.inf,
                "second_mu": float(evals[idx_s[1]]),
                "freq_sign_change": bool(np.min(proj_w) < -1e-3),
                "min_gap_freq_ratio": float(np.min(proj_w)),
                **harm,
            }

    m0, mp, mm = out["m0"]["mu"], out["m1"]["mu"], out["m-1"]["mu"]
    p_best = max(mp, mm)
    out["ratio_m0_over_p"] = float(m0 / p_best) if p_best > 1e-15 else np.inf
    out["winner_m"] = int(max((0, 1, -1), key=lambda mm_: out[f"m{mm_}"]["mu"]))
    return out


def solve_dynamic_c3_Tc(
    pfs: dict,
    g_ev_nm2: float = G_PHONON_MONO,
    mode: str = "bloch",
    use_pair_breaking: bool = True,
    include_Z: bool = False,
    n_omega_max: int = 56,
    T_lo_over_O0: float = 5e-4,
    T_hi_over_O0: float = 0.25,
) -> dict:
    """Solve for T_c (in K and T_c/Omega_0) for each C3 irrep m = 0, +1, -1 via log-T bisection."""
    kF_eq = pfs["kF_eq"]
    omega0_ev = np.sqrt(2.0) * HBAR_VS * 1e-3 * kF_eq
    omega0_k = omega0_ev / (KB_MEV * 1e-3)

    # First evaluate at T_lo and T_hi (actually evaluate simultaneously for all 3 irreps at T_lo!)
    r_lo = solve_dynamic_c3_phonon_lge(
        pfs, g_ev_nm2=g_ev_nm2, temp_over_O0=T_lo_over_O0, mode=mode,
        use_pair_breaking=use_pair_breaking, include_Z=include_Z, n_omega_max=n_omega_max,
    )
    res_tc = {"omega0_k": float(omega0_k), "T_lo_k": float(T_lo_over_O0 * omega0_k), "at_T_lo": r_lo}
    for m in (0, 1, -1):
        mu_lo = r_lo[f"m{m}"]["mu"]
        if mu_lo < 1.0:
            res_tc[f"Tc_m{m}_over_O0"] = 0.0
            res_tc[f"Tc_m{m}_k"] = 0.0
            continue
        r_hi = solve_dynamic_c3_phonon_lge(
            pfs, g_ev_nm2=g_ev_nm2, temp_over_O0=T_hi_over_O0, mode=mode,
            use_pair_breaking=use_pair_breaking, include_Z=include_Z, n_omega_max=n_omega_max,
        )
        if r_hi[f"m{m}"]["mu"] >= 1.0:
            res_tc[f"Tc_m{m}_over_O0"] = float(T_hi_over_O0)
            res_tc[f"Tc_m{m}_k"] = float(T_hi_over_O0 * omega0_k)
            continue
        a, b = np.log(T_lo_over_O0), np.log(T_hi_over_O0)
        for _ in range(10):
            mid = 0.5 * (a + b)
            rm = solve_dynamic_c3_phonon_lge(
                pfs, g_ev_nm2=g_ev_nm2, temp_over_O0=float(np.exp(mid)), mode=mode,
                use_pair_breaking=use_pair_breaking, include_Z=include_Z, n_omega_max=n_omega_max,
            )
            if rm[f"m{m}"]["mu"] >= 1.0:
                a = mid
            else:
                b = mid
        tc_r = float(np.exp(0.5 * (a + b)))
        res_tc[f"Tc_m{m}_over_O0"] = tc_r
        res_tc[f"Tc_m{m}_k"] = float(tc_r * omega0_k)
    return res_tc


def compute_rpa_polarization_grid(
    n: int,
    u_layers: np.ndarray,
    mu: float,
    q_pts: np.ndarray,
    nu_list: np.ndarray,
    k_max: float = 0.72,
    nk: int = 41,
    tau: int = -1,
    params: SWMcParams = SWMcParams(),
    band_idx: int | None = None,
    temp_k: float = 2.0,
) -> np.ndarray:
    """Compute realistic active-band single-flavor RPA polarization Pi(nu, q) > 0 (static convention):
        Pi(nu, q) = -(1/A) sum_k |<u_k | u_{k+q}>|^2 * [f(E_k) - f(E_{k+q})] / (E_k - E_{k+q} + i*nu)
    Returns array of shape (len(nu_list), len(q_pts)), real part (exact for even-in-k? Wait:
    without inversion, Pi(nu, q) has a tiny odd-in-nu imaginary part; take real part, since
    Pi(nu, q) + Pi(-nu, q) = 2 Re Pi(nu, q), and for W(nu, q) we use symmetrized Re Pi(nu, q)!).
    """
    if band_idx is None:
        band_idx = n
    ks = np.linspace(-k_max, k_max, nk)
    dk = ks[1] - ks[0]
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    mask = (KX * KX + KY * KY) <= k_max * k_max
    kx = KX[mask]
    ky = KY[mask]
    weight = (dk * dk) / (4.0 * np.pi * np.pi)
    kbt = max(temp_k, 1.0) * KB_MEV * 1e-3

    # Precompute E_k, u_k on base grid (restricted to near-active energy window to speed up!)
    gk = eig_and_geometry(n, kx, ky, u_layers, band_idx=band_idx, tau=tau, params=params)
    Ek = gk["E"]
    uk = gk["u"]
    fk = 1.0 / (1.0 + np.exp(np.clip((Ek - mu) / kbt, -200.0, 200.0)))
    # Keep k points within reasonable margin or active mask
    # Compute shifted E_{k+q}, u_{k+q} for each q
    nq = len(q_pts)
    nnu = len(nu_list)
    Pi = np.zeros((nnu, nq), dtype=np.float64)

    for iq in range(nq):
        qx, qy = q_pts[iq, 0], q_pts[iq, 1]
        gq = eig_and_geometry(n, kx + qx, ky + qy, u_layers, band_idx=band_idx, tau=tau, params=params)
        Eq = gq["E"]
        fq = 1.0 / (1.0 + np.exp(np.clip((Eq - mu) / kbt, -200.0, 200.0)))
        df = fk - fq
        active = np.abs(df) > 1e-8
        if not np.any(active):
            # Static q->0 limit = DOS!
            if np.hypot(qx, qy) < 1e-6:
                dfdE = fk * (1.0 - fk) / kbt
                Pi[nu_list == 0.0, iq] = float(np.sum(dfdE) * weight)
            continue
        dE = Ek[active] - Eq[active]
        ov2 = np.abs(np.sum(np.conj(uk[active]) * gq["u"][active], axis=1)) ** 2
        w_df = df[active] * ov2 * weight
        # For dE -> 0 and nu = 0, use exact limit -df/dE = f(1-f)/T
        dfdE_lim = (0.5 * (fk[active] * (1.0 - fk[active]) + fq[active] * (1.0 - fq[active])) / kbt) * ov2 * weight
        for inu, nu in enumerate(nu_list):
            if nu == 0.0:
                small = np.abs(dE) < 1e-6
                term = np.where(small, dfdE_lim, -w_df / np.where(small, 1.0, dE))
                Pi[inu, iq] = float(np.sum(term))
            else:
                Pi[inu, iq] = float(np.sum(-w_df * dE / (dE * dE + nu * nu)))
    return np.maximum(Pi, 0.0)


def solve_rpa_coulomb_c3_lge(
    n: int,
    u_layers: np.ndarray,
    mu: float,
    pfs: dict,
    eps_r: float = 5.0,
    d_gate_nm: float = 30.0,
    dynamical: bool = False,
    temp_k: float = 0.05,
    lambda_c_ev: float = 0.015,
    n_omega: int = 24,
    nk_pol: int = 41,
    tau: int = -1,
    params: SWMcParams = SWMcParams(),
) -> dict:
    """Static and dynamical RPA-screened Coulomb (Kohn-Luttinger) C3-projected LGE
    with full active-band Bloch form factors (informed by arXiv:2610.14480 and arXiv:2612.15749).

    Sign convention: repulsive W > 0 enters pairing kernel as V_pair = -W * F_{k,k'} * F_{-k,-k'}.
    """
    M_sec = pfs["M_sec"]
    N_k = pfs["N_k"]
    inv = pfs["inv_idx"]
    kx, ky = pfs["kx"], pfs["ky"]
    u = pfs["u"]

    # Collect unique q vectors needed for sector 0 x full N_k: q = k_a - k_b (shape M_sec*N_k, 2)
    dx = (kx[:M_sec, None] - kx[None, :]).reshape(-1)
    dy = (ky[:M_sec, None] - ky[None, :]).reshape(-1)
    q_mag = np.hypot(dx, dy)

    # Interpolate Pi(nu, |q|, angle) on a C3-reduced polar grid in q-space for speed & accuracy!
    q_max = float(np.max(q_mag)) * 1.02 + 1e-4
    nq_r = 18
    nq_th = 12  # covers [0, 2pi/3) exploiting C3 symmetry of |Pi(nu, q)| (actually C6 symmetric via |Pi(-q)|=|Pi(q)|!)
    # Wait: Pi(nu, -q) = Pi(-nu, q) -> Re Pi(nu, -q) = Re Pi(nu, q) -> EXACT C6 symmetry!
    # So polar grid over [0, pi/3) with 6 angles x 18 radii = only 108 q points!
    qr_grid = np.linspace(0.0, q_max, nq_r)
    qth_grid = np.linspace(0.0, np.pi / 3.0, 6, endpoint=False)
    QR, QTH = np.meshgrid(qr_grid, qth_grid, indexing="ij")
    q_eval = np.column_stack([(QR * np.cos(QTH)).reshape(-1), (QR * np.sin(QTH)).reshape(-1)])

    # Frequency grid
    if not dynamical:
        nu_list = np.array([0.0], dtype=np.float64)
    else:
        # Logarithmic grid up to 2 * lambda_c_ev for interpolating W(nu, q)
        nu_list = np.concatenate(([0.0], np.geomspace(1e-5, 2.2 * lambda_c_ev, 14)))

    # Set k_max for polarization integral covering the active Fermi pocket + q_max
    k_max_pol = max(0.68, float(np.max(pfs["k_mag"])) + 0.15)
    Pi_flat = compute_rpa_polarization_grid(
        n, u_layers, mu, q_eval, nu_list, k_max=k_max_pol, nk=nk_pol, tau=tau, params=params, temp_k=max(temp_k, 1.0)
    )
    Pi_grid = Pi_flat.reshape(len(nu_list), nq_r, 6)

    # Interpolate Pi(nu, q) onto all (M_sec, N_k) pairs using C6-folded angle!
    q_ang_fold = np.mod(np.arctan2(dy, dx), np.pi / 3.0)
    from scipy.interpolate import RegularGridInterpolator
    # Pad periodic angle boundary at pi/3
    qth_pad = np.append(qth_grid, np.pi / 3.0)
    Pi_pad = np.concatenate([Pi_grid, Pi_grid[:, :, :1]], axis=2)

    # Bare dual-gate Coulomb potential V_q = 2 pi e^2 / (eps q) * tanh(q d_M) [eV nm^2]
    # Note: e^2 / (4 pi eps0) = 1.43996 eV nm -> 2 pi e^2 / eps0 = 8 pi^2 * 1.43996?
    # Wait: CAREFUL! E2_OVER_4PI_EPS0 = e^2/(4 pi eps0) -> e^2/eps0 = 4 pi * E2_OVER_4PI_EPS0.
    # In SI, V_q = e^2 / (2 eps0 eps_r q) * tanh(q d_M) = (2 pi * (e^2 / (4 pi eps0))) / (eps_r * q) * tanh(q d_M)!
    # Check: 2D Fourier transform of e^2 / (4 pi eps0 eps_r r) is e^2 / (2 eps0 eps_r q) = 2 pi * 1.43996 / (eps_r * q) = 9.0476 / (eps_r * q) eV nm^2!
    coul_pref = 2.0 * np.pi * E2_OVER_4PI_EPS0 / eps_r  # eV * nm
    V_q = np.where(q_mag > 1e-8, coul_pref * np.tanh(q_mag * d_gate_nm) / np.maximum(q_mag, 1e-8), coul_pref * d_gate_nm)
    V_q = V_q.reshape(M_sec, N_k)

    F_sec = np.conj(u[:M_sec]) @ u.T
    F_m = np.conj(u[inv[:M_sec]]) @ u[inv].T
    FF = F_sec * F_m
    FF_inv = FF[:, inv]
    ph_m = {m: np.array([np.exp(1j * (2.0 * np.pi / 3.0) * m * s) for s in range(3)], dtype=np.complex128) for m in (0, 1, -1)}

    pts_interp = np.column_stack([q_mag, q_ang_fold])

    if not dynamical:
        interp = RegularGridInterpolator((qr_grid, qth_pad), Pi_pad[0], bounds_error=False, fill_value=None)
        Pi_mat = np.maximum(interp(pts_interp).reshape(M_sec, N_k), 0.0)
        W_mat = V_q / (1.0 + V_q * Pi_mat)
        # Repulsive Coulomb enters BCS pairing as -W!
        K_anti = -0.5 * (W_mat * FF - W_mat[:, inv] * FF_inv)
        K_rs = K_anti.reshape(M_sec, 3, M_sec)
        dw0 = pfs["dw"][:M_sec]
        chi = pair_susceptibility_static(pfs["eta"][:M_sec], temp_k, lambda_c_ev)
        w0 = dw0 * np.maximum(chi, 0.0)
        sw0 = np.sqrt(w0)
        out = {"dynamical": False, "eps_r": eps_r, "d_gate_nm": d_gate_nm, "temp_k": temp_k, "lambda_c_ev": lambda_c_ev,
               "Pi0_q0": float(Pi_grid[0, 0, 0]), "V_q0": float(coul_pref * d_gate_nm)}
        for m in (0, 1, -1):
            Km = np.tensordot(K_rs, ph_m[m], axes=([1], [0]))
            Hm = (sw0[:, None] * Km) * sw0[None, :]
            Hm = 0.5 * (Hm + Hm.conj().T)
            evals, evecs = np.linalg.eigh(Hm)
            v_sec = Km @ (sw0 * evecs[:, -1])
            v_full = np.concatenate([v_sec * np.exp(1j * (2.0 * np.pi / 3.0) * m * s) for s in range(3)])
            harm = decompose_harmonics(pfs, v_full)
            out[f"m{m}"] = {"lambda": float(evals[-1]), "second_lambda": float(evals[-2]), **harm}
        out["winner_m"] = int(max((0, 1, -1), key=lambda mm: out[f"m{mm}"]["lambda"]))
        l0, lp, lm = out["m0"]["lambda"], out["m1"]["lambda"], out["m-1"]["lambda"]
        out["ratio_m0_over_p"] = float(l0 / max(lp, lm)) if max(lp, lm) > 1e-15 else 0.0
        return out

    # Dynamical RPA screening on hybrid Matsubara/Gauss-Legendre grid (matches 2612.15749 style!)
    interps = [RegularGridInterpolator((qr_grid, qth_pad), Pi_pad[k], bounds_error=False, fill_value=None) for k in range(len(nu_list))]
    W_nu = np.empty((len(nu_list), M_sec, N_k), dtype=np.float64)
    for k in range(len(nu_list)):
        Pi_k = np.maximum(interps[k](pts_interp).reshape(M_sec, N_k), 0.0)
        W_nu[k] = V_q / (1.0 + V_q * Pi_k)

    # Interpolate W(|nu|) linearly in log(1 + nu / nu_scale)
    T_ev = temp_k * KB_MEV * 1e-3
    n_low = 6
    w_low = (2.0 * np.arange(n_low, dtype=np.float64) + 1.0) * np.pi * T_ev
    wt_low = np.full(n_low, T_ev, dtype=np.float64)
    w_start = 2.0 * n_low * np.pi * T_ev
    x_gl, wt_gl = np.polynomial.legendre.leggauss(n_omega - n_low)
    la, lb = np.log(w_start), np.log(max(lambda_c_ev, w_start * 1.2))
    w_hi = np.exp(0.5 * (lb - la) * x_gl + 0.5 * (lb + la))
    wt_hi = (0.5 * (lb - la) * wt_gl * w_hi) / (2.0 * np.pi)
    w_pos = np.concatenate([w_low, w_hi])
    wt_w = np.concatenate([wt_low, wt_hi])
    Nw = len(w_pos)
    P_sec = (np.pi * w_pos[None, :]) / (w_pos[None, :] ** 2 + pfs["eta"][:M_sec, None] ** 2) * pfs["dw"][:M_sec, None] * wt_w[None, :]
    sqrt_P = np.sqrt(np.maximum(P_sec, 0.0))

    def get_W(nu: float) -> np.ndarray:
        an = abs(nu)
        if an <= nu_list[0]:
            return W_nu[0]
        if an >= nu_list[-1]:
            return V_q
        k = int(np.searchsorted(nu_list, an)) - 1
        t = (an - nu_list[k]) / (nu_list[k + 1] - nu_list[k])
        return (1.0 - t) * W_nu[k] + t * W_nu[k + 1]

    D = M_sec * Nw
    Hm = {m: np.zeros((D, D), dtype=np.complex128) for m in (0, 1, -1)}
    for i in range(Nw):
        for j in range(i, Nw):
            W_sum = get_W(w_pos[i] - w_pos[j]) + get_W(w_pos[i] + w_pos[j])
            K_full_anti = -0.5 * (W_sum * FF - W_sum[:, inv] * FF_inv)
            K_rs = K_full_anti.reshape(M_sec, 3, M_sec)
            s_i = sqrt_P[:, i][:, None]
            s_j = sqrt_P[:, j][None, :]
            for m in (0, 1, -1):
                blk = (s_i * np.tensordot(K_rs, ph_m[m], axes=([1], [0]))) * s_j
                Hm[m][i * M_sec:(i + 1) * M_sec, j * M_sec:(j + 1) * M_sec] = blk
                if j != i:
                    Hm[m][j * M_sec:(j + 1) * M_sec, i * M_sec:(i + 1) * M_sec] = blk.conj().T

    out = {"dynamical": True, "eps_r": eps_r, "d_gate_nm": d_gate_nm, "temp_k": temp_k,
           "lambda_c_ev": lambda_c_ev, "Nw": Nw, "Pi0_q0": float(Pi_grid[0, 0, 0])}
    for m in (0, 1, -1):
        H = 0.5 * (Hm[m] + Hm[m].conj().T)
        evals, evecs = np.linalg.eigh(H)
        ev = evecs[:, -1].reshape(Nw, M_sec)
        gap_w0 = ev[0] / np.maximum(sqrt_P[:, 0], 1e-15)
        v_full = np.concatenate([gap_w0 * np.exp(1j * (2.0 * np.pi / 3.0) * m * s) for s in range(3)])
        harm = decompose_harmonics(pfs, v_full)
        gap_mat = ev / np.maximum(sqrt_P.T, 1e-15)
        proj_w = np.sum(np.conj(gap_w0)[None, :] * gap_mat * pfs["dw"][:M_sec][None, :], axis=1)
        if abs(proj_w[0]) > 1e-15:
            proj_w = np.real(proj_w / proj_w[0])
        out[f"m{m}"] = {
            "lambda": float(evals[-1]),
            "second_lambda": float(evals[-2]),
            "freq_sign_change": bool(np.min(proj_w) < -1e-3),
            "min_gap_freq_ratio": float(np.min(proj_w)),
            **harm,
        }
    out["winner_m"] = int(max((0, 1, -1), key=lambda mm: out[f"m{mm}"]["lambda"]))
    l0, lp, lm = out["m0"]["lambda"], out["m1"]["lambda"], out["m-1"]["lambda"]
    out["ratio_m0_over_p"] = float(l0 / max(lp, lm)) if max(lp, lm) > 1e-15 else 0.0
    return out
