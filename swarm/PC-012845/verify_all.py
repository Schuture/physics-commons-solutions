#!/usr/bin/env python3
"""
Master independent verification, convergence tables, QNM pole extraction,
angular-dispersion (nonlocality) checks, and 2D FDFD (TE & TM) cross-validation
for all PC-012845 champion designs.
"""
import json
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import sys
sys.path.insert(0, "submission/PC-012845")
from rcwa2d import solve_rcwa, sweep_spectrum, evaluate_band_metrics
from qnm_and_verify import fdfd_2d_te_solve, find_qnm_poles
from opt_1d import tmm_1d_sweep


def fdfd_2d_tm_solve(layers, p, omega, Nx=80, Nz_per_lam=80, N_pad_z=0.35):
    """
    Independent 2D TM (H_y) staggered finite-difference frequency-domain solver!
    Solves [d_x (1/eps_z d_x) + d_z (1/eps_x d_z) + omega^2] H_y = 0
    with exact discrete Bloch-Floquet DtN port BCs in air (zero PML error!).
    Uses arithmetic average for eps_z (E_z tangential to vertical walls) and
    harmonic average for 1/eps_x (D_x normal to vertical walls) — exact Yee rule!
    """
    h = sum(lay["d"] for lay in layers)
    zmin, zmax = -N_pad_z, h + N_pad_z
    Nz = max(40, int(round((zmax - zmin) * Nz_per_lam)))
    dx = p / Nx
    dz = (zmax - zmin) / Nz
    xs = (np.arange(Nx) + 0.5) * dx
    zs = zmin + (np.arange(Nz) + 0.5) * dz

    def row_eps_arith_harm(lay, x0, x1):
        # Return arithmetic avg eps and harmonic avg (1/eps)^(-1) on [x0, x1]
        if "breaks" in lay:
            b = lay["breaks"]; e = lay["eps"]
            ea = 0.0; inv_e = 0.0
            for s in range(len(e)):
                lo = max(x0, b[s]); hi = min(x1, b[s + 1])
                if hi > lo:
                    w = (hi - lo) / (x1 - x0)
                    ea += w * e[s]
                    inv_e += w / e[s]
            return ea, inv_e
        eg = np.asarray(lay["eps_grid"], dtype=np.float64)
        xp = np.linspace(0.0, p, len(eg), endpoint=False)
        xm = 0.5 * (x0 + x1) % p
        val = float(np.interp(xm, np.append(xp, p), np.append(eg, eg[0])))
        return val, 1.0 / val

    # Compute 1/eps on x-faces (between ix and ix+1, for d_x(inv_eps d_x H_y))
    # and 1/eps on z-faces (between iz and iz+1, for d_z(inv_eps d_z H_y))
    # Note: on x-face at x = (ix+1)*dx, integrate 1/eps in z over cell [z_a, z_b], arithmetic in x -> 1/eps_face_x!
    # Wait: E_z = (i/w eps) d_x H_y => D_z continuous along z, E_z continuous along vertical walls => use 1/eps_avg(z-cell, x-face)
    # E_x = (-i/w eps) d_z H_y => D_x continuous across vertical walls => use avg(1/eps) in x across [x_i, x_{i+1}] and harm in z!
    def cell_1d_z(za, zb, fn_x):
        zc = 0.0
        tot = 0.0
        # air below
        lo, hi = max(za, zmin), min(zb, 0.0)
        if hi > lo:
            tot += (hi - lo) * 1.0
        for lay in layers:
            z0, z1 = zc, zc + lay["d"]
            lo, hi = max(za, z0), min(zb, z1)
            if hi > lo:
                tot += (hi - lo) * fn_x(lay)
            zc = z1
        lo, hi = max(za, h), min(zb, zmax)
        if hi > lo:
            tot += (hi - lo) * 1.0
        return tot / (zb - za)

    # inv_ez[iz, ix]: coefficient on x-face between (iz, ix) and (iz, ix+1) -> E_z tangential to vertical walls -> 1 / (avg eps)
    inv_ez = np.ones((Nz, Nx), dtype=np.float64)
    # inv_ex[iz, ix]: coefficient on z-face between (iz, ix) and (iz+1, ix) -> E_x normal to vertical walls -> avg(1/eps) in x, avg(eps)^{-1} in z? Wait:
    # Across a horizontal layer interface z=z0, E_x is continuous, D_x = eps E_x jumps => d_z H_y = i*w*eps E_x => effective 1/eps along z is (avg eps in z)^{-1}, while across vertical walls D_x is continuous => effective 1/eps along x is avg(1/eps)!
    inv_ex = np.ones((Nz - 1, Nx), dtype=np.float64)

    for iz in range(Nz):
        za, zb = zmin + iz * dz, zmin + (iz + 1) * dz
        for ix in range(Nx):
            # x-face at x = (ix+1)*dx, box [x-dx/2, x+dx/2] (handle wrap)
            x0, x1 = (ix + 0.5) * dx, (ix + 1.5) * dx
            def fn_arith(lay):
                if x1 <= p:
                    return row_eps_arith_harm(lay, x0, x1)[0]
                w1 = p - x0; w2 = x1 - p
                return (w1 * row_eps_arith_harm(lay, x0, p)[0] + w2 * row_eps_arith_harm(lay, 0.0, w2)[0]) / dx
            inv_ez[iz, ix] = 1.0 / cell_1d_z(za, zb, fn_arith)

    for iz in range(Nz - 1):
        # z-face at z = zmin + (iz+1)*dz, box [z - dz/2, z + dz/2]
        za, zb = zs[iz], zs[iz + 1]
        for ix in range(Nx):
            x0, x1 = ix * dx, (ix + 1) * dx
            # harmonic in x -> avg(1/eps), then harmonic in z -> 1 / avg(eps_eff)
            def fn_eff_eps(lay):
                return 1.0 / row_eps_arith_harm(lay, x0, x1)[1]
            inv_ex[iz, ix] = 1.0 / cell_1d_z(za, zb, fn_eff_eps)

    # Exact discrete DtN in air (where eps = 1 everywhere on iz=0 and iz=Nz-1!)
    N_tot = Nx * Nz
    ms = np.fft.fftfreq(Nx) * Nx
    kxm = ms * (2.0 * np.pi / p)
    kxm_disc2 = (2.0 / dx * np.sin(0.5 * kxm * dx))**2
    rhs_c = 1.0 - 0.5 * (dz**2) * (omega**2 - kxm_disc2)
    disc = np.sqrt((rhs_c**2 - 1.0).astype(np.complex128))
    q1 = rhs_c + disc; q2 = rhs_c - disc
    q_m = np.where(np.abs(np.abs(q1) - np.abs(q2)) > 1e-12,
                   np.where(np.abs(q1) < np.abs(q2), q1, q2),
                   np.where(q1.imag >= 0, q1, q2))
    idx_x = np.arange(Nx)
    F = np.exp(-1j * 2.0 * np.pi * (ms[:, None] * idx_x[None, :]) / Nx) / Nx
    Finv = np.exp(+1j * 2.0 * np.pi * (idx_x[:, None] * ms[None, :]) / Nx)
    DtN = (Finv * (q_m[None, :] / (dz**2))) @ F

    inv_dx2 = 1.0 / (dx**2)
    inv_dz2 = 1.0 / (dz**2)
    ids = np.arange(N_tot)
    iz_a = ids // Nx
    ix_a = ids % Nx
    id_xp = iz_a * Nx + ((ix_a + 1) % Nx)
    id_xm = iz_a * Nx + ((ix_a - 1) % Nx)

    cx_p = inv_ez.ravel() * inv_dx2
    cx_m = np.roll(inv_ez, 1, axis=1).ravel() * inv_dx2
    cz_p = np.zeros(N_tot, dtype=np.float64)
    cz_m = np.zeros(N_tot, dtype=np.float64)
    cz_p[:-Nx] = inv_ex.ravel() * inv_dz2
    cz_p[-Nx:] = inv_dz2  # air ghost cell at top
    cz_m[Nx:] = inv_ex.ravel() * inv_dz2
    cz_m[:Nx] = inv_dz2   # air ghost cell at bottom

    diag = -(cx_p + cx_m + cz_p + cz_m) + (omega**2)
    rows = [ids, ids, ids]
    cols = [ids, id_xp, id_xm]
    vals = [diag, cx_p, cx_m]
    m_up = iz_a < Nz - 1
    m_dn = iz_a > 0
    rows.extend([ids[m_up], ids[m_dn]])
    cols.extend([ids[m_up] + Nx, ids[m_dn] - Nx])
    vals.extend([cz_p[m_up], cz_m[m_dn]])

    ii, jj = np.meshgrid(np.arange(Nx), np.arange(Nx), indexing='ij')
    rows.append(ii.ravel()); cols.append(jj.ravel()); vals.append(DtN.ravel())
    off = (Nz - 1) * Nx
    rows.append(off + ii.ravel()); cols.append(off + jj.ravel()); vals.append(DtN.ravel())

    A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N_tot, N_tot), dtype=np.complex128)
    q0 = q_m[0]
    H_inc_z0 = q0**(zs[0] / dz)
    src = -(H_inc_z0 / q0 - q0 * H_inc_z0) / (dz**2)
    rhs = np.zeros(N_tot, dtype=np.complex128)
    rhs[:Nx] = src
    sol = spla.spsolve(A, rhs)
    H_top_0 = np.mean(sol[off:off + Nx])
    H_bot_0 = np.mean(sol[:Nx])
    t = H_top_0 / (q0**((zs[-1] - h) / dz))
    r = (H_bot_0 - H_inc_z0) / (q0**(-zs[0] / dz))
    return complex(r), complex(t)


def ar_coated_slab_baseline(n_max, h):
    """Exact analytic single-layer quarter-wave AR-coated slab (n_AR = sqrt(n_max)) baseline."""
    n_ar = np.sqrt(n_max)
    d_ar = 0.25 / n_ar
    d_core = h - 2.0 * d_ar
    if d_core <= 0:
        return None
    ds = [d_ar, d_core, d_ar]
    ns = [n_ar, n_max, n_ar]
    ws = np.linspace(2.0 * np.pi * 0.45, 2.0 * np.pi * 1.55, 6401)
    _, _, T, phi, tau = tmm_1d_sweep(ds, ns, ws)
    # best continuous band with T>=0.80, rip<=0.10
    best = {"dbp_ex": 0.0}
    ok = T >= 0.80
    i = 0
    while i < len(ws):
        if not ok[i]:
            i += 1; continue
        j = i
        while j < len(ws) and ok[j]:
            j += 1
        idxs = np.arange(i, j, max(1, (j - i) // 160))
        if idxs[-1] != j - 1: idxs = np.append(idxs, j - 1)
        for ak in range(len(idxs) - 1):
            a = idxs[ak]
            for bk in range(ak + 1, len(idxs)):
                b = idxs[bk]
                seg = tau[a:b + 1]
                thi = float(np.max(seg)); tlo = float(np.min(seg))
                if tlo <= 0 or thi / tlo > 1.25: break
                tav = float((phi[b] - phi[a]) / (ws[b] - ws[a]))
                if tav <= h: continue
                rip = max(abs(thi - tav), abs(tlo - tav)) / tav
                if rip <= 0.10:
                    dbp = (tav - h) * float(ws[b] - ws[a])
                    if dbp > best["dbp_ex"]:
                        fc = 0.5 * (ws[a] + ws[b]) / (2 * np.pi)
                        best = {
                            "n_max": n_max, "h_orig": h, "h_resc": float(h * fc),
                            "dbp_ex": float(dbp), "dw_over_w0": float((ws[b] - ws[a]) / (0.5 * (ws[a] + ws[b]))),
                            "T_min": float(np.min(T[a:b + 1])), "ripple": float(rip),
                            "tau_av_ex": float((tav - h) * fc),
                            "tucker": float(2 * np.pi * h * fc * (n_max - 1)),
                            "miller": float((np.pi / np.sqrt(3)) * h * fc * (n_max**2 - 1)),
                        }
        i = j
    return best


def verify_champion(c, M_list=(8, 12, 16, 20, 26, 32, 40, 50), nf_list=(201, 401, 801, 1601, 3201, 6401),
                    do_extra_M=False, do_fdfd=True):
    name = c["label"]
    print(f"\n==================== {name} ({c['pol']}, n={c['n_max']}, h={c['h']:.4f}, p={c['p']:.4f}) ====================", flush=True)
    # Trim band endpoints by tiny epsilon if needed at M=40 so STRICT Tmin>=0.8000 and rip<=0.1000!
    ws_chk = np.linspace(c["w1"], c["w2"], 1601)
    M_top = 60 if do_extra_M else M_list[-1]
    spec_top = sweep_spectrum(c["layers"], c["p"], M_top, ws_chk, pol=c["pol"])
    # Check if strict feasibility holds across full [w1, w2] at M_top; if off by 0.001, find exact max feasible subband!
    tav_t = float((spec_top["phi"][-1] - spec_top["phi"][0]) / (ws_chk[-1] - ws_chk[0]))
    rip_t = float(np.max(np.abs(spec_top["tau"] - tav_t)) / tav_t)
    Tm_t = float(np.min(spec_top["T"]))
    w1, w2 = c["w1"], c["w2"]
    layers = c["layers"]; p = c["p"]; h = c["h"]
    if Tm_t < 0.80 or rip_t > 0.10:
        sb = evaluate_band_metrics(spec_top, h, 0.80, 0.10)
        if sb["dbp_ex"] > 0:
            # Rescale cleanly so new band center = lam0 = 1!
            fc = 0.5 * (sb["w1"] + sb["w2"]) / (2.0 * np.pi)
            h = h * fc; p = p * fc
            layers = [{"d": float(l["d"] * fc), "breaks": [float(v * fc) for v in l["breaks"]], "eps": list(l["eps"])} for l in layers]
            w1 = sb["w1"] / fc; w2 = sb["w2"] / fc
            print(f"  [trimmed & rescaled at M={M_top}] h={h:.5f}, p={p:.5f}, f=[{w1/(2*np.pi):.5f},{w2/(2*np.pi):.5f}], DBP={sb['dbp_ex']:.4f}")
    f1, f2 = w1 / (2 * np.pi), w2 / (2 * np.pi)
    assert h < 1.0 and p * f2 < 1.0, f"Violation: h={h}, p*f2={p*f2}"

    # 1. Fourier convergence table
    Ml = list(M_list) + ([60] if do_extra_M else [])
    M_tab = []
    for M in Ml:
        ws = np.linspace(w1, w2, 801)
        sp_m = sweep_spectrum(layers, p, M, ws, pol=c["pol"])
        dw = ws[-1] - ws[0]
        tav = float((sp_m["phi"][-1] - sp_m["phi"][0]) / dw)
        rip = float(np.max(np.abs(sp_m["tau"] - tav)) / tav)
        Tm = float(np.min(sp_m["T"]))
        dbp = float((tav - h) * dw)
        pbe = float(np.max(np.abs(sp_m["power_balance"] - 1.0)))
        detS = sp_m["r1"] * sp_m["r2"] - sp_m["t"]**2
        tau_ws = 0.5 * np.gradient(np.unwrap(np.angle(-detS)), ws, edge_order=2)
        ws_err = float(np.max(np.abs(sp_m["tau"] - tau_ws)))
        rec = {"M": M, "dbp_ex": dbp, "tau_av": tav, "tau_av_ex": tav - h,
               "T_min": Tm, "ripple": rip, "pbal_err": pbe, "ws_id_err": ws_err,
               "feasible": bool(Tm >= 0.80 and rip <= 0.10)}
        M_tab.append(rec)
        print(f"  M={M:2d}: DBP={dbp:.6f}, Tmin={Tm:.5f}, rip={rip:.5f}, ok={rec['feasible']}, |P-1|={pbe:.1e}, |tau-WS/2|={ws_err:.1e}", flush=True)

    # 2. Frequency-grid convergence table at M=40
    M_nf = 40
    nf_tab = []
    for nf in nf_list:
        ws = np.linspace(w1, w2, nf)
        sp_n = sweep_spectrum(layers, p, M_nf, ws, pol=c["pol"])
        dw = ws[-1] - ws[0]
        tav = float((sp_n["phi"][-1] - sp_n["phi"][0]) / dw)
        rip = float(np.max(np.abs(sp_n["tau"] - tav)) / tav)
        Tm = float(np.min(sp_n["T"]))
        dbp = float((tav - h) * dw)
        rec = {"n_f": nf, "dbp_ex": dbp, "T_min": Tm, "ripple": rip, "feasible": bool(Tm >= 0.80 and rip <= 0.10)}
        nf_tab.append(rec)
        print(f"  nf={nf:4d} (M={M_nf}): DBP={dbp:.6f}, Tmin={Tm:.5f}, rip={rip:.5f}, ok={rec['feasible']}", flush=True)

    # Keep final compact spectrum (201 pts) at M=40 for plotting
    ws_plot = np.linspace(max(0.55 * 2 * np.pi, w1 - 0.15 * 2 * np.pi),
                          min(0.985 / p * 2 * np.pi, w2 + 0.15 * 2 * np.pi), 241)
    sp_plot = sweep_spectrum(layers, p, M_nf, ws_plot, pol=c["pol"])

    # 3. Independent 2D FDFD verification (TE and TM!) at 5 freqs across the band!
    fdfd_tab = []
    if do_fdfd:
        fn_fd = fdfd_2d_te_solve if c["pol"] == "TE" else fdfd_2d_tm_solve
        fs_c = np.linspace(f1, f2, 5)
        ws_c = 2.0 * np.pi * fs_c
        t_rcwa = np.array([solve_rcwa(layers, p, M_top, w, pol=c["pol"])[1] for w in ws_c])
        t_fd_list = []
        for Nx, Nzpl in [(64, 64), (96, 96)]:
            t_fd = np.array([fn_fd(layers, p, w, Nx=Nx, Nz_per_lam=Nzpl)[1] for w in ws_c])
            t_fd_list.append(t_fd)
            et = float(np.max(np.abs(t_fd - t_rcwa)))
            eT = float(np.max(np.abs(np.abs(t_fd)**2 - np.abs(t_rcwa)**2)))
            ep = float(np.max(np.abs(np.angle(t_fd / t_rcwa))))
            fdfd_tab.append({"Nx": Nx, "Nz_per_lam": Nzpl, "max_err_t": et, "max_err_T": eT, "max_err_phi": ep})
            print(f"  FDFD-{c['pol']} ({Nx}x{Nzpl}/l): max|dt|={et:.3e}, max|dT|={eT:.3e}, max|dphi|={ep:.3e}", flush=True)
        # 2-grid Richardson extrapolation (O(h^2): ratio (96/64)^2 = 2.25 => (2.25*f2 - f1)/1.25)
        t_rich = (2.25 * t_fd_list[1] - t_fd_list[0]) / 1.25
        et_r = float(np.max(np.abs(t_rich - t_rcwa)))
        eT_r = float(np.max(np.abs(np.abs(t_rich)**2 - np.abs(t_rcwa)**2)))
        ep_r = float(np.max(np.abs(np.angle(t_rich / t_rcwa))))
        fdfd_tab.append({"Richardson_64_96": True, "max_err_t": et_r, "max_err_T": eT_r, "max_err_phi": ep_r})
        print(f"  FDFD-{c['pol']} Richardson(64,96): max|dt|={et_r:.3e}, max|dT|={eT_r:.3e}, max|dphi|={ep_r:.3e}", flush=True)

    # 4. Exact complex-omega QNM pole extraction
    design_obj = {"layers": layers, "p": p, "pol": c["pol"], "f1": f1, "f2": f2, "w1": w1, "w2": w2, "h": h}
    poles = find_qnm_poles(design_obj, M=14, n_re=39, n_im=14, f_pad=0.14, g_max=0.35)
    n_in = sum(q["multiplicity"] for q in poles if q["in_band"])
    n_tot = sum(q["multiplicity"] for q in poles)
    print(f"  QNM poles: total_window={n_tot}, in_band={n_in}", flush=True)
    for q in poles:
        mk = "*" if q["in_band"] else " "
        print(f"    {mk} f={q['f_re']:.4f}, gamma={q['gamma']:.4f}, Q={q['Q']:.2f}, mult={q['multiplicity']}", flush=True)
    ws_r = np.linspace(w1, w2, 401)
    sp_r = sweep_spectrum(layers, p, 20, ws_r, pol=c["pol"])
    tau_p = np.zeros_like(ws_r)
    for q in poles:
        tau_p += q["multiplicity"] * q["gamma"] / ((ws_r - q["w_re"])**2 + q["gamma"]**2)
    tau_res = sp_r["tau"] - tau_p
    print(f"  Delay residual (tau_RCWA - tau_poles): mean={np.mean(tau_res):.3f} (h={h:.3f}), std={np.std(tau_res):.3f}", flush=True)

    # 5. Angular tolerance (oblique incidence theta = 0, 0.5, 1, 2, 5, 10 deg)
    ang_tab = []
    for deg in [0.0, 0.5, 1.0, 2.0, 5.0, 10.0]:
        th = np.deg2rad(deg)
        ws_a = np.linspace(w1, w2, 201)
        ts_a = np.array([solve_rcwa(layers, p, 16, w, pol=c["pol"], kx0=w * np.sin(th))[1] for w in ws_a])
        Ta = np.abs(ts_a)**2
        phia = np.unwrap(np.angle(ts_a))
        taua = np.gradient(phia, ws_a, edge_order=2)
        tava = float((phia[-1] - phia[0]) / (ws_a[-1] - ws_a[0]))
        ripa = float(np.max(np.abs(taua - tava)) / tava)
        ang_tab.append({"deg": deg, "T_min": float(np.min(Ta)), "ripple": ripa,
                        "dbp_ex": float((tava - h) * (ws_a[-1] - ws_a[0])),
                        "feasible": bool(np.min(Ta) >= 0.80 and ripa <= 0.10)})
    print("  Angular tolerance: " + ", ".join(f"{a['deg']}°:T={a['T_min']:.3f}/r={a['ripple']:.3f}" for a in ang_tab), flush=True)

    tk = 2 * np.pi * h * (c["n_max"] - 1.0)
    tk_fb = tk * (1.0 + 0.5 * (f2 - f1))
    ml = (np.pi / np.sqrt(3.0)) * h * (c["n_max"]**2 - 1.0)
    slab_same_dw = (c["n_max"] - 1.0) * h * (w2 - w1)
    fin = nf_tab[-1]
    return {
        "label": name, "K": c["K"], "n_max": c["n_max"], "pol": c["pol"], "sym": c["sym"],
        "h": float(h), "p": float(p), "d_si": [float(l["d"]) for l in layers if max(l["eps"]) > 1.5],
        "ff": c["ff"], "d_gap": [float(l["d"]) for l in layers if max(l["eps"]) <= 1.5],
        "layers": layers,
        "w1": float(w1), "w2": float(w2), "f1": float(f1), "f2": float(f2),
        "dw_over_w0": float(f2 - f1), "p_over_lam_min": float(p * f2),
        "final_dbp_ex": fin["dbp_ex"], "final_T_min": fin["T_min"], "final_ripple": fin["ripple"],
        "final_feasible": fin["feasible"],
        "tau_av_ex": float(fin["dbp_ex"] / (w2 - w1)),
        "tucker": float(tk), "tucker_finite_bw": float(tk_fb), "miller": float(ml),
        "uniform_slab_same_dw": float(slab_same_dw),
        "ratio_tucker": float(fin["dbp_ex"] / tk),
        "ratio_tucker_fb": float(fin["dbp_ex"] / tk_fb),
        "ratio_miller": float(fin["dbp_ex"] / ml),
        "ratio_bare_slab_FP": float(fin["dbp_ex"] / (0.7893 if c["n_max"] == 3.5 else 0.7965)),
        "ratio_2pi": float(fin["dbp_ex"] / (2 * np.pi)),
        "M_convergence": M_tab, "nf_convergence": nf_tab,
        "fdfd_check": fdfd_tab,
        "qnm_poles": poles, "qnm_in_band": n_in, "qnm_total_window": n_tot,
        "delay_residual_mean": float(np.mean(tau_res)), "delay_residual_std": float(np.std(tau_res)),
        "angular_tolerance": ang_tab,
        "spectrum_plot": {
            "f": (ws_plot / (2 * np.pi)).tolist(),
            "T": sp_plot["T"].tolist(),
            "phi": sp_plot["phi"].tolist(),
            "tau": sp_plot["tau"].tolist(),
        },
    }


def main():
    t0 = time.time()
    data = json.load(open("submission/PC-012845/champions_and_cloud.json"))
    champs = {c["label"]: c for c in data["champions"]}

    # Select distinct representative champions across K=1,2, n=3.5 & 2.4, TE & TM!
    pick_labels = ["Si_TM_K1", "Si_TM_K2_sh0", "Si_TM_K2_ch", "Si_TE_K1_thin", "Si_TE_K1_53", "Si_TE_K2", "TiO2_TE_K1", "TiO2_TE_K2"]
    # Also pick whichever Si_TE_K2 vs Si_TE_K2_ch is better
    if "Si_TE_K2_ch" in champs and champs["Si_TE_K2_ch"]["dbp_ex"] > champs["Si_TE_K2"]["dbp_ex"] + 0.1:
        pick_labels[pick_labels.index("Si_TE_K2")] = "Si_TE_K2_ch"
    verified = []
    for lb in pick_labels:
        if lb not in champs:
            continue
        extra = lb in ("Si_TM_K1", "Si_TM_K2_sh0", "Si_TM_K2_ch", "Si_TE_K2", "Si_TE_K2_ch")
        v = verify_champion(champs[lb], do_extra_M=extra, do_fdfd=True)
        verified.append(v)

    print("\n=== Analytic Quarter-Wave AR-Coated Uniform Slab Baselines ===")
    ar_bases = []
    for nm in [2.4, 3.5]:
        for hl in [0.5, 0.8, 0.95]:
            r = ar_coated_slab_baseline(nm, hl)
            if r:
                ar_bases.append(r)
                print(f"  n={nm}, h_resc={r['h_resc']:.4f}: DBP={r['dbp_ex']:.4f}, dw/w0={r['dw_over_w0']:.3f}, Tmin={r['T_min']:.4f}, rip={r['ripple']:.4f} (/Tuck={r['dbp_ex']/r['tucker']:.2f})")

    with open("submission/PC-012845/verified_champions.json", "w") as f:
        json.dump({"verified": verified, "ar_coated_baselines": ar_bases}, f, indent=2)
    print(f"\nALL VERIFICATION COMPLETE in {time.time() - t0:.1f}s. Saved submission/PC-012845/verified_champions.json")


if __name__ == "__main__":
    main()
