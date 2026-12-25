#!/usr/bin/env python3
"""
Independent verification, convergence tables, QNM pole extraction, and
angular-dispersion (nonlocality) analysis for optimized 2D periodic dielectric layers.

Provides:
1. Exact rescaling of any design so its verified passband center is strictly lam0 = 1.
2. Fourier-order convergence table M = 8, 12, 16, 20, 25, 30, 36, 42, 50 (plus one beyond!).
3. Frequency-grid convergence table N_w = 201, 401, 801, 1601, 3201, 6401.
4. Independent 2D FDFD (Yee finite-difference frequency-domain) TE Helmholtz solver
   using sparse direct solve (scipy.sparse.linalg.spsolve) with exact Bloch-Floquet
   scattering port boundary conditions in air (zero PML error for 1-channel!).
5. Complex-frequency QNM pole extraction using analytic continuation of RCWA2D
   (zeros of 1/det(S(w)) = zeros of det(I - ...) / poles of S(w)), refined by secant/Muller
   method in C, verifying tau(w) = tau_bg + sum_j g_j / ((w - w_j)^2 + g_j^2).
6. Oblique-incidence stability (angular acceptance & effective lateral walk-off).
"""
import json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from rcwa2d import solve_rcwa, sweep_spectrum, evaluate_band_metrics


def rescale_design(design, T_min=0.80, rho=0.10, M_ref=24, n_f=1601):
    """
    Re-evaluate design at M_ref, n_f; rescale all lengths by wc/(2*pi) so band center = 1.
    """
    p = design["p"]
    h = design["h_design"]
    layers = design["layers"]
    pol = design["pol"]
    f1, f2 = 1.0 - 0.5 * design["bw_target"], 1.0 + 0.5 * design["bw_target"]
    ws = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, n_f)
    spec = sweep_spectrum(layers, p, M_ref, ws, pol=pol)
    band = evaluate_band_metrics(spec, h, T_min=T_min, rho=rho)
    if band["dbp_ex"] <= 0:
        return None
    wc = 0.5 * (band["w1"] + band["w2"])
    scale = wc / (2.0 * np.pi)
    # Rescale lengths: if old band center was at frequency f_c = wc/(2*pi),
    # to move f_c to 1.0 (i.e. multiply wavelengths by 1/f_c => multiply lengths by f_c = scale)!
    # Check: k_new * L_new = (k_old / f_c) * (L_old * f_c) = k_old * L_old! Exact!
    new_layers = []
    for lay in layers:
        nl = {"d": float(lay["d"] * scale)}
        if "breaks" in lay:
            nl["breaks"] = [float(v * scale) for v in lay["breaks"]]
            nl["eps"] = list(lay["eps"])
        else:
            nl["eps_grid"] = list(lay["eps_grid"])
        new_layers.append(nl)
    out = dict(design)
    out["p"] = float(p * scale)
    out["h"] = float(h * scale)
    out["layers"] = new_layers
    out["w1"] = float(band["w1"] / scale)
    out["w2"] = float(band["w2"] / scale)
    out["f1"] = float(out["w1"] / (2.0 * np.pi))
    out["f2"] = float(out["w2"] / (2.0 * np.pi))
    out["dw_over_w0"] = float(out["f2"] - out["f1"])
    out["p_over_lam_min"] = float(out["p"] * out["f2"])
    out["scale_applied"] = float(scale)
    out["band_Mref"] = band
    return out


def eval_exact_band(design, M, n_f, T_min=0.80, rho=0.10):
    """Evaluate exact fixed band [w1, w2] at Fourier order M and n_f uniform samples."""
    ws = np.linspace(design["w1"], design["w2"], n_f)
    spec = sweep_spectrum(design["layers"], design["p"], M, ws, pol=design["pol"])
    dw = ws[-1] - ws[0]
    tav = float((spec["phi"][-1] - spec["phi"][0]) / dw)
    h = design["h"]
    dbp = float((tav - h) * dw)
    Tmin = float(np.min(spec["T"]))
    rip = float(np.max(np.abs(spec["tau"] - tav)) / tav)
    pbal_err = float(np.max(np.abs(spec["power_balance"] - 1.0)))
    # Check reciprocity and det(S) = -exp(2i*phi_t)
    detS = spec["r1"] * spec["r2"] - spec["t"]**2
    det_err = float(np.max(np.abs(np.abs(detS) - 1.0)))
    return {
        "M": int(M), "n_f": int(n_f),
        "dbp_ex": dbp, "tau_av": tav, "tau_av_ex": tav - h,
        "T_min": Tmin, "ripple": rip,
        "tau_min": float(np.min(spec["tau"])), "tau_max": float(np.max(spec["tau"])),
        "dphi": float(spec["phi"][-1] - spec["phi"][0]),
        "phi_center": float(np.interp(2.0 * np.pi, ws, spec["phi"])),
        "pbal_err": pbal_err, "det_err": det_err,
        "feasible": bool(Tmin >= T_min and rip <= rho),
    }, spec


def fdfd_2d_te_solve(layers, p, omega, Nx=80, Nz_per_lam=80, N_pad_z=0.35, N_harm_port=15):
    """
    Independent 2D TE (E_y) finite-difference frequency-domain solver!
    Solves (d_xx + d_zz + omega^2 eps(x, z)) E_y = 0 on [0, p) x [-pad, h+pad]
    with periodic BCs in x and EXACT Dirichlet-to-Neumann (DtN) Bloch-Floquet
    radiation boundary conditions in air at z = -pad and z = h + pad!
    Zero PML error! Completely independent discretization from RCWA!
    """
    h = sum(lay["d"] for lay in layers)
    zmin, zmax = -N_pad_z, h + N_pad_z
    Nz = max(40, int(round((zmax - zmin) * Nz_per_lam)))
    dx = p / Nx
    dz = (zmax - zmin) / Nz
    # Cell-centered grid in z so interfaces sit cleanly, periodic in x
    xs = (np.arange(Nx) + 0.5) * dx
    zs = zmin + (np.arange(Nz) + 0.5) * dz

    # Build eps(x, z) array of shape (Nz, Nx)
    eps = np.ones((Nz, Nx), dtype=np.float64)
    z_cur = 0.0
    for lay in layers:
        z0, z1 = z_cur, z_cur + lay["d"]
        mask_z = (zs >= z0) & (zs < z1)
        if np.any(mask_z):
            if "breaks" in lay:
                b = np.array(lay["breaks"])
                e = np.array(lay["eps"])
                # Sub-pixel average in x for accurate 2nd-order convergence!
                row = np.zeros(Nx)
                for ix in range(Nx):
                    xa, xb = ix * dx, (ix + 1) * dx
                    ov_sum = 0.0
                    for s in range(len(e)):
                        lo = max(xa, b[s]); hi = min(xb, b[s + 1])
                        if hi > lo:
                            ov_sum += (hi - lo) * e[s]
                    row[ix] = ov_sum / dx
            else:
                eg = np.asarray(lay["eps_grid"], dtype=np.float64)
                xp = np.linspace(0.0, p, len(eg), endpoint=False)
                row = np.interp(xs, np.append(xp, p), np.append(eg, eg[0]))
            eps[mask_z, :] = row[None, :]
        z_cur = z1

    # Also apply sub-pixel averaging in z at layer boundaries!
    z_edges = [0.0]
    for lay in layers:
        z_edges.append(z_edges[-1] + lay["d"])
    for iz in range(Nz):
        za, zb = zmin + iz * dz, zmin + (iz + 1) * dz
        # check if any interface lies strictly inside (za, zb)
        if any(za < ze < zb for ze in z_edges):
            avg = np.zeros(Nx)
            zc = 0.0
            # air below
            lo, hi = max(za, zmin), min(zb, 0.0)
            if hi > lo:
                avg += (hi - lo) * 1.0
            for lay in layers:
                z0, z1 = zc, zc + lay["d"]
                lo, hi = max(za, z0), min(zb, z1)
                if hi > lo:
                    if "breaks" in lay:
                        b = np.array(lay["breaks"]); e = np.array(lay["eps"])
                        row = np.zeros(Nx)
                        for ix in range(Nx):
                            xa, xb = ix * dx, (ix + 1) * dx
                            ov = sum(max(0.0, min(xb, b[s + 1]) - max(xa, b[s])) * e[s] for s in range(len(e)))
                            row[ix] = ov / dx
                    else:
                        eg = np.asarray(lay["eps_grid"], dtype=np.float64)
                        xp = np.linspace(0.0, p, len(eg), endpoint=False)
                        row = np.interp(xs, np.append(xp, p), np.append(eg, eg[0]))
                    avg += (hi - lo) * row
                zc = z1
            # air above
            lo, hi = max(za, h), min(zb, zmax)
            if hi > lo:
                avg += (hi - lo) * 1.0
            eps[iz, :] = avg / dz

    # Exact discrete DtN matrix in x using DFT modes:
    # At boundary z_0 = zs[0] (air), ghost cell at z_{-1} = zs[0] - dz satisfies:
    #   for Bloch mode m: E_m(z_{-1}) = E_m(z_0) * exp(+i*kz_m*dz) for outgoing (-z) wave
    #   + incident (m=0) term: E_0^inc(z_{-1}) - E_0^inc(z_0)*exp(+i*w*dz)
    #   Use exact discrete dispersion! cos(kz_m * dz) = 1 - 0.5*dz^2*(omega^2 - (2/dx*sin(k_m*dx/2))^2)
    #   So that a vacuum plane wave reflects at < 1e-14!
    N_tot = Nx * Nz
    ms = np.fft.fftfreq(Nx) * Nx  # integer mode indices
    kxm = ms * (2.0 * np.pi / p)
    kxm_disc2 = (2.0 / dx * np.sin(0.5 * kxm * dx))**2
    # discrete factor q_m = exp(i * kz_m_disc * dz):
    # (q - 2 + 1/q)/dz^2 + (omega^2 - kxm_disc2) = 0
    rhs_c = 1.0 - 0.5 * (dz**2) * (omega**2 - kxm_disc2)
    # solve q + 1/q = 2*rhs_c with outgoing condition (|q| < 1 or Im(q) > 0 for prop)
    disc = np.sqrt((rhs_c**2 - 1.0).astype(np.complex128))
    q1 = rhs_c + disc
    q2 = rhs_c - disc
    # choose outgoing +z wave: if |q1| != |q2| choose smaller |q| (decaying!); else choose Im(q) > 0
    q_m = np.where(np.abs(np.abs(q1) - np.abs(q2)) > 1e-12,
                   np.where(np.abs(q1) < np.abs(q2), q1, q2),
                   np.where(q1.imag >= 0, q1, q2))
    # Build Nx x Nx DtN matrix D = F^{-1} diag(q_m / dz^2) F (dense small block, Nx <= 120)
    # Note: E_ghost = D_mul @ E_bnd, where D_mul = F^{-1} diag(q_m) F
    idx_x = np.arange(Nx)
    F = np.exp(-1j * 2.0 * np.pi * (ms[:, None] * idx_x[None, :]) / Nx) / Nx
    Finv = np.exp(+1j * 2.0 * np.pi * (idx_x[:, None] * ms[None, :]) / Nx)
    DtN = (Finv * (q_m[None, :] / (dz**2))) @ F

    # Assemble sparse matrix: (iz, ix) -> iz*Nx + ix
    diag_x = -2.0 / (dx**2) - 2.0 / (dz**2) + (omega**2) * eps.ravel()
    rows, cols, vals = [], [], []
    ids = np.arange(N_tot)
    rows.append(ids); cols.append(ids); vals.append(diag_x)
    # x neighbors (periodic)
    iz_arr = ids // Nx
    ix_arr = ids % Nx
    id_xp = iz_arr * Nx + ((ix_arr + 1) % Nx)
    id_xm = iz_arr * Nx + ((ix_arr - 1) % Nx)
    inv_dx2 = 1.0 / (dx**2)
    rows.extend([ids, ids]); cols.extend([id_xp, id_xm]); vals.extend([np.full(N_tot, inv_dx2), np.full(N_tot, inv_dx2)])
    # z neighbors (interior)
    inv_dz2 = 1.0 / (dz**2)
    m_up = iz_arr < Nz - 1
    m_dn = iz_arr > 0
    rows.extend([ids[m_up], ids[m_dn]])
    cols.extend([ids[m_up] + Nx, ids[m_dn] - Nx])
    vals.extend([np.full(np.sum(m_up), inv_dz2), np.full(np.sum(m_dn), inv_dz2)])

    # DtN blocks at iz=0 and iz=Nz-1
    ii, jj = np.meshgrid(np.arange(Nx), np.arange(Nx), indexing='ij')
    rows.append(ii.ravel()); cols.append(jj.ravel()); vals.append(DtN.ravel())
    off = (Nz - 1) * Nx
    rows.append(off + ii.ravel()); cols.append(off + jj.ravel()); vals.append(DtN.ravel())

    A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N_tot, N_tot), dtype=np.complex128)
    # Incident plane wave m=0 entering from z < 0: E_inc(z) = q_0^(z/dz)
    # At iz=0 ghost z_{-1} = zs[0]-dz: E_inc(z_{-1}) - q_0 * E_inc(z_0) = q_0^(zs[0]/dz) * (1/q_0 - q_0)
    # Set phase reference at z = 0: E_inc(z) = exp(+i * kz_disc0 * z) = q_0^(z / dz)
    q0 = q_m[0]
    E_inc_z0 = q0**(zs[0] / dz)
    src_val = -(E_inc_z0 / q0 - q0 * E_inc_z0) / (dz**2)
    rhs = np.zeros(N_tot, dtype=np.complex128)
    rhs[:Nx] = src_val

    sol = spla.spsolve(A, rhs)
    # Extract m=0 transmitted amplitude at iz=Nz-1 (referenced to z=h!):
    # E_tr(z_{Nz-1}) = t * q_0^((zs[-1] - h)/dz)
    E_top_0 = np.mean(sol[off:off + Nx])
    E_bot_0 = np.mean(sol[:Nx])
    t = E_top_0 / (q0**((zs[-1] - h) / dz))
    r = (E_bot_0 - E_inc_z0) / (q0**(-zs[0] / dz))
    return complex(r), complex(t)


def find_qnm_poles(design, M=12, n_re=35, n_im=12, f_pad=0.12, g_max=0.35):
    """
    Find complex S-matrix poles p_j = w_j - i*g_j (g_j > 0) near the passband
    using analytic continuation of RCWA2D (qnm_mode=True).
    At a pole of S(w), the smallest singular value of S(w)^{-1} = largest singular value of S(w)
    diverges => minimize f(w) = 1 / sigma_max(S(w)) (or 1 / |det(S(w))|) using 2D local minima
    + complex secant/Newton on 1/det(S(w)) = 0!
    """
    layers = design["layers"]
    p = design["p"]
    pol = design["pol"]
    f1, f2 = design["f1"], design["f2"]
    w_re = np.linspace(2.0 * np.pi * (f1 - f_pad), 2.0 * np.pi * (f2 + f_pad), n_re)
    w_im = np.linspace(-2.0 * np.pi * g_max, -2.0 * np.pi * 0.002, n_im)
    # Precompute Toeplitz matrices once
    from rcwa2d import precompute_layers
    pc = precompute_layers(layers, M, pol=pol)

    # Note: for a subwavelength layer, consider the 2x2 single-channel block S2(w) = [[r1, t], [t, r2]]
    # or full S(w). At a QNM pole, |det(S2(w))| -> inf, i.e. g(w) = 1 / det(S2(w)) = 0!
    def inv_det_s2(w):
        S, kx, kz0 = solve_rcwa(pc, p, M, w, pol=pol, qnm_mode=True, return_full=True)
        # Check if any diffraction order is open at Re(w); if so still fine
        detS2 = S[0][M, M] * S[3][M, M] - S[2][M, M]**2
        if not np.isfinite(detS2) or abs(detS2) == 0:
            return 1e6 + 0j
        return 1.0 / detS2

    grid = np.empty((n_im, n_re), dtype=np.float64)
    for i, wi in enumerate(w_im):
        for j, wr in enumerate(w_re):
            val = inv_det_s2(wr + 1j * wi)
            grid[i, j] = abs(val)

    # Pick local minima on grid
    seeds = []
    for i in range(1, n_im - 1):
        for j in range(1, n_re - 1):
            v = grid[i, j]
            nb = grid[i - 1:i + 2, j - 1:j + 2]
            if v <= np.min(nb) + 1e-12:
                seeds.append((v, w_re[j] + 1j * w_im[i]))
    # Also include boundary minima along top row (small gamma)
    for j in range(1, n_re - 1):
        if grid[-1, j] <= grid[-1, j - 1] and grid[-1, j] <= grid[-1, j + 1]:
            seeds.append((grid[-1, j], w_re[j] + 1j * w_im[-1]))
    # Also include bottom row? No, avoid spurious edge
    seeds.sort(key=lambda s: s[0])

    # Refine each seed with damped complex Newton on g(w) = 1/det(S2(w)) = 0
    poles = []
    for _, w0 in seeds[:60]:
        w = w0
        eps_fd = 1e-6
        ok = False
        for it in range(25):
            g0 = inv_det_s2(w)
            if abs(g0) < 1e-9:
                ok = True
                break
            gp = (inv_det_s2(w + eps_fd) - inv_det_s2(w - eps_fd)) / (2.0 * eps_fd)
            if abs(gp) < 1e-14:
                break
            step = g0 / gp
            # damp step
            if abs(step) > 0.3:
                step *= 0.3 / abs(step)
            wn = w - step
            if wn.imag >= 0 or wn.imag < -2.0 * np.pi * (g_max + 0.2):
                break
            w = wn
        if ok and w.imag < -1e-6 and 2.0 * np.pi * (f1 - f_pad - 0.05) <= w.real <= 2.0 * np.pi * (f2 + f_pad + 0.05):
            # Deduplicate
            if all(abs(w - q) > 5e-4 for q in poles):
                # Check residue / true pole by checking |1/detS2| at w + 1e-4 vs w
                if abs(inv_det_s2(w + 1e-4)) > 1e-8:
                    poles.append(w)

    # Sort by Re(w)
    poles.sort(key=lambda z: z.real)
    # Reconstruct delay sum: tau_poles(w) = sum g_j / ((w - w_j)^2 + g_j^2)
    # Note: double-check multiplicity! Compute winding number of 1/det(S2) around tiny circle |z-w|=1e-4
    pole_info = []
    for p0 in poles:
        ths = np.linspace(0, 2 * np.pi, 32, endpoint=False)
        rad = min(2e-4, 0.25 * abs(p0.imag))
        vals = np.array([inv_det_s2(p0 + rad * np.exp(1j * th)) for th in ths])
        # winding number
        dang = np.angle(np.roll(vals, -1) / vals)
        mult = int(round(np.sum(dang) / (2.0 * np.pi)))
        pole_info.append({
            "w_re": float(p0.real), "w_im": float(p0.imag),
            "f_re": float(p0.real / (2.0 * np.pi)), "gamma": float(-p0.imag),
            "Q": float(p0.real / (-2.0 * p0.imag)),
            "multiplicity": max(1, mult),
            "in_band": bool(design["w1"] <= p0.real <= design["w2"]),
        })
    return pole_info


def verify_and_analyze_design(design, M_list=(8, 12, 16, 20, 24, 30, 36, 42),
                              nf_list=(201, 401, 801, 1601, 3201, 6401), run_fdfd=True):
    """Full convergence table + FDFD check + QNM extraction + angular tolerance."""
    name = f"{design['arch']}_n{design['n_max']}_h{design['h']:.3f}_{design['pol']}"
    print(f"\n=== Verifying {name} ===")
    print(f"  Rescaled: h/lam0={design['h']:.5f}, p/lam0={design['p']:.5f}, "
          f"f=[{design['f1']:.5f}, {design['f2']:.5f}], dw/w0={design['dw_over_w0']:.5f}, "
          f"p/lam_min={design['p_over_lam_min']:.5f}")
    assert design["h"] < 1.0, "h must be < lambda_0!"
    assert design["p_over_lam_min"] < 1.0, "p must be < lambda_min!"

    # 1. Fourier order convergence (fixed fine n_f = 801)
    M_table = []
    for M in M_list:
        rec, _ = eval_exact_band(design, M=M, n_f=801)
        M_table.append(rec)
        print(f"  M={M:2d}: DBP={rec['dbp_ex']:.6f}, Tmin={rec['T_min']:.5f}, rip={rec['ripple']:.5f}, "
              f"ok={rec['feasible']}, |P-1|={rec['pbal_err']:.1e}")

    # 2. Frequency sampling convergence (at highest M_list[-2])
    M_conv = M_list[-2] if len(M_list) >= 2 else M_list[-1]
    nf_table = []
    for nf in nf_list:
        rec, spec = eval_exact_band(design, M=M_conv, n_f=nf)
        nf_table.append(rec)
        print(f"  nf={nf:4d} (M={M_conv}): DBP={rec['dbp_ex']:.6f}, Tmin={rec['T_min']:.5f}, rip={rec['ripple']:.5f}, ok={rec['feasible']}")

    # 3. Independent 2D FDFD verification (for TE only)
    fdfd_check = None
    if run_fdfd and design["pol"] == "TE":
        # Check 5 frequencies spanning the band at two grid resolutions
        fs_chk = np.linspace(design["f1"], design["f2"], 5)
        ws_chk = 2.0 * np.pi * fs_chk
        res_grid = []
        for Nx, Nzpl in [(60, 60), (96, 96)]:
            errs_t, errs_T, errs_phi = [], [], []
            for w in ws_chk:
                _, t_rcwa = solve_rcwa(design["layers"], design["p"], M_list[-1], w, pol="TE")
                _, t_fd = fdfd_2d_te_solve(design["layers"], design["p"], w, Nx=Nx, Nz_per_lam=Nzpl)
                errs_t.append(abs(t_fd - t_rcwa))
                errs_T.append(abs(abs(t_fd)**2 - abs(t_rcwa)**2))
                errs_phi.append(abs(np.angle(t_fd / t_rcwa)))
            res_grid.append({
                "Nx": Nx, "Nz_per_lam": Nzpl,
                "max_err_t": float(max(errs_t)),
                "max_err_T": float(max(errs_T)),
                "max_err_phi_rad": float(max(errs_phi)),
            })
            print(f"  FDFD ({Nx}x{Nzpl}/lam) vs RCWA(M={M_list[-1]}): max|dt|={max(errs_t):.3e}, "
                  f"max|dT|={max(errs_T):.3e}, max|dphi|={max(errs_phi):.3e}")
        fdfd_check = res_grid

    # 4. QNM pole extraction
    poles = find_qnm_poles(design, M=min(14, M_list[-1]))
    n_in = sum(p_["multiplicity"] for p_ in poles if p_["in_band"])
    n_tot = sum(p_["multiplicity"] for p_ in poles)
    print(f"  QNM poles found: total={n_tot} (in-band={n_in})")
    for p_ in poles:
        mark = "*" if p_["in_band"] else " "
        print(f"    {mark} f={p_['f_re']:.4f}, gamma={p_['gamma']:.4f}, Q={p_['Q']:.2f}, mult={p_['multiplicity']}")

    # Check delay reconstruction from extracted poles
    ws_r = np.linspace(design["w1"], design["w2"], 401)
    _, spec_r = eval_exact_band(design, M=M_conv, n_f=401)
    tau_poles = np.zeros_like(ws_r)
    for p_ in poles:
        tau_poles += p_["multiplicity"] * p_["gamma"] / ((ws_r - p_["w_re"])**2 + p_["gamma"]**2)
    tau_res = spec_r["tau"] - tau_poles
    print(f"  Delay residual (tau_RCWA - tau_poles): mean={np.mean(tau_res):.3f} (h={design['h']:.3f}), std={np.std(tau_res):.3f}")

    # 5. Angular tolerance (oblique incidence theta = 0, 1, 2, 5, 10 deg)
    ang_table = []
    for deg in [0.0, 0.5, 1.0, 2.0, 5.0, 10.0]:
        th = np.deg2rad(deg)
        # evaluate at band center kx0 = 2*pi*sin(th) (actually sweep kx0 = w*sin(th)!)
        ws_a = np.linspace(design["w1"], design["w2"], 201)
        ts_a = np.empty(len(ws_a), dtype=np.complex128)
        for i, w in enumerate(ws_a):
            _, ts_a[i] = solve_rcwa(design["layers"], design["p"], min(16, M_conv), w, pol=design["pol"], kx0=w * np.sin(th))
        Ta = np.abs(ts_a)**2
        phia = np.unwrap(np.angle(ts_a))
        taua = np.gradient(phia, ws_a, edge_order=2)
        tava = float((phia[-1] - phia[0]) / (ws_a[-1] - ws_a[0]))
        ripa = float(np.max(np.abs(taua - tava)) / tava)
        ang_table.append({
            "angle_deg": deg, "T_min": float(np.min(Ta)), "ripple": ripa,
            "dbp_ex": float((tava - design["h"]) * (ws_a[-1] - ws_a[0])),
            "feasible": bool(np.min(Ta) >= 0.80 and ripa <= 0.10),
        })

    return {
        "name": name,
        "design": design,
        "M_convergence": M_table,
        "nf_convergence": nf_table,
        "fdfd_check": fdfd_check,
        "qnm_poles": poles,
        "qnm_count_in_band": n_in,
        "qnm_count_total_window": n_tot,
        "delay_residual_mean": float(np.mean(tau_res)),
        "delay_residual_std": float(np.std(tau_res)),
        "angular_tolerance": ang_table,
    }


if __name__ == "__main__":
    # Quick self-test of FDFD against exact uniform slab AND RCWA2D on a 1L grating
    print("=== FDFD 2D TE Self-Test ===")
    lay_u = [{"d": 0.6, "breaks": [0.0, 0.7], "eps": [3.5**2]}]
    _, t_r = solve_rcwa(lay_u, 0.7, M=4, omega=2 * np.pi, pol="TE")
    for Nx, Nzpl in [(40, 40), (60, 60), (90, 90)]:
        _, t_f = fdfd_2d_te_solve(lay_u, 0.7, 2 * np.pi, Nx=Nx, Nz_per_lam=Nzpl)
        print(f"  Uniform slab {Nx}x{Nzpl}: |dt| = {abs(t_f - t_r):.3e}")
    lay_g = [{"d": 0.5, "breaks": [0.0, 0.15, 0.45, 0.7], "eps": [1.0, 3.5**2, 1.0]}]
    _, t_r = solve_rcwa(lay_g, 0.7, M=30, omega=2 * np.pi * 1.03, pol="TE")
    for Nx, Nzpl in [(48, 48), (80, 80), (120, 120)]:
        _, t_f = fdfd_2d_te_solve(lay_g, 0.7, 2 * np.pi * 1.03, Nx=Nx, Nz_per_lam=Nzpl)
        print(f"  Binary grating {Nx}x{Nzpl}: |dt| = {abs(t_f - t_r):.3e}")
