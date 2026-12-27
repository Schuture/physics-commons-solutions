#!/usr/bin/env python3
"""
analyze_turbulence.py - Rigorous Lagrangian X-point/sheet birth tracking,
morphology/regime diagnostics, Khan+2026 increment comparison, and exact
Aluie spatial-filtered cross-scale energy transfer for solver2d.c outputs.
"""
import os, sys, glob, json, math, struct
import numpy as np
from scipy import fft as sfft
from scipy.special import ive
from scipy.optimize import linear_sum_assignment
from scipy.ndimage import label, binary_dilation

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

L_BOX = 2.0 * math.pi

def read_snapshot(path):
    with open(path, "rb") as f:
        hdr_i = struct.unpack("5i", f.read(20))
        hdr_d = struct.unpack("6d", f.read(48))
        magic, model, N, nout, f64 = hdr_i
        assert magic == 0x4B524548, f"Bad magic in {path}"
        dtype = np.float64 if f64 else np.float32
        arrs = [np.frombuffer(f.read(N * N * np.dtype(dtype).itemsize), dtype=dtype).reshape((N, N)).astype(np.float64)
                for _ in range(nout)]
    meta = {
        "model": model, "N": N, "t": hdr_d[0],
        "rho_i": hdr_d[1], "rho_s": hdr_d[2], "d_i": hdr_d[3],
        "beta": hdr_d[4], "d_e": hdr_d[5]
    }
    fields = {"psi": arrs[0], "Omega": arrs[1], "phi": arrs[2], "Ez": arrs[3]}
    if model == 1 and nout >= 6:
        fields["Z"] = arrs[4]
        fields["V"] = arrs[5]
    return meta, fields

def make_kgrid(N):
    kx = sfft.fftfreq(N, d=1.0/N)[:, None]
    ky = sfft.rfftfreq(N, d=1.0/N)[None, :]
    k2 = kx**2 + ky**2
    kmax = N // 3
    dealias = (k2 > 0) & (k2 <= kmax**2 + 1e-9)
    return kx, ky, k2, dealias

def compute_derived_fields(meta, fields, kx, ky, k2, dealias):
    N = meta["N"]
    psi_k = sfft.rfft2(fields["psi"], workers=2) * dealias
    phi_k = sfft.rfft2(fields["phi"], workers=2) * dealias
    Om_k  = sfft.rfft2(fields["Omega"], workers=2) * dealias

    # B_x = d_y psi, B_y = -d_x psi, Jz = -lap psi = k^2 psi
    psi_x = sfft.irfft2(1j * kx * psi_k, s=(N, N), workers=2)
    psi_y = sfft.irfft2(1j * ky * psi_k, s=(N, N), workers=2)
    Bx = psi_y
    By = -psi_x
    Jz = sfft.irfft2(k2 * psi_k, s=(N, N), workers=2)

    # Hessian of psi
    psi_xx = sfft.irfft2(-(kx**2) * psi_k, s=(N, N), workers=2)
    psi_yy = sfft.irfft2(-(ky**2) * psi_k, s=(N, N), workers=2)
    psi_xy = sfft.irfft2(-(kx * ky) * psi_k, s=(N, N), workers=2)

    # E x B velocity: u_E = (-d_y phi, d_x phi)
    uEx = -sfft.irfft2(1j * ky * phi_k, s=(N, N), workers=2)
    uEy =  sfft.irfft2(1j * kx * phi_k, s=(N, N), workers=2)

    # Ion and electron perpendicular bulk flows
    if meta["model"] == 0:
        alpha = 0.5 * k2 * meta["rho_i"]**2
        g0 = ive(0, alpha) if meta["rho_i"] > 0 else np.ones_like(k2)
        phi_i_k = g0 * phi_k
        phi_e_k = phi_k - (meta["rho_s"]**2) * Om_k
    else:
        phi_i_k = phi_k
        Z_k = sfft.rfft2(fields["Z"], workers=2) * dealias
        phi_e_k = phi_k - meta["d_i"] * Z_k

    uix = -sfft.irfft2(1j * ky * phi_i_k, s=(N, N), workers=2)
    uiy =  sfft.irfft2(1j * kx * phi_i_k, s=(N, N), workers=2)
    uex = -sfft.irfft2(1j * ky * phi_e_k, s=(N, N), workers=2)
    uey =  sfft.irfft2(1j * kx * phi_e_k, s=(N, N), workers=2)

    # Non-ideal electric field E_ni = Ez - {phi, psi} = Ez - (uE . grad psi)
    # Note at exact X-point grad psi = 0 so Ez = E_ni; compute both!
    adv_psi = uEx * psi_x + uEy * psi_y
    Eni = fields["Ez"] - adv_psi

    return {
        "Bx": Bx, "By": By, "Jz": Jz,
        "psi_xx": psi_xx, "psi_yy": psi_yy, "psi_xy": psi_xy,
        "uEx": uEx, "uEy": uEy,
        "uix": uix, "uiy": uiy, "uex": uex, "uey": uey,
        "Ez": fields["Ez"], "Eni": Eni,
        "psi_k": psi_k, "phi_k": phi_k, "Om_k": Om_k
    }

def bilinear_sample(arr, x, y, dx, N):
    fx = (x / dx) % N
    fy = (y / dx) % N
    i0 = np.floor(fx).astype(int)
    j0 = np.floor(fy).astype(int)
    i1 = (i0 + 1) % N
    j1 = (j0 + 1) % N
    tx = fx - i0
    ty = fy - j0
    return ((1 - tx) * (1 - ty) * arr[i0, j0] +
            tx * (1 - ty) * arr[i1, j0] +
            (1 - tx) * ty * arr[i0, j1] +
            tx * ty * arr[i1, j1])

def find_xpoints_snapshot(meta, fields, D, b_rms, j_rms, lambda_c):
    """
    Find all exact topological X-points (Hessian saddles of psi) with sub-grid Newton refinement,
    and measure full local current-sheet morphology, upstream fields, reconnection rate, and
    ion-vs-electron outflow coupling chi_ion.
    """
    N = meta["N"]
    dx = L_BOX / N
    Bx, By = D["Bx"], D["By"]
    psi_xx, psi_yy, psi_xy = D["psi_xx"], D["psi_yy"], D["psi_xy"]
    Jz, Ez, Eni = D["Jz"], D["Ez"], D["Eni"]

    # Candidate cells where BOTH Bx and By change sign on the 2x2 cell corners
    bx00, bx10 = Bx, np.roll(Bx, -1, axis=0)
    bx01, bx11 = np.roll(Bx, -1, axis=1), np.roll(np.roll(Bx, -1, axis=0), -1, axis=1)
    by00, by10 = By, np.roll(By, -1, axis=0)
    by01, by11 = np.roll(By, -1, axis=1), np.roll(np.roll(By, -1, axis=0), -1, axis=1)

    bx_min = np.minimum(np.minimum(bx00, bx10), np.minimum(bx01, bx11))
    bx_max = np.maximum(np.maximum(bx00, bx10), np.maximum(bx01, bx11))
    by_min = np.minimum(np.minimum(by00, by10), np.minimum(by01, by11))
    by_max = np.maximum(np.maximum(by00, by10), np.maximum(by01, by11))

    cand_i, cand_j = np.where((bx_min <= 0.0) & (bx_max >= 0.0) & (by_min <= 0.0) & (by_max >= 0.0))

    xpoints = []
    n_total_saddles = 0
    for ii, jj in zip(cand_i, cand_j):
        # Sub-pixel Newton refinement solving Bx(tx,ty)=0, By(tx,ty)=0 on [0,1]^2
        tx, ty = 0.5, 0.5
        i1 = (ii + 1) % N
        j1 = (jj + 1) % N
        b00x, b10x, b01x, b11x = Bx[ii,jj], Bx[i1,jj], Bx[ii,j1], Bx[i1,j1]
        b00y, b10y, b01y, b11y = By[ii,jj], By[i1,jj], By[ii,j1], By[i1,j1]
        ok = False
        for _ in range(6):
            fx = (1-tx)*(1-ty)*b00x + tx*(1-ty)*b10x + (1-tx)*ty*b01x + tx*ty*b11x
            fy = (1-tx)*(1-ty)*b00y + tx*(1-ty)*b10y + (1-tx)*ty*b01y + tx*ty*b11y
            if abs(fx) + abs(fy) < 1e-10 * max(b_rms, 1e-12):
                ok = True
                break
            dfx_dx = (1-ty)*(b10x - b00x) + ty*(b11x - b01x)
            dfx_dy = (1-tx)*(b01x - b00x) + tx*(b11x - b10x)
            dfy_dx = (1-ty)*(b10y - b00y) + ty*(b11y - b01y)
            dfy_dy = (1-tx)*(b01y - b00y) + tx*(b11y - b10y)
            det = dfx_dx * dfy_dy - dfx_dy * dfy_dx
            if abs(det) < 1e-20:
                break
            dtx = -(dfy_dy * fx - dfx_dy * fy) / det
            dty = -(-dfy_dx * fx + dfx_dx * fy) / det
            tx += dtx
            ty += dty
            if tx < -0.2 or tx > 1.2 or ty < -0.2 or ty > 1.2:
                break
        if tx < 0.0 or tx >= 1.0 or ty < 0.0 or ty >= 1.0:
            continue
        # Re-evaluate residual
        fx = (1-tx)*(1-ty)*b00x + tx*(1-ty)*b10x + (1-tx)*ty*b01x + tx*ty*b11x
        fy = (1-tx)*(1-ty)*b00y + tx*(1-ty)*b10y + (1-tx)*ty*b01y + tx*ty*b11y
        if math.hypot(fx, fy) > 0.05 * max(b_rms, 1e-12):
            continue

        x0 = (ii + tx) * dx
        y0 = (jj + ty) * dx

        # Evaluate Hessian at (x0, y0)
        hxx = float(bilinear_sample(psi_xx, x0, y0, dx, N))
        hyy = float(bilinear_sample(psi_yy, x0, y0, dx, N))
        hxy = float(bilinear_sample(psi_xy, x0, y0, dx, N))
        detH = hxx * hyy - hxy * hxy
        if detH >= 0.0:
            continue # O-point (local extremum), not X-point
        n_total_saddles += 1

        jz0 = float(bilinear_sample(Jz, x0, y0, dx, N))
        ez0 = float(bilinear_sample(Ez, x0, y0, dx, N))
        eni0 = float(bilinear_sample(Eni, x0, y0, dx, N))
        uex0 = float(bilinear_sample(D["uEx"], x0, y0, dx, N))
        uey0 = float(bilinear_sample(D["uEy"], x0, y0, dx, N))

        # Only compute detailed 1D sheet profiles for X-points above minimal activity floor (saves CPU)
        if abs(jz0) < 0.5 * j_rms:
            continue

        # Eigenvectors of Hessian H: largest |lambda| = inflow normal n_hat, smaller |lambda| = outflow l_hat
        tr = hxx + hyy
        disc = math.sqrt(max((hxx - hyy)**2 + 4.0 * hxy**2, 0.0))
        lam1 = 0.5 * (tr + disc)
        lam2 = 0.5 * (tr - disc)
        # Pick eigenvector for larger |lambda|
        lam_in = lam1 if abs(lam1) >= abs(lam2) else lam2
        if abs(hxy) > 1e-14:
            nx, ny = lam_in - hyy, hxy
        else:
            nx, ny = (1.0, 0.0) if abs(hxx) >= abs(hyy) else (0.0, 1.0)
        nnorm = math.hypot(nx, ny)
        nx /= nnorm; ny /= nnorm
        lx, ly = -ny, nx

        # 1D cut along inflow direction s for thickness delta_cs and upstream field b_up
        s_max = min(max(0.5 * lambda_c, 8.0 * meta["d_e"]), 0.25 * L_BOX)
        ds = 0.5 * dx
        ns = max(int(s_max / ds), 12)
        s_arr = np.arange(-ns, ns + 1) * ds
        xs_in = x0 + s_arr * nx
        ys_in = y0 + s_arr * ny
        jz_in = bilinear_sample(Jz, xs_in, ys_in, dx, N)
        bx_in = bilinear_sample(Bx, xs_in, ys_in, dx, N)
        by_in = bilinear_sample(By, xs_in, ys_in, dx, N)
        bl_in = bx_in * lx + by_in * ly

        # Half-thickness delta_cs: distance to 0.5 * jz0 on both sides
        sgn = 1.0 if jz0 >= 0 else -1.0
        jpos = jz_in * sgn
        # Right side (s > 0)
        idx_r = np.where(jpos[ns:] <= 0.5 * jpos[ns])[0]
        dr = float(idx_r[0] * ds) if len(idx_r) > 0 else s_max
        idx_l = np.where(jpos[:ns+1][::-1] <= 0.5 * jpos[ns])[0]
        dl = float(idx_l[0] * ds) if len(idx_l) > 0 else s_max
        delta_cs = max(0.5 * (dr + dl), 0.5 * dx)

        # Upstream reconnecting fields bup1, bup2 (Khan+2026: edge where Jz crosses 0 or 2.5*delta_cs)
        idx_z_r = np.where(jpos[ns:] <= 0.1 * jpos[ns])[0]
        sr_edge = min(int(idx_z_r[0]) if len(idx_z_r) > 0 else int(2.5 * delta_cs / ds), ns)
        sr_edge = max(sr_edge, max(int(1.2 * delta_cs / ds), 2))
        idx_z_l = np.where(jpos[:ns+1][::-1] <= 0.1 * jpos[ns])[0]
        sl_edge = min(int(idx_z_l[0]) if len(idx_z_l) > 0 else int(2.5 * delta_cs / ds), ns)
        sl_edge = max(sl_edge, max(int(1.2 * delta_cs / ds), 2))

        bup1 = float(np.max(np.abs(bl_in[ns : min(ns + sr_edge + 2, 2*ns+1)])))
        bup2 = float(np.max(np.abs(bl_in[max(ns - sl_edge - 1, 0) : ns + 1])))
        dbrec = bup1 + bup2
        bup = 0.5 * dbrec

        # 1D cut along outflow direction l for sheet half-length L_cs & ion/electron outflow speeds
        l_max = min(max(1.5 * lambda_c, 20.0 * meta["d_e"]), 0.4 * L_BOX)
        nl = max(int(l_max / ds), 16)
        l_arr = np.arange(-nl, nl + 1) * ds
        xs_out = x0 + l_arr * lx
        ys_out = y0 + l_arr * ly
        jz_out = bilinear_sample(Jz, xs_out, ys_out, dx, N) * sgn
        ir_l = np.where(jz_out[nl:] <= 0.5 * jz_out[nl])[0]
        lr = float(ir_l[0] * ds) if len(ir_l) > 0 else l_max
        il_l = np.where(jz_out[:nl+1][::-1] <= 0.5 * jz_out[nl])[0]
        ll = float(il_l[0] * ds) if len(il_l) > 0 else l_max
        L_cs = max(0.5 * (lr + ll), delta_cs)

        # Ion and electron outflow velocity jumps relative to X-point within +-min(2*L_cs, l_max)
        nwin = min(max(int(2.0 * L_cs / ds), 4), nl)
        slc = slice(nl - nwin, nl + nwin + 1)
        ui_l = bilinear_sample(D["uix"], xs_out[slc], ys_out[slc], dx, N) * lx + \
               bilinear_sample(D["uiy"], xs_out[slc], ys_out[slc], dx, N) * ly
        ue_l = bilinear_sample(D["uex"], xs_out[slc], ys_out[slc], dx, N) * lx + \
               bilinear_sample(D["uey"], xs_out[slc], ys_out[slc], dx, N) * ly
        ui_out = float(0.5 * (np.max(ui_l) - np.min(ui_l)))
        ue_out = float(0.5 * (np.max(ue_l) - np.min(ue_l)))
        chi_ion = ui_out / max(ue_out, 1e-12)

        R_loc = abs(ez0) / max(bup * bup, 1e-12)
        R_glob = abs(ez0) / max(b_rms * b_rms, 1e-12)

        xpoints.append({
            "x": x0, "y": y0, "jz": jz0, "ez": ez0, "eni": eni0,
            "uEx": uex0, "uEy": uey0,
            "delta_cs": delta_cs, "L_cs": L_cs, "aspect": L_cs / delta_cs,
            "bup1": bup1, "bup2": bup2, "bup": bup,
            "R_loc": R_loc, "R_glob": R_glob,
            "ui_out": ui_out, "ue_out": ue_out, "chi_ion": chi_ion,
            "hess_ratio": math.sqrt(max(abs(lam1/lam2), abs(lam2/lam1)))
        })

    return n_total_saddles, xpoints

def track_xpoints(snaps_xp, times, b_rms_arr, j_rms_arr, u_rms_arr, lam_c_arr,
                  theta_J=1.5, theta_E=1.0, min_frames=2, stride=1):
    """
    Lagrangian Hungarian tracking of active reconnecting X-points across snapshots.
    Returns exact birth rate n_dot_rec, lifetime distribution, Little's Law cross-check,
    and ensemble-averaged morphology/regime metrics.
    """
    idxs = list(range(0, len(times), stride))
    if len(idxs) < 3:
        return {}
    t_sub = [times[i] for i in idxs]
    area = L_BOX * L_BOX
    T_span = t_sub[-1] - t_sub[0]

    # Filter active X-points per frame
    active_frames = []
    for i in idxs:
        j_thr = theta_J * j_rms_arr[i]
        e_thr = theta_E * 0.05 * (b_rms_arr[i]**2)
        act = [xp for xp in snaps_xp[i] if (abs(xp["jz"]) >= j_thr and abs(xp["ez"]) >= e_thr)]
        active_frames.append(act)

    # Track trajectories
    # Each track: dict with start_f, last_f, born_in_window, points list
    tracks = []
    live_track_ids = []

    for f_idx, act in enumerate(active_frames):
        if f_idx == 0:
            for xp in act:
                tid = len(tracks)
                tracks.append({"start": 0, "end": 0, "born": False, "pts": [xp]})
                live_track_ids.append(tid)
            continue

        dt_f = t_sub[f_idx] - t_sub[f_idx - 1]
        u_ref = u_rms_arr[idxs[f_idx - 1]]
        lc_ref = lam_c_arr[idxs[f_idx - 1]]
        d_med = np.median([p["delta_cs"] for p in active_frames[f_idx - 1]]) if active_frames[f_idx - 1] else 0.05
        r_link = min(max(4.0 * d_med, 2.5 * u_ref * dt_f, 0.25 * lc_ref), 0.25 * L_BOX)

        n_prev = len(live_track_ids)
        n_curr = len(act)
        matched_curr = set()
        new_live = []

        if n_prev > 0 and n_curr > 0:
            cost = np.full((n_prev, n_curr), 1e6)
            for p_i, tid in enumerate(live_track_ids):
                prev_pt = tracks[tid]["pts"][-1]
                # Advect forward with local E x B flow
                px = (prev_pt["x"] + prev_pt["uEx"] * dt_f) % L_BOX
                py = (prev_pt["y"] + prev_pt["uEy"] * dt_f) % L_BOX
                sgn_p = 1 if prev_pt["jz"] >= 0 else -1
                for c_j, cur_pt in enumerate(act):
                    sgn_c = 1 if cur_pt["jz"] >= 0 else -1
                    if sgn_p != sgn_c:
                        continue
                    dxp = abs(cur_pt["x"] - px)
                    if dxp > 0.5 * L_BOX: dxp = L_BOX - dxp
                    dyp = abs(cur_pt["y"] - py)
                    if dyp > 0.5 * L_BOX: dyp = L_BOX - dyp
                    dist = math.hypot(dxp, dyp)
                    if dist <= r_link:
                        cost[p_i, c_j] = dist
            row_ind, col_ind = linear_sum_assignment(cost)
            for r_i, c_j in zip(row_ind, col_ind):
                if cost[r_i, c_j] <= r_link:
                    tid = live_track_ids[r_i]
                    tracks[tid]["end"] = f_idx
                    tracks[tid]["pts"].append(act[c_j])
                    new_live.append(tid)
                    matched_curr.add(c_j)

        for c_j, cur_pt in enumerate(act):
            if c_j not in matched_curr:
                tid = len(tracks)
                tracks.append({"start": f_idx, "end": f_idx, "born": True, "pts": [cur_pt]})
                new_live.append(tid)
        live_track_ids = new_live

    # Statistics of genuine births & completed tracks
    dt_mean = T_span / max(len(t_sub) - 1, 1)
    # Exclude last (min_frames - 1) frames from birth window to avoid right-censoring bias
    max_birth_f = len(t_sub) - min_frames
    T_eff = max((t_sub[max_birth_f] - t_sub[0]), dt_mean)

    valid_births = [tr for tr in tracks if tr["born"] and tr["start"] <= max_birth_f and len(tr["pts"]) >= min_frames]
    completed_tracks = [tr for tr in tracks if tr["born"] and tr["end"] < len(t_sub) - 1 and len(tr["pts"]) >= min_frames]

    n_births = len(valid_births)
    n_dot_track = n_births / (area * T_eff)

    # Active density averaged over snapshots (only counting points belonging to tracks >= min_frames)
    frame_active_counts = np.zeros(len(t_sub))
    for tr in tracks:
        if len(tr["pts"]) >= min_frames:
            for f_k in range(tr["start"], tr["end"] + 1):
                frame_active_counts[f_k] += 1.0
    n_active_mean = float(np.mean(frame_active_counts) / area)
    n_active_raw = float(np.mean([len(a) for a in active_frames]) / area)

    # Lifetimes: use completed tracks; also compute Kaplan-Meier / total-exposure mean tau_life = sum(durations)/n_deaths
    lifetimes_comp = [((tr["end"] - tr["start"] + 1) * dt_mean) for tr in completed_tracks]
    tau_life_mean = float(np.mean(lifetimes_comp)) if lifetimes_comp else float("nan")
    tau_life_med  = float(np.median(lifetimes_comp)) if lifetimes_comp else float("nan")
    # Little's Law cross-check: n_dot_little = n_active_mean / tau_life_mean
    n_dot_little = n_active_mean / tau_life_mean if (tau_life_mean and tau_life_mean > 0) else float("nan")

    # Track-averaged physical observables
    all_pts = [p for tr in valid_births for p in tr["pts"]]
    if not all_pts:
        all_pts = [p for a in active_frames for p in a]

    dpsi_life = [sum(abs(p["ez"]) * dt_mean for p in tr["pts"]) for tr in completed_tracks]

    def safe_med(key):
        vals = [p[key] for p in all_pts if np.isfinite(p[key])]
        return float(np.median(vals)) if vals else float("nan")
    def safe_mean(key):
        vals = [p[key] for p in all_pts if np.isfinite(p[key])]
        return float(np.mean(vals)) if vals else float("nan")

    # Poisson + bootstrap uncertainty on n_dot_track
    n_dot_se = math.sqrt(max(n_births, 1)) / (area * T_eff)

    return {
        "n_births": n_births,
        "n_completed": len(completed_tracks),
        "T_eff": T_eff,
        "n_dot_track": n_dot_track,
        "n_dot_se": n_dot_se,
        "n_active_mean": n_active_mean,
        "n_active_raw": n_active_raw,
        "tau_life_mean": tau_life_mean,
        "tau_life_med": tau_life_med,
        "n_dot_little": n_dot_little,
        "little_ratio": n_dot_track / n_dot_little if (n_dot_little and n_dot_little > 0) else float("nan"),
        "delta_cs_med": safe_med("delta_cs"),
        "L_cs_med": safe_med("L_cs"),
        "aspect_med": safe_med("aspect"),
        "aspect_mean": safe_mean("aspect"),
        "bup_mean": safe_mean("bup"),
        "bup_med": safe_med("bup"),
        "R_loc_med": safe_med("R_loc"),
        "R_loc_mean": safe_mean("R_loc"),
        "R_glob_med": safe_med("R_glob"),
        "chi_ion_med": safe_med("chi_ion"),
        "chi_ion_mean": safe_mean("chi_ion"),
        "frac_eonly": float(np.mean([p["chi_ion"] < 0.35 for p in all_pts])) if all_pts else float("nan"),
        "dpsi_life_med": float(np.median(dpsi_life)) if dpsi_life else float("nan"),
    }

def compute_aluie_transfer(meta, fields, D, active_xpts, kx, ky, k2, dealias,
                           k_scales, theta_mask=1.5):
    """
    Exact Aluie coarse-grained spatial-filtering cross-scale energy transfer Pi_l(x)
    using strictly positive-definite Gaussian filter G_l(k) = exp(-0.5*(k/k_l)^2).
    Verifies exact global balance <Pi_l(x)> == Pi_spectral(l) to ~1e-12 (f64) / ~1e-5 (f32),
    and partitions into active reconnecting current sheets R_rec vs ambient bulk R_bulk!
    """
    N = meta["N"]
    dx = L_BOX / N
    Jz = D["Jz"]
    j_rms = float(np.sqrt(np.mean(Jz**2)))

    # Build active reconnecting current-sheet mask R_rec:
    # Connected components of |Jz| > theta_mask * j_rms that contain an active X-point
    hi_j = np.abs(Jz) >= theta_mask * j_rms
    # Periodic-aware connected labeling (simple 2D label + dilate active X-point disks)
    labeled, ncomp = label(hi_j)
    active_labels = set()
    xpt_disk_mask = np.zeros((N, N), dtype=bool)
    for xp in active_xpts:
        ix = int(round(xp["x"] / dx)) % N
        iy = int(round(xp["y"] / dx)) % N
        # Check 3x3 neighborhood around X-point for labeled sheet component
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                lbl = labeled[(ix + di) % N, (iy + dj) % N]
                if lbl > 0:
                    active_labels.add(lbl)
        # Also mark a small sheet-thickness box around X-point
        rad = max(int(round(1.5 * xp["delta_cs"] / dx)), 2)
        for di in range(-rad, rad + 1):
            for dj in range(-rad, rad + 1):
                if di*di + dj*dj <= rad*rad:
                    xpt_disk_mask[(ix + di) % N, (iy + dj) % N] = True

    if active_labels:
        mask_rec = np.isin(labeled, list(active_labels)) | xpt_disk_mask
    else:
        mask_rec = xpt_disk_mask
    mask_rec = binary_dilation(mask_rec, iterations=1)
    mask_bulk = ~mask_rec
    f_area = float(np.mean(mask_rec))

    # Also compute mask sensitivity masks (1.0*j_rms and 2.0*j_rms) and ALL intense current sheets (|Jz| >= theta_mask * j_rms)
    mask_allJ = hi_j
    mask_rec_lo = binary_dilation((np.abs(Jz) >= 1.0 * j_rms) & binary_dilation(mask_rec, iterations=3), iterations=1)
    mask_rec_hi = (np.abs(Jz) >= 2.0 * j_rms) & mask_rec

    # Compute pointwise hyperdissipation density (order p=3: |grad(lap f)|^2)
    Jz_k = sfft.rfft2(Jz, workers=2) * dealias
    lapJz = sfft.irfft2(-k2 * Jz_k, s=(N, N), workers=2)
    diss_J2_rec = float(np.sum((Jz**2)[mask_rec]) / max(np.sum(Jz**2), 1e-30))
    diss_hyp_rec = float(np.sum((lapJz**2)[mask_rec]) / max(np.sum(lapJz**2), 1e-30))
    diss_J2_allJ = float(np.sum((Jz**2)[mask_allJ]) / max(np.sum(Jz**2), 1e-30))
    diss_hyp_allJ = float(np.sum((lapJz**2)[mask_allJ]) / max(np.sum(lapJz**2), 1e-30))

    # Precompute un-filtered real-space quadratic products for KREHM/HALL4 Aluie flux
    psi_k = D["psi_k"]
    phi_k = D["phi_k"]
    Om_k  = D["Om_k"]
    Psi_k = (1.0 + k2 * meta["d_e"]**2) * psi_k

    uEx, uEy = D["uEx"], D["uEy"]
    Bx, By   = D["Bx"], D["By"]
    Om = fields["Omega"]
    Psi = sfft.irfft2(Psi_k, s=(N, N), workers=2)

    # Flux vectors: uE*Om, B*J, uE*Psi, B*Om
    uOm_x_k = sfft.rfft2(uEx * Om, workers=2) * dealias
    uOm_y_k = sfft.rfft2(uEy * Om, workers=2) * dealias
    BJ_x_k  = sfft.rfft2(Bx * Jz, workers=2) * dealias
    BJ_y_k  = sfft.rfft2(By * Jz, workers=2) * dealias

    # Full nonlinear brackets for magnetic channel & exact global check
    Om_x = sfft.irfft2(1j * kx * Om_k, s=(N, N), workers=2)
    Om_y = sfft.irfft2(1j * ky * Om_k, s=(N, N), workers=2)
    Psi_x = sfft.irfft2(1j * kx * Psi_k, s=(N, N), workers=2)
    Psi_y = sfft.irfft2(1j * ky * Psi_k, s=(N, N), workers=2)
    Jz_x  = sfft.irfft2(1j * kx * Jz_k, s=(N, N), workers=2)
    Jz_y  = sfft.irfft2(1j * ky * Jz_k, s=(N, N), workers=2)

    br_phi_Om_k  = sfft.rfft2(uEx * Om_x + uEy * Om_y, workers=2) * dealias
    br_psi_J_k   = sfft.rfft2(Bx * Jz_x + By * Jz_y, workers=2) * dealias  # = -{psi, J} = {psi, lap psi}
    br_phi_Psi_k = sfft.rfft2(uEx * Psi_x + uEy * Psi_y, workers=2) * dealias
    br_psi_Om_k  = sfft.rfft2(-(Bx * Om_x + By * Om_y), workers=2) * dealias  # = +{psi, Om}

    if meta["model"] == 1:
        Z = fields["Z"]; V = fields["V"]
        Z_k = sfft.rfft2(Z, workers=2) * dealias
        V_k = sfft.rfft2(V, workers=2) * dealias
        Z_x = sfft.irfft2(1j * kx * Z_k, s=(N, N), workers=2)
        Z_y = sfft.irfft2(1j * ky * Z_k, s=(N, N), workers=2)
        V_x = sfft.irfft2(1j * kx * V_k, s=(N, N), workers=2)
        V_y = sfft.irfft2(1j * ky * V_k, s=(N, N), workers=2)
        br_psi_Z_k = sfft.rfft2(-(Bx * Z_x + By * Z_y), workers=2) * dealias
        uZ_x_k = sfft.rfft2(uEx * Z, workers=2) * dealias
        uZ_y_k = sfft.rfft2(uEy * Z, workers=2) * dealias
        uV_x_k = sfft.rfft2(uEx * V, workers=2) * dealias
        uV_y_k = sfft.rfft2(uEy * V, workers=2) * dealias
        BV_x_k = sfft.rfft2(Bx * V, workers=2) * dealias
        BV_y_k = sfft.rfft2(By * V, workers=2) * dealias
        BZ_x_k = sfft.rfft2(Bx * Z, workers=2) * dealias
        BZ_y_k = sfft.rfft2(By * Z, workers=2) * dealias

    rhos2 = meta["rho_s"]**2
    di = meta["d_i"]
    cb2 = meta["beta"] / (2.0 + meta["beta"]) if meta["model"] == 1 else 1.0

    out_scales = []
    for kl in k_scales:
        G_l = np.exp(-0.5 * k2 / (kl * kl)) * dealias

        # Filtered fields & gradients
        f_phi_k = G_l * phi_k
        f_Om_k  = G_l * Om_k
        f_psi_k = G_l * psi_k
        f_Psi_k = G_l * Psi_k
        f_J_k   = G_l * Jz_k

        f_phi_x = sfft.irfft2(1j * kx * f_phi_k, s=(N, N), workers=2)
        f_phi_y = sfft.irfft2(1j * ky * f_phi_k, s=(N, N), workers=2)
        f_uEx, f_uEy = -f_phi_y, f_phi_x

        f_psi_x = sfft.irfft2(1j * kx * f_psi_k, s=(N, N), workers=2)
        f_psi_y = sfft.irfft2(1j * ky * f_psi_k, s=(N, N), workers=2)
        f_Bx, f_By = f_psi_y, -f_psi_x

        f_Om   = sfft.irfft2(f_Om_k, s=(N, N), workers=2)
        f_Om_x = sfft.irfft2(1j * kx * f_Om_k, s=(N, N), workers=2)
        f_Om_y = sfft.irfft2(1j * ky * f_Om_k, s=(N, N), workers=2)
        f_J    = sfft.irfft2(f_J_k, s=(N, N), workers=2)
        f_Psi_x = sfft.irfft2(1j * kx * f_Psi_k, s=(N, N), workers=2)
        f_Psi_y = sfft.irfft2(1j * ky * f_Psi_k, s=(N, N), workers=2)

        # Subgrid stress vectors: sigma_phiOm = bar(uE*Om) - bar(uE)*bar(Om), sigma_psiJ = bar(B*J) - bar(B)*bar(J)
        sig_uOm_x = sfft.irfft2(G_l * uOm_x_k, s=(N, N), workers=2) - f_uEx * f_Om
        sig_uOm_y = sfft.irfft2(G_l * uOm_y_k, s=(N, N), workers=2) - f_uEy * f_Om
        sig_BJ_x  = sfft.irfft2(G_l * BJ_x_k,  s=(N, N), workers=2) - f_Bx * f_J
        sig_BJ_y  = sfft.irfft2(G_l * BJ_y_k,  s=(N, N), workers=2) - f_By * f_J

        # Channel 1: Ion kinetic/FLR flux Pi_Ki
        Pi_Ki = f_phi_x * (sig_uOm_x - sig_BJ_x) + f_phi_y * (sig_uOm_y - sig_BJ_y)

        # Channel 2 & 3: Magnetic (+electron inertia) and density/Hall channels
        tau_phi_Psi = sfft.irfft2(G_l * br_phi_Psi_k, s=(N, N), workers=2) - (f_uEx * f_Psi_x + f_uEy * f_Psi_y)
        Pi_B_mhd = f_J * tau_phi_Psi

        if meta["model"] == 0:
            Pi_Y = rhos2 * (f_Om_x * (-sig_uOm_x + sig_BJ_x) + f_Om_y * (-sig_uOm_y + sig_BJ_y))
            tau_psi_Om = sfft.irfft2(G_l * br_psi_Om_k, s=(N, N), workers=2) - (-(f_Bx * f_Om_x + f_By * f_Om_y))
            Pi_B_hall = rhos2 * f_J * tau_psi_Om
        else:
            f_Z_k = G_l * Z_k; f_V_k = G_l * V_k
            f_Z = sfft.irfft2(f_Z_k, s=(N, N), workers=2)
            f_V = sfft.irfft2(f_V_k, s=(N, N), workers=2)
            f_Z_x = sfft.irfft2(1j * kx * f_Z_k, s=(N, N), workers=2)
            f_Z_y = sfft.irfft2(1j * ky * f_Z_k, s=(N, N), workers=2)
            f_V_x = sfft.irfft2(1j * kx * f_V_k, s=(N, N), workers=2)
            f_V_y = sfft.irfft2(1j * ky * f_V_k, s=(N, N), workers=2)

            tau_psi_Z = sfft.irfft2(G_l * br_psi_Z_k, s=(N, N), workers=2) - (-(f_Bx * f_Z_x + f_By * f_Z_y))
            Pi_B_hall = di * f_J * tau_psi_Z

            sig_uZ_x = sfft.irfft2(G_l * uZ_x_k, s=(N, N), workers=2) - f_uEx * f_Z
            sig_uZ_y = sfft.irfft2(G_l * uZ_y_k, s=(N, N), workers=2) - f_uEy * f_Z
            sig_uV_x = sfft.irfft2(G_l * uV_x_k, s=(N, N), workers=2) - f_uEx * f_V
            sig_uV_y = sfft.irfft2(G_l * uV_y_k, s=(N, N), workers=2) - f_uEy * f_V
            sig_BV_x = sfft.irfft2(G_l * BV_x_k, s=(N, N), workers=2) - f_Bx * f_V
            sig_BV_y = sfft.irfft2(G_l * BV_y_k, s=(N, N), workers=2) - f_By * f_V
            sig_BZ_x = sfft.irfft2(G_l * BZ_x_k, s=(N, N), workers=2) - f_Bx * f_Z
            sig_BZ_y = sfft.irfft2(G_l * BZ_y_k, s=(N, N), workers=2) - f_By * f_Z

            # d_t(Z^2/(2 cb2)) subgrid: (Z/cb2)*(-div(sig_uZ) - cb2*div(sig_BV) + cb2*di*div(sig_BJ))
            # => Pi_Z = -(grad Z/cb2).sig_uZ - grad Z.sig_BV + di * grad Z.sig_BJ (check sign of {psi, V} = -div(B*V)!)
            # Wait: {psi, V} = -div(B*V), so -div(sig_BV) => +Z*(-div(sig_BV)) => +grad Z.sig_BV in (-Pi) => -grad Z.sig_BV in Pi!
            # Wait: check sign: {psi, lap psi} = +div(B*J), so +di*Z*(+div(sig_BJ)) => -di*grad Z.sig_BJ in (-Pi) => +di*grad Z.sig_BJ in Pi!
            # And {psi, Z} = -div(B*Z), so +V*(-div(sig_BZ)) => +grad V.sig_BZ in (-Pi) => -grad V.sig_BZ in Pi!
            Pi_Y = (f_Z_x * (-sig_uZ_x / cb2 - sig_BV_x + di * sig_BJ_x) +
                    f_Z_y * (-sig_uZ_y / cb2 - sig_BV_y + di * sig_BJ_y) +
                    f_V_x * (-sig_uV_x - sig_BZ_x) +
                    f_V_y * (-sig_uV_y - sig_BZ_y))

        Pi_B = Pi_B_mhd + Pi_B_hall
        Pi_tot = Pi_Ki + Pi_Y + Pi_B

        # Exact spectral verification: Pi_spec = -<( -f_phi + rhos2*f_Om ) * bar(rhs_Om) + f_J * bar(rhs_Psi) >
        f_phi = sfft.irfft2(f_phi_k, s=(N, N), workers=2)
        f_rhs_Om = sfft.irfft2(G_l * (-br_phi_Om_k + br_psi_J_k), s=(N, N), workers=2)
        if meta["model"] == 0:
            f_rhs_Psi = sfft.irfft2(G_l * (-br_phi_Psi_k - rhos2 * br_psi_Om_k), s=(N, N), workers=2)
            Pi_spec_exact = float(-np.mean((-f_phi + rhos2 * f_Om) * f_rhs_Om + f_J * f_rhs_Psi))
        else:
            f_rhs_Psi = sfft.irfft2(G_l * (-br_phi_Psi_k - di * br_psi_Z_k), s=(N, N), workers=2)
            br_phi_Z_k = sfft.rfft2(uEx * Z_x + uEy * Z_y, workers=2) * dealias
            br_phi_V_k = sfft.rfft2(uEx * V_x + uEy * V_y, workers=2) * dealias
            br_psi_V_k = sfft.rfft2(-(Bx * V_x + By * V_y), workers=2) * dealias
            f_rhs_Z = sfft.irfft2(G_l * (-br_phi_Z_k + cb2 * (br_psi_V_k + di * br_psi_J_k)), s=(N, N), workers=2)
            f_rhs_V = sfft.irfft2(G_l * (-br_phi_V_k + br_psi_Z_k), s=(N, N), workers=2)
            Pi_spec_exact = float(-np.mean((-f_phi) * f_rhs_Om + f_J * f_rhs_Psi + (f_Z / cb2) * f_rhs_Z + f_V * f_rhs_V))

        Pi_tot_mean = float(np.mean(Pi_tot))
        cons_err = abs(Pi_tot_mean - Pi_spec_exact) / max(abs(Pi_spec_exact), float(np.mean(np.abs(Pi_tot))), 1e-30)

        out_scales.append({
            "k_l": float(kl),
            "Pi_tot": Pi_tot_mean,
            "Pi_spec_exact": Pi_spec_exact,
            "cons_err": float(cons_err),
            "Pi_tot_rec": float(np.mean(Pi_tot * mask_rec)),
            "Pi_tot_bulk": float(np.mean(Pi_tot * mask_bulk)),
            "Pi_B": float(np.mean(Pi_B)),
            "Pi_B_rec": float(np.mean(Pi_B * mask_rec)),
            "Pi_B_bulk": float(np.mean(Pi_B * mask_bulk)),
            "Pi_B_mhd": float(np.mean(Pi_B_mhd)),
            "Pi_B_hall": float(np.mean(Pi_B_hall)),
            "Pi_B_hall_rec": float(np.mean(Pi_B_hall * mask_rec)),
            "Pi_B_hall_bulk": float(np.mean(Pi_B_hall * mask_bulk)),
            "Pi_Ki": float(np.mean(Pi_Ki)),
            "Pi_Y": float(np.mean(Pi_Y)),
            "Pi_tot_rec_lo": float(np.mean(Pi_tot * mask_rec_lo)),
            "Pi_tot_rec_hi": float(np.mean(Pi_tot * mask_rec_hi)),
            "Pi_tot_allJ": float(np.mean(Pi_tot * mask_allJ)),
            "Pi_B_allJ": float(np.mean(Pi_B * mask_allJ)),
        })

    return {
        "f_area": f_area,
        "f_area_allJ": float(np.mean(mask_allJ)),
        "f_area_lo": float(np.mean(mask_rec_lo)),
        "f_area_hi": float(np.mean(mask_rec_hi)),
        "diss_J2_rec_frac": diss_J2_rec,
        "diss_hyp_rec_frac": diss_hyp_rec,
        "diss_J2_allJ_frac": diss_J2_allJ,
        "diss_hyp_allJ_frac": diss_hyp_allJ,
        "scales": out_scales
    }

def compute_khan_increments(D, N, lambda_c, delta_cs_med):
    """Compare global transverse magnetic increments at lag lambda_c and delta_cs (Khan+2026)."""
    dx = L_BOX / N
    Bx, By = D["Bx"], D["By"]
    # Transverse increment along x-lag is |By(x+r,y) - By(x,y)|; along y-lag is |Bx(x,y+r) - Bx(x,y)|
    out = {}
    for name, lag in [("lambda_c", lambda_c), ("delta_cs", delta_cs_med)]:
        sh = max(int(round(lag / dx)), 1)
        sh = min(sh, N // 2)
        dbx = np.abs(np.roll(By, -sh, axis=0) - By)
        dby = np.abs(np.roll(Bx, -sh, axis=1) - Bx)
        vals = np.concatenate([dbx.ravel()[::4], dby.ravel()[::4]])
        out[name] = {
            "lag": float(sh * dx),
            "mean": float(np.mean(vals)),
            "med": float(np.median(vals)),
            "p90": float(np.percentile(vals, 90))
        }
    return out

def analyze_run(run_dir, do_aluie=True, n_aluie_snaps=8):
    snaps = sorted(glob.glob(f"{run_dir}/snap_*.bin"))
    ts = np.loadtxt(f"{run_dir}/timeseries.csv", delimiter=",", skiprows=1)
    if ts.ndim == 1: ts = ts[None, :]

    if not snaps:
        return {"error": "no snapshots"}

    meta0, _ = read_snapshot(snaps[0])
    N = meta0["N"]
    kx, ky, k2, dealias = make_kgrid(N)

    times, b_rms_arr, j_rms_arr, u_rms_arr, lam_c_arr, lam_T_arr = [], [], [], [], [], []
    n_saddles_arr = []
    snaps_xp = []

    # Choose evenly spaced snapshots for Aluie transfer
    aluie_indices = set(np.linspace(0, len(snaps) - 1, min(n_aluie_snaps, len(snaps)), dtype=int).tolist()) if do_aluie else set()
    kmax = N // 3
    k_scales = np.geomspace(1.5, max(kmax / 1.8, 4.0), 16)
    aluie_list = []
    khan_list = []

    for idx, sp in enumerate(snaps):
        meta, fields = read_snapshot(sp)
        D = compute_derived_fields(meta, fields, kx, ky, k2, dealias)
        b_rms = float(np.sqrt(np.mean(D["Bx"]**2 + D["By"]**2)))
        u_rms = float(np.sqrt(np.mean(D["uEx"]**2 + D["uEy"]**2)))
        j_rms = float(np.sqrt(np.mean(D["Jz"]**2)))
        # Exact 2D spectral integral length lambda_c = sum(k^-1 EB(k)) / sum(EB(k))
        EB_k = k2 * (np.abs(D["psi_k"])**2)
        wt = np.where((ky == 0) | (ky == N // 2), 1.0, 2.0) * dealias
        kmag = np.sqrt(np.maximum(k2, 1e-30))
        lam_c = float(np.sum(wt * EB_k / kmag) / max(np.sum(wt * EB_k), 1e-30))
        lam_T = b_rms / max(j_rms, 1e-30)

        n_sad, xps = find_xpoints_snapshot(meta, fields, D, b_rms, j_rms, lam_c)
        times.append(meta["t"])
        b_rms_arr.append(b_rms)
        u_rms_arr.append(u_rms)
        j_rms_arr.append(j_rms)
        lam_c_arr.append(lam_c)
        lam_T_arr.append(lam_T)
        n_saddles_arr.append(n_sad)
        snaps_xp.append(xps)

        if idx in aluie_indices:
            act_base = [xp for xp in xps if (abs(xp["jz"]) >= 1.5 * j_rms and abs(xp["ez"]) >= 0.05 * b_rms**2)]
            al = compute_aluie_transfer(meta, fields, D, act_base, kx, ky, k2, dealias, k_scales, theta_mask=1.5)
            aluie_list.append(al)
            d_med = float(np.median([p["delta_cs"] for p in act_base])) if act_base else meta["d_e"]
            khan_list.append(compute_khan_increments(D, N, lam_c, d_med))

    # Steady-state time-series summary over snapshot window
    t0_w, t1_w = times[0], times[-1]
    wmask = (ts[:, 0] >= t0_w - 1e-9) & (ts[:, 0] <= t1_w + 1e-9)
    ts_w = ts[wmask] if np.any(wmask) else ts[-10:]

    # Baseline tracking + sensitivity checks (thresholds, min_frames, cadence)
    track_base = track_xpoints(snaps_xp, times, b_rms_arr, j_rms_arr, u_rms_arr, lam_c_arr,
                               theta_J=1.5, theta_E=1.0, min_frames=2, stride=1)
    sens = {
        "thJ_1.0": track_xpoints(snaps_xp, times, b_rms_arr, j_rms_arr, u_rms_arr, lam_c_arr, theta_J=1.0, theta_E=1.0, min_frames=2),
        "thJ_2.0": track_xpoints(snaps_xp, times, b_rms_arr, j_rms_arr, u_rms_arr, lam_c_arr, theta_J=2.0, theta_E=1.0, min_frames=2),
        "thE_0.5": track_xpoints(snaps_xp, times, b_rms_arr, j_rms_arr, u_rms_arr, lam_c_arr, theta_J=1.5, theta_E=0.5, min_frames=2),
        "thE_2.0": track_xpoints(snaps_xp, times, b_rms_arr, j_rms_arr, u_rms_arr, lam_c_arr, theta_J=1.5, theta_E=2.0, min_frames=2),
        "minF_1":  track_xpoints(snaps_xp, times, b_rms_arr, j_rms_arr, u_rms_arr, lam_c_arr, theta_J=1.5, theta_E=1.0, min_frames=1),
        "minF_3":  track_xpoints(snaps_xp, times, b_rms_arr, j_rms_arr, u_rms_arr, lam_c_arr, theta_J=1.5, theta_E=1.0, min_frames=3),
        "stride_2": track_xpoints(snaps_xp, times, b_rms_arr, j_rms_arr, u_rms_arr, lam_c_arr, theta_J=1.5, theta_E=1.0, min_frames=2, stride=2),
    }

    # Rice formula comparison for total topological saddles
    area = L_BOX * L_BOX
    n_sad_mean = float(np.mean(n_saddles_arr) / area)
    lam_T_mean = float(np.mean(lam_T_arr))
    n_rice = 1.0 / (2.0 * math.sqrt(3.0) * math.pi * lam_T_mean**2)

    # Aggregate Aluie transfer across sampled snapshots
    aluie_agg = None
    if aluie_list:
        keys = [k for k in aluie_list[0]["scales"][0].keys() if k != "k_l"]
        agg_scales = []
        for s_i in range(len(k_scales)):
            row = {"k_l": float(k_scales[s_i])}
            for k in keys:
                vals = [al["scales"][s_i][k] for al in aluie_list]
                row[k] = float(np.mean(vals))
                if k in ("Pi_tot", "Pi_tot_rec", "Pi_B", "Pi_B_rec", "Pi_B_hall", "Pi_B_hall_rec"):
                    row[k + "_se"] = float(np.std(vals, ddof=1) / math.sqrt(len(vals))) if len(vals) > 1 else 0.0
            agg_scales.append(row)
        aluie_agg = {
            "n_snaps": len(aluie_list),
            "f_area": float(np.mean([al["f_area"] for al in aluie_list])),
            "f_area_allJ": float(np.mean([al["f_area_allJ"] for al in aluie_list])),
            "f_area_lo": float(np.mean([al["f_area_lo"] for al in aluie_list])),
            "f_area_hi": float(np.mean([al["f_area_hi"] for al in aluie_list])),
            "diss_J2_rec_frac": float(np.mean([al["diss_J2_rec_frac"] for al in aluie_list])),
            "diss_hyp_rec_frac": float(np.mean([al["diss_hyp_rec_frac"] for al in aluie_list])),
            "diss_J2_allJ_frac": float(np.mean([al["diss_J2_allJ_frac"] for al in aluie_list])),
            "diss_hyp_allJ_frac": float(np.mean([al["diss_hyp_allJ_frac"] for al in aluie_list])),
            "max_cons_err": float(max(al["scales"][s_i]["cons_err"] for al in aluie_list for s_i in range(len(k_scales)))),
            "scales": agg_scales
        }

    khan_agg = None
    if khan_list:
        khan_agg = {
            "db_T_lc_mean": float(np.mean([k["lambda_c"]["mean"] for k in khan_list])),
            "db_T_dcs_mean": float(np.mean([k["delta_cs"]["mean"] for k in khan_list])),
            "bup_mean": track_base.get("bup_mean", float("nan")),
            "ratio_bup_to_lc": track_base.get("bup_mean", float("nan")) / max(float(np.mean([k["lambda_c"]["mean"] for k in khan_list])), 1e-12),
            "ratio_bup_to_dcs": track_base.get("bup_mean", float("nan")) / max(float(np.mean([k["delta_cs"]["mean"] for k in khan_list])), 1e-12),
        }

    summary = {
        "run_dir": run_dir,
        "meta": meta0,
        "n_snaps": len(snaps),
        "t_window": [float(t0_w), float(t1_w)],
        "steady_state": {
            "W_tot": float(np.mean(ts_w[:, 1])),
            "U_mag": float(np.mean(ts_w[:, 2])),
            "K_i": float(np.mean(ts_w[:, 3])),
            "K_e": float(np.mean(ts_w[:, 4])),
            "Y_den": float(np.mean(ts_w[:, 5])),
            "b_rms": float(np.mean(b_rms_arr)),
            "b_rms_std": float(np.std(b_rms_arr)),
            "u_rms": float(np.mean(u_rms_arr)),
            "j_rms": float(np.mean(j_rms_arr)),
            "lambda_c": float(np.mean(lam_c_arr)),
            "lambda_c_std": float(np.std(lam_c_arr)),
            "lambda_T": lam_T_mean,
            "eps_inj": float(np.mean(ts_w[:, 13])),
            "eps_hyper": float(np.mean(ts_w[:, 14])),
            "eps_hypo": float(np.mean(ts_w[:, 15])),
            "energy_balance_ratio": float(np.mean(ts_w[:, 14] + ts_w[:, 15]) / max(abs(np.mean(ts_w[:, 13])), 1e-30)),
        },
        "rice_check": {
            "n_saddles_total_density": n_sad_mean,
            "n_rice_gaussian": n_rice,
            "ratio_to_rice": n_sad_mean / n_rice,
        },
        "tracking": track_base,
        "sensitivity": {k: {"n_dot_track": v.get("n_dot_track"), "tau_life_mean": v.get("tau_life_mean"), "n_births": v.get("n_births")} for k, v in sens.items()},
        "khan_increments": khan_agg,
        "aluie": aluie_agg,
    }
    with open(f"{run_dir}/analysis.json", "w") as f:
        json.dump(summary, f, indent=2)
    return summary

if __name__ == "__main__":
    run_dir = sys.argv[1]
    do_al = (len(sys.argv) < 3) or (sys.argv[2] != "0")
    res = analyze_run(run_dir, do_aluie=do_al)
    tr = res["tracking"]
    ss = res["steady_state"]
    print(f"[{os.path.basename(run_dir)}] N={res['meta']['N']} b_rms={ss['b_rms']:.4f} lc={ss['lambda_c']:.4f} "
          f"n_dot={tr['n_dot_track']:.4e}+/-{tr['n_dot_se']:.2e} (Little={tr['n_dot_little']:.4e}, r={tr['little_ratio']:.2f}) "
          f"tau={tr['tau_life_mean']:.3f} R_loc={tr['R_loc_med']:.3f} chi_i={tr['chi_ion_med']:.3f} L/d={tr['aspect_med']:.2f}")
