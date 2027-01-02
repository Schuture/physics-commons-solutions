#!/usr/bin/env python3
"""
analyze_turbulence.py - Clock-independent topological X-point track first-activation
analysis, morphology/regime diagnostics, Khan+2026 increment comparison, and exact
Aluie spatial-filtered cross-scale energy transfer for solver2d.c outputs.

Operational definitions:
  1. Tracks ALL topological X-points (Hessian saddles of psi, det H < 0) continuously
     across snapshots using local electron-velocity (u_e) advection and tight dt-scaled
     Hungarian matching, avoiding active-only threshold-chattering divergence.
  2. Evaluates clock-independent first-activation rates of qualifying X-point tracks
     (at most one event per track in the primary mode, with active time and full-|Ez|
     integration accumulated across any inactive gaps, and using the full electric field
     Ez = -d_t psi including direct magnetic forcing F_Psi from solver2d.c) under:
     (a) Dimensionless track-integrated full-|Ez| flux proxy dpsi >= eta * b_rms * lambda_c;
     (b) Fixed physical cumulative active time tau_act >= T_min (T_min in {0.02, 0.04, 0.06, 0.09});
     (c) Alfven-normalized cumulative active time tau_act >= c_T * (lambda_c / b_rms).
  3. Retains the original active-only 2-frame tracker as an explicit diagnostic comparison
     across stride decimations to document why single-threshold active-only linking diverges
     as dt_snap -> 0.
  4. Evaluates Aluie cross-scale transfer, Jz^2, and magnetic hyperdissipation (lap(Jz)^2)
     over the expanded active-X-point mask (neighboring |Jz|>=1.5*j_rms components touching
     the 3x3 neighborhood of active X-points, X-point disks of radius max(round(1.5*delta_cs/dx),2),
     and one 1-cell binary dilation).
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
        arrs = [
            np.frombuffer(f.read(N * N * np.dtype(dtype).itemsize), dtype=dtype)
            .reshape((N, N))
            .astype(np.float64)
            for _ in range(nout)
        ]
    meta = {
        "model": model, "N": N, "t": hdr_d[0],
        "rho_i": hdr_d[1], "rho_s": hdr_d[2], "d_i": hdr_d[3],
        "beta": hdr_d[4], "d_e": hdr_d[5],
    }
    fields = {"psi": arrs[0], "Omega": arrs[1], "phi": arrs[2], "Ez": arrs[3]}
    if model == 1 and nout >= 6:
        fields["Z"] = arrs[4]
        fields["V"] = arrs[5]
    return meta, fields


def make_kgrid(N):
    kx = sfft.fftfreq(N, d=1.0 / N)[:, None]
    ky = sfft.rfftfreq(N, d=1.0 / N)[None, :]
    k2 = kx**2 + ky**2
    kmax = N // 3
    dealias = (k2 > 0) & (k2 <= kmax**2 + 1e-9)
    return kx, ky, k2, dealias


def compute_derived_fields(meta, fields, kx, ky, k2, dealias):
    N = meta["N"]
    psi_k = sfft.rfft2(fields["psi"], workers=2) * dealias
    phi_k = sfft.rfft2(fields["phi"], workers=2) * dealias
    Om_k  = sfft.rfft2(fields["Omega"], workers=2) * dealias

    psi_x = sfft.irfft2(1j * kx * psi_k, s=(N, N), workers=2)
    psi_y = sfft.irfft2(1j * ky * psi_k, s=(N, N), workers=2)
    Bx = psi_y
    By = -psi_x
    Jz = sfft.irfft2(k2 * psi_k, s=(N, N), workers=2)

    psi_xx = sfft.irfft2(-(kx**2) * psi_k, s=(N, N), workers=2)
    psi_yy = sfft.irfft2(-(ky**2) * psi_k, s=(N, N), workers=2)
    psi_xy = sfft.irfft2(-(kx * ky) * psi_k, s=(N, N), workers=2)

    uEx = -sfft.irfft2(1j * ky * phi_k, s=(N, N), workers=2)
    uEy =  sfft.irfft2(1j * kx * phi_k, s=(N, N), workers=2)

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

    return {
        "Bx": Bx, "By": By, "Jz": Jz,
        "psi_xx": psi_xx, "psi_yy": psi_yy, "psi_xy": psi_xy,
        "uEx": uEx, "uEy": uEy,
        "uix": uix, "uiy": uiy, "uex": uex, "uey": uey,
        "Ez": fields["Ez"],
        "psi_k": psi_k, "phi_k": phi_k, "Om_k": Om_k,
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
    return (
        (1 - tx) * (1 - ty) * arr[i0, j0]
        + tx * (1 - ty) * arr[i1, j0]
        + (1 - tx) * ty * arr[i0, j1]
        + tx * ty * arr[i1, j1]
    )


def find_saddles_snapshot(meta, D, b_rms, j_rms, lambda_c, do_profiles=False):
    """
    Find ALL exact topological X-points (Hessian saddles of psi, det H < 0) with
    sub-grid Newton refinement. Returns:
      - saddles: list of dicts {x, y, jz, ez, uEx, uEy, uex, uey} for ALL saddles
      - morph_pts: list of morphology dicts (computed for |Jz| >= 1.5*j_rms and |Ez| >= 0.05*b_rms^2 when do_profiles=True)
    """
    N = meta["N"]
    dx = L_BOX / N
    Bx, By = D["Bx"], D["By"]
    psi_xx, psi_yy, psi_xy = D["psi_xx"], D["psi_yy"], D["psi_xy"]
    Jz, Ez = D["Jz"], D["Ez"]
    uEx, uEy, uex, uey = D["uEx"], D["uEy"], D["uex"], D["uey"]

    bx00, bx10 = Bx, np.roll(Bx, -1, axis=0)
    bx01, bx11 = np.roll(Bx, -1, axis=1), np.roll(np.roll(Bx, -1, axis=0), -1, axis=1)
    by00, by10 = By, np.roll(By, -1, axis=0)
    by01, by11 = np.roll(By, -1, axis=1), np.roll(np.roll(By, -1, axis=0), -1, axis=1)

    bx_min = np.minimum(np.minimum(bx00, bx10), np.minimum(bx01, bx11))
    bx_max = np.maximum(np.maximum(bx00, bx10), np.maximum(bx01, bx11))
    by_min = np.minimum(np.minimum(by00, by10), np.minimum(by01, by11))
    by_max = np.maximum(np.maximum(by00, by10), np.maximum(by01, by11))
    cand_i, cand_j = np.where((bx_min <= 0.0) & (bx_max >= 0.0) & (by_min <= 0.0) & (by_max >= 0.0))

    saddles = []
    morph_pts = []
    for ii, jj in zip(cand_i, cand_j):
        tx, ty = 0.5, 0.5
        i1 = (ii + 1) % N
        j1 = (jj + 1) % N
        b00x, b10x, b01x, b11x = Bx[ii, jj], Bx[i1, jj], Bx[ii, j1], Bx[i1, j1]
        b00y, b10y, b01y, b11y = By[ii, jj], By[i1, jj], By[ii, j1], By[i1, j1]
        for _ in range(6):
            fx = (1 - tx) * (1 - ty) * b00x + tx * (1 - ty) * b10x + (1 - tx) * ty * b01x + tx * ty * b11x
            fy = (1 - tx) * (1 - ty) * b00y + tx * (1 - ty) * b10y + (1 - tx) * ty * b01y + tx * ty * b11y
            if abs(fx) + abs(fy) < 1e-10 * max(b_rms, 1e-12):
                break
            dfx_dx = (1 - ty) * (b10x - b00x) + ty * (b11x - b01x)
            dfx_dy = (1 - tx) * (b01x - b00x) + tx * (b11x - b10x)
            dfy_dx = (1 - ty) * (b10y - b00y) + ty * (b11y - b01y)
            dfy_dy = (1 - tx) * (b01y - b00y) + tx * (b11y - b10y)
            det = dfx_dx * dfy_dy - dfx_dy * dfy_dx
            if abs(det) < 1e-20:
                break
            tx -= (dfy_dy * fx - dfx_dy * fy) / det
            ty -= (-dfy_dx * fx + dfx_dx * fy) / det
            if tx < -0.2 or tx > 1.2 or ty < -0.2 or ty > 1.2:
                break
        if tx < 0.0 or tx >= 1.0 or ty < 0.0 or ty >= 1.0:
            continue
        fx = (1 - tx) * (1 - ty) * b00x + tx * (1 - ty) * b10x + (1 - tx) * ty * b01x + tx * ty * b11x
        fy = (1 - tx) * (1 - ty) * b00y + tx * (1 - ty) * b10y + (1 - tx) * ty * b01y + tx * ty * b11y
        if math.hypot(fx, fy) > 0.05 * max(b_rms, 1e-12):
            continue

        x0 = (ii + tx) * dx
        y0 = (jj + ty) * dx
        hxx = float(bilinear_sample(psi_xx, x0, y0, dx, N))
        hyy = float(bilinear_sample(psi_yy, x0, y0, dx, N))
        hxy = float(bilinear_sample(psi_xy, x0, y0, dx, N))
        if hxx * hyy - hxy * hxy >= 0.0:
            continue

        jz0 = float(bilinear_sample(Jz, x0, y0, dx, N))
        ez0 = float(bilinear_sample(Ez, x0, y0, dx, N))
        saddles.append((
            x0, y0, jz0, ez0,
            float(bilinear_sample(uEx, x0, y0, dx, N)),
            float(bilinear_sample(uEy, x0, y0, dx, N)),
            float(bilinear_sample(uex, x0, y0, dx, N)),
            float(bilinear_sample(uey, x0, y0, dx, N)),
        ))

        if do_profiles and abs(jz0) >= 1.5 * j_rms and abs(ez0) >= 0.05 * (b_rms**2):
            tr = hxx + hyy
            disc = math.sqrt(max((hxx - hyy)**2 + 4.0 * hxy**2, 0.0))
            lam1 = 0.5 * (tr + disc)
            lam2 = 0.5 * (tr - disc)
            lam_in = lam1 if abs(lam1) >= abs(lam2) else lam2
            if abs(hxy) > 1e-14:
                nx, ny = lam_in - hyy, hxy
            else:
                nx, ny = (1.0, 0.0) if abs(hxx) >= abs(hyy) else (0.0, 1.0)
            nnorm = math.hypot(nx, ny)
            nx /= nnorm; ny /= nnorm
            lx, ly = -ny, nx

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

            sgn = 1.0 if jz0 >= 0 else -1.0
            jpos = jz_in * sgn
            idx_r = np.where(jpos[ns:] <= 0.5 * jpos[ns])[0]
            dr = float(idx_r[0] * ds) if len(idx_r) > 0 else s_max
            idx_l = np.where(jpos[:ns + 1][::-1] <= 0.5 * jpos[ns])[0]
            dl = float(idx_l[0] * ds) if len(idx_l) > 0 else s_max
            delta_cs = max(0.5 * (dr + dl), 0.5 * dx)

            idx_z_r = np.where(jpos[ns:] <= 0.1 * jpos[ns])[0]
            sr_edge = min(int(idx_z_r[0]) if len(idx_z_r) > 0 else int(2.5 * delta_cs / ds), ns)
            sr_edge = max(sr_edge, max(int(1.2 * delta_cs / ds), 2))
            idx_z_l = np.where(jpos[:ns + 1][::-1] <= 0.1 * jpos[ns])[0]
            sl_edge = min(int(idx_z_l[0]) if len(idx_z_l) > 0 else int(2.5 * delta_cs / ds), ns)
            sl_edge = max(sl_edge, max(int(1.2 * delta_cs / ds), 2))

            bup1 = float(np.max(np.abs(bl_in[ns:min(ns + sr_edge + 2, 2 * ns + 1)])))
            bup2 = float(np.max(np.abs(bl_in[max(ns - sl_edge - 1, 0):ns + 1])))
            bup = 0.5 * (bup1 + bup2)

            l_max = min(max(1.5 * lambda_c, 20.0 * meta["d_e"]), 0.4 * L_BOX)
            nl = max(int(l_max / ds), 16)
            l_arr = np.arange(-nl, nl + 1) * ds
            xs_out = x0 + l_arr * lx
            ys_out = y0 + l_arr * ly
            jz_out = bilinear_sample(Jz, xs_out, ys_out, dx, N) * sgn
            ir_l = np.where(jz_out[nl:] <= 0.5 * jz_out[nl])[0]
            lr = float(ir_l[0] * ds) if len(ir_l) > 0 else l_max
            il_l = np.where(jz_out[:nl + 1][::-1] <= 0.5 * jz_out[nl])[0]
            ll = float(il_l[0] * ds) if len(il_l) > 0 else l_max
            L_cs = max(0.5 * (lr + ll), delta_cs)

            nwin = min(max(int(2.0 * L_cs / ds), 4), nl)
            slc = slice(nl - nwin, nl + nwin + 1)
            ui_l = (
                bilinear_sample(D["uix"], xs_out[slc], ys_out[slc], dx, N) * lx
                + bilinear_sample(D["uiy"], xs_out[slc], ys_out[slc], dx, N) * ly
            )
            ue_l = (
                bilinear_sample(D["uex"], xs_out[slc], ys_out[slc], dx, N) * lx
                + bilinear_sample(D["uey"], xs_out[slc], ys_out[slc], dx, N) * ly
            )
            ui_out = float(0.5 * (np.max(ui_l) - np.min(ui_l)))
            ue_out = float(0.5 * (np.max(ue_l) - np.min(ue_l)))
            chi_ion = ui_out / max(ue_out, 1e-12)
            R_loc = abs(ez0) / max(bup * bup, 1e-12)
            R_glob = abs(ez0) / max(b_rms * b_rms, 1e-12)

            morph_pts.append({
                "x": x0, "y": y0, "delta_cs": delta_cs, "L_cs": L_cs,
                "aspect": L_cs / delta_cs, "bup": bup,
                "R_loc": R_loc, "R_glob": R_glob, "chi_ion": chi_ion,
            })

    return saddles, morph_pts


def link_saddle_tracks(snaps_saddles, times, b_arr, j_arr, u_arr, lc_arr, de, N,
                       stride=1, mode="topo_all", theta_J=1.5, theta_E=1.0):
    """
    Link X-points across snapshots.
    mode='topo_all': link ALL topological saddles via u_e advection & tight dt-scaled r_link.
    mode='active_only': legacy active-only u_E-advected linking (for audit comparison).
    """
    dx = L_BOX / N
    idxs = list(range(0, len(times), stride))
    if len(idxs) < 4:
        return [], [], 0.0
    t_sub = [times[i] for i in idxs]
    dt = (t_sub[-1] - t_sub[0]) / max(len(t_sub) - 1, 1)

    frames = []
    for i in idxs:
        j_thr = theta_J * j_arr[i]
        e_thr = theta_E * 0.05 * (b_arr[i]**2)
        pts = []
        for p in snaps_saddles[i]:
            is_act = (abs(p[2]) >= j_thr and abs(p[3]) >= e_thr)
            if mode == "active_only" and not is_act:
                continue
            pts.append((p, is_act))
        frames.append(pts)

    tracks = []
    live_ids = []
    for f_idx, pts in enumerate(frames):
        if f_idx == 0:
            for p, is_act in pts:
                tid = len(tracks)
                tracks.append({"start": 0, "end": 0, "frames": [0], "pts": [p], "act": [is_act]})
                live_ids.append(tid)
            continue
        dt_f = t_sub[f_idx] - t_sub[f_idx - 1]
        u_ref = u_arr[idxs[f_idx - 1]]
        b_ref = b_arr[idxs[f_idx - 1]]
        lc_ref = lc_arr[idxs[f_idx - 1]]
        n_prev = len(live_ids)
        n_curr = len(pts)
        matched_curr = set()
        new_live = []
        if n_prev > 0 and n_curr > 0:
            p_arr = np.array([tracks[tid]["pts"][-1] for tid in live_ids], dtype=np.float64)
            c_arr = np.array([p for p, _ in pts], dtype=np.float64)
            if mode == "active_only":
                vx = p_arr[:, 4]; vy = p_arr[:, 5]
                r_link = np.full(n_prev, min(max(4.0 * de, 2.5 * u_ref * dt_f, 0.25 * lc_ref), 0.25 * L_BOX))
            else:
                vx = p_arr[:, 6]; vy = p_arr[:, 7]
                v_est = np.maximum(np.maximum(u_ref, b_ref), np.maximum(np.hypot(vx, vy), 0.5))
                r_link = np.minimum(np.maximum(max(2.0 * dx, 1.5 * de), 3.0 * v_est * dt_f), 0.25 * lc_ref)
            px = (p_arr[:, 0] + vx * dt_f) % L_BOX
            py = (p_arr[:, 1] + vy * dt_f) % L_BOX
            dxp = np.abs(c_arr[None, :, 0] - px[:, None])
            dxp = np.where(dxp > 0.5 * L_BOX, L_BOX - dxp, dxp)
            dyp = np.abs(c_arr[None, :, 1] - py[:, None])
            dyp = np.where(dyp > 0.5 * L_BOX, L_BOX - dyp, dyp)
            dist = np.hypot(dxp, dyp)
            valid = dist <= r_link[:, None]
            if mode == "active_only":
                sgn_p = (p_arr[:, 2] >= 0.0)
                sgn_c = (c_arr[:, 2] >= 0.0)
                valid &= (sgn_p[:, None] == sgn_c[None, :])
            cost = np.where(valid, dist, 1e6)
            row_ind, col_ind = linear_sum_assignment(cost)
            for r_i, c_j in zip(row_ind, col_ind):
                if cost[r_i, c_j] < 1e5:
                    tid = live_ids[r_i]
                    tracks[tid]["end"] = f_idx
                    tracks[tid]["frames"].append(f_idx)
                    tracks[tid]["pts"].append(pts[c_j][0])
                    tracks[tid]["act"].append(pts[c_j][1])
                    matched_curr.add(c_j)
                    new_live.append(tid)
        for c_j, (cp, is_act) in enumerate(pts):
            if c_j not in matched_curr:
                tid = len(tracks)
                tracks.append({"start": f_idx, "end": f_idx, "frames": [f_idx], "pts": [cp], "act": [is_act]})
                new_live.append(tid)
        live_ids = new_live
    return tracks, t_sub, dt


def evaluate_track_metrics(tracks, t_sub, dt, b_mean, lc_mean, debounce_gap=None):
    """
    Compute clock-independent first-activation rates of qualifying X-point tracks,
    cumulative active times (accumulated across inactive gaps), Little's Law checks,
    and active-|Ez| coverage using the full electric field Ez = -d_t psi (including
    direct magnetic forcing F_Psi from solver2d.c).
    If debounce_gap is None: each topological X-point track yields at most one event
    at its first active frame, with active time and |Ez| accumulated across any gaps.
    If debounce_gap > 0: split a track's active frames into separate episodes only if
    an inactive gap exceeds debounce_gap.
    """
    if not tracks or len(t_sub) < 4:
        return {}
    area = L_BOX * L_BOX
    T_span = t_sub[-1] - t_sub[0]
    psi_eddy = b_mean * lc_mean
    tau_A = lc_mean / max(b_mean, 1e-12)

    episodes = []
    total_act_ez = 0.0
    n_act_per_frame_all = np.zeros(len(t_sub))
    for tr in tracks:
        act_k = [k for k, a in enumerate(tr["act"]) if a]
        if not act_k:
            continue
        for k in act_k:
            total_act_ez += abs(tr["pts"][k][3])
            n_act_per_frame_all[tr["frames"][k]] += 1.0
        if debounce_gap is None:
            episodes.append((tr, act_k))
        else:
            cur = [act_k[0]]
            for kk in act_k[1:]:
                if (t_sub[tr["frames"][kk]] - t_sub[tr["frames"][cur[-1]]]) > debounce_gap + 1e-12:
                    episodes.append((tr, cur))
                    cur = [kk]
                else:
                    cur.append(kk)
            episodes.append((tr, cur))

    # Precompute episode descriptors
    ep_info = []
    for tr, ep in episodes:
        f0 = tr["frames"][ep[0]]
        f1 = tr["frames"][ep[-1]]
        n_act = len(ep)
        t_act = n_act * dt
        dpsi = sum(abs(tr["pts"][k][3]) * dt for k in ep)
        ez_sum = sum(abs(tr["pts"][k][3]) for k in ep)
        act_frames = [tr["frames"][k] for k in ep]
        ep_info.append((f0, f1, n_act, t_act, dpsi, ez_sum, act_frames))

    def eval_subset(pred_fn, T_margin):
        T_m = min(T_margin, 0.30 * T_span)
        t_cut = t_sub[-1] - T_m
        T_eff = max(t_cut - t_sub[0], dt)
        n_births = 0
        comp_durs = []
        comp_dpsi = []
        ez_kept = 0.0
        frame_cnt = np.zeros(len(t_sub))
        for f0, f1, n_act, t_act, dpsi, ez_sum, act_frames in ep_info:
            if not pred_fn(n_act, t_act, dpsi):
                continue
            ez_kept += ez_sum
            for ff in act_frames:
                frame_cnt[ff] += 1.0
            if f0 > 0 and t_sub[f0] <= t_cut + 1e-12:
                n_births += 1
            if f0 > 0 and f1 < len(t_sub) - 1:
                comp_durs.append(t_act)
                comp_dpsi.append(dpsi)
        n_dot = n_births / (area * T_eff)
        n_dot_se = math.sqrt(max(n_births, 1)) / (area * T_eff)
        n_act_m = float(np.mean(frame_cnt) / area)
        tau_m = float(np.mean(comp_durs)) if comp_durs else float("nan")
        tau_med = float(np.median(comp_durs)) if comp_durs else float("nan")
        dpsi_med = float(np.median(comp_dpsi)) if comp_dpsi else float("nan")
        n_dot_lit = n_act_m / tau_m if (np.isfinite(tau_m) and tau_m > 0) else float("nan")
        lit_rat = n_dot / n_dot_lit if (np.isfinite(n_dot_lit) and n_dot_lit > 0) else float("nan")
        return {
            "n_births": n_births,
            "T_eff": float(T_eff),
            "n_dot": float(n_dot),
            "n_dot_se": float(n_dot_se),
            "n_active": n_act_m,
            "tau_life_mean": tau_m,
            "tau_life_med": tau_med,
            "dpsi_med": dpsi_med,
            "n_dot_little": float(n_dot_lit) if np.isfinite(n_dot_lit) else None,
            "little_ratio": float(lit_rat) if np.isfinite(lit_rat) else None,
            "flux_frac": float(ez_kept / max(total_act_ez, 1e-30)),
        }

    out = {
        "dt": float(dt),
        "n_frames": len(t_sub),
        "T_span": float(T_span),
        "n_active_all": float(np.mean(n_act_per_frame_all) / area),
        "flux_cutoffs": {},
        "Tmin_cutoffs": {},
        "alfven_cutoffs": {},
        "minF_2": eval_subset(lambda n, t, d: n >= 2, dt),
    }

    # Right-censoring margin scaled cleanly to run's Alfvenic time
    margin_flux = max(0.20, 0.50 * tau_A)
    for eta in [0.03, 0.05, 0.08, 0.10, 0.15, 0.20]:
        thr = eta * psi_eddy
        out["flux_cutoffs"][f"{eta:.2f}"] = eval_subset(
            lambda n, t, d, thr=thr: (n >= 2 and d >= thr), margin_flux
        )

    for Tmin in [0.02, 0.04, 0.06, 0.09, 0.12]:
        margin_T = max(1.5 * Tmin, 0.15)
        out["Tmin_cutoffs"][f"{Tmin:.2f}"] = eval_subset(
            lambda n, t, d, Tm=Tmin: (n >= 2 and t >= Tm - 1e-12), margin_T
        )

    for cT in [0.03, 0.06, 0.10, 0.15]:
        Tm = cT * tau_A
        margin_T = max(1.5 * Tm, 0.15)
        out["alfven_cutoffs"][f"{cT:.2f}"] = eval_subset(
            lambda n, t, d, Tm=Tm: (n >= 2 and t >= Tm - 1e-12), margin_T
        )

    return out


def compute_aluie_transfer(meta, fields, D, active_xpts, kx, ky, k2, dealias,
                           k_scales, theta_mask=1.5):
    """
    Exact Aluie coarse-grained spatial-filtering cross-scale energy transfer Pi_l(x)
    using strictly positive-definite Gaussian filter G_l(k) = exp(-0.5*(k/k_l)^2).
    Conditioned shares (f_area, Pi_*_rec, diss_J2_rec, diss_hyp_rec) are evaluated on
    the expanded mask (neighboring |Jz|>=theta_mask*j_rms components touching the 3x3
    neighborhood of active X-points, circular X-point disks of radius
    max(round(1.5*delta_cs/dx), 2) cells, and one 1-cell binary dilation).
    diss_hyp_rec = sum(lap(Jz)^2 on mask_rec) / sum(lap(Jz)^2) is the share of
    magnetic hyperdissipation (nu_H * (nabla^2 Jz)^2 for hyper_p=3), not total energy loss.
    """
    N = meta["N"]
    dx = L_BOX / N
    Jz = D["Jz"]
    j_rms = float(np.sqrt(np.mean(Jz**2)))

    hi_j = np.abs(Jz) >= theta_mask * j_rms
    labeled, _ = label(hi_j)
    active_labels = set()
    xpt_disk_mask = np.zeros((N, N), dtype=bool)
    for xp in active_xpts:
        ix = int(round(xp["x"] / dx)) % N
        iy = int(round(xp["y"] / dx)) % N
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                lbl = labeled[(ix + di) % N, (iy + dj) % N]
                if lbl > 0:
                    active_labels.add(lbl)
        rad = max(int(round(1.5 * xp["delta_cs"] / dx)), 2)
        for di in range(-rad, rad + 1):
            for dj in range(-rad, rad + 1):
                if di * di + dj * dj <= rad * rad:
                    xpt_disk_mask[(ix + di) % N, (iy + dj) % N] = True

    if active_labels:
        mask_rec = np.isin(labeled, list(active_labels)) | xpt_disk_mask
    else:
        mask_rec = xpt_disk_mask
    mask_rec = binary_dilation(mask_rec, iterations=1)
    mask_bulk = ~mask_rec
    f_area = float(np.mean(mask_rec))
    mask_allJ = hi_j

    Jz_k = sfft.rfft2(Jz, workers=2) * dealias
    lapJz = sfft.irfft2(-k2 * Jz_k, s=(N, N), workers=2)
    diss_J2_rec = float(np.sum((Jz**2)[mask_rec]) / max(np.sum(Jz**2), 1e-30))
    diss_hyp_rec = float(np.sum((lapJz**2)[mask_rec]) / max(np.sum(lapJz**2), 1e-30))
    diss_J2_allJ = float(np.sum((Jz**2)[mask_allJ]) / max(np.sum(Jz**2), 1e-30))
    diss_hyp_allJ = float(np.sum((lapJz**2)[mask_allJ]) / max(np.sum(lapJz**2), 1e-30))

    psi_k = D["psi_k"]
    phi_k = D["phi_k"]
    Om_k  = D["Om_k"]
    Psi_k = (1.0 + k2 * meta["d_e"]**2) * psi_k

    uEx, uEy = D["uEx"], D["uEy"]
    Bx, By   = D["Bx"], D["By"]
    Om = fields["Omega"]

    uOm_x_k = sfft.rfft2(uEx * Om, workers=2) * dealias
    uOm_y_k = sfft.rfft2(uEy * Om, workers=2) * dealias
    BJ_x_k  = sfft.rfft2(Bx * Jz, workers=2) * dealias
    BJ_y_k  = sfft.rfft2(By * Jz, workers=2) * dealias

    Om_x = sfft.irfft2(1j * kx * Om_k, s=(N, N), workers=2)
    Om_y = sfft.irfft2(1j * ky * Om_k, s=(N, N), workers=2)
    Psi_x = sfft.irfft2(1j * kx * Psi_k, s=(N, N), workers=2)
    Psi_y = sfft.irfft2(1j * ky * Psi_k, s=(N, N), workers=2)
    Jz_x  = sfft.irfft2(1j * kx * Jz_k, s=(N, N), workers=2)
    Jz_y  = sfft.irfft2(1j * ky * Jz_k, s=(N, N), workers=2)

    br_phi_Om_k  = sfft.rfft2(uEx * Om_x + uEy * Om_y, workers=2) * dealias
    br_psi_J_k   = sfft.rfft2(Bx * Jz_x + By * Jz_y, workers=2) * dealias
    br_phi_Psi_k = sfft.rfft2(uEx * Psi_x + uEy * Psi_y, workers=2) * dealias
    br_psi_Om_k  = sfft.rfft2(-(Bx * Om_x + By * Om_y), workers=2) * dealias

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

        sig_uOm_x = sfft.irfft2(G_l * uOm_x_k, s=(N, N), workers=2) - f_uEx * f_Om
        sig_uOm_y = sfft.irfft2(G_l * uOm_y_k, s=(N, N), workers=2) - f_uEy * f_Om
        sig_BJ_x  = sfft.irfft2(G_l * BJ_x_k,  s=(N, N), workers=2) - f_Bx * f_J
        sig_BJ_y  = sfft.irfft2(G_l * BJ_y_k,  s=(N, N), workers=2) - f_By * f_J

        Pi_Ki = f_phi_x * (sig_uOm_x - sig_BJ_x) + f_phi_y * (sig_uOm_y - sig_BJ_y)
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

            Pi_Y = (
                f_Z_x * (-sig_uZ_x / cb2 - sig_BV_x + di * sig_BJ_x)
                + f_Z_y * (-sig_uZ_y / cb2 - sig_BV_y + di * sig_BJ_y)
                + f_V_x * (-sig_uV_x - sig_BZ_x)
                + f_V_y * (-sig_uV_y - sig_BZ_y)
            )

        Pi_B = Pi_B_mhd + Pi_B_hall
        Pi_tot = Pi_Ki + Pi_Y + Pi_B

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
            "Pi_tot_allJ": float(np.mean(Pi_tot * mask_allJ)),
            "Pi_B_allJ": float(np.mean(Pi_B * mask_allJ)),
        })

    return {
        "f_area": f_area,
        "f_area_allJ": float(np.mean(mask_allJ)),
        "diss_J2_rec_frac": diss_J2_rec,
        "diss_hyp_rec_frac": diss_hyp_rec,
        "diss_J2_allJ_frac": diss_J2_allJ,
        "diss_hyp_allJ_frac": diss_hyp_allJ,
        "scales": out_scales,
    }


def compute_khan_increments(D, N, lambda_c, delta_cs_med):
    dx = L_BOX / N
    Bx, By = D["Bx"], D["By"]
    out = {}
    for name, lag in [("lambda_c", lambda_c), ("delta_cs", delta_cs_med)]:
        sh = min(max(int(round(lag / dx)), 1), N // 2)
        dbx = np.abs(np.roll(By, -sh, axis=0) - By)
        dby = np.abs(np.roll(Bx, -sh, axis=1) - Bx)
        vals = np.concatenate([dbx.ravel()[::4], dby.ravel()[::4]])
        out[name] = {
            "lag": float(sh * dx),
            "mean": float(np.mean(vals)),
            "med": float(np.median(vals)),
        }
    return out


def analyze_run(run_dir, do_aluie=True, n_aluie_snaps=8, n_morph_snaps=60, strides=(1, 2, 4)):
    snaps = sorted(glob.glob(f"{run_dir}/snap_*.bin"))
    ts = np.loadtxt(f"{run_dir}/timeseries.csv", delimiter=",", skiprows=1)
    if ts.ndim == 1:
        ts = ts[None, :]
    if not snaps:
        return {"error": "no snapshots"}

    meta0, _ = read_snapshot(snaps[0])
    N = meta0["N"]
    kx, ky, k2, dealias = make_kgrid(N)

    n_snaps = len(snaps)
    aluie_indices = set(np.linspace(0, n_snaps - 1, min(n_aluie_snaps, n_snaps), dtype=int).tolist()) if do_aluie else set()
    morph_indices = set(np.linspace(0, n_snaps - 1, min(n_morph_snaps, n_snaps), dtype=int).tolist()) | aluie_indices

    kmax = N // 3
    k_scales = np.geomspace(1.5, max(kmax / 1.8, 4.0), 16)

    times, b_arr, j_arr, u_arr, lc_arr, lT_arr, n_sad_arr = [], [], [], [], [], [], []
    snaps_saddles = []
    all_morph = []
    aluie_list = []
    khan_list = []

    for idx, sp in enumerate(snaps):
        meta, fields = read_snapshot(sp)
        D = compute_derived_fields(meta, fields, kx, ky, k2, dealias)
        b_rms = float(np.sqrt(np.mean(D["Bx"]**2 + D["By"]**2)))
        u_rms = float(np.sqrt(np.mean(D["uEx"]**2 + D["uEy"]**2)))
        j_rms = float(np.sqrt(np.mean(D["Jz"]**2)))
        EB_k = k2 * (np.abs(D["psi_k"])**2)
        wt = np.where((ky == 0) | (ky == N // 2), 1.0, 2.0) * dealias
        kmag = np.sqrt(np.maximum(k2, 1e-30))
        lam_c = float(np.sum(wt * EB_k / kmag) / max(np.sum(wt * EB_k), 1e-30))
        lam_T = b_rms / max(j_rms, 1e-30)

        do_prof = idx in morph_indices
        saddles, mpts = find_saddles_snapshot(meta, D, b_rms, j_rms, lam_c, do_profiles=do_prof)
        times.append(meta["t"])
        b_arr.append(b_rms); u_arr.append(u_rms); j_arr.append(j_rms)
        lc_arr.append(lam_c); lT_arr.append(lam_T); n_sad_arr.append(len(saddles))
        snaps_saddles.append(saddles)
        if mpts:
            all_morph.extend(mpts)

        if idx in aluie_indices:
            al = compute_aluie_transfer(meta, fields, D, mpts, kx, ky, k2, dealias, k_scales, theta_mask=1.5)
            aluie_list.append(al)
            d_med = float(np.median([p["delta_cs"] for p in mpts])) if mpts else meta["d_e"]
            khan_list.append(compute_khan_increments(D, N, lam_c, d_med))

    b_mean = float(np.mean(b_arr))
    lc_mean = float(np.mean(lc_arr))
    de = meta0["d_e"]

    # Primary topological tracking across cadence strides
    cadence_topo = {}
    for st in strides:
        if len(times) // st < 6:
            continue
        trs, t_sub, dt = link_saddle_tracks(snaps_saddles, times, b_arr, j_arr, u_arr, lc_arr, de, N, stride=st, mode="topo_all")
        cadence_topo[f"stride_{st}"] = evaluate_track_metrics(trs, t_sub, dt, b_mean, lc_mean, debounce_gap=None)

    # Debounced episode sensitivity at stride=1 (and stride=2)
    trs1, t_sub1, dt1 = link_saddle_tracks(snaps_saddles, times, b_arr, j_arr, u_arr, lc_arr, de, N, stride=1, mode="topo_all")
    debounce_04 = evaluate_track_metrics(trs1, t_sub1, dt1, b_mean, lc_mean, debounce_gap=0.04)

    # Threshold sensitivity at stride=1 (topological tracker)
    thresh_sens = {}
    for name, thJ, thE in [
        ("thJ_1.0", 1.0, 1.0),
        ("thJ_2.0", 2.0, 1.0),
        ("thE_0.5", 1.5, 0.5),
        ("thE_2.0", 1.5, 2.0),
    ]:
        trs_s, ts_s, dt_s = link_saddle_tracks(
            snaps_saddles, times, b_arr, j_arr, u_arr, lc_arr, de, N,
            stride=1, mode="topo_all", theta_J=thJ, theta_E=thE
        )
        m_s = evaluate_track_metrics(trs_s, ts_s, dt_s, b_mean, lc_mean, debounce_gap=None)
        thresh_sens[name] = {
            "dpsi_0.05": m_s["flux_cutoffs"]["0.05"]["n_dot"],
            "dpsi_0.10": m_s["flux_cutoffs"]["0.10"]["n_dot"],
            "Tmin_0.04": m_s["Tmin_cutoffs"]["0.04"]["n_dot"],
            "Tmin_0.06": m_s["Tmin_cutoffs"]["0.06"]["n_dot"],
            "alf_0.06":  m_s["alfven_cutoffs"]["0.06"]["n_dot"],
        }

    # Legacy active-only tracker across strides (explicit divergence audit)
    cadence_legacy = {}
    for st in strides:
        if len(times) // st < 6:
            continue
        trs_l, ts_l, dt_l = link_saddle_tracks(snaps_saddles, times, b_arr, j_arr, u_arr, lc_arr, de, N, stride=st, mode="active_only")
        m_l = evaluate_track_metrics(trs_l, ts_l, dt_l, b_mean, lc_mean, debounce_gap=None)
        cadence_legacy[f"stride_{st}"] = {
            "dt": m_l["dt"],
            "minF_2": m_l["minF_2"]["n_dot"],
            "Tmin_0.04": m_l["Tmin_cutoffs"]["0.04"]["n_dot"],
            "Tmin_0.09": m_l["Tmin_cutoffs"]["0.09"]["n_dot"],
            "dpsi_0.05": m_l["flux_cutoffs"]["0.05"]["n_dot"],
        }

    # Morphology summary
    def smed(key):
        vals = [p[key] for p in all_morph if np.isfinite(p[key])]
        return float(np.median(vals)) if vals else float("nan")
    def smean(key):
        vals = [p[key] for p in all_morph if np.isfinite(p[key])]
        return float(np.mean(vals)) if vals else float("nan")

    morphology = {
        "n_samples": len(all_morph),
        "delta_cs_med": smed("delta_cs"),
        "L_cs_med": smed("L_cs"),
        "aspect_med": smed("aspect"),
        "bup_mean": smean("bup"),
        "bup_med": smed("bup"),
        "R_loc_med": smed("R_loc"),
        "R_loc_mean": smean("R_loc"),
        "R_glob_med": smed("R_glob"),
        "chi_ion_med": smed("chi_ion"),
        "chi_ion_mean": smean("chi_ion"),
        "frac_eonly": float(np.mean([p["chi_ion"] < 0.35 for p in all_morph])) if all_morph else float("nan"),
    }

    t0_w, t1_w = times[0], times[-1]
    wmask = (ts[:, 0] >= t0_w - 1e-9) & (ts[:, 0] <= t1_w + 1e-9)
    ts_w = ts[wmask] if np.any(wmask) else ts[-10:]

    area = L_BOX * L_BOX
    n_sad_mean = float(np.mean(n_sad_arr) / area)
    lam_T_mean = float(np.mean(lT_arr))
    n_rice = 1.0 / (2.0 * math.sqrt(3.0) * math.pi * lam_T_mean**2)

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
            "diss_J2_rec_frac": float(np.mean([al["diss_J2_rec_frac"] for al in aluie_list])),
            "diss_hyp_rec_frac": float(np.mean([al["diss_hyp_rec_frac"] for al in aluie_list])),
            "diss_J2_allJ_frac": float(np.mean([al["diss_J2_allJ_frac"] for al in aluie_list])),
            "diss_hyp_allJ_frac": float(np.mean([al["diss_hyp_allJ_frac"] for al in aluie_list])),
            "max_cons_err": float(max(al["scales"][s_i]["cons_err"] for al in aluie_list for s_i in range(len(k_scales)))),
            "scales": agg_scales,
        }

    khan_agg = None
    if khan_list:
        db_lc = float(np.mean([k["lambda_c"]["mean"] for k in khan_list]))
        db_dc = float(np.mean([k["delta_cs"]["mean"] for k in khan_list]))
        bup_m = morphology["bup_mean"]
        khan_agg = {
            "db_T_lc_mean": db_lc,
            "db_T_dcs_mean": db_dc,
            "bup_mean": bup_m,
            "ratio_bup_to_lc": bup_m / max(db_lc, 1e-12),
            "ratio_bup_to_dcs": bup_m / max(db_dc, 1e-12),
        }

    summary = {
        "run_dir": os.path.basename(run_dir),
        "meta": meta0,
        "n_snaps": n_snaps,
        "dt_snap_actual": float((t1_w - t0_w) / max(n_snaps - 1, 1)),
        "t_window": [float(t0_w), float(t1_w)],
        "steady_state": {
            "W_tot": float(np.mean(ts_w[:, 1])),
            "U_mag": float(np.mean(ts_w[:, 2])),
            "b_rms": b_mean,
            "b_rms_std": float(np.std(b_arr)),
            "u_rms": float(np.mean(u_arr)),
            "j_rms": float(np.mean(j_arr)),
            "lambda_c": lc_mean,
            "lambda_c_std": float(np.std(lc_arr)),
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
        "morphology": morphology,
        "tracking_topo": cadence_topo,
        "tracking_debounce_0.04": debounce_04,
        "threshold_sensitivity": thresh_sens,
        "tracking_legacy_active_only": cadence_legacy,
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
    s1 = res["tracking_topo"]["stride_1"]
    ss = res["steady_state"]
    mo = res["morphology"]
    print(
        f"[{os.path.basename(run_dir)}] N={res['meta']['N']} dt={res['dt_snap_actual']:.4f} "
        f"b={ss['b_rms']:.3f} lc={ss['lambda_c']:.3f} "
        f"n_dot(dpsi.05)={s1['flux_cutoffs']['0.05']['n_dot']:.3f} "
        f"n_dot(T.04)={s1['Tmin_cutoffs']['0.04']['n_dot']:.3f} "
        f"R_loc={mo['R_loc_med']:.3f} chi_i={mo['chi_ion_med']:.3f}"
    )
