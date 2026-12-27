"""
Stream-extract compact multi-snapshot 6D subhalo trajectories from the public
FIRE-2 Core & DM-only Rockstar HDF5 catalogs (Flatiron Institute):
  - All 14 FIRE-2 hydro MW/M31 hosts:
      8 isolated: m12b, m12c, m12f, m12i, m12m, m12r, m12w, m12z
      6 paired Local-Group ELVIS: Romeo, Juliet, Romulus, Remus, Thelma, Louise
  - 8 matched DM-only isolated counterparts (m12b, c, f, i, m, r, w, z)
  - 21 snapshots from snap 600 (z=0, t_lb=0) to snap 400 (z=0.437, t_lb=4.60 Gyr)
    at Delta_snap = 10 (Delta_t ~ 0.22-0.25 Gyr), PLUS fine-cadence 41 snapshots
    (Delta_snap = 5, Delta_t ~ 0.11 Gyr) on m12i, m12f, m12b for convergence verification.

Every temporary HDF5 file is deleted immediately after extracting host + top-35
satellites, keeping disk usage minimal and producing compact self-contained outputs:
  submission/PC-000097/data/fire2_hydro_14hosts.npz
  submission/PC-000097/data/fire2_dmo_8hosts.npz
  submission/PC-000097/data/fire2_fine_3hosts.npz
  submission/PC-000097/data/fire2_metadata.json
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")

import json
import time
import urllib.request
import numpy as np
import h5py

BASE_URL = "https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core"
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(os.path.dirname(SCRIPT_DIR), "data")
TMP_DIR = os.path.abspath(".tmp/PC-000097/fire2_dl")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

HYDRO_SIMS = [
    ("m12b_res7100", ["m12b"]),
    ("m12c_res7100", ["m12c"]),
    ("m12f_res7100", ["m12f"]),
    ("m12i_res7100", ["m12i"]),
    ("m12m_res7100", ["m12m"]),
    ("m12r_res7100", ["m12r"]),
    ("m12w_res7100", ["m12w"]),
    ("m12z_res4200", ["m12z"]),
    ("m12_elvis_RomeoJuliet_res3500", ["Romeo", "Juliet"]),
    ("m12_elvis_RomulusRemus_res4000", ["Romulus", "Remus"]),
    ("m12_elvis_ThelmaLouise_res4000", ["Thelma", "Louise"]),
]

DMO_SIMS = [
    ("dm_only/m12b_res7100", ["m12b_dmo"]),
    ("dm_only/m12c_res7100", ["m12c_dmo"]),
    ("dm_only/m12f_res7100", ["m12f_dmo"]),
    ("dm_only/m12i_res7100", ["m12i_dmo"]),
    ("dm_only/m12m_res7100", ["m12m_dmo"]),
    ("dm_only/m12r_res7100", ["m12r_dmo"]),
    ("dm_only/m12w_res7100", ["m12w_dmo"]),
]

SNAPS_21 = [600, 590, 580, 570, 560, 550, 540, 530, 520, 510, 500,
            490, 480, 470, 460, 450, 440, 430, 420, 410, 400]
SNAPS_41 = [600, 595, 590, 585, 580, 575, 570, 565, 560, 555, 550,
            545, 540, 535, 530, 525, 520, 515, 510, 505, 500,
            495, 490, 485, 480, 475, 470, 465, 460, 455, 450,
            445, 440, 435, 430, 425, 420, 415, 410, 405, 400]

KMS_TO_KPC_GYR = 1.0227121650537077


def download_file(url, dest, retries=3):
    for attempt in range(retries):
        try:
            urllib.request.urlretrieve(url, dest)
            if os.path.exists(dest) and os.path.getsize(dest) > 10000:
                return True
        except Exception as e:
            if attempt == retries - 1:
                print(f"  [WARN] Download failed {url}: {e}", flush=True)
            time.sleep(1.0)
    return False


def hubble_kms_kpc(f):
    """Exact H(z) in km/s/kpc from FIRE-2 snapshot cosmology."""
    h = float(f["cosmology:hubble"][()])
    om = float(f["cosmology:omega_matter"][()])
    ol = float(f["cosmology:omega_lambda"][()])
    z = float(f["snapshot:redshift"][()])
    H0 = 100.0 * h / 1000.0  # km/s/kpc
    return H0 * np.sqrt(om * (1.0 + z)**3 + ol)


def find_hosts_z0(f, n_hosts):
    """Identify the 1 (isolated) or 2 (ELVIS LG pair) primary MW/M31 hosts at z=0."""
    mvir = f["mass.vir"][:]
    lowres = f["mass.lowres"][:]
    pos = f["position"][:]
    clean = np.where(lowres == 0)[0]
    order = clean[np.argsort(mvir[clean])[::-1]]
    hosts = [int(order[0])]
    if n_hosts == 2:
        # Second host: most massive clean halo separated by > 400 kpc from host 0
        for idx in order[1:]:
            if np.linalg.norm(pos[idx] - pos[hosts[0]]) > 400.0:
                hosts.append(int(idx))
                break
    return hosts


def track_single_step(f_now, f_prev, idxs_now, host_now_idx, host_prev_idx, root_bounds):
    """
    Track halo indices from snapshot now -> earlier snapshot prev using:
      (1) Depth-first Consistent-Trees z=0 subtree containment [ti_cur+1, ti_root_hi)
      (2) Midpoint gravitational 6D physical phase-space prediction + M_peak continuity
      (3) Controlled 6D + M_peak fallback if a rare Rockstar phantom/tree-swap occurs.
    Returns matched indices (or -1 if lost/unformed) and prediction residuals.
    """
    t_now = float(f_now["snapshot:time"][()])
    t_prev = float(f_prev["snapshot:time"][()])
    dt_gyr = t_now - t_prev
    dt_u = dt_gyr * KMS_TO_KPC_GYR

    a_now = float(f_now["snapshot:scalefactor"][()])
    a_prev = float(f_prev["snapshot:scalefactor"][()])
    H_now = hubble_kms_kpc(f_now)
    H_prev = hubble_kms_kpc(f_prev)

    pos_now_h = f_now["position"][host_now_idx]
    vel_now_h = f_now["velocity"][host_now_idx]
    pos_prev_h = f_prev["position"][host_prev_idx]
    vel_prev_h = f_prev["velocity"][host_prev_idx]

    has_tree = ("tree.index" in f_now) and ("tree.index" in f_prev)
    ti_prev = f_prev["tree.index"][:] if has_tree else None
    r_prev_phys = a_prev * (f_prev["position"][:] - pos_prev_h)
    v_prev_phys = (f_prev["velocity"][:] - vel_prev_h) + H_prev * r_prev_phys
    m_key = "mass.peak" if ("mass.peak" in f_now and "mass.peak" in f_prev) else "mass.vir"
    v_key = "vel.circ.peak" if ("vel.circ.peak" in f_now and "vel.circ.peak" in f_prev) else "vel.circ.max"
    mpk_prev = f_prev[m_key][:]
    vpk_prev = f_prev[v_key][:]
    G_10 = 43009.172706
    M_host_10 = float(f_now["mass.vir"][host_now_idx]) / 1e10
    R_host = max(float(f_now["radius"][host_now_idx]), 50.0)
    rs_host = max(float(f_now["scale.radius"][host_now_idx]), 5.0)
    c_host = R_host / rs_host
    fc_host = np.log(1.0 + c_host) - c_host / (1.0 + c_host)

    matched = []
    dp_list = []
    for idx, (ti_lo, ti_hi) in zip(idxs_now, root_bounds):
        if idx < 0:
            matched.append(-1); dp_list.append(np.nan)
            continue
        r0 = a_now * (f_now["position"][idx] - pos_now_h)
        v0 = (f_now["velocity"][idx] - vel_now_h) + H_now * r0
        mpk0 = float(f_now[m_key][idx])
        vpk0 = float(f_now[v_key][idx])

        # NFW midpoint acceleration prediction (much more accurate than free ballistic!)
        rn = max(float(np.linalg.norm(r0)), 2.0)
        u = rn / rs_host
        m_enc = (M_host_10 / fc_host) * (np.log(1.0 + u) - u / (1.0 + u))
        a0 = -(G_10 * m_enc / (rn**3)) * r0
        r_pred = r0 - v0 * dt_u + 0.5 * a0 * (dt_u**2)
        v_pred = v0 - a0 * dt_u

        # Primary: exact subtree containment (when Consistent-Trees tree.index exists)
        if has_tree:
            ti_cur = int(f_now["tree.index"][idx])
            cand = np.where((ti_prev > ti_cur) & (ti_prev < ti_hi))[0]
            if len(cand) > 0:
                dp = np.linalg.norm(r_prev_phys[cand] - r_pred, axis=1)
                dv = np.linalg.norm(v_prev_phys[cand] - v_pred, axis=1)
                dm = np.abs(np.log10(np.maximum(mpk_prev[cand], 1.0) / max(mpk0, 1.0)))
                sc = (dp / 20.0)**2 + (dv / 60.0)**2 + (dm / 0.20)**2
                bi = int(np.argmin(sc))
                if dp[bi] < 90.0 and dm[bi] < 1.2:
                    matched.append(int(cand[bi])); dp_list.append(float(dp[bi]))
                    continue

        # Fallback: tight 6D + mass/vmax phase-space search
        dp_all = np.linalg.norm(r_prev_phys - r_pred, axis=1)
        near = np.where((dp_all < 70.0) & (mpk_prev > 0.20 * mpk0) & (mpk_prev < 4.0 * mpk0))[0]
        if len(near) > 0:
            dp = dp_all[near]
            dv = np.linalg.norm(v_prev_phys[near] - v_pred, axis=1)
            dm = np.abs(np.log10(np.maximum(mpk_prev[near], 1.0) / max(mpk0, 1.0)))
            dvpk = np.abs(np.log10(np.maximum(vpk_prev[near], 1.0) / max(vpk0, 1.0)))
            sc = (dp / 15.0)**2 + (dv / 50.0)**2 + (dm / 0.20)**2 + (dvpk / 0.12)**2
            bi = int(np.argmin(sc))
            if dp[bi] < 70.0 and dv[bi] < 180.0:
                matched.append(int(near[bi])); dp_list.append(float(dp[bi]))
                continue
        matched.append(-1); dp_list.append(np.nan)
    return matched, dp_list


def extract_simulation(sim_path, host_names, snaps, has_stars=True, n_sat_keep=35):
    """Stream-download snapshots for one simulation, track host(s) & top satellites, delete temp HDF5."""
    t0 = time.time()
    n_hosts = len(host_names)
    n_snaps = len(snaps)
    sim_tag = sim_path.replace("/", "_")
    print(f"\n--- Extracting {sim_path} ({host_names}, {n_snaps} snaps, stars={has_stars}) ---", flush=True)

    # 1. Download snap 600 halo (+ star if hydro)
    h600_path = os.path.join(TMP_DIR, f"{sim_tag}_halo_600.hdf5")
    s600_path = os.path.join(TMP_DIR, f"{sim_tag}_star_600.hdf5")
    url_base = f"{BASE_URL}/{sim_path}/halo/rockstar_dm/catalog_hdf5"
    assert download_file(f"{url_base}/halo_600.hdf5", h600_path), f"Failed {sim_path} halo_600"
    if has_stars:
        assert download_file(f"{url_base}/star_600.hdf5", s600_path), f"Failed {sim_path} star_600"

    f_now = h5py.File(h600_path, "r")
    fs600 = h5py.File(s600_path, "r") if has_stars else None

    host_idxs_now = find_hosts_z0(f_now, n_hosts)
    has_tree600 = "tree.index" in f_now
    ti600_sorted = np.sort(f_now["tree.index"][:]) if has_tree600 else None

    def get_bounds(idxs):
        if not has_tree600:
            return [(0, 0) for _ in idxs]
        bnds = []
        for idx in idxs:
            ti = int(f_now["tree.index"][idx])
            kp = int(np.searchsorted(ti600_sorted, ti, side="right"))
            ti_hi = int(ti600_sorted[kp]) if kp < len(ti600_sorted) else int(1e12)
            bnds.append((ti, ti_hi))
        return bnds

    host_bounds = get_bounds(host_idxs_now)
    pos600 = f_now["position"][:]
    lowres600 = f_now["mass.lowres"][:]
    mstar600 = fs600["star.mass"][:] if has_stars else np.zeros(len(pos600), dtype=np.float32)
    mpk600 = f_now["mass.peak"][:] if "mass.peak" in f_now else f_now["mass.vir"][:]
    vpk600 = f_now["vel.circ.peak"][:] if "vel.circ.peak" in f_now else f_now["vel.circ.max"][:]
    infall600 = f_now["infall.first.snapshot"][:] if "infall.first.snapshot" in f_now else np.full(len(pos600), -1, dtype=np.int32)

    # Select top n_sat_keep satellites per host within 10 < r < 300 kpc (clean lowres==0)
    # For hydro: rank by z=0 star.mass (matching Samuel+2021!) when star.mass > 0, then M_peak
    # Also record a SEPARATE top-20 M_peak ranking index for selection sensitivity!
    host_data = {}
    sat_idxs_now = {}
    sat_bounds = {}
    for h_i, hname in enumerate(host_names):
        hi = host_idxs_now[h_i]
        d = np.linalg.norm(pos600 - pos600[hi], axis=1)
        clean = np.where((d > 15.0) & (d < 300.0) & (lowres600 == 0) & (mpk600 > 1e7))[0]
        # Exclude the other host in ELVIS pairs if somehow inside 300 kpc (never is, ~700-900 kpc)
        clean = np.array([c for c in clean if c not in host_idxs_now], dtype=int)
        if has_stars:
            # Combine top n_sat_keep by star.mass (with star.mass > 0) + any top-15 by M_peak
            has_s = clean[mstar600[clean] > 0]
            ord_star = has_s[np.argsort(mstar600[has_s])[::-1]][:n_sat_keep]
            ord_mpk = clean[np.argsort(mpk600[clean])[::-1]][:20]
            # Keep star-ranked first, then append any extra top-Mpeak halos
            extra = [c for c in ord_mpk if c not in set(ord_star)]
            sel = np.array(list(ord_star) + extra, dtype=int)[:max(n_sat_keep, len(ord_star))]
            n_star_luminous = int(np.sum(mstar600[has_s] >= 1e5))
        else:
            sel = clean[np.argsort(mpk600[clean])[::-1]][:n_sat_keep]
            n_star_luminous = 0

        ns = len(sel)
        sat_idxs_now[hname] = list(sel)
        sat_bounds[hname] = get_bounds(sel)

        # Allocate arrays
        host_data[hname] = {
            "snaps": np.array(snaps, dtype=np.int32),
            "time_gyr": np.full(n_snaps, np.nan),
            "t_lookback_gyr": np.full(n_snaps, np.nan),
            "redshift": np.full(n_snaps, np.nan),
            "scalefactor": np.full(n_snaps, np.nan),
            "host_mvir": np.full(n_snaps, np.nan),
            "host_m200c": np.full(n_snaps, np.nan),
            "host_rvir": np.full(n_snaps, np.nan),
            "host_rs": np.full(n_snaps, np.nan),
            "host_ba": np.full(n_snaps, np.nan),
            "host_ca": np.full(n_snaps, np.nan),
            "host_pos_com": np.full((n_snaps, 3), np.nan),
            "host_vel_pec": np.full((n_snaps, 3), np.nan),
            # Companion host separation for ELVIS pairs
            "pair_sep_phys": np.full(n_snaps, np.nan),
            # Satellite static z=0 properties
            "sat_mstar_z0": mstar600[sel].astype(np.float64),
            "sat_mpeak_z0": mpk600[sel].astype(np.float64),
            "sat_vpeak_z0": vpk600[sel].astype(np.float64),
            "sat_mvir_z0": f_now["mass.vir"][:][sel].astype(np.float64),
            "sat_infall_snap": infall600[sel].astype(np.int32),
            "n_luminous_1e5": n_star_luminous,
            # Satellite time-series (n_snaps, ns, 3) in PHYSICAL host-centric coords!
            "sat_r_phys": np.full((n_snaps, ns, 3), np.nan),
            "sat_v_phys": np.full((n_snaps, ns, 3), np.nan),
            "sat_v_pec_rel": np.full((n_snaps, ns, 3), np.nan),
            "sat_mvir": np.full((n_snaps, ns), np.nan),
            "sat_track_dp": np.full((n_snaps, ns), np.nan),
        }

    if fs600 is not None:
        fs600.close()
        os.remove(s600_path)

    def record_snapshot(k_s, f_s, h_idxs, s_idxs_map, dp_map=None):
        a_s = float(f_s["snapshot:scalefactor"][()])
        z_s = float(f_s["snapshot:redshift"][()])
        t_s = float(f_s["snapshot:time"][()])
        tlb_s = float(f_s["snapshot:time.lookback"][()])
        H_s = hubble_kms_kpc(f_s)
        pos_s = f_s["position"][:]
        vel_s = f_s["velocity"][:]

        for h_i, hname in enumerate(host_names):
            hi = h_idxs[h_i]
            hd = host_data[hname]
            hd["time_gyr"][k_s] = t_s
            hd["t_lookback_gyr"][k_s] = tlb_s
            hd["redshift"][k_s] = z_s
            hd["scalefactor"][k_s] = a_s
            if hi >= 0:
                hd["host_mvir"][k_s] = float(f_s["mass.vir"][hi])
                hd["host_m200c"][k_s] = float(f_s["mass.200c"][hi])
                hd["host_rvir"][k_s] = float(f_s["radius"][hi])
                hd["host_rs"][k_s] = float(f_s["scale.radius"][hi])
                hd["host_ba"][k_s] = float(f_s["axis.b_div.by_a"][hi])
                hd["host_ca"][k_s] = float(f_s["axis.c_div.by_a"][hi])
                hd["host_pos_com"][k_s] = pos_s[hi]
                hd["host_vel_pec"][k_s] = vel_s[hi]
                if n_hosts == 2 and h_idxs[1 - h_i] >= 0:
                    hd["pair_sep_phys"][k_s] = a_s * float(np.linalg.norm(pos_s[hi] - pos_s[h_idxs[1 - h_i]]))

                s_idxs = s_idxs_map[hname]
                for j, si in enumerate(s_idxs):
                    if si >= 0:
                        r_p = a_s * (pos_s[si] - pos_s[hi])
                        v_pec = vel_s[si] - vel_s[hi]
                        hd["sat_r_phys"][k_s, j] = r_p
                        hd["sat_v_pec_rel"][k_s, j] = v_pec
                        hd["sat_v_phys"][k_s, j] = v_pec + H_s * r_p
                        hd["sat_mvir"][k_s, j] = float(f_s["mass.vir"][si])
                        if dp_map is not None:
                            hd["sat_track_dp"][k_s, j] = dp_map[hname][j]

    # Record snap 600
    record_snapshot(0, f_now, host_idxs_now, sat_idxs_now)
    prev_file_path = h600_path

    # Loop backward over remaining snapshots
    for k_s in range(1, n_snaps):
        sn = snaps[k_s]
        hp_path = os.path.join(TMP_DIR, f"{sim_tag}_halo_{sn:03d}.hdf5")
        ok = download_file(f"{url_base}/halo_{sn:03d}.hdf5", hp_path)
        if not ok:
            print(f"  [WARN] Missing snap {sn} for {sim_path}", flush=True)
            continue
        f_prev = h5py.File(hp_path, "r")

        # Track primary host(s) first (via subtree + max mass.vir inside subtree, else comoving proximity)
        has_tree_step = ("tree.index" in f_now) and ("tree.index" in f_prev)
        ti_prev = f_prev["tree.index"][:] if has_tree_step else None
        mv_prev = f_prev["mass.vir"][:]
        pos_prev = f_prev["position"][:]
        new_host_idxs = []
        for h_i in range(n_hosts):
            hi_now = host_idxs_now[h_i]
            best_h = -1
            if has_tree_step:
                ti_cur = int(f_now["tree.index"][hi_now])
                ti_lo, ti_hi = host_bounds[h_i]
                cand = np.where((ti_prev > ti_cur) & (ti_prev < ti_hi))[0]
                if len(cand) > 0:
                    best_h = int(cand[np.argmax(mv_prev[cand])])
            if best_h < 0:
                # Fallback: most massive clean halo near previous comoving position
                d_h = np.linalg.norm(pos_prev - f_now["position"][hi_now], axis=1)
                near_h = np.where((d_h < 600.0) & (f_prev["mass.lowres"][:] == 0))[0]
                best_h = int(near_h[np.argmax(mv_prev[near_h])]) if len(near_h) > 0 else -1
            new_host_idxs.append(best_h)

        # Track satellites for each host
        new_sat_map = {}
        dp_map = {}
        for h_i, hname in enumerate(host_names):
            m_idxs, dps = track_single_step(
                f_now, f_prev, sat_idxs_now[hname],
                host_idxs_now[h_i], new_host_idxs[h_i], sat_bounds[hname]
            )
            new_sat_map[hname] = m_idxs
            dp_map[hname] = dps

        record_snapshot(k_s, f_prev, new_host_idxs, new_sat_map, dp_map)

        # Close and delete older snapshot file (prev_file_path) to keep disk tiny!
        f_now.close()
        if os.path.exists(prev_file_path):
            os.remove(prev_file_path)
        f_now = f_prev
        prev_file_path = hp_path
        host_idxs_now = new_host_idxs
        sat_idxs_now = new_sat_map

    f_now.close()
    if os.path.exists(prev_file_path):
        os.remove(prev_file_path)

    # Print diagnostic summary & physical-velocity kinematics self-test!
    for hname in host_names:
        hd = host_data[hname]
        # Kinematics unit self-test: check |dr_phys/dt - 0.5*(v_phys_k + v_phys_{k+1})| over top-11!
        r_p = hd["sat_r_phys"][:, :11, :]
        v_p = hd["sat_v_phys"][:, :11, :]
        v_pec = hd["sat_v_pec_rel"][:, :11, :]
        dt_arr = (hd["time_gyr"][:-1] - hd["time_gyr"][1:]) * KMS_TO_KPC_GYR
        dr_obs = r_p[:-1] - r_p[1:]
        dr_tot = 0.5 * (v_p[:-1] + v_p[1:]) * dt_arr[:, None, None]
        dr_pec = 0.5 * (v_pec[:-1] + v_pec[1:]) * dt_arr[:, None, None]
        err_tot = float(np.nanmedian(np.linalg.norm(dr_obs - dr_tot, axis=2)))
        err_pec = float(np.nanmedian(np.linalg.norm(dr_obs - dr_pec, axis=2)))
        frac_tracked = float(np.mean(np.isfinite(r_p[:, :, 0])))
        med_dp = float(np.nanmedian(hd["sat_track_dp"][1:, :11]))
        print(f"  {hname:10s}: Mvir(z=0)={hd['host_mvir'][0]:.2e}, c/a={hd['host_ca'][0]:.2f}, "
              f"N(M*>1e5)={hd['n_luminous_1e5']:2d}, tracked_top11={100*frac_tracked:5.1f}%, "
              f"med_dp={med_dp:4.1f} kpc | unit-test err: v_tot={err_tot:4.2f} vs v_pec={err_pec:4.2f} kpc ({time.time()-t0:.1f}s)", flush=True)
    return host_data


def save_bundle(bundle, out_npz):
    flat = {}
    hosts = sorted(bundle.keys())
    flat["__hosts__"] = np.array(hosts)
    for h in hosts:
        for k, v in bundle[h].items():
            flat[f"{h}__{k}"] = np.asarray(v)
    np.savez_compressed(out_npz, **flat)
    print(f"Saved {out_npz} ({os.path.getsize(out_npz)/1e6:.2f} MB)", flush=True)


def main():
    import sys
    force = "--force" in sys.argv
    t_all = time.time()

    hydro_path = os.path.join(DATA_DIR, "fire2_hydro_14hosts.npz")
    if force or not os.path.exists(hydro_path):
        hydro_bundle = {}
        for sim_path, hnames in HYDRO_SIMS:
            res = extract_simulation(sim_path, hnames, SNAPS_21, has_stars=True, n_sat_keep=35)
            hydro_bundle.update(res)
        save_bundle(hydro_bundle, hydro_path)
        hydro_hosts = sorted(hydro_bundle.keys())
    else:
        print(f"Skipping existing {hydro_path} (pass --force to re-extract)", flush=True)
        hydro_hosts = list(np.load(hydro_path)["__hosts__"])

    fine_path = os.path.join(DATA_DIR, "fire2_fine_3hosts.npz")
    if force or not os.path.exists(fine_path):
        fine_bundle = {}
        for sim_path, hnames in [("m12i_res7100", ["m12i"]), ("m12f_res7100", ["m12f"]), ("m12b_res7100", ["m12b"])]:
            res = extract_simulation(sim_path, hnames, SNAPS_41, has_stars=True, n_sat_keep=20)
            fine_bundle.update(res)
        save_bundle(fine_bundle, fine_path)
        fine_hosts = sorted(fine_bundle.keys())
    else:
        print(f"Skipping existing {fine_path} (pass --force to re-extract)", flush=True)
        fine_hosts = list(np.load(fine_path)["__hosts__"])

    dmo_path = os.path.join(DATA_DIR, "fire2_dmo_7hosts.npz")
    if force or not os.path.exists(dmo_path):
        dmo_bundle = {}
        for sim_path, hnames in DMO_SIMS:
            res = extract_simulation(sim_path, hnames, SNAPS_21, has_stars=False, n_sat_keep=35)
            dmo_bundle.update(res)
        save_bundle(dmo_bundle, dmo_path)
        dmo_hosts = sorted(dmo_bundle.keys())
    else:
        print(f"Skipping existing {dmo_path} (pass --force to re-extract)", flush=True)
        dmo_hosts = list(np.load(dmo_path)["__hosts__"])

    meta = {
        "hydro_hosts": [str(h) for h in hydro_hosts],
        "dmo_hosts": [str(h) for h in dmo_hosts],
        "fine_hosts": [str(h) for h in fine_hosts],
        "snaps_21": SNAPS_21,
        "snaps_41": SNAPS_41,
        "total_extract_s": round(time.time() - t_all, 1),
    }
    with open(os.path.join(DATA_DIR, "fire2_metadata.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print(f"\nALL FIRE-2 EXTRACTIONS COMPLETE in {meta['total_extract_s']}s!", flush=True)


if __name__ == "__main__":
    main()
