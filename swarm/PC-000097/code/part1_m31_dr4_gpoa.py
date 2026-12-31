"""
Part 1 of PC-000097: Dec 2026 Gaia DR4 M31 Systemic Proper-Motion Reassessment
of M31's 6D Great Plane of Andromeda (GPoA) + Mock-Observed FIRE-2 Benchmark.

Primary opened data sources:
  - LVDB v1.1.3 (Pace 2025): 42 confirmed M31 dwarfs (8 with HST/VLBA PMs:
    And III, NGC 147, NGC 185 [Ibata+13 GPoA]; And V, VI, VII, IC 10, LGS 3 [off-plane])
  - Ibata et al. (2013, arXiv:1301.0446): 15 GPoA members (13 co-rotating in v_los)
  - Wu, Huang & Zhang (Dec 8, 2026, arXiv:2612.10982): Gaia DR4 quasar-ZPT M31 & M33 PMs
  - Sawala, Hakkinen & Kivekas (Dec 7, 2026, arXiv:2612.07969): Gaia Collaboration DR4 fiducial M31 PM
  - Salomon et al. (2021, quoted in 2612.07969): Gaia DR3 M31 blue-star PM
  - van der Marel et al. (2012, arXiv:1205.6864): HST+satellite M31 PM
  - FIRE-2 Core 14 hydro hosts (6 paired ELVIS + 8 isolated) for matched mock-M31 benchmark.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")

import json
import time
import numpy as np
import pandas as pd

from plane_metrics import (
    K_PM, G_10, icrs_to_gc_6d, gc_to_galactic_lb,
    plane_fit_toi, orbital_poles, pole_dispersion, thinnest_subset_plane,
)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(os.path.dirname(SCRIPT_DIR), "data")
RES_DIR = os.path.join(os.path.dirname(SCRIPT_DIR), "results")
os.makedirs(RES_DIR, exist_ok=True)

# Exact 15 Ibata+2013 GPoA members (verified directly from arXiv:1301.0446)
IBATA13_GPOA_COROT = [
    "andromeda_01", "andromeda_03", "andromeda_09", "andromeda_11",
    "andromeda_12", "andromeda_14", "andromeda_16", "andromeda_17",
    "andromeda_25", "andromeda_26", "cassiopeia_2", "ngc_0147", "ngc_0185",
]
IBATA13_GPOA_COUNTER = ["andromeda_13", "andromeda_27"]
IBATA13_GPOA_ALL = IBATA13_GPOA_COROT + IBATA13_GPOA_COUNTER

# M31 & M33 astrometry (from opened 2612.10982, 2612.07969, 1205.6864)
M31_RA = 10.684708
M31_DEC = 41.268750
M31_VLOS = -301.0
M31_VLOS_ERR = 1.0

M33_ENTRY = {
    "key": "m33_dr4", "name": "M33 (Gaia DR4 Wu+26)", "in_gpoa": False,
    "ra": 23.4621, "dec": 30.6602,
    "distance": 840.0, "distance_em": 20.0, "distance_ep": 20.0,
    "vlos_systemic": -179.2, "vlos_systemic_em": 1.7,
    # Wu, Huang & Zhang (Dec 2026, arXiv:2612.10982 Table 1): All N=1292 Gaia DR4 supergiants
    "pmra": 0.05841, "pmra_em": 0.00251, "pmra_ep": 0.00251,
    "pmdec": 0.01034, "pmdec_em": 0.00239, "pmdec_ep": 0.00239,
    "M_V": -18.87, "ref_proper_motion": "Wu2026_GaiaDR4_2612.10982",
}
M33_VLBA_ENTRY = {
    "key": "m33_vlba", "name": "M33 (VLBA Brunthaler+05)", "in_gpoa": False,
    "ra": 23.4621, "dec": 30.6602,
    "distance": 840.0, "distance_em": 20.0, "distance_ep": 20.0,
    "vlos_systemic": -179.2, "vlos_systemic_em": 1.7,
    # Brunthaler et al. (2005, Science 307, 1440; arXiv:astro-ph/0503058):
    # Heliocentric PM = mu_prop - mu_rot = (+4.7+18.5 +/- hypot(3.2,6.0), -14.1+21.6 +/- hypot(6.4,6.0))
    "pmra": 0.02320, "pmra_em": 0.00680, "pmra_ep": 0.00680,
    "pmdec": 0.00750, "pmdec_em": 0.00877, "pmdec_ep": 0.00877,
    "M_V": -18.87, "ref_proper_motion": "Brunthaler2005_VLBA_0503058",
}

# Four M31 systemic proper motion frames (in mas/yr; converted from muas/yr)
# Note: DR4-fid (Sawala+26 / Gaia Collab 2026) has asymmetric stat+sys errors added in quadrature:
#   mu_alpha* = 19 (+2,+1 / -7,-2) -> +2.24 / -7.28 muas/yr
#   mu_delta  = -68 (+2,+5 / -17,-4) -> +5.39 / -17.46 muas/yr
M31_PM_FRAMES = {
    "HST_vdM12": {
        "label": "HST+sat (van der Marel+12, 1205.6864)",
        "pmra": 0.0343, "pmra_ep": 0.0084, "pmra_em": 0.0084,
        "pmdec": -0.0202, "pmdec_ep": 0.0078, "pmdec_em": 0.0078,
    },
    "GaiaDR3_Salomon21": {
        "label": "Gaia DR3 blue (Salomon+21)",
        "pmra": 0.0459, "pmra_ep": 0.0081, "pmra_em": 0.0081,
        "pmdec": -0.0205, "pmdec_ep": 0.0066, "pmdec_em": 0.0066,
    },
    "GaiaDR4_WHZ26": {
        "label": "Gaia DR4 quasar-ZPT (Wu+26, 2612.10982)",
        "pmra": 0.03657, "pmra_ep": 0.00215, "pmra_em": 0.00215,
        "pmdec": -0.02493, "pmdec_ep": 0.00229, "pmdec_em": 0.00229,
    },
    "GaiaDR4_fid_Sawala26": {
        "label": "Gaia DR4 fiducial (Sawala+26, 2612.07969)",
        "pmra": 0.01900, "pmra_ep": np.hypot(0.002, 0.001), "pmra_em": np.hypot(0.007, 0.002),
        "pmdec": -0.06800, "pmdec_ep": np.hypot(0.002, 0.005), "pmdec_em": np.hypot(0.017, 0.004),
    },
}


def sample_split_normal(rng, med, ep, em, size):
    """Exact two-piece Gaussian matching asymmetric upper (+ep) and lower (-em) 1-sigma bounds."""
    z = rng.normal(0.0, 1.0, size=size)
    return med + np.where(z >= 0.0, z * ep, z * em)


def nfw_vesc_m31(r_kpc, M200_1e12=1.5, c200=10.0):
    """Local escape speed sqrt(2 |Phi_NFW(r)|) in km/s for spherical M31 halo."""
    M200_10 = M200_1e12 * 100.0
    rho_cr = 134.0 * 1e-10
    r200 = (M200_10 / (4.0 * np.pi / 3.0 * 200.0 * rho_cr))**(1.0 / 3.0)
    rs = r200 / c200
    fc = np.log(1.0 + c200) - c200 / (1.0 + c200)
    Ms = M200_10 / fc
    phi = -G_10 * Ms * np.log(1.0 + r_kpc / rs) / np.maximum(r_kpc, 1e-3)
    return np.sqrt(2.0 * np.abs(phi))


def compute_m31_gpoa_normal(df_m31, d_m31=776.2):
    """
    Compute the exact 3D GPoA normal vector from all 15 Ibata+13 GPoA dwarfs in LVDB v1.1.3,
    oriented along the CO-ROTATING angular-momentum sense (North receding, South approaching).
    """
    pos_m31, _ = icrs_to_gc_6d(M31_RA, M31_DEC, d_m31, M31_VLOS, 0.0, 0.0)
    sub = df_m31[df_m31["key"].isin(IBATA13_GPOA_ALL)].copy()
    pos_all, _ = icrs_to_gc_6d(sub["ra"].values, sub["dec"].values, sub["distance"].values,
                               np.zeros(len(sub)), np.zeros(len(sub)), np.zeros(len(sub)))
    rel = pos_all - pos_m31[None, :]
    fit_orig = plane_fit_toi(rel, center_mode="origin", unweighted=True)
    fit_cent = plane_fit_toi(rel, center_mode="centroid", unweighted=True)
    n_hat = fit_orig["normal"].copy()

    # Orient n_hat along the co-rotating LOS angular momentum sense of the 13 co-rotating dwarfs:
    # For each co-rotating member, LOS direction u_los points from Sun -> dwarf, so v_los_rel * u_los
    # gives the LOS component of velocity relative to M31; r x (dv_los * u_los) aligns with the true L_hat!
    sub_co = sub[sub["key"].isin(IBATA13_GPOA_COROT)]
    pos_co, _ = icrs_to_gc_6d(sub_co["ra"].values, sub_co["dec"].values, sub_co["distance"].values,
                              np.zeros(len(sub_co)), np.zeros(len(sub_co)), np.zeros(len(sub_co)))
    u_los_m31 = pos_m31 / np.linalg.norm(pos_m31)
    # Use Galactic-standard-of-rest LOS difference to remove Solar reflex across M31's ~20 deg sky span
    _, vel_m31_0 = icrs_to_gc_6d(M31_RA, M31_DEC, d_m31, M31_VLOS, 0.0, 0.0)
    _, vel_co_0 = icrs_to_gc_6d(sub_co["ra"].values, sub_co["dec"].values, sub_co["distance"].values,
                                sub_co["vlos_systemic"].values, np.zeros(len(sub_co)), np.zeros(len(sub_co)))
    v_gsr_m31 = float(vel_m31_0 @ u_los_m31)
    u_los_co = pos_co / np.linalg.norm(pos_co, axis=1, keepdims=True)
    v_gsr_co = np.sum(vel_co_0 * u_los_co, axis=1)
    dv_los = v_gsr_co - v_gsr_m31
    L_los_sum = np.sum(np.cross(pos_co - pos_m31[None, :], dv_los[:, None] * u_los_co), axis=0)
    if float(L_los_sum @ n_hat) < 0:
        n_hat = -n_hat

    l_n, b_n = gc_to_galactic_lb(n_hat)
    # Edge-on angle as seen from Sun/GC: angle between n_hat and M31 line-of-sight
    incl_los_deg = float(np.rad2deg(np.arccos(np.clip(abs(float(n_hat @ u_los_m31)), 0.0, 1.0))))
    return {
        "n_gpoa_gc": n_hat,
        "l_deg": float(l_n[0]), "b_deg": float(b_n[0]),
        "angle_to_los_deg": incl_los_deg,
        "r_perp_rms_origin_kpc": round(fit_orig["r_perp_rms"], 2),
        "c_over_a_origin": round(fit_orig["c_over_a"], 4),
        "r_perp_rms_centroid_kpc": round(fit_cent["r_perp_rms"], 2),
        "c_over_a_centroid": round(fit_cent["c_over_a"], 4),
        "n_members_found": int(len(sub)),
    }


def analyze_m31_pm_frames(df_m31, d_m31=776.2, d_m31_err=22.0, n_mc=20000, seed=42):
    """
    Propagate full 6D observational errors (M31 PM, distance, vlos + satellite PM, distance, vlos)
    across all 4 M31 systemic PM frames for the 8 LVDB v1.1.3 M31 dwarfs + M33.
    """
    gpoa_info = compute_m31_gpoa_normal(df_m31, d_m31=d_m31)
    n_gpoa = gpoa_info["n_gpoa_gc"]

    pm_df = df_m31[(df_m31["confirmed_galaxy"] == 1) & df_m31["pmra"].notna() & df_m31["pmdec"].notna()].copy()
    pm_df["in_gpoa"] = pm_df["key"].isin(IBATA13_GPOA_ALL)
    # Build ordered list: 3 GPoA dwarfs first, then 5 off-plane dwarfs, then M33
    sat_records = []
    for _, row in pm_df.sort_values(["in_gpoa", "key"], ascending=[False, True]).iterrows():
        sat_records.append({
            "key": str(row["key"]), "name": str(row["name"]), "in_gpoa": bool(row["in_gpoa"]),
            "ra": float(row["ra"]), "dec": float(row["dec"]),
            "distance": float(row["distance"]),
            "distance_em": float(row["distance_em"]) if np.isfinite(row["distance_em"]) else 0.03 * float(row["distance"]),
            "distance_ep": float(row["distance_ep"]) if np.isfinite(row["distance_ep"]) else 0.03 * float(row["distance"]),
            "vlos_systemic": float(row["vlos_systemic"]),
            "vlos_systemic_em": float(row["vlos_systemic_em"]) if np.isfinite(row["vlos_systemic_em"]) else 2.0,
            "pmra": float(row["pmra"]),
            "pmra_em": float(row["pmra_em"]), "pmra_ep": float(row["pmra_ep"]),
            "pmdec": float(row["pmdec"]),
            "pmdec_em": float(row["pmdec_em"]), "pmdec_ep": float(row["pmdec_ep"]),
            "M_V": float(row["M_V"]) if np.isfinite(row["M_V"]) else np.nan,
            "ref_proper_motion": str(row["ref_proper_motion"]),
        })
    sat_records.append(M33_ENTRY)
    sat_records.append(M33_VLBA_ENTRY)
    n_tot = len(sat_records)
    idx_gpoa = [i for i, s in enumerate(sat_records) if s["in_gpoa"]]
    idx_dwarfs8 = [i for i, s in enumerate(sat_records) if not s["key"].startswith("m33")]

    frame_results = {}
    for fname, fspec in M31_PM_FRAMES.items():
        rng = np.random.default_rng(seed)
        # Sample M31 6D state (n_mc,)
        d_m31_s = rng.normal(d_m31, d_m31_err, size=n_mc)
        vl_m31_s = rng.normal(M31_VLOS, M31_VLOS_ERR, size=n_mc)
        pma_m31_s = sample_split_normal(rng, fspec["pmra"], fspec["pmra_ep"], fspec["pmra_em"], n_mc)
        pmd_m31_s = sample_split_normal(rng, fspec["pmdec"], fspec["pmdec_ep"], fspec["pmdec_em"], n_mc)
        pos_m31_mc, vel_m31_mc = icrs_to_gc_6d(
            np.full(n_mc, M31_RA), np.full(n_mc, M31_DEC), d_m31_s, vl_m31_s, pma_m31_s, pmd_m31_s
        )
        # M31 Galactocentric radial and transverse speeds (consistency check against 2612.10982 & 2612.07969!)
        u_m31_gc = pos_m31_mc / np.linalg.norm(pos_m31_mc, axis=1, keepdims=True)
        v_rad_m31 = np.sum(vel_m31_mc * u_m31_gc, axis=1)
        v_tan_m31 = np.linalg.norm(vel_m31_mc - v_rad_m31[:, None] * u_m31_gc, axis=1)

        poles_mc = np.empty((n_mc, n_tot, 3))
        vrel_vec_mc = np.empty((n_mc, n_tot, 3))
        vrel_mc = np.empty((n_mc, n_tot))
        rrel_mc = np.empty((n_mc, n_tot))
        theta_mc = np.empty((n_mc, n_tot))
        bound15_mc = np.empty((n_mc, n_tot), dtype=bool)
        bound20_mc = np.empty((n_mc, n_tot), dtype=bool)
        sat_summary = []

        for i, s in enumerate(sat_records):
            ds = sample_split_normal(rng, s["distance"], s["distance_ep"], s["distance_em"], n_mc)
            vls = rng.normal(s["vlos_systemic"], s["vlos_systemic_em"], size=n_mc)
            pmas = sample_split_normal(rng, s["pmra"], s["pmra_ep"], s["pmra_em"], n_mc)
            pmds = sample_split_normal(rng, s["pmdec"], s["pmdec_ep"], s["pmdec_em"], n_mc)
            p_gc, v_gc = icrs_to_gc_6d(
                np.full(n_mc, s["ra"]), np.full(n_mc, s["dec"]), ds, vls, pmas, pmds
            )
            rp = p_gc - pos_m31_mc
            vp = v_gc - vel_m31_mc
            rmag = np.linalg.norm(rp, axis=1)
            vmag = np.linalg.norm(vp, axis=1)
            Lhat = orbital_poles(rp, vp)
            th = np.rad2deg(np.arccos(np.clip(Lhat @ n_gpoa, -1.0, 1.0)))

            vesc15 = nfw_vesc_m31(rmag, M200_1e12=1.5, c200=10.0)
            vesc20 = nfw_vesc_m31(rmag, M200_1e12=2.0, c200=10.0)
            b15 = vmag < vesc15
            b20 = vmag < vesc20

            poles_mc[:, i, :] = Lhat
            vrel_vec_mc[:, i, :] = vp
            vrel_mc[:, i] = vmag
            rrel_mc[:, i] = rmag
            theta_mc[:, i] = th
            bound15_mc[:, i] = b15
            bound20_mc[:, i] = b20

            # Nominal (zero-error) values
            p_nom, v_nom = icrs_to_gc_6d(s["ra"], s["dec"], s["distance"], s["vlos_systemic"], s["pmra"], s["pmdec"])
            pm31_n, vm31_n = icrs_to_gc_6d(M31_RA, M31_DEC, d_m31, M31_VLOS, fspec["pmra"], fspec["pmdec"])
            L_nom = orbital_poles(p_nom - pm31_n, v_nom - vm31_n)
            th_nom = float(np.rad2deg(np.arccos(np.clip(float(L_nom @ n_gpoa), -1.0, 1.0))))
            v_nom_mag = float(np.linalg.norm(v_nom - vm31_n))
            r_nom_mag = float(np.linalg.norm(p_nom - pm31_n))

            q16, q50, q84 = np.percentile(th, [15.865, 50.0, 84.135])
            vq16, vq50, vq84 = np.percentile(vmag, [15.865, 50.0, 84.135])
            sat_summary.append({
                "key": s["key"], "name": s["name"], "in_gpoa": s["in_gpoa"],
                "r_M31_nom_kpc": round(r_nom_mag, 1),
                "v_M31_nom_kms": round(v_nom_mag, 1),
                "v_M31_med_16_84": [round(float(vq50), 1), round(float(vq16), 1), round(float(vq84), 1)],
                "theta_gpoa_nom_deg": round(th_nom, 1),
                "theta_gpoa_med_16_84": [round(float(q50), 1), round(float(q16), 1), round(float(q84), 1)],
                "P_corot_37deg": round(float(np.mean(th < 36.87)), 4),
                "P_counter_37deg": round(float(np.mean(th > 143.13)), 4),
                "P_inplane_either_37deg": round(float(np.mean((th < 36.87) | (th > 143.13))), 4),
                "P_bound_M1p5": round(float(np.mean(b15)), 4),
                "P_bound_M2p0": round(float(np.mean(b20)), 4),
            })

        # Collective GPoA 3-member and 8-dwarf diagnostics across MC subsample (2000 draws for pole_dispersion speed)
        n_sub = min(2000, n_mc)
        d3_arr = np.empty(n_sub); d8_arr = np.empty(n_sub); d5of8_arr = np.empty(n_sub)
        for m in range(n_sub):
            d3_arr[m], _, _ = pole_dispersion(poles_mc[m, idx_gpoa, :], k=3)
            d8_arr[m], _, _ = pole_dispersion(poles_mc[m, idx_dwarfs8, :], k=8)
            d5of8_arr[m], _, _ = pole_dispersion(poles_mc[m, idx_dwarfs8, :], k=5)

        # Joint probability all 3 GPoA dwarfs co-orbit within 36.87 deg (and <45 deg), and mean bound fraction of 8 dwarfs
        all3_corot_37 = float(np.mean(np.all(theta_mc[:, idx_gpoa] < 36.87, axis=1)))
        all3_corot_45 = float(np.mean(np.all(theta_mc[:, idx_gpoa] < 45.0, axis=1)))
        atleast2_corot_37 = float(np.mean(np.sum(theta_mc[:, idx_gpoa] < 36.87, axis=1) >= 2))
        n_corot_37_of8 = np.sum(theta_mc[:, idx_dwarfs8] < 36.87, axis=1)
        n_bound15_of8 = np.sum(bound15_mc[:, idx_dwarfs8], axis=1)
        n_bound20_of8 = np.sum(bound20_mc[:, idx_dwarfs8], axis=1)
        med_v_8_mc = np.median(vrel_mc[:, idx_dwarfs8], axis=1)
        med_v_8 = float(np.median(med_v_8_mc))
        vrms_8_mc = np.sqrt(np.mean(vrel_mc[:, idx_dwarfs8]**2, axis=1))
        bulk_v3d_8_mc = np.linalg.norm(np.mean(vrel_vec_mc[:, idx_dwarfs8, :], axis=1), axis=1)

        # Mass-dependent binding scan over the published M31 M200 range (1.0 - 3.5e12 Msun, c=10)
        # Note: for NFW c200=10 and Delta_vir=102.4 (Bryan & Norman 1998), M200/Mvir = 0.867,
        # so Patel & Mandel (2023, arXiv:2211.15928) Mvir = 2.85-3.02e12 Msun corresponds to M200 ~ 2.5-2.6e12 (upper 1sigma ~ 3.7e12).
        idx_m33_dr4 = [i for i, s in enumerate(sat_records) if s["key"] == "m33_dr4"][0]
        idx_m33_vlba = [i for i, s in enumerate(sat_records) if s["key"] == "m33_vlba"][0]
        mass_scan_c10 = {}
        for m_val in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5]:
            ve_m = nfw_vesc_m31(rrel_mc, M200_1e12=m_val, c200=10.0)
            b_m = vrel_mc < ve_m
            nb_m = np.sum(b_m[:, idx_dwarfs8], axis=1)
            mass_scan_c10[f"M200_{m_val:.1f}e12"] = {
                "M200_1e12": m_val,
                "mean_N_bound_of8": round(float(np.mean(nb_m)), 2),
                "P_all8_bound": round(float(np.mean(nb_m == 8)), 4),
                "P_M33_DR4_bound": round(float(np.mean(b_m[:, idx_m33_dr4])), 4),
                "P_M33_VLBA_bound": round(float(np.mean(b_m[:, idx_m33_vlba])), 4),
            }
        # Concentration sensitivity (c200 = 7, 10, 12) at M200 = 1.5 and 3.0e12 Msun
        conc_sens = {}
        for c_val in [7.0, 10.0, 12.0]:
            ve15_c = nfw_vesc_m31(rrel_mc[:n_sub, idx_dwarfs8], M200_1e12=1.5, c200=c_val)
            ve30_c = nfw_vesc_m31(rrel_mc[:n_sub, idx_dwarfs8], M200_1e12=3.0, c200=c_val)
            conc_sens[f"c200_{int(c_val)}"] = {
                "mean_N_bound_M1p5": round(float(np.mean(np.sum(vrel_mc[:n_sub, idx_dwarfs8] < ve15_c, axis=1))), 2),
                "mean_N_bound_M3p0": round(float(np.mean(np.sum(vrel_mc[:n_sub, idx_dwarfs8] < ve30_c, axis=1))), 2),
            }

        # Noise-free nominal 8-dwarf bulk velocity decomposed into M31 (East, North, LOS) sky axes
        # (checks directly for vector-norm noise bias in bulk_v3d_8dwarfs_kms)
        pm31_nom, vm31_nom = icrs_to_gc_6d(M31_RA, M31_DEC, d_m31, M31_VLOS, fspec["pmra"], fspec["pmdec"])
        dv8_nom = []
        for idx_s in idx_dwarfs8:
            s = sat_records[idx_s]
            _, v_s_nom = icrs_to_gc_6d(s["ra"], s["dec"], s["distance"], s["vlos_systemic"], s["pmra"], s["pmdec"])
            dv8_nom.append(v_s_nom - vm31_nom)
        dv8_nom = np.array(dv8_nom)
        m_dv8_nom = np.mean(dv8_nom, axis=0)
        from plane_metrics import R_ICRS_TO_GC
        ra0_r, dec0_r = np.deg2rad(M31_RA), np.deg2rad(M31_DEC)
        r_gc_m31 = R_ICRS_TO_GC @ np.array([np.cos(dec0_r)*np.cos(ra0_r), np.cos(dec0_r)*np.sin(ra0_r), np.sin(dec0_r)])
        era_gc_m31 = R_ICRS_TO_GC @ np.array([-np.sin(ra0_r), np.cos(ra0_r), 0.0])
        edec_gc_m31 = R_ICRS_TO_GC @ np.array([-np.sin(dec0_r)*np.cos(ra0_r), -np.sin(dec0_r)*np.sin(ra0_r), np.cos(dec0_r)])
        nom_v8_med = round(float(np.median(np.linalg.norm(dv8_nom, axis=1))), 1)
        nom_bulk3d = round(float(np.linalg.norm(m_dv8_nom)), 1)
        nom_bulk_ENL = [round(float(m_dv8_nom @ era_gc_m31), 1), round(float(m_dv8_nom @ edec_gc_m31), 1), round(float(m_dv8_nom @ r_gc_m31), 1)]

        # Minimum M31 NFW halo mass (c=10) required to bind 7/8 and 7.5/8 independent HST/VLBA dwarfs (mean over MC)
        m_grid = np.linspace(0.5, 8.0, 151)
        b_grid = np.empty((len(m_grid), n_sub))
        for im, mval in enumerate(m_grid):
            ve = nfw_vesc_m31(rrel_mc[:n_sub, idx_dwarfs8], M200_1e12=mval, c200=10.0)
            b_grid[im] = np.sum(vrel_mc[:n_sub, idx_dwarfs8] < ve, axis=1)
        mean_b_grid = np.mean(b_grid, axis=1)
        w7 = np.where(mean_b_grid >= 7.0)[0]
        w75 = np.where(mean_b_grid >= 7.5)[0]
        m_req_7 = round(float(m_grid[w7[0]]), 2) if len(w7) > 0 else ">8.0"
        m_req_75 = round(float(m_grid[w75[0]]), 2) if len(w75) > 0 else ">8.0"

        def med_iqr(arr):
            a, b, c = np.percentile(arr, [15.865, 50.0, 84.135])
            return [round(float(b), 2), round(float(a), 2), round(float(c), 2)]

        frame_results[fname] = {
            "label": fspec["label"],
            "M31_v_rad_gc_kms": med_iqr(v_rad_m31),
            "M31_v_tan_gc_kms": med_iqr(v_tan_m31),
            "satellites": sat_summary,
            "collective": {
                "Delta_sph_3GPoA_deg": med_iqr(d3_arr),
                "Delta_sph_8dwarfs_deg": med_iqr(d8_arr),
                "Delta_sph_5of8_deg": med_iqr(d5of8_arr),
                "P_all3_GPoA_corot_37deg": round(all3_corot_37, 4),
                "P_all3_GPoA_corot_45deg": round(all3_corot_45, 4),
                "P_ge2_GPoA_corot_37deg": round(atleast2_corot_37, 4),
                "mean_N_corot37_of8": round(float(np.mean(n_corot_37_of8)), 2),
                "median_v_M31_8dwarfs_kms": round(med_v_8, 1),
                "median_v_M31_8dwarfs_nom_kms": nom_v8_med,
                "median_v_M31_8dwarfs_med_16_84_kms": med_iqr(med_v_8_mc),
                "v_rms_8dwarfs_kms": med_iqr(vrms_8_mc),
                "bulk_v3d_8dwarfs_kms": med_iqr(bulk_v3d_8_mc),
                "bulk_v3d_8dwarfs_nom_kms": nom_bulk3d,
                "bulk_v3d_8dwarfs_nom_East_North_LOS_kms": nom_bulk_ENL,
                "mean_N_bound_M1p5_of8": round(float(np.mean(n_bound15_of8)), 2),
                "mean_N_bound_M2p0_of8": round(float(np.mean(n_bound20_of8)), 2),
                "M200_req_mean7of8_bound_1e12": m_req_7,
                "M200_req_mean7p5of8_bound_1e12": m_req_75,
                "P_all8_bound_M1p5": round(float(np.mean(n_bound15_of8 == 8)), 4),
                "P_all8_bound_M2p0": round(float(np.mean(n_bound20_of8 == 8)), 4),
                "mass_scan_c10": mass_scan_c10,
                "concentration_sensitivity": conc_sens,
            },
        }
    return {
        "d_m31_kpc": d_m31, "d_m31_err_kpc": d_m31_err, "n_mc": n_mc,
        "gpoa_spatial": {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in gpoa_info.items()},
        "frames": frame_results,
    }


def benchmark_fire2_mock_m31(fire2_npz_path, seed=101):
    """
    Benchmark M31's 6D GPoA (3 on-plane + 5 off-plane PM dwarfs) against identically
    mock-observed FIRE-2 hydro hosts (6 paired ELVIS LG hosts + 8 isolated hosts):
      - Select top N=27 luminous satellites (or all available >=15) in 30-300 kpc
      - Find thinnest 15-member Ibata+13 spatial plane through host center
      - Measure TRUE 3D GPoA properties (r_perp, c/a, LOS co-rotation fraction, 3D orbital-pole alignment)
      - Mock-observe 3 on-plane + 5 off-plane satellites at d_M31=776 kpc with exact LVDB v1.1.3
        PM errors (sig_pm ~ 14 muas/yr for GPoA 3, ~16 muas/yr for off-plane 5) + distance errors (2.5%)
        under both DR4-WHZ26 (2.2 muas/yr M31 PM err) and DR3-Salomon21 (7.4 muas/yr) errors!
    """
    if not os.path.exists(fire2_npz_path):
        return None
    z = np.load(fire2_npz_path, allow_pickle=True)
    hosts = list(z["__hosts__"])
    rng = np.random.default_rng(seed)

    # Exact empirical LVDB v1.1.3 satellite PM error medians (mas/yr):
    # GPoA 3: And III (0.0125), NGC 147 (0.0145), NGC 185 (0.0144) -> mean 0.0138 mas/yr
    # Off-plane 5: And V (0.020), And VI (0.012), And VII (0.035), IC 10 (0.008), LGS 3 (0.010)
    err_pm_gpoa = np.array([0.0125, 0.0145, 0.0144])
    err_pm_off  = np.array([0.0203, 0.0118, 0.0352, 0.0080, 0.0100])
    d_m31 = 776.2

    host_rows = []
    all_true_d3 = []; all_obs_whz_d3 = []; all_obs_dr3_d3 = []
    all_true_p37 = []; all_obs_whz_p37 = []; all_obs_dr3_p37 = []
    all_obs_fidbias_p37 = []  # Injecting the (-17.6, -43.1) muas/yr DR4-fid offset!
    # Empirical 8-satellite (3 on-plane + 5 off-plane) halo energetics & bulk speed scaled across M200 = 1.0..3.5e12 Msun
    mass_grid = [1.0, 1.5, 2.0, 2.5, 3.0, 3.5]
    mock8_medv = {m: [] for m in mass_grid}
    mock8_bulk = {m: [] for m in mass_grid}
    mock8_nbnd = {m: [] for m in mass_grid}
    mock8_medv_m200c = {m: [] for m in mass_grid}
    mock8_bulk_m200c = {m: [] for m in mass_grid}
    mock8_nbnd_m200c = {m: [] for m in mass_grid}
    mock8_hosts = []

    for h in hosts:
        r0 = z[f"{h}__sat_r_phys"][0]  # (ns, 3)
        v0 = z[f"{h}__sat_v_phys"][0]
        mvir_h = float(z[f"{h}__host_mvir"][0])
        m200c_h = float(z[f"{h}__host_m200c"][0])
        mstar = z[f"{h}__sat_mstar_z0"]
        rmag = np.linalg.norm(r0, axis=1)
        ok = np.isfinite(rmag) & (rmag >= 30.0) & (rmag <= 300.0)
        idx = np.where(ok)[0]
        # Prefer luminous satellites sorted by star.mass, taking up to 27 (PAndAS N=27)
        if len(idx) < 15:
            continue
        idx = idx[:min(27, len(idx))]
        rp = r0[idx]; vp = v0[idx]
        # Self-similar virial velocity/radius scaling across M = 1.0..3.5e12 Msun (both Mvir-matched and M200c-matched)
        sc_by_m = {m: (m * 1e12 / max(mvir_h, 1e11))**(1.0 / 3.0) for m in mass_grid}
        sc_by_m200c = {m: (m * 1e12 / max(m200c_h, 1e11))**(1.0 / 3.0) for m in mass_grid}
        fit15, sel15 = thinnest_subset_plane(rp, k=15)
        n_pl = fit15["normal"]
        # Orient n_pl along majority orbital-pole direction of the 15 plane members
        L15 = orbital_poles(rp[sel15], vp[sel15])
        dots15 = L15 @ n_pl
        if np.sum(dots15 > 0) < np.sum(dots15 < 0):
            n_pl = -n_pl
            dots15 = -dots15
        th15 = np.rad2deg(np.arccos(np.clip(dots15, -1.0, 1.0)))
        n_corot_37 = int(np.sum(th15 < 36.87))
        n_corot_90 = int(np.sum(th15 < 90.0))

        # Mock-observe 40 random (3 on-plane + 5 off-plane) draws per host with edge-on viewing direction (perp to n_pl)
        off_idx = np.array([k for k in range(len(idx)) if k not in set(sel15)])
        if len(off_idx) < 5:
            off_idx = np.arange(len(idx))
        # Build orthonormal observer basis: u_los perp to n_pl (edge-on like GPoA!), e1 = n_pl, e2 = u_los x n_pl
        tmp = np.array([1.0, 0.0, 0.0]) if abs(n_pl[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        u_los = np.cross(n_pl, tmp); u_los /= np.linalg.norm(u_los)
        e_sky1 = n_pl.copy()
        e_sky2 = np.cross(u_los, e_sky1)

        t_d3_h = []; whz_d3_h = []; dr3_d3_h = []
        t_cor3 = 0; whz_cor3 = 0; dr3_cor3 = 0; fid_cor3 = 0
        n_trials = 60
        for _ in range(n_trials):
            s3 = rng.choice(sel15, size=3, replace=False)
            # True poles of the 3 on-plane satellites
            r3 = rp[s3]; v3 = vp[s3]
            L3_t = orbital_poles(r3, v3)
            d3_t, _, _ = pole_dispersion(L3_t, k=3)
            th3_t = np.rad2deg(np.arccos(np.clip(L3_t @ n_pl, -1.0, 1.0)))
            t_d3_h.append(d3_t)
            if np.all(th3_t < 36.87): t_cor3 += 1

            # Observational perturbation: 2.5% radial distance scatter along u_los + sat PM errors + M31 systemic PM err
            for mode, sig_m31_pm, bias_vec_kms, acc_d3, acc_c in [
                ("whz", 0.0022, np.zeros(2), whz_d3_h, None),
                ("dr3", 0.0074, np.zeros(2), dr3_d3_h, None),
                ("fid_bias", 0.0080, np.array([65.0, 160.0]), None, None),
            ]:
                # Distance error along LOS: 2.5% of 776 kpc ~ 19.4 kpc
                dr_los = rng.normal(0.0, 0.025 * d_m31, size=3)
                r3_obs = r3 + dr_los[:, None] * u_los[None, :]
                # Velocity errors in the two sky-plane directions (km/s = K_PM * d_m31 * mas/yr)
                sig_v_sat = K_PM * d_m31 * err_pm_gpoa
                sig_v_m31 = K_PM * d_m31 * sig_m31_pm
                dv_m31 = rng.normal(0.0, sig_v_m31, size=2) + bias_vec_kms
                dv1 = rng.normal(0.0, sig_v_sat) + dv_m31[0]
                dv2 = rng.normal(0.0, sig_v_sat) + dv_m31[1]
                dv_los = rng.normal(0.0, 1.5, size=3)
                v3_obs = v3 + dv1[:, None] * e_sky1[None, :] + dv2[:, None] * e_sky2[None, :] + dv_los[:, None] * u_los[None, :]
                L3_o = orbital_poles(r3_obs, v3_obs)
                th3_o = np.rad2deg(np.arccos(np.clip(L3_o @ n_pl, -1.0, 1.0)))
                if mode == "whz":
                    d3_o, _, _ = pole_dispersion(L3_o, k=3)
                    whz_d3_h.append(d3_o)
                    if np.all(th3_o < 36.87): whz_cor3 += 1
                elif mode == "dr3":
                    d3_o, _, _ = pole_dispersion(L3_o, k=3)
                    dr3_d3_h.append(d3_o)
                    if np.all(th3_o < 36.87): dr3_cor3 += 1
                else:
                    if np.all(th3_o < 36.87): fid_cor3 += 1

            # Mock-observe 8 satellites (3 on-plane + 5 off-plane) with exact LVDB HST+VLBA PM + WHZ26 M31 errors
            s5 = rng.choice(off_idx, size=min(5, len(off_idx)), replace=(len(off_idx) < 5))
            s8 = np.concatenate([s3, s5])
            err8 = np.concatenate([err_pm_gpoa, err_pm_off])
            sig_v8 = K_PM * d_m31 * err8
            dv_m31_w = rng.normal(0.0, K_PM * d_m31 * 0.0022, size=2)
            dv8_1 = rng.normal(0.0, sig_v8) + dv_m31_w[0]
            dv8_2 = rng.normal(0.0, sig_v8) + dv_m31_w[1]
            dv8_l = rng.normal(0.0, 1.5, size=8)
            dv8_vec = dv8_1[:, None] * e_sky1[None, :] + dv8_2[:, None] * e_sky2[None, :] + dv8_l[:, None] * u_los[None, :]
            mock8_hosts.append(str(h))
            for m_val in mass_grid:
                sc_m = sc_by_m[m_val]
                r8s = rp[s8] * sc_m
                v8s = vp[s8] * sc_m + dv8_vec
                rm8 = np.linalg.norm(r8s, axis=1); vm8 = np.linalg.norm(v8s, axis=1)
                mock8_medv[m_val].append(float(np.median(vm8)))
                mock8_bulk[m_val].append(float(np.linalg.norm(np.mean(v8s, axis=0))))
                ve8 = nfw_vesc_m31(rm8, M200_1e12=m_val, c200=10.0)
                mock8_nbnd[m_val].append(int(np.sum(vm8 < ve8)))
                # M200c-matched self-similar rescaling (matching FIRE-2 host M200c directly to M200)
                sc_200 = sc_by_m200c[m_val]
                r8s2 = rp[s8] * sc_200
                v8s2 = vp[s8] * sc_200 + dv8_vec
                rm82 = np.linalg.norm(r8s2, axis=1); vm82 = np.linalg.norm(v8s2, axis=1)
                mock8_medv_m200c[m_val].append(float(np.median(vm82)))
                mock8_bulk_m200c[m_val].append(float(np.linalg.norm(np.mean(v8s2, axis=0))))
                ve82 = nfw_vesc_m31(rm82, M200_1e12=m_val, c200=10.0)
                mock8_nbnd_m200c[m_val].append(int(np.sum(vm82 < ve82)))

        all_true_d3.extend(t_d3_h); all_obs_whz_d3.extend(whz_d3_h); all_obs_dr3_d3.extend(dr3_d3_h)
        all_true_p37.append(t_cor3 / n_trials); all_obs_whz_p37.append(whz_cor3 / n_trials)
        all_obs_dr3_p37.append(dr3_cor3 / n_trials); all_obs_fidbias_p37.append(fid_cor3 / n_trials)

        is_elvis = h in ("Romeo", "Juliet", "Romulus", "Remus", "Thelma", "Louise")
        host_rows.append({
            "host": h, "paired_LG": is_elvis, "n_sats_used": int(len(idx)),
            "r_perp_15_kpc": round(fit15["r_perp_rms"], 2),
            "c_over_a_15": round(fit15["c_over_a"], 4),
            "n_corot_90_of15": n_corot_90,
            "n_corot_37_of15": n_corot_37,
            "med_Delta3_true_deg": round(float(np.median(t_d3_h)), 1),
            "med_Delta3_obs_WHZ26_deg": round(float(np.median(whz_d3_h)), 1),
            "med_Delta3_obs_DR3_deg": round(float(np.median(dr3_d3_h)), 1),
            "P_all3_corot_true": round(t_cor3 / n_trials, 3),
            "P_all3_corot_obs_WHZ26": round(whz_cor3 / n_trials, 3),
            "P_all3_corot_obs_DR4fid_bias": round(fid_cor3 / n_trials, 3),
        })

    mock8_hosts_arr = np.array(mock8_hosts)
    n_tot_draws = len(mock8_hosts)
    uniq_hosts = [r["host"] for r in host_rows]
    rng_boot = np.random.default_rng(seed + 500)
    mass_dependent_mock8 = {}
    for m_val in mass_grid:
        va = np.array(mock8_medv[m_val])
        ba = np.array(mock8_bulk[m_val])
        nba = np.array(mock8_nbnd[m_val])
        hit_v = va >= 291.7
        hit_b = ba >= 241.0
        hit_nb5 = nba <= 5
        hit_nb6 = nba <= 6
        hit_nb7 = nba <= 7
        # 14-host cluster bootstrap (resampling independent hosts with replacement, preserving within-host correlation)
        per_host_v = np.array([np.mean(hit_v[mock8_hosts_arr == uh]) for uh in uniq_hosts])
        boot_v = np.mean(rng_boot.choice(per_host_v, size=(10000, len(uniq_hosts)), replace=True), axis=1)
        ci_v = [round(float(x), 4) for x in np.percentile(boot_v, [2.5, 97.5])]
        mass_dependent_mock8[f"M200_{m_val:.1f}e12"] = {
            "M200_1e12": m_val,
            "n_draws_correlated": n_tot_draws,
            "n_hosts_independent": len(host_rows),
            "v8_med_p50_p95_p99": [round(float(x), 1) for x in np.percentile(va, [50, 95, 99])],
            "v8_med_max": round(float(np.max(va)), 1),
            "n_draws_v8_ge_291p7": int(np.sum(hit_v)),
            "frac_draws_v8_ge_291p7": round(float(np.mean(hit_v)), 4),
            "cluster_boot95_frac_v8_ge_291p7": ci_v,
            "host_frac_range_v8_ge_291p7": [round(float(np.min(per_host_v)), 4), round(float(np.max(per_host_v)), 4)],
            "n_hosts_v8_ge_291p7": int(len(set(mock8_hosts_arr[hit_v]))),
            "hosts_v8_ge_291p7": sorted(set(str(x) for x in mock8_hosts_arr[hit_v])),
            "bulk3d_p50_p95_p99": [round(float(x), 1) for x in np.percentile(ba, [50, 95, 99])],
            "bulk3d_max": round(float(np.max(ba)), 1),
            "n_draws_bulk3d_ge_241p0": int(np.sum(hit_b)),
            "frac_draws_bulk3d_ge_241p0": round(float(np.mean(hit_b)), 4),
            "n_hosts_bulk3d_ge_241p0": int(len(set(mock8_hosts_arr[hit_b]))),
            "mean_Nbound": round(float(np.mean(nba)), 2),
            "n_draws_Nbound_le_5": int(np.sum(hit_nb5)),
            "frac_draws_Nbound_le_5": round(float(np.mean(hit_nb5)), 4),
            "n_hosts_Nbound_le_5": int(len(set(mock8_hosts_arr[hit_nb5]))),
            "n_draws_Nbound_le_6": int(np.sum(hit_nb6)),
            "frac_draws_Nbound_le_6": round(float(np.mean(hit_nb6)), 4),
            "n_hosts_Nbound_le_6": int(len(set(mock8_hosts_arr[hit_nb6]))),
            "n_draws_Nbound_le_7": int(np.sum(hit_nb7)),
            "frac_draws_Nbound_le_7": round(float(np.mean(hit_nb7)), 4),
        }

    mass_dependent_mock8_m200c = {}
    for m_val in mass_grid:
        va = np.array(mock8_medv_m200c[m_val])
        ba = np.array(mock8_bulk_m200c[m_val])
        nba = np.array(mock8_nbnd_m200c[m_val])
        hit_v = va >= 291.7
        hit_b = ba >= 241.0
        mass_dependent_mock8_m200c[f"M200_{m_val:.1f}e12"] = {
            "M200_1e12": m_val,
            "v8_med_p50_p95_p99": [round(float(x), 1) for x in np.percentile(va, [50, 95, 99])],
            "n_draws_v8_ge_291p7": int(np.sum(hit_v)),
            "frac_draws_v8_ge_291p7": round(float(np.mean(hit_v)), 4),
            "n_hosts_v8_ge_291p7": int(len(set(mock8_hosts_arr[hit_v]))),
            "bulk3d_p99": round(float(np.percentile(ba, 99)), 1),
            "bulk3d_max": round(float(np.max(ba)), 1),
            "n_draws_bulk3d_ge_241p0": int(np.sum(hit_b)),
            "mean_Nbound": round(float(np.mean(nba)), 2),
        }

    # Sensitivity check: propagate DR4_fid's own larger asymmetric M31 PM uncertainty into the mock null
    # (and verify within-host stability at n_trials=200 => 2800 correlated draws across the 14 hosts)
    rng_s = np.random.default_rng(seed + 1000)
    fspec_fid = M31_PM_FRAMES["GaiaDR4_fid_Sawala26"]
    dr4fid_err_sens = {}
    for mode_s, n_tr_s in [("whz_m31err_2800", 200), ("dr4fid_m31err_2800", 200)]:
        mv_s = {m: [] for m in [1.5, 2.0, 2.5, 3.0]}
        mb_s = {m: [] for m in [1.5, 2.0, 2.5, 3.0]}
        mh_s = []
        for h in hosts:
            r0 = z[f"{h}__sat_r_phys"][0]; v0 = z[f"{h}__sat_v_phys"][0]
            mvir_h = float(z[f"{h}__host_mvir"][0])
            rmag = np.linalg.norm(r0, axis=1)
            idx = np.where(np.isfinite(rmag) & (rmag >= 30.0) & (rmag <= 300.0))[0]
            if len(idx) < 15:
                continue
            idx = idx[:min(27, len(idx))]
            rp = r0[idx]; vp = v0[idx]
            fit15, sel15 = thinnest_subset_plane(rp, k=15)
            n_pl = fit15["normal"]
            off_idx = np.array([k for k in range(len(idx)) if k not in set(sel15)])
            if len(off_idx) < 5:
                off_idx = np.arange(len(idx))
            tmp = np.array([1.0, 0.0, 0.0]) if abs(n_pl[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
            u_los = np.cross(n_pl, tmp); u_los /= np.linalg.norm(u_los)
            e_sky1 = n_pl.copy(); e_sky2 = np.cross(u_los, e_sky1)
            err8 = np.concatenate([err_pm_gpoa, err_pm_off])
            sig_v8 = K_PM * d_m31 * err8
            for _ in range(n_tr_s):
                s3 = rng_s.choice(sel15, size=3, replace=False)
                s5 = rng_s.choice(off_idx, size=min(5, len(off_idx)), replace=(len(off_idx) < 5))
                s8 = np.concatenate([s3, s5])
                if mode_s.startswith("whz"):
                    dv_m31_s = rng_s.normal(0.0, K_PM * d_m31 * 0.0022, size=2)
                else:
                    dv_m31_s = np.array([
                        K_PM * d_m31 * sample_split_normal(rng_s, 0.0, fspec_fid["pmra_ep"], fspec_fid["pmra_em"], 1)[0],
                        K_PM * d_m31 * sample_split_normal(rng_s, 0.0, fspec_fid["pmdec_ep"], fspec_fid["pmdec_em"], 1)[0],
                    ])
                dv8_1 = rng_s.normal(0.0, sig_v8) + dv_m31_s[0]
                dv8_2 = rng_s.normal(0.0, sig_v8) + dv_m31_s[1]
                dv8_l = rng_s.normal(0.0, 1.5, size=8)
                dv8_vec = dv8_1[:, None] * e_sky1[None, :] + dv8_2[:, None] * e_sky2[None, :] + dv8_l[:, None] * u_los[None, :]
                mh_s.append(str(h))
                for m_val in [1.5, 2.0, 2.5, 3.0]:
                    sc_m = (m_val * 1e12 / max(mvir_h, 1e11))**(1.0 / 3.0)
                    v8s = vp[s8] * sc_m + dv8_vec
                    mv_s[m_val].append(float(np.median(np.linalg.norm(v8s, axis=1))))
                    mb_s[m_val].append(float(np.linalg.norm(np.mean(v8s, axis=0))))
        mh_arr = np.array(mh_s)
        dr4fid_err_sens[mode_s] = {
            f"M200_{m_val:.1f}e12": {
                "frac_draws_v8_ge_291p7": round(float(np.mean(np.array(mv_s[m_val]) >= 291.7)), 4),
                "n_hosts_v8_ge_291p7": int(len(set(mh_arr[np.array(mv_s[m_val]) >= 291.7]))),
                "bulk3d_p99": round(float(np.percentile(mb_s[m_val], 99)), 1),
                "frac_draws_bulk3d_ge_241p0": round(float(np.mean(np.array(mb_s[m_val]) >= 241.0)), 4),
                "n_hosts_bulk3d_ge_241p0": int(len(set(mh_arr[np.array(mb_s[m_val]) >= 241.0]))),
            }
            for m_val in [1.5, 2.0, 2.5, 3.0]
        }

    # Radially-matched sensitivity check (selecting 8 scaled satellites matched to M31's observed 85-292 kpc radii, r_med=192 kpc)
    rng_rm = np.random.default_rng(seed + 2000)
    r_obs8 = np.array([85.1, 106.4, 108.9, 154.9, 229.9, 246.6, 281.4, 292.0])
    err8_all = np.concatenate([err_pm_gpoa, err_pm_off])
    sig_v8_all = K_PM * d_m31 * err8_all
    rm_v = {m: [] for m in [1.5, 2.0, 2.5, 3.0]}
    rm_b = {m: [] for m in [1.5, 2.0, 2.5, 3.0]}
    rm_h = {m: [] for m in [1.5, 2.0, 2.5, 3.0]}
    for h in hosts:
        r0 = z[f"{h}__sat_r_phys"][0]; v0 = z[f"{h}__sat_v_phys"][0]
        mvir_h = float(z[f"{h}__host_mvir"][0])
        rmag = np.linalg.norm(r0, axis=1)
        idx_a = np.where(np.isfinite(rmag) & (rmag >= 20.0) & (rmag <= 400.0))[0]
        if len(idx_a) < 8:
            continue
        rp_a = r0[idx_a]; vp_a = v0[idx_a]; rm_a = np.linalg.norm(rp_a, axis=1)
        fit15_a, _ = thinnest_subset_plane(rp_a[:min(27, len(rp_a))], k=min(15, len(rp_a)))
        n_pl = fit15_a["normal"]
        tmp = np.array([1.0, 0.0, 0.0]) if abs(n_pl[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        u_los = np.cross(n_pl, tmp); u_los /= np.linalg.norm(u_los)
        e_sky1 = n_pl.copy(); e_sky2 = np.cross(u_los, e_sky1)
        for _ in range(60):
            dv_m31_r = rng_rm.normal(0.0, K_PM * d_m31 * 0.0022, size=2)
            dv1 = rng_rm.normal(0.0, sig_v8_all) + dv_m31_r[0]
            dv2 = rng_rm.normal(0.0, sig_v8_all) + dv_m31_r[1]
            dvl = rng_rm.normal(0.0, 1.5, size=8)
            dv_vec = dv1[:, None] * e_sky1[None, :] + dv2[:, None] * e_sky2[None, :] + dvl[:, None] * u_los[None, :]
            for m_val in [1.5, 2.0, 2.5, 3.0]:
                sc_m = (m_val * 1e12 / max(mvir_h, 1e11))**(1.0 / 3.0)
                rm_sc = rm_a * sc_m
                elig_r = list(np.where((rm_sc >= 60.0) & (rm_sc <= 320.0))[0])
                if len(elig_r) < 8:
                    continue
                chosen = []
                for rtarg in rng_rm.permutation(r_obs8):
                    bi = min(elig_r, key=lambda j: abs(rm_sc[j] - rtarg))
                    chosen.append(bi); elig_r.remove(bi)
                v8r = vp_a[chosen] * sc_m + dv_vec
                rm_v[m_val].append(float(np.median(np.linalg.norm(v8r, axis=1))))
                rm_b[m_val].append(float(np.linalg.norm(np.mean(v8r, axis=0))))
                rm_h[m_val].append(str(h))
    radially_matched_mock8 = {
        f"M200_{m_val:.1f}e12": {
            "frac_draws_v8_ge_291p7": round(float(np.mean(np.array(rm_v[m_val]) >= 291.7)), 4),
            "n_hosts_v8_ge_291p7": int(len(set(np.array(rm_h[m_val])[np.array(rm_v[m_val]) >= 291.7]))),
            "bulk3d_p99": round(float(np.percentile(rm_b[m_val], 99)), 1),
            "frac_draws_bulk3d_ge_241p0": round(float(np.mean(np.array(rm_b[m_val]) >= 241.0)), 4),
        }
        for m_val in [1.5, 2.0, 2.5, 3.0]
    }

    return {
        "n_hosts": len(host_rows),
        "hosts": host_rows,
        "mass_dependent_mock8": mass_dependent_mock8,
        "mass_dependent_mock8_m200c_scaled": mass_dependent_mock8_m200c,
        "mock8_sensitivity_2800draws": dr4fid_err_sens,
        "mock8_radially_matched_85_292kpc": radially_matched_mock8,
        "summary": {
            "med_r_perp_15_kpc": round(float(np.median([r["r_perp_15_kpc"] for r in host_rows])), 2),
            "min_r_perp_15_kpc": round(float(np.min([r["r_perp_15_kpc"] for r in host_rows])), 2),
            "med_c_over_a_15": round(float(np.median([r["c_over_a_15"] for r in host_rows])), 4),
            "med_n_corot_37_of15": round(float(np.median([r["n_corot_37_of15"] for r in host_rows])), 1),
            "med_Delta3_true_deg": round(float(np.median(all_true_d3)), 1),
            "med_Delta3_obs_WHZ26_deg": round(float(np.median(all_obs_whz_d3)), 1),
            "med_Delta3_obs_DR3_deg": round(float(np.median(all_obs_dr3_d3)), 1),
            "mean_P_all3_corot_true": round(float(np.mean(all_true_p37)), 4),
            "mean_P_all3_corot_obs_WHZ26": round(float(np.mean(all_obs_whz_p37)), 4),
            "mean_P_all3_corot_obs_DR3": round(float(np.mean(all_obs_dr3_p37)), 4),
            "mean_P_all3_corot_obs_DR4fid_bias": round(float(np.mean(all_obs_fidbias_p37)), 4),
            "elvis_med_r_perp_15": round(float(np.median([r["r_perp_15_kpc"] for r in host_rows if r["paired_LG"]])), 2),
            "isolated_med_r_perp_15": round(float(np.median([r["r_perp_15_kpc"] for r in host_rows if not r["paired_LG"]])), 2),
            "mock8_M1p5_medv_p50_p95_p99": mass_dependent_mock8["M200_1.5e12"]["v8_med_p50_p95_p99"],
            "mock8_M1p5_bulk3d_p50_p95_p99": mass_dependent_mock8["M200_1.5e12"]["bulk3d_p50_p95_p99"],
            "mock8_M1p5_mean_Nbound": mass_dependent_mock8["M200_1.5e12"]["mean_Nbound"],
            "mock8_M1p5_P_medv_ge_291p7": mass_dependent_mock8["M200_1.5e12"]["frac_draws_v8_ge_291p7"],
            "mock8_M1p5_P_Nbound_le_5": mass_dependent_mock8["M200_1.5e12"]["frac_draws_Nbound_le_5"],
            "mock8_M2p0_medv_p50_p95_p99": mass_dependent_mock8["M200_2.0e12"]["v8_med_p50_p95_p99"],
            "mock8_M2p0_P_medv_ge_291p7": mass_dependent_mock8["M200_2.0e12"]["frac_draws_v8_ge_291p7"],
            "mock8_M2p0_P_Nbound_le_6": mass_dependent_mock8["M200_2.0e12"]["frac_draws_Nbound_le_6"],
            "mock8_M2p5_P_medv_ge_291p7": mass_dependent_mock8["M200_2.5e12"]["frac_draws_v8_ge_291p7"],
            "mock8_M3p0_P_medv_ge_291p7": mass_dependent_mock8["M200_3.0e12"]["frac_draws_v8_ge_291p7"],
        },
    }


def run_part1():
    t0 = time.time()
    df_m31 = pd.read_csv(os.path.join(DATA_DIR, "dwarf_m31_lvdb_v1.1.3.csv"))
    print("=== PART 1: DEC 2026 GAIA DR4 M31 SYSTEMIC PM AUDIT OF M31's 6D GPoA ===")

    # 1. Fiducial analysis (Savino+22 d_M31 = 776.2 +/- 22 kpc, N_MC = 20,000)
    fid = analyze_m31_pm_frames(df_m31, d_m31=776.2, d_m31_err=22.0, n_mc=20000, seed=42)
    print(f"GPoA spatial fit (15 Ibata+13 members in LVDB v1.1.3): "
          f"(l,b)=({fid['gpoa_spatial']['l_deg']:.1f}, {fid['gpoa_spatial']['b_deg']:.1f}) deg, "
          f"r_perp={fid['gpoa_spatial']['r_perp_rms_origin_kpc']} kpc, c/a={fid['gpoa_spatial']['c_over_a_origin']}, "
          f"angle_to_LOS={fid['gpoa_spatial']['angle_to_los_deg']:.1f} deg")

    for fname, fdict in fid["frames"].items():
        c = fdict["collective"]
        print(f"\n--- Frame: {fname} ({fdict['label']}) ---")
        print(f"  M31 GC (v_rad, v_tan) = ({fdict['M31_v_rad_gc_kms'][0]:.1f}, {fdict['M31_v_tan_gc_kms'][0]:.1f}) km/s")
        print(f"  Collective: Delta_3GPoA={c['Delta_sph_3GPoA_deg'][0]:.1f} deg, "
              f"P(all 3 GPoA corot<37)={c['P_all3_GPoA_corot_37deg']:.3f} (<45: {c['P_all3_GPoA_corot_45deg']:.3f}), "
              f"med_v8={c['median_v_M31_8dwarfs_kms']:.1f} km/s, mean_bound(M1.5/M2.0)={c['mean_N_bound_M1p5_of8']:.2f}/{c['mean_N_bound_M2p0_of8']:.2f} of 8")
        for s in fdict["satellites"]:
            tag = "[GPoA]" if s["in_gpoa"] else "      "
            print(f"    {tag} {s['name']:18s} | r={s['r_M31_nom_kpc']:5.1f} kpc | v={s['v_M31_med_16_84'][0]:5.1f} [{s['v_M31_med_16_84'][1]:5.1f},{s['v_M31_med_16_84'][2]:5.1f}] | "
                  f"th={s['theta_gpoa_med_16_84'][0]:5.1f} [{s['theta_gpoa_med_16_84'][1]:5.1f},{s['theta_gpoa_med_16_84'][2]:5.1f}] | "
                  f"P<37={s['P_corot_37deg']:.3f} P_bnd1.5={s['P_bound_M1p5']:.3f}")

    # 2. Distance-scale sensitivity check (d_M31 = 784 +/- 13 kpc, Stanek & Garnavich / Wu+26)
    sens_784 = analyze_m31_pm_frames(df_m31, d_m31=784.0, d_m31_err=13.0, n_mc=20000, seed=43)

    # 3. MC convergence check (N_MC = 5,000 -> 20,000 -> 50,000 on DR4_WHZ26 & DR4_fid)
    mc_conv = []
    for n_m in [5000, 20000, 50000]:
        rc = analyze_m31_pm_frames(df_m31, d_m31=776.2, d_m31_err=22.0, n_mc=n_m, seed=55)
        for fk in ["GaiaDR4_WHZ26", "GaiaDR4_fid_Sawala26"]:
            c = rc["frames"][fk]["collective"]
            mc_conv.append({
                "n_mc": n_m, "frame": fk,
                "P_all3_corot_37deg": c["P_all3_GPoA_corot_37deg"],
                "mean_N_bound_M1p5_of8": c["mean_N_bound_M1p5_of8"],
                "median_v_M31_8dwarfs_kms": c["median_v_M31_8dwarfs_kms"],
                "Delta_3GPoA_med": c["Delta_sph_3GPoA_deg"][0],
            })
    print("\n--- Part 1 MC Convergence (5k -> 20k -> 50k) ---")
    for row in mc_conv:
        print(" ", row)

    # 4. Mock-observed FIRE-2 M31 benchmark (if FIRE-2 extracted)
    fire2_bench = benchmark_fire2_mock_m31(os.path.join(DATA_DIR, "fire2_hydro_14hosts.npz"))
    if fire2_bench:
        print("\n--- FIRE-2 14-Host Mock-Observed M31 GPoA Benchmark ---")
        print("  Summary:", fire2_bench["summary"])

    # 5. Independent parametric M31 systemic PM inference (8 dwarfs, 5 off-plane only, 8+VLBA M33)
    #    and leave-one-out jackknife on nominal DR4_fid bulk velocity & median speed
    from scipy.stats import chi2
    pm_df = df_m31[(df_m31["confirmed_galaxy"] == 1) & df_m31["pmra"].notna() & df_m31["pmdec"].notna()].sort_values("key")
    d_m31_p = 776.2
    _, vm31_0 = icrs_to_gc_6d(M31_RA, M31_DEC, d_m31_p, M31_VLOS, 0.0, 0.0)
    _, vm31_da = icrs_to_gc_6d(M31_RA, M31_DEC, d_m31_p, M31_VLOS, 1.0, 0.0)
    _, vm31_dd = icrs_to_gc_6d(M31_RA, M31_DEC, d_m31_p, M31_VLOS, 0.0, 1.0)
    ea = vm31_da - vm31_0; ed = vm31_dd - vm31_0
    ea_hat = ea / np.linalg.norm(ea); ed_hat = ed / np.linalg.norm(ed)
    scale_pm = float(np.linalg.norm(ea))

    sat_pm_imp = []
    for _, r in pm_df.iterrows():
        _, vs = icrs_to_gc_6d(r["ra"], r["dec"], r["distance"], r["vlos_systemic"], r["pmra"], r["pmdec"])
        dv0 = vs - vm31_0
        sat_pm_imp.append({
            "key": str(r["key"]), "in_gpoa": str(r["key"]) in IBATA13_GPOA_ALL,
            "imp_a": float(dv0 @ ea_hat) / scale_pm * 1000.0,
            "imp_d": float(dv0 @ ed_hat) / scale_pm * 1000.0,
            "sig_a": 0.5 * (float(r["pmra_ep"]) + float(r["pmra_em"])) * (float(r["distance"]) / d_m31_p) * 1000.0,
            "sig_d": 0.5 * (float(r["pmdec_ep"]) + float(r["pmdec_em"])) * (float(r["distance"]) / d_m31_p) * 1000.0,
        })
    _, vs_m33v = icrs_to_gc_6d(M33_VLBA_ENTRY["ra"], M33_VLBA_ENTRY["dec"], M33_VLBA_ENTRY["distance"],
                               M33_VLBA_ENTRY["vlos_systemic"], M33_VLBA_ENTRY["pmra"], M33_VLBA_ENTRY["pmdec"])
    dv0_m33v = vs_m33v - vm31_0
    sat_pm_imp.append({
        "key": "m33_vlba", "in_gpoa": False,
        "imp_a": float(dv0_m33v @ ea_hat) / scale_pm * 1000.0,
        "imp_d": float(dv0_m33v @ ed_hat) / scale_pm * 1000.0,
        "sig_a": M33_VLBA_ENTRY["pmra_ep"] * (M33_VLBA_ENTRY["distance"] / d_m31_p) * 1000.0,
        "sig_d": M33_VLBA_ENTRY["pmdec_ep"] * (M33_VLBA_ENTRY["distance"] / d_m31_p) * 1000.0,
    })

    whz_a, whz_d, whz_sa, whz_sd = 36.57, -24.93, 2.15, 2.29
    fid_a, fid_d = 19.00, -68.00
    fid_sa_u, fid_sd_u = float(np.hypot(2.0, 1.0)), float(np.hypot(2.0, 5.0))
    parametric_pm = {}
    for slbl, slist in [
        ("all_8_dwarfs", [s for s in sat_pm_imp if s["key"] != "m33_vlba"]),
        ("offplane_5_dwarfs", [s for s in sat_pm_imp if (s["key"] != "m33_vlba" and not s["in_gpoa"])]),
        ("all_8_plus_M33_VLBA", sat_pm_imp),
    ]:
        parametric_pm[slbl] = {}
        for m_val in [1.5, 2.0, 2.5, 3.0]:
            sig1d = 125.0 * (m_val / 1.5)**(1.0 / 3.0)
            sig_int = sig1d / (scale_pm / 1000.0)
            wa = np.array([1.0 / (s["sig_a"]**2 + sig_int**2) for s in slist])
            wd = np.array([1.0 / (s["sig_d"]**2 + sig_int**2) for s in slist])
            mu_a = float(np.sum(wa * [s["imp_a"] for s in slist]) / np.sum(wa))
            mu_d = float(np.sum(wd * [s["imp_d"] for s in slist]) / np.sum(wd))
            se_a = float(np.sqrt(1.0 / np.sum(wa))); se_d = float(np.sqrt(1.0 / np.sum(wd)))
            c2_w = (mu_a - whz_a)**2 / (se_a**2 + whz_sa**2) + (mu_d - whz_d)**2 / (se_d**2 + whz_sd**2)
            c2_f = (mu_a - fid_a)**2 / (se_a**2 + fid_sa_u**2) + (mu_d - fid_d)**2 / (se_d**2 + fid_sd_u**2)
            parametric_pm[slbl][f"M200_{m_val:.1f}e12"] = {
                "sigma_1D_kms": round(sig1d, 1),
                "mu_alpha_hat_muas": [round(mu_a, 1), round(se_a, 1)],
                "mu_delta_hat_muas": [round(mu_d, 1), round(se_d, 1)],
                "WHZ26_chi2_p": [round(c2_w, 2), round(float(chi2.sf(c2_w, 2)), 4)],
                "DR4fid_chi2_p": [round(c2_f, 2), round(float(chi2.sf(c2_f, 2)), 4)],
            }
    # Leave-one-out jackknife on nominal DR4_fid 8-dwarf bulk speed
    f_fid = M31_PM_FRAMES["GaiaDR4_fid_Sawala26"]
    _, vm31_fid = icrs_to_gc_6d(M31_RA, M31_DEC, d_m31_p, M31_VLOS, f_fid["pmra"], f_fid["pmdec"])
    dv_fid8 = np.array([icrs_to_gc_6d(r["ra"], r["dec"], r["distance"], r["vlos_systemic"], r["pmra"], r["pmdec"])[1] - vm31_fid
                        for _, r in pm_df.iterrows()])
    loo_bulk = [round(float(np.linalg.norm(np.mean(np.delete(dv_fid8, i, axis=0), axis=0))), 1) for i in range(len(dv_fid8))]
    loo_vmed = [round(float(np.median(np.linalg.norm(np.delete(dv_fid8, i, axis=0), axis=1))), 1) for i in range(len(dv_fid8))]
    loo_jackknife_dr4fid = {
        "dropped_keys": [str(k) for k in pm_df["key"].values],
        "nom_bulk3d_kms_range": [min(loo_bulk), max(loo_bulk)],
        "nom_vmed_kms_range": [min(loo_vmed), max(loo_vmed)],
        "per_drop_bulk3d_kms": loo_bulk,
    }

    out = {
        "fiducial_d776": fid,
        "sensitivity_d784": {
            "d_m31_kpc": 784.0,
            "gpoa_spatial": sens_784["gpoa_spatial"],
            "frames_collective": {k: v["collective"] for k, v in sens_784["frames"].items()},
            "frames_M31_vtan": {k: v["M31_v_tan_gc_kms"] for k, v in sens_784["frames"].items()},
        },
        "mc_convergence": mc_conv,
        "fire2_mock_m31_benchmark": fire2_bench,
        "parametric_m31_pm_inference": parametric_pm,
        "loo_jackknife_dr4fid": loo_jackknife_dr4fid,
        "runtime_s": round(time.time() - t0, 2),
    }
    out_path = os.path.join(RES_DIR, "part1_m31_dr4_gpoa.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nPart 1 saved -> {out_path} ({out['runtime_s']}s)")


if __name__ == "__main__":
    run_part1()
