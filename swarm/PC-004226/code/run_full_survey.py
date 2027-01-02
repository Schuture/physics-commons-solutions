"""
Full Multi-Encounter Sub-Alfvénic PSP Ion-Cyclotron Heating & Oblique Quasilinear
Budget Analysis (PC-004226).

Analyzes 13 sub-Alfvénic (M_A < 1), open-field (uni-polar B_R) PSP intervals
spanning 7 solar encounters (E8, E10, E12, E14, E17, E21, E22; R = 10.1 - 19.1 R_sun;
M_A = 0.37 - 0.94; beta_p = 0.027 - 0.106; A_core = T_perp/T_par from 0.82 to 7.15;
both positive & negative magnetic polarities; both ICW-active & ICW-quiet streams):
  1. E8_Bowen25    (2021-04-28 10:00-14:00 UT) - Bowen+2025 benchmark
  2. E8_Ervin26    (2021-04-28 11:00-13:00 UT) - Ervin+2026 benchmark
  3. E10_IsoQuiet  (2021-11-21 21:30-23:30 UT) - ICW-quiet control, near-isotropic, FOV=1.00
  4. E12_Gautam26  (2022-06-01 04:30-04:45 UT) - Gautam+2026 Fig. 1 benchmark (B_R > 0)
  5. E12_LateClean (2022-06-01 21:00-23:00 UT) - E12 clean-FOV perihelion (B_R > 0)
  6. E14_PeriAniso (2022-12-11 11:30-13:30 UT) - High-anisotropy coronal hole (A > 3)
  7. E14_ModAniso  (2022-12-11 14:00-17:00 UT) - Moderate-anisotropy ICW-active
  8. E17_HighBeta  (2023-09-27 20:30-23:00 UT) - Higher beta_p (~0.11), B_R > 0, strong LH+C_par
  9. E21_NearIsoA  (2024-09-30 02:30-05:30 UT) - Ultra-clean FOV (94%), near-isotropic, strong LH ICW
 10. E21_NearIsoB  (2024-09-30 06:00-10:30 UT) - Ultra-clean FOV (96%), near-isotropic, strong LH ICW
 11. E22_PeriIso   (2024-12-24 06:00-09:30 UT) - Record perihelion R=10.3 Rsun, low-A, strong LH ICW
 12. E22_PeriAniso (2024-12-24 12:30-17:30 UT) - Record perihelion R=10.1 Rsun, high-A, deep sub-Alfvenic
 13. E22_PostIso   (2024-12-25 01:00-04:00 UT) - Post-perihelion R=13.7 Rsun, near-isotropic, strong LH ICW

For EVERY interval:
  - Strict SPAN-I FOV screening + RFS QTN electron density & temperature calibration
  - 3D SPAN-I VDF -> field-aligned (v_perp, v_par) with alpha masking
  - Both 2-component (core + anti-sunward beam) bi-Maxwellian AND non-parametric 2D RBF VDFs
  - 6th-order Morlet wavelet circular polarization sigma_B_LH(f,t) + Gautam+2026 sigma_m_RTN(f)
    + magnetic compressibility C_par(f) across N_blocks independent 56-s sub-intervals
  - Exact parallel-ICW heating Q_par_ICW (bi-Maxwellian & RBF, with block-bootstrap 95% CIs)
  - Exact hot-plasma Vlasov-Maxwell oblique Kennel-Engelmann heating Q_obl_ICW(theta_kB) across
    theta_kB in [0.1, 15, 30, 45, 60, 75, 82, 86] deg, decomposed into n=+1, n=-1, n=0 (proton)
    and electron Landau damping, for BOTH:
      (A) Measured LH-polarized wave spectrum P_LH(f) (sigma_B > 0.7), selecting filtered-observable
          theta_kB* matching (C_par_lh_filt, sig_B_lh_filt) on the same filtered wavelet coefficients,
          plus [15, 30 deg] and full [0.1, 60 deg] brackets with per-angle block-bootstrap 95% CIs!
      (B) Residual oblique turbulent cascade P_turb(f) = P_tot(f) - P_LH(f) (evaluated at
          high-obliquity KAW angles 75-86 deg AND critical-balance / intermittent-CB angles!)
  - Intermittent & RMS scale-dependent stochastic heating Q_SH_int, Q_SH_rms (Bowen+2025/Ervin+2026)
  - Politano-Pouquet, LET, and von Karman turbulent cascade rates eps_T
  - Saves compact JSON results to <cache_dir>/survey_results.json!
"""
import sys, os, glob, json, time, gc
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cdflib
import numpy as np
from scipy import signal
from datetime import datetime, timezone

import wavelet_sh_let as wsl
import vdf_icw_ql as viq
import oblique_budget as ob

QE = 1.602176634e-19
MP = 1.67262192369e-27
MU0 = 4.0e-7 * np.pi
RSUN_KM = 695700.0

INTERVALS = [
    ("E8_Bowen25",    "20210428", [6, 12], "10:00", "14:00", 170.0, 24),
    ("E8_Ervin26",    "20210428", [6, 12], "11:00", "13:00", 170.0, 20),
    ("E10_IsoQuiet",  "20211121", [18],    "21:30", "23:30", 160.0, 20),
    ("E12_Gautam26",  "20220601", [0],     "04:30", "04:45", 170.0, 12),
    ("E12_LateClean", "20220601", [18],    "21:00", "23:00", 160.0, 20),
    ("E14_PeriAniso", "20221211", [6, 12], "11:30", "13:30", 160.0, 20),
    ("E14_ModAniso",  "20221211", [12],    "14:00", "17:00", 160.0, 20),
    ("E17_HighBeta",  "20230927", [18],    "20:30", "23:00", 160.0, 20),
    ("E21_NearIsoA",  "20240930", [0],     "02:30", "05:30", 160.0, 24),
    ("E21_NearIsoB",  "20240930", [6],     "06:00", "10:30", 160.0, 24),
    ("E22_PeriIso",   "20241224", [6],     "06:00", "09:30", 160.0, 24),
    ("E22_PeriAniso", "20241224", [12],    "12:30", "17:30", 160.0, 24),
    ("E22_PostIso",   "20241225", [0],     "01:00", "04:00", 160.0, 24),
]


def fast_tt2000_to_unix(t_ns):
    """Exact O(1)-call TT2000 -> Unix seconds conversion (no leap seconds in 2017-2026)."""
    t_ns = np.asarray(t_ns, dtype=np.int64)
    t0 = float(np.atleast_1d(cdflib.cdfepoch.unixtime(t_ns[:2]))[0])
    return t0 + (t_ns - t_ns[0]) * 1e-9


def bootstrap_ci(arr, stat=np.mean, n_boot=2000, seed=42):
    arr = np.asarray(arr, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) < 2:
        v = float(arr[0]) if len(arr) == 1 else np.nan
        return v, v, v
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
    vals = np.array([stat(arr[idx[b]]) for b in range(n_boot)])
    return float(stat(arr)), float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def hall_mhd_fast_w_over_Op(kdi, th_rad):
    """Exact cold quasi-neutral Hall-MHD fast/whistler dispersion omega/Omega_p >= k*vA/Omega_p."""
    c2 = np.cos(th_rad)**2
    b = 1.0 + c2 + (kdi**2) * c2
    disc = np.maximum(b**2 - 4.0 * c2, 0.0)
    y_fast = 0.5 * (b + np.sqrt(disc))
    return kdi * np.sqrt(y_fast)


def compute_sunward_kinematic_bounds(V_sc_ms, vA_ms, theta_VB_sc_rad, p95_Vsc_over_vA):
    """
    Compute exact cold-plasma spacecraft-frame kinematic upper bounds on |f_sc|/f_cp
    for sunward-propagating waves appearing left-handed (sigma_B_sc^LH > 0) in the
    spacecraft frame:
      1. Parallel sunward LH ICW staying LH (w_sc = w - k_par * V_par_sc > 0).
      2. Parallel sunward RH fast/whistler Doppler-flipped to LH (w_sc < 0).
      3. Oblique sunward RH fast/whistler Doppler-flipped to LH, maximized over all
         propagation angles theta_kB in [0, 89 deg] with worst-case co-planar
         anti-alignment k_hat . V_rel = -V_sc * cos(theta_kB - theta_VB_sc),
         evaluated at BOTH interval-median V_sc/vA and 95th-percentile V_sc(t)/vA(t).
    """
    a_tot = V_sc_ms / vA_ms
    a_par = (V_sc_ms * np.cos(theta_VB_sc_rad)) / vA_ms
    a_perp = (V_sc_ms * np.sin(theta_VB_sc_rad)) / vA_ms

    x_lh = np.linspace(1e-5, 1.0 - 1e-5, 25000)
    kdi_lh = x_lh / np.sqrt(1.0 - x_lh)
    f_sun_lh_par = float(np.max(np.maximum(x_lh - a_par * kdi_lh, 0.0)))

    kdi_wh = np.geomspace(1e-4, 40.0, 20000)
    w_wh_par = hall_mhd_fast_w_over_Op(kdi_wh, 0.0)
    f_sun_wh_par = float(np.max(np.maximum(a_par * kdi_wh - w_wh_par, 0.0)))

    f_sun_wh_copl = 0.0
    f_sun_wh_p95 = 0.0
    for th_deg in np.linspace(0.0, 89.0, 90):
        th_r = np.radians(th_deg)
        w_wh = hall_mhd_fast_w_over_Op(kdi_wh, th_r)
        v_med = a_tot * np.cos(th_r - theta_VB_sc_rad)
        v_p95 = p95_Vsc_over_vA * np.cos(th_r - theta_VB_sc_rad)
        f_sun_wh_copl = max(f_sun_wh_copl, float(np.max(np.maximum(v_med * kdi_wh - w_wh, 0.0))))
        f_sun_wh_p95 = max(f_sun_wh_p95, float(np.max(np.maximum(v_p95 * kdi_wh - w_wh, 0.0))))

    return dict(
        Vsc_over_vA=float(a_tot),
        Vpar_sc_over_vA=float(a_par),
        Vperp_sc_over_vA=float(a_perp),
        p95_Vsc_over_vA=float(p95_Vsc_over_vA),
        f_sun_lh_par_max_over_fcp=f_sun_lh_par,
        f_sun_wh_par_max_over_fcp=f_sun_wh_par,
        f_sun_wh_copl_max_over_fcp=f_sun_wh_copl,
        f_sun_wh_p95_max_over_fcp=f_sun_wh_p95,
    )


def analyze_interval(name, dt, mag_hrs, t_start, t_end, phi_max, n_blocks,
                     cache_cdf, dv_kms=2.0, n_max_bessel=8, base_dir="psp_cache"):
    t0 = time.time()

    # Cache open CDF time arrays for the current day only (evict previous days to stay <2 GB RAM)
    if dt not in cache_cdf:
        cache_cdf.clear()
        gc.collect()
        c3 = cdflib.CDF(f"{base_dir}/cdf_l3/psp_swp_spi_sf00_l3_mom_{dt}_v04.cdf")
        c2 = cdflib.CDF(f"{base_dir}/cdf_vdf/psp_swp_spi_sf00_l2_8dx32ex8a_{dt}_v04.cdf")
        t3 = fast_tt2000_to_unix(c3.varget("Epoch"))
        t2 = fast_tt2000_to_unix(c2.varget("Epoch"))
        qtn_files = glob.glob(f"{base_dir}/cdf_l3/psp_fld_l3_sqtn_rfs_v1v2_{dt}_*.cdf")
        tq = neq = teq = None
        if qtn_files:
            cq = cdflib.CDF(qtn_files[0])
            tq = fast_tt2000_to_unix(cq.varget("Epoch"))
            neq = np.array(cq.varget("electron_density"), dtype=float)
            teq = np.array(cq.varget("electron_core_temperature"), dtype=float)
        cache_cdf[dt] = dict(c3=c3, c2=c2, t3=t3, t2=t2, tq=tq, neq=neq, teq=teq, mag={})

    day = cache_cdf[dt]
    ts = datetime.strptime(f"{dt} {t_start}", "%Y%m%d %H:%M").replace(tzinfo=timezone.utc).timestamp()
    te = datetime.strptime(f"{dt} {t_end}", "%Y%m%d %H:%M").replace(tzinfo=timezone.utc).timestamp()

    # Load MAG (cached per 6h file)
    tm_l, bm_l = [], []
    for h in mag_hrs:
        if h not in day["mag"]:
            fs_ = glob.glob(f"{base_dir}/cdf_mag/psp_fld_l2_mag_rtn_{dt}{h:02d}_*.cdf")
            cm = cdflib.CDF(fs_[0])
            tm_ = fast_tt2000_to_unix(cm.varget("epoch_mag_RTN"))
            bm_ = np.array(cm.varget("psp_fld_l2_mag_RTN"), dtype=float)
            day["mag"][h] = (tm_, bm_)
        tm_, bm_ = day["mag"][h]
        m_ = (tm_ >= ts) & (tm_ < te) & np.all(np.isfinite(bm_), axis=1) & (np.linalg.norm(bm_, axis=1) < 1e5)
        tm_l.append(tm_[m_]); bm_l.append(bm_[m_])
    tB = np.concatenate(tm_l); B = np.concatenate(bm_l, axis=0)
    fs = float(1.0 / np.median(np.diff(tB)))

    # Bulk contiguous L3 read
    idx3 = np.where((day["t3"] >= ts) & (day["t3"] < te))[0]
    i3_0, i3_1 = int(idx3[0]), int(idx3[-1])
    t3w = day["t3"][i3_0:i3_1+1]
    c3 = day["c3"]
    dens = np.array(c3.varget("DENS", startrec=i3_0, endrec=i3_1), dtype=float)
    vel_rtn = np.array(c3.varget("VEL_RTN_SUN", startrec=i3_0, endrec=i3_1), dtype=float)
    sc_vel = np.array(c3.varget("SC_VEL_RTN_SUN", startrec=i3_0, endrec=i3_1), dtype=float)
    vel_rel = vel_rtn - sc_vel  # proton velocity relative to spacecraft [km/s, RTN]
    vel_inst = np.array(c3.varget("VEL_INST", startrec=i3_0, endrec=i3_1), dtype=float)
    b_inst = np.array(c3.varget("MAGF_INST", startrec=i3_0, endrec=i3_1), dtype=float)
    tt = np.array(c3.varget("T_TENSOR_INST", startrec=i3_0, endrec=i3_1), dtype=float)
    ef_phi = np.array(c3.varget("EFLUX_VS_PHI", startrec=i3_0, endrec=i3_1), dtype=float)
    phi_v = np.array(c3.varget("PHI_VALS", startrec=i3_0, endrec=i3_1), dtype=float)
    sun_d = np.array(c3.varget("SUN_DIST", startrec=i3_0, endrec=i3_1), dtype=float) / RSUN_KM
    peak_phi = phi_v[np.arange(len(phi_v)), np.argmax(np.where(np.isfinite(ef_phi), ef_phi, -1), axis=1)]

    # L3 anisotropy
    b_in_mag = np.linalg.norm(b_inst, axis=1)
    bh_in = b_inst / np.maximum(b_in_mag[:, None], 1e-12)
    Tpar_l3 = (bh_in[:,0]**2*tt[:,0] + bh_in[:,1]**2*tt[:,1] + bh_in[:,2]**2*tt[:,2]
               + 2*(bh_in[:,0]*bh_in[:,1]*tt[:,3] + bh_in[:,0]*bh_in[:,2]*tt[:,4] + bh_in[:,1]*bh_in[:,2]*tt[:,5]))
    Tperp_l3 = 0.5 * (tt[:,0] + tt[:,1] + tt[:,2] - Tpar_l3)
    A_l3_med = float(np.nanmedian(Tperp_l3 / np.maximum(Tpar_l3, 1e-3)))

    # QTN density & Te
    ne_qtn = np.full_like(dens, np.nan)
    te_qtn = np.full_like(dens, np.nan)
    if day["tq"] is not None:
        okq = np.isfinite(day["neq"]) & (day["neq"] > 0) & (day["neq"] < 1e6)
        if okq.sum() > 10:
            ne_qtn = np.interp(t3w, day["tq"][okq], day["neq"][okq], left=np.nan, right=np.nan)
        okt = np.isfinite(day["teq"]) & (day["teq"] > 0) & (day["teq"] < 1e4)
        if okt.sum() > 10:
            te_qtn = np.interp(t3w, day["tq"][okt], day["teq"][okt], left=np.nan, right=np.nan)

    if np.isfinite(ne_qtn).sum() > 20:
        n0_cm3 = float(np.nanmedian(ne_qtn))
        n_src = "QTN"
    else:
        n_roll = np.array([np.nanmax(dens[max(0,i-5):min(len(dens),i+5)]) for i in range(len(dens))])
        n0_cm3 = float(np.nanmedian(n_roll))
        n_src = "SPI_roll10max"
    Te_eV = float(np.nanmedian(te_qtn)) if np.isfinite(te_qtn).sum() > 10 else 50.0

    # Background field & plasma parameters
    B0_vec = np.mean(B, axis=0)
    B0_nT = float(np.linalg.norm(B0_vec))
    pol_sign = +1.0 if B0_vec[0] > 0 else -1.0
    pol_frac = float(max((B[:,0] > 0).mean(), (B[:,0] < 0).mean()))
    vA_ms = (B0_nT * 1e-9) / np.sqrt(MU0 * (n0_cm3 * 1e6) * MP)
    Omega_p = QE * (B0_nT * 1e-9) / MP
    f_cp = Omega_p / (2.0 * np.pi)
    di_km = (vA_ms / Omega_p) / 1e3

    # Sun-frame velocity (used strictly for heliocentric Alfvén Mach number M_A and inertial fluctuations)
    V_sun_vec = np.nanmedian(vel_rtn, axis=0) * 1e3
    V_sun_ms = float(np.linalg.norm(V_sun_vec))
    Vsc_orb_ms = float(np.linalg.norm(np.nanmedian(sc_vel, axis=0) * 1e3))
    Vr_kms = float(np.nanmedian(vel_rtn[:, 0]))
    M_A = Vr_kms / (vA_ms / 1e3)
    B_spi = np.column_stack([np.interp(t3w, tB, B[:,i]) for i in range(3)])
    B_spi_mag = np.linalg.norm(B_spi, axis=1)
    vA_inst_kms = (B_spi_mag * 1e-9) / np.sqrt(MU0 * (n0_cm3 * 1e6) * MP) / 1e3
    frac_MA_lt1 = float(np.nanmean((vel_rtn[:, 0] / np.maximum(vA_inst_kms, 1e-3)) < 1.0))

    # Spacecraft-frame proton velocity V_rel = VEL_RTN_SUN - SC_VEL_RTN_SUN
    # (used for all spacecraft-frame Doppler mapping, stochastic heating, and Taylor cascade lags)
    V_rel_vec = np.nanmedian(vel_rel, axis=0) * 1e3
    Vsw_sc_ms = float(np.linalg.norm(V_rel_vec))
    Vsw_sc_mag_med_ms = float(np.nanmedian(np.linalg.norm(vel_rel, axis=1)) * 1e3)
    Vsw_inst_ms = float(np.linalg.norm(np.nanmedian(vel_inst, axis=0) * 1e3))

    cos_sun = np.clip(np.abs(np.sum(B_spi * vel_rtn, axis=1) /
                             np.maximum(B_spi_mag * np.linalg.norm(vel_rtn, axis=1), 1e-9)), 0, 1)
    theta_VB_sun_mean = float(np.nanmean(np.degrees(np.arccos(cos_sun))))

    cos_sc = np.clip(np.abs(np.sum(B_spi * vel_rel, axis=1) /
                            np.maximum(B_spi_mag * np.linalg.norm(vel_rel, axis=1), 1e-9)), 0, 1)
    th_sc_arr = np.degrees(np.arccos(cos_sc))
    theta_VB_sc_mean = float(np.nanmean(th_sc_arr))
    theta_VB_sc_med = float(np.nanmedian(th_sc_arr))

    cos_inst = np.clip(np.abs(np.sum(b_inst * vel_inst, axis=1) /
                              np.maximum(np.linalg.norm(b_inst, axis=1) * np.linalg.norm(vel_inst, axis=1), 1e-9)), 0, 1)
    theta_VB_inst_mean = float(np.nanmean(np.degrees(np.arccos(cos_inst))))

    # Instantaneous spacecraft-frame speed / local vA and exact sunward-wave kinematic bounds
    vrel_over_vA_inst = np.linalg.norm(vel_rel, axis=1) / np.maximum(vA_inst_kms, 1e-3)
    frac_Vsc_gt_vA = float(np.nanmean(vrel_over_vA_inst > 1.0))
    p95_Vsc_over_vA = float(np.nanpercentile(vrel_over_vA_inst, 95))
    sunward_bounds = compute_sunward_kinematic_bounds(
        Vsw_sc_ms, vA_ms, np.radians(theta_VB_sc_mean), p95_Vsc_over_vA
    )
    sunward_bounds["frac_Vsc_gt_vA"] = frac_Vsc_gt_vA

    # Use spacecraft-frame flow speed & field-flow angle for all Doppler/SH/cascade steps below
    Vsw_ms = Vsw_sc_ms
    theta_VB_mean = theta_VB_sc_mean

    # Cross helicity sigma_c (Gautam+2026 convention)
    dv = vel_rtn - np.nanmean(vel_rtn, axis=0)
    db = (B_spi - np.nanmean(B_spi, axis=0)) * 1e-9 / np.sqrt(MU0 * (n0_cm3*1e6) * MP) / 1e3
    okv = np.all(np.isfinite(dv), axis=1) & np.all(np.isfinite(db), axis=1)
    sigma_c = float(2.0 * np.mean(np.sum(dv[okv]*db[okv], axis=1)) /
                    max(np.mean(np.sum(dv[okv]**2, axis=1)) + np.mean(np.sum(db[okv]**2, axis=1)), 1e-12))

    # FOV metrics
    fov160 = float(((peak_phi < 160.0) & (peak_phi > 100.0)).mean())
    fov170 = float(((peak_phi < 170.0) & (peak_phi > 100.0)).mean())
    n_spi_over_qtn = float(np.nanmedian(dens / ne_qtn)) if np.isfinite(ne_qtn).sum() > 10 else np.nan

    # Bulk contiguous L2 3D VDF read (keep float32 in memory; single slices cast inside fitter)
    idx2 = np.where((day["t2"] >= ts) & (day["t2"] < te))[0]
    i2_0, i2_1 = int(idx2[0]), int(idx2[-1])
    t2w = day["t2"][i2_0:i2_1+1]
    c2 = day["c2"]
    ef_blk = np.asarray(c2.varget("EFLUX", startrec=i2_0, endrec=i2_1), dtype=np.float32)
    en_blk = np.asarray(c2.varget("ENERGY", startrec=i2_0, endrec=i2_1), dtype=np.float32)
    th_blk = np.asarray(c2.varget("THETA", startrec=i2_0, endrec=i2_1), dtype=np.float32)
    ph_blk = np.asarray(c2.varget("PHI", startrec=i2_0, endrec=i2_1), dtype=np.float32)

    # Direct per-slice 3D VDF core(+separated beam) fitting + unbiased zero-inclusive 2D gyrotropic RBF
    wp_l3_m = float(np.sqrt(2.0 * np.nanmedian(Tperp_l3) * QE / MP))
    wa_l3_m = float(np.sqrt(2.0 * np.nanmedian(Tpar_l3) * QE / MP))
    fit_1c, fit_bm, rbf_data, vdf_stats = viq.fit_3d_vdf_ensemble(
        ef_blk, en_blk, th_blk, ph_blk, t2w,
        t3w, vel_inst, b_inst, peak_phi,
        wp_l3_m, wa_l3_m, n0_cm3 * 1e6, vA_ms,
        phi_max=phi_max, n_slices_fit=40, n_slices_rbf=120,
    )
    del ef_blk, en_blk, th_blk, ph_blk
    gc.collect()
    n_vdf_used = vdf_stats["n_slices_rbf"]
    T_cp_eV = 0.5 * MP * fit_bm["w_c_perp"]**2 / QE
    T_ca_eV = 0.5 * MP * fit_bm["w_c_par"]**2 / QE
    T_c_tot_eV = (2.0 * T_cp_eV + T_ca_eV) / 3.0
    beta_p_core = float((n0_cm3 * 1e6) * (T_c_tot_eV * QE) / ((B0_nT * 1e-9)**2 / (2.0 * MU0)))
    beta_par_core = float((n0_cm3 * 1e6) * (T_ca_eV * QE) / ((B0_nT * 1e-9)**2 / (2.0 * MU0)))

    # Velocity grid (dv_kms resolution)
    nvp = int(round(600.0 / dv_kms)) + 1
    nvpa = int(round(1200.0 / dv_kms)) + 1
    vp_1d = np.linspace(0.0, 6e5, nvp)
    vpa_1d = np.linspace(-6e5, 6e5, nvpa)
    VP, VPA = np.meshgrid(vp_1d, vpa_1d, indexing="ij")
    f_bm, df_dvp_bm, df_dvpa_bm = viq.eval_bimax_f_and_grads(fit_bm, VP, VPA)
    f_1c, df_dvp_1c, df_dvpa_1c = viq.eval_bimax_f_and_grads(fit_1c, VP, VPA)
    f_rbf, df_dvp_rbf, df_dvpa_rbf = viq.reconstruct_rbf_vdf_from_binned(rbf_data, fit_bm, vp_1d, vpa_1d, smoothing=0.35)
    F_vperp = np.trapezoid(f_bm, vpa_1d, axis=1)

    # Process N_blocks independent ~56-s chunks (Morlet wavelet, Q_par_ICW, Q_SH_int/rms)
    chunk_len = int(56.0 * fs)
    n_ch = min(n_blocks, max(1, len(B) // chunk_len))
    starts = np.linspace(0, len(B) - chunk_len, n_ch, dtype=int)

    qbm_blk, qbm_ex_blk, qrbf_blk, qrbf_ex_blk, qpos_blk, qneg_blk = [], [], [], [], [], []
    qsh_int_blk, qsh_rms_blk, qsh_u_int_blk, qsh_u_rms_blk, qsh_rho_blk, vpk_blk, vpk_u_blk = [], [], [], [], [], [], []
    P_lh_blk_list, P_rh_blk_list = [], []
    P_tot_acc = P_lh_acc = P_rh_acc = P_par_acc = sig_acc = None
    P_par_lh_acc = P_par_rh_acc = sig_lh_num_acc = frac_lh_time_acc = None
    f_wav = None
    du_rms_acc = None
    f_sh_arr = None

    for s0 in starts:
        Bc = B[s0:s0+chunk_len]
        b0c = Bc.mean(axis=0); b0cn = float(np.linalg.norm(b0c)); bhc = b0c / b0cn
        rf = np.array([0.0,0.0,1.0]) if abs(bhc[2]) < 0.9 else np.array([0.0,1.0,0.0])
        e1c = np.cross(rf, bhc); e1c /= np.linalg.norm(e1c); e2c = np.cross(bhc, e1c)
        Bfc = np.column_stack([Bc @ e1c, Bc @ e2c, Bc @ bhc])

        fw, Wc, sBc = wsl.morlet_wavelet_fac(Bfc, fs, f_min=0.4, f_max=70.0, n_freqs=72)
        spec = wsl.extract_lh_icw_spectrum(fw, Wc, sBc, b0cn, vA_ms, Vsw_ms, np.radians(theta_VB_mean), sigma_thresh=0.7)
        # Background-subtracted excess LH spectrum (removes random unpolarized turbulent fluctuations)
        P_lh_ex = np.maximum(spec["P_LH_f"] - spec["P_RH_f"], 0.0)
        I_k_LH_ex = (P_lh_ex / (b0cn**2)) * spec["df_dk"]
        P_lh_blk_list.append(spec["P_LH_f"].copy())
        P_rh_blk_list.append(spec["P_RH_f"].copy())

        r_bm = viq.compute_parallel_q_icw(spec["k_par"], spec["I_k_LH"], b0cn, vA_ms, vp_1d, vpa_1d, df_dvp_bm, df_dvpa_bm, kdi_min=0.3, kdi_max=5.0)
        r_bm_ex = viq.compute_parallel_q_icw(spec["k_par"], I_k_LH_ex, b0cn, vA_ms, vp_1d, vpa_1d, df_dvp_bm, df_dvpa_bm, kdi_min=0.3, kdi_max=5.0)
        r_rbf = viq.compute_parallel_q_icw(spec["k_par"], spec["I_k_LH"], b0cn, vA_ms, vp_1d, vpa_1d, df_dvp_rbf, df_dvpa_rbf, kdi_min=0.3, kdi_max=5.0)
        r_rbf_ex = viq.compute_parallel_q_icw(spec["k_par"], I_k_LH_ex, b0cn, vA_ms, vp_1d, vpa_1d, df_dvp_rbf, df_dvpa_rbf, kdi_min=0.3, kdi_max=5.0)

        qbm_blk.append(r_bm["Q_net"])
        qbm_ex_blk.append(r_bm_ex["Q_net"])
        qrbf_blk.append(r_rbf["Q_net"])
        qrbf_ex_blk.append(r_rbf_ex["Q_net"])
        qpos_blk.append(r_bm_ex["Q_pos"])
        qneg_blk.append(r_bm_ex["Q_neg"])

        sh = wsl.stochastic_heating_5pt(Bc, fs, b0cn, n0_cm3, Vsw_ms, vA_ms, np.radians(theta_VB_mean),
                                        T_cp_eV, T_ca_eV, vperp_grid=vp_1d, F_vperp=F_vperp, norm_5pt=35.0)
        sh_u = wsl.stochastic_heating_5pt(Bc, fs, b0cn, n0_cm3, Vsw_ms, vA_ms, np.radians(theta_VB_mean),
                                          T_cp_eV, T_ca_eV, vperp_grid=vp_1d, F_vperp=F_vperp, norm_5pt=70.0)
        qsh_int_blk.append(sh["Q_SH_int"])
        qsh_rms_blk.append(sh["Q_SH_rms"])
        qsh_u_int_blk.append(sh_u["Q_SH_int"])
        qsh_u_rms_blk.append(sh_u["Q_SH_rms"])
        qsh_rho_blk.append(sh_u["Q_SH_rhoth_int"])
        vpk_blk.append(sh["v_peak_over_wperp"])
        vpk_u_blk.append(sh_u["v_peak_over_wperp"])

        if P_tot_acc is None:
            f_wav = fw
            P_tot_acc = spec["P_perp_tot"] + spec["P_par_tot"]
            P_lh_acc = spec["P_LH_f"].copy()
            P_rh_acc = spec["P_RH_f"].copy()
            P_par_acc = spec["P_par_tot"].copy()
            sig_acc = spec["sigma_B_mean"] * spec["P_perp_tot"]
            P_par_lh_acc = spec["P_par_LH_f"].copy()
            P_par_rh_acc = spec["P_par_RH_f"].copy()
            sig_lh_num_acc = spec["sig_B_LH_num"].copy()
            frac_lh_time_acc = spec["frac_LH_time"].copy()
            du_rms_acc = sh["du_rms"].copy()
            f_sh_arr = sh["f_arr"].copy()
        else:
            P_tot_acc += spec["P_perp_tot"] + spec["P_par_tot"]
            P_lh_acc += spec["P_LH_f"]
            P_rh_acc += spec["P_RH_f"]
            P_par_acc += spec["P_par_tot"]
            sig_acc += spec["sigma_B_mean"] * spec["P_perp_tot"]
            P_par_lh_acc += spec["P_par_LH_f"]
            P_par_rh_acc += spec["P_par_RH_f"]
            sig_lh_num_acc += spec["sig_B_LH_num"]
            frac_lh_time_acc += spec["frac_LH_time"]
            du_rms_acc += sh["du_rms"]

    P_tot_mean = P_tot_acc / n_ch
    P_lh_mean = P_lh_acc / n_ch
    P_rh_mean = P_rh_acc / n_ch
    P_par_mean = P_par_acc / n_ch
    P_perp_mean = np.maximum(P_tot_mean - P_par_mean, 1e-30)
    C_par_spec = P_par_mean / P_perp_mean
    sig_B_spec = sig_acc / np.maximum(P_perp_mean * n_ch, 1e-30)
    P_par_lh_mean = P_par_lh_acc / n_ch
    P_par_rh_mean = P_par_rh_acc / n_ch
    sig_lh_num_mean = sig_lh_num_acc / n_ch
    frac_lh_time_mean = frac_lh_time_acc / n_ch
    C_par_lh_filt_spec = P_par_lh_mean / np.maximum(P_lh_mean, 1e-30)
    sig_B_lh_filt_spec = sig_lh_num_mean / np.maximum(P_lh_mean, 1e-30)
    du_rms_mean = du_rms_acc / n_ch

    # Observed wave band properties around f_cp (0.4 - 2.5 f_cp)
    b_band = (f_wav >= max(0.4 * f_cp, 1.0)) & (f_wav <= min(2.5 * f_cp, 60.0))
    idx_pk_lh = np.argmax(sig_B_spec[b_band])
    f_lh_pk = float(f_wav[b_band][idx_pk_lh])
    sig_lh_pk = float(sig_B_spec[b_band][idx_pk_lh])
    # Power-weighted observed C_par and sigma_B in the LH-dominant band (0.6 - 2.0 f_cp)
    b_core = (f_wav >= 0.6 * f_cp) & (f_wav <= min(2.0 * f_cp, 55.0))
    w_bc = P_perp_mean[b_core] * np.gradient(f_wav[b_core])
    C_par_obs = float(np.sum(w_bc * C_par_spec[b_core]) / max(np.sum(w_bc), 1e-40))
    sig_B_obs = float(np.sum(w_bc * sig_B_spec[b_core]) / max(np.sum(w_bc), 1e-40))
    # Also C_par specifically at the LH peak (+-25% around f_lh_pk)
    b_pk = (f_wav >= 0.75 * f_lh_pk) & (f_wav <= 1.25 * f_lh_pk)
    C_par_at_pk = float(np.median(C_par_spec[b_pk]))
    frac_LH_band = float(np.trapezoid(P_lh_mean[b_band], f_wav[b_band]) /
                         max(np.trapezoid(P_tot_mean[b_band], f_wav[b_band]), 1e-40))
    frac_LH_time_pk = float(np.mean(frac_lh_time_mean[b_pk]))

    # Filtered observables measured on the EXACT SAME sigma_B^LH > 0.7 wavelet coefficients
    # used in the oblique heating integrals, weighted by P_LH_ex(f) df over [f_lo_int, f_hi_int]
    f_lo_int = max(0.30 * f_cp, 0.8)
    f_hi_int = min(4.0 * f_cp, 60.0)
    P_lh_ex_mean = np.maximum(P_lh_mean - P_rh_mean, 0.0)
    df_wav = np.gradient(f_wav)
    m_ex_f = (f_wav >= f_lo_int) & (f_wav <= f_hi_int) & (P_lh_ex_mean > 0)
    if m_ex_f.sum() >= 2:
        w_ex_f = P_lh_ex_mean[m_ex_f] * df_wav[m_ex_f]
        w_ex_sum = max(float(np.sum(w_ex_f)), 1e-40)
        C_par_lh_filt = float(np.sum(w_ex_f * C_par_lh_filt_spec[m_ex_f]) / w_ex_sum)
        sig_B_lh_filt = float(np.sum(w_ex_f * sig_B_lh_filt_spec[m_ex_f]) / w_ex_sum)
        C_par_lh_bgsub = float(np.sum(df_wav[m_ex_f] * (P_par_lh_mean[m_ex_f] - P_par_rh_mean[m_ex_f])) /
                               max(float(np.sum(df_wav[m_ex_f] * (P_lh_mean[m_ex_f] - P_rh_mean[m_ex_f]))), 1e-40))
    else:
        C_par_lh_filt = C_par_at_pk
        sig_B_lh_filt = sig_lh_pk
        C_par_lh_bgsub = C_par_at_pk
    C_par_lh_pk_filt = float(np.sum(df_wav[b_pk] * P_par_lh_mean[b_pk]) /
                             max(float(np.sum(df_wav[b_pk] * P_lh_mean[b_pk])), 1e-40))
    sig_B_lh_pk_filt = float(np.sum(df_wav[b_pk] * sig_lh_num_mean[b_pk]) /
                             max(float(np.sum(df_wav[b_pk] * P_lh_mean[b_pk])), 1e-40))

    # Gautam+2026 RTN reduced magnetic helicity sigma_m in dissipation band (0.5 - 2.5 f_cp)
    fw_rtn, PR = signal.welch(B[:,0]-B[:,0].mean(), fs=fs, nperseg=4096)
    _, PT = signal.welch(B[:,1]-B[:,1].mean(), fs=fs, nperseg=4096)
    _, PN = signal.welch(B[:,2]-B[:,2].mean(), fs=fs, nperseg=4096)
    _, PTN = signal.csd(B[:,1]-B[:,1].mean(), B[:,2]-B[:,2].mean(), fs=fs, nperseg=4096)
    sm_rtn_f = 2.0 * np.imag(PTN) / np.maximum(PR + PT + PN, 1e-30)
    mb_r = (fw_rtn >= 0.5 * f_cp) & (fw_rtn <= min(2.5 * f_cp, 55.0))
    sigma_m_peak = float(sm_rtn_f[mb_r][np.argmax(np.abs(sm_rtn_f[mb_r]))])
    sigma_m_avg = float(np.average(sm_rtn_f[mb_r], weights=(PR+PT+PN)[mb_r]))

    # Turbulent cascade rate (LET, Politano-Pouquet, von Karman) using spacecraft-frame Taylor lag
    casc = wsl.cascade_rate_pp_let(t3w, vel_rtn, B_spi, n0_cm3, Vsw_ms, lags_s=(10.0, 49.0, 120.0),
                                   vel_rel_rtn=vel_rel)

    # === EXACT HOT-PLASMA OBLIQUE CYCLOTRON & KAW QUASILINEAR ANALYSIS ===
    sp_list = ob.build_species_list(fit_bm, B0_nT, Te_eV=Te_eV)
    rho_i_m = fit_bm["w_c_perp"] / Omega_p
    di_m = vA_ms / Omega_p

    # Component A: Background-subtracted excess LH-polarized wave spectrum P_LH_ex(f) across [0.1..60 deg]
    # Component B: Residual oblique turbulent spectrum P_turb = max(P_tot - P_LH_ex, 0) across [45..86 deg]
    P_turb_mean = np.maximum(P_tot_mean - P_lh_ex_mean, 0.0)
    thetas_all = [0.1, 15.0, 30.0, 45.0, 60.0, 75.0, 82.0, 86.0]
    oblique_lh = {}
    oblique_turb = {}
    br_by_th = {}

    for th in thetas_all:
        kp_max = min(2.2, 3.8 * (di_m / max(rho_i_m, 1.0)) / max(np.tan(np.radians(th)), 1e-3))
        kpdi_grid = np.geomspace(min(0.04, 0.04 * kp_max), kp_max, 42)
        kdi_grid = kpdi_grid / np.cos(np.radians(th))
        br = ob.trace_alfven_icw_branch(th, kdi_grid, sp_list, B0_nT, vA_ms, n_max=n_max_bessel)
        br_by_th[th] = br

        if th <= 60.0:
            res_lh = ob.integrate_oblique_heating_from_psd(
                br, f_wav, P_lh_ex_mean, Vsw_ms, np.radians(theta_VB_mean), th,
                azim_sign=0.0, f_min_hz=f_lo_int, f_max_hz=f_hi_int
            )
            oblique_lh[str(th)] = res_lh
        if th >= 45.0:
            res_tb = ob.integrate_oblique_heating_from_psd(
                br, f_wav, P_turb_mean, Vsw_ms, np.radians(theta_VB_mean), th,
                azim_sign=0.0, f_min_hz=f_lo_int, f_max_hz=f_hi_int
            )
            oblique_turb[str(th)] = res_tb

    # Data-constrained best oblique angle theta_kB* for LH ICW component, fitted to observables
    # (C_par_lh_filt, sig_B_lh_filt) measured on the EXACT SAME sigma_B^LH > 0.7 wavelet coefficients
    # weighted by P_LH_ex(f) df over [f_lo_int, f_hi_int]. The polarization tolerance 0.15 equals half
    # the (0.7, 1.0] filtered domain width, balancing compressibility and polarization residuals.
    best_th_lh = 0.1
    best_err = 1e9
    for th in [0.1, 15.0, 30.0, 45.0, 60.0]:
        r = oblique_lh[str(th)]
        if np.isfinite(r["C_par_w"]) and np.isfinite(r["sigma_B_w"]):
            err = ((r["C_par_w"] - C_par_lh_filt) / max(C_par_lh_filt, 0.03))**2 + ((r["sigma_B_w"] - sig_B_lh_filt) / 0.15)**2
            if err < best_err:
                best_err = err
                best_th_lh = th
    # Angle where linear-mode sigma_B_w crosses the 0.70 wavelet filter threshold
    ths_lh_g = np.array([0.1, 15.0, 30.0, 45.0, 60.0])
    sigs_lh_g = np.array([oblique_lh[str(t)]["sigma_B_w"] for t in ths_lh_g])
    theta_sig07_deg = float(np.interp(0.7, sigs_lh_g[::-1], ths_lh_g[::-1]))

    # Critical-balance estimate of typical oblique KAW angle at f ~ f_cp:
    # tan(theta_CB) = k_perp / k_par = vA / du_rms(f_cp) -> theta_CB = arctan(vA / du_rms(f_cp))
    i_sh_fcp = int(np.argmin(np.abs(f_sh_arr - f_cp)))
    du_at_fcp = float(du_rms_mean[i_sh_fcp])
    theta_CB_rms = float(np.degrees(np.arctan2(vA_ms, max(du_at_fcp, 1.0))))
    # Pick closest precomputed turbulent KAW angle to theta_CB_rms (typically 82-86 deg!)
    th_kaw_rms = min([75.0, 82.0, 86.0], key=lambda x: abs(x - theta_CB_rms))

    # Block-bootstrap 95% CIs on key heating rates
    qbm_mean, qbm_lo, qbm_hi = bootstrap_ci(qbm_ex_blk, np.mean)
    qbm_raw_mean, qbm_raw_lo, qbm_raw_hi = bootstrap_ci(qbm_blk, np.mean)
    qbm_med, qbm_med_lo, qbm_med_hi = bootstrap_ci(qbm_ex_blk, np.median)
    qrbf_mean, qrbf_lo, qrbf_hi = bootstrap_ci(qrbf_ex_blk, np.mean)
    qsh_med, qsh_lo, qsh_hi = bootstrap_ci(qsh_u_int_blk, np.median)
    qsh_mean, _, _ = bootstrap_ci(qsh_u_int_blk, np.mean)
    qsh_rms_med, _, _ = bootstrap_ci(qsh_u_rms_blk, np.median)
    qsh_raw35_med, _, _ = bootstrap_ci(qsh_int_blk, np.median)
    frac_pos_blocks = float(np.mean(np.array(qbm_ex_blk) > 0))

    # Total oblique cyclotron heating estimate (data-constrained LH ICW + CB KAW n=+1/-1)
    Q_obl_LH_best = oblique_lh[str(best_th_lh)]["Q_p_pos1"] + oblique_lh[str(best_th_lh)]["Q_p_neg1"]
    Q_obl_LH_range = [oblique_lh[str(t)]["Q_p_pos1"] + oblique_lh[str(t)]["Q_p_neg1"] for t in [0.1, 15.0, 30.0, 45.0, 60.0]]
    Q_obl_LH_15_30 = [oblique_lh[str(t)]["Q_p_pos1"] + oblique_lh[str(t)]["Q_p_neg1"] for t in [15.0, 30.0]]
    Q_obl_KAW_cb = oblique_turb[str(th_kaw_rms)]["Q_p_pos1"] + oblique_turb[str(th_kaw_rms)]["Q_p_neg1"]
    Q_obl_KAW_75_86 = [oblique_turb[str(t)]["Q_p_pos1"] + oblique_turb[str(t)]["Q_p_neg1"] for t in [75.0, 82.0, 86.0]]
    Q_landau_p_cb = oblique_turb[str(th_kaw_rms)]["Q_p_0"] + oblique_lh[str(best_th_lh)]["Q_p_0"]
    Q_landau_e_cb = oblique_turb[str(th_kaw_rms)]["Q_e_tot"] + oblique_lh[str(best_th_lh)]["Q_e_tot"]

    # Block-bootstrap 95% CIs on hot-plasma oblique LH heating across ALL angles [0.1..60 deg]
    # Resamples the N_blk independent 56-s block spectra (P_LH_b, P_RH_b) and forms
    # P_LH_ex_boot = max(mean(P_LH) - mean(P_RH), 0), exactly matching the point estimator!
    th_vb_rad = np.radians(theta_VB_mean)
    P_lh_arr = np.asarray(P_lh_blk_list, dtype=float)
    P_rh_arr = np.asarray(P_rh_blk_list, dtype=float)
    n_b_ob = len(P_lh_arr)
    rng_ob = np.random.default_rng(42)
    idx_ob = rng_ob.integers(0, n_b_ob, size=(2000, n_b_ob)) if n_b_ob >= 2 else None
    for th in [0.1, 15.0, 30.0, 45.0, 60.0]:
        br_th = br_by_th[th]
        q_th_blk = []
        for ib in range(n_b_ob):
            p_ex_b = np.maximum(P_lh_arr[ib] - P_rh_arr[ib], 0.0)
            rb = ob.integrate_oblique_heating_from_psd(
                br_th, f_wav, p_ex_b, Vsw_ms, th_vb_rad, th,
                azim_sign=0.0, f_min_hz=f_lo_int, f_max_hz=f_hi_int
            )
            q_th_blk.append(rb["Q_p_pos1"] + rb["Q_p_neg1"])
        oblique_lh[str(th)]["Q_cyc_frac_pos_blocks"] = float(np.mean(np.array(q_th_blk) > 0))
        if n_b_ob >= 2:
            q_th_boot = np.empty(2000, dtype=float)
            for ib in range(2000):
                p_ex_bt = np.maximum(P_lh_arr[idx_ob[ib]].mean(axis=0) - P_rh_arr[idx_ob[ib]].mean(axis=0), 0.0)
                rbt = ob.integrate_oblique_heating_from_psd(
                    br_th, f_wav, p_ex_bt, Vsw_ms, th_vb_rad, th,
                    azim_sign=0.0, f_min_hz=f_lo_int, f_max_hz=f_hi_int
                )
                q_th_boot[ib] = rbt["Q_p_pos1"] + rbt["Q_p_neg1"]
            oblique_lh[str(th)]["Q_cyc_ci95"] = [float(np.percentile(q_th_boot, 2.5)), float(np.percentile(q_th_boot, 97.5))]
        else:
            q_pt = oblique_lh[str(th)]["Q_p_pos1"] + oblique_lh[str(th)]["Q_p_neg1"]
            oblique_lh[str(th)]["Q_cyc_ci95"] = [float(q_pt), float(q_pt)]
    br_best = br_by_th[best_th_lh]
    qobl_frac_pos = oblique_lh[str(best_th_lh)]["Q_cyc_frac_pos_blocks"]
    qobl_ci_lo, qobl_ci_hi = oblique_lh[str(best_th_lh)]["Q_cyc_ci95"]

    # Azimuthal Doppler bracket (c_az = 0.25, 1.0) & power-weighted gyrotropic integral (alpha=3.5) at theta_kB*
    r_c025 = ob.integrate_oblique_heating_from_psd(
        br_best, f_wav, P_lh_ex_mean, Vsw_ms, th_vb_rad, best_th_lh,
        azim_sign=-1.0, f_min_hz=f_lo_int, f_max_hz=f_hi_int
    )
    r_c100 = ob.integrate_oblique_heating_from_psd(
        br_best, f_wav, P_lh_ex_mean, Vsw_ms, th_vb_rad, best_th_lh,
        azim_sign=+1.0, f_min_hz=f_lo_int, f_max_hz=f_hi_int
    )
    Q_obl_LH_c025 = float(r_c025["Q_p_pos1"] + r_c025["Q_p_neg1"])
    Q_obl_LH_c100 = float(r_c100["Q_p_pos1"] + r_c100["Q_p_neg1"])

    # Exact gyrotropic (phi in [0, 2*pi)) forward-model outward integral (alpha=3.5) & sunward oblique check at theta_kB*
    ok_b = (br_best["ok"] > 0.5) & np.isfinite(br_best["omega_r"]) & (np.abs(br_best["gamma"]) < 0.35 * br_best["omega_r"])
    kp_b = br_best["k_par"][ok_b]; kperp_b = br_best["k_perp"][ok_b]; ktot_b = br_best["k_tot"][ok_b]
    wr_b = br_best["omega_r"][ok_b]; qcyc_b = br_best["q_p_pos1"][ok_b] + br_best["q_p_neg1"][ok_b]
    Vpar_b = Vsw_ms * np.cos(th_vb_rad); Vperp_b = Vsw_ms * np.sin(th_vb_rad)
    phis_g = np.linspace(0.0, 2.0 * np.pi, 72, endpoint=False)
    mf_g = (f_wav >= f_lo_int) & (f_wav <= f_hi_int) & (P_lh_ex_mean > 0)
    f_ev_g = f_wav[mf_g]; P_ev_g = P_lh_ex_mean[mf_g] * 1e-18
    num_g = np.zeros_like(f_ev_g); den_g = np.zeros_like(f_ev_g)
    sun_lh_az = 0; sun_rh_az = 0; sun_max_lh = 0.0; sun_max_rh = 0.0
    for phi in phis_g:
        fm_out = (wr_b + kp_b * Vpar_b + kperp_b * Vperp_b * np.cos(phi)) / (2.0 * np.pi)
        ord_o = np.argsort(fm_out); fm_s = fm_out[ord_o]; k_s = ktot_b[ord_o]; q_s = qcyc_b[ord_o]
        keep_o = np.concatenate([[True], np.diff(fm_s) > 0])
        fm_s, k_s, q_s = fm_s[keep_o], k_s[keep_o], q_s[keep_o]
        if len(fm_s) >= 2 and len(f_ev_g) >= 2:
            df_dk_s = np.gradient(fm_s, k_s)
            in_b = (f_ev_g >= fm_s[0]) & (f_ev_g <= fm_s[-1])
            if np.any(in_b):
                k_q = np.interp(f_ev_g[in_b], fm_s, k_s)
                q_q = np.interp(f_ev_g[in_b], fm_s, q_s)
                jac_q = np.maximum(np.interp(f_ev_g[in_b], fm_s, np.abs(df_dk_s)), 1e-30)
                w_q = (k_q**(-3.5)) / jac_q
                num_g[in_b] += q_q * w_q; den_g[in_b] += w_q
        fs_sun = (wr_b - kp_b * Vpar_b + kperp_b * Vperp_b * np.cos(phi)) / (2.0 * np.pi)
        sun_max_lh = max(sun_max_lh, float(np.max(fs_sun)) / f_cp)
        sun_max_rh = max(sun_max_rh, float(np.max(-fs_sun)) / f_cp)
        if np.any((fs_sun >= 0.75 * f_lh_pk) & (fs_sun <= 1.25 * f_lh_pk)):
            sun_lh_az += 1
        if np.any((-fs_sun >= 0.75 * f_lh_pk) & (-fs_sun <= 1.25 * f_lh_pk)):
            sun_rh_az += 1
    q_eff_g = np.where(den_g > 0, num_g / np.maximum(den_g, 1e-40), 0.0)
    Q_obl_LH_gyro_a35 = float(np.trapezoid(q_eff_g * P_ev_g, f_ev_g)) if len(f_ev_g) >= 2 else 0.0
    sunward_bounds["sunward_obl_lh_az_frac"] = float(sun_lh_az / len(phis_g))
    sunward_bounds["sunward_obl_rh_az_frac"] = float(sun_rh_az / len(phis_g))
    sunward_bounds["sunward_obl_max_lh_over_fcp"] = float(sun_max_lh)
    sunward_bounds["sunward_obl_max_rh_over_fcp"] = float(sun_max_rh)
    # Also evaluate sunward oblique LH/RH azimuth fraction at 30 deg (upper end of [15, 30] deg range)
    br_30 = br_by_th[30.0]
    ok_30 = (br_30["ok"] > 0.5) & np.isfinite(br_30["omega_r"]) & (np.abs(br_30["gamma"]) < 0.35 * br_30["omega_r"])
    kp_30 = br_30["k_par"][ok_30]; kperp_30 = br_30["k_perp"][ok_30]; wr_30 = br_30["omega_r"][ok_30]
    sun30_lh = sum(1 for phi in phis_g if np.any(((wr_30 - kp_30 * Vpar_b + kperp_30 * Vperp_b * np.cos(phi)) / (2.0 * np.pi) >= 0.75 * f_lh_pk) & ((wr_30 - kp_30 * Vpar_b + kperp_30 * Vperp_b * np.cos(phi)) / (2.0 * np.pi) <= 1.25 * f_lh_pk)))
    sun30_rh = sum(1 for phi in phis_g if np.any(((-(wr_30 - kp_30 * Vpar_b + kperp_30 * Vperp_b * np.cos(phi)) / (2.0 * np.pi)) >= 0.75 * f_lh_pk) & ((-(wr_30 - kp_30 * Vpar_b + kperp_30 * Vperp_b * np.cos(phi)) / (2.0 * np.pi)) <= 1.25 * f_lh_pk)))
    sunward_bounds["sunward_obl_30deg_lh_az_frac"] = float(sun30_lh / len(phis_g))
    sunward_bounds["sunward_obl_30deg_rh_az_frac"] = float(sun30_rh / len(phis_g))

    # Clean summary record
    rec = dict(
        name=name, date=dt, start=t_start, end=t_end,
        R_Rsun=float(np.nanmedian(sun_d)),
        pol_sign=pol_sign, pol_frac=pol_frac,
        B0_nT=B0_nT, n0_cm3=n0_cm3, n_src=n_src, Te_eV=Te_eV,
        vA_kms=vA_ms/1e3, Vsw_kms=Vsw_sc_ms/1e3, Vsw_sc_kms=Vsw_sc_ms/1e3,
        Vsw_sc_mag_med_kms=Vsw_sc_mag_med_ms/1e3,
        Vsw_inst_kms=Vsw_inst_ms/1e3, Vsw_sun_kms=V_sun_ms/1e3, Vsc_orbital_kms=Vsc_orb_ms/1e3,
        Vr_kms=Vr_kms, M_A=M_A, frac_MA_lt1=frac_MA_lt1,
        f_cp_Hz=f_cp, di_km=di_km,
        theta_VB_mean=theta_VB_sc_mean, theta_VB_sc_mean=theta_VB_sc_mean,
        theta_VB_sc_med=theta_VB_sc_med,
        theta_VB_inst_mean=theta_VB_inst_mean, theta_VB_sun_mean=theta_VB_sun_mean,
        sunward_bounds=sunward_bounds,
        sigma_c=sigma_c, sigma_m_peak=sigma_m_peak, sigma_m_avg=sigma_m_avg,
        fov160=fov160, fov170=fov170, phi_max_used=phi_max, n_spi_over_qtn=n_spi_over_qtn,
        n_vdf_used=n_vdf_used, A_l3_med=A_l3_med,
        vdf_fit=fit_bm, vdf_fit_1c=fit_1c, vdf_stats=vdf_stats,
        T_c_perp_eV=T_cp_eV, T_c_par_eV=T_ca_eV,
        beta_p_core=beta_p_core, beta_par_core=beta_par_core,
        f_lh_pk_Hz=f_lh_pk, sig_lh_pk=sig_lh_pk, sig_B_obs=sig_B_obs,
        C_par_obs=C_par_obs, C_par_at_pk=C_par_at_pk, frac_LH_band=frac_LH_band,
        frac_LH_time_pk=frac_LH_time_pk,
        sig_B_lh_filt=sig_B_lh_filt, C_par_lh_filt=C_par_lh_filt, C_par_lh_bgsub=C_par_lh_bgsub,
        sig_B_lh_pk_filt=sig_B_lh_pk_filt, C_par_lh_pk_filt=C_par_lh_pk_filt,
        theta_sig07_deg=theta_sig07_deg,
        Q_par_ICW_bm_mean=qbm_mean, Q_par_ICW_bm_ci95=[qbm_lo, qbm_hi],
        Q_par_ICW_raw_mean=qbm_raw_mean, Q_par_ICW_raw_ci95=[qbm_raw_lo, qbm_raw_hi],
        Q_par_ICW_bm_med=qbm_med, Q_par_ICW_bm_med_ci95=[qbm_med_lo, qbm_med_hi],
        Q_par_ICW_rbf_mean=qrbf_mean, Q_par_ICW_rbf_ci95=[qrbf_lo, qrbf_hi],
        Q_par_ICW_pos_mean=float(np.mean(qpos_blk)), Q_par_ICW_neg_mean=float(np.mean(qneg_blk)),
        frac_pos_blocks=frac_pos_blocks,
        Q_SH_int_med=qsh_med, Q_SH_int_ci95=[qsh_lo, qsh_hi], Q_SH_int_mean=qsh_mean,
        Q_SH_raw35_med=qsh_raw35_med,
        Q_SH_rms_med=qsh_rms_med, Q_SH_rhoth_med=float(np.median(qsh_rho_blk)),
        v_peak_SH_over_wperp=float(np.nanmedian(vpk_u_blk)),
        v_peak_SH_raw35_over_wperp=float(np.nanmedian(vpk_blk)),
        spec_compact=dict(
            f_wav=f_wav.tolist(), P_tot=P_tot_mean.tolist(), P_lh=P_lh_mean.tolist(),
            P_lh_ex=P_lh_ex_mean.tolist(), P_rh=P_rh_mean.tolist(),
            C_par=C_par_spec.tolist(), sig_B=sig_B_spec.tolist(),
            C_par_lh_filt=C_par_lh_filt_spec.tolist(), sig_B_lh_filt=sig_B_lh_filt_spec.tolist(),
        ),
        cascade=casc,
        best_th_lh_deg=best_th_lh, theta_CB_rms_deg=theta_CB_rms, th_kaw_rms_deg=th_kaw_rms,
        Q_obl_LH_best=float(Q_obl_LH_best),
        Q_obl_LH_best_ci95=[qobl_ci_lo, qobl_ci_hi],
        Q_obl_LH_frac_pos_blocks=qobl_frac_pos,
        Q_obl_LH_best_c025=Q_obl_LH_c025,
        Q_obl_LH_best_c100=Q_obl_LH_c100,
        Q_obl_LH_best_gyro_a35=Q_obl_LH_gyro_a35,
        Q_obl_LH_15_30_min=float(np.nanmin(Q_obl_LH_15_30)),
        Q_obl_LH_15_30_max=float(np.nanmax(Q_obl_LH_15_30)),
        Q_obl_LH_min=float(np.nanmin(Q_obl_LH_range)),
        Q_obl_LH_max=float(np.nanmax(Q_obl_LH_range)),
        Q_obl_KAW_cb=float(Q_obl_KAW_cb),
        Q_obl_KAW_min=float(np.nanmin(Q_obl_KAW_75_86)),
        Q_obl_KAW_max=float(np.nanmax(Q_obl_KAW_75_86)),
        Q_obl_ICW_tot_best=float(Q_obl_LH_best + Q_obl_KAW_cb),
        Q_landau_p_cb=float(Q_landau_p_cb),
        Q_landau_e_cb=float(Q_landau_e_cb),
        oblique_lh=oblique_lh,
        oblique_turb=oblique_turb,
        wall_s=time.time() - t0,
    )

    # Print crisp one-line summary
    eps_ref = casc["eps_LET_med"]
    print(f"{name:14s} | R={rec['R_Rsun']:4.1f} Ma={M_A:.2f} bp={beta_p_core:.3f} Ac={fit_bm['A_core']:4.2f} "
          f"bm={fit_bm['n_beam_frac']*100:4.1f}% | sBfilt={sig_B_lh_filt:+.2f}(pk={sig_lh_pk:+.2f}) Cfilt={C_par_lh_filt:.3f} | "
          f"Qpar(bm)={qbm_mean:+.2e}[{qbm_lo:+.1e},{qbm_hi:+.1e}] (rbf={qrbf_mean:+.2e}) | "
          f"Qobl_LH({best_th_lh:2.0f}d)={Q_obl_LH_best:+.2e} Qobl_KAW({th_kaw_rms:2.0f}d)={Q_obl_KAW_cb:+.2e} | "
          f"QSH={qsh_med:.2e} LET={eps_ref:.2e} | "
          f"Qpar/LET={qbm_mean/eps_ref:+.3f} Qobl/LET={(Q_obl_LH_best+Q_obl_KAW_cb)/eps_ref:+.3f} QSH/LET={qsh_med/eps_ref:.2f} [{rec['wall_s']:.1f}s]",
          flush=True)
    return rec


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", default="psp_cache")
    args = ap.parse_args()
    t_all = time.time()
    cache_cdf = {}
    results = []
    for row in INTERVALS:
        rec = analyze_interval(*row, cache_cdf=cache_cdf, dv_kms=2.0, n_max_bessel=8, base_dir=args.cache_dir)
        results.append(rec)

    out_path = os.path.join(args.cache_dir, "survey_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {len(results)} interval results to {out_path} in {time.time()-t_all:.1f}s")


if __name__ == "__main__":
    main()
