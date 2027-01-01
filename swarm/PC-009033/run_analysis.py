#!/usr/bin/env python3
"""
Master statistical and selection-bias analysis for PC-009033:
"Possible preferred orbital planes within the central arcsecond of the Galactic Center"

Executes Modules 1-7 + convergence checks and saves structured results to
results_summary.json.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_analysis.py
"""
import csv
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy import stats

import orbit_geom as og

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "data"
OUT_JSON = HERE / "results_summary.json"

KAPPA_GRID = np.array([1.0, 2.0, 4.0, 7.0, 12.0, 20.0, 35.0])
RMS_BANDWIDTHS_DEG = [15.0, 20.0, 25.0, 30.0]


def load_csv(name):
    rows = []
    with open(DATA_DIR / name, newline="") as f:
        for r in csv.DictReader(f):
            out = {}
            for k, v in r.items():
                try:
                    out[k] = float(v)
                except ValueError:
                    out[k] = v
            rows.append(out)
    return rows


def extract_normals(rows):
    return og.orbit_normals([r["i_deg"] for r in rows], [r["Omega_deg"] for r in rows])


# ===========================================================================
# MODULE 1: Coordinate & Benchmark Verification
# ===========================================================================

def run_module1(g17, ali, cons):
    og.run_unit_tests()
    pa_gp, pa_ngp = og.galactic_plane_pa_deg()

    # 1a. Replicate Gillessen+2017 CWD 8 stars angular separation from (Om=104, i=126)
    u_cwd = og.orbit_normals([126.0], [104.0])[0]
    cwd_rows = [r for r in g17 if int(r["is_cwd"]) == 1]
    L_cwd = extract_normals(cwd_rows)
    ang_cwd = np.rad2deg(np.arccos(np.clip(L_cwd @ u_cwd, -1.0, 1.0)))

    # 1b. Compare Ali+2020 Table 4-5 Phi vs Thiele-Innes projected major axis PA and Omega mod 180
    dm_list, dom_list = [], []
    # Also compute 3D axial distance of every Ali+2020 star to Ali Black/Red plane normals
    u_black = og.edge_on_plane_normal(0.0)    # N-S edge-on plane
    u_red = og.edge_on_plane_normal(90.0)     # E-W edge-on plane
    ang_to_assigned = {"Black": [], "Red": []}
    face_on_misassigned = []
    for r in ali:
        pa_maj = og.projected_ellipse_pa_deg(r["e"], r["i_deg"], r["Omega_deg"], r["omega_deg"])
        phi = r["Phi_deg"] % 180.0
        dm = abs((phi - pa_maj + 90.0) % 180.0 - 90.0)
        dom = abs((phi - (r["Omega_deg"] % 180.0) + 90.0) % 180.0 - 90.0)
        dm_list.append(dm)
        dom_list.append(dom)
        L = og.orbit_normals([r["i_deg"]], [r["Omega_deg"]])[0]
        u_ass = u_black if r["ali_disk"] == "Black" else u_red
        ang_plane = float(np.rad2deg(np.arccos(min(1.0, abs(float(np.dot(L, u_ass)))))))
        ang_to_assigned[r["ali_disk"]].append(ang_plane)
        if abs(r["i_deg"] - 90.0) > 40.0:
            face_on_misassigned.append(dict(
                star=r["star"], ali_disk=r["ali_disk"], i_ali=r["i_deg"],
                Omega_ali=r["Omega_deg"], Phi_ali=r["Phi_deg"], ang_to_assigned_deg=round(ang_plane, 1),
            ))

    # Check S2 specifically in Consensus2022
    s2 = next(r for r in cons if r["star"] == "S2")
    L_s2 = og.orbit_normals([s2["i_deg"]], [s2["Omega_deg"]])[0]
    s2_ang_black = float(np.rad2deg(np.arccos(abs(float(np.dot(L_s2, u_black))))))
    s2_ang_red = float(np.rad2deg(np.arccos(abs(float(np.dot(L_s2, u_red))))))

    # Expected mean axial distance to nearest of two orthogonal axes under isotropy
    rng_iso = np.random.default_rng(1)
    L_iso = og.sample_isotropic_normals(rng_iso, 1, 200000)[0]
    iso_min_ang = np.rad2deg(np.arccos(np.maximum(np.abs(L_iso @ u_black), np.abs(L_iso @ u_red))))

    res = dict(
        pa_gp_deg=round(pa_gp, 3),
        pa_ngp_deg=round(pa_ngp, 3),
        gp_plus_minus_45_pa_deg=[round((pa_gp - 45.0) % 180.0, 2), round((pa_gp + 45.0) % 180.0, 2)],
        cwd8_mean_sep_deg=round(float(np.mean(ang_cwd)), 2),
        cwd8_std_sep_deg=round(float(np.std(ang_cwd, ddof=1)), 2),
        ali_phi_vs_pa_maj_median_deg=round(float(np.median(dm_list)), 2),
        ali_phi_vs_pa_maj_mean_deg=round(float(np.mean(dm_list)), 2),
        ali_phi_vs_Omega_median_deg=round(float(np.median(dom_list)), 2),
        ali_black_mean_3d_sep_deg=round(float(np.mean(ang_to_assigned["Black"])), 2),
        ali_red_mean_3d_sep_deg=round(float(np.mean(ang_to_assigned["Red"])), 2),
        isotropic_expected_nearest_of_2_ortho_deg=round(float(np.mean(iso_min_ang)), 2),
        s2_ang_to_black_red_deg=[round(s2_ang_black, 2), round(s2_ang_red, 2)],
        face_on_in_ali_disks=face_on_misassigned,
    )
    print("\n=== MODULE 1: COORDINATE & BENCHMARK VERIFICATION ===")
    print(f"  Galactic plane PA at Sgr A*: {res['pa_gp_deg']} deg E of N -> GP+/-45 axes: {res['gp_plus_minus_45_pa_deg']} deg")
    print(f"  Gillessen+17 CWD (8 stars) sep from (Om=104, i=126): {res['cwd8_mean_sep_deg']} +/- {res['cwd8_std_sep_deg']} deg (pub: 12.0 +/- 3.8 deg)")
    print(f"  Ali+20 Phi vs Thiele-Innes PA_maj: median {res['ali_phi_vs_pa_maj_median_deg']} deg (mean {res['ali_phi_vs_pa_maj_mean_deg']} deg)")
    print(f"  Mean 3D axial sep from assigned Ali plane: Black={res['ali_black_mean_3d_sep_deg']} deg, Red={res['ali_red_mean_3d_sep_deg']} deg (isotropic nearest of 2 ortho = {res['isotropic_expected_nearest_of_2_ortho_deg']} deg)")
    print(f"  S2 3D axial angle from Black/Red normals: {res['s2_ang_to_black_red_deg']} deg")
    print(f"  Nearly face-on stars (|i-90|>40 deg) placed into Ali's edge-on disks: {len(face_on_misassigned)}")
    return res


# ===========================================================================
# MODULE 2: Exact Mathematical Audit of Ali+2020 Circular Tests + 73 Linear Stars
# ===========================================================================

def run_module2(ali, ali_lin, rng):
    print("\n=== MODULE 2: AUDIT OF ALI+2020 CIRCULAR TESTS & 73 LINEAR STARS ===")
    phi_all = np.array([r["Phi_deg"] for r in ali])
    phi_nocwd = np.array([r["Phi_deg"] for r in ali if int(r["is_cwd"]) == 0])
    om_nocwd = np.array([r["Omega_deg"] for r in ali if int(r["is_cwd"]) == 0])
    phi_lin = np.array([r["Phi_deg"] for r in ali_lin])

    # Verify Rao antipodal identity on Ali's exact 39 PAs
    phi_dup78 = np.concatenate([np.mod(phi_all, 360.0), np.mod(phi_all + 180.0, 360.0)])
    u_dup78 = og.rao_spacing_U(phi_dup78)
    u_ax39 = og.rao_spacing_U(np.mod(2.0 * phi_all, 360.0))
    u_ax32 = og.rao_spacing_U(np.mod(2.0 * phi_nocwd, 360.0))
    u_om32 = og.rao_spacing_U(np.mod(2.0 * om_nocwd, 360.0))
    u_lin73_ax = og.rao_spacing_U(np.mod(2.0 * phi_lin, 360.0))
    u_lin73_dir = og.rao_spacing_U(np.mod(phi_lin, 360.0))

    assert abs(u_dup78 - u_ax39) < 1e-11

    # Exact MC calibration for Rao U at multiple N_MC sizes (convergence check!)
    conv_sizes = [10000, 50000, 100000, 250000]
    rao_conv = {}
    rao_results = {}
    cases = [
        ("Ali39_buggy_N78_indep", u_dup78, 78),
        ("Ali39_exact_axial_N39", u_ax39, 39),
        ("Ali32_noCWD_axial_N32", u_ax32, 32),
        ("Ali32_noCWD_Omega_N32", u_om32, 32),
        ("Ali73_linear_axial_N73", u_lin73_ax, 73),
        ("Ali73_linear_directed_N73", u_lin73_dir, 73),
    ]
    # Draw largest batch (250k) per distinct N and take nested prefixes for exact convergence table
    null_cache = {}
    for n in sorted(set(c[2] for c in cases)):
        # Chunk to keep RAM < 200 MB
        vals = []
        rem = max(conv_sizes)
        while rem > 0:
            bs = min(25000, rem)
            ang = rng.uniform(0.0, 360.0, size=(bs, n))
            vals.append(og.rao_spacing_U_batch(ang))
            rem -= bs
        null_cache[n] = np.concatenate(vals)

    for label, u_obs, n in cases:
        sims_all = null_cache[n]
        conv_row = {}
        for nmc in conv_sizes:
            s = sims_all[:nmc]
            conv_row[str(nmc)] = dict(
                p=round(float(np.mean(s >= u_obs)), 5),
                crit99=round(float(np.percentile(s, 99.0)), 2),
                crit95=round(float(np.percentile(s, 95.0)), 2),
            )
        rao_conv[label] = conv_row
        s100 = sims_all[:100000]
        rao_results[label] = dict(
            N_null=n,
            U_deg=round(u_obs, 2),
            crit95=round(float(np.percentile(s100, 95.0)), 2),
            crit99=round(float(np.percentile(s100, 99.0)), 2),
            p_100k=round(float(np.mean(s100 >= u_obs)), 5),
            p_250k=round(float(np.mean(sims_all >= u_obs)), 5),
        )
        print(f"  Rao {label:26s}: U={u_obs:6.2f}, crit99={rao_results[label]['crit99']:6.2f}, p(100k)={rao_results[label]['p_100k']:.4f}, p(250k)={rao_results[label]['p_250k']:.4f}")

    # Hodges-Ajne audit:
    # 1) Antipodal 78 angles in radians -> m = 39 (exact p = 1.0)
    m_dup78 = og.hodges_ajne_m(np.deg2rad(phi_dup78))
    p_dup78 = og.hodges_ajne_p_exact(m_dup78, 78)
    # 2) Proper axial doubled angles 2*Phi (radians) for N=39 and N=32 no-CWD
    m_ax39 = og.hodges_ajne_m(np.deg2rad(2.0 * phi_all))
    p_ax39 = og.hodges_ajne_p_exact(m_ax39, 39)
    m_ax32 = og.hodges_ajne_m(np.deg2rad(2.0 * phi_nocwd))
    p_ax32 = og.hodges_ajne_p_exact(m_ax32, 32)
    m_lin73 = og.hodges_ajne_m(np.deg2rad(2.0 * phi_lin))
    p_lin73 = og.hodges_ajne_p_exact(m_lin73, 73)
    # 3) Demonstrate what happens if raw DEGREES are mistakenly fed into a radian-expecting Hodges-Ajne
    m_deg_bug = og.hodges_ajne_m(phi_dup78)  # mod 2*pi wraps degrees pseudo-randomly; check unmodded [-180,180] too!
    # Also check Ali's 4-fold (two orthogonal disks) harmonic on 39, 32, and 73 linear stars!
    ray_summary = {}
    for lbl, arr in [("Ali39_Phi", phi_all), ("Ali32_noCWD_Phi", phi_nocwd),
                     ("Ali32_noCWD_Omega", om_nocwd), ("Ali73_linear_Phi", phi_lin)]:
        r1 = og.rayleigh_m(arr, m=1)
        r2 = og.rayleigh_m(arr, m=2)
        r4 = og.rayleigh_m(arr, m=4)
        # Signed alignment with Ali's 0/90 axes: cos(4*phi) > 0 at 0/90, < 0 at 45/135
        c4_ali = float(np.mean(np.cos(4.0 * np.deg2rad(arr))))
        z_c4_ali = c4_ali * math.sqrt(2.0 * len(arr))
        # Signed alignment with exact GP +/- 45 deg (PA = -13.6, +76.4 -> 4*PA = -54.4 deg)
        pa_gp, _ = og.galactic_plane_pa_deg()
        phi_gp45 = pa_gp - 45.0
        c4_gp = float(np.mean(np.cos(4.0 * np.deg2rad(arr - phi_gp45))))
        z_c4_gp = c4_gp * math.sqrt(2.0 * len(arr))
        ray_summary[lbl] = dict(
            N=len(arr),
            m1_p=round(r1["p"], 4), m2_p=round(r2["p"], 4), m2_phase=round(r2["phase_deg"], 1),
            m4_p=round(r4["p"], 4), m4_phase=round(r4["phase_deg"], 1),
            mean_cos4_AliNS=round(c4_ali, 4), z_cos4_AliNS=round(z_c4_ali, 2),
            mean_cos4_GP45=round(c4_gp, 4), z_cos4_GP45=round(z_c4_gp, 2),
        )
        print(f"  Rayleigh {lbl:20s} (N={len(arr):2d}): m2 p={r2['p']:.4f} (ph={r2['phase_deg']:5.1f}), m4 p={r4['p']:.4f} (ph={r4['phase_deg']:4.1f}), <cos4(Ali)>={c4_ali:+.3f} (z={z_c4_ali:+.2f}), <cos4(GP45)>={c4_gp:+.3f} (z={z_c4_gp:+.2f})")

    print(f"  Hodges-Ajne: antipodal 78 -> m={m_dup78} (exact p={p_dup78:.4f}); axial 2*Phi N=39 -> m={m_ax39} (p={p_ax39:.4f}); no-CWD N=32 -> m={m_ax32} (p={p_ax32:.4f}); linear N=73 -> m={m_lin73} (p={p_lin73:.4f})")

    return dict(
        rao_results=rao_results,
        rao_convergence=rao_conv,
        hodges_ajne=dict(
            antipodal_78=dict(m=m_dup78, p=round(p_dup78, 5)),
            axial_39=dict(m=m_ax39, p=round(p_ax39, 5)),
            axial_32_noCWD=dict(m=m_ax32, p=round(p_ax32, 5)),
            axial_73_linear=dict(m=m_lin73, p=round(p_lin73, 5)),
        ),
        rayleigh_harmonics=ray_summary,
    )


# ===========================================================================
# MODULE 3: Unified 3D Axial (RP^2) Test Battery Across All Catalogs & Strata
# ===========================================================================

def build_rp2_null_cache(Ns, rng, n_mc_fast=100000, n_mc_kde=10000, grid_M=400, kde_rms_deg=20.0):
    """
    Precompute exact isotropic Monte Carlo null distributions for every unique
    sample size N across all tests so all p-values are exact and fast.
    """
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)
    grid = og.fibonacci_hemisphere(grid_M)
    kap_kde = og.kappa_for_rms_angle_deg(kde_rms_deg)
    Gdot = np.abs(grid @ grid.T)
    ortho_mask = Gdot <= math.sin(math.radians(8.0))
    sep_mask = Gdot <= math.cos(math.radians(45.0))

    # Free edge-on orthogonal angle grid: 12 angles in [0, 90) deg (step 7.5 deg)
    edge_angles = np.linspace(0.0, 82.5, 12)
    edge_u1 = np.array([og.edge_on_plane_normal(a) for a in edge_angles])
    edge_u2 = np.array([og.edge_on_plane_normal(a + 90.0) for a in edge_angles])

    cache = {}
    for N in sorted(set(Ns)):
        # 1. Fast tests (Bingham, C4, <|cos i|>): n_mc_fast = 100k in chunks of 25k
        bing_list, c4_list, mci_list = [], [], []
        rem = n_mc_fast
        while rem > 0:
            bs = min(25000, rem)
            Lb = og.sample_isotropic_normals(rng, bs, N)
            bing_list.append(og.bingham_S_batch(Lb))
            c4_list.append(og.hexadecapole_C4_batch(Lb))
            mci_list.append(np.mean(np.abs(Lb[:, :, 2]), axis=1))
            rem -= bs

        # 2. LRT + KDE tests: n_mc_kde = 10k in chunks of 2000
        lrt_eq_list, lrt_freew_list, lrt_edge_list = [], [], []
        d1_list, d2o_list, d2s_list = [], [], []
        rem = n_mc_kde
        while rem > 0:
            bs = min(2000, rem)
            Lb = og.sample_isotropic_normals(rng, bs, N)
            lrt_eq_list.append(og.two_watson_lrt_batch(Lb, u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14))
            lrt_freew_list.append(og.two_watson_lrt_batch(Lb, u_black, u_red, KAPPA_GRID, w_fixed=None, n_em=14))
            best_ef = np.zeros(bs)
            for k in range(len(edge_angles)):
                val = og.two_watson_lrt_batch(Lb, edge_u1[k], edge_u2[k], KAPPA_GRID, w_fixed=0.5, n_em=10)
                best_ef = np.maximum(best_ef, val)
            lrt_edge_list.append(best_ef)
            d1, d2o, d2s = og.axial_kde_peaks_batch(Lb, grid, kap_kde, ortho_mask, sep_mask)
            d1_list.append(d1); d2o_list.append(d2o); d2s_list.append(d2s)
            rem -= bs

        cache[N] = dict(
            bing=np.concatenate(bing_list),
            c4=np.concatenate(c4_list),
            mci=np.concatenate(mci_list),
            lrt_eq=np.concatenate(lrt_eq_list),
            lrt_freew=np.concatenate(lrt_freew_list),
            lrt_edge=np.concatenate(lrt_edge_list),
            d1=np.concatenate(d1_list),
            d2o=np.concatenate(d2o_list),
            d2s=np.concatenate(d2s_list),
        )
    return cache, grid, kap_kde, edge_angles


def evaluate_sample(name, rows, null_cache, grid, kap_kde, edge_angles):
    N = len(rows)
    L = extract_normals(rows)
    nc = null_cache[N]

    pa_gp, _ = og.galactic_plane_pa_deg()
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)
    u_gp1 = og.edge_on_plane_normal((pa_gp - 45.0) % 180.0)
    u_gp2 = og.edge_on_plane_normal((pa_gp + 45.0) % 180.0)

    # 1. Bingham S (l=2) & Hexadecapole C4 (l=4)
    S_b, evals = og.bingham_S(L)
    p_bing = float(np.mean(nc["bing"] >= S_b))
    c4_val = og.hexadecapole_C4(L)
    p_c4 = float(np.mean(nc["c4"] >= c4_val))

    # 2. Targeted Ali Two-Watson LRT (both Ali N-S/E-W and exact GP+/-45)
    lrt_ali_eq = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
    lrt_ali_fw = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=None)
    lrt_gp_eq = og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)
    lrt_gp_fw = og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=None)
    p_ali_eq = float(np.mean(nc["lrt_eq"] >= lrt_ali_eq["lrt"]))
    p_ali_fw = float(np.mean(nc["lrt_freew"] >= lrt_ali_fw["lrt"]))
    p_gp_eq = float(np.mean(nc["lrt_eq"] >= lrt_gp_eq["lrt"]))
    p_gp_fw = float(np.mean(nc["lrt_freew"] >= lrt_gp_fw["lrt"]))

    # 3. Free edge-on orthogonal angle LRT
    best_ef = dict(lrt=-1.0, phi0_deg=0.0, f_hat=0.0, kappa_hat=1.0)
    for a in edge_angles:
        res_a = og.two_watson_loglik_ratio(L, og.edge_on_plane_normal(a), og.edge_on_plane_normal(a + 90.0), KAPPA_GRID, w_fixed=0.5)
        if res_a["lrt"] > best_ef["lrt"]:
            best_ef = dict(lrt=res_a["lrt"], phi0_deg=float(a), f_hat=res_a["f_hat"], kappa_hat=res_a["kappa_hat"])
    p_edge_free = float(np.mean(nc["lrt_edge"] >= best_ef["lrt"]))

    # 4. Blind RP^2 Axial KDE peaks (look-elsewhere corrected)
    kde = og.axial_kde_peaks(L, grid, kap_kde)
    p_d1 = float(np.mean(nc["d1"] >= kde["D1"]))
    p_d2o = float(np.mean(nc["d2o"] >= kde["D2_ort"]))
    p_d2s = float(np.mean(nc["d2s"] >= kde["D2_sep"]))

    # 5. 1D marginals: <|cos i|>, KS vs sin(i), Omega m=2 & m=4 (unweighted and sin^2 i weighted)
    inc_rad = np.deg2rad([r["i_deg"] for r in rows])
    Om_deg = np.array([r["Omega_deg"] for r in rows])
    ci_abs = np.abs(np.cos(inc_rad))
    mci = float(np.mean(ci_abs))
    z_mci = (0.5 - mci) / (1.0 / math.sqrt(12.0 * N))
    p_mci_edge = float(np.mean(nc["mci"] <= mci))
    p_mci_2s = float(np.mean(np.abs(nc["mci"] - 0.5) >= abs(mci - 0.5)))
    u_sin = 0.5 * (1.0 - np.cos(inc_rad))
    ks_sin = stats.kstest(u_sin, "uniform")

    r2_om = og.rayleigh_m(Om_deg, m=2)
    r4_om = og.rayleigh_m(Om_deg, m=4)
    w_s2 = np.sin(inc_rad) ** 2
    r4_om_w = og.rayleigh_m(Om_deg, m=4, weights=w_s2)

    out = dict(
        name=name, N=N,
        evals=[round(float(x), 3) for x in evals],
        S_bing=round(S_b, 2), p_bing=round(p_bing, 4),
        C4=round(c4_val, 4), p_C4=round(p_c4, 4),
        lrt_ali_eq=round(lrt_ali_eq["lrt"], 2), f_ali_eq=round(lrt_ali_eq["f_hat"], 2), p_ali_eq=round(p_ali_eq, 4),
        lrt_ali_fw=round(lrt_ali_fw["lrt"], 2), f_ali_fw=round(lrt_ali_fw["f_hat"], 2), w_ali_fw=round(lrt_ali_fw["w_hat"], 2), p_ali_fw=round(p_ali_fw, 4),
        lrt_gp45_eq=round(lrt_gp_eq["lrt"], 2), p_gp45_eq=round(p_gp_eq, 4),
        lrt_gp45_fw=round(lrt_gp_fw["lrt"], 2), p_gp45_fw=round(p_gp_fw, 4),
        lrt_edge_free=round(best_ef["lrt"], 2), phi0_edge_free=round(best_ef["phi0_deg"], 1), p_edge_free=round(p_edge_free, 4),
        kde_D1=round(kde["D1"], 2), p_kde_D1=round(p_d1, 4), kde_axis1=[round(x, 3) for x in kde["axis1"]],
        kde_D2ort=round(kde["D2_ort"], 2), p_kde_D2ort=round(p_d2o, 4),
        kde_D2sep=round(kde["D2_sep"], 2), p_kde_D2sep=round(p_d2s, 4),
        mean_abs_cos_i=round(mci, 3), z_edge=round(z_mci, 2), p_mci_edge=round(p_mci_edge, 4), p_mci_2s=round(p_mci_2s, 4),
        ks_sini_p=round(float(ks_sin.pvalue), 4),
        om_m2_p=round(r2_om["p"], 4), om_m4_p=round(r4_om["p"], 4), om_m4_phase=round(r4_om["phase_deg"], 1),
        om_m4_w_p=round(r4_om_w["p"], 4), om_m4_w_phase=round(r4_om_w["phase_deg"], 1),
    )
    return out


def run_module3(g17, ali, vf22, cons, p_short, p24, rng):
    print("\n=== MODULE 3: UNIFIED 3D AXIAL (RP^2) TEST BATTERY ===")
    cons_plus = cons + p_short

    # Attach G17 spectral type to Ali stars for early/late stratification
    g17_sp = {r["star"]: r["sp_type"] for r in g17}
    for r in ali:
        r["sp_type"] = g17_sp.get(r["star"], "u")

    samples = [
        ("Ali20_ALL", ali),
        ("Ali20_noCWD7", [r for r in ali if int(r["is_cwd"]) == 0]),
        ("G17_ALL", g17),
        ("G17_noCWD8", [r for r in g17 if int(r["is_cwd"]) == 0]),
        ("G17_noCWD8_bound", [r for r in g17 if int(r["is_cwd"]) == 0 and int(r["is_bound"]) == 1]),
        ("G17_noCWD8_early", [r for r in g17 if int(r["is_cwd"]) == 0 and r["sp_type"] == "e"]),
        ("G17_noCWD8_late", [r for r in g17 if int(r["is_cwd"]) == 0 and r["sp_type"] == "l"]),
        ("G17_noCWD8_a<0.5", [r for r in g17 if int(r["is_cwd"]) == 0 and 0 < r["a_as"] < 0.5]),
        ("G17_noCWD8_a>=0.5", [r for r in g17 if int(r["is_cwd"]) == 0 and (r["a_as"] >= 0.5 or r["a_as"] < 0)]),
        ("G17_noCWD8_a<1.0", [r for r in g17 if int(r["is_cwd"]) == 0 and 0 < r["a_as"] < 1.0]),
        ("vF22_ALL_young", vf22),
        ("vF22_noCWD_young", [r for r in vf22 if int(r["is_cwd"]) == 0]),
        ("Consensus22_ALL", cons),
        ("Consensus22_noCWD8", [r for r in cons if int(r["is_cwd"]) == 0]),
        ("Consensus22_noCWD8_bound", [r for r in cons if int(r["is_cwd"]) == 0 and int(r["is_bound"]) == 1]),
        ("Consensus22_noCWD8_noS5", [r for r in cons if int(r["is_cwd"]) == 0 and r["star"] != "S5"]),
        ("Consensus22_noCWD8_early", [r for r in cons if int(r["is_cwd"]) == 0 and r["sp_type"] == "e"]),
        ("Consensus22_noCWD8_late", [r for r in cons if int(r["is_cwd"]) == 0 and r["sp_type"] == "l"]),
        ("Consensus22_noCWD8_a<0.5", [r for r in cons if int(r["is_cwd"]) == 0 and 0 < r["a_as"] < 0.5]),
        ("Consensus22_noCWD8_a>=0.5", [r for r in cons if int(r["is_cwd"]) == 0 and (r["a_as"] >= 0.5 or r["a_as"] < 0)]),
        ("Consensus22_noCWD8_a<1.0", [r for r in cons if int(r["is_cwd"]) == 0 and 0 < r["a_as"] < 1.0]),
        ("Consensus22+PShort_noCWD", [r for r in cons_plus if int(r["is_cwd"]) == 0]),
        ("Consensus22+PShort_a<0.5", [r for r in cons_plus if int(r["is_cwd"]) == 0 and 0 < r["a_as"] < 0.5]),
        ("Peissker24_Dusty_ALL", p24),
        ("Peissker24_Dusty_a<1.5", [r for r in p24 if r["a_as"] < 1.5]),
    ]

    Ns = [len(rows) for _, rows in samples]
    t0 = time.time()
    null_cache, grid, kap_kde, edge_angles = build_rp2_null_cache(Ns, rng, n_mc_fast=100000, n_mc_kde=10000, grid_M=400, kde_rms_deg=20.0)
    print(f"  Built exact MC null cache for {len(set(Ns))} sample sizes in {time.time() - t0:.1f}s", flush=True)

    results = {}
    hdr = f"{'Sample':26s} {'N':>2s} | {'p_Bing':>6s} {'p_C4':>6s} | {'p_AliEq':>7s} {'p_AliFW':>7s} {'p_GP45':>6s} {'p_EdFr':>6s} | {'p_D1':>6s} {'p_D2o':>6s} | {'<|ci|>':>6s} {'z_ci':>5s} | {'Om_m4p':>6s} {'ph4':>4s}"
    print(hdr)
    print("-" * len(hdr))
    for name, rows in samples:
        r = evaluate_sample(name, rows, null_cache, grid, kap_kde, edge_angles)
        results[name] = r
        print(f"{name:26s} {r['N']:2d} | {r['p_bing']:6.4f} {r['p_C4']:6.4f} | {r['p_ali_eq']:7.4f} {r['p_ali_fw']:7.4f} {r['p_gp45_eq']:6.4f} {r['p_edge_free']:6.4f} | {r['p_kde_D1']:6.4f} {r['p_kde_D2ort']:6.4f} | {r['mean_abs_cos_i']:6.3f} {r['z_edge']:+5.2f} | {r['om_m4_p']:6.4f} {r['om_m4_phase']:4.1f}")

    # Special inspection of Peissker+2024 dusty objects: where does their best plane normal point?
    L_d = extract_normals(p24)
    u_cwd = og.orbit_normals([126.0], [104.0])[0]
    u_red = og.edge_on_plane_normal(90.0)
    u_black = og.edge_on_plane_normal(0.0)
    T_d = (L_d.T @ L_d) / len(L_d)
    ev_d, evec_d = np.linalg.eigh(T_d)
    prin_d = evec_d[:, 2]  # principal axial normal of dusty objects
    if prin_d[2] > 0:
        prin_d = -prin_d  # align with clockwise hemisphere for comparison
    inc_d_prin = float(np.rad2deg(np.arccos(prin_d[2])))
    om_d_prin = float(np.rad2deg(np.arctan2(prin_d[0], -prin_d[1])) % 360.0)
    ang_d_cwd = float(np.rad2deg(np.arccos(abs(float(np.dot(prin_d, u_cwd))))))
    ang_d_red = float(np.rad2deg(np.arccos(abs(float(np.dot(prin_d, u_red))))))
    ang_d_black = float(np.rad2deg(np.arccos(abs(float(np.dot(prin_d, u_black))))))
    # Also compute mean & RMS separation of the 13 dusty objects from CWD vs Red vs principal axis
    sep_d_cwd = np.rad2deg(np.arccos(np.clip(np.abs(L_d @ u_cwd), 0, 1)))
    sep_d_red = np.rad2deg(np.arccos(np.clip(np.abs(L_d @ u_red), 0, 1)))
    sep_d_prin = np.rad2deg(np.arccos(np.clip(np.abs(L_d @ prin_d), 0, 1)))
    # Also check Peissker+2024 published PA vs Thiele-Innes PA_maj!
    dusty_pa_diffs = []
    for r in p24:
        pm = og.projected_ellipse_pa_deg(r["e"], r["i_deg"], r["Omega_deg"], r["omega_deg"])
        dm = abs(((r["PA_pub_deg"] % 180.0) - pm + 90.0) % 180.0 - 90.0)
        dusty_pa_diffs.append(dm)

    dusty_diag = dict(
        principal_axis_i_deg=round(inc_d_prin, 1),
        principal_axis_Omega_deg=round(om_d_prin, 1),
        principal_axis_sep_from_CWD_deg=round(ang_d_cwd, 1),
        principal_axis_sep_from_Red_deg=round(ang_d_red, 1),
        principal_axis_sep_from_Black_deg=round(ang_d_black, 1),
        mean_sep_to_CWD_deg=round(float(np.mean(sep_d_cwd)), 1),
        mean_sep_to_Red_deg=round(float(np.mean(sep_d_red)), 1),
        mean_sep_to_prin_deg=round(float(np.mean(sep_d_prin)), 1),
        dusty_pa_vs_thiele_innes_median_deg=round(float(np.median(dusty_pa_diffs)), 1),
    )
    print(f"\n  [Dusty 13 autopsy] Principal axial plane: (i={inc_d_prin:.1f}, Om={om_d_prin:.1f}); sep from CWD={ang_d_cwd:.1f} deg, from Red={ang_d_red:.1f} deg, from Black={ang_d_black:.1f} deg; mean |angle| to Red={dusty_diag['mean_sep_to_Red_deg']} deg, CWD={dusty_diag['mean_sep_to_CWD_deg']} deg, prin={dusty_diag['mean_sep_to_prin_deg']} deg.")

    # KDE bandwidth & grid convergence table on Consensus22_noCWD8 (N=33) and G17_noCWD8 (N=32)
    kde_sens = {}
    for target_name, target_rows in [("Consensus22_noCWD8", [r for r in cons if int(r["is_cwd"]) == 0]),
                                     ("G17_noCWD8", [r for r in g17 if int(r["is_cwd"]) == 0])]:
        Lt = extract_normals(target_rows)
        Nt = len(target_rows)
        sens_rows = []
        for bw in RMS_BANDWIDTHS_DEG:
            kap_b = og.kappa_for_rms_angle_deg(bw)
            for gM in ([400, 800] if bw == 20.0 else [400]):
                gr = og.fibonacci_hemisphere(gM)
                Gdot = np.abs(gr @ gr.T)
                omask = Gdot <= math.sin(math.radians(8.0))
                smask = Gdot <= math.cos(math.radians(45.0))
                obs = og.axial_kde_peaks(Lt, gr, kap_b)
                # 10k MC for sensitivity table
                d1s, d2os, d2ss = [], [], []
                for _ in range(5):
                    Lb = og.sample_isotropic_normals(rng, 2000, Nt)
                    a1, a2, a3 = og.axial_kde_peaks_batch(Lb, gr, kap_b, omask, smask)
                    d1s.append(a1); d2os.append(a2); d2ss.append(a3)
                d1s = np.concatenate(d1s); d2os = np.concatenate(d2os); d2ss = np.concatenate(d2ss)
                sens_rows.append(dict(
                    bw_rms_deg=bw, kappa=round(kap_b, 2), grid_M=gM,
                    D1=round(obs["D1"], 3), p_D1=round(float(np.mean(d1s >= obs["D1"])), 4),
                    D2ort=round(obs["D2_ort"], 3), p_D2ort=round(float(np.mean(d2os >= obs["D2_ort"])), 4),
                    D2sep=round(obs["D2_sep"], 3), p_D2sep=round(float(np.mean(d2ss >= obs["D2_sep"])), 4),
                ))
        kde_sens[target_name] = sens_rows

    # MC convergence table for Bingham, C4, and Targeted LRT on Consensus22_noCWD8 (N=33)
    L33 = extract_normals([r for r in cons if int(r["is_cwd"]) == 0])
    S33, _ = og.bingham_S(L33)
    C33 = og.hexadecapole_C4(L33)
    lrt33 = og.two_watson_loglik_ratio(L33, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
    # Run one size BEYOND 100k -> 250k for Bingham & C4, and beyond 20k -> 50k for LRT
    mc_conv_3d = {}
    b250, c250 = [], []
    for _ in range(10):
        Lb = og.sample_isotropic_normals(rng, 25000, 33)
        b250.append(og.bingham_S_batch(Lb))
        c250.append(og.hexadecapole_C4_batch(Lb))
    b250 = np.concatenate(b250); c250 = np.concatenate(c250)
    for nmc in [10000, 50000, 100000, 250000]:
        mc_conv_3d[f"fast_{nmc}"] = dict(
            p_bing=round(float(np.mean(b250[:nmc] >= S33)), 5),
            p_C4=round(float(np.mean(c250[:nmc] >= C33)), 5),
        )
    lrt50 = []
    for _ in range(25):
        Lb = og.sample_isotropic_normals(rng, 2000, 33)
        lrt50.append(og.two_watson_lrt_batch(Lb, u_black, u_red, KAPPA_GRID, w_fixed=0.5))
    lrt50 = np.concatenate(lrt50)
    for nmc in [5000, 10000, 20000, 50000]:
        mc_conv_3d[f"lrt_{nmc}"] = dict(p_ali_eq=round(float(np.mean(lrt50[:nmc] >= lrt33)), 5))
    print(f"  [Convergence N=33] p_Bing(10k/50k/100k/250k) = {[mc_conv_3d[f'fast_{k}']['p_bing'] for k in [10000,50000,100000,250000]]}")
    print(f"  [Convergence N=33] p_C4  (10k/50k/100k/250k) = {[mc_conv_3d[f'fast_{k}']['p_C4'] for k in [10000,50000,100000,250000]]}")
    print(f"  [Convergence N=33] p_LRT (5k/10k/20k/50k)    = {[mc_conv_3d[f'lrt_{k}']['p_ali_eq'] for k in [5000,10000,20000,50000]]}")

    return dict(
        samples=results,
        dusty_autopsy=dusty_diag,
        kde_sensitivity=kde_sens,
        mc_convergence_N33=mc_conv_3d,
    )


# ===========================================================================
# MODULE 4: Exact Frequentist Upper Bounds & Power on Two-Plane Fraction f_plane(Delta_theta)
# ===========================================================================

def profile_ll_single_f(L, u1, u2, kap, f_grid, w_fixed=0.5):
    """Evaluate log-likelihood at fixed (u1, u2, kap) across f_grid."""
    M = float(og.watson_M(kap))
    d1 = np.exp(kap * (L @ u1) ** 2) / M
    d2 = np.exp(kap * (L @ u2) ** 2) / M
    dmix = w_fixed * d1 + (1.0 - w_fixed) * d2
    lls = np.array([float(np.sum(np.log((1.0 - f) + f * dmix))) for f in f_grid])
    return lls


def run_module4(g17, cons, p_short, rng):
    print("\n=== MODULE 4: EXACT FREQUENTIST UPPER BOUNDS & POWER ON f_plane(Delta_theta) ===")
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)
    pa_gp, _ = og.galactic_plane_pa_deg()
    u_gp1 = og.edge_on_plane_normal((pa_gp - 45.0) % 180.0)
    u_gp2 = og.edge_on_plane_normal((pa_gp + 45.0) % 180.0)

    rms_list = [10.0, 15.0, 20.0, 25.0, 30.0]
    f_grid = np.linspace(0.0, 1.0, 41)  # step 0.025

    datasets = [
        ("G17_noCWD8", [r for r in g17 if int(r["is_cwd"]) == 0]),
        ("Consensus22_noCWD8", [r for r in cons if int(r["is_cwd"]) == 0]),
        ("Consensus22_noCWD8_early", [r for r in cons if int(r["is_cwd"]) == 0 and r["sp_type"] == "e"]),
        ("Consensus22+PShort_noCWD", [r for r in (cons + p_short) if int(r["is_cwd"]) == 0]),
    ]

    bounds = {}
    power_table = {}

    for dname, rows in datasets:
        L = extract_normals(rows)
        N = len(rows)
        bounds[dname] = {}
        print(f"\n  Dataset: {dname} (N={N})")
        print(f"    {'RMS[deg]':>8s} {'kappa':>6s} | {'f_hat(Ali)':>10s} {'f_90(Ali)':>9s} {'f_95(Ali)':>9s} | {'f_hat(GP45)':>11s} {'f_95(GP45)':>10s}")
        for rms_deg in rms_list:
            kap = og.kappa_for_rms_angle_deg(rms_deg)
            M_k = float(og.watson_M(kap))

            # Observed profile likelihood for Ali N-S/E-W and GP+/-45 (w=0.5)
            ll_ali = profile_ll_single_f(L, u_black, u_red, kap, f_grid, w_fixed=0.5)
            ll_gp = profile_ll_single_f(L, u_gp1, u_gp2, kap, f_grid, w_fixed=0.5)
            fhat_ali = float(f_grid[int(np.argmax(ll_ali))])
            fhat_gp = float(f_grid[int(np.argmax(ll_gp))])
            q_obs_ali = 2.0 * (np.max(ll_ali) - ll_ali)  # test stat q(f) = 2[ll(f_hat) - ll(f)]
            q_obs_gp = 2.0 * (np.max(ll_gp) - ll_gp)

            # Exact MC Neyman/Feldman-Cousins calibration for each candidate true f on a coarse grid (step 0.05)
            f_cal_grid = np.linspace(0.0, 1.0, 21)
            n_cal = 2000
            p_val_ali = []
            p_val_gp = []
            for idx_fc, f_true in enumerate(f_cal_grid):
                idx_fg = idx_fc * 2  # matches f_grid (step 0.025)
                # Simulate n_cal datasets of size N from (1-f_true)*iso + f_true*0.5*(W(u1)+W(u2))
                # Pre-generate sufficient isotropic and Watson samples
                n_tot = n_cal * N
                is_plane = rng.uniform(0.0, 1.0, size=n_tot) < f_true
                n_p = int(np.sum(is_plane))
                n_i = n_tot - n_p
                L_sim = np.empty((n_tot, 3), dtype=float)
                if n_i > 0:
                    L_sim[~is_plane] = og.sample_isotropic_normals(rng, 1, n_i)[0]
                if n_p > 0:
                    which = rng.uniform(0.0, 1.0, size=n_p) < 0.5
                    n_p1 = int(np.sum(which))
                    n_p2 = n_p - n_p1
                    Lp = np.empty((n_p, 3), dtype=float)
                    if n_p1 > 0:
                        Lp[which] = og.sample_watson_axis(rng, u_black, kap, n_p1)
                    if n_p2 > 0:
                        Lp[~which] = og.sample_watson_axis(rng, u_red, kap, n_p2)
                    L_sim[is_plane] = Lp
                L_sim = L_sim.reshape(n_cal, N, 3)

                # Evaluate q_sim(f_true) = 2 * [max_f ll(f) - ll(f_true)]
                d1 = np.exp(kap * (L_sim[:, :, 1] ** 2)) / M_k  # u_black = (0, -1, 0)
                d2 = np.exp(kap * (L_sim[:, :, 0] ** 2)) / M_k  # u_red = (1, 0, 0)
                dmix = 0.5 * (d1 + d2)  # (n_cal, N)
                # Compute ll(f_true)
                ll_true = np.sum(np.log((1.0 - f_true) + f_true * dmix), axis=1)
                # Compute exact max_f ll(f) via vectorized concave derivative bisection
                f_hat_sim, ll_max = og._solve_1d_mix_batch(np.ones_like(dmix), dmix, n_bisect=28)
                ll_max = np.maximum(0.0, ll_max)
                # One-sided upper-limit test statistic (Cowan+2011 q_mu): 0 if f_hat > f_true else 2*(ll_max - ll_true)
                q_sim = np.where(f_hat_sim > f_true, 0.0, np.maximum(0.0, 2.0 * (ll_max - ll_true)))

                q_obs_a = 0.0 if fhat_ali > f_true else float(q_obs_ali[idx_fg])
                q_obs_g = 0.0 if fhat_gp > f_true else float(q_obs_gp[idx_fg])
                p_val_ali.append(float(np.mean(q_sim >= q_obs_a)))
                p_val_gp.append(float(np.mean(q_sim >= q_obs_g)))

            def interp_ul(f_arr, p_arr, alpha, fhat_val):
                # Find largest f >= fhat_val where p >= alpha (with linear interpolation on descending tail)
                for k in range(len(f_arr) - 1):
                    if f_arr[k] >= fhat_val and p_arr[k] >= alpha and p_arr[k + 1] < alpha:
                        frac = (p_arr[k] - alpha) / max(1e-12, p_arr[k] - p_arr[k + 1])
                        return float(f_arr[k] + frac * (f_arr[k + 1] - f_arr[k]))
                return 1.0 if p_arr[-1] >= alpha else float(f_arr[0])

            f90_a = interp_ul(f_cal_grid, p_val_ali, 0.10, fhat_ali)
            f95_a = interp_ul(f_cal_grid, p_val_ali, 0.05, fhat_ali)
            f95_g = interp_ul(f_cal_grid, p_val_gp, 0.05, fhat_gp)

            bounds[dname][str(int(rms_deg))] = dict(
                rms_deg=rms_deg, kappa=round(kap, 2),
                f_hat_ali=round(fhat_ali, 3), f90_ali=round(f90_a, 3), f95_ali=round(f95_a, 3),
                f_hat_gp45=round(fhat_gp, 3), f95_gp45=round(f95_g, 3),
            )
            print(f"    {rms_deg:8.1f} {kap:6.2f} | {fhat_ali:10.3f} {f90_a:9.3f} {f95_a:9.3f} | {fhat_gp:11.3f} {f95_g:10.3f}")

    # Power analysis for N=33 (Consensus22_noCWD8) and N=40 (+PeisskerShort) using targeted Ali LRT
    print("\n  Detection power P(p_Ali_eq < 0.01) and P(p_Ali_eq < 0.05) for N=33:")
    for N_pow in [33, 40]:
        # Null 95% and 99% critical values of targeted Ali LRT (w=0.5)
        Lb0 = og.sample_isotropic_normals(rng, 10000, N_pow)
        null_lrt = og.two_watson_lrt_batch(Lb0, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
        c95 = float(np.percentile(null_lrt, 95.0))
        c99 = float(np.percentile(null_lrt, 99.0))
        pt = {}
        for rms_deg in [15.0, 20.0, 25.0]:
            kap = og.kappa_for_rms_angle_deg(rms_deg)
            pt[str(int(rms_deg))] = {}
            for f_true in [0.3, 0.5, 0.7, 0.9, 1.0]:
                n_s = 1500
                n_tot = n_s * N_pow
                is_p = rng.uniform(0, 1, n_tot) < f_true
                np_cnt = int(np.sum(is_p))
                Ls = np.empty((n_tot, 3))
                if n_tot - np_cnt > 0:
                    Ls[~is_p] = og.sample_isotropic_normals(rng, 1, n_tot - np_cnt)[0]
                if np_cnt > 0:
                    w1 = rng.uniform(0, 1, np_cnt) < 0.5
                    n1 = int(np.sum(w1)); n2 = np_cnt - n1
                    Lp = np.empty((np_cnt, 3))
                    if n1 > 0:
                        Lp[w1] = og.sample_watson_axis(rng, u_black, kap, n1)
                    if n2 > 0:
                        Lp[~w1] = og.sample_watson_axis(rng, u_red, kap, n2)
                    Ls[is_p] = Lp
                Ls = Ls.reshape(n_s, N_pow, 3)
                lrt_s = og.two_watson_lrt_batch(Ls, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
                p05 = float(np.mean(lrt_s >= c95))
                p01 = float(np.mean(lrt_s >= c99))
                pt[str(int(rms_deg))][str(f_true)] = dict(power_p05=round(p05, 3), power_p01=round(p01, 3))
                if N_pow == 33:
                    print(f"    N=33 RMS={rms_deg:4.1f} deg, f={f_true:.1f}: P(p<0.05)={p05:.3f}, P(p<0.01)={p01:.3f}")
        power_table[f"N{N_pow}"] = pt

    return dict(upper_bounds=bounds, power=power_table)


# ===========================================================================
# MODULE 5: Forward-Modeled Isotropic Selection Simulation (Edge-on |cos i| Bias!)
# ===========================================================================

def simulate_selection(rng, n_sim, gamma, e_mode="thermal", a_min=0.10, a_max=5.0,
                       T_obs=20.0, n_ep=21, sigma_pos_mas=0.5, R_fov_as=1.0, snr_acc_min=8.0,
                       fov_mode="mid"):
    """
    Forward-model an isotropic 3D Keplerian cluster around Sgr A* through
    projected FOV + astrometric quadratic-acceleration detection (Gillessen+2017 / Burkert+2024).

    Density cusp n(r) propto r^{-gamma} -> semi-major axis pdf dN/da propto a^{2 - gamma}.
    """
    # Sample semi-major axis a in [a_min, a_max] with pdf propto a^alpha, alpha = 2 - gamma
    alpha = 2.0 - gamma
    u_a = rng.uniform(0.0, 1.0, size=n_sim)
    if abs(alpha + 1.0) < 1e-6:
        a = a_min * (a_max / a_min) ** u_a
    else:
        p = alpha + 1.0
        a = (a_min**p + u_a * (a_max**p - a_min**p)) ** (1.0 / p)

    # Sample eccentricity e
    u_e = rng.uniform(0.0, 1.0, size=n_sim)
    if e_mode == "thermal":
        e = np.sqrt(u_e)           # p(e) = 2e
    elif e_mode == "superthermal":
        e = u_e ** (1.0 / 2.6)     # p(e) propto e^1.6
    elif e_mode == "uniform":
        e = u_e
    else:
        raise ValueError(e_mode)
    e = np.clip(e, 0.0, 0.995)

    # Isotropic orbital orientation
    cos_i = rng.uniform(-1.0, 1.0, size=n_sim)
    sin_i = np.sqrt(np.maximum(0.0, 1.0 - cos_i * cos_i))
    Om = rng.uniform(0.0, 2.0 * np.pi, size=n_sim)
    om = rng.uniform(0.0, 2.0 * np.pi, size=n_sim)
    M0 = rng.uniform(0.0, 2.0 * np.pi, size=n_sim)

    # Perifocal sky coefficients (North=X, East=Y):
    cO, sO = np.cos(Om), np.sin(Om)
    co, so = np.cos(om), np.sin(om)
    Px = cO * co - sO * so * cos_i
    Py = sO * co + cO * so * cos_i
    Qx = -cO * so - sO * co * cos_i
    Qy = -sO * so + cO * co * cos_i

    # Observation epochs centered at t=0: t in [-T/2, +T/2]
    ts = np.linspace(-0.5 * T_obs, 0.5 * T_obs, n_ep)
    # Exact OLS weights for quadratic term c2 in y(t) = c0 + c1*t + 0.5*c2*t^2:
    # Since ts is symmetric around 0, t^2 orthogonal to t; let u_k = 0.5*(t_k^2 - <t^2>).
    u_t = 0.5 * (ts**2 - np.mean(ts**2))
    w_acc = u_t / np.sum(u_t**2)  # c2_hat = sum(w_acc * y(t_k))
    sigma_acc_as_yr2 = (sigma_pos_mas * 1e-3) * math.sqrt(float(np.sum(w_acc**2)))

    # Process in chunks to keep RAM < 300 MB
    n_mean = np.sqrt(og.GM_AS3_YR2 / (a**3))
    fac = np.sqrt(1.0 - e * e)
    acc_x = np.empty(n_sim, dtype=float)
    acc_y = np.empty(n_sim, dtype=float)
    r_mid = np.empty(n_sim, dtype=float)
    r_min = np.empty(n_sim, dtype=float)
    r_max = np.empty(n_sim, dtype=float)

    chunk = 40000
    for i0 in range(0, n_sim, chunk):
        i1 = min(n_sim, i0 + chunk)
        # shape (C, n_ep)
        M_t = M0[i0:i1, None] + n_mean[i0:i1, None] * ts[None, :]
        e_c = e[i0:i1, None]
        E_t = og.solve_kepler_vec(M_t, e_c, n_iter=5)
        cE = np.cos(E_t) - e_c
        sE = fac[i0:i1, None] * np.sin(E_t)
        a_c = a[i0:i1, None]
        x_t = a_c * (cE * Px[i0:i1, None] + sE * Qx[i0:i1, None])
        y_t = a_c * (cE * Py[i0:i1, None] + sE * Qy[i0:i1, None])
        r_t = np.hypot(x_t, y_t)
        acc_x[i0:i1] = x_t @ w_acc
        acc_y[i0:i1] = y_t @ w_acc
        r_mid[i0:i1] = r_t[:, n_ep // 2]
        r_min[i0:i1] = np.min(r_t, axis=1)
        r_max[i0:i1] = np.max(r_t, axis=1)

    snr_acc = np.hypot(acc_x, acc_y) / sigma_acc_as_yr2
    if fov_mode == "mid":
        in_fov = r_mid < R_fov_as
    elif fov_mode == "any":
        in_fov = r_min < R_fov_as
    elif fov_mode == "all":
        in_fov = r_max < R_fov_as
    else:
        raise ValueError(fov_mode)

    # Also exclude unresolvably confused stars right on Sgr A* (< 20 mas throughout)
    sel = in_fov & (snr_acc >= snr_acc_min) & (r_max > 0.02)
    abs_ci = np.abs(cos_i[sel])
    a_sel = a[sel]
    Om_sel = np.rad2deg(Om[sel])

    def stats_sub(mask):
        n_s = int(np.sum(mask))
        if n_s < 10:
            return dict(n=n_s, mean_abs_ci=None, frac_lt_03=None)
        ci_m = abs_ci[mask]
        return dict(
            n=n_s,
            mean_abs_ci=round(float(np.mean(ci_m)), 4),
            se_mean=round(float(np.std(ci_m) / math.sqrt(n_s)), 4),
            median_abs_ci=round(float(np.median(ci_m)), 4),
            frac_edge_70_110=round(float(np.mean(ci_m < math.cos(math.radians(70.0)))), 4),
        )

    r2_om = og.rayleigh_m(Om_sel, m=2)
    r4_om = og.rayleigh_m(Om_sel, m=4)

    return dict(
        n_sim=n_sim, n_sel=int(np.sum(sel)), sel_frac=round(float(np.mean(sel)), 4),
        all=stats_sub(np.ones(len(a_sel), dtype=bool)),
        a_lt_05=stats_sub(a_sel < 0.5),
        a_05_15=stats_sub((a_sel >= 0.5) & (a_sel < 1.5)),
        a_ge_15=stats_sub(a_sel >= 1.5),
        a_ge_05=stats_sub(a_sel >= 0.5),
        om_m2_p=round(r2_om["p"], 4),
        om_m4_p=round(r4_om["p"], 4),
        abs_ci_sample=abs_ci,
        a_sel_sample=a_sel,
    )


def run_module5(g17, cons, rng):
    print("\n=== MODULE 5: FORWARD-MODELED ISOTROPIC SELECTION SIMULATION ===")
    t0 = time.time()

    # Baseline early-type (gamma=2.8) and late-type (gamma=1.2) cusps at N_sim=200,000
    base_early = simulate_selection(rng, 200000, gamma=2.8, e_mode="thermal", R_fov_as=1.0, snr_acc_min=8.0)
    base_late = simulate_selection(rng, 200000, gamma=1.2, e_mode="thermal", R_fov_as=1.0, snr_acc_min=8.0)

    print(f"  [Baseline T=20yr, R_FOV=1.0'', SNR>=8, sig=0.5mas] ({time.time()-t0:.1f}s)")
    print(f"    Early cusp (gamma=2.8): <|cos i|> all={base_early['all']['mean_abs_ci']:.4f}, a<0.5''={base_early['a_lt_05']['mean_abs_ci']:.4f}, a>=0.5''={base_early['a_ge_05']['mean_abs_ci']:.4f}, Om m4 p={base_early['om_m4_p']:.3f}")
    print(f"    Late  cusp (gamma=1.2): <|cos i|> all={base_late['all']['mean_abs_ci']:.4f}, a<0.5''={base_late['a_lt_05']['mean_abs_ci']:.4f}, a>=0.5''={base_late['a_ge_05']['mean_abs_ci']:.4f}, Om m4 p={base_late['om_m4_p']:.3f}")

    # Test observed <|cos i|> and KS against selection-weighted isotropic null!
    obs_vs_sel = {}
    for label, rows, sim_obj in [
        ("G17_noCWD8_early", [r for r in g17 if int(r["is_cwd"]) == 0 and r["sp_type"] == "e"], base_early),
        ("G17_noCWD8_late", [r for r in g17 if int(r["is_cwd"]) == 0 and r["sp_type"] == "l"], base_late),
        ("Consensus22_noCWD8_early", [r for r in cons if int(r["is_cwd"]) == 0 and r["sp_type"] == "e"], base_early),
        ("Consensus22_noCWD8_late", [r for r in cons if int(r["is_cwd"]) == 0 and r["sp_type"] == "l"], base_late),
        ("Consensus22_noCWD8_a<0.5", [r for r in cons if int(r["is_cwd"]) == 0 and 0 < r["a_as"] < 0.5], base_early),
        ("Consensus22_noCWD8_a>=0.5", [r for r in cons if int(r["is_cwd"]) == 0 and (r["a_as"] >= 0.5 or r["a_as"] < 0)], base_late),
    ]:
        obs_ci = np.abs(np.cos(np.deg2rad([r["i_deg"] for r in rows])))
        if "a<0.5" in label:
            pool = sim_obj["abs_ci_sample"][sim_obj["a_sel_sample"] < 0.5]
        elif "a>=0.5" in label:
            pool = sim_obj["abs_ci_sample"][sim_obj["a_sel_sample"] >= 0.5]
        else:
            pool = sim_obj["abs_ci_sample"]
        ks_sel = stats.ks_2samp(obs_ci, pool)
        # Bootstrap exact p-value of observed mean |cos i| under selection pool
        idx_b = rng.integers(0, len(pool), size=(20000, len(obs_ci)))
        sim_means = np.mean(pool[idx_b], axis=1)
        p_mean_le = float(np.mean(sim_means <= np.mean(obs_ci)))
        p_mean_2s = float(np.mean(np.abs(sim_means - np.mean(pool)) >= abs(np.mean(obs_ci) - np.mean(pool))))
        obs_vs_sel[label] = dict(
            N=len(obs_ci),
            obs_mean_abs_ci=round(float(np.mean(obs_ci)), 3),
            sel_mean_abs_ci=round(float(np.mean(pool)), 3),
            p_mean_edge_vs_sel=round(p_mean_le, 4),
            p_mean_2s_vs_sel=round(p_mean_2s, 4),
            ks_p_vs_sel=round(float(ks_sel.pvalue), 4),
        )
        print(f"    Obs vs Sel [{label:26s}]: obs={obs_vs_sel[label]['obs_mean_abs_ci']:.3f} vs sel={obs_vs_sel[label]['sel_mean_abs_ci']:.3f} -> p_edge={p_mean_le:.4f}, p_2s={p_mean_2s:.4f}, KS_p={ks_sel.pvalue:.4f}")

    # Sensitivity grid across R_FOV, SNR, T_obs, sigma_pos, e_mode, fov_mode, gamma
    sens_grid = []
    configs = [
        ("R_FOV=0.5'' (early)", dict(gamma=2.8, R_fov_as=0.5)),
        ("R_FOV=0.8'' (early)", dict(gamma=2.8, R_fov_as=0.8)),
        ("R_FOV=1.0'' (early)", dict(gamma=2.8, R_fov_as=1.0)),
        ("R_FOV=1.5'' (early)", dict(gamma=2.8, R_fov_as=1.5)),
        ("R_FOV=0.5'' (late)", dict(gamma=1.2, R_fov_as=0.5)),
        ("R_FOV=0.8'' (late)", dict(gamma=1.2, R_fov_as=0.8)),
        ("R_FOV=1.0'' (late)", dict(gamma=1.2, R_fov_as=1.0)),
        ("R_FOV=1.5'' (late)", dict(gamma=1.2, R_fov_as=1.5)),
        ("gamma=1.5, R_FOV=1.0''", dict(gamma=1.5, R_fov_as=1.0)),
        ("gamma=2.0, R_FOV=1.0''", dict(gamma=2.0, R_fov_as=1.0)),
        ("SNR>=5 (late)", dict(gamma=1.2, snr_acc_min=5.0)),
        ("SNR>=12 (late)", dict(gamma=1.2, snr_acc_min=12.0)),
        ("T=15yr (late)", dict(gamma=1.2, T_obs=15.0, n_ep=16)),
        ("T=25yr (late)", dict(gamma=1.2, T_obs=25.0, n_ep=26)),
        ("sig=0.3mas (late)", dict(gamma=1.2, sigma_pos_mas=0.3)),
        ("sig=1.0mas (late)", dict(gamma=1.2, sigma_pos_mas=1.0)),
        ("superthermal e (late)", dict(gamma=1.2, e_mode="superthermal")),
        ("uniform e (late)", dict(gamma=1.2, e_mode="uniform")),
        ("fov_mode=any (late)", dict(gamma=1.2, fov_mode="any")),
        ("fov_mode=all (late)", dict(gamma=1.2, fov_mode="all")),
    ]
    for cname, kw in configs:
        s = simulate_selection(rng, 100000, **kw)
        sens_grid.append(dict(
            config=cname, n_sel=s["n_sel"],
            mean_all=s["all"]["mean_abs_ci"],
            mean_lt05=s["a_lt_05"]["mean_abs_ci"],
            mean_ge05=s["a_ge_05"]["mean_abs_ci"],
            mean_ge15=s["a_ge_15"]["mean_abs_ci"],
            om_m4_p=s["om_m4_p"],
        ))
        print(f"    Sens [{cname:24s}]: all={s['all']['mean_abs_ci']}, a<0.5={s['a_lt_05']['mean_abs_ci']}, a>=0.5={s['a_ge_05']['mean_abs_ci']}, a>=1.5={s['a_ge_15']['mean_abs_ci']}")

    # Convergence check in N_sim (50k, 200k, 500k) for late cusp baseline
    sel_conv = {}
    for n_s in [50000, 200000, 500000]:
        sc = simulate_selection(rng, n_s, gamma=1.2, R_fov_as=1.0, snr_acc_min=8.0)
        sel_conv[str(n_s)] = dict(
            n_sel=sc["n_sel"],
            mean_all=sc["all"]["mean_abs_ci"],
            mean_lt05=sc["a_lt_05"]["mean_abs_ci"],
            mean_ge05=sc["a_ge_05"]["mean_abs_ci"],
        )
    print(f"  [Selection Convergence N_sim=50k/200k/500k]: {sel_conv}")

    # Strip raw arrays before JSON serialization
    for obj in (base_early, base_late):
        obj.pop("abs_ci_sample", None)
        obj.pop("a_sel_sample", None)

    return dict(
        baseline_early=base_early,
        baseline_late=base_late,
        obs_vs_selection=obs_vs_sel,
        sensitivity_grid=sens_grid,
        convergence_Nsim=sel_conv,
    )


# ===========================================================================
# MODULE 6: Posterior Uncertainty & Exact Multimodal Degeneracy Propagation
# ===========================================================================

def run_module6(g17, cons, rng):
    print("\n=== MODULE 6: POSTERIOR UNCERTAINTY & MULTIMODAL DEGENERACY PROPAGATION ===")
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)

    out = {}
    for dname, all_rows in [("G17_noCWD8", [r for r in g17 if int(r["is_cwd"]) == 0]),
                            ("Consensus22_noCWD8", [r for r in cons if int(r["is_cwd"]) == 0])]:
        N = len(all_rows)
        # Precompute exact null distributions for fast p-value mapping
        Lb0 = og.sample_isotropic_normals(rng, 50000, N)
        null_bing = np.sort(og.bingham_S_batch(Lb0))
        null_c4 = np.sort(og.hexadecapole_C4_batch(Lb0))
        Lb1 = og.sample_isotropic_normals(rng, 10000, N)
        null_lrt = np.sort(og.two_watson_lrt_batch(Lb1, u_black, u_red, KAPPA_GRID, w_fixed=0.5))

        def p_from_sorted(arr, val):
            idx = np.searchsorted(arr, val, side="left")
            return float((len(arr) - idx) / len(arr))

        # Precompute exact mirror normals for all degenerate stars!
        L_nom = extract_normals(all_rows)
        L_alt = L_nom.copy()
        degen_idx = []
        degen_details = []
        for idx, r in enumerate(all_rows):
            deg = r.get("degeneracy", "full_3d")
            if deg == "no_rv":
                L_alt[idx] = og.mirror_no_rv_orbit_normal(L_nom[idx])
                degen_idx.append(idx)
                ang = float(np.rad2deg(np.arccos(min(1.0, abs(float(np.dot(L_nom[idx], L_alt[idx])))))))
                degen_details.append(dict(star=r["star"], type="no_rv", axial_shift_deg=round(ang, 1)))
            elif deg == "z_sign":
                L_alt[idx] = og.mirror_z_orbit_normal(
                    r["a_as"], r["e"], r["i_deg"], r["Omega_deg"], r["omega_deg"], r["tp_yr"], t_ref=2008.0
                )
                degen_idx.append(idx)
                ang = float(np.rad2deg(np.arccos(min(1.0, abs(float(np.dot(L_nom[idx], L_alt[idx])))))))
                degen_details.append(dict(star=r["star"], type="z_sign", axial_shift_deg=round(ang, 1)))

        # Propagate across 3 modes: (a) 1x Gaussian errors only, (b) 2x errors only, (c) 1x errors + discrete degeneracies
        modes = {}
        n_post = 2000
        for mname, err_scale, flip_degen in [
            ("gauss_1x", 1.0, False),
            ("gauss_2x", 2.0, False),
            ("gauss_1x_plus_degeneracies", 1.0, True),
        ]:
            L_draws = np.empty((n_post, N, 3), dtype=float)
            for idx, r in enumerate(all_rows):
                inc_s = rng.normal(r["i_deg"], err_scale * max(0.01, r["di_deg"]), size=n_post)
                inc_s = np.clip(inc_s, 0.01, 179.99)
                Om_s = rng.normal(r["Omega_deg"], err_scale * max(0.01, r["dOmega_deg"]), size=n_post)
                L_i = og.orbit_normals(inc_s, Om_s)
                if flip_degen and idx in degen_idx:
                    flip = rng.uniform(0.0, 1.0, size=n_post) < 0.5
                    # Apply exact reflection / mirror shift around perturbed vector
                    if r["degeneracy"] == "no_rv":
                        L_i[flip] = og.mirror_no_rv_orbit_normal(L_i[flip])
                    else:
                        # Perturb around exact z-mirror normal with same angular error
                        Lm = L_alt[idx]
                        inc_m = math.degrees(math.acos(np.clip(Lm[2], -1.0, 1.0)))
                        Om_m = math.degrees(math.atan2(Lm[0], -Lm[1])) % 360.0
                        inc_ms = np.clip(rng.normal(inc_m, err_scale * max(0.01, r["di_deg"]), size=int(np.sum(flip))), 0.01, 179.99)
                        Om_ms = rng.normal(Om_m, err_scale * max(0.01, r["dOmega_deg"]), size=int(np.sum(flip)))
                        L_i[flip] = og.orbit_normals(inc_ms, Om_ms)
                L_draws[:, idx, :] = L_i

            S_arr = og.bingham_S_batch(L_draws)
            C4_arr = og.hexadecapole_C4_batch(L_draws)
            lrt_arr = og.two_watson_lrt_batch(L_draws, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
            mci_arr = np.mean(np.abs(L_draws[:, :, 2]), axis=1)

            pB = np.array([p_from_sorted(null_bing, s) for s in S_arr])
            pC4 = np.array([p_from_sorted(null_c4, c) for c in C4_arr])
            pLRT = np.array([p_from_sorted(null_lrt, l) for l in lrt_arr])

            def summ(arr):
                return [round(float(np.percentile(arr, q)), 4) for q in (5, 50, 95)]

            modes[mname] = dict(
                p_bing_5_50_95=summ(pB),
                p_C4_5_50_95=summ(pC4),
                p_ali_lrt_5_50_95=summ(pLRT),
                frac_lrt_p_lt_005=round(float(np.mean(pLRT < 0.05)), 4),
                frac_lrt_p_lt_001=round(float(np.mean(pLRT < 0.01)), 4),
                mean_abs_ci_5_50_95=summ(mci_arr),
            )
            print(f"  {dname:18s} [{mname:26s}]: p_Bing={modes[mname]['p_bing_5_50_95']}, p_C4={modes[mname]['p_C4_5_50_95']}, p_AliLRT={modes[mname]['p_ali_lrt_5_50_95']}, P(p_LRT<0.01)={modes[mname]['frac_lrt_p_lt_001']}, <|ci|>={modes[mname]['mean_abs_ci_5_50_95']}")

        # Exact enumeration over ALL 2^K discrete sign choices (K <= 12 -> <= 4096 exact combinations!)
        K = len(degen_idx)
        n_comb = 1 << K
        L_comb = np.broadcast_to(L_nom[None, :, :], (n_comb, N, 3)).copy()
        for bit, star_i in enumerate(degen_idx):
            mask = ((np.arange(n_comb) >> bit) & 1) == 1
            L_comb[mask, star_i, :] = L_alt[star_i]
        lrt_comb = og.two_watson_lrt_batch(L_comb, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
        best_idx = int(np.argmax(lrt_comb))
        worst_p_lrt = p_from_sorted(null_lrt, float(lrt_comb[best_idx]))
        # Also exact best-case Bingham and C4
        S_comb = og.bingham_S_batch(L_comb)
        C4_comb = og.hexadecapole_C4_batch(L_comb)
        mci_comb = np.mean(np.abs(L_comb[:, :, 2]), axis=1)
        exact_enum = dict(
            K_degenerate_stars=K,
            n_combinations=n_comb,
            max_ali_lrt=round(float(lrt_comb[best_idx]), 2),
            min_p_ali_lrt=round(worst_p_lrt, 4),
            median_p_ali_lrt=round(p_from_sorted(null_lrt, float(np.median(lrt_comb))), 4),
            min_p_bing=round(p_from_sorted(null_bing, float(np.max(S_comb))), 4),
            min_p_C4=round(p_from_sorted(null_c4, float(np.max(C4_comb))), 4),
            mean_abs_ci_range=[round(float(np.min(mci_comb)), 3), round(float(np.max(mci_comb)), 3)],
        )
        print(f"  {dname:18s} [EXACT 2^{K}={n_comb} enum]: max Ali LRT={exact_enum['max_ali_lrt']} (min p={exact_enum['min_p_ali_lrt']}, med p={exact_enum['median_p_ali_lrt']}); min p_Bing={exact_enum['min_p_bing']}; min p_C4={exact_enum['min_p_C4']}; <|ci|> range={exact_enum['mean_abs_ci_range']}")

        out[dname] = dict(
            degenerate_stars=degen_details,
            posterior_modes=modes,
            exact_discrete_enumeration=exact_enum,
        )
    return out


# ===========================================================================
# MODULE 7: Two-Plane Tests Under Forward-Modeled Selection-Filtered Isotropic Nulls
# ===========================================================================

def _draw_sel_normals(rng, pool_e, pool_l, n_e, n_l, B):
    """
    Draw (B, n_e + n_l, 3) unit orbit normals with |cos i| drawn from the
    selection-filtered early/late pools, random sign of cos i, and uniform
    azimuth Omega ~ U[0, 2*pi).
    """
    N = n_e + n_l
    ci_e = pool_e[rng.integers(0, len(pool_e), size=(B, n_e))] if n_e > 0 else np.empty((B, 0))
    ci_l = pool_l[rng.integers(0, len(pool_l), size=(B, n_l))] if n_l > 0 else np.empty((B, 0))
    ci = np.concatenate([ci_e, ci_l], axis=1) * rng.choice([-1.0, 1.0], size=(B, N))
    si = np.sqrt(np.maximum(0.0, 1.0 - ci * ci))
    Om = rng.uniform(0.0, 2.0 * np.pi, size=(B, N))
    return np.stack([si * np.sin(Om), -si * np.cos(Om), ci], axis=-1)


def _sample_matched_ae_ci(rows, rng, r_fov=1.0, snr_min=8.0, sig_mas=0.5,
                          T_obs=20.0, n_ep=21, n_draws=20000):
    """
    Per-star matched-(a_k, e_k) forward selection null: for each star k, draw
    n_draws values of |cos i| from strictly isotropic 3D orientations conditioned
    on projected FOV (R_proj <= r_fov) and 20-yr quadratic acceleration SNR >= snr_min.
    For hyperbolic stars (a <= 0 or e >= 1, e.g. S111), apply random SO(3) rotations
    to the 20-yr trajectory with r_cut = max(r_fov, R_proj(2008)) so the observed
    trajectory remains feasible under the cut.
    """
    ts_rel = np.linspace(-0.5 * T_obs, 0.5 * T_obs, n_ep)
    u_t = 0.5 * (ts_rel**2 - np.mean(ts_rel**2))
    w_acc = u_t / np.sum(u_t**2)
    sig_acc = (sig_mas * 1e-3) * math.sqrt(float(np.sum(w_acc**2)))

    N = len(rows)
    out_ci = np.empty((n_draws, N), dtype=float)
    for j, r in enumerate(rows):
        a_val, e_val = r["a_as"], r["e"]
        if a_val <= 0 or e_val >= 1.0:
            rv0, vv0 = og.state_vector_at_epoch(a_val, e_val, r["i_deg"], r["Omega_deg"], r["omega_deg"], r["tp_yr"], 2008.0)
            r_traj = np.array([
                og.state_vector_at_epoch(a_val, e_val, r["i_deg"], r["Omega_deg"], r["omega_deg"], r["tp_yr"], 2008.0 + dt)[0]
                for dt in ts_rel
            ])
            L0 = np.cross(rv0, vv0)
            L0 /= np.linalg.norm(L0)
            rc_use = max(r_fov, float(math.hypot(rv0[0], rv0[1])))
            collected = []
            while sum(len(c) for c in collected) < n_draws:
                m = 25000
                q = rng.normal(size=(m, 4))
                q /= np.linalg.norm(q, axis=1, keepdims=True)
                w, x, y, z = q[:, 0], q[:, 1], q[:, 2], q[:, 3]
                R = np.empty((m, 3, 3))
                R[:, 0, 0] = 1 - 2 * (y * y + z * z); R[:, 0, 1] = 2 * (x * y - z * w); R[:, 0, 2] = 2 * (x * z + y * w)
                R[:, 1, 0] = 2 * (x * y + z * w);     R[:, 1, 1] = 1 - 2 * (x * x + z * z); R[:, 1, 2] = 2 * (y * z - x * w)
                R[:, 2, 0] = 2 * (x * z - y * w);     R[:, 2, 1] = 2 * (y * z + x * w);     R[:, 2, 2] = 1 - 2 * (x * x + y * y)
                rt = np.einsum("mij,tj->mti", R[:, :2, :], r_traj)
                rp_mid = np.hypot(rt[:, n_ep // 2, 0], rt[:, n_ep // 2, 1])
                in_fov = rp_mid <= rc_use
                if snr_min is not None:
                    snr = np.hypot(rt[:, :, 0] @ w_acc, rt[:, :, 1] @ w_acc) / sig_acc
                    r_max = np.max(np.hypot(rt[:, :, 0], rt[:, :, 1]), axis=1)
                    keep_mask = in_fov & (snr >= snr_min) & (r_max > 0.02)
                else:
                    keep_mask = in_fov
                L_rot_z = R[keep_mask, 2, :] @ L0
                if len(L_rot_z) > 0:
                    collected.append(np.abs(L_rot_z))
            out_ci[:, j] = np.concatenate(collected)[:n_draws]
            continue

        n_mean = math.sqrt(og.GM_AS3_YR2 / (a_val**3))
        fac_e = math.sqrt(1.0 - e_val**2)
        collected = []
        while sum(len(c) for c in collected) < n_draws:
            m = 40000
            ci = rng.uniform(-1.0, 1.0, m)
            Om = rng.uniform(0.0, 2.0 * np.pi, m)
            om = rng.uniform(0.0, 2.0 * np.pi, m)
            M0 = rng.uniform(0.0, 2.0 * np.pi, m)
            cO, sO, co, so = np.cos(Om), np.sin(Om), np.cos(om), np.sin(om)
            Px = cO * co - sO * so * ci
            Py = sO * co + cO * so * ci
            Qx = -cO * so - sO * co * ci
            Qy = -sO * so + cO * co * ci
            E0 = og.solve_kepler_vec(M0, np.full(m, e_val), n_iter=6)
            cE0 = np.cos(E0) - e_val
            sE0 = fac_e * np.sin(E0)
            in_fov = np.hypot(a_val * (cE0 * Px + sE0 * Qx), a_val * (cE0 * Py + sE0 * Qy)) <= r_fov
            if snr_min is None:
                keep = np.abs(ci[in_fov])
            else:
                idx = np.nonzero(in_fov)[0]
                if len(idx) == 0:
                    keep = np.empty(0)
                else:
                    M_t = M0[idx, None] + n_mean * ts_rel[None, :]
                    E_t = og.solve_kepler_vec(M_t, np.full_like(M_t, e_val), n_iter=5)
                    cEt = np.cos(E_t) - e_val
                    sEt = fac_e * np.sin(E_t)
                    xt = a_val * (cEt * Px[idx, None] + sEt * Qx[idx, None])
                    yt = a_val * (cEt * Py[idx, None] + sEt * Qy[idx, None])
                    snr = np.hypot(xt @ w_acc, yt @ w_acc) / sig_acc
                    r_max = np.max(np.hypot(xt, yt), axis=1)
                    keep = np.abs(ci[idx[(snr >= snr_min) & (r_max > 0.02)]])
            if len(keep) > 0:
                collected.append(keep)
        out_ci[:, j] = np.concatenate(collected)[:n_draws]
    return out_ci


def run_module7_selection_null(g17, ali, vf22, cons, p_short, rng):
    """
    Primary hypothesis tests of the two-plane LRT (at both Ali 0/90 and GP +/- 45 deg)
    against forward-modeled isotropic nulls that include the FOV + astrometric
    acceleration selection model (both population-cusp and per-star matched-(a,e)),
    plus sensitivity grid, MC/pool convergence, power comparison vs inclination-fixed
    diagnostic, S29/S42 ablation bridge, selection-null degeneracy propagation, and
    selection-adjusted f_95 upper limits.
    """
    print("\n=== MODULE 7: TWO-PLANE TESTS AGAINST SELECTION-FILTERED ISOTROPIC NULLS ===")
    t0 = time.time()
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)
    pa_gp, _ = og.galactic_plane_pa_deg()
    u_gp1 = og.edge_on_plane_normal((pa_gp - 45.0) % 180.0)
    u_gp2 = og.edge_on_plane_normal((pa_gp + 45.0) % 180.0)
    edge_angles = np.linspace(0.0, 82.5, 12)
    edge_u1 = np.array([og.edge_on_plane_normal(a) for a in edge_angles])
    edge_u2 = np.array([og.edge_on_plane_normal(a + 90.0) for a in edge_angles])

    # Cross-match G17 spectral types & degeneracy flags onto Ali20
    g17_sp = {r["star"]: r["sp_type"] for r in g17}
    g17_deg = {r["star"]: r["degeneracy"] for r in g17}
    ali_ncwd = []
    for r in ali:
        if int(r["is_cwd"]) == 0:
            rc = dict(r)
            rc["sp_type"] = g17_sp.get(r["star"], "u")
            rc["degeneracy"] = g17_deg.get(r["star"], "full_3d")
            ali_ncwd.append(rc)
    g17_ncwd = [r for r in g17 if int(r["is_cwd"]) == 0]
    cons_ncwd = [r for r in cons if int(r["is_cwd"]) == 0]
    cons_plus_ncwd = [r for r in (cons + p_short) if int(r["is_cwd"]) == 0]
    vf22_ncwd = [r for r in vf22 if int(r["is_cwd"]) == 0]

    # Build baseline population selection pools (R_FOV=1.0'', SNR>=8, sig=0.5mas, T=20yr, N_sim=200k)
    base_e = simulate_selection(rng, 200000, gamma=2.8, e_mode="thermal", R_fov_as=1.0, snr_acc_min=8.0)
    base_l = simulate_selection(rng, 200000, gamma=1.2, e_mode="thermal", R_fov_as=1.0, snr_acc_min=8.0)
    pe_all, pl_all = base_e["abs_ci_sample"], base_l["abs_ci_sample"]

    # ------------------------------------------------------------------
    # 7A. Primary side-by-side Pure Isotropic vs Baseline Selection Null
    # ------------------------------------------------------------------
    strata_7a = [
        ("Ali20_noCWD7",             ali_ncwd, None, 50000),
        ("G17_noCWD8",               g17_ncwd, None, 50000),
        ("Consensus22_noCWD8",       cons_ncwd, None, 50000),
        ("Consensus22_noCWD8_bound", [r for r in cons_ncwd if int(r["is_bound"]) == 1], None, 20000),
        ("Consensus22_noCWD8_early", [r for r in cons_ncwd if r["sp_type"] == "e"], None, 20000),
        ("Consensus22_noCWD8_late",  [r for r in cons_ncwd if r["sp_type"] == "l"], None, 20000),
        ("Consensus22_noCWD8_a<0.5", [r for r in cons_ncwd if 0 < r["a_as"] < 0.5], "lt05", 20000),
        ("Consensus22_noCWD8_a>=0.5",[r for r in cons_ncwd if r["a_as"] >= 0.5 or r["a_as"] < 0], "ge05", 20000),
        ("Consensus22+PShort_noCWD", cons_plus_ncwd, None, 50000),
        ("vF22_noCWD_young",         vf22_ncwd, None, 20000),
    ]

    print("  [7A] Primary Pure-Isotropic vs Baseline Selection-Filtered Null (R_FOV=1.0'', SNR>=8):")
    primary_7a = {}
    null_cache_7a = {}  # store 50k eq arrays for Ali, G17, Cons for reuse in 7D, 7F, 7G
    for sname, rows, acut, n_mc in strata_7a:
        N = len(rows)
        L = extract_normals(rows)
        ne = sum(r["sp_type"] != "l" for r in rows)
        nl = sum(r["sp_type"] == "l" for r in rows)
        if acut == "lt05":
            pe = pe_all[base_e["a_sel_sample"] < 0.5]
            pl = pl_all[base_l["a_sel_sample"] < 0.5]
        elif acut == "ge05":
            pe = pe_all[base_e["a_sel_sample"] >= 0.5]
            pl = pl_all[base_l["a_sel_sample"] >= 0.5]
        else:
            pe, pl = pe_all, pl_all

        S_o, _ = og.bingham_S(L)
        C4_o = og.hexadecapole_C4(L)
        ae_o = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
        af_o = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=None)["lrt"]
        ge_o = og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"]
        gf_o = og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=None)["lrt"]
        ef_o = max(og.two_watson_loglik_ratio(L, edge_u1[k], edge_u2[k], KAPPA_GRID, w_fixed=0.5)["lrt"] for k in range(len(edge_angles)))
        mci_o = float(np.mean(np.abs(L[:, 2])))

        iso_eq, iso_fw = [], []
        sel_eq, sel_fw, sel_ef, sel_b, sel_c4, sel_mci = [], [], [], [], [], []
        n_fw_done = 0
        n_fw_target = min(n_mc, 25000 if n_mc == 50000 else 20000)
        n_ef_done = 0
        n_ef_target = 10000
        rem = n_mc
        while rem > 0:
            bs = min(2500, rem)
            Lb_i = og.sample_isotropic_normals(rng, bs, N)
            iso_eq.append(og.two_watson_lrt_batch(Lb_i, u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14))
            Lb_s = _draw_sel_normals(rng, pe, pl, ne, nl, bs)
            sel_eq.append(og.two_watson_lrt_batch(Lb_s, u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14))
            sel_b.append(og.bingham_S_batch(Lb_s))
            sel_c4.append(og.hexadecapole_C4_batch(Lb_s))
            sel_mci.append(np.mean(np.abs(Lb_s[:, :, 2]), axis=1))
            if n_fw_done < n_fw_target:
                iso_fw.append(og.two_watson_lrt_batch(Lb_i, u_black, u_red, KAPPA_GRID, w_fixed=None, n_em=14))
                sel_fw.append(og.two_watson_lrt_batch(Lb_s, u_black, u_red, KAPPA_GRID, w_fixed=None, n_em=14))
                n_fw_done += bs
            if n_ef_done < n_ef_target:
                bef = np.zeros(bs)
                for k in range(len(edge_angles)):
                    bef = np.maximum(bef, og.two_watson_lrt_batch(Lb_s, edge_u1[k], edge_u2[k], KAPPA_GRID, w_fixed=0.5, n_em=10))
                sel_ef.append(bef)
                n_ef_done += bs
            rem -= bs

        iso_eq = np.concatenate(iso_eq); iso_fw = np.concatenate(iso_fw)
        sel_eq = np.concatenate(sel_eq); sel_fw = np.concatenate(sel_fw)
        sel_ef = np.concatenate(sel_ef)
        sel_b = np.concatenate(sel_b); sel_c4 = np.concatenate(sel_c4); sel_mci = np.concatenate(sel_mci)

        if sname in ("Ali20_noCWD7", "G17_noCWD8", "Consensus22_noCWD8"):
            null_cache_7a[sname] = dict(iso_eq=iso_eq, sel_eq=sel_eq, ae_o=ae_o, ge_o=ge_o)

        row_res = dict(
            N=N, n_early_or_u=ne, n_late=nl, n_mc_eq=n_mc, n_mc_fw=n_fw_done,
            lrt_ali_eq=round(ae_o, 3), lrt_ali_fw=round(af_o, 3),
            lrt_gp45_eq=round(ge_o, 3), lrt_gp45_fw=round(gf_o, 3),
            p_iso_ali_eq=round(float(np.mean(iso_eq >= ae_o)), 4),
            p_iso_ali_fw=round(float(np.mean(iso_fw >= af_o)), 4),
            p_iso_gp45_eq=round(float(np.mean(iso_eq >= ge_o)), 4),
            p_iso_gp45_fw=round(float(np.mean(iso_fw >= gf_o)), 4),
            p_sel_ali_eq=round(float(np.mean(sel_eq >= ae_o)), 4),
            p_sel_ali_fw=round(float(np.mean(sel_fw >= af_o)), 4),
            p_sel_gp45_eq=round(float(np.mean(sel_eq >= ge_o)), 4),
            p_sel_gp45_fw=round(float(np.mean(sel_fw >= gf_o)), 4),
            p_sel_edge_free=round(float(np.mean(sel_ef >= ef_o)), 4),
            p_sel_bing=round(float(np.mean(sel_b >= S_o)), 4),
            p_sel_C4=round(float(np.mean(sel_c4 >= C4_o)), 4),
            obs_mean_abs_ci=round(mci_o, 3),
            sel_pred_mean_abs_ci=round(float(np.mean(sel_mci)), 3),
            p_sel_mci_edge=round(float(np.mean(sel_mci <= mci_o)), 4),
        )
        primary_7a[sname] = row_res
        print(f"    {sname:26s} ({ne:2d}e/{nl:1d}l): 0/90 iso={row_res['p_iso_ali_eq']:.4f}->sel={row_res['p_sel_ali_eq']:.4f} (FW {row_res['p_sel_ali_fw']:.4f}) | GP45 iso={row_res['p_iso_gp45_eq']:.4f}->sel={row_res['p_sel_gp45_eq']:.4f} (FW {row_res['p_sel_gp45_fw']:.4f}) | EdFr={row_res['p_sel_edge_free']:.4f}")

    # ------------------------------------------------------------------
    # 7B. Selection-Parameter Sensitivity Grid for Ali20, G17, Consensus22, Cons+PShort
    # ------------------------------------------------------------------
    print("\n  [7B] Selection-Parameter Sensitivity Grid (n_mc=20,000 eq / 10,000 fw):")
    main4 = [
        ("Ali20_noCWD7", ali_ncwd),
        ("G17_noCWD8", g17_ncwd),
        ("Consensus22_noCWD8", cons_ncwd),
        ("Consensus22+PShort_noCWD", cons_plus_ncwd),
    ]
    obs4 = {}
    for sn, rows in main4:
        L = extract_normals(rows)
        obs4[sn] = dict(
            ne=sum(r["sp_type"] != "l" for r in rows),
            nl=sum(r["sp_type"] == "l" for r in rows),
            ne_strict=sum(r["sp_type"] == "e" for r in rows),
            ae=og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"],
            af=og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=None)["lrt"],
            ge=og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"],
            gf=og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=None)["lrt"],
        )

    sens_cfgs = [
        ("Baseline (R=1.0'', SNR>=8, 0.5mas, 20yr)", dict(R_fov_as=1.0, snr_acc_min=8.0, sigma_pos_mas=0.5, T_obs=20.0, n_ep=21), False),
        ("R_FOV=0.8''", dict(R_fov_as=0.8), False),
        ("R_FOV=0.6''", dict(R_fov_as=0.6), False),
        ("R_FOV=0.5''", dict(R_fov_as=0.5), False),
        ("R_FOV=1.5''", dict(R_fov_as=1.5), False),
        ("SNR>=5", dict(snr_acc_min=5.0), False),
        ("SNR>=12", dict(snr_acc_min=12.0), False),
        ("sig=0.3mas", dict(sigma_pos_mas=0.3), False),
        ("sig=1.0mas", dict(sigma_pos_mas=1.0), False),
        ("T=15yr", dict(T_obs=15.0, n_ep=16), False),
        ("T=25yr", dict(T_obs=25.0, n_ep=26), False),
        ("superthermal e", dict(e_mode="superthermal"), False),
        ("uniform e", dict(e_mode="uniform"), False),
        ("fov_mode=any", dict(fov_mode="any"), False),
        ("fov_mode=all", dict(fov_mode="all"), False),
        ("Baseline (u stars as late)", dict(R_fov_as=1.0, snr_acc_min=8.0), True),
    ]
    sens_7b = []
    for clabel, kw, u_late in sens_cfgs:
        se_c = simulate_selection(rng, 100000, gamma=2.8, **kw)["abs_ci_sample"]
        sl_c = simulate_selection(rng, 100000, gamma=1.2, **kw)["abs_ci_sample"]
        entry = dict(config=clabel, mean_ci_early=round(float(np.mean(se_c)), 3), mean_ci_late=round(float(np.mean(sl_c)), 3), samples={})
        for sn, rows in main4:
            o = obs4[sn]
            ne = o["ne_strict"] if u_late else o["ne"]
            nl = len(rows) - ne
            eq_l, fw_l = [], []
            for bi in range(8):  # 8 * 2500 = 20,000 eq; 4 * 2500 = 10,000 fw
                Lb = _draw_sel_normals(rng, se_c, sl_c, ne, nl, 2500)
                eq_l.append(og.two_watson_lrt_batch(Lb, u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14))
                if bi < 4:
                    fw_l.append(og.two_watson_lrt_batch(Lb, u_black, u_red, KAPPA_GRID, w_fixed=None, n_em=14))
            eq_a = np.concatenate(eq_l); fw_a = np.concatenate(fw_l)
            entry["samples"][sn] = dict(
                p_ali_eq=round(float(np.mean(eq_a >= o["ae"])), 4),
                p_ali_fw=round(float(np.mean(fw_a >= o["af"])), 4),
                p_gp45_eq=round(float(np.mean(eq_a >= o["ge"])), 4),
                p_gp45_fw=round(float(np.mean(fw_a >= o["gf"])), 4),
            )
        sens_7b.append(entry)
        sA, sG, sC = entry["samples"]["Ali20_noCWD7"], entry["samples"]["G17_noCWD8"], entry["samples"]["Consensus22_noCWD8"]
        print(f"    {clabel:40s} | Ali={sA['p_ali_eq']:.4f}/{sA['p_gp45_eq']:.4f} | G17={sG['p_ali_eq']:.4f}/{sG['p_gp45_eq']:.4f} | Con={sC['p_ali_eq']:.4f}/{sC['p_gp45_eq']:.4f}")

    # ------------------------------------------------------------------
    # 7C. Per-Star Matched-(a_k, e_k) Selection-Filtered Isotropic Null
    # ------------------------------------------------------------------
    print("\n  [7C] Per-Star Matched-(a_k, e_k) Selection-Filtered Null (n_mc=20,000):")
    matched_7c = {}
    matched_cfgs = [
        ("R_FOV=1.0'' + SNR>=8", dict(r_fov=1.0, snr_min=8.0)),
        ("R_FOV=0.8'' + SNR>=8", dict(r_fov=0.8, snr_min=8.0)),
        ("R_FOV=0.6'' + SNR>=8", dict(r_fov=0.6, snr_min=8.0)),
        ("R_FOV=0.8'' (FOV only)", dict(r_fov=0.8, snr_min=None)),
    ]
    matched_samples = [
        ("Ali20_noCWD7", ali_ncwd),
        ("G17_noCWD8", g17_ncwd),
        ("Consensus22_noCWD8", cons_ncwd),
        ("Consensus22_noCWD8_bound", [r for r in cons_ncwd if int(r["is_bound"]) == 1]),
    ]
    for clabel, kw in matched_cfgs:
        matched_7c[clabel] = {}
        for sn, rows in matched_samples:
            L = extract_normals(rows)
            ae_o = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
            af_o = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=None)["lrt"]
            ge_o = og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"]
            gf_o = og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=None)["lrt"]
            mci_o = float(np.mean(np.abs(L[:, 2])))

            n_mc = 20000
            ci_mat = _sample_matched_ae_ci(rows, rng, n_draws=n_mc, **kw)
            eq_l, fw_l = [], []
            for bi, i0 in enumerate(range(0, n_mc, 2500)):
                i1 = min(n_mc, i0 + 2500)
                bs = i1 - i0
                ci = ci_mat[i0:i1] * rng.choice([-1.0, 1.0], size=(bs, len(rows)))
                si = np.sqrt(np.maximum(0.0, 1.0 - ci * ci))
                Om = rng.uniform(0.0, 2.0 * np.pi, size=(bs, len(rows)))
                Lb = np.stack([si * np.sin(Om), -si * np.cos(Om), ci], axis=-1)
                eq_l.append(og.two_watson_lrt_batch(Lb, u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14))
                if bi < 4:
                    fw_l.append(og.two_watson_lrt_batch(Lb, u_black, u_red, KAPPA_GRID, w_fixed=None, n_em=14))
            eq_a = np.concatenate(eq_l); fw_a = np.concatenate(fw_l)
            matched_7c[clabel][sn] = dict(
                N=len(rows),
                obs_mean_abs_ci=round(mci_o, 3),
                pred_mean_abs_ci=round(float(np.mean(ci_mat)), 3),
                p_mci_edge=round(float(np.mean(np.mean(ci_mat, axis=1) <= mci_o)), 4),
                p_ali_eq=round(float(np.mean(eq_a >= ae_o)), 4),
                p_ali_fw=round(float(np.mean(fw_a >= af_o)), 4),
                p_gp45_eq=round(float(np.mean(eq_a >= ge_o)), 4),
                p_gp45_fw=round(float(np.mean(fw_a >= gf_o)), 4),
            )
            r7c = matched_7c[clabel][sn]
            print(f"    [{clabel:22s}] {sn:24s}: <|ci|>={r7c['obs_mean_abs_ci']:.3f} vs {r7c['pred_mean_abs_ci']:.3f} | 0/90={r7c['p_ali_eq']:.4f} (FW {r7c['p_ali_fw']:.4f}) | GP45={r7c['p_gp45_eq']:.4f} (FW {r7c['p_gp45_fw']:.4f})")

    # ------------------------------------------------------------------
    # 7D. Convergence Checks (N_MC = 5k->50k nested; N_sim = 50k->500k)
    # ------------------------------------------------------------------
    print("\n  [7D] Convergence Checks (N_MC and Selection Pool N_sim):")
    conv_nmc = {}
    for sn in ("Ali20_noCWD7", "G17_noCWD8", "Consensus22_noCWD8"):
        nc = null_cache_7a[sn]
        conv_nmc[sn] = {}
        for k in (5000, 10000, 20000, 50000):
            conv_nmc[sn][str(k)] = dict(
                p_sel_ali_eq=round(float(np.mean(nc["sel_eq"][:k] >= nc["ae_o"])), 4),
                p_sel_gp45_eq=round(float(np.mean(nc["sel_eq"][:k] >= nc["ge_o"])), 4),
            )
    conv_nsim = {}
    for n_s in (50000, 200000, 500000):
        pe_s = simulate_selection(rng, n_s, gamma=2.8, R_fov_as=1.0, snr_acc_min=8.0)["abs_ci_sample"]
        pl_s = simulate_selection(rng, n_s, gamma=1.2, R_fov_as=1.0, snr_acc_min=8.0)["abs_ci_sample"]
        conv_nsim[str(n_s)] = {}
        for sn in ("Ali20_noCWD7", "G17_noCWD8", "Consensus22_noCWD8"):
            o = obs4[sn]
            eq_a = np.concatenate([
                og.two_watson_lrt_batch(_draw_sel_normals(rng, pe_s, pl_s, o["ne"], o["nl"], 2500), u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14)
                for _ in range(8)
            ])
            conv_nsim[str(n_s)][sn] = dict(
                p_sel_ali_eq=round(float(np.mean(eq_a >= o["ae"])), 4),
                p_sel_gp45_eq=round(float(np.mean(eq_a >= o["ge"])), 4),
            )
    print(f"    N_MC conv (Con22 GP45): {[conv_nmc['Consensus22_noCWD8'][str(k)]['p_sel_gp45_eq'] for k in (5000,10000,20000,50000)]}")
    print(f"    N_sim conv (Con22 GP45): {[conv_nsim[str(k)]['Consensus22_noCWD8']['p_sel_gp45_eq'] for k in (50000,200000,500000)]}")

    # ------------------------------------------------------------------
    # 7E. Power Comparison: 3D Selection-Null LRT vs Inclination-Fixed Diagnostic
    # ------------------------------------------------------------------
    print("\n  [7E] Detection Power Comparison (N=33, 3D Selection-Null LRT vs Inclination-Fixed Diagnostic):")
    null_sel_33 = null_cache_7a["Consensus22_noCWD8"]["sel_eq"]
    c95_sel = float(np.percentile(null_sel_33, 95.0))
    c99_sel = float(np.percentile(null_sel_33, 99.0))
    power_comp_7e = dict(N=33, crit95_sel=round(c95_sel, 3), crit99_sel=round(c99_sel, 3), grid={})
    n_trials, n_cond = 400, 400
    for rms_deg in (15.0, 20.0, 25.0):
        kap = og.kappa_for_rms_angle_deg(rms_deg)
        power_comp_7e["grid"][str(int(rms_deg))] = {}
        for f_true in (0.3, 0.5, 0.7):
            h3_05 = h3_01 = hc_05 = hc_01 = 0
            for _ in range(n_trials):
                is_p = rng.uniform(0.0, 1.0, 33) < f_true
                np_c = int(np.sum(is_p))
                L = np.empty((33, 3))
                n_bg = 33 - np_c
                if n_bg > 0:
                    n_bg_l = int(rng.binomial(n_bg, 8.0 / 33.0))
                    L[~is_p] = _draw_sel_normals(rng, pe_all, pl_all, n_bg - n_bg_l, n_bg_l, 1)[0]
                if np_c > 0:
                    w1 = rng.uniform(0.0, 1.0, np_c) < 0.5
                    n1 = int(np.sum(w1)); n2 = np_c - n1
                    Lp = np.empty((np_c, 3))
                    if n1 > 0: Lp[w1] = og.sample_watson_axis(rng, u_black, kap, n1)
                    if n2 > 0: Lp[~w1] = og.sample_watson_axis(rng, u_red, kap, n2)
                    L[is_p] = Lp
                lrt_obs = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
                if lrt_obs >= c95_sel: h3_05 += 1
                if lrt_obs >= c99_sel: h3_01 += 1
                ci_o = L[:, 2]
                si_o = np.sqrt(np.maximum(0.0, 1.0 - ci_o * ci_o))
                Om_c = rng.uniform(0.0, 2.0 * np.pi, size=(n_cond, 33))
                Lc = np.stack([si_o[None, :] * np.sin(Om_c), -si_o[None, :] * np.cos(Om_c), np.broadcast_to(ci_o[None, :], (n_cond, 33))], axis=-1)
                p_c = float(np.mean(og.two_watson_lrt_batch(Lc, u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14) >= lrt_obs))
                if p_c < 0.05: hc_05 += 1
                if p_c < 0.01: hc_01 += 1
            res_p = dict(
                sel3d_p05=round(h3_05 / n_trials, 3), sel3d_p01=round(h3_01 / n_trials, 3),
                incfixed_p05=round(hc_05 / n_trials, 3), incfixed_p01=round(hc_01 / n_trials, 3),
            )
            power_comp_7e["grid"][str(int(rms_deg))][str(f_true)] = res_p
            print(f"    RMS={rms_deg:4.1f}, f={f_true:.1f}: 3D-Sel ({res_p['sel3d_p05']:.3f} / {res_p['sel3d_p01']:.3f}) vs Inc-Fixed ({res_p['incfixed_p05']:.3f} / {res_p['incfixed_p01']:.3f})")

    # ------------------------------------------------------------------
    # 7F. Catalog Ablation Bridge (Ali20 -> G17 -> Consensus22) under Baseline Selection
    # ------------------------------------------------------------------
    print("\n  [7F] Catalog Ablation Bridge (Effect of S29, S42 & Orbit/Membership Updates):")
    ali_m = {r["star"]: r for r in ali_ncwd}
    g17_m = {r["star"]: r for r in g17_ncwd}
    con_m = {r["star"]: r for r in cons_ncwd}
    null_ali_sel = null_cache_7a["Ali20_noCWD7"]["sel_eq"]
    null_g17_sel = null_cache_7a["G17_noCWD8"]["sel_eq"]
    null_con_sel = null_cache_7a["Consensus22_noCWD8"]["sel_eq"]
    # Also build 20k selection null for common 30 stars (23e/7l)
    null_30_sel = np.concatenate([
        og.two_watson_lrt_batch(_draw_sel_normals(rng, pe_all, pl_all, 23, 7, 2500), u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14)
        for _ in range(8)
    ])
    ablation_steps = [
        ("Ali20_noCWD7 (full)", ali_m, null_ali_sel),
        ("Ali20 common 30 (drop S62, S64)", {k: ali_m[k] for k in ali_m if k in g17_m}, null_30_sel),
        ("G17 common 30 (drop R34, S111)", {k: g17_m[k] for k in ali_m if k in g17_m}, null_30_sel),
        ("G17_noCWD8 (full)", g17_m, null_g17_sel),
        ("G17_noCWD8 + Cons S29 & S42 only", {**g17_m, "S29": con_m["S29"], "S42": con_m["S42"]}, null_g17_sel),
        ("Consensus22_noCWD8 (no S5)", {k: v for k, v in con_m.items() if k != "S5"}, null_g17_sel),
        ("Consensus22_noCWD8 (full)", con_m, null_con_sel),
        ("Ali20_noCWD7 + Cons S29 & S42 only", {**ali_m, "S29": con_m["S29"], "S42": con_m["S42"]}, null_ali_sel),
        ("Ali20_noCWD7 + Cons S29,S42,S55,S175,S54,S60,S24", {**ali_m, **{k: con_m[k] for k in ("S29", "S42", "S55", "S175", "S54", "S60", "S24")}}, null_ali_sel),
    ]
    ablation_7f = []
    for lbl, dct, n_arr in ablation_steps:
        rows_d = list(dct.values())
        L = extract_normals(rows_d)
        ae_o = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
        ge_o = og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"]
        mci_o = float(np.mean(np.abs(L[:, 2])))
        ab = dict(
            step=lbl, N=len(rows_d), mean_abs_ci=round(mci_o, 3),
            lrt_ali_eq=round(ae_o, 2), p_sel_ali_eq=round(float(np.mean(n_arr >= ae_o)), 4),
            lrt_gp45_eq=round(ge_o, 2), p_sel_gp45_eq=round(float(np.mean(n_arr >= ge_o)), 4),
        )
        ablation_7f.append(ab)
        print(f"    {lbl:50s} (N={ab['N']:2d}): <|ci|>={ab['mean_abs_ci']:.3f} | 0/90 LRT={ab['lrt_ali_eq']:4.2f} (p_sel={ab['p_sel_ali_eq']:.4f}) | GP45 LRT={ab['lrt_gp45_eq']:4.2f} (p_sel={ab['p_sel_gp45_eq']:.4f})")

    # ------------------------------------------------------------------
    # 7G. Uncertainty & Exact 2^K Degeneracy Propagation Against Selection Null (0/90 & GP+/-45)
    # ------------------------------------------------------------------
    print("\n  [7G] Uncertainty & Exact 2^K Degeneracy Propagation Under Baseline Selection Null:")
    degen_7g = {}
    for sn, rows in [("Ali20_noCWD7", ali_ncwd), ("G17_noCWD8", g17_ncwd), ("Consensus22_noCWD8", cons_ncwd)]:
        Nd = len(rows)
        null_iso_s = np.sort(null_cache_7a[sn]["iso_eq"])
        null_sel_s = np.sort(null_cache_7a[sn]["sel_eq"])
        def p_from(arr, val):
            return float((len(arr) - np.searchsorted(arr, val, side="left")) / len(arr))

        L_nom = extract_normals(rows)
        L_alt = L_nom.copy()
        didx = []
        for idx, r in enumerate(rows):
            deg = r.get("degeneracy", "full_3d")
            if deg == "no_rv":
                L_alt[idx] = og.mirror_no_rv_orbit_normal(L_nom[idx]); didx.append(idx)
            elif deg == "z_sign":
                L_alt[idx] = og.mirror_z_orbit_normal(r["a_as"], r["e"], r["i_deg"], r["Omega_deg"], r["omega_deg"], r["tp_yr"], 2008.0); didx.append(idx)

        K = len(didx)
        n_comb = 1 << K
        L_comb = np.broadcast_to(L_nom[None, :, :], (n_comb, Nd, 3)).copy()
        for bit, si in enumerate(didx):
            L_comb[((np.arange(n_comb) >> bit) & 1) == 1, si, :] = L_alt[si]
        lrt_a_c = og.two_watson_lrt_batch(L_comb, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
        lrt_g_c = og.two_watson_lrt_batch(L_comb, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)

        n_post = 2000
        Ld = np.empty((n_post, Nd, 3))
        for idx, r in enumerate(rows):
            incs = np.clip(rng.normal(r["i_deg"], max(0.01, r["di_deg"]), size=n_post), 0.01, 179.99)
            Oms = rng.normal(r["Omega_deg"], max(0.01, r["dOmega_deg"]), size=n_post)
            Li = og.orbit_normals(incs, Oms)
            if idx in didx:
                fl = rng.uniform(0.0, 1.0, size=n_post) < 0.5
                if r["degeneracy"] == "no_rv":
                    Li[fl] = og.mirror_no_rv_orbit_normal(Li[fl])
                else:
                    Lm = L_alt[idx]
                    im = math.degrees(math.acos(np.clip(Lm[2], -1.0, 1.0)))
                    omm = math.degrees(math.atan2(Lm[0], -Lm[1])) % 360.0
                    Li[fl] = og.orbit_normals(
                        np.clip(rng.normal(im, max(0.01, r["di_deg"]), int(np.sum(fl))), 0.01, 179.99),
                        rng.normal(omm, max(0.01, r["dOmega_deg"]), int(np.sum(fl))),
                    )
            Ld[:, idx, :] = Li
        la_p = og.two_watson_lrt_batch(Ld, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
        lg_p = og.two_watson_lrt_batch(Ld, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)
        pa_sel = np.array([p_from(null_sel_s, v) for v in la_p])
        pg_sel = np.array([p_from(null_sel_s, v) for v in lg_p])
        pa_iso = np.array([p_from(null_iso_s, v) for v in la_p])
        pg_iso = np.array([p_from(null_iso_s, v) for v in lg_p])

        def q55095(arr):
            return [round(float(np.percentile(arr, q)), 4) for q in (5, 50, 95)]

        degen_7g[sn] = dict(
            K=K, n_combinations=n_comb,
            enum_ali_iso=dict(min_p=round(p_from(null_iso_s, float(np.max(lrt_a_c))), 4), med_p=round(p_from(null_iso_s, float(np.median(lrt_a_c))), 4)),
            enum_ali_sel=dict(min_p=round(p_from(null_sel_s, float(np.max(lrt_a_c))), 4), med_p=round(p_from(null_sel_s, float(np.median(lrt_a_c))), 4)),
            enum_gp45_iso=dict(min_p=round(p_from(null_iso_s, float(np.max(lrt_g_c))), 4), med_p=round(p_from(null_iso_s, float(np.median(lrt_g_c))), 4)),
            enum_gp45_sel=dict(min_p=round(p_from(null_sel_s, float(np.max(lrt_g_c))), 4), med_p=round(p_from(null_sel_s, float(np.median(lrt_g_c))), 4)),
            post_1xG_deg_ali_iso_5_50_95=q55095(pa_iso),
            post_1xG_deg_ali_sel_5_50_95=q55095(pa_sel),
            post_1xG_deg_ali_sel_frac_lt005=round(float(np.mean(pa_sel < 0.05)), 4),
            post_1xG_deg_gp45_iso_5_50_95=q55095(pg_iso),
            post_1xG_deg_gp45_sel_5_50_95=q55095(pg_sel),
            post_1xG_deg_gp45_sel_frac_lt005=round(float(np.mean(pg_sel < 0.05)), 4),
        )
        d = degen_7g[sn]
        print(f"    {sn:18s} (2^{K}={n_comb}): sel 0/90 enum min/med={d['enum_ali_sel']['min_p']:.4f}/{d['enum_ali_sel']['med_p']:.4f} (1xG+deg {d['post_1xG_deg_ali_sel_5_50_95']}) | GP45 enum min/med={d['enum_gp45_sel']['min_p']:.4f}/{d['enum_gp45_sel']['med_p']:.4f} (1xG+deg {d['post_1xG_deg_gp45_sel_5_50_95']})")

    # ------------------------------------------------------------------
    # 7H. Selection-Adjusted Frequentist f_95 Upper Bounds (Consensus22_noCWD8, N=33)
    # ------------------------------------------------------------------
    print("\n  [7H] Selection-Adjusted Frequentist Upper Bounds (Consensus22_noCWD8, N=33):")
    L33 = extract_normals(cons_ncwd)
    f_grid = np.linspace(0.0, 1.0, 41)
    f_cal = np.linspace(0.0, 1.0, 21)
    ul_7h = {}
    for rms_deg in (10.0, 15.0, 20.0, 25.0, 30.0):
        kap = og.kappa_for_rms_angle_deg(rms_deg)
        M_k = float(og.watson_M(kap))
        ll_a = profile_ll_single_f(L33, u_black, u_red, kap, f_grid, w_fixed=0.5)
        ll_g = profile_ll_single_f(L33, u_gp1, u_gp2, kap, f_grid, w_fixed=0.5)
        fha = float(f_grid[int(np.argmax(ll_a))]); qoa = 2.0 * (np.max(ll_a) - ll_a)
        fhg = float(f_grid[int(np.argmax(ll_g))]); qog = 2.0 * (np.max(ll_g) - ll_g)
        pa_l, pg_l = [], []
        n_cal = 2000
        for idx_fc, f_true in enumerate(f_cal):
            L_bg = _draw_sel_normals(rng, pe_all, pl_all, 25, 8, n_cal).reshape(-1, 3)
            is_p = rng.uniform(0.0, 1.0, n_cal * 33) < f_true
            n_p = int(np.sum(is_p))
            if n_p > 0:
                w1 = rng.uniform(0.0, 1.0, n_p) < 0.5
                n1 = int(np.sum(w1)); n2 = n_p - n1
                Lp = np.empty((n_p, 3))
                if n1 > 0: Lp[w1] = og.sample_watson_axis(rng, u_black, kap, n1)
                if n2 > 0: Lp[~w1] = og.sample_watson_axis(rng, u_red, kap, n2)
                L_bg[is_p] = Lp
            Ls = L_bg.reshape(n_cal, 33, 3)
            dmix = 0.5 * (np.exp(kap * (Ls[:, :, 1]**2)) + np.exp(kap * (Ls[:, :, 0]**2))) / M_k
            ll_t = np.sum(np.log((1.0 - f_true) + f_true * dmix), axis=1)
            fhs, llm = og._solve_1d_mix_batch(np.ones_like(dmix), dmix, n_bisect=28)
            qs = np.where(fhs > f_true, 0.0, np.maximum(0.0, 2.0 * (np.maximum(0.0, llm) - ll_t)))
            qa = 0.0 if fha > f_true else float(qoa[idx_fc * 2])
            qg = 0.0 if fhg > f_true else float(qog[idx_fc * 2])
            pa_l.append(float(np.mean(qs >= qa)))
            pg_l.append(float(np.mean(qs >= qg)))
        def interp_ul(p_arr, alpha, fh):
            for k in range(len(f_cal) - 1):
                if f_cal[k] >= fh and p_arr[k] >= alpha and p_arr[k + 1] < alpha:
                    return float(f_cal[k] + (p_arr[k] - alpha) / max(1e-12, p_arr[k] - p_arr[k + 1]) * (f_cal[k + 1] - f_cal[k]))
            return 1.0 if p_arr[-1] >= alpha else float(f_cal[0])
        ul_7h[str(int(rms_deg))] = dict(
            f90_ali_selbg=round(interp_ul(pa_l, 0.10, fha), 3),
            f95_ali_selbg=round(interp_ul(pa_l, 0.05, fha), 3),
            f95_gp45_selbg=round(interp_ul(pg_l, 0.05, fhg), 3),
        )
        u = ul_7h[str(int(rms_deg))]
        print(f"    RMS={rms_deg:4.1f} deg: Ali f90={u['f90_ali_selbg']:.3f}, f95={u['f95_ali_selbg']:.3f} | GP45 f95={u['f95_gp45_selbg']:.3f}")

    print(f"  [Module 7 finished in {time.time() - t0:.1f}s]")
    return dict(
        primary_selection_null=primary_7a,
        sensitivity_grid=sens_7b,
        matched_ae_selection_null=matched_7c,
        convergence_Nmc=conv_nmc,
        convergence_Nsim=conv_nsim,
        power_sel3d_vs_incfixed=power_comp_7e,
        ablation_bridge=ablation_7f,
        degeneracy_propagation_sel_null=degen_7g,
        upper_bounds_sel_bg_N33=ul_7h,
    )


# ===========================================================================
# MODULE 7I (Extension): Non-Parametric Two-Plane Stats (Q4, theta_min, F<=20),
# Extended Physical Selection (Cored Late Cusp, RV Cut, z_sign Lower-e Branch),
# and Geometric CWD Exclusion Cone Sensitivity
# ===========================================================================

KM_S_PER_AS_YR = og.R0_PC * 4.74047  # 1 arcsec/yr at R0=8277 pc ~ 39,237 km/s


def _sim_rv_selection(rng, n_sim, gamma, r_fov=1.0, snr_acc_min=8.0, rv_min_kms=0.0):
    """Forward selection adding spectroscopic |v_z| >= rv_min_kms detectability."""
    alpha = 2.0 - gamma
    p = alpha + 1.0
    a = (0.10**p + rng.uniform(0.0, 1.0, n_sim) * (5.0**p - 0.10**p)) ** (1.0 / p)
    e = np.clip(np.sqrt(rng.uniform(0.0, 1.0, n_sim)), 0.0, 0.995)
    cos_i = rng.uniform(-1.0, 1.0, n_sim)
    sin_i = np.sqrt(np.maximum(0.0, 1.0 - cos_i * cos_i))
    Om = rng.uniform(0.0, 2.0 * np.pi, n_sim)
    om = rng.uniform(0.0, 2.0 * np.pi, n_sim)
    M0 = rng.uniform(0.0, 2.0 * np.pi, n_sim)
    cO, sO, co, so = np.cos(Om), np.sin(Om), np.cos(om), np.sin(om)
    Px = cO * co - sO * so * cos_i; Py = sO * co + cO * so * cos_i; Pz = so * sin_i
    Qx = -cO * so - sO * co * cos_i; Qy = -sO * so + cO * co * cos_i; Qz = co * sin_i
    ts = np.linspace(-10.0, 10.0, 21)
    u2 = 0.5 * (ts**2 - np.mean(ts**2))
    w2 = u2 / np.sum(u2**2)
    sig_acc = 0.5e-3 * math.sqrt(float(np.sum(w2**2)))
    nm = np.sqrt(og.GM_AS3_YR2 / (a**3))
    fac = np.sqrt(1.0 - e * e)
    out_ci = []
    for i0 in range(0, n_sim, 30000):
        i1 = min(n_sim, i0 + 30000)
        Mt = M0[i0:i1, None] + nm[i0:i1, None] * ts[None, :]
        ec = e[i0:i1, None]
        Et = og.solve_kepler_vec(Mt, ec, n_iter=5)
        cE = np.cos(Et) - ec
        sE = fac[i0:i1, None] * np.sin(Et)
        ac = a[i0:i1, None]
        xt = ac * (cE * Px[i0:i1, None] + sE * Qx[i0:i1, None])
        yt = ac * (cE * Py[i0:i1, None] + sE * Qy[i0:i1, None])
        rt = np.hypot(xt, yt)
        snr_a = np.hypot(xt @ w2, yt @ w2) / sig_acc
        E0 = Et[:, 10]
        edot = nm[i0:i1] / (1.0 - e[i0:i1] * np.cos(E0))
        vz0 = a[i0:i1] * edot * (-np.sin(E0) * Pz[i0:i1] + fac[i0:i1] * np.cos(E0) * Qz[i0:i1])
        vz_kms = np.abs(vz0) * KM_S_PER_AS_YR
        sel = (rt[:, 10] < r_fov) & (snr_a >= snr_acc_min) & (np.max(rt, axis=1) > 0.02) & (vz_kms >= rv_min_kms)
        if np.any(sel):
            out_ci.append(np.abs(cos_i[i0:i1][sel]))
    return np.concatenate(out_ci)


def _sample_matched_ae_ci_zsign_lowere(rows, rng, r_fov=1.0, snr_min=8.0, n_draws=20000):
    """
    Per-star matched-(a_k, e_k) FOV + acceleration selection where stars flagged
    degeneracy == 'z_sign' are placed on the lower-e (larger |L|, more edge-on)
    branch of their exact z -> -z degeneracy at mid-epoch.
    """
    ts_rel = np.linspace(-10.0, 10.0, 21)
    u_t = 0.5 * (ts_rel**2 - np.mean(ts_rel**2))
    w_acc = u_t / np.sum(u_t**2)
    sig_acc = 0.5e-3 * math.sqrt(float(np.sum(w_acc**2)))
    out_ci = np.empty((n_draws, len(rows)), dtype=float)
    for j, r in enumerate(rows):
        a_val, e_val = r["a_as"], r["e"]
        if a_val <= 0 or e_val >= 1.0:
            out_ci[:, j] = _sample_matched_ae_ci([r], rng, r_fov=r_fov, snr_min=snr_min, n_draws=n_draws)[:, 0]
            continue
        is_zs = (r.get("degeneracy", "full_3d") == "z_sign")
        nm = math.sqrt(og.GM_AS3_YR2 / (a_val**3))
        fac = math.sqrt(1.0 - e_val * e_val)
        coll = []
        while sum(len(c) for c in coll) < n_draws:
            m = 40000
            ci = rng.uniform(-1.0, 1.0, m)
            si = np.sqrt(np.maximum(0.0, 1.0 - ci * ci))
            Om = rng.uniform(0.0, 2.0 * np.pi, m)
            om = rng.uniform(0.0, 2.0 * np.pi, m)
            M0 = rng.uniform(0.0, 2.0 * np.pi, m)
            cO, sO, co, so = np.cos(Om), np.sin(Om), np.cos(om), np.sin(om)
            Px = cO * co - sO * so * ci; Py = sO * co + cO * so * ci; Pz = so * si
            Qx = -cO * so - sO * co * ci; Qy = -sO * so + cO * co * ci; Qz = co * si
            E0 = og.solve_kepler_vec(M0, np.full(m, e_val), n_iter=6)
            cE0 = np.cos(E0) - e_val; sE0 = fac * np.sin(E0)
            x0 = a_val * (cE0 * Px + sE0 * Qx); y0 = a_val * (cE0 * Py + sE0 * Qy)
            idx = np.nonzero(np.hypot(x0, y0) <= r_fov)[0]
            if len(idx) == 0:
                continue
            Mt = M0[idx, None] + nm * ts_rel[None, :]
            Et = og.solve_kepler_vec(Mt, np.full_like(Mt, e_val), n_iter=5)
            cEt = np.cos(Et) - e_val; sEt = fac * np.sin(Et)
            xt = a_val * (cEt * Px[idx, None] + sEt * Qx[idx, None])
            yt = a_val * (cEt * Py[idx, None] + sEt * Qy[idx, None])
            snr = np.hypot(xt @ w_acc, yt @ w_acc) / sig_acc
            ik = idx[(snr >= snr_min) & (np.max(np.hypot(xt, yt), axis=1) > 0.02)]
            if len(ik) == 0:
                continue
            ci_k = np.abs(ci[ik])
            if is_zs:
                E_k = E0[ik]
                edot = nm / (1.0 - e_val * np.cos(E_k))
                rx = x0[ik]; ry = y0[ik]; rz = a_val * (cE0[ik] * Pz[ik] + sE0[ik] * Qz[ik])
                vx = a_val * edot * (-np.sin(E_k) * Px[ik] + fac * np.cos(E_k) * Qx[ik])
                vy = a_val * edot * (-np.sin(E_k) * Py[ik] + fac * np.cos(E_k) * Qy[ik])
                vz = a_val * edot * (-np.sin(E_k) * Pz[ik] + fac * np.cos(E_k) * Qz[ik])
                Lx_o = ry * vz - rz * vy; Ly_o = rz * vx - rx * vz; Lz = rx * vy - ry * vx
                Lx_m = ry * vz + rz * vy; Ly_m = -rz * vx - rx * vz
                Lmax = np.sqrt(np.maximum(Lx_o**2 + Ly_o**2 + Lz**2, Lx_m**2 + Ly_m**2 + Lz**2))
                ci_k = np.abs(Lz) / Lmax
            coll.append(ci_k)
        out_ci[:, j] = np.concatenate(coll)[:n_draws]
    return out_ci


def run_module7i_nonparam_and_extended_sel(g17, ali, cons, p_short, rng):
    print("\n=== MODULE 7I: NON-PARAMETRIC Q4/THETA_MIN, EXTENDED SELECTION & CWD CONES ===")
    t0 = time.time()
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)
    pa_gp, _ = og.galactic_plane_pa_deg()
    u_gp1 = og.edge_on_plane_normal((pa_gp - 45.0) % 180.0)
    u_gp2 = og.edge_on_plane_normal((pa_gp + 45.0) % 180.0)

    g17_sp = {r["star"]: r["sp_type"] for r in g17}
    g17_deg = {r["star"]: r["degeneracy"] for r in g17}
    ali_ncwd = []
    for r in ali:
        if int(r["is_cwd"]) == 0:
            rc = dict(r)
            rc["sp_type"] = g17_sp.get(r["star"], "u")
            rc["degeneracy"] = g17_deg.get(r["star"], "full_3d")
            ali_ncwd.append(rc)
    g17_ncwd = [r for r in g17 if int(r["is_cwd"]) == 0]
    cons_ncwd = [r for r in cons if int(r["is_cwd"]) == 0]
    cons_plus_ncwd = [r for r in (cons + p_short) if int(r["is_cwd"]) == 0]

    # Baseline selection pools
    base_e = simulate_selection(rng, 200000, gamma=2.8, R_fov_as=1.0, snr_acc_min=8.0)
    base_l = simulate_selection(rng, 200000, gamma=1.2, R_fov_as=1.0, snr_acc_min=8.0)
    pe_all, pl_all = base_e["abs_ci_sample"], base_l["abs_ci_sample"]

    def nonparam_batch(Lb, u1, u2):
        c1 = np.abs(np.einsum("bni,i->bn", Lb, u1))
        c2 = np.abs(np.einsum("bni,i->bn", Lb, u2))
        ang = np.rad2deg(np.arccos(np.clip(np.maximum(c1, c2), 0.0, 1.0)))
        return np.mean(ang, axis=1), np.mean(ang <= 20.0, axis=1), np.mean(ang <= 25.0, axis=1), og.orthogonal_plane_Q4(Lb, u1, u2)

    # 1. Non-parametric two-plane statistics (50,000 MC under baseline selection null)
    nonparam_out = {}
    q4_null_33 = None
    strata_np = [
        ("Ali20_noCWD7", ali_ncwd, None),
        ("G17_noCWD8", g17_ncwd, None),
        ("Consensus22_noCWD8", cons_ncwd, None),
        ("Consensus22_noCWD8_early", [r for r in cons_ncwd if r["sp_type"] == "e"], None),
        ("Consensus22_noCWD8_late", [r for r in cons_ncwd if r["sp_type"] == "l"], None),
        ("Consensus22_noCWD8_a<0.5", [r for r in cons_ncwd if 0 < r["a_as"] < 0.5], "lt05"),
        ("Consensus22_noCWD8_a>=0.5", [r for r in cons_ncwd if r["a_as"] >= 0.5 or r["a_as"] < 0], "ge05"),
        ("Consensus22+PShort_noCWD", cons_plus_ncwd, None),
    ]
    print("  [7I-1] Non-parametric statistics (theta_min, F<=20, F<=25, selection-invariant Q4) [n_mc=50,000]:")
    for sn, rows, acut in strata_np:
        L = extract_normals(rows)
        ne = sum(r["sp_type"] != "l" for r in rows)
        nl = len(rows) - ne
        if acut == "lt05":
            pe = pe_all[base_e["a_sel_sample"] < 0.5]; pl = pl_all[base_l["a_sel_sample"] < 0.5]
        elif acut == "ge05":
            pe = pe_all[base_e["a_sel_sample"] >= 0.5]; pl = pl_all[base_l["a_sel_sample"] >= 0.5]
        else:
            pe, pl = pe_all, pl_all

        ma_a, f20_a, f25_a, q4_a = [float(x[0]) for x in nonparam_batch(L[None], u_black, u_red)]
        ma_g, f20_g, f25_g, q4_g = [float(x[0]) for x in nonparam_batch(L[None], u_gp1, u_gp2)]

        ma_n, f20_n, f25_n, q4_n = [], [], [], []
        for _ in range(20):
            Lb = _draw_sel_normals(rng, pe, pl, ne, nl, 2500)
            a1, a2, a3, a4 = nonparam_batch(Lb, u_black, u_red)
            ma_n.append(a1); f20_n.append(a2); f25_n.append(a3); q4_n.append(a4)
        ma_n = np.concatenate(ma_n); f20_n = np.concatenate(f20_n)
        f25_n = np.concatenate(f25_n); q4_n = np.concatenate(q4_n)
        if sn == "Consensus22_noCWD8":
            q4_null_33 = q4_n

        nonparam_out[sn] = dict(
            N=len(rows), null_mean_theta_deg=round(float(np.mean(ma_n)), 2),
            ali_theta_deg=round(ma_a, 2), p_sel_ali_theta=round(float(np.mean(ma_n <= ma_a)), 4),
            ali_f20=round(f20_a, 3), p_sel_ali_f20=round(float(np.mean(f20_n >= f20_a)), 4),
            ali_f25=round(f25_a, 3), p_sel_ali_f25=round(float(np.mean(f25_n >= f25_a)), 4),
            ali_Q4=round(q4_a, 4), p_sel_ali_Q4=round(float(np.mean(q4_n >= q4_a)), 4),
            gp45_theta_deg=round(ma_g, 2), p_sel_gp45_theta=round(float(np.mean(ma_n <= ma_g)), 4),
            gp45_f20=round(f20_g, 3), p_sel_gp45_f20=round(float(np.mean(f20_n >= f20_g)), 4),
            gp45_f25=round(f25_g, 3), p_sel_gp45_f25=round(float(np.mean(f25_n >= f25_g)), 4),
            gp45_Q4=round(q4_g, 4), p_sel_gp45_Q4=round(float(np.mean(q4_n >= q4_g)), 4),
        )
        o = nonparam_out[sn]
        print(f"    {sn:26s}: 0/90 [th={o['ali_theta_deg']:.2f} (p={o['p_sel_ali_theta']:.4f}), F20={o['ali_f20']:.3f} (p={o['p_sel_ali_f20']:.4f}), Q4={o['ali_Q4']:+.4f} (p={o['p_sel_ali_Q4']:.4f})] | GP45 [th={o['gp45_theta_deg']:.2f} (p={o['p_sel_gp45_theta']:.4f}), F20={o['gp45_f20']:.3f} (p={o['p_sel_gp45_f20']:.4f}), Q4={o['gp45_Q4']:+.4f} (p={o['p_sel_gp45_Q4']:.4f})]")

    # Q4 detection power for N=33 (2000 trials per cell)
    c95_q4 = float(np.percentile(q4_null_33, 95.0))
    c99_q4 = float(np.percentile(q4_null_33, 99.0))
    q4_power = dict(N=33, crit95=round(c95_q4, 4), crit99=round(c99_q4, 4), grid={})
    for rms in (15.0, 20.0, 25.0):
        kap = og.kappa_for_rms_angle_deg(rms)
        q4_power["grid"][str(int(rms))] = {}
        for ft in (0.3, 0.5, 0.7):
            n_tr = 2000
            Lb = _draw_sel_normals(rng, pe_all, pl_all, 25, 8, n_tr).reshape(-1, 3)
            is_p = rng.uniform(0.0, 1.0, n_tr * 33) < ft
            np_c = int(np.sum(is_p))
            if np_c > 0:
                w1 = rng.uniform(0.0, 1.0, np_c) < 0.5
                n1 = int(np.sum(w1)); n2 = np_c - n1
                Lp = np.empty((np_c, 3))
                if n1 > 0: Lp[w1] = og.sample_watson_axis(rng, u_black, kap, n1)
                if n2 > 0: Lp[~w1] = og.sample_watson_axis(rng, u_red, kap, n2)
                Lb[is_p] = Lp
            q4_s = og.orthogonal_plane_Q4(Lb.reshape(n_tr, 33, 3), u_black, u_red)
            q4_power["grid"][str(int(rms))][str(ft)] = dict(
                p05=round(float(np.mean(q4_s >= c95_q4)), 3),
                p01=round(float(np.mean(q4_s >= c99_q4)), 3),
            )
    print(f"  [7I-1] Q4 power (N=33, RMS=20, f=0.5): P(<0.05)={q4_power['grid']['20']['0.5']['p05']}, P(<0.01)={q4_power['grid']['20']['0.5']['p01']}")

    # 2. Extended physical selection (cored late cusp, spectroscopic RV cut, matched-(a,e) lower-e z_sign)
    print("  [7I-2] Extended physical selection models (cored late cusp, RV cut, matched lower-e z_sign):")
    ext_sel_out = {}
    main3 = [("Ali20_noCWD7", ali_ncwd), ("G17_noCWD8", g17_ncwd), ("Consensus22_noCWD8", cons_ncwd)]
    obs3 = {}
    for sn, rows in main3:
        L = extract_normals(rows)
        obs3[sn] = dict(
            ne=sum(r["sp_type"] != "l" for r in rows), nl=sum(r["sp_type"] == "l" for r in rows),
            ae=og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"],
            ge=og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"],
        )

    for clabel, pe_c, pl_c in [
        ("Cored late cusp (gamma_late=0.5)", pe_all, simulate_selection(rng, 200000, gamma=0.5, R_fov_as=1.0, snr_acc_min=8.0)["abs_ci_sample"]),
        ("Flat late core (gamma_late=0.0)", pe_all, simulate_selection(rng, 200000, gamma=0.0, R_fov_as=1.0, snr_acc_min=8.0)["abs_ci_sample"]),
        ("Baseline + RV |vz|>=50 km/s", _sim_rv_selection(rng, 150000, gamma=2.8, rv_min_kms=50.0), _sim_rv_selection(rng, 150000, gamma=1.2, rv_min_kms=50.0)),
        ("Baseline + RV |vz|>=100 km/s", _sim_rv_selection(rng, 150000, gamma=2.8, rv_min_kms=100.0), _sim_rv_selection(rng, 150000, gamma=1.2, rv_min_kms=100.0)),
    ]:
        entry = dict(mean_ci_early=round(float(np.mean(pe_c)), 3), mean_ci_late=round(float(np.mean(pl_c)), 3), samples={})
        for sn, _ in main3:
            o = obs3[sn]
            eq_a = np.concatenate([
                og.two_watson_lrt_batch(_draw_sel_normals(rng, pe_c, pl_c, o["ne"], o["nl"], 2500), u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14)
                for _ in range(8)
            ])
            entry["samples"][sn] = dict(
                p_ali_eq=round(float(np.mean(eq_a >= o["ae"])), 4),
                p_gp45_eq=round(float(np.mean(eq_a >= o["ge"])), 4),
            )
        ext_sel_out[clabel] = entry
        sA, sG, sC = entry["samples"]["Ali20_noCWD7"], entry["samples"]["G17_noCWD8"], entry["samples"]["Consensus22_noCWD8"]
        print(f"    {clabel:34s} | Ali={sA['p_ali_eq']:.4f}/{sA['p_gp45_eq']:.4f} | G17={sG['p_ali_eq']:.4f}/{sG['p_gp45_eq']:.4f} | Con={sC['p_ali_eq']:.4f}/{sC['p_gp45_eq']:.4f}")

    # Matched-(a,e) R_FOV=1.0'' + SNR>=8 with lower-e z_sign branch on actual z_sign stars
    matched_zs = {}
    for sn, rows in [("G17_noCWD8", g17_ncwd), ("Consensus22_noCWD8", cons_ncwd),
                     ("Consensus22_noCWD8_a>=0.5", [r for r in cons_ncwd if r["a_as"] >= 0.5 or r["a_as"] < 0])]:
        L = extract_normals(rows)
        ae_o = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
        ge_o = og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"]
        mci_o = float(np.mean(np.abs(L[:, 2])))
        ci_mat = _sample_matched_ae_ci_zsign_lowere(rows, rng, r_fov=1.0, snr_min=8.0, n_draws=20000)
        eq_a = np.concatenate([
            og.two_watson_lrt_batch(
                np.stack([
                    np.sqrt(np.maximum(0.0, 1.0 - (ci_mat[i0:i0+2500] * sgn)**2)) * np.sin(Om),
                    -np.sqrt(np.maximum(0.0, 1.0 - (ci_mat[i0:i0+2500] * sgn)**2)) * np.cos(Om),
                    ci_mat[i0:i0+2500] * sgn,
                ], axis=-1),
                u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14,
            )
            for i0 in range(0, 20000, 2500)
            for sgn, Om in [(rng.choice([-1.0, 1.0], size=(2500, len(rows))), rng.uniform(0.0, 2.0 * np.pi, size=(2500, len(rows))))]
        ])
        matched_zs[sn] = dict(
            N=len(rows), obs_mean_abs_ci=round(mci_o, 3), pred_mean_abs_ci=round(float(np.mean(ci_mat)), 3),
            p_mci_edge=round(float(np.mean(np.mean(ci_mat, axis=1) <= mci_o)), 4),
            p_ali_eq=round(float(np.mean(eq_a >= ae_o)), 4),
            p_gp45_eq=round(float(np.mean(eq_a >= ge_o)), 4),
        )
        m = matched_zs[sn]
        print(f"    Matched(a,e)+z_sign_lowere [{sn:25s}]: <|ci|>={m['obs_mean_abs_ci']:.3f} vs {m['pred_mean_abs_ci']:.3f} | 0/90={m['p_ali_eq']:.4f} | GP45={m['p_gp45_eq']:.4f}")

    # 3. Geometric CWD cone exclusion check around (Om=104, i=126)
    u_cwd = og.orbit_normals([126.0], [104.0])[0]
    cwd_cones = {}
    for cname, all_rows in [("Ali20_ALL", ali), ("G17_ALL", g17), ("Consensus22_ALL", cons)]:
        cwd_cones[cname] = {}
        for cone in (20.0, 25.0, 30.0):
            kept = [r for r in all_rows if math.degrees(math.acos(np.clip(float(np.dot(og.orbit_normals([r["i_deg"]], [r["Omega_deg"]])[0], u_cwd)), -1.0, 1.0))) >= cone]
            Lk = extract_normals(kept)
            cwd_cones[cname][f"ge_{int(cone)}deg"] = dict(
                N=len(kept),
                lrt_ali_eq=round(og.two_watson_loglik_ratio(Lk, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"], 2),
                lrt_gp45_eq=round(og.two_watson_loglik_ratio(Lk, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"], 2),
                mean_abs_ci=round(float(np.mean(np.abs(Lk[:, 2]))), 3),
            )

    print(f"  [Module 7I finished in {time.time() - t0:.1f}s]")
    return dict(
        nonparametric_stats=nonparam_out,
        Q4_power_N33=q4_power,
        extended_selection_models=ext_sel_out,
        matched_ae_zsign_lowere=matched_zs,
        geometric_cwd_cones=cwd_cones,
    )


def main():
    t_start = time.time()
    rng = np.random.default_rng(20261227)
    rng_sel = np.random.default_rng(20261231)
    rng_ext = np.random.default_rng(2026123102)

    g17 = load_csv("gillessen2017_orbits.csv")
    ali = load_csv("ali2020_orbits.csv")
    ali_lin = load_csv("ali2020_linear.csv")
    vf22 = load_csv("vonfellenberg2022_orbits.csv")
    p_short = load_csv("peissker_short_orbits.csv")
    p24 = load_csv("peissker2024_dusty.csv")
    cons = load_csv("consensus2022_orbits.csv")

    results = {}
    results["module1_geometry_benchmarks"] = run_module1(g17, ali, cons)
    results["module2_ali_circular_audit"] = run_module2(ali, ali_lin, rng)
    results["module3_3d_axial_battery"] = run_module3(g17, ali, vf22, cons, p_short, p24, rng)
    results["module4_upper_bounds_power"] = run_module4(g17, cons, p_short, rng)
    results["module5_selection_forward_model"] = run_module5(g17, cons, rng)
    results["module6_uncertainty_degeneracy"] = run_module6(g17, cons, rng)
    results["module7_selection_null_two_plane"] = run_module7_selection_null(g17, ali, vf22, cons, p_short, rng_sel)
    results["module7_selection_null_two_plane"]["nonparametric_and_extended_selection"] = run_module7i_nonparam_and_extended_sel(g17, ali, cons, p_short, rng_ext)
    results["runtime_sec"] = round(time.time() - t_start, 2)

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDONE in {results['runtime_sec']}s. Saved full results to {OUT_JSON}")


if __name__ == "__main__":
    main()
