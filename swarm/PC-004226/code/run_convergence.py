"""
Convergence, Numerical Resolution, and Physical Sensitivity Verification Suite (PC-004226).

Tests every relied-on numerical parameter ONE order/resolution beyond production settings:
  1. Velocity-space integration grid: dv = 5.0, 2.0 (prod), 1.0 km/s
  2. Non-parametric RBF smoothing: s = 0.1, 0.35 (prod), 1.0
  3. Wavelet polarization threshold: sigma_B > 0.6, 0.7 (prod), 0.8, 0.9 (raw vs excess)
  4. Wavenumber band bounds: k_par*di in [0.2, 4.0], [0.3, 5.0] (prod), [0.3, 8.0]
  5. Hot-plasma Bessel truncation: n_max = 4, 8 (prod), 12, 16 (at theta = 30 deg & 82 deg)
  6. Hot-plasma k-grid resolution: N_k = 24, 42 (prod), 64
  7. Azimuthal Doppler projection (c_az = 0.25, 2/pi, 1.0), density (+-15%), Te (+-30%),
     and SPAN-I FOV cutoff (phi_max = 160 deg vs 170 deg on E8_Bowen25).

Saves compact JSON to <cache_dir>/convergence_results.json.
"""
import sys, os, glob, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cdflib, numpy as np
from datetime import datetime, timezone

import wavelet_sh_let as wsl
import vdf_icw_ql as viq
import oblique_budget as ob
from run_full_survey import fast_tt2000_to_unix

QE = 1.602176634e-19
MP = 1.67262192369e-27
MU0 = 4.0e-7 * np.pi


def load_case(dt, mag_hrs, t_start, t_end, phi_max=160.0, base="psp_cache"):
    c3 = cdflib.CDF(f"{base}/cdf_l3/psp_swp_spi_sf00_l3_mom_{dt}_v04.cdf")
    c2 = cdflib.CDF(f"{base}/cdf_vdf/psp_swp_spi_sf00_l2_8dx32ex8a_{dt}_v04.cdf")
    t3 = fast_tt2000_to_unix(c3.varget("Epoch"))
    t2 = fast_tt2000_to_unix(c2.varget("Epoch"))
    ts = datetime.strptime(f"{dt} {t_start}", "%Y%m%d %H:%M").replace(tzinfo=timezone.utc).timestamp()
    te = datetime.strptime(f"{dt} {t_end}", "%Y%m%d %H:%M").replace(tzinfo=timezone.utc).timestamp()

    tm_l, bm_l = [], []
    for h in mag_hrs:
        fs_ = glob.glob(f"{base}/cdf_mag/psp_fld_l2_mag_rtn_{dt}{h:02d}_*.cdf")
        cm = cdflib.CDF(fs_[0])
        tm_ = fast_tt2000_to_unix(cm.varget("epoch_mag_RTN"))
        bm_ = np.array(cm.varget("psp_fld_l2_mag_RTN"), dtype=float)
        m_ = (tm_ >= ts) & (tm_ < te) & np.all(np.isfinite(bm_), axis=1) & (np.linalg.norm(bm_, axis=1) < 1e5)
        tm_l.append(tm_[m_]); bm_l.append(bm_[m_])
    tB = np.concatenate(tm_l); B = np.concatenate(bm_l, axis=0)
    fs = float(1.0 / np.median(np.diff(tB)))

    idx3 = np.where((t3 >= ts) & (t3 < te))[0]
    i3_0, i3_1 = int(idx3[0]), int(idx3[-1])
    t3w = t3[i3_0:i3_1+1]
    dens = np.array(c3.varget("DENS", startrec=i3_0, endrec=i3_1), dtype=float)
    vel_rtn = np.array(c3.varget("VEL_RTN_SUN", startrec=i3_0, endrec=i3_1), dtype=float)
    sc_vel = np.array(c3.varget("SC_VEL_RTN_SUN", startrec=i3_0, endrec=i3_1), dtype=float)
    vel_rel = vel_rtn - sc_vel
    vel_inst = np.array(c3.varget("VEL_INST", startrec=i3_0, endrec=i3_1), dtype=float)
    b_inst = np.array(c3.varget("MAGF_INST", startrec=i3_0, endrec=i3_1), dtype=float)
    tt = np.array(c3.varget("T_TENSOR_INST", startrec=i3_0, endrec=i3_1), dtype=float)
    ef_phi = np.array(c3.varget("EFLUX_VS_PHI", startrec=i3_0, endrec=i3_1), dtype=float)
    phi_v = np.array(c3.varget("PHI_VALS", startrec=i3_0, endrec=i3_1), dtype=float)
    peak_phi = phi_v[np.arange(len(phi_v)), np.argmax(np.where(np.isfinite(ef_phi), ef_phi, -1), axis=1)]

    qtn_files = glob.glob(f"{base}/cdf_l3/psp_fld_l3_sqtn_rfs_v1v2_{dt}_*.cdf")
    if qtn_files:
        cq = cdflib.CDF(qtn_files[0])
        tq = fast_tt2000_to_unix(cq.varget("Epoch"))
        neq = np.array(cq.varget("electron_density"), dtype=float)
        teq = np.array(cq.varget("electron_core_temperature"), dtype=float)
        okq = np.isfinite(neq) & (neq > 0) & (neq < 1e6)
        n0_cm3 = float(np.nanmedian(np.interp(t3w, tq[okq], neq[okq])))
        okt = np.isfinite(teq) & (teq > 0) & (teq < 1e4)
        Te_eV = float(np.nanmedian(np.interp(t3w, tq[okt], teq[okt]))) if okt.sum() > 10 else 55.0
    else:
        n_roll = np.array([np.nanmax(dens[max(0,i-5):min(len(dens),i+5)]) for i in range(len(dens))])
        n0_cm3 = float(np.nanmedian(n_roll))
        Te_eV = 50.0

    B0_nT = float(np.linalg.norm(B.mean(axis=0)))
    vA_ms = (B0_nT * 1e-9) / np.sqrt(MU0 * (n0_cm3 * 1e6) * MP)
    # Spacecraft-frame flow speed & field-flow angle (VEL_RTN_SUN - SC_VEL_RTN_SUN)
    Vsw_ms = float(np.linalg.norm(np.nanmedian(vel_rel, axis=0) * 1e3))
    Vsw_mag_med_ms = float(np.nanmedian(np.linalg.norm(vel_rel, axis=1)) * 1e3)
    B_spi = np.column_stack([np.interp(t3w, tB, B[:,i]) for i in range(3)])
    cos_i = np.clip(np.abs(np.sum(B_spi*vel_rel, axis=1)/np.maximum(np.linalg.norm(B_spi,axis=1)*np.linalg.norm(vel_rel,axis=1),1e-9)), 0, 1)
    th_arr = np.degrees(np.arccos(cos_i))
    thVB = float(np.nanmean(th_arr))
    thVB_med = float(np.nanmedian(th_arr))
    Vsw_inst_ms = float(np.linalg.norm(np.nanmedian(vel_inst, axis=0) * 1e3))
    cos_in = np.clip(np.abs(np.sum(b_inst*vel_inst, axis=1)/np.maximum(np.linalg.norm(b_inst,axis=1)*np.linalg.norm(vel_inst,axis=1),1e-9)), 0, 1)
    thVB_inst = float(np.nanmean(np.degrees(np.arccos(cos_in))))

    bm = np.linalg.norm(b_inst, axis=1); bh = b_inst/np.maximum(bm[:,None], 1e-12)
    Tpar_l3 = (bh[:,0]**2*tt[:,0]+bh[:,1]**2*tt[:,1]+bh[:,2]**2*tt[:,2]+2*(bh[:,0]*bh[:,1]*tt[:,3]+bh[:,0]*bh[:,2]*tt[:,4]+bh[:,1]*bh[:,2]*tt[:,5]))
    Tperp_l3 = 0.5*(tt[:,0]+tt[:,1]+tt[:,2]-Tpar_l3)
    wp_l3 = float(np.sqrt(2*np.nanmedian(Tperp_l3)*QE/MP))
    wa_l3 = float(np.sqrt(2*np.nanmedian(Tpar_l3)*QE/MP))

    idx2 = np.where((t2 >= ts) & (t2 < te))[0]
    i2_0, i2_1 = int(idx2[0]), int(idx2[-1])
    t2w = t2[i2_0:i2_1+1]
    ef_blk = np.asarray(c2.varget("EFLUX", startrec=i2_0, endrec=i2_1), dtype=np.float32)
    en_blk = np.asarray(c2.varget("ENERGY", startrec=i2_0, endrec=i2_1), dtype=np.float32)
    th_blk = np.asarray(c2.varget("THETA", startrec=i2_0, endrec=i2_1), dtype=np.float32)
    ph_blk = np.asarray(c2.varget("PHI", startrec=i2_0, endrec=i2_1), dtype=np.float32)

    fit_1c, fit_bm, rbf_data, _ = viq.fit_3d_vdf_ensemble(
        ef_blk, en_blk, th_blk, ph_blk, t2w, t3w, vel_inst, b_inst, peak_phi,
        wp_l3, wa_l3, n0_cm3*1e6, vA_ms, phi_max=phi_max, n_slices_fit=40, n_slices_rbf=120
    )

    # Average wavelet spectrum over 12 chunks
    clen = int(56.0 * fs)
    starts = np.linspace(0, len(B) - clen, 12, dtype=int)
    P_lh_d = {st: 0.0 for st in [0.6, 0.7, 0.8, 0.9]}
    P_rh_d = {st: 0.0 for st in [0.6, 0.7, 0.8, 0.9]}
    P_tot_a = 0.0
    for s0 in starts:
        Bc = B[s0:s0+clen]
        b0c = Bc.mean(axis=0); b0cn = np.linalg.norm(b0c); bhc = b0c/b0cn
        rf = np.array([0.,0.,1.]) if abs(bhc[2])<0.9 else np.array([0.,1.,0.])
        e1c = np.cross(rf, bhc); e1c/=np.linalg.norm(e1c); e2c = np.cross(bhc, e1c)
        Bfc = np.column_stack([Bc@e1c, Bc@e2c, Bc@bhc])
        fw, Wc, sBc = wsl.morlet_wavelet_fac(Bfc, fs, f_min=0.4, f_max=70.0, n_freqs=72)
        for st in [0.6, 0.7, 0.8, 0.9]:
            sp_ = wsl.extract_lh_icw_spectrum(fw, Wc, sBc, b0cn, vA_ms, Vsw_ms, np.radians(thVB), sigma_thresh=st)
            P_lh_d[st] = P_lh_d[st] + sp_["P_LH_f"] / len(starts)
            P_rh_d[st] = P_rh_d[st] + sp_["P_RH_f"] / len(starts)
            if st == 0.7:
                spec_ref = sp_
                P_tot_a = P_tot_a + (sp_["P_perp_tot"] + sp_["P_par_tot"]) / len(starts)

    return dict(B0_nT=B0_nT, n0_cm3=n0_cm3, Te_eV=Te_eV, vA_ms=vA_ms, Vsw_ms=Vsw_ms, thVB=thVB,
                Vsw_mag_med_ms=Vsw_mag_med_ms, thVB_med=thVB_med,
                Vsw_inst_ms=Vsw_inst_ms, thVB_inst=thVB_inst,
                fit_bm=fit_bm, rbf_data=rbf_data, fw=fw, k_par=spec_ref["k_par"], df_dk=spec_ref["df_dk"],
                P_lh_d=P_lh_d, P_rh_d=P_rh_d, P_tot=P_tot_a,
                raw_vdf=(ef_blk, en_blk, th_blk, ph_blk, t2w, t3w, vel_inst, b_inst, peak_phi, wp_l3, wa_l3))


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", default="psp_cache")
    args = ap.parse_args()
    t0 = time.time()
    out = {}
    cases = [
        ("E8_Ervin26",   "20210428", [6, 12], "11:00", "13:00", 170.0),
        ("E21_NearIsoA", "20240930", [0],     "02:30", "05:30", 160.0),
    ]
    for cname, dt, hrs, ts, te, pm in cases:
        print(f"\n=== CONVERGENCE & SENSITIVITY: {cname} ===", flush=True)
        d = load_case(dt, hrs, ts, te, phi_max=pm, base=args.cache_dir)
        B0_nT, vA_ms, Vsw_ms, thVB = d["B0_nT"], d["vA_ms"], d["Vsw_ms"], d["thVB"]
        Op = QE * (B0_nT*1e-9) / MP
        f_cp = Op / (2*np.pi)
        di_m = vA_ms / Op
        rho_i = d["fit_bm"]["w_c_perp"] / Op
        P_lh_ex_07 = np.maximum(d["P_lh_d"][0.7] - d["P_rh_d"][0.7], 0.0)
        I_k_ex_07 = (P_lh_ex_07 / (B0_nT**2)) * d["df_dk"]
        P_turb = np.maximum(d["P_tot"] - P_lh_ex_07, 0.0)

        c_rec = {}
        # 1. Velocity grid convergence dv = 5.0, 2.0, 1.0 km/s
        dv_res = {}
        for dv in [5.0, 2.0, 1.0]:
            vp = np.linspace(0, 6e5, int(round(600/dv))+1)
            vpa = np.linspace(-6e5, 6e5, int(round(1200/dv))+1)
            VP, VPA = np.meshgrid(vp, vpa, indexing="ij")
            _, dvp_bm, dvpa_bm = viq.eval_bimax_f_and_grads(d["fit_bm"], VP, VPA)
            q_bm = viq.compute_parallel_q_icw(d["k_par"], I_k_ex_07, B0_nT, vA_ms, vp, vpa, dvp_bm, dvpa_bm, kdi_min=0.3, kdi_max=5.0)["Q_net"]
            dv_res[str(dv)] = q_bm
        c_rec["dv_grid_kms"] = dv_res
        rel_dv = abs(dv_res["2.0"] - dv_res["1.0"]) / max(abs(dv_res["1.0"]), 1e-30)
        print(f"  1. dv grid (5/2/1 km/s): {dv_res['5.0']:+.4e} / {dv_res['2.0']:+.4e} / {dv_res['1.0']:+.4e} (2 vs 1 km/s diff = {rel_dv*100:.4f}%)", flush=True)

        # 2. RBF smoothing sensitivity (s = 0.1, 0.35, 1.0) at dv=2 km/s
        vp2 = np.linspace(0, 6e5, 301); vpa2 = np.linspace(-6e5, 6e5, 601)
        rbf_res = {}
        for sm in [0.1, 0.35, 1.0]:
            _, dvp_r, dvpa_r = viq.reconstruct_rbf_vdf_from_binned(d["rbf_data"], d["fit_bm"], vp2, vpa2, smoothing=sm)
            rbf_res[str(sm)] = viq.compute_parallel_q_icw(d["k_par"], I_k_ex_07, B0_nT, vA_ms, vp2, vpa2, dvp_r, dvpa_r, kdi_min=0.3, kdi_max=5.0)["Q_net"]
        c_rec["rbf_smoothing"] = rbf_res
        print(f"  2. RBF smoothing (0.1/0.35/1.0): {rbf_res['0.1']:+.3e} / {rbf_res['0.35']:+.3e} / {rbf_res['1.0']:+.3e}", flush=True)

        # 3. Wavelet sigma_thresh & raw vs excess
        VP2, VPA2 = np.meshgrid(vp2, vpa2, indexing="ij")
        _, dvp_bm2, dvpa_bm2 = viq.eval_bimax_f_and_grads(d["fit_bm"], VP2, VPA2)
        sig_res = {}
        for st in [0.6, 0.7, 0.8, 0.9]:
            I_raw = (d["P_lh_d"][st] / (B0_nT**2)) * d["df_dk"]
            I_ex  = (np.maximum(d["P_lh_d"][st] - d["P_rh_d"][st], 0.0) / (B0_nT**2)) * d["df_dk"]
            sig_res[f"raw_{st}"] = viq.compute_parallel_q_icw(d["k_par"], I_raw, B0_nT, vA_ms, vp2, vpa2, dvp_bm2, dvpa_bm2, kdi_min=0.3, kdi_max=5.0)["Q_net"]
            sig_res[f"ex_{st}"]  = viq.compute_parallel_q_icw(d["k_par"], I_ex,  B0_nT, vA_ms, vp2, vpa2, dvp_bm2, dvpa_bm2, kdi_min=0.3, kdi_max=5.0)["Q_net"]
        c_rec["sigma_thresh"] = sig_res
        print(f"  3. sigma_thresh ex (0.6/0.7/0.8/0.9): {sig_res['ex_0.6']:+.3e} / {sig_res['ex_0.7']:+.3e} / {sig_res['ex_0.8']:+.3e} / {sig_res['ex_0.9']:+.3e}", flush=True)

        # 4. k_par*di band limits
        kband_res = {}
        for klo, khi in [(0.2, 4.0), (0.3, 5.0), (0.3, 8.0)]:
            kband_res[f"{klo}_{khi}"] = viq.compute_parallel_q_icw(d["k_par"], I_k_ex_07, B0_nT, vA_ms, vp2, vpa2, dvp_bm2, dvpa_bm2, kdi_min=klo, kdi_max=khi)["Q_net"]
        c_rec["kdi_bounds"] = kband_res
        print(f"  4. k_par*di bounds ([0.2,4]/[0.3,5]/[0.3,8]): {kband_res['0.2_4.0']:+.3e} / {kband_res['0.3_5.0']:+.3e} / {kband_res['0.3_8.0']:+.3e}", flush=True)

        # 5. Hot-plasma Bessel truncation (n_max = 4, 8, 12, 16) & k-grid (Nk = 24, 42, 64) at th=30 deg & 82 deg
        sp_list = ob.build_species_list(d["fit_bm"], B0_nT, Te_eV=d["Te_eV"])
        bessel_res = {}
        for th, P_use, tag in [(30.0, P_lh_ex_07, "LH_30deg"), (82.0, P_turb, "KAW_82deg")]:
            bessel_res[tag] = {}
            kp_max = min(2.2, 3.8*(di_m/max(rho_i,1.0))/max(np.tan(np.radians(th)), 1e-3))
            kpdi = np.geomspace(min(0.04, 0.04*kp_max), kp_max, 42)
            kdi = kpdi / np.cos(np.radians(th))
            for nm in [4, 8, 12, 16]:
                br = ob.trace_alfven_icw_branch(th, kdi, sp_list, B0_nT, vA_ms, n_max=nm)
                r = ob.integrate_oblique_heating_from_psd(br, d["fw"], P_use, Vsw_ms, np.radians(thVB), th, f_min_hz=max(0.3*f_cp,0.8), f_max_hz=min(4*f_cp,60))
                bessel_res[tag][str(nm)] = r["Q_p_pos1"] + r["Q_p_neg1"]
        c_rec["bessel_nmax"] = bessel_res
        print(f"  5. Bessel n_max (4/8/12/16) LH30: {bessel_res['LH_30deg']['4']:+.4e} / {bessel_res['LH_30deg']['8']:+.4e} / {bessel_res['LH_30deg']['12']:+.4e} / {bessel_res['LH_30deg']['16']:+.4e}", flush=True)
        print(f"     Bessel n_max (4/8/12/16) KAW82: {bessel_res['KAW_82deg']['4']:+.4e} / {bessel_res['KAW_82deg']['8']:+.4e} / {bessel_res['KAW_82deg']['12']:+.4e} / {bessel_res['KAW_82deg']['16']:+.4e}", flush=True)

        # 6. k-grid resolution (Nk = 24, 42, 64) at th=30 deg
        kgrid_res = {}
        kp_max30 = min(2.2, 3.8*(di_m/max(rho_i,1.0))/np.tan(np.radians(30.0)))
        for nk in [24, 42, 64]:
            kpdi = np.geomspace(min(0.04, 0.04*kp_max30), kp_max30, nk)
            br = ob.trace_alfven_icw_branch(30.0, kpdi/np.cos(np.radians(30.0)), sp_list, B0_nT, vA_ms, n_max=8)
            r = ob.integrate_oblique_heating_from_psd(br, d["fw"], P_lh_ex_07, Vsw_ms, np.radians(thVB), 30.0, f_min_hz=max(0.3*f_cp,0.8), f_max_hz=min(4*f_cp,60))
            kgrid_res[str(nk)] = r["Q_p_pos1"] + r["Q_p_neg1"]
        c_rec["k_grid_Nk"] = kgrid_res
        print(f"  6. k-grid Nk (24/42/64) LH30: {kgrid_res['24']:+.4e} / {kgrid_res['42']:+.4e} / {kgrid_res['64']:+.4e}", flush=True)

        # 7. Azimuthal Doppler projection (az = -1, 0, +1) + density +-15% + Te +-30% at th=30 deg
        br30 = ob.trace_alfven_icw_branch(30.0, np.geomspace(0.04, kp_max30, 42)/np.cos(np.radians(30.0)), sp_list, B0_nT, vA_ms, n_max=8)
        az_res = {}
        for az, lbl in [(-1.0, "min_0.25"), (0.0, "avg_2pi"), (+1.0, "max_1.0")]:
            r = ob.integrate_oblique_heating_from_psd(br30, d["fw"], P_lh_ex_07, Vsw_ms, np.radians(thVB), 30.0, azim_sign=az, f_min_hz=max(0.3*f_cp,0.8), f_max_hz=min(4*f_cp,60))
            az_res[lbl] = r["Q_p_pos1"] + r["Q_p_neg1"]
        c_rec["azim_doppler_LH30"] = az_res

        dens_res = {}
        for fac, lbl in [(0.85, "n_-15pct"), (1.0, "n_nom"), (1.15, "n_+15pct")]:
            f_mod = dict(d["fit_bm"]); f_mod["n_c"] *= fac; f_mod["n_b"] *= fac
            vA_mod = vA_ms / np.sqrt(fac)
            sp_m = ob.build_species_list(f_mod, B0_nT, Te_eV=d["Te_eV"])
            di_m2 = vA_mod / Op
            kp_m = min(2.2, 3.8*(di_m2/max(rho_i,1.0))/np.tan(np.radians(30.0)))
            brm = ob.trace_alfven_icw_branch(30.0, np.geomspace(0.04, kp_m, 42)/np.cos(np.radians(30.0)), sp_m, B0_nT, vA_mod, n_max=8)
            r = ob.integrate_oblique_heating_from_psd(brm, d["fw"], P_lh_ex_07, Vsw_ms, np.radians(thVB), 30.0, f_min_hz=max(0.3*f_cp,0.8), f_max_hz=min(4*f_cp,60))
            dens_res[lbl] = r["Q_p_pos1"] + r["Q_p_neg1"]
        c_rec["density_sens_LH30"] = dens_res

        te_res = {}
        for fac, lbl in [(0.7, "Te_-30pct"), (1.0, "Te_nom"), (1.3, "Te_+30pct")]:
            sp_t = ob.build_species_list(d["fit_bm"], B0_nT, Te_eV=d["Te_eV"]*fac)
            brt = ob.trace_alfven_icw_branch(30.0, np.geomspace(0.04, kp_max30, 42)/np.cos(np.radians(30.0)), sp_t, B0_nT, vA_ms, n_max=8)
            r = ob.integrate_oblique_heating_from_psd(brt, d["fw"], P_lh_ex_07, Vsw_ms, np.radians(thVB), 30.0, f_min_hz=max(0.3*f_cp,0.8), f_max_hz=min(4*f_cp,60))
            te_res[lbl] = r["Q_p_pos1"] + r["Q_p_neg1"]
        c_rec["Te_sens_LH30"] = te_res

        print(f"  7. Azim Doppler LH30 (0.25/avg/1.0): {az_res['min_0.25']:+.3e} / {az_res['avg_2pi']:+.3e} / {az_res['max_1.0']:+.3e}", flush=True)
        print(f"     Density +-15% LH30: {dens_res['n_-15pct']:+.3e} / {dens_res['n_nom']:+.3e} / {dens_res['n_+15pct']:+.3e}", flush=True)
        print(f"     Te +-30% LH30     : {te_res['Te_-30pct']:+.3e} / {te_res['Te_nom']:+.3e} / {te_res['Te_+30pct']:+.3e}", flush=True)

        # Frame-equivalence check: (VEL_RTN_SUN - SC_VEL_RTN_SUN, B_RTN) vs (VEL_INST, MAGF_INST)
        r_inst30 = ob.integrate_oblique_heating_from_psd(
            br30, d["fw"], P_lh_ex_07, d["Vsw_inst_ms"], np.radians(d["thVB_inst"]), 30.0,
            azim_sign=0.0, f_min_hz=max(0.3*f_cp,0.8), f_max_hz=min(4*f_cp,60)
        )
        r_med30 = ob.integrate_oblique_heating_from_psd(
            br30, d["fw"], P_lh_ex_07, d["Vsw_mag_med_ms"], np.radians(d["thVB_med"]), 30.0,
            azim_sign=0.0, f_min_hz=max(0.3*f_cp,0.8), f_max_hz=min(4*f_cp,60)
        )
        c_rec["frame_equiv_LH30"] = dict(
            Vsw_rel_kms=d["Vsw_ms"]/1e3, thVB_rel_deg=d["thVB"],
            Vsw_inst_kms=d["Vsw_inst_ms"]/1e3, thVB_inst_deg=d["thVB_inst"],
            Vsw_mag_med_kms=d["Vsw_mag_med_ms"]/1e3, thVB_med_deg=d["thVB_med"],
            Q_rel_LH30=az_res["avg_2pi"],
            Q_inst_LH30=r_inst30["Q_p_pos1"] + r_inst30["Q_p_neg1"],
            Q_med_est_LH30=r_med30["Q_p_pos1"] + r_med30["Q_p_neg1"],
        )
        print(f"     Frame equiv LH30  : RTN_rel={az_res['avg_2pi']:+.4e} vs INST={r_inst30['Q_p_pos1']+r_inst30['Q_p_neg1']:+.4e} vs med_est={r_med30['Q_p_pos1']+r_med30['Q_p_neg1']:+.4e}", flush=True)

        # On E8, also test strict FOV phi_max=160 vs 170!
        if cname == "E8_Ervin26":
            ef_blk, en_blk, th_blk, ph_blk, t2w, t3w, vel_inst, b_inst, peak_phi, wp_l3, wa_l3 = d["raw_vdf"]
            _, fit160, _, _ = viq.fit_3d_vdf_ensemble(
                ef_blk, en_blk, th_blk, ph_blk, t2w, t3w, vel_inst, b_inst, peak_phi,
                wp_l3, wa_l3, d["n0_cm3"]*1e6, vA_ms, phi_max=160.0, n_slices_fit=40, n_slices_rbf=120
            )
            _, dvp160, dvpa160 = viq.eval_bimax_f_and_grads(fit160, VP2, VPA2)
            q160 = viq.compute_parallel_q_icw(d["k_par"], I_k_ex_07, B0_nT, vA_ms, vp2, vpa2, dvp160, dvpa160, kdi_min=0.3, kdi_max=5.0)["Q_net"]
            c_rec["E8_fov160_vs_170"] = dict(
                A_core_170=d["fit_bm"]["A_core"], Q_par_170=dv_res["2.0"],
                A_core_160=fit160["A_core"], Q_par_160=q160,
            )
            print(f"  8. E8 FOV<160 vs <170: A_core={fit160['A_core']:.2f} vs {d['fit_bm']['A_core']:.2f}, Q_par={q160:+.3e} vs {dv_res['2.0']:+.3e}", flush=True)

        out[cname] = c_rec

    with open(os.path.join(args.cache_dir, "convergence_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nConvergence suite finished in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
