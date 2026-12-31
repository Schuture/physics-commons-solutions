#!/usr/bin/env python3
"""
Validation suite for cirrus_parcel.c against:
  1. Exact stochastic forcing statistics (OU30, KP19, FL21, N-filtered, stretched-exp, burst).
  2. Closed-parcel water mass conservation.
  3. Karcher & Lohmann (2002) homogeneous freezing scaling (N_i ~ w^{3/2}) and magnitudes.
  4. Karcher (2026, ACP 26:16805) TTL Strateole-2 ensemble benchmark (T=192 K, P=100 hPa).
  5. Beer et al. (2024, ACP 24:3217) prescribed-updraft f_hom competition benchmark.
"""
import argparse, ctypes, os, subprocess, sys, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
BEER_JSON_PATH = os.path.join(HERE, "data", "beer2024_fig8_digitized.json")

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

N_HET = 5

class ParcelCfg(ctypes.Structure):
    _fields_ = [
        ("T0", ctypes.c_double),
        ("P0", ctypes.c_double),
        ("Si0", ctypes.c_double),
        ("N_aer", ctypes.c_double),
        ("r_dry", ctypes.c_double),
        ("sigma_g", ctypes.c_double),
        ("kappa", ctypes.c_double),
        ("n_dbin", ctypes.c_int),
        ("use_eq_drop", ctypes.c_int),
        ("alpha_d", ctypes.c_double),
        ("alpha_w", ctypes.c_double),
        ("r0_het", ctypes.c_double),
        ("max_coh", ctypes.c_int),
        ("enable_lh", ctypes.c_int),
        ("dz_col", ctypes.c_double),
        ("N_pot", ctypes.c_double * N_HET),
        ("Sc_het", ctypes.c_double * N_HET),
        ("fact_on", ctypes.c_double * N_HET),
        ("fact_cen", ctypes.c_double * N_HET),
        ("het_mode", ctypes.c_int),
        ("seed_N", ctypes.c_double),
        ("seed_Sc", ctypes.c_double),
        ("w_mode", ctypes.c_int),
        ("w_bg", ctypes.c_double),
        ("sigma_w", ctypes.c_double),
        ("t_a", ctypes.c_double),
        ("N_bv", ctypes.c_double),
        ("beta_se", ctypes.c_double),
        ("burst_p", ctypes.c_double),
        ("burst_ratio", ctypes.c_double),
        ("burst_dur", ctypes.c_double),
        ("sigma_ref", ctypes.c_double),
        ("ta_ref", ctypes.c_double),
        ("lambda_mtf", ctypes.c_double),
        ("dt", ctypes.c_double),
        ("t_max", ctypes.c_double),
        ("sim_mode", ctypes.c_int),
        ("dSi_stop", ctypes.c_double),
        ("iwc_thresh", ctypes.c_double),
        ("ni_nuc_min", ctypes.c_double),
    ]

class ParcelOut(ctypes.Structure):
    _fields_ = [
        ("event_occ", ctypes.c_double),
        ("cirrus_occ", ctypes.c_double),
        ("cirrus_frac", ctypes.c_double),
        ("N_i_peak", ctypes.c_double),
        ("N_hom_tot", ctypes.c_double),
        ("N_het_tot", ctypes.c_double),
        ("N_het_mode", ctypes.c_double * N_HET),
        ("f_hom_cum", ctypes.c_double),
        ("N_i_end", ctypes.c_double),
        ("IWC_mean", ctypes.c_double),
        ("IWC_peak", ctypes.c_double),
        ("r_eff_mean", ctypes.c_double),
        ("tau_mean", ctypes.c_double),
        ("tau_peak", ctypes.c_double),
        ("Si_peak", ctypes.c_double),
        ("T_min", ctypes.c_double),
        ("t_end", ctypes.c_double),
        ("q_sed_tot", ctypes.c_double),
        ("mass_err_rel", ctypes.c_double),
    ]

def load_lib(path=None):
    here = os.path.dirname(os.path.abspath(__file__))
    if path is None:
        path = os.path.join(here, "libcirrus.so")
    if not os.path.isfile(path):
        c_src = os.path.join(here, "cirrus_parcel.c")
        subprocess.run(
            ["gcc", "-O3", "-shared", "-fPIC", "-Wall", "-Wextra", "-Wno-unused-function",
             "-o", path, c_src, "-lm"],
            check=True,
        )
    lib = ctypes.CDLL(path)
    lib.run_one_parcel.argtypes = [ctypes.POINTER(ParcelCfg), ctypes.c_uint64, ctypes.POINTER(ParcelOut)]
    lib.run_one_parcel.restype = None
    lib.run_ensemble.argtypes = [ctypes.POINTER(ParcelCfg), ctypes.c_int, ctypes.c_uint64, ctypes.POINTER(ParcelOut)]
    lib.run_ensemble.restype = None
    lib.gen_w_series.argtypes = [ctypes.POINTER(ParcelCfg), ctypes.c_uint64, ctypes.c_int, ctypes.POINTER(ctypes.c_double)]
    lib.gen_w_series.restype = None
    return lib

def default_cfg():
    c = ParcelCfg()
    c.T0 = 215.0; c.P0 = 25000.0; c.Si0 = 1.00
    c.N_aer = 500e6; c.r_dry = 20e-9; c.sigma_g = 1.5; c.kappa = 0.5
    c.n_dbin = 15; c.use_eq_drop = 0
    c.alpha_d = 0.7; c.alpha_w = 1.0; c.r0_het = 0.5e-6
    c.max_coh = 160; c.enable_lh = 1; c.dz_col = 0.0
    # Beer et al. 2024 Table 1: DU_dep, AmSu, glPOM, DU_imm, BC
    for i in range(N_HET): c.N_pot[i] = 0.0
    sc = [1.20, 1.25, 1.30, 1.35, 1.40]
    fon = [0.0, 0.001, 0.001, 0.01, 0.001]
    fcen = [0.0, 0.05, 0.06, 0.065, 0.006]
    for i in range(N_HET):
        c.Sc_het[i] = sc[i]; c.fact_on[i] = fon[i]; c.fact_cen[i] = fcen[i]
    c.het_mode = 1; c.seed_N = 0.0; c.seed_Sc = 1.05
    c.w_mode = 0; c.w_bg = 0.0; c.sigma_w = 0.12; c.t_a = 135.0
    c.N_bv = 0.0233; c.beta_se = 0.7; c.burst_p = 0.05; c.burst_ratio = 5.0; c.burst_dur = 600.0
    c.sigma_ref = 0.02; c.ta_ref = 1800.0; c.lambda_mtf = 0.0
    c.dt = 0.2; c.t_max = 7200.0; c.sim_mode = 0; c.dSi_stop = 0.025
    c.iwc_thresh = 0.5e-6; c.ni_nuc_min = 1.0
    return c

def run_ens(lib, cfg, n_ens, seed=42):
    arr = (ParcelOut * n_ens)()
    lib.run_ensemble(ctypes.byref(cfg), n_ens, ctypes.c_uint64(seed), arr)
    return arr

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "data", "validation.json"))
    args = ap.parse_args()
    lib = load_lib()
    results = {}

    print("=== 1. WAVE FORCING STATISTICS CHECK ===")
    w_stats = {}
    for name, wmode, extra in [
        ("OU30", 1, {}),
        ("KP19", 2, {}),
        ("FL21", 3, {}),
        ("N-filt_Lap", 4, {}),
        ("StretchedExp_b0.7", 5, {"beta_se": 0.7}),
        ("StretchedExp_b0.6", 5, {"beta_se": 0.6}),
        ("MarkovBurst", 6, {"burst_p": 0.05, "burst_ratio": 5.0, "burst_dur": 600.0}),
    ]:
        c = default_cfg()
        c.w_mode = wmode; c.sigma_w = 0.12; c.t_a = 135.0; c.N_bv = 0.0233; c.dt = 1.0
        for k, v in extra.items(): setattr(c, k, v)
        npts = 400000
        buf = (ctypes.c_double * npts)()
        lib.gen_w_series(ctypes.byref(c), ctypes.c_uint64(123), npts, buf)
        w = np.ctypeslib.as_array(buf)
        mu = float(w.mean()); sd = float(w.std())
        kurt_ex = float(np.mean(((w - mu) / sd) ** 4) - 3.0)
        p_gt1 = float(np.mean(np.abs(w) > 1.0))
        lags = [67, 135, 270, 405]
        acf = [float(np.corrcoef(w[:-lg], w[lg:])[0, 1]) for lg in lags]
        w_stats[name] = dict(mean=mu, std=sd, ex_kurt=kurt_ex, p_gt1ms=p_gt1, acf=acf)
        print(f"  {name:18s}: mean={mu:+.4f} std={sd:.4f} (tgt 0.12) ex_kurt={kurt_ex:5.2f} P(|w|>1)={p_gt1*100:.3f}% ACF(0.5,1,2,3)={[round(a,3) for a in acf]}")
    results["wave_stats"] = w_stats

    print("\n=== 2. KARCHER & LOHMANN (2002) HOMOGENEOUS FREEZING BENCHMARK ===")
    kl_rows = []
    for T0, P0 in [(200.0, 15000.0), (210.0, 20000.0), (220.0, 25000.0), (230.0, 30000.0)]:
        row = {"T": T0, "P_hPa": P0/100, "Ni_cm3": {}, "Si_peak": {}, "mass_err": {}}
        ws = [0.01, 0.05, 0.10, 0.20, 0.50, 1.00]
        nis = []
        for w0 in ws:
            c = default_cfg()
            c.T0 = T0; c.P0 = P0; c.Si0 = 1.35; c.het_mode = -1
            c.w_mode = 0; c.w_bg = w0; c.dt = min(0.5, 0.05 / w0)
            c.t_max = 15000.0 if w0 <= 0.02 else 4000.0
            c.sim_mode = 0; c.dSi_stop = 0.05; c.alpha_d = 0.5
            out = ParcelOut()
            lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(out))
            ni_cm3 = out.N_hom_tot * 1e-6
            nis.append(ni_cm3)
            row["Ni_cm3"][str(w0)] = ni_cm3
            row["Si_peak"][str(w0)] = out.Si_peak
            row["mass_err"][str(w0)] = out.mass_err_rel
        # Log-log slope over w = 0.05..0.50 m/s
        slope = float(np.polyfit(np.log([0.05,0.10,0.20,0.50]), np.log(nis[1:5]), 1)[0])
        row["slope_0.05_0.50"] = slope
        kl_rows.append(row)
        print(f"  T={T0:.0f}K P={P0/100:.0f}hPa: Ni(1,5,10,20,50,100 cm/s)={[round(x,3) for x in nis]} cm^-3 | slope={slope:.2f} (KL02 ~1.5) | max_mass_err={max(row['mass_err'].values()):.2e}")
    results["kl2002_benchmark"] = kl_rows

    print("\n=== 3. KARCHER (2026, ACP 26:16805) TTL STRATEOLE-2 BENCHMARK (T=192K, P=100hPa) ===")
    t0 = time.time()
    k26 = {}
    ref_k26 = {"KP19": (3.1, 4.5), "FL21": (3.0, 4.2), "OU30": (2.2, 2.4), "SPB_ref": (2.0, 3.6)}
    for name, wmode in [("OU30", 1), ("KP19", 2), ("FL21", 3), ("N-filt_Lap", 4)]:
        c = default_cfg()
        c.T0 = 192.0; c.P0 = 10000.0; c.Si0 = 1.57; c.het_mode = -1
        c.N_aer = 500e6; c.r_dry = 20e-9; c.sigma_g = 1.5; c.kappa = 0.5
        c.n_dbin = 15; c.use_eq_drop = 0; c.alpha_d = 0.7; c.enable_lh = 0
        c.w_mode = wmode; c.w_bg = 0.0; c.sigma_w = 0.12; c.t_a = 135.0; c.N_bv = 0.0233
        c.dt = 0.2; c.t_max = 1800.0; c.sim_mode = 0; c.dSi_stop = 0.025
        c.ni_nuc_min = 1e2 # 1e-4 cm^-3 to count developing HFEs
        n_ens = 1000
        arr = run_ens(lib, c, n_ens, seed=777)
        ni = np.array([arr[i].N_hom_tot * 1e-6 for i in range(n_ens)])
        occ = np.array([arr[i].event_occ for i in range(n_ens)])
        # Karcher 2026 excludes trajectories that warm without nucleating (~50%)
        m = occ > 0.5
        nh = ni[m]
        k26[name] = {
            "n_hfe": int(m.sum()), "n_tot": n_ens,
            "mean_cm3": float(nh.mean()), "sd_cm3": float(nh.std()),
            "median_cm3": float(np.median(nh)),
            "p99_cm3": float(np.percentile(nh, 99)),
            "max_cm3": float(nh.max()),
            "mass_err_max": float(max(arr[i].mass_err_rel for i in range(n_ens))),
        }
        ref = ref_k26.get(name, ref_k26["SPB_ref"])
        print(f"  {name:12s}: n_HFE={m.sum():4d}/{n_ens} | mean={nh.mean():.2f} (sd={nh.std():.2f}) [med={np.median(nh):.2f}] cm^-3 | K26 ref={ref} | p99={np.percentile(nh,99):.1f} max={nh.max():.1f} | merr={k26[name]['mass_err_max']:.1e}")
    print(f"  (elapsed {time.time()-t0:.1f} s)")
    results["karcher2026_benchmark"] = k26

    # Also test Beer 2024 constant-w f_hom across representative latitude INPs
    print("\n=== 4. BEER (2024) PRESCRIBED-w BENCHMARK (const w = 1,5,10,20,50 cm/s) ===")
    # Active INP concentrations at Si=1.4 from Beer 2024 Fig. 1 (T42L41, ~2x Beer 2022 T63L31 Fig. 6a)
    # Invert using Beer 2022 Table 1 fact(Si=1.4): DU_dep=0.105(>220K)/0.822(<=220K), AmSu=0.02, glPOM=0.08, DU_imm=0.10, BC=0.001
    # Note: Beer 2024 Fig. 1 plots active INP per species; we give total active INP at Si=1.4 in L^-1
    regimes = [
        ("SH_Ext",  0.30, 218.0, 26000.0, [1.5, 8.0, 0.2, 0.5, 0.4]),   # total ~10.6 L^-1
        ("Tropics", 0.50, 205.0, 15000.0, [5.0, 5.0, 0.4, 2.0, 1.0]),   # total ~13.4 L^-1 (mix TTL+upper trop)
        ("NH_Ext",  0.20, 220.0, 26000.0, [8.0, 25.0, 0.3, 3.0, 3.0]),  # total ~39.3 L^-1
    ]
    # Exact vector-extracted Beer 2024 Fig. 7g f_hom = 1 + rel_change/100
    beer_data = json.load(open(BEER_JSON_PATH))
    beer_fhom_ref = {int(w): float(fh) for w, fh in zip(beer_data["w_cms"], beer_data["fig7_global"]["f_hom"])}
    b24 = {}
    for w_cms in [1, 5, 10, 20, 50]:
        w0 = w_cms * 0.01
        f_num_w = 0.0; f_num_m = 0.0; wt_sum = 0.0
        reg_res = {}
        for rname, area_w, T0, P0, active_L in regimes:
            c = default_cfg()
            c.T0 = T0; c.P0 = P0; c.Si0 = 1.05; c.het_mode = 1
            c.Sc_het[0] = 1.10 if T0 <= 220.0 else 1.20
            # Convert active INP at Si=1.4 (L^-1) -> N_pot (m^-3)
            # For DU_dep use Beer 2022 Table 1 at Si=1.4 (0.822 or 0.105); for others use Beer 2024 central fact directly
            # so active INP at activation equals active_L (also checked in sensitivity!)
            f_du_14 = 0.822 if T0 <= 220.0 else 0.105
            c.N_pot[0] = active_L[0] * 1e3 / f_du_14
            for idx in range(1, 5):
                c.N_pot[idx] = active_L[idx] * 1e3 / c.fact_cen[idx]
            c.w_mode = 0; c.w_bg = w0; c.alpha_d = 0.5
            c.dt = min(0.5, 0.05 / w0); c.t_max = 30000.0 if w0 <= 0.02 else 8000.0
            c.sim_mode = 0; c.dSi_stop = 0.05
            out = ParcelOut()
            lib.run_one_parcel(ctypes.byref(c), ctypes.c_uint64(1), ctypes.byref(out))
            f_h = out.f_hom_cum if not np.isnan(out.f_hom_cum) else 0.0
            f_num_w += area_w * out.N_hom_tot
            f_num_m += area_w * (out.N_hom_tot + out.N_het_tot)
            wt_sum += area_w
            reg_res[rname] = {"f_hom": float(f_h), "N_hom_L": float(out.N_hom_tot*1e-3), "N_het_L": float(out.N_het_tot*1e-3), "Si_peak": float(out.Si_peak)}
        f_mean_glob = float(np.sum([area_w * reg_res[rn]["f_hom"] for rn, area_w, *_ in regimes]))
        f_num_glob = float(f_num_w / f_num_m) if f_num_m > 0 else 0.0
        b24[str(w_cms)] = {"f_hom_area_mean": f_mean_glob, "f_hom_num_weighted": f_num_glob, "beer_ref": beer_fhom_ref[w_cms], "regions": reg_res}
        print(f"  w={w_cms:2d} cm/s: area-mean f_hom={f_mean_glob:.3f} | num-wtd f_hom={f_num_glob:.3f} | Beer24 ref={beer_fhom_ref[w_cms]:.3f} | SH={reg_res['SH_Ext']['f_hom']:.3f} TR={reg_res['Tropics']['f_hom']:.3f} NH={reg_res['NH_Ext']['f_hom']:.3f}")
    results["beer2024_benchmark"] = b24

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {args.out}")

if __name__ == "__main__":
    main()
