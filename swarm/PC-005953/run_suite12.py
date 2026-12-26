"""Original field scan and gap/coupling variations. The low-field extension uses run_low_field.py."""
from paths import DATA_DIR, BIN_DIR, json_safe
import json, os, subprocess, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from params_theory import EV, A_LAT, init_mgo_params, compute_all_params

BIN = BIN_DIR / "mgo_sbe"
OUT_DIR = DATA_DIR
os.makedirs(OUT_DIR, exist_ok=True)

def run_jobs(lines):
    out = subprocess.check_output([BIN, "batch_stdin"], input="".join(lines).encode()).decode()
    res = []
    for blk in out.strip().split("JOB ")[1:]:
        rows = blk.strip().splitlines()
        pop = float(rows[0].split()[2])
        data = np.array([[float(x) for x in r.split()] for r in rows[1:]])
        res.append((pop, data))
    return res

def fit_eg_phase(obs_df, eg_grid, model_dfs, sigma_phi=0.10, dr_cut=1e-3, ba_cut=0.05, eg0_ref=7.8):
    """Weighted circular MLE for band gap E_g from even-harmonic two-color modulation phases."""
    A = obs_df[:, 1]; B = obs_df[:, 2]; phi_obs = obs_df[:, 3]
    Bmax = float(np.max(B))
    if Bmax <= 0:
        return dict(resolved=False, n_harm=0)
    mask = (B >= dr_cut * Bmax) & (B / (A + 1e-30) >= ba_cut)
    n_harm = int(np.sum(mask))
    if n_harm < 2:
        return dict(resolved=False, n_harm=n_harm)
    w = 1.0 / (sigma_phi**2 * (1.0 + (0.03 * Bmax / np.maximum(B, 1e-30))**2))
    w = np.where(mask, w, 0.0)
    wsum = float(np.sum(w))
    chi2 = np.zeros(len(eg_grid))
    for i, mdf in enumerate(model_dfs):
        dphi = phi_obs - mdf[:, 3]
        chi2[i] = float(np.sum(w * 2.0 * (1.0 - np.cos(dphi))))
    idx = int(np.argmin(chi2))
    hit_edge = (idx == 0 or idx == len(eg_grid) - 1)
    # Quadratic refinement around minimum
    eg_hat = float(eg_grid[idx])
    sigma_cr = np.nan
    sigma_F = np.nan
    if 0 < idx < len(eg_grid) - 1:
        h = float(eg_grid[idx + 1] - eg_grid[idx])
        y0, y1, y2 = chi2[idx - 1], chi2[idx], chi2[idx + 1]
        denom = y0 - 2.0 * y1 + y2
        if denom > 1e-12:
            step = -0.5 * h * (y2 - y0) / denom
            if abs(step) < h:
                eg_hat = float(eg_grid[idx] + step)
            d2chi = denom / (h * h)
            sigma_cr = float(np.sqrt(2.0 / d2chi))
        dphi_deg = np.angle(np.exp(1j * (model_dfs[idx + 1][:, 3] - model_dfs[idx - 1][:, 3]))) / (2.0 * h)
        Finfo = float(np.sum(w * dphi_deg**2))
        sigma_F = float(1.0 / np.sqrt(Finfo)) if Finfo > 0 else np.nan
    res_phi = np.angle(np.exp(1j * (phi_obs - model_dfs[idx][:, 3])))
    rmse = float(np.sqrt(np.sum(w * res_phi**2) / wsum))
    # Also find local minimum nearest to eg0_ref (to detect 2pi phase-slip jumps!)
    i0 = int(np.argmin(np.abs(eg_grid - eg0_ref)))
    il = i0
    while True:
        best = il
        if il > 0 and chi2[il - 1] < chi2[best]: best = il - 1
        if il < len(eg_grid) - 1 and chi2[il + 1] < chi2[best]: best = il + 1
        if best == il: break
        il = best
    eg_loc = float(eg_grid[il])
    if 0 < il < len(eg_grid) - 1:
        h = float(eg_grid[il + 1] - eg_grid[il])
        denom = chi2[il - 1] - 2.0 * chi2[il] + chi2[il + 1]
        if denom > 1e-12:
            step = -0.5 * h * (chi2[il + 1] - chi2[il - 1]) / denom
            if abs(step) < h:
                eg_loc = float(eg_grid[il] + step)
    # Fisher uncertainty at eg0_ref as well (field-free baseline sensitivity)
    sigma_F0 = np.nan
    if 0 < i0 < len(eg_grid) - 1:
        h = float(eg_grid[i0 + 1] - eg_grid[i0])
        dphi_deg0 = np.angle(np.exp(1j * (model_dfs[i0 + 1][:, 3] - model_dfs[i0 - 1][:, 3]))) / (2.0 * h)
        Finfo0 = float(np.sum(w * dphi_deg0**2))
        sigma_F0 = float(1.0 / np.sqrt(Finfo0)) if Finfo0 > 0 else np.nan
    return dict(
        resolved=True, n_harm=n_harm, P=eg_hat, P_loc=eg_loc,
        sigma_F=sigma_F, sigma_F0=sigma_F0, sigma_cr=sigma_cr,
        rmse=rmse, chi2_min=float(chi2[idx]), hit_edge=hit_edge,
        Bmax=Bmax, phase_slip=(abs(eg_hat - eg_loc) > 0.15)
    )

def fit_eg_spec(obs_df, eg_grid, model_dfs, eg0_ref=7.8):
    """Secondary normalized log10 profile fit to the phase-averaged two-color intensity."""
    A_obs = obs_df[:, 1]
    Amax = float(np.max(A_obs))
    if Amax <= 0:
        return dict(resolved=False)
    mask = (A_obs >= 1e-4 * Amax)
    if np.sum(mask) < 2:
        return dict(resolved=False)
    lo_obs = np.log10(np.maximum(A_obs[mask], 1e-30) / Amax)
    losses = np.zeros(len(eg_grid))
    for i, mdf in enumerate(model_dfs):
        Am = mdf[:, 1]
        Mm = float(np.max(Am[mask])) if np.max(Am[mask]) > 0 else 1.0
        lo_m = np.log10(np.maximum(Am[mask], 1e-30) / Mm)
        # Allow free overall scale shift (mean difference)
        diff = lo_obs - lo_m
        diff -= np.mean(diff)
        losses[i] = float(np.mean(diff**2))
    idx = int(np.argmin(losses))
    eg_hat = float(eg_grid[idx])
    if 0 < idx < len(eg_grid) - 1:
        h = float(eg_grid[idx + 1] - eg_grid[idx])
        denom = losses[idx - 1] - 2.0 * losses[idx] + losses[idx + 1]
        if denom > 1e-12:
            step = -0.5 * h * (losses[idx + 1] - losses[idx - 1]) / denom
            if abs(step) < h: eg_hat = float(eg_grid[idx] + step)
    return dict(resolved=True, P_spec=eg_hat, loss=float(losses[idx]))

def eval_point(nb, eg0_ev, vsp_ev, F0, lam_nm, phi_deg, Nc=16, spc=128, T2_fs=2.0,
               eps=0.05, ntheta=4, Nk=64, eg_lo_off=-0.4, eg_hi_off=0.8, eg_step=0.10,
               do_inter=True, do_adia=True):
    omega = 45.56335 / lam_nm
    phi = np.deg2rad(phi_deg)
    eg_w = eg0_ev / (omega * EV)
    # Even orders from just below the reference gap. See solution.md for the upper bound.
    qmin = max(2, int(np.floor(eg_w)) // 2 * 2)
    qmax = min(50, max(qmin + 14, int(np.ceil((eg0_ev + 16.0) / (omega * EV))) // 2 * 2))
    if qmax <= qmin: qmax = qmin + 10

    eg_grid = np.round(np.arange(eg0_ev + eg_lo_off, eg0_ev + eg_hi_off + 1e-9, eg_step), 4)
    # Ensure exact eg0_ev is on grid
    if not np.any(np.abs(eg_grid - eg0_ev) < 1e-6):
        eg_grid = np.sort(np.append(eg_grid, eg0_ev))

    lines = []
    # Obs: 0=FULL(tot), optional FULL(inter), optional ADIABATIC, then model grid (mode 3, eg_shift)
    lines.append(f"T {nb} {eg0_ev} {vsp_ev} 0.0 0 0 {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2_fs} 0.0 1 {Nk} 1 1 {qmin} {qmax} 2 {ntheta} 0\n")
    idx_inter = idx_adia = None
    cur = 1
    if do_inter:
        lines.append(f"T {nb} {eg0_ev} {vsp_ev} 0.0 0 0 {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2_fs} 0.0 1 {Nk} 1 1 {qmin} {qmax} 2 {ntheta} 1\n")
        idx_inter = cur; cur += 1
    if do_adia:
        lines.append(f"T {nb} {eg0_ev} {vsp_ev} 0.0 4 0 {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2_fs} 0.0 1 {Nk} 1 1 {qmin} {qmax} 2 {ntheta} 0\n")
        idx_adia = cur; cur += 1
    idx_mod = cur
    for eg in eg_grid:
        lines.append(f"T {nb} {eg0_ev} {vsp_ev} 0.0 3 0 {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2_fs} {eg - eg0_ev:.6f} 1 {Nk} 1 1 {qmin} {qmax} 2 {ntheta} 0\n")

    res = run_jobs(lines)
    pop_full, df_full = res[0]
    mdfs = [r[1] for r in res[idx_mod:]]
    i0_exact = int(np.argmin(np.abs(eg_grid - eg0_ev)))
    # In-sample identity by construction. See run_revision.py for mismatched T2.
    df_undr = mdfs[i0_exact]

    # Expand grid once if FULL hit edge!
    fit_f = fit_eg_phase(df_full, eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0_ev)
    if fit_f.get("resolved") and fit_f.get("hit_edge"):
        extra = []
        if fit_f["P"] <= eg_grid[0] + 1e-6:
            new_egs = np.round(np.arange(eg_grid[0] - 0.8, eg_grid[0] - 1e-6, eg_step), 4)
            for eg in new_egs:
                extra.append(f"T {nb} {eg0_ev} {vsp_ev} 0.0 3 0 {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2_fs} {eg - eg0_ev:.6f} 1 {Nk} 1 1 {qmin} {qmax} 2 {ntheta} 0\n")
            ex_res = run_jobs(extra)
            eg_grid = np.concatenate([new_egs, eg_grid])
            mdfs = [r[1] for r in ex_res] + mdfs
        else:
            new_egs = np.round(np.arange(eg_grid[-1] + eg_step, eg_grid[-1] + 1.0 + 1e-6, eg_step), 4)
            for eg in new_egs:
                extra.append(f"T {nb} {eg0_ev} {vsp_ev} 0.0 3 0 {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2_fs} {eg - eg0_ev:.6f} 1 {Nk} 1 1 {qmin} {qmax} 2 {ntheta} 0\n")
            ex_res = run_jobs(extra)
            eg_grid = np.concatenate([eg_grid, new_egs])
            mdfs = mdfs + [r[1] for r in ex_res]
        fit_f = fit_eg_phase(df_full, eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0_ev)

    fit_u = fit_eg_phase(df_undr, eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0_ev)
    fit_i = fit_eg_phase(res[idx_inter][1], eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0_ev) if idx_inter is not None else None
    fit_a = fit_eg_phase(res[idx_adia][1], eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0_ev) if idx_adia is not None else None
    spec_f = fit_eg_spec(df_full, eg_grid, mdfs, eg0_ref=eg0_ev)
    spec_u = fit_eg_spec(df_undr, eg_grid, mdfs, eg0_ref=eg0_ev)

    # Compute candidate predictors from the four-band Hamiltonian.
    p4 = init_mgo_params(4, eg0_ev, vsp_ev, 0.0)
    tp = compute_all_params(F0, omega, phi, p4, 4)

    # Also compute exact rms phase deviation |dPhi(FULL - UNDR)| across resolved harmonics
    A = df_full[:, 1]; B = df_full[:, 2]
    mask = (B >= 1e-3 * np.max(B)) & (B / (A + 1e-30) >= 0.05) if np.max(B) > 0 else np.zeros(len(B), bool)
    if np.sum(mask) >= 1:
        dphi_fu = np.angle(np.exp(1j * (df_full[mask, 3] - df_undr[mask, 3])))
        rms_dphi_fu = float(np.sqrt(np.mean(dphi_fu**2)))
        max_dphi_fu = float(np.max(np.abs(dphi_fu)))
    else:
        rms_dphi_fu = max_dphi_fu = np.nan
    if idx_adia is not None and np.sum(mask) >= 1:
        df_ad = res[idx_adia][1]
        dphi_au = np.angle(np.exp(1j * (df_ad[mask, 3] - df_undr[mask, 3])))
        rms_dphi_au = float(np.sqrt(np.mean(dphi_au**2)))
        dphi_fa = np.angle(np.exp(1j * (df_full[mask, 3] - df_ad[mask, 3])))
        rms_dphi_fa = float(np.sqrt(np.mean(dphi_fa**2)))
    else:
        rms_dphi_au = rms_dphi_fa = np.nan

    # Store clean record
    rec = dict(
        nb=nb, eg0_ev=eg0_ev, vsp_ev=vsp_ev, F0=F0, F_V_per_A=F0*51.422067,
        lam_nm=lam_nm, omega_au=omega, omega_ev=omega*EV, phi_deg=phi_deg,
        pop_end=pop_full, qmin=qmin, qmax=qmax,
        fit_full=fit_f, fit_undr=fit_u, fit_inter=fit_i, fit_adia=fit_a,
        spec_full=spec_f, spec_undr=spec_u,
        rms_dphi_fu=rms_dphi_fu, max_dphi_fu=max_dphi_fu,
        rms_dphi_au=rms_dphi_au, rms_dphi_fa=rms_dphi_fa,
        params=tp,
    )
    return rec

def fmt(rec):
    ff = rec["fit_full"]; fu = rec["fit_undr"]; fa = rec["fit_adia"]
    if not ff.get("resolved"):
        return f"lam={rec['lam_nm']:4d} phi={rec['phi_deg']:4.1f} F={rec['F0']:.5g} eg0={rec['eg0_ev']:.1f} vsp={rec['vsp_ev']:.2f} | UNRESOLVED (n={ff.get('n_harm',0)})"
    dP = ff["P"] - rec["eg0_ev"]
    dPa = fa["P"] - rec["eg0_ev"] if (fa and fa.get("resolved")) else np.nan
    sf = ff["sigma_F0"]
    ratio = abs(dP) / sf if (sf and sf > 0 and not np.isnan(sf)) else np.nan
    return (f"lam={rec['lam_nm']:4d} phi={rec['phi_deg']:4.1f} F={rec['F0']:.5g} eg0={rec['eg0_ev']:.1f} vsp={rec['vsp_ev']:.2f} | "
            f"pop={rec['pop_end']:.2e} dP={dP:+.3f} (loc={ff['P_loc']-rec['eg0_ev']:+.3f}) sig0={sf:.3f} |dP|/sig={ratio:.2f} "
            f"dPa={dPa:+.3f} rmse={ff['rmse']:.3f} dPhi={rec['rms_dphi_fu']:.3f} slip={ff['phase_slip']}")

def main():
    # Suite 1a: phi = 0 (exact 2b slice of 4b MgO)
    print("=== Suite 1a: 4b MgO phi=0 (6 lam x 10 F) ===", flush=True)
    t0 = time.time()
    s1a = []
    lams = [600, 800, 1030, 1300, 1600, 2000]
    Fs = [0.006, 0.009, 0.012, 0.015, 0.018, 0.021, 0.025, 0.030, 0.035, 0.040]
    for lam in lams:
        for F0 in Fs:
            rec = eval_point(2, 7.8, 1.90, F0, lam, 0.0, T2_fs=2.0)
            s1a.append(rec)
            print("  " + fmt(rec), flush=True)
    with open(f"{OUT_DIR}/suite1a_phi0.json", "w") as f:
        json.dump(json_safe(s1a), f, indent=1, allow_nan=False)
    print(f"Suite 1a done in {time.time()-t0:.1f}s ({len(s1a)} pts)\n", flush=True)

    # Suite 1b: phi = 45 deg (exact 3b periodic G-K slice of 4b MgO)
    print("=== Suite 1b: 4b MgO phi=45 deg (5 lam x 8 F) ===", flush=True)
    t1 = time.time()
    s1b = []
    lams_b = [800, 1030, 1300, 1600, 2000]
    Fs_b = [0.009, 0.012, 0.015, 0.018, 0.021, 0.025, 0.030, 0.036]
    for lam in lams_b:
        for F0 in Fs_b:
            rec = eval_point(3, 7.8, 1.90, F0, lam, 45.0, T2_fs=2.0, do_inter=False)
            s1b.append(rec)
            print("  " + fmt(rec), flush=True)
    with open(f"{OUT_DIR}/suite1b_phi45.json", "w") as f:
        json.dump(json_safe(s1b), f, indent=1, allow_nan=False)
    print(f"Suite 1b done in {time.time()-t1:.1f}s ({len(s1b)} pts)\n", flush=True)

    # Suite 2: (Eg0, vsp) ablation at phi = 0 (exact 2b slice)
    print("=== Suite 2: (Eg0, d0) ablation at phi=0 (5 variants x 3 lam x 6 F) ===", flush=True)
    t2 = time.time()
    s2 = []
    variants = [(5.5, 1.90), (7.8, 1.20), (7.8, 2.60), (10.5, 1.90), (10.5, 2.60)]
    lams_2 = [1030, 1300, 1800]
    Fs_2 = [0.008, 0.012, 0.016, 0.021, 0.026, 0.032]
    for eg0, vsp in variants:
        for lam in lams_2:
            for F0 in Fs_2:
                rec = eval_point(2, eg0, vsp, F0, lam, 0.0, T2_fs=2.0, do_inter=False)
                s2.append(rec)
                print("  " + fmt(rec), flush=True)
    with open(f"{OUT_DIR}/suite2_ablation.json", "w") as f:
        json.dump(json_safe(s2), f, indent=1, allow_nan=False)
    print(f"Suite 2 done in {time.time()-t2:.1f}s ({len(s2)} pts)\n", flush=True)
    print(f"ALL Suites 1+2 finished in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
