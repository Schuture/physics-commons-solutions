"""Original local gap search and +/-0.02 eV Fisher difference for Suites 1 and 2."""
from paths import DATA_DIR, json_safe
import json, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from params_theory import EV
from run_suite12 import run_jobs, fit_eg_phase

OUT_DIR = DATA_DIR

def refine_rows(rows):
    out_rows = []
    for ir, r in enumerate(rows):
        ff = r["fit_full"]
        if not ff.get("resolved"):
            out_rows.append(r); continue
        nb = r["nb"]; eg0 = r["eg0_ev"]; vsp = r["vsp_ev"]; F0 = r["F0"]
        omega = r["omega_au"]; phi = np.deg2rad(r["phi_deg"])
        qmin = r["qmin"]; qmax = r["qmax"]
        eps = 0.05; Nc = 16; spc = 128; T2 = 2.0; Nk = 64; ntheta = 4

        # Build fine 0.02 eV brackets around P_full (local/global), P_adia, and eg0
        centers = [eg0, ff["P"]]
        if r.get("fit_adia") and r["fit_adia"].get("resolved"):
            centers.append(r["fit_adia"]["P"])
        eg_set = set()
        for c in centers:
            for k in range(-2, 3):
                eg_set.add(round(c + 0.02 * k, 5))
        eg_set.add(round(eg0, 5))
        eg_grid = np.array(sorted(eg_set))

        lines = [
            f"T {nb} {eg0} {vsp} 0.0 0 0 {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2} 0.0 1 {Nk} 1 1 {qmin} {qmax} 2 {ntheta} 0\n",
            f"T {nb} {eg0} {vsp} 0.0 4 0 {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2} 0.0 1 {Nk} 1 1 {qmin} {qmax} 2 {ntheta} 0\n",
        ]
        for eg in eg_grid:
            lines.append(f"T {nb} {eg0} {vsp} 0.0 3 0 {F0} {omega:.8f} {phi:.8f} {eps} {Nc} {spc} {T2} {eg - eg0:.6f} 1 {Nk} 1 1 {qmin} {qmax} 2 {ntheta} 0\n")
        res = run_jobs(lines)
        pop, df_f = res[0]
        df_a = res[1][1]
        mdfs = [x[1] for x in res[2:]]
        i0 = int(np.argmin(np.abs(eg_grid - eg0)))
        # The matched control and the zero-shift model are the same array.
        df_u = mdfs[i0]

        # Fit strictly on fine neighborhood around each respective coarse min!
        def fine_fit(obs_df, center, sigma_phi=0.10):
            A = obs_df[:, 1]; B = obs_df[:, 2]; phi_obs = obs_df[:, 3]
            Bmax = float(np.max(B))
            mask = (B >= 1e-3 * Bmax) & (B / (A + 1e-30) >= 0.05)
            if np.sum(mask) < 2:
                return dict(resolved=False, n_harm=int(np.sum(mask)))
            w = 1.0 / (sigma_phi**2 * (1.0 + (0.03 * Bmax / np.maximum(B, 1e-30))**2))
            w = np.where(mask, w, 0.0)
            wsum = float(np.sum(w))
            sel = np.where(np.abs(eg_grid - center) <= 0.055)[0]
            sub_eg = eg_grid[sel]
            sub_m = [mdfs[j] for j in sel]
            chi2 = np.array([float(np.sum(w * 2.0 * (1.0 - np.cos(phi_obs - m[:, 3])))) for m in sub_m])
            idx = int(np.argmin(chi2))
            eg_hat = float(sub_eg[idx])
            if 0 < idx < len(sub_eg) - 1:
                h1 = sub_eg[idx] - sub_eg[idx - 1]; h2 = sub_eg[idx + 1] - sub_eg[idx]
                if abs(h1 - h2) < 1e-4:
                    denom = chi2[idx - 1] - 2.0 * chi2[idx] + chi2[idx + 1]
                    if denom > 1e-12:
                        step = -0.5 * h1 * (chi2[idx + 1] - chi2[idx - 1]) / denom
                        if abs(step) < h1: eg_hat = float(sub_eg[idx] + step)
            # Conditional phase precision at eg0 with a ±0.02 eV difference.
            # Find indices around eg0
            im = int(np.argmin(np.abs(eg_grid - (eg0 - 0.02))))
            ip = int(np.argmin(np.abs(eg_grid - (eg0 + 0.02))))
            de = eg_grid[ip] - eg_grid[im]
            dphi0 = np.angle(np.exp(1j * (mdfs[ip][:, 3] - mdfs[im][:, 3]))) / de
            sigF0 = float(1.0 / np.sqrt(np.sum(w * dphi0**2))) if np.sum(w * dphi0**2) > 0 else np.nan
            res_phi = np.angle(np.exp(1j * (phi_obs - sub_m[idx][:, 3])))
            rmse = float(np.sqrt(np.sum(w * res_phi**2) / wsum))
            return dict(resolved=True, n_harm=int(np.sum(mask)), P=eg_hat, sigma_F0=sigF0,
                        rmse=rmse, chi2_min=float(chi2[idx]), hit_edge=(idx == 0 or idx == len(sub_eg) - 1))

        # Refine the coarse global fit. The original phase-slip flag is retained.
        ff_fine = fine_fit(df_f, ff["P"])
        fu_fine = fine_fit(df_u, eg0)
        fa_c = r["fit_adia"]["P"] if (r.get("fit_adia") and r["fit_adia"].get("resolved")) else eg0
        fa_fine = fine_fit(df_a, fa_c)

        # Preserve exact coarse P_loc/phase_slip and save fine results
        r2 = dict(r)
        r2["fit_full_coarse"] = ff
        r2["fit_full"] = dict(ff, P=ff_fine["P"], P_loc=ff_fine["P"] if not ff["phase_slip"] else ff["P_loc"],
                              sigma_F0=ff_fine["sigma_F0"], rmse=ff_fine["rmse"],
                              chi2_min=ff_fine["chi2_min"], fine_hit_edge=ff_fine["hit_edge"])
        r2["fit_undr"] = fu_fine
        r2["fit_adia"] = fa_fine
        # Scale the Fisher estimate with the assumed phase noise.
        r2["sig_005"] = 0.5 * ff_fine["sigma_F0"]
        r2["sig_010"] = ff_fine["sigma_F0"]
        r2["sig_020"] = 2.0 * ff_fine["sigma_F0"]
        out_rows.append(r2)
    return out_rows

def refine_file(in_name, out_name):
    t0 = time.time()
    with open(OUT_DIR / in_name) as f:
        out_rows = refine_rows(json.load(f))
    with open(f"{OUT_DIR}/{out_name}", "w") as f:
        json.dump(json_safe(out_rows), f, indent=1, allow_nan=False)
    u_errs = [abs(x["fit_undr"]["P"] - x["eg0_ev"]) for x in out_rows if x["fit_undr"].get("resolved")]
    print(f"Refined {in_name} -> {out_name} in {time.time()-t0:.1f}s | max |P_undr - P0| = {max(u_errs):.3e} eV", flush=True)

if __name__ == "__main__":
    refine_file("suite1a_phi0.json", "suite1a_phi0_fine.json")
    refine_file("suite1b_phi45.json", "suite1b_phi45_fine.json")
    refine_file("suite2_ablation.json", "suite2_ablation_fine.json")
