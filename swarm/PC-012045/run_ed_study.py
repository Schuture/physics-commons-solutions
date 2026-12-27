"""Regenerate the original short ED runs in ed_results.json.

These include unconverged calculations. For the matched HF-subtracted
comparison use run_bath_check.py. The older ED8 run is in run_ed_final.py.
"""
import json, sys, time
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
from models import model_luo2023, model_sakakibara2024
from solvers import solve_ed_cdmft


def clean(d):
    return {k: v for k, v in d.items() if not k.startswith("_")}


def run_one(label, **kwargs):
    t0 = time.time()
    r = solve_ed_cdmft(**kwargs)
    dt = time.time() - t0
    cr = clean(r)
    cr["label"] = label
    cr["runtime_s"] = round(dt, 2)
    print(
        f"[{label:28s}] ({dt:5.1f}s) ok={str(r['converged']):5s} err={r['err']:.1e} "
        f"nx={r['n_x']:.3f} nz={r['n_z']:.3f} nimp={np.round(r['n_imp_orb'],2).tolist()} "
        f"Z={np.round(r['Z'],2).tolist()} dSz0={r['d_sig_z_pm_0']:+.3f} "
        f"eM0={r['eM_zp_0']:+.4f} eMiw0={r['eM_zp_iw0']:+.4f} reG={r['re_GM_iw0']:+.2f} "
        f"gam={str(r['gamma_present']):5s} gs={r['gs_sector']} na={r['n_active']}"
    )
    sys.stdout.flush()
    return cr


if __name__ == "__main__":
    pL = model_luo2023()
    pS = model_sakakibara2024()
    out = []

    print("=== 1. Single-site ED-DMFT benchmark ===")
    out.append(run_one("ED-single(2,2) U3.7 none", p=pL, U=3.7, J=0.6, mode="single", bath_counts=(2, 2), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED-single(3,3) U3.7 none", p=pL, U=3.7, J=0.6, mode="single", bath_counts=(3, 3), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED-single(2,2) U4.18 none", p=pL, U=4.18, J=0.63, mode="single", bath_counts=(2, 2), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED-single(2,2) U3.7 hf_sc", p=pL, U=3.7, J=0.6, mode="single", bath_counts=(2, 2), beta=145.0, nk=32, dc_mode="hf_sc", max_iter=25))

    print("\n=== 2. Dimer ED-CDMFT bath convergence at U=3.7, J=0.6 (dc=none & hf_sc) ===")
    out.append(run_one("HI(0,0,0,0) U3.7 none", p=pL, U=3.7, J=0.6, mode="dimer", bath_counts=(0, 0, 0, 0), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED4(1111) U3.7 none", p=pL, U=3.7, J=0.6, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED6(1212) U3.7 none", p=pL, U=3.7, J=0.6, mode="dimer", bath_counts=(1, 2, 1, 2), beta=145.0, nk=32, dc_mode="none", max_iter=20))
    out.append(run_one("ED6(2121) U3.7 none", p=pL, U=3.7, J=0.6, mode="dimer", bath_counts=(2, 1, 2, 1), beta=145.0, nk=32, dc_mode="none", max_iter=20))

    print("\n=== 3. Dimer ED-CDMFT double counting check (U=3.7,J=0.6 & U=4.18,J=0.63) ===")
    out.append(run_one("ED4(1111) U3.7 hf_bare", p=pL, U=3.7, J=0.6, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="hf_bare", max_iter=25))
    out.append(run_one("ED4(1111) U3.7 hf_sc", p=pL, U=3.7, J=0.6, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="hf_sc", max_iter=25))
    out.append(run_one("ED6(1212) U3.7 hf_sc", p=pL, U=3.7, J=0.6, mode="dimer", bath_counts=(1, 2, 1, 2), beta=145.0, nk=32, dc_mode="hf_sc", max_iter=20))
    out.append(run_one("ED4(1111) U4.18 none", p=pL, U=4.18, J=0.63, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED4(1111) U4.18 hf_sc", p=pL, U=4.18, J=0.63, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="hf_sc", max_iter=25))
    out.append(run_one("ED6(1212) U4.18 none", p=pL, U=4.18, J=0.63, mode="dimer", bath_counts=(1, 2, 1, 2), beta=145.0, nk=32, dc_mode="none", max_iter=20))
    out.append(run_one("ED6(1212) U4.18 hf_sc", p=pL, U=4.18, J=0.63, mode="dimer", bath_counts=(1, 2, 1, 2), beta=145.0, nk=32, dc_mode="hf_sc", max_iter=20))

    print("\n=== 4. Dimer ED4 parameter checks (U, J, T, model, Kanamori, doping) ===")
    out.append(run_one("ED4 U2.0 J0.324 none", p=pL, U=2.0, J=0.324, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED4 U3.0 J0.486 none", p=pL, U=3.0, J=0.486, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED4 U3.7 J0.814(0.22) none", p=pL, U=3.7, J=0.814, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED4 U3.7 J0.6 dd none", p=pL, U=3.7, J=0.6, kanamori=False, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED4 U3.7 J0.6 beta50 none", p=pL, U=3.7, J=0.6, mode="dimer", bath_counts=(1, 1, 1, 1), beta=50.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED4 Sak U3.7 J0.6 none", p=pS, U=3.7, J=0.6, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED4 Sak U3.7 J0.6 hf_sc", p=pS, U=3.7, J=0.6, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="hf_sc", max_iter=25))
    out.append(run_one("ED4 n2.85 U3.7 none", p=pL, U=3.7, J=0.6, n_tot=2.85, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED4 n3.15 U3.7 none", p=pL, U=3.7, J=0.6, n_tot=3.15, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="none", max_iter=25))
    out.append(run_one("ED4 weight_pow=0 U3.7 none", p=pL, U=3.7, J=0.6, weight_pow=0.0, mode="dimer", bath_counts=(1, 1, 1, 1), beta=145.0, nk=32, dc_mode="none", max_iter=25))

    with open(HERE / "ed_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved ed_results.json")
