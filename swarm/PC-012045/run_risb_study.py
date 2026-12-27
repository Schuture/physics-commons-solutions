"""Historical RISB dimer and single-site parameter sweeps for PC-012045.

Saves all structured numerical results to risb_results.json.
"""
import json, time
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
from models import model_luo2023, model_sakakibara2024
from solvers import solve_risb, solve_hf


def clean(d):
    return {k: v for k, v in d.items() if not k.startswith("_")}


t_start = time.time()
pL = model_luo2023()
pS = model_sakakibara2024()
out = {}

# 1. Convergence table in nk (and beta) at U=3.7, J=0.6 and U=4.18, J=0.63
print("=== 1. Convergence in nk and beta (RISB-dimer, Luo2023, dc=none) ===")
conv_nk = []
for nk in [16, 24, 32, 48, 64, 96]:
    r = solve_risb(pL, 3.7, 0.6, mode="dimer", nk=nk, beta=145.0, dc_mode="none")
    conv_nk.append(dict(nk=nk, eM_phys=r["eM_phys"], eM_qp=r["eM_qp"], n_z=r["n_z"], d_sig_z_pm=r["d_sig_z_pm"],
                        Z=r["Z"], err=r["err"], converged=r["converged"], gamma=r["gamma_present"]))
    print(f"  nk={nk:2d}: ok={r['converged']} err={r['err']:.1e} nz={r['n_z']:.5f} dSz={r['d_sig_z_pm']:.5f} eM_ph={r['eM_phys']:+.5f} gam={r['gamma_present']}")
out["conv_nk"] = conv_nk

conv_beta = []
for beta in [20.0, 50.0, 145.0, 300.0, 1000.0]:
    r = solve_risb(pL, 3.7, 0.6, mode="dimer", nk=48, beta=beta, dc_mode="none")
    conv_beta.append(dict(beta=beta, T_K=1.0/(beta*8.617333e-5), eM_phys=r["eM_phys"], n_z=r["n_z"],
                          d_sig_z_pm=r["d_sig_z_pm"], err=r["err"], converged=r["converged"], gamma=r["gamma_present"]))
    print(f"  beta={beta:6.1f} (T={1/(beta*8.617333e-5):5.1f}K): ok={r['converged']} nz={r['n_z']:.5f} dSz={r['d_sig_z_pm']:.5f} eM_ph={r['eM_phys']:+.5f} gam={r['gamma_present']}")
out["conv_beta"] = conv_beta

# 2. Compare forward and backward continuation, without ranking the roots.
print("\n=== 2. Initial-condition check (Luo2023, J/U=0.6/3.7, dc=none) ===")
Us_fwd = np.round(np.arange(3.2, 4.05, 0.05), 3)
fwd, bwd = [], []
R_p = L_p = None
for U in Us_fwd:
    J = 0.6 * U / 3.7
    r = solve_risb(pL, float(U), float(J), mode="dimer", nk=48, beta=145.0, dc_mode="none", R_init=R_p, Lam_init=L_p)
    if r["converged"]: R_p, L_p = r["R"], r["Lam"]
    fwd.append(clean(r))
R_p = L_p = None
for U in Us_fwd[::-1]:
    J = 0.6 * U / 3.7
    if R_p is None:
        r0 = solve_risb(pL, 4.5, 0.6*4.5/3.7, mode="dimer", nk=48, beta=145.0, dc_mode="none")
        R_p, L_p = r0["R"], r0["Lam"]
    r = solve_risb(pL, float(U), float(J), mode="dimer", nk=48, beta=145.0, dc_mode="none", R_init=R_p, Lam_init=L_p)
    if r["converged"]: R_p, L_p = r["R"], r["Lam"]
    bwd.append(clean(r))
bwd = bwd[::-1]
for rf, rb in zip(fwd, bwd):
    diff = abs(rf["eM_phys"] - rb["eM_phys"])
    flag = " <-- distinct numerical solutions" if diff > 1e-3 else ""
    print(f"  U={rf['U']:.2f}: fwd eM={rf['eM_phys']:+.4f} (nz={rf['n_z']:.4f}) | bwd eM={rb['eM_phys']:+.4f} (nz={rb['n_z']:.4f}){flag}")
out["hysteresis_fwd"] = fwd
out["hysteresis_bwd"] = bwd

# 3. 2D Phase diagram (U, J/U) for dc_mode in ['none', 'hf_bare', 'hf_sc'] on Luo2023 + Sakakibara2024
print("\n=== 3. 2D Phase diagram (U, J/U) ===")
U_grid = [1.5, 2.0, 2.5, 3.0, 3.25, 3.5, 3.7, 3.9, 4.18, 4.5, 5.0, 5.5]
JU_grid = [0.05, 0.10, 0.125, 0.15, 0.162, 0.18, 0.20, 0.22, 0.25]
pd_results = {}
for mname, p in [("Luo2023", pL), ("Sakakibara2024", pS)]:
    for dc in (["none", "hf_bare", "hf_sc"] if mname == "Luo2023" else ["none", "hf_sc"]):
        key = f"{mname}__{dc}"
        grid_rows = []
        for ju in JU_grid:
            Rp = Lp = None
            for U in U_grid:
                J = U * ju
                r = solve_risb(p, U, J, mode="dimer", nk=40, beta=145.0, dc_mode=dc, R_init=Rp, Lam_init=Lp)
                if not r["converged"]:
                    # Cold-start retry if continuation lands near a steep jump
                    r2 = solve_risb(p, U, J, mode="dimer", nk=40, beta=145.0, dc_mode=dc, tol=1e-9, max_iter=250)
                    if r2["err"] < r["err"]:
                        r = r2
                if r["converged"]: Rp, Lp = r["R"], r["Lam"]
                grid_rows.append(dict(
                    U=U, JU=ju, J=round(J, 5), converged=r["converged"], err=r["err"],
                    n_x=r["n_x"], n_z=r["n_z"], Z=r["Z"], d_sig_z_pm=r["d_sig_z_pm"],
                    d_sig_xz=r["d_sig_xz"], eM_qp=r["eM_qp"], eM_phys=r["eM_phys"],
                    gamma_present=r["gamma_present"],
                ))
        pd_results[key] = grid_rows
        # Display only sampled switches. Retry any failed points with
        # fix_risb_pd.py before plotting the final grid.
        for ju in JU_grid:
            sub = [x for x in grid_rows if x["JU"] == ju]
            pairs = [(a["U"], b["U"]) for a, b in zip(sub, sub[1:])
                     if a["converged"] and b["converged"] and
                     a["gamma_present"] != b["gamma_present"]]
            print(f"  {key} J/U={ju:.3f} pairs with different signs {pairs}")
out["phase_diagram"] = pd_results

# 4. Double-counting / crystal-field shift sweep d_dc_xz at (U=3.7, J=0.6) and (U=4.18, J=0.63)
print("\n=== 4. Continuous crystal-field / DC shift sweep d_dc_xz (Luo2023, dc_mode='hf_sc' + d_dc_xz) ===")
dc_sweep = {}
for U, J in [(3.7, 0.6), (4.18, 0.63)]:
    rows = []
    # Note: d_dc_xz = Sigma^DC_x - Sigma^DC_z. So d_dc_xz=0 is hf_sc; d_dc_xz = -(U-5J)/2*(nz-nx) is dc=none!
    for d in np.round(np.arange(-0.25, 0.251, 0.025), 3):
        r = solve_risb(pL, U, J, mode="dimer", nk=48, beta=145.0, dc_mode="hf_sc", d_dc_xz=float(d))
        rows.append(dict(d_dc_xz=float(d), eM_phys=r["eM_phys"], n_z=r["n_z"], d_sig_z_pm=r["d_sig_z_pm"],
                         gamma_present=r["gamma_present"], converged=r["converged"]))
    dc_sweep[f"U{U}_J{J}"] = rows
    for a, b in zip(rows, rows[1:]):
        if a['converged'] and b['converged'] and a['gamma_present'] != b['gamma_present']:
            print(f"  U={U}, J={J} sign change between shifts {a['d_dc_xz']} and {b['d_dc_xz']} eV")
out["dc_sweep"] = dc_sweep

# 5. Sweep t_perp_z and illustrate a possible pressure dependence.
print("\n=== 5. t_perp_z sweep at fixed (U=3.7, J=0.6) and pressure trajectory (U=4.0->4.18->3.85, J=0.63) ===")
tpz_sweep = []
for dc in ["none", "hf_sc"]:
    Rp = Lp = None
    for tpz in np.round(np.arange(-0.40, -0.86, -0.05), 3):
        p_t = model_luo2023(t_perp_z=float(tpz))
        r = solve_risb(p_t, 3.7, 0.6, mode="dimer", nk=40, beta=145.0, dc_mode=dc, R_init=Rp, Lam_init=Lp)
        if r["converged"]: Rp, Lp = r["R"], r["Lam"]
        tpz_sweep.append(dict(dc=dc, tpz=float(tpz), eM_phys=r["eM_phys"], n_z=r["n_z"], d_sig_z_pm=r["d_sig_z_pm"],
                              gamma_present=r["gamma_present"], converged=r["converged"]))
        print(f"  dc={dc:5s} tpz={tpz:+.2f}: nz={r['n_z']:.4f} dSz={r['d_sig_z_pm']:+.3f} eM_ph={r['eM_phys']:+.4f} gam={r['gamma_present']}")
out["tpz_sweep"] = tpz_sweep

from run_paths import trajectory
out["pressure_trajectory"] = trajectory()

# 6. Filling sweep (n_tot = 2.80 .. 3.25)
print("\n=== 6. Filling sweep (Luo2023, U=3.7/J=0.6 and U=4.18/J=0.63) ===")
dop_out = []
for U, J in [(3.7, 0.6), (4.18, 0.63)]:
    for dc in ["none", "hf_sc"]:
        for n_tot in [2.80, 2.85, 2.90, 2.95, 3.00, 3.05, 3.10, 3.15, 3.20, 3.25]:
            r = solve_risb(pL, U, J, mode="dimer", n_tot=n_tot, nk=40, beta=145.0, dc_mode=dc)
            dop_out.append(dict(U=U, J=J, dc=dc, n_tot=n_tot, delta=round(n_tot-3.0, 3),
                                eM_phys=r["eM_phys"], n_z=r["n_z"], d_sig_z_pm=r["d_sig_z_pm"],
                                gamma_present=r["gamma_present"], converged=r["converged"]))
        sub = [x for x in dop_out if x["U"] == U and x["dc"] == dc]
        print(f"  U={U} dc={dc:5s}: " + " ".join(f"{x['n_tot']:.2f}:{x['eM_phys']:+.2f}" for x in sub))
out["doping_sweep"] = dop_out

# 7. Body-centered interbilayer hopping tests
from run_interbilayer import interbilayer_points
out["interbilayer_3d"] = interbilayer_points()

# Save results
with open(HERE / "risb_results.json", "w") as f:
    json.dump(out, f, indent=2)
print(f"\nDONE in {time.time() - t_start:.1f}s -> risb_results.json")
