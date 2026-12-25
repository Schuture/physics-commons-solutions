"""Comprehensive RISB-dimer + RISB-single + HF phase-diagram study for PC-012045.

Saves all structured numerical results to submission/PC-012045/risb_results.json.
"""
import json, sys, time
import numpy as np
sys.path.insert(0, "submission/PC-012045")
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

# 2. Check hysteresis / first-order character across U=3.3..4.0 (forward vs backward continuation!)
print("\n=== 2. Hysteresis check across Lifshitz transition (Luo2023, J/U=0.6/3.7, dc=none) ===")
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
    flag = " <-- HYSTERESIS!" if diff > 1e-3 else ""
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
        # Summarize Uc(J/U) where eM_phys crosses 0
        print(f"  [{key}] Uc_gamma vs J/U:")
        for ju in JU_grid:
            sub = [x for x in grid_rows if x["JU"] == ju]
            uc = None
            for a, b in zip(sub[:-1], sub[1:]):
                if a["eM_phys"] > 0 and b["eM_phys"] <= 0:
                    uc = a["U"] + (b["U"] - a["U"]) * a["eM_phys"] / (a["eM_phys"] - b["eM_phys"])
                    break
            print(f"    J/U={ju:.3f}: Uc={f'{uc:.2f} eV' if uc is not None else ('<1.5' if sub[0]['eM_phys']<=0 else '>5.5')}  (eM@3.7={next(x['eM_phys'] for x in sub if x['U']==3.7):+.3f}, eM@4.18={next(x['eM_phys'] for x in sub if x['U']==4.18):+.3f}, eM@5.0={next(x['eM_phys'] for x in sub if x['U']==5.0):+.3f})")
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
    # Print critical d_dc_xz
    for a, b in zip(rows[:-1], rows[1:]):
        if a["eM_phys"] <= 0 and b["eM_phys"] > 0:
            dc_c = a["d_dc_xz"] + (b["d_dc_xz"] - a["d_dc_xz"]) * (-a["eM_phys"]) / (b["eM_phys"] - a["eM_phys"])
            print(f"  U={U}, J={J}: critical d_dc_xz = {dc_c:+.4f} eV (gamma absent for d_dc_xz < {dc_c:+.4f} eV)")
out["dc_sweep"] = dc_sweep

# 5. Pressure / t_perp_z sweep (modeling P = 14.1 .. 90 GPa with cRPA U(P), J(P) from arXiv:2608.02261!)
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

# Hydrostatic compression trajectory (14.1 -> 90 GPa):
# arXiv:2608.02261 text reports cRPA U_{d_z2} peaking at ~4.18 eV (30-60 GPa), ~3.85 eV (90 GPa),
# and nearly constant J_H ~ 0.63 eV. Intermediate values (3.95 at 14.1 GPa, 4.15 at 60 GPa,
# 4.00 at 75 GPa) and uniform hop_scale (0.96 -> 1.15) are illustrative interpolations spanning
# those endpoints (not tabulated verbatim in the HTML text).
p_traj = [
    (14.1, 3.95, 0.63, 0.96),
    (30.0, 4.18, 0.63, 1.00),
    (45.0, 4.18, 0.63, 1.04),
    (60.0, 4.15, 0.63, 1.08),
    (75.0, 4.00, 0.63, 1.12),
    (90.0, 3.85, 0.63, 1.15),
]
traj_out = []
for dc in ["none", "hf_sc"]:
    print(f"  [Pressure trajectory, dc={dc}]")
    for P, U, J, hs in p_traj:
        p_P = model_luo2023(t_perp_z=-0.635 * hs, hop_scale=hs)
        r = solve_risb(p_P, U, J, mode="dimer", nk=40, beta=145.0, dc_mode=dc)
        rs = solve_risb(p_P, U, J, mode="single", nk=40, beta=145.0, dc_mode=dc)
        traj_out.append(dict(dc=dc, P=P, U=U, J=J, hop_scale=hs, tpz=-0.635*hs,
                             dimer_eM=r["eM_phys"], dimer_nz=r["n_z"], dimer_dSz=r["d_sig_z_pm"], dimer_gam=r["gamma_present"],
                             single_eM=rs["eM_phys"], single_nz=rs["n_z"], single_gam=rs["gamma_present"]))
        print(f"    P={P:4.1f} GPa (U={U:.2f}, hs={hs:.2f}): DIMER eM={r['eM_phys']:+.4f} (nz={r['n_z']:.3f}, dSz={r['d_sig_z_pm']:.3f}, gam={str(r['gamma_present']):5s}) | SINGLE eM={rs['eM_phys']:+.4f} (gam={rs['gamma_present']})")
out["pressure_trajectory"] = traj_out

# 6. Doping / oxygen-vacancy sweep (n_tot = 2.80 .. 3.25)
print("\n=== 6. Doping / O-vacancy sweep (Luo2023, U=3.7/J=0.6 and U=4.18/J=0.63) ===")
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

# 7. 3D I4/mmm interbilayer hopping sweep (t_ib1_z and t_ibc_z)
print("\n=== 7. 3D I4/mmm interbilayer hopping (nk=32, nkz=12) ===")
ib_out = []
for U, J, dc in [(3.7, 0.6, "none"), (4.18, 0.63, "none"), (4.18, 0.63, "hf_sc")]:
    for tib1, tibc in [(0.0, 0.0), (0.02, 0.0), (0.04, 0.0), (0.0, 0.02), (0.02, 0.02), (0.04, 0.04)]:
        p3 = model_luo2023(t_ib1_z=tib1, t_ibc_z=tibc)
        r = solve_risb(p3, U, J, mode="dimer", nk=28, nkz=(0 if tib1==0 and tibc==0 else 12), beta=145.0, dc_mode=dc)
        ib_out.append(dict(U=U, J=J, dc=dc, tib1=tib1, tibc=tibc, eM_kz0=r["eM_phys"],
                           eM_min=r["eM_phys_range"][0], eM_max=r["eM_phys_range"][1],
                           n_z=r["n_z"], d_sig_z_pm=r["d_sig_z_pm"], converged=r["converged"],
                           gamma_full_kz=(r["eM_phys_range"][0] > 0),
                           gamma_any_kz=(r["eM_phys_range"][1] > 0)))
        print(f"  U={U} dc={dc:5s} tib1={tib1:.2f} tibc={tibc:.2f}: ok={r['converged']} eM_range=[{r['eM_phys_range'][0]:+.4f}, {r['eM_phys_range'][1]:+.4f}] nz={r['n_z']:.4f}")
out["interbilayer_3d"] = ib_out

# Save results
with open("submission/PC-012045/risb_results.json", "w") as f:
    json.dump(out, f, indent=2)
print(f"\nDONE in {time.time() - t_start:.1f}s -> submission/PC-012045/risb_results.json")
