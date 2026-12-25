"""Exact-limit verification suite + Ryee et al. PRL 2024 benchmark test."""
import sys, time
import numpy as np
sys.path.insert(0, "submission/PC-012045")
from models import model_luo2023, bare_properties
from solvers import solve_hf, solve_risb, solve_ed_cdmft

pL = model_luo2023()
bL = bare_properties(pL, nk=48, beta=1e5)
bL80 = bare_properties(pL, nk=40, beta=145.0)
print("=== 1. Bare Luo2023 ===")
print(f"  T=0  (nk=48): mu={bL['mu']:.6f}, nx={bL['n_x']:.6f}, nz={bL['n_z']:.6f}, eM_zp={bL['eM_zp']:.6f}")
print(f"  80 K (nk=40): mu={bL80['mu']:.6f}, nx={bL80['n_x']:.6f}, nz={bL80['n_z']:.6f}, eM_zp={bL80['eM_zp']:.6f}")

print("\n=== 2. U=0 exact limit across ALL solvers ===")
hf0 = solve_hf(pL, 0.0, 0.0, nk=48, beta=1e5)
rs0 = solve_risb(pL, 0.0, 0.0, mode="single", nk=48, beta=1e5)
rd0 = solve_risb(pL, 0.0, 0.0, mode="dimer", nk=48, beta=1e5)
es0 = solve_ed_cdmft(pL, 0.0, 0.0, mode="single", bath_counts=(1, 1), nk=40, beta=145.0, max_iter=6, tol=1e-6)
ed0 = solve_ed_cdmft(pL, 0.0, 0.0, mode="dimer", bath_counts=(1, 1, 1, 1), nk=40, beta=145.0, max_iter=6, tol=1e-6)
for r in [hf0, rs0, rd0]:
    print(f"  {r['solver']:12s}: err_mu={abs(r['mu']-bL['mu']):.2e}, err_nz={abs(r['n_z']-bL['n_z']):.2e}, err_eM={abs(r['eM_zp' if 'eM_zp' in r else 'eM_phys']-bL['eM_zp']):.2e}, conv={r.get('converged',True)}")
for r in [es0, ed0]:
    print(f"  {r['solver']:12s}: err_mu={abs(r['mu']-bL80['mu']):.2e}, err_nz={abs(r['n_z']-bL80['n_z']):.2e}, err_eM={abs(r['eM_zp_0']-bL80['eM_zp']):.2e}, max|Sig|={np.max(np.abs(r['_Sigma'][:,:20])):.2e}")

print("\n=== 3. Single-band half-filled Hubbard Gutzwiller exact check (R^2 = 1 - (U/Uc)^2) ===")
# Decouple x and z orbitals, make both identical half-filled square-lattice bands:
p_sb = dict(name="sq", t1x=-0.25, t1z=-0.25, t2x=0.0, t2z=0.0, t3xz=0.0, t4xz=0.0,
            tpx=0.0, tpz=0.0, ex=0.0, ez=0.0, t_ib1_z=0.0, t_ib1_x=0.0, t_ibc_z=0.0, t_ibc_AB_z=0.0)
# Compute exact |eps_bar| (both spins combined) for n_orb = 1.0 per orbital (n_tot = 4.0)
from models import make_kgrid_2d_irred, build_hk_ba_2d
kx, ky, w = make_kgrid_2d_irred(48)
ev = -0.5 * (np.cos(kx) + np.cos(ky))
eps_bar = 2.0 * float(np.sum(w * ev * (ev < 0.0)))
Uc = 8.0 * abs(eps_bar)
print(f"  eps_bar (both spins) = {eps_bar:.6f}, Uc = {Uc:.6f}")
for Ut in [0.5, 1.0, 2.0, 2.8]:
    r = solve_risb(p_sb, Ut, 0.0, Up=0.0, kanamori=False, mode="single", n_tot=4.0, nk=48, beta=1e4, tol=1e-8, max_iter=150)
    Z_exact = 1.0 - (Ut / Uc) ** 2
    print(f"  U={Ut:.2f}: Z_risb={r['Z'][0]:.8f}, Z_exact={Z_exact:.8f}, diff={abs(r['Z'][0]-Z_exact):.2e}, err={r['err']:.1e}, conv={r['converged']}")

print("\n=== 4. Exact Ryee et al. PRL 2024 benchmark: U=3.7, J=0.6, Up=2.5, Luo2023, dc=none ===")
t0 = time.time()
hf = solve_hf(pL, 3.7, 0.6, nk=48, beta=145.0, dc_mode="none")
print(f"  HF          ({time.time()-t0:.2f}s): nx={hf['n_x']:.4f}, nz={hf['n_z']:.4f}, dSig_xz={hf['d_sig_xz']:.4f}, eM_zp={hf['eM_zp']:.4f}, gamma={hf['gamma_present']}")

t0 = time.time()
rs = solve_risb(pL, 3.7, 0.6, mode="single", nk=48, dc_mode="none")
print(f"  RISB-single ({time.time()-t0:.2f}s): nx={rs['n_x']:.4f}, nz={rs['n_z']:.4f}, Z={np.round(rs['Z'][:2],3)}, dSig_z={rs['d_sig_z_pm']:.4f}, eM_qp={rs['eM_qp']:.4f}, eM_phys={rs['eM_phys']:.4f}, gamma={rs['gamma_present']}, conv={rs['converged']} err={rs['err']:.2e}")

t0 = time.time()
rd = solve_risb(pL, 3.7, 0.6, mode="dimer", nk=48, dc_mode="none")
print(f"  RISB-dimer  ({time.time()-t0:.2f}s): nx={rd['n_x']:.4f}, nz={rd['n_z']:.4f}, Z={np.round(rd['Z'],3)}, dSig_z={rd['d_sig_z_pm']:.4f}, dSig_x={rd['d_sig_x_pm']:.4f}, eM_qp={rd['eM_qp']:.4f}, eM_phys={rd['eM_phys']:.4f}, gamma={rd['gamma_present']}, conv={rd['converged']} err={rd['err']:.2e}")

t0 = time.time()
es = solve_ed_cdmft(pL, 3.7, 0.6, mode="single", bath_counts=(2, 2), nk=40, beta=145.0, dc_mode="none", max_iter=25)
print(f"  ED-single   ({time.time()-t0:.2f}s): nx={es['n_x']:.4f}, nz={es['n_z']:.4f}, nimp={np.round(es['n_imp_orb'],3)}, Z={np.round(es['Z'][:2],3)}, dSig_hf={es['d_sig_hf_xz']:.4f}, eM_0={es['eM_zp_0']:.4f}, gamma={es['gamma_present']}, conv={es['converged']} err={es['err']:.2e}")

t0 = time.time()
ed4 = solve_ed_cdmft(pL, 3.7, 0.6, mode="dimer", bath_counts=(1, 1, 1, 1), nk=40, beta=145.0, dc_mode="none", max_iter=30)
print(f"  ED-dimer4   ({time.time()-t0:.2f}s): nx={ed4['n_x']:.4f}, nz={ed4['n_z']:.4f}, nimp={np.round(ed4['n_imp_orb'],3)}, Z={np.round(ed4['Z'],3)}, dSig_z0={ed4['d_sig_z_pm_0']:.4f}, dSig_hf={ed4['d_sig_hf_xz']:.4f}, eM_0={ed4['eM_zp_0']:.4f}, reG={ed4['re_GM_iw0']:.3f}, gamma={ed4['gamma_present']}, conv={ed4['converged']} err={ed4['err']:.2e}")
print("    ED-dimer4 re_sig_iw0:", np.round(ed4["re_sig_iw0"], 4), "im_sig_iw0:", np.round(ed4["im_sig_iw0"], 4), "re_sig_hf:", np.round(ed4["re_sig_hf"], 4), "gs:", ed4["gs_sector"], "n_act:", ed4["n_active"], "fit_err:", [f"{x:.2e}" for x in ed4["fit_errs"]])
