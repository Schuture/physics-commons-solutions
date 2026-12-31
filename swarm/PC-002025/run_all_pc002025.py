"""Master production script for PC-002025 (revised):
1. Evaluates the exact 2PI CJT O(g) condensation-pressure prefactor (Delta_* vs Delta_pole)
   in both the pure Son-log model and 1D exact-HDL Eliashberg.
2. Audits RJB (2610.25882 Eqs. 14, 40-42) and GGB (2403.18010 Eqs. 52-54, Table 1)
   via explicit 24x24 / 48x48 color-flavor-Dirac-Nambu traces, sharp three-momentum
   cutoff |p|,|q| < Lam (12-parameter fit including c_{2,3}), MS-bar inner loop,
   unexpanded O(|Delta|^4) remainders, direct 3D quadrature, and covariant gauge xi check.
3. Verifies 8x8 Dirac-Nambu traces for the complete 6-function (A+-, xi+-, Delta+-)
   covariant Landau-gauge HDL 2PI CJT Eliashberg equations with O(4)-invariant UV regulator
   W_Lam(K) = [1 + (K/Lam)^p]^{-1} and solves over NPLQCD mu_I in [1.0, 3.14] GeV
   (and up to 20 GeV) for X in [0.5, 1.0, 2.0].
4. Performs full 2000-bootstrap diagonal & SVD-correlated chi^2 comparison against NPLQCD
   publish_data.h5 (including cutoff-independence check of the 2.8 GeV RMS pull and
   CubicSpline vs np.gradient check on c_s^2).
5. Runs 4-grid convergence, UV-cutoff/regulator independence (Lam = 6..60 mu, p = 6,8,12,
   sharp 4D ball, box, vac-subtracted boxes), and weak-coupling 6-function validation tables.
6. Outputs results_data.json.
"""
import json, os, sys, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.stats import chi2 as chi2_dist

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import eliashberg_2d as e2
import full_2d_and_lattice as f2
import bootstrap_utils as bu
import rjb_exact_2loop

t0 = time.time()
out = {}

# ===========================================================================
# PART 1: Exact 2PI O(g) pressure prefactor (Delta_* vs Delta_pole)
# ===========================================================================
print("=== PART 1: Exact 2PI O(g) pressure prefactor (Delta_* vs Delta_pole) ===")
part1 = []
for g in [0.08, 0.10, 0.15, 0.20, 0.30, 0.40, 0.60, 0.80, 1.20, 1.80, 2.20]:
    r = e2.solve_1d_hdl(g, N=300, n_u=128, include_Z=True, delta_uv=1.0, max_it=4000, tol=1e-11)
    r0 = e2.solve_1d_hdl(g, N=300, n_u=128, include_Z=False, delta_uv=1.0, max_it=4000, tol=1e-11)
    b0_0 = float(np.log(r0['D0'] / (512.0 * np.pi**4 * g**(-5) * np.exp(-3.0 * np.pi**2 / (2.0 * g)))))
    b0_1 = float(np.log(r['D0'] / (512.0 * np.pi**4 * g**(-5) * np.exp(-3.0 * np.pi**2 / (2.0 * g)))))
    row = dict(
        g=g, mD_over_mu=float(r['mD']),
        D0_over_mu=float(r['D0']), D_pole_over_mu=float(r['D_pole']),
        Z_pole=float(r['Z_pole']), Z_naive_1_over_1pg6=float(1.0 / (1.0 + g / 6.0)),
        dP_over_bcs_D0=float(r['dP_over_bcs_D0']),
        dP_over_bcs_Dpole=float(r['dP_over_bcs_wp']),
        b0_noZ=b0_0, b0_withZ=b0_1, b0_diff=b0_1 - b0_0,
        son_ratio_Dpole=float(r['D_pole'] / r['D_est_son']),
    )
    part1.append(row)
    print(f"  g={g:.2f}: dP/BCS(D0)={row['dP_over_bcs_D0']:.4f}, Z={row['Z_pole']:.4f}, dP/BCS(Dp)={row['dP_over_bcs_Dpole']:.4f}")
out['part1_g_scan'] = part1


def solve_2pi_sonlog(gbar, N=400):
    M = 10.0
    delta = M / np.e
    D_est = 2.0 * M * np.exp(-np.pi / (2.0 * np.sqrt(2.0) * gbar))
    w_min = max(D_est * 1e-4, 1e-120)
    t = np.linspace(np.log(w_min), np.log(delta), N)
    dt = t[1] - t[0]
    w = np.exp(t)
    wt = np.ones(N) * dt; wt[0] *= 0.5; wt[-1] *= 0.5
    dw = w * wt
    W1, W2 = np.meshgrid(w, w, indexing='ij')
    wlo = np.minimum(W1, W2)
    whi = np.maximum(W1, W2)
    r = wlo / whi
    # Underflow-free Km = gbar^2 * ln((1+r)/(1-r)) and Kp = gbar^2 * ln(M^2/|w1^2-w2^2|)
    Km_off = gbar**2 * np.where(r < 1e-4, 2.0 * r * (1.0 + r * r / 3.0 + r**4 / 5.0),
                                np.log1p(r) - np.log1p(-np.minimum(r, 1.0 - 1e-16)))
    Km = np.where(W1 != W2, Km_off, gbar**2 * (np.log(4.0 / wt[:, None]) + 1.0))
    Kp_off = gbar**2 * (2.0 * np.log(M) - 2.0 * np.log(whi) - np.log1p(-np.minimum(r * r, 1.0 - 1e-16)))
    Kp = np.where(W1 != W2, Kp_off, gbar**2 * (2.0 * np.log(M) - np.log(2.0 * W1) - (np.log(0.5 * dw[:, None]) - 1.0)))
    A0 = w + Km @ dw
    dA = np.zeros(N)
    D = np.full(N, D_est)
    for it in range(3000):
        A = A0 + dA
        R = np.sqrt(A**2 + D**2)
        dsA = -D**2 / (R * (R + A))
        ndA = Km @ (dsA * dw)
        nD = Kp @ ((D / R) * dw)
        err = max(np.max(np.abs(nD - D) / (abs(nD[0]) + 1e-300)),
                  np.max(np.abs(ndA - dA) / (np.max(np.abs(ndA)) + 1e-300)))
        dA = 0.5 * dA + 0.5 * ndA
        D = 0.5 * D + 0.5 * nD
        if err < 1e-12:
            break
    A = A0 + dA
    R = np.sqrt(A**2 + D**2)
    d_ar = -D**2 / (R * (R + A))
    dA = Km @ (d_ar * dw)
    dR_A = D**2 / (R + A)
    dP = 0.5 * np.sum((dR_A + dA + w * d_ar) * dw)
    dP_full = (np.sum(d_ar * A0 * dw)
               + 0.5 * np.sum(d_ar * (Km @ (d_ar * dw)) * dw)
               + 0.5 * np.sum((D / R) * (Kp @ ((D / R) * dw)) * dw))
    dP_no_dA = 0.5 * np.sum((dR_A + w * d_ar) * dw)
    dP_dA = 0.5 * np.sum(dA * dw)
    D0 = D[0]
    diff_log = np.log(A) - np.log(D)
    idx = np.argmin(np.abs(diff_log))
    i0, i1 = (idx - 1, idx) if (diff_log[idx] > 0 and idx > 0) else (idx, min(idx + 1, N - 1))
    fr = -diff_log[i0] / (diff_log[i1] - diff_log[i0]) if diff_log[i1] != diff_log[i0] else 0.0
    twp = t[i0] + fr * (t[i1] - t[i0])
    wp = np.exp(twp)
    ZD0 = float(np.interp(np.log(D0), t, w / A0))
    Zwp = float(np.interp(twp, t, w / A))
    g = gbar * 3.0 * np.sqrt(2.0) * np.pi
    return dict(
        g=float(g), gbar=float(gbar), D0_over_M=float(D0 / M), wp_over_M=float(wp / M),
        Z_D0=ZD0, Z_wp=Zwp, dP_over_D02=float(dP / (D0**2 / 4)), dP_over_wp2=float(dP / (wp**2 / 4)),
        dP_full_rel_diff=float((dP_full - dP) / dP),
        dP_fixedA_over_D02=float(dP_no_dA / (D0**2 / 4)), dP_backreact_over_D02=float(dP_dA / (D0**2 / 4)),
        slope_D0_over_g6=float((dP / (D0**2 / 4) - 1.0) / (g / 6.0)),
        slope_wp_over_g6=float((dP / (wp**2 / 4) - 1.0) / (g / 6.0)),
        slope_Z_over_g6=float((ZD0 - 1.0) / (g / 6.0)),
        err=float(err), it=it,
    )


out['part1_2pi_sonlog'] = [solve_2pi_sonlog(gb, N=450) for gb in [0.015, 0.02, 0.03, 0.04, 0.06, 0.08, 0.12, 0.16, 0.20]]

# ===========================================================================
# PART 2: Sharp 3D-cutoff & MSbar audit of GGB (2403.18010) / RJB (2610.25882)
# ===========================================================================
print("\n=== PART 2: Exact GGB Eq. (52)-(54) / RJB Eq. (40) audit (sharp 3D cutoff & MSbar) ===")
eval_I = rjb_exact_2loop.eval_I2loop_exact
rjb_unexp = []
for D in [0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50]:
    tot, mat, vac, tad = eval_I(D, 40.0, mu_ren=1.0, np_seg=28, nP0_seg=28)
    scale = (16.0 * np.pi**2)**2
    rjb_unexp.append(dict(
        D_over_mu=D, chi=D * D,
        I_tot_scaled=float(tot * scale),
        I_mat_plus_tad_scaled=float((mat + tad) * scale),
        I_mat_scaled=float(mat * scale),
        I_tad_scaled=float(tad * scale),
        I_vac_scaled=float(vac * scale),
    ))
D_arr = np.array([r['D_over_mu'] for r in rjb_unexp])
I_arr = np.array([r['I_tot_scaled'] for r in rjb_unexp])
c21_ex = -(4.0 - np.log(4.0))
rem = I_arr - (I_arr[0] + c21_ex * np.log((D_arr / D_arr[0])**2))
for i_r, rm in enumerate(rem):
    rjb_unexp[i_r]['O_chi_remainder_scaled'] = float(rm)

t1, _, _, _ = eval_I(0.004, 40.0, mu_ren=1.0, np_seg=32, nP0_seg=32)
t2, _, _, _ = eval_I(0.008, 40.0, mu_ren=1.0, np_seg=32, nP0_seg=32)
c21_num = (t2 - t1) * (16.0 * np.pi**2)**2 / np.log(0.008**2 / 0.004**2)
t1_m2, _, _, _ = eval_I(0.004, 40.0, mu_ren=2.0, np_seg=32, nP0_seg=32)
t2_m2, _, _, _ = eval_I(0.008, 40.0, mu_ren=2.0, np_seg=32, nP0_seg=32)
c21_m2 = (t2_m2 - t1_m2) * (16.0 * np.pi**2)**2 / np.log(0.008**2 / 0.004**2)

ggb_fits = rjb_exact_2loop.fit_ggb_eq54(
    Lams=(10.0, 20.0, 40.0, 80.0), Ds=(0.005, 0.01, 0.02, 0.05, 0.10),
    np_seg=22, nP0_seg=22, nq_seg=28,
)
for kfit in ['sharp3d_literal', 'sharp3d_vacsub_tad', 'msbar_mu_ren_eq_Lam', 'msbar_mu_ren_eq_mu']:
    ff = ggb_fits[kfit]
    print(f"  {kfit:22s}: c21={ff['c21']:+.5e} ({ff['c21_scaled_16pi2_sq']:+.4f}), "
          f"c23={ff['c23']:+.5e} ({ff['c23_scaled_16pi2_sq']:+.4f}), "
          f"c20={ff['c20']:+.4e}, c22={ff['c22']:+.4e}, c10={ff['c10']:+.4e}")

out['part2_rjb_audit'] = dict(
    c21_analytic_mu_ren_1=float(-(4.0 - np.log(4.0))),
    c21_numeric_mu_ren_1=float(c21_num),
    c21_numeric_mu_ren_2=float(c21_m2),
    mu_ren_shift_analytic=float(-2.0 * np.log(2.0)),
    mu_ren_shift_numeric=float(c21_m2 - c21_num),
    gamma1_2_from_c21_mu_ren_1=float(-((4.0 - np.log(4.0)) / (4.0 * np.pi**2))),
    rjb_published_gamma1_2=1.64,
    rjb_published_c20=-0.816,
    unexpanded_table_Lam40=rjb_unexp,
    ggb_eq54_fits=ggb_fits,
)

# ===========================================================================
# PART 3: Complete 6-function O(4)-regulated 2D HDL Eliashberg scan vs mu_I
# ===========================================================================
print("\n=== PART 3: Complete 6-function O(4) 2D HDL Eliashberg scan over NPLQCD mu_I range ===")
data_lat = bu.load_nplqcd()
mu_grid = np.array([0.50, 0.58, 0.66, 0.75, 0.85, 0.95, 1.00, 1.08, 1.16, 1.25, 1.35, 1.45, 1.57])
mu_ext = np.concatenate([mu_grid, [2.0, 3.0, 5.0, 10.0]])


def son_gap_j0(mu, a_s, Nf=2):
    g = np.sqrt(4.0 * np.pi * a_s)
    bt = 512.0 * np.pi**4 * g**(-5) * (2.0 / Nf)**2.5
    return bt * mu * np.exp(-(np.pi**2 + 4.0) / 16.0) * np.exp(-3.0 * np.pi**2 / (2.0 * g))


def fujimoto_rg_1s0(mu, a_s):
    g = np.sqrt(4.0 * np.pi * a_s)
    Om = g / (2.0 * np.pi)
    ln_rat = (-np.sqrt(3.0) * np.pi**2 / (np.sqrt(2.0) * g)
              - (np.pi**2 + 4.0) / 24.0
              + np.log(2.0 * Om * np.sqrt(1.0 + Om**(-2)) * (1.0 + (4.0 / np.pi) * Om**(-3))))
    return mu * np.exp(ln_rat)


_lq_tab = np.linspace(np.log(0.55), np.log(200.0), 450)
_as_tab = f2.alpha_s_exact_rg(np.exp(_lq_tab), Nf=3, loops=3)


def alpha_s_fast(Q):
    return np.interp(np.log(np.clip(Q, 0.55, 200.0)), _lq_tab, _as_tab)


models = {}
for mname in ['pQCD_NNLO', 'Son_J0_Dstar', 'Son_J0_Dpole', 'RG_1S0_Dstar', 'RG_1S0_Dpole',
              'RJB_2610_prescribed', 'RJB_2610_c21_audit',
              'HDL_1D', 'HDL_2D', 'HDL_2D_gapped', 'HDL_2D_gapped_run_065', 'HDL_2D_gapped_run_055']:
    models[mname] = {
        str(X): dict(P_rat=[], dP_rat=[], D_pole_GeV=[], D0_GeV=[], Z_pole=[], v_F=[], g=[], stat_diff=[])
        for X in [0.5, 1.0, 2.0]
    }

# RJB 2610.25882 reproduction
b0_rjb = 29.0 / (24.0 * np.pi**2)
Lam_rjb = 0.265
mu0_rjb = 7.0 * bu.MPI_PHYS
D_tab1 = {'0.5': 0.1753, '1.0': 0.1749, '2.0': 0.1746}
for X in [0.5, 1.0, 2.0]:
    sX = str(X)
    g0 = np.sqrt(1.0 / (b0_rjb * np.log(2.0 * X * mu0_rjb / Lam_rjb)))
    norm_rjb = D_tab1[sX] / (mu0_rjb * g0**(-5) * np.exp(-3.0 * np.pi**2 / (2.0 * g0)))
    for mv in mu_ext:
        g_rjb_sq = 1.0 / (b0_rjb * np.log(2.0 * X * mv / Lam_rjb))
        g_rjb = np.sqrt(g_rjb_sq)
        D_rjb = norm_rjb * mv * g_rjb**(-5) * np.exp(-3.0 * np.pi**2 / (2.0 * g_rjb))
        Dbar2 = (D_rjb / mv)**2
        gam0 = 1.0 - g_rjb_sq / (2.0 * np.pi**2)
        gam1_pub = 3.0 + 1.64 * g_rjb_sq
        # Using sharp-3D-cutoff literal c_{2,1} = -1/(16pi^2)^2 (with 64 pi^2 -> -1/(4 pi^2) = -0.0253)
        gam1_aud = 3.0 - (1.0 / (4.0 * np.pi**2)) * g_rjb_sq
        for key, g1 in [('RJB_2610_prescribed', gam1_pub), ('RJB_2610_c21_audit', gam1_aud)]:
            models[key][sX]['P_rat'].append(float(gam0 + g1 * Dbar2))
            models[key][sX]['dP_rat'].append(float(g1 * Dbar2))
            models[key][sX]['D_pole_GeV'].append(float(D_rjb))
            models[key][sX]['D0_GeV'].append(float(D_rjb))
            models[key][sX]['Z_pole'].append(1.0)
            models[key][sX]['v_F'].append(1.0)
            models[key][sX]['g'].append(float(g_rjb))
            models[key][sX]['stat_diff'].append(0.0)

# Production parameters for 6-function O(4) 2D HDL CJT solver
PROD_KW = dict(Lam=20.0, p_exp=8, reg_mode='smooth_o4', Nw=44, Nk_half=14, n_u=48, nu_u=48,
               include_Z=True, solve_xi=True, include_antiparticle=True, include_PL0i=True,
               tol=1e-8, max_it=250)

for X in [0.5, 1.0, 2.0]:
    sX = str(X)
    print(f"--- Scale X = {X} ---")
    for mv in mu_ext:
        P_nnlo, a_s = f2.pqcd_ungapped_ratio(mv, X=X, Nf_loop=3, loops=3)
        g = np.sqrt(4.0 * np.pi * a_s)

        models['pQCD_NNLO'][sX]['P_rat'].append(float(P_nnlo))
        models['pQCD_NNLO'][sX]['dP_rat'].append(0.0)
        models['pQCD_NNLO'][sX]['D_pole_GeV'].append(0.0)
        models['pQCD_NNLO'][sX]['D0_GeV'].append(0.0)
        models['pQCD_NNLO'][sX]['Z_pole'].append(1.0)
        models['pQCD_NNLO'][sX]['v_F'].append(1.0)
        models['pQCD_NNLO'][sX]['g'].append(float(g))
        models['pQCD_NNLO'][sX]['stat_diff'].append(0.0)

        # Weak-coupling J=0 gap formula (O(g^0) in ln(Delta/mu)):
        #   - Son_J0_Dpole: treated as Delta_pole with (1 + g/6) [2312.11443 Eq. (92), 2406.09273 Eq. (9), 2508.19728 Eq. (143)]
        #   - Son_J0_Dstar: treated as unrenormalized Delta_* with exact 2PI factor (1 - g/6)
        D_s = son_gap_j0(mv, a_s, Nf=2)
        dP_sd = 3.0 * (D_s / mv)**2 * (1.0 - g / 6.0)
        dP_sp = 3.0 * (D_s / mv)**2 * (1.0 + g / 6.0)
        for key, dp_, dpole_, z_ in [
            ('Son_J0_Dstar', dP_sd, D_s / (1.0 + g / 6.0), 1.0 / (1.0 + g / 6.0)),
            ('Son_J0_Dpole', dP_sp, D_s, 1.0),
        ]:
            models[key][sX]['P_rat'].append(float(P_nnlo + dp_))
            models[key][sX]['dP_rat'].append(float(dp_))
            models[key][sX]['D_pole_GeV'].append(float(dpole_))
            models[key][sX]['D0_GeV'].append(float(D_s))
            models[key][sX]['Z_pole'].append(float(z_))
            models[key][sX]['v_F'].append(1.0)
            models[key][sX]['g'].append(float(g))
            models[key][sX]['stat_diff'].append(0.0)

        # Fujimoto RG ^1S_0 gap (2508.19728: b_{-1} = -sqrt(3/2)*pi^2 => -b_{-1}/(9 pi^2) = 1/(3 sqrt(6))):
        #   - RG_1S0_Dpole: treated as Delta_pole with (1 + g/(3 sqrt(6))) [2508.19728 Eq. (143)]
        #   - RG_1S0_Dstar: treated as unrenormalized Delta_* with exact 2PI factor (1 - g/(3 sqrt(6)))
        D_rg = fujimoto_rg_1s0(mv, a_s)
        c_1s0 = 1.0 / (3.0 * np.sqrt(6.0))
        dP_rg_dstar = 3.0 * (D_rg / mv)**2 * (1.0 - c_1s0 * g)
        dP_rg_dpole = 3.0 * (D_rg / mv)**2 * (1.0 + c_1s0 * g)
        for key, dp_, dpole_, z_ in [
            ('RG_1S0_Dstar', dP_rg_dstar, D_rg / (1.0 + c_1s0 * g), 1.0 / (1.0 + c_1s0 * g)),
            ('RG_1S0_Dpole', dP_rg_dpole, D_rg, 1.0),
        ]:
            models[key][sX]['P_rat'].append(float(P_nnlo + dp_))
            models[key][sX]['dP_rat'].append(float(dp_))
            models[key][sX]['D_pole_GeV'].append(float(dpole_))
            models[key][sX]['D0_GeV'].append(float(D_rg))
            models[key][sX]['Z_pole'].append(float(z_))
            models[key][sX]['v_F'].append(1.0)
            models[key][sX]['g'].append(float(g))
            models[key][sX]['stat_diff'].append(0.0)

        r1 = e2.solve_1d_hdl(g, N=180, n_u=64, include_Z=True, max_it=800, tol=1e-9)
        dP_1d = float(r1['dP_over_pfree'])
        models['HDL_1D'][sX]['P_rat'].append(float(P_nnlo + dP_1d))
        models['HDL_1D'][sX]['dP_rat'].append(dP_1d)
        models['HDL_1D'][sX]['D_pole_GeV'].append(float(r1['D_pole'] * mv))
        models['HDL_1D'][sX]['D0_GeV'].append(float(r1['D0'] * mv))
        models['HDL_1D'][sX]['Z_pole'].append(float(r1['Z_pole']))
        models['HDL_1D'][sX]['v_F'].append(1.0)
        models['HDL_1D'][sX]['g'].append(float(g))
        models['HDL_1D'][sX]['stat_diff'].append(0.0)

        # Complete 6-function O(4) 2D HDL CJT solver
        if 2.0 * X * mv < 0.55:
            r2 = dict(D_pole=0.0, D0=0.0, Z_pole=1.0, v_F=1.0, dP_over_pfree=0.0, stationarity_diff_over_pfree=0.0)
            r2g = r2
        else:
            r2 = f2.solve_2d_hdl(g, Delta_scr_mode='none', **PROD_KW)
            r2g = f2.solve_2d_hdl(g, Delta_scr_mode='gapped', **PROD_KW)

        for key, rr in [('HDL_2D', r2), ('HDL_2D_gapped', r2g)]:
            dp_ = float(rr['dP_over_pfree'])
            models[key][sX]['P_rat'].append(float(P_nnlo + dp_))
            models[key][sX]['dP_rat'].append(dp_)
            models[key][sX]['D_pole_GeV'].append(float(rr['D_pole'] * mv))
            models[key][sX]['D0_GeV'].append(float(rr['D0'] * mv))
            models[key][sX]['Z_pole'].append(float(rr['Z_pole']))
            models[key][sX]['v_F'].append(float(rr['v_F']))
            models[key][sX]['g'].append(float(g))
            models[key][sX]['stat_diff'].append(float(rr['stationarity_diff_over_pfree']))

        # Momentum-running alpha_s(Q) with gapped screening
        for qir, key in [(0.65, 'HDL_2D_gapped_run_065'), (0.55, 'HDL_2D_gapped_run_055')]:
            if key == 'HDL_2D_gapped_run_055' and X != 1.0:
                models[key][sX] = models['HDL_2D_gapped_run_065'][sX]
                continue
            if 2.0 * X * mv < 0.55:
                r2r = r2g
            else:
                def rf_scale(p_dim, mv_=mv, a_s_=a_s, X_=X, qir_=qir):
                    Q = np.maximum(2.0 * X_ * p_dim * mv_, qir_)
                    return alpha_s_fast(Q) / a_s_
                r2r = f2.solve_2d_hdl(g, Delta_scr_mode='gapped', running_fn=rf_scale, **PROD_KW)
            dp_ = float(r2r['dP_over_pfree'])
            models[key][sX]['P_rat'].append(float(P_nnlo + dp_))
            models[key][sX]['dP_rat'].append(dp_)
            models[key][sX]['D_pole_GeV'].append(float(r2r['D_pole'] * mv))
            models[key][sX]['D0_GeV'].append(float(r2r['D0'] * mv))
            models[key][sX]['Z_pole'].append(float(r2r['Z_pole']))
            models[key][sX]['v_F'].append(float(r2r['v_F']))
            models[key][sX]['g'].append(float(g))
            models[key][sX]['stat_diff'].append(float(r2r['stationarity_diff_over_pfree']))

        if mv in (0.75, 1.00, 1.25, 1.57, 3.0):
            print(f"  mu={mv:.2f} (muI={2*mv:.2f}, g={g:.3f}): NNLO={P_nnlo:.4f} | "
                  f"2D: Dp={r2['D_pole']*mv*1e3:.1f}MeV vF={r2['v_F']:.3f} dP={r2['dP_over_pfree']:.5f} | "
                  f"2Dg: Dp={r2g['D_pole']*mv*1e3:.1f}MeV dP={r2g['dP_over_pfree']:.5f} | "
                  f"2Dgr065: Dp={models['HDL_2D_gapped_run_065'][sX]['D_pole_GeV'][-1]*1e3:.1f}MeV "
                  f"dP={models['HDL_2D_gapped_run_065'][sX]['dP_rat'][-1]:.5f}")

# Compute c_s^2 and eps/eps_SB along mu_ext
for mname, dX in models.items():
    for sX, dd in dX.items():
        Pr = np.array(dd['P_rat'])
        dd['cs2'] = bu.theory_cs2_from_P(mu_ext, Pr).tolist()
        dd['eps_rat'] = bu.theory_eps_rat_from_P(mu_ext, Pr).tolist()

out['mu_ext_GeV'] = mu_ext.tolist()
out['models'] = models

# ===========================================================================
# PART 4: Full 2000-bootstrap chi^2 & mu_{I,min} comparison vs NPLQCD
# ===========================================================================
print("\n=== PART 4: Bootstrap chi^2 & mu_{I,min} vs NPLQCD publish_data.h5 ===")
mu_I_lat = data_lat['mu_I']
mu_cuts = [1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0]
chi2_table = {}
for mname in ['pQCD_NNLO', 'Son_J0_Dstar', 'Son_J0_Dpole', 'RG_1S0_Dstar', 'RG_1S0_Dpole',
              'RJB_2610_prescribed', 'RJB_2610_c21_audit',
              'HDL_1D', 'HDL_2D', 'HDL_2D_gapped', 'HDL_2D_gapped_run_065', 'HDL_2D_gapped_run_055']:
    Pr_c = np.interp(0.5 * mu_I_lat, mu_ext, models[mname]['1.0']['P_rat'])
    Pr_lo = np.minimum(np.interp(0.5 * mu_I_lat, mu_ext, models[mname]['0.5']['P_rat']),
                       np.interp(0.5 * mu_I_lat, mu_ext, models[mname]['2.0']['P_rat']))
    Pr_hi = np.maximum(np.interp(0.5 * mu_I_lat, mu_ext, models[mname]['0.5']['P_rat']),
                       np.interp(0.5 * mu_I_lat, mu_ext, models[mname]['2.0']['P_rat']))
    cs_c = np.interp(0.5 * mu_I_lat, mu_ext, models[mname]['1.0']['cs2'])
    ep_c = np.interp(0.5 * mu_I_lat, mu_ext, models[mname]['1.0']['eps_rat'])

    rows = []
    for mc in mu_cuts:
        mask = mu_I_lat >= mc
        res_P = bu.correlated_chi2(mu_I_lat[mask], data_lat['P_rat'][mask], Pr_c[mask])
        res_cs = bu.correlated_chi2(mu_I_lat[mask], data_lat['cs2'][mask], cs_c[mask])
        res_ep = bu.correlated_chi2(mu_I_lat[mask], data_lat['eps_rat'][mask], ep_c[mask])
        p_svd = float(chi2_dist.sf(res_P['chi2_svd'], res_P['dof_svd']))
        mean_lat = np.mean(data_lat['P_rat'][mask], axis=1)
        std_lat = np.std(data_lat['P_rat'][mask], axis=1, ddof=1)
        dist_band = np.maximum(0.0, np.maximum(Pr_lo[mask] - mean_lat, mean_lat - Pr_hi[mask])) / std_lat
        rows.append(dict(
            mu_I_min=mc, mu_min=0.5 * mc,
            P_rms_pull=res_P['rms_pull'], P_max_pull=res_P['max_pull'],
            P_signed_pull=res_P['signed_mean_pull'],
            P_chi2_svd_dof=res_P['chi2_svd_per_dof'], P_dof_svd=res_P['dof_svd'],
            P_p_svd=p_svd,
            P_band_rms_pull=float(np.sqrt(np.mean(dist_band**2))),
            P_band_max_pull=float(np.max(dist_band)),
            cs2_rms_pull=res_cs['rms_pull'], cs2_signed_pull=res_cs['signed_mean_pull'],
            eps_rms_pull=res_ep['rms_pull'],
        ))
    chi2_table[mname] = rows
    m1 = next((r['mu_I_min'] for r in rows if r['P_rms_pull'] <= 1.0), '>3.0')
    mp = next((r['mu_I_min'] for r in rows if r['P_p_svd'] >= 0.05), '>3.0')
    mb1 = next((r['mu_I_min'] for r in rows if r['P_band_rms_pull'] <= 1.0), '>3.0')
    print(f"  {mname:22s}: muI_min(rms<=1)={str(m1):>4s}, (p>=0.05)={str(mp):>4s}, (band<=1)={str(mb1):>4s} | "
          f"2.0GeV: pull={rows[4]['P_signed_pull']:+.2f}, chi2/dof={rows[4]['P_chi2_svd_dof']:.2f} | "
          f"2.8GeV: rms={rows[8]['P_rms_pull']:.4f}, p={rows[8]['P_p_svd']:.3f}")
out['chi2_table'] = chi2_table

# Direct cutoff-stability check of the 2.8 GeV RMS pull for HDL_2D_gapped across Lam = 10, 20, 30 mu!
print("\n=== Direct cutoff stability of 2.8 GeV NPLQCD RMS pull (HDL_2D_gapped, X=1) ===")
mu_hi = np.array([1.35, 1.45, 1.57])
mask28 = mu_I_lat >= 2.8
cutoff_lat_check = []
for Lam_c in [10.0, 20.0, 30.0]:
    Pr_hi_c = []
    for mv in mu_hi:
        P_nnlo, a_s = f2.pqcd_ungapped_ratio(mv, X=1.0, Nf_loop=3, loops=3)
        g = np.sqrt(4.0 * np.pi * a_s)
        kw_c = dict(PROD_KW); kw_c['Lam'] = Lam_c
        rc = f2.solve_2d_hdl(g, Delta_scr_mode='gapped', **kw_c)
        Pr_hi_c.append(float(P_nnlo + rc['dP_over_pfree']))
    Pr_interp = np.interp(0.5 * mu_I_lat[mask28], mu_hi, Pr_hi_c)
    res28 = bu.correlated_chi2(mu_I_lat[mask28], data_lat['P_rat'][mask28], Pr_interp)
    p28 = float(chi2_dist.sf(res28['chi2_svd'], res28['dof_svd']))
    row = dict(Lam=Lam_c, rms_pull_2p8=res28['rms_pull'], p_svd_2p8=p28,
               dP_at_2p90=Pr_hi_c[1] - f2.pqcd_ungapped_ratio(1.45, X=1.0, Nf_loop=3, loops=3)[0])
    cutoff_lat_check.append(row)
    print(f"  Lam={Lam_c:4.1f} mu: 2.8 GeV RMS pull = {row['rms_pull_2p8']:.5f}, p_SVD = {row['p_svd_2p8']:.4f}, dP(2.90 GeV) = {row['dP_at_2p90']:.5f}")
out['cutoff_stability_nplqcd_2p8'] = cutoff_lat_check

# ===========================================================================
# PART 5: 4-grid convergence, UV-cutoff/regulator independence, weak-g check
# ===========================================================================
print("\n=== PART 5: 4-grid convergence & UV-cutoff/regulator independence (g = 2.0) ===")
conv_2d = []
for Nw, Nk_h, nu, nuu in [(32, 10, 32, 32), (44, 14, 48, 48), (56, 18, 64, 64), (68, 22, 80, 64)]:
    rc = f2.solve_2d_hdl(2.0, Lam=20.0, p_exp=8, reg_mode='smooth_o4',
                         Nw=Nw, Nk_half=Nk_h, n_u=nu, nu_u=nuu, tol=1e-9, max_it=250)
    conv_2d.append(dict(
        Nw=Nw, Nk=2 * Nk_h + 4, nu=nu, nu_u=nuu,
        D0=float(rc['D0']), D_pole=float(rc['D_pole']), Z_pole=float(rc['Z_pole']),
        v_F=float(rc['v_F']), mu_bare=float(rc['mu_bare']),
        dP_over_pfree=float(rc['dP_over_pfree']),
        dP_full_over_pfree=float(rc['dP_full_over_pfree']),
        stationarity_diff=float(rc['stationarity_diff_over_pfree']),
        dP_over_bcs_D0_vF=float(rc['dP_over_bcs_D0_vF']),
        dP_over_bcs_Dp_vF=float(rc['dP_over_bcs_Dp_vF']),
        it=rc['it'], errD=float(rc['errD']),
    ))
    print(f"  Grid ({Nw},{2*Nk_h+4},{nu},{nuu}): D0={rc['D0']:.6f}, Dp={rc['D_pole']:.6f}, "
          f"Z={rc['Z_pole']:.5f}, vF={rc['v_F']:.4f}, dP/pF={rc['dP_over_pfree']:.6f}, "
          f"stat_diff={rc['stationarity_diff_over_pfree']:+.1e}")
out['convergence_2d_g2'] = conv_2d

cutoff_2d = []
for label, kw in [
    ('smooth_o4_Lam6_p8',   dict(reg_mode='smooth_o4', Lam=6.0,  p_exp=8,  Nw=44, Nk_half=14)),
    ('smooth_o4_Lam10_p8',  dict(reg_mode='smooth_o4', Lam=10.0, p_exp=8,  Nw=44, Nk_half=14)),
    ('smooth_o4_Lam20_p8',  dict(reg_mode='smooth_o4', Lam=20.0, p_exp=8,  Nw=44, Nk_half=14)),
    ('smooth_o4_Lam30_p8',  dict(reg_mode='smooth_o4', Lam=30.0, p_exp=8,  Nw=48, Nk_half=16)),
    ('smooth_o4_Lam60_p8',  dict(reg_mode='smooth_o4', Lam=60.0, p_exp=8,  Nw=52, Nk_half=18)),
    ('smooth_o4_Lam20_p6',  dict(reg_mode='smooth_o4', Lam=20.0, p_exp=6,  Nw=44, Nk_half=14)),
    ('smooth_o4_Lam20_p12', dict(reg_mode='smooth_o4', Lam=20.0, p_exp=12, Nw=44, Nk_half=14)),
    ('sphere_Lam10',        dict(reg_mode='sphere',    Lam=10.0, p_exp=8,  Nw=44, Nk_half=16)),
    ('sphere_Lam30',        dict(reg_mode='sphere',    Lam=30.0, p_exp=8,  Nw=52, Nk_half=20)),
    ('box_k10_w20',         dict(reg_mode='box', k_max=10.0, w_max=20.0,   Nw=44, Nk_half=16)),
    ('box_k30_w60',         dict(reg_mode='box', k_max=30.0, w_max=60.0,   Nw=52, Nk_half=20)),
    ('box_k20_w20',         dict(reg_mode='box', k_max=20.0, w_max=20.0,   Nw=44, Nk_half=18)),
    ('box_k20_w10',         dict(reg_mode='box', k_max=20.0, w_max=10.0,   Nw=44, Nk_half=18)),
    ('no_xi_smooth_Lam20',  dict(reg_mode='smooth_o4', Lam=20.0, p_exp=8,  Nw=44, Nk_half=14, solve_xi=False)),
]:
    ra = f2.solve_2d_hdl(2.0, n_u=48, nu_u=48, include_Z=True, include_antiparticle=True,
                         include_PL0i=True, Delta_scr_mode='none', tol=1e-9, max_it=250, **kw)
    cutoff_2d.append(dict(
        label=label, **kw,
        D0=float(ra['D0']), D_pole=float(ra['D_pole']), Z_pole=float(ra['Z_pole']),
        v_F=float(ra['v_F']), mu_bare=float(ra['mu_bare']),
        dP_over_pfree=float(ra['dP_over_pfree']),
        dP_full_over_pfree=float(ra['dP_full_over_pfree']),
        stationarity_diff=float(ra['stationarity_diff_over_pfree']),
        dP_over_bcs_D0_vF=float(ra['dP_over_bcs_D0_vF']),
        dP_over_bcs_Dp_vF=float(ra['dP_over_bcs_Dp_vF']),
    ))
    print(f"  {label:20s}: D0={ra['D0']:.5f}, Dp={ra['D_pole']:.5f}, Z={ra['Z_pole']:.5f}, "
          f"vF={ra['v_F']:.4f}, dP/pF={ra['dP_over_pfree']:+.6f}, dP_full={ra['dP_full_over_pfree']:+.6f}, "
          f"stat_diff={ra['stationarity_diff_over_pfree']:+.1e}")
out['cutoff_and_regulator_g2'] = cutoff_2d

# Weak-coupling 6-function validation (g = 0.5..2.0 at Lam=20, p=8)
weak_2d = []
print("\n=== Weak-coupling 6-function O(4) validation (Lam = 20, p = 8) ===")
for g in [0.5, 0.8, 1.2, 1.6, 2.0]:
    rw = f2.solve_2d_hdl(g, Lam=20.0, p_exp=8, reg_mode='smooth_o4',
                         Nw=44, Nk_half=14, n_u=48, nu_u=48, tol=1e-9, max_it=300)
    weak_2d.append(dict(
        g=g, D0=float(rw['D0']), D_pole=float(rw['D_pole']), Z_pole=float(rw['Z_pole']),
        v_F=float(rw['v_F']), mu_bare=float(rw['mu_bare']),
        dP_over_pfree=float(rw['dP_over_pfree']),
        dP_over_bcs_D0_vF=float(rw['dP_over_bcs_D0_vF']),
        dP_over_bcs_Dp_vF=float(rw['dP_over_bcs_Dp_vF']),
        stationarity_diff=float(rw['stationarity_diff_over_pfree']),
    ))
    print(f"  g={g:.1f}: D0={rw['D0']:.3e}, Dp={rw['D_pole']:.3e}, Z={rw['Z_pole']:.5f}, vF={rw['v_F']:.4f}, "
          f"dP/(BCS0/vF)={rw['dP_over_bcs_D0_vF']:.4f} (1-g/6={1-g/6:.4f}), dP/(BCSp/vF)={rw['dP_over_bcs_Dp_vF']:.4f}")
out['weak_coupling_2d_o4'] = weak_2d

# Vacuum-subtracted rectangular box & O(4) check (g = 2.0)
vacsub_2d = []
print("\n=== Vacuum-subtracted box & O(4) regulator collapse at g = 2.0 ===")
for label, kw in [
    ('smooth_o4_Lam20_vacsub', dict(reg_mode='smooth_o4', Lam=20.0, p_exp=8, Nw=44, Nk_half=14)),
    ('box_k10_w20_vacsub',     dict(reg_mode='box', k_max=10.0, w_max=20.0,  Nw=44, Nk_half=14)),
    ('box_k30_w60_vacsub',     dict(reg_mode='box', k_max=30.0, w_max=60.0,  Nw=44, Nk_half=14)),
    ('box_k20_w20_vacsub',     dict(reg_mode='box', k_max=20.0, w_max=20.0,  Nw=44, Nk_half=14)),
    ('box_k20_w10_vacsub',     dict(reg_mode='box', k_max=20.0, w_max=10.0,  Nw=44, Nk_half=14)),
]:
    rv = f2.solve_2d_hdl(2.0, n_u=48, nu_u=48, include_Z=True, include_antiparticle=True,
                         include_PL0i=True, Delta_scr_mode='none', vac_subtract=True, tol=1e-9, max_it=250, **kw)
    vacsub_2d.append(dict(
        label=label, **kw, vac_subtract=True,
        D0=float(rv['D0']), D_pole=float(rv['D_pole']), Z_pole=float(rv['Z_pole']),
        v_F=float(rv['v_F']), dP_over_pfree=float(rv['dP_over_pfree']),
        dP_full_over_pfree=float(rv['dP_full_over_pfree']),
        stationarity_diff=float(rv['stationarity_diff_over_pfree']),
    ))
    print(f"  {label:24s}: D0={rv['D0']:.5f}, Dp={rv['D_pole']:.5f}, Z={rv['Z_pole']:.5f}, "
          f"vF={rv['v_F']:.4f}, dP/pF={rv['dP_over_pfree']:+.6f}, diff={rv['stationarity_diff_over_pfree']:+.1e}")
out['vac_subtracted_boxes_g2'] = vacsub_2d

# Explicit 24x24 & 48x48 color-flavor-Dirac-Nambu trace check, 8x8 CJT kernel check,
# vacuum Z_2 check, direct real-axis 3D quadrature, FS residues, general covariant gauge xi c_{2,3},
# and CubicSpline c_s^2 check
out['rjb_24x24_traces'] = rjb_exact_2loop.verify_24x24_traces()
out['cjt_8x8_kernels'] = f2.verify_8x8_cjt_kernels()
out['vacuum_z2_check'] = f2.verify_vacuum_z2()
chk_dir = rjb_exact_2loop.verify_direct_real_axis_3d()
out['rjb_direct_3d_check'] = dict(
    P0=chk_dir['P0'], p=chk_dir['p'], Lam=chk_dir['Lam'], D=chk_dir['D'],
    rel_err_B0=chk_dir['rel_err_B0'], rel_err_I0=chk_dir['rel_err_I0'],
    rel_err_F_literal=chk_dir['rel_err_F_literal'],
)
out['rjb_fs_residues'] = rjb_exact_2loop.verify_fs_residues()
out['rjb_gauge_invariance_c23'] = rjb_exact_2loop.verify_gauge_invariance_c23()

u_ext = np.log(mu_ext)
f_ext = 4.0 * u_ext + np.log(np.array(models['HDL_2D_gapped']['1.0']['P_rat']))
spl_cs = CubicSpline(u_ext, f_ext)
fp_spl, fpp_spl = spl_cs(u_ext, 1), spl_cs(u_ext, 2)
cs2_spl = fp_spl / (fpp_spl + fp_spl * (fp_spl - 1.0))
cs2_grad = np.array(models['HDL_2D_gapped']['1.0']['cs2'])
m_lat_range = (2.0 * mu_ext >= 1.49) & (2.0 * mu_ext <= 3.15)
out['cs2_spline_max_diff'] = float(np.max(np.abs(cs2_spl[m_lat_range] - cs2_grad[m_lat_range])))

# Pure Nf=2 3-loop MSbar coupling-scheme sensitivity at mu_I = 2.0, 3.0 GeV (X=1)
nf2_sens = []
for muI in [2.0, 3.0]:
    mu = 0.5 * muI
    p_nnlo, a_s = f2.pqcd_ungapped_ratio(mu, X=1.0, Nf_loop=2, loops=3, order='NNLO')
    g_nf2 = float(np.sqrt(4.0 * np.pi * a_s))
    r_nf2 = f2.solve_2d_hdl(g_nf2, Lam=20.0, p_exp=8, reg_mode='smooth_o4',
                            Nw=44, Nk_half=14, n_u=48, nu_u=48, Delta_scr_mode='gapped', tol=1e-8)
    nf2_sens.append(dict(
        mu_I=muI, g=g_nf2, P_nnlo_rat=float(p_nnlo),
        D_pole_MeV=float(r_nf2['D_pole'] * mu * 1000.0), v_F=float(r_nf2['v_F']),
        dP_over_pfree=float(r_nf2['dP_over_pfree']),
        P_tot_rat=float(p_nnlo + r_nf2['dP_over_pfree']),
    ))
out['nf2_scheme_sensitivity'] = nf2_sens

# Compact lattice summary
lat_summary = []
for target in np.linspace(1.0, 3.14, 22):
    i = int(np.argmin(np.abs(mu_I_lat - target)))
    lat_summary.append(dict(
        mu_I=float(mu_I_lat[i]), mu=float(0.5 * mu_I_lat[i]),
        P_rat_mean=float(np.mean(data_lat['P_rat'][i])), P_rat_std=float(np.std(data_lat['P_rat'][i], ddof=1)),
        eps_rat_mean=float(np.mean(data_lat['eps_rat'][i])), eps_rat_std=float(np.std(data_lat['eps_rat'][i], ddof=1)),
        cs2_mean=float(np.mean(data_lat['cs2'][i])), cs2_std=float(np.std(data_lat['cs2'][i], ddof=1)),
    ))
out['nplqcd_summary'] = lat_summary
out['elapsed_s'] = round(time.time() - t0, 2)

out_path = os.path.join(HERE, 'results_data.json')
with open(out_path, 'w') as f:
    json.dump(out, f, indent=2)
print(f"\nSaved {out_path} in {out['elapsed_s']:.1f}s")
