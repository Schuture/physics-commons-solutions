"""Master production script for PC-002025:
1. Audits Fujimoto (2312.11443 vs 2508.19728) +/- g/6 sign conflict via exact 2PI.
2. Audits RJB (2610.25882 Eqs. 14, 40-42) unexpanded in |Delta|/mu + exact c_{2,1}.
3. Verifies exact 1D/2D covariant Landau-gauge HDL Eliashberg g->0 asymptotics.
4. Solves 1D, 2D, 2D+gapped-screening, and 2D+running-alpha_s HDL Eliashberg over
   NPLQCD mu_I in [1.0, 3.14] GeV (mu in [0.5, 1.57] GeV) with X in [0.5, 1.0, 2.0].
5. Performs full 2000-bootstrap chi^2 & tension comparison against NPLQCD publish_data.h5
   for P/P_SB, eps/eps_SB, and c_s^2, determining mu_{I,min} for every model.
6. Outputs submission/PC-002025/results_data.json + summary tables + convergence table.
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import eliashberg_2d as e2
import full_2d_and_lattice as f2
import bootstrap_utils as bu

t0 = time.time()
out = {}

# ===========================================================================
# PART 1: Sign audit of +/- g/6 in 2312.11443 vs 2508.19728 (exact 2PI)
# ===========================================================================
print("=== PART 1: Exact 2PI +/- g/6 sign audit ===")
part1 = []
for g in [0.15, 0.20, 0.30, 0.40, 0.60, 0.80, 1.20, 1.80, 2.20]:
    r = e2.solve_1d_hdl(g, N=260, n_u=128, include_Z=True, delta_uv=1.0, max_it=4000, tol=1e-11)
    r0 = e2.solve_1d_hdl(g, N=260, n_u=128, include_Z=False, delta_uv=1.0, max_it=4000, tol=1e-11)
    b0_0 = float(np.log(r0['D0'] / (512.0 * np.pi**4 * g**(-5) * np.exp(-3.0*np.pi**2/(2.0*g)))))
    b0_1 = float(np.log(r['D0'] / (512.0 * np.pi**4 * g**(-5) * np.exp(-3.0*np.pi**2/(2.0*g)))))
    row = dict(
        g=g, mD_over_mu=float(r['mD']),
        D0_over_mu=float(r['D0']), D_pole_over_mu=float(r['D_pole']),
        Z_pole=float(r['Z_pole']), Z_naive_1_over_1pg6=float(1.0/(1.0 + g/6.0)),
        dP_over_bcs_D0=float(r['dP_over_bcs_D0']),
        dP_over_bcs_Dpole=float(r['dP_over_bcs_wp']),
        b0_noZ=b0_0, b0_withZ=b0_1, b0_diff=b0_1 - b0_0,
        son_ratio_Dpole=float(r['D_pole'] / r['D_est_son']),
    )
    part1.append(row)
    print(f"  g={g:.2f}: dP/BCS(D0)={row['dP_over_bcs_D0']:.4f} [1-g/6={1-g/6:.4f}, 1+g/6={1+g/6:.4f}], Z={row['Z_pole']:.4f}, dP/BCS(Dp)={row['dP_over_bcs_Dpole']:.4f}, b0_diff={row['b0_diff']:+.4f}")
out['part1_g_scan'] = part1

# Pure 2PI Son-log kernel test proving exact -g/6 (D_*) vs +g/6 (D_pole)
def solve_2pi_sonlog(gbar, N=400):
    M = 10.0; delta = M / np.e
    D_est = 2.0 * M * np.exp(-np.pi / (2.0 * np.sqrt(2.0) * gbar))
    w_min = max(D_est * 1e-4, 1e-120)
    t = np.linspace(np.log(w_min), np.log(delta), N)
    dt = t[1] - t[0]; w = np.exp(t)
    wt = np.ones(N) * dt; wt[0] *= 0.5; wt[-1] *= 0.5; dw = w * wt
    W1, W2 = np.meshgrid(w, w, indexing='ij')
    eps_d = np.abs(W1 - W2)
    lm = np.where(eps_d > 0, np.log(np.where(eps_d > 0, eps_d, 1.0)), np.log(dw * 0.5) - 1.0)
    lp = np.log(W1 + W2)
    Km = gbar**2 * (lp - lm)
    Kp = gbar**2 * (2.0 * np.log(M) - lp - lm)
    A0 = w + Km @ dw
    A = A0.copy(); D = np.full(N, D_est)
    for it in range(2500):
        R = np.sqrt(A**2 + D**2)
        An = w + Km @ ((A / R) * dw)
        Dn = Kp @ ((D / R) * dw)
        err = max(np.max(np.abs(An - A) / (R + 1e-300)), np.max(np.abs(Dn - D) / (abs(Dn[0]) + 1e-300)))
        A = 0.5 * A + 0.5 * An; D = 0.5 * D + 0.5 * Dn
        if err < 1e-12:
            break
    R = np.sqrt(A**2 + D**2)
    d_ar = -D**2 / (R * (R + A))
    dA = Km @ (d_ar * dw)
    dR_A = D**2 / (R + A)
    dP = 0.5 * np.sum((dR_A + dA + w * d_ar) * dw)
    dP_no_dA = 0.5 * np.sum((dR_A + w * d_ar) * dw)
    dP_dA = 0.5 * np.sum(dA * dw)
    D0 = D[0]
    idx = np.argmin(np.abs(A - D))
    i0, i1 = (idx-1, idx) if (A[idx] > D[idx] and idx > 0) else (idx, min(idx+1, N-1))
    fr = -(A[i0]-D[i0])/((A[i1]-D[i1])-(A[i0]-D[i0])) if A[i1]-D[i1] != A[i0]-D[i0] else 0.0
    wp = np.exp(t[i0] + fr * (t[i1] - t[i0]))
    ZD0 = float(np.interp(D0, w, w / A0))
    g = gbar * 3.0 * np.sqrt(2.0) * np.pi
    return dict(
        g=float(g), gbar=float(gbar), D0_over_M=float(D0/M), wp_over_M=float(wp/M),
        Z_D0=ZD0, dP_over_D02=float(dP/(D0**2/4)), dP_over_wp2=float(dP/(wp**2/4)),
        dP_fixedA_over_D02=float(dP_no_dA/(D0**2/4)), dP_backreact_over_D02=float(dP_dA/(D0**2/4)),
        slope_D0_over_g6=float((dP/(D0**2/4) - 1.0)/(g/6.0)),
        slope_wp_over_g6=float((dP/(wp**2/4) - 1.0)/(g/6.0)),
        slope_Z_over_g6=float((ZD0 - 1.0)/(g/6.0)),
        err=float(err), it=it,
    )

part1_sonlog = [solve_2pi_sonlog(gb, N=400) for gb in [0.03, 0.04, 0.06, 0.08, 0.12, 0.16, 0.20]]
out['part1_2pi_sonlog'] = part1_sonlog

# ===========================================================================
# PART 2: Unexpanded RJB (2610.25882 Eq. 40) two-loop integral & exact c_{2,1}
# ===========================================================================
print("\n=== PART 2: Exact RJB Eq. (40) unexpanded in |Delta|/mu ===")
import rjb_exact_2loop
eval_I = rjb_exact_2loop.eval_I2loop_exact
rjb_unexp = []
for D in [0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50]:
    tot, mat, vac, tad = eval_I(D, 40.0, mu_ren=1.0, np_seg=28, nP0_seg=28)
    scale = (16.0 * np.pi**2)**2
    # Exact UV-subtracted MSbar value at mu_ren=mu (using c_21_exact = -(4 - ln 4) = -2.613706)
    rjb_unexp.append(dict(
        D_over_mu=D, chi=D*D,
        I_tot_scaled=float(tot * scale),
        I_mat_plus_tad_scaled=float((mat + tad) * scale),
        I_mat_scaled=float(mat * scale),
        I_tad_scaled=float(tad * scale),
        I_vac_scaled=float(vac * scale),
    ))
# Fit O(1), ln(chi), chi, chi*ln(chi) on (I_mat + I_tad) and I_tot (at fixed Lam=40, mu_ren=1)
# to quantify exact O(chi) = O(|Delta|^4) deviation!
# First check slope c_{2,1} directly from D=0.005, 0.010 at Lam=40, mu_ren=1:
t1, _, _, _ = eval_I(0.004, 40.0, mu_ren=1.0, np_seg=32, nP0_seg=32)
t2, _, _, _ = eval_I(0.008, 40.0, mu_ren=1.0, np_seg=32, nP0_seg=32)
c21_num = (t2 - t1) * (16.0 * np.pi**2)**2 / np.log(0.008**2 / 0.004**2)
t1_m2, _, _, _ = eval_I(0.004, 40.0, mu_ren=2.0, np_seg=32, nP0_seg=32)
t2_m2, _, _, _ = eval_I(0.008, 40.0, mu_ren=2.0, np_seg=32, nP0_seg=32)
c21_m2 = (t2_m2 - t1_m2) * (16.0 * np.pi**2)**2 / np.log(0.008**2 / 0.004**2)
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
)
print(f"  c21_num(mu_ren=1) = {c21_num:+.6f} vs exact -(4-ln4) = {-(4-np.log(4)):+.6f}")
print(f"  shift(1->2) = {c21_m2 - c21_num:+.6f} vs -2ln2 = {-2*np.log(2):+.6f}")

# Also evaluate I_tot(D) - I_tot(D->0) at fixed Lam=40 to show O(D^2) relative to leading ln(D^2)!
D_arr = np.array([r['D_over_mu'] for r in rjb_unexp])
I_arr = np.array([r['I_tot_scaled'] for r in rjb_unexp])
# Subtract I_tot(0.005) + c21*ln((D/0.005)^2) to isolate pure O(chi) + O(chi ln chi) non-perturbative remainder!
c21_ex = -(4.0 - np.log(4.0))
rem = I_arr - (I_arr[0] + c21_ex * np.log((D_arr / D_arr[0])**2))
for D_v, rm in zip(D_arr, rem):
    rjb_unexp[np.where(D_arr == D_v)[0][0]]['O_chi_remainder_scaled'] = float(rm)
print("  O(|Delta|^4) remainder (Lam=40, mu_ren=1, units of (16pi^2)^-2):",
      [(float(d), round(float(x), 4)) for d, x in zip(D_arr, rem)])

# ===========================================================================
# PART 3: Full 2D HDL Eliashberg gap & condensation pressure vs mu_I
#         Evaluate on a smooth grid of mu_I^(NPLQCD) in [1.0, 3.4] GeV (mu in [0.5, 1.7] GeV)
# ===========================================================================
print("\n=== PART 3: Full 2D HDL Eliashberg scan over NPLQCD mu_I range ===")
data_lat = bu.load_nplqcd()
# Grid of mu = mu_I^(NPLQCD)/2 in GeV (dense enough for accurate spline derivatives c_s^2!)
mu_grid = np.array([0.50, 0.58, 0.66, 0.75, 0.85, 0.95, 1.00, 1.08, 1.16, 1.25, 1.35, 1.45, 1.57])
# Also extend high-mu points [2.0, 3.0, 5.0, 10.0] to show asymptotic approach to pQCD!
mu_ext = np.concatenate([mu_grid, [2.0, 3.0, 5.0, 10.0]])

# Store model curves for X in [0.5, 1.0, 2.0]
def son_gap_j0(mu, a_s, Nf=2):
    g = np.sqrt(4.0 * np.pi * a_s)
    bt = 512.0 * np.pi**4 * g**(-5) * (2.0 / Nf)**2.5
    return bt * mu * np.exp(-(np.pi**2 + 4.0) / 16.0) * np.exp(-3.0 * np.pi**2 / (2.0 * g))

def fujimoto_rg_1s0(mu, a_s):
    # 2508.19728 Eq. (140): ln(Delta/mu) = -sqrt(3)*pi^2/(sqrt(2)*g) - (pi^2+4)/24 + ln[2*Omega*(1+Omega^-2)^(1/2)*(1 + (4/pi)*Omega^-3)]
    # where Omega = m_D / (2 mu) = sqrt(Nf * g^2 / (8 pi^2)) = g / (2 pi) for Nf=2
    g = np.sqrt(4.0 * np.pi * a_s)
    Om = g / (2.0 * np.pi)
    ln_rat = (-np.sqrt(3.0) * np.pi**2 / (np.sqrt(2.0) * g)
              - (np.pi**2 + 4.0) / 24.0
              + np.log(2.0 * Om * np.sqrt(1.0 + Om**(-2)) * (1.0 + (4.0 / np.pi) * Om**(-3))))
    return mu * np.exp(ln_rat)

# Running alpha_s(Q) ratio helper (capped cleanly at Q_IR = 0.65 GeV, check sensitivity!)
def make_running_fn(mu_GeV, a_s_mu, Q_IR=0.65, Nf_loop=3):
    def rf(p_dimless):
        Q = np.maximum(p_dimless * mu_GeV, Q_IR)
        return f2.alpha_s_exact_rg(Q, Nf=Nf_loop, loops=3) / a_s_mu
    return rf

# Fast precomputed log-table for alpha_s(Q) (Nf=3->5, 3-loop MSbar, Q >= 0.55 GeV avoids Landau pole!)
_lq_tab = np.linspace(np.log(0.55), np.log(80.0), 400)
_as_tab = f2.alpha_s_exact_rg(np.exp(_lq_tab), Nf=3, loops=3)
def alpha_s_fast(Q):
    return np.interp(np.log(np.clip(Q, 0.55, 80.0)), _lq_tab, _as_tab)

# Evaluate ALL models at X = 0.5, 1.0, 2.0 on mu_ext!
models = {}
for mname in ['pQCD_NNLO', 'Son_J0_corr', 'Son_J0_plus_g6', 'RG_1S0_corr',
              'RJB_2610_prescribed', 'RJB_2610_c21_audit',
              'HDL_1D', 'HDL_2D', 'HDL_2D_gapped', 'HDL_2D_gapped_run_065', 'HDL_2D_gapped_run_055']:
    models[mname] = {str(X): dict(P_rat=[], dP_rat=[], D_pole_GeV=[], D0_GeV=[], Z_pole=[], g=[]) for X in [0.5, 1.0, 2.0]}

# RJB 2610.25882 exact reproduction (1-loop Nf=2 coupling, Lambda_QCD = 0.265 GeV, normalized to Table 1 at mu_0 = 7*m_pi!)
b0_rjb = 29.0 / (24.0 * np.pi**2)
Lam_rjb = 0.265
mu0_rjb = 7.0 * bu.MPI_PHYS
D_tab1 = {'0.5': 0.1753, '1.0': 0.1749, '2.0': 0.1746}
for X in [0.5, 1.0, 2.0]:
    sX = str(X)
    g0_sq = 1.0 / (b0_rjb * np.log(2.0 * X * mu0_rjb / Lam_rjb))
    g0 = np.sqrt(g0_sq)
    norm_rjb = D_tab1[sX] / (mu0_rjb * g0**(-5) * np.exp(-3.0 * np.pi**2 / (2.0 * g0)))
    for mv in mu_ext:
        g_rjb_sq = 1.0 / (b0_rjb * np.log(2.0 * X * mv / Lam_rjb))
        g_rjb = np.sqrt(g_rjb_sq)
        D_rjb = norm_rjb * mv * g_rjb**(-5) * np.exp(-3.0 * np.pi**2 / (2.0 * g_rjb))
        Dbar2 = (D_rjb / mv)**2
        gam0 = 1.0 - g_rjb_sq / (2.0 * np.pi**2)
        gam1_pub = 3.0 + 1.64 * g_rjb_sq
        gam1_aud = 3.0 - ((4.0 - np.log(4.0)) / (4.0 * np.pi**2)) * g_rjb_sq
        models['RJB_2610_prescribed'][sX]['P_rat'].append(float(gam0 + gam1_pub * Dbar2))
        models['RJB_2610_prescribed'][sX]['dP_rat'].append(float(gam1_pub * Dbar2))
        models['RJB_2610_prescribed'][sX]['D_pole_GeV'].append(float(D_rjb))
        models['RJB_2610_prescribed'][sX]['D0_GeV'].append(float(D_rjb))
        models['RJB_2610_prescribed'][sX]['Z_pole'].append(1.0)
        models['RJB_2610_prescribed'][sX]['g'].append(float(g_rjb))

        models['RJB_2610_c21_audit'][sX]['P_rat'].append(float(gam0 + gam1_aud * Dbar2))
        models['RJB_2610_c21_audit'][sX]['dP_rat'].append(float(gam1_aud * Dbar2))
        models['RJB_2610_c21_audit'][sX]['D_pole_GeV'].append(float(D_rjb))
        models['RJB_2610_c21_audit'][sX]['D0_GeV'].append(float(D_rjb))
        models['RJB_2610_c21_audit'][sX]['Z_pole'].append(1.0)
        models['RJB_2610_c21_audit'][sX]['g'].append(float(g_rjb))

# Now run NNLO + Son + RG_1S0 + 1D HDL + 2D HDL (+ gapped screening + running alpha_s)!
for X in [0.5, 1.0, 2.0]:
    sX = str(X)
    print(f"--- Scale X = {X} ---")
    for mv in mu_ext:
        P_nnlo, a_s = f2.pqcd_ungapped_ratio(mv, X=X, Nf_loop=3, loops=3)
        g = np.sqrt(4.0 * np.pi * a_s)
        # pQCD_NNLO
        models['pQCD_NNLO'][sX]['P_rat'].append(float(P_nnlo))
        models['pQCD_NNLO'][sX]['dP_rat'].append(0.0)
        models['pQCD_NNLO'][sX]['D_pole_GeV'].append(0.0)
        models['pQCD_NNLO'][sX]['D0_GeV'].append(0.0)
        models['pQCD_NNLO'][sX]['Z_pole'].append(1.0)
        models['pQCD_NNLO'][sX]['g'].append(float(g))

        # Son J=0 (corrected -g/6 vs erroneous +g/6)
        D_s = son_gap_j0(mv, a_s, Nf=2)
        dP_sc = 3.0 * (D_s / mv)**2 * (1.0 - g / 6.0)
        dP_sp = 3.0 * (D_s / mv)**2 * (1.0 + g / 6.0)
        models['Son_J0_corr'][sX]['P_rat'].append(float(P_nnlo + dP_sc))
        models['Son_J0_corr'][sX]['dP_rat'].append(float(dP_sc))
        models['Son_J0_corr'][sX]['D_pole_GeV'].append(float(D_s / (1.0 + g/6.0)))
        models['Son_J0_corr'][sX]['D0_GeV'].append(float(D_s))
        models['Son_J0_corr'][sX]['Z_pole'].append(float(1.0/(1.0 + g/6.0)))
        models['Son_J0_corr'][sX]['g'].append(float(g))

        models['Son_J0_plus_g6'][sX]['P_rat'].append(float(P_nnlo + dP_sp))
        models['Son_J0_plus_g6'][sX]['dP_rat'].append(float(dP_sp))
        models['Son_J0_plus_g6'][sX]['D_pole_GeV'].append(float(D_s))
        models['Son_J0_plus_g6'][sX]['D0_GeV'].append(float(D_s))
        models['Son_J0_plus_g6'][sX]['Z_pole'].append(1.0)
        models['Son_J0_plus_g6'][sX]['g'].append(float(g))

        # Fujimoto RG 1S0
        D_rg = fujimoto_rg_1s0(mv, a_s)
        dP_rg = 3.0 * (D_rg / mv)**2 * (1.0 - g / 6.0)
        models['RG_1S0_corr'][sX]['P_rat'].append(float(P_nnlo + dP_rg))
        models['RG_1S0_corr'][sX]['dP_rat'].append(float(dP_rg))
        models['RG_1S0_corr'][sX]['D_pole_GeV'].append(float(D_rg / (1.0 + g/6.0)))
        models['RG_1S0_corr'][sX]['D0_GeV'].append(float(D_rg))
        models['RG_1S0_corr'][sX]['Z_pole'].append(float(1.0/(1.0 + g/6.0)))
        models['RG_1S0_corr'][sX]['g'].append(float(g))

        # 1D exact HDL
        r1 = e2.solve_1d_hdl(g, N=180, n_u=64, include_Z=True, max_it=800, tol=1e-9)
        dP_1d = float(r1['dP_over_pfree'])
        models['HDL_1D'][sX]['P_rat'].append(float(P_nnlo + dP_1d))
        models['HDL_1D'][sX]['dP_rat'].append(dP_1d)
        models['HDL_1D'][sX]['D_pole_GeV'].append(float(r1['D_pole'] * mv))
        models['HDL_1D'][sX]['D0_GeV'].append(float(r1['D0'] * mv))
        models['HDL_1D'][sX]['Z_pole'].append(float(r1['Z_pole']))
        models['HDL_1D'][sX]['g'].append(float(g))

        # 2D exact HDL (ungapped screening, fixed g(2*X*mu), exact P_L^{0i}, nu_u=48)
        if 2.0 * X * mv < 0.55:
            r2 = dict(D_pole=0.0, D0=0.0, Z_pole=1.0, dP_over_pfree=0.0)
            r2g = r2
        elif g < 1.15:
            r2 = dict(D_pole=r1['D_pole'], D0=r1['D0'], Z_pole=r1['Z_pole'], dP_over_pfree=dP_1d)
            r2g = r2
        else:
            r2 = f2.solve_2d_hdl(g, Nw=36, Nk_half=11, n_u=48, nu_u=48, include_Z=True,
                                 include_antiparticle=True, include_PL0i=True,
                                 Delta_scr_mode='none', tol=1e-8, max_it=200)
            r2g = f2.solve_2d_hdl(g, Nw=36, Nk_half=11, n_u=48, nu_u=48, include_Z=True,
                                  include_antiparticle=True, include_PL0i=True,
                                  Delta_scr_mode='gapped', tol=1e-8, max_it=200)
        dP_2d = float(r2['dP_over_pfree'])
        models['HDL_2D'][sX]['P_rat'].append(float(P_nnlo + dP_2d))
        models['HDL_2D'][sX]['dP_rat'].append(dP_2d)
        models['HDL_2D'][sX]['D_pole_GeV'].append(float(r2['D_pole'] * mv))
        models['HDL_2D'][sX]['D0_GeV'].append(float(r2['D0'] * mv))
        models['HDL_2D'][sX]['Z_pole'].append(float(r2['Z_pole']))
        models['HDL_2D'][sX]['g'].append(float(g))

        # 2D exact HDL + self-consistent gapped quark-loop screening!
        dP_2dg = float(r2g['dP_over_pfree'])
        models['HDL_2D_gapped'][sX]['P_rat'].append(float(P_nnlo + dP_2dg))
        models['HDL_2D_gapped'][sX]['dP_rat'].append(dP_2dg)
        models['HDL_2D_gapped'][sX]['D_pole_GeV'].append(float(r2g['D_pole'] * mv))
        models['HDL_2D_gapped'][sX]['D0_GeV'].append(float(r2g['D0'] * mv))
        models['HDL_2D_gapped'][sX]['Z_pole'].append(float(r2g['Z_pole']))
        models['HDL_2D_gapped'][sX]['g'].append(float(g))

        # 2D exact HDL + gapped screening + momentum-running alpha_s!
        for qir, key in [(0.65, 'HDL_2D_gapped_run_065'), (0.55, 'HDL_2D_gapped_run_055')]:
            if key == 'HDL_2D_gapped_run_055' and X != 1.0:
                models[key][sX] = models['HDL_2D_gapped_run_065'][sX]
                continue
            if 2.0 * X * mv < 0.55:
                r2r = r2g
            elif g < 1.15:
                r2r = r2g
            else:
                def rf_scale(p_dim, mv_=mv, a_s_=a_s, X_=X, qir_=qir):
                    Q = np.maximum(2.0 * X_ * p_dim * mv_, qir_)
                    return alpha_s_fast(Q) / a_s_
                r2r = f2.solve_2d_hdl(g, Nw=36, Nk_half=11, n_u=48, nu_u=48, include_Z=True,
                                      include_antiparticle=True, include_PL0i=True,
                                      Delta_scr_mode='gapped', running_fn=rf_scale, tol=1e-7, max_it=180)
            dP_2dr = float(r2r['dP_over_pfree'])
            models[key][sX]['P_rat'].append(float(P_nnlo + dP_2dr))
            models[key][sX]['dP_rat'].append(dP_2dr)
            models[key][sX]['D_pole_GeV'].append(float(r2r['D_pole'] * mv))
            models[key][sX]['D0_GeV'].append(float(r2r['D0'] * mv))
            models[key][sX]['Z_pole'].append(float(r2r['Z_pole']))
            models[key][sX]['g'].append(float(g))

        if mv in (0.75, 1.00, 1.25, 1.57, 3.0):
            print(f"  mu={mv:.2f} (muI={2*mv:.2f}, g={g:.3f}): NNLO={P_nnlo:.3f} | "
                  f"2D: Dp={r2['D_pole']*mv*1e3:.1f}MeV dP={dP_2d:.4f} | "
                  f"2Dg: Dp={r2g['D_pole']*mv*1e3:.1f}MeV dP={dP_2dg:.4f} | "
                  f"2Dgr065: dP={models['HDL_2D_gapped_run_065'][sX]['dP_rat'][-1]:.4f} | "
                  f"Son(-g/6): D*={D_s*1e3:.1f}MeV dP={dP_sc:.4f}")

# Compute c_s^2 and eps/eps_SB along mu_ext for each model and scale X
for mname, dX in models.items():
    for sX, dd in dX.items():
        Pr = np.array(dd['P_rat'])
        dd['cs2'] = bu.theory_cs2_from_P(mu_ext, Pr).tolist()
        dd['eps_rat'] = bu.theory_eps_rat_from_P(mu_ext, Pr).tolist()

out['mu_ext_GeV'] = mu_ext.tolist()
out['models'] = models

# ===========================================================================
# PART 4: Full 2000-bootstrap chi^2 & mu_{I,min} comparison vs NPLQCD!
# ===========================================================================
print("\n=== PART 4: Bootstrap chi^2 & mu_{I,min} vs NPLQCD publish_data.h5 ===")
mu_I_lat = data_lat['mu_I']
mu_cuts = [1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0]
chi2_table = {}
for mname in ['pQCD_NNLO', 'Son_J0_corr', 'Son_J0_plus_g6', 'RG_1S0_corr',
              'RJB_2610_prescribed', 'RJB_2610_c21_audit',
              'HDL_1D', 'HDL_2D', 'HDL_2D_gapped', 'HDL_2D_gapped_run_065']:
    chi2_table[mname] = {}
    # Interpolate central (X=1.0) and band (X=0.5, 2.0) onto mu_I_lat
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
        # P/P_SB central
        res_P = bu.correlated_chi2(mu_I_lat[mask], data_lat['P_rat'][mask], Pr_c[mask])
        res_cs = bu.correlated_chi2(mu_I_lat[mask], data_lat['cs2'][mask], cs_c[mask])
        res_ep = bu.correlated_chi2(mu_I_lat[mask], data_lat['eps_rat'][mask], ep_c[mask])
        # Band tension: distance from [Pr_lo, Pr_hi] normalized by lattice 1-sigma!
        mean_lat = np.mean(data_lat['P_rat'][mask], axis=1)
        std_lat = np.std(data_lat['P_rat'][mask], axis=1, ddof=1)
        dist_band = np.maximum(0.0, np.maximum(Pr_lo[mask] - mean_lat, mean_lat - Pr_hi[mask])) / std_lat
        rows.append(dict(
            mu_I_min=mc, mu_min=0.5*mc,
            P_rms_pull=res_P['rms_pull'], P_max_pull=res_P['max_pull'],
            P_signed_pull=res_P['signed_mean_pull'],
            P_chi2_svd_dof=res_P['chi2_svd_per_dof'], P_dof_svd=res_P['dof_svd'],
            P_band_rms_pull=float(np.sqrt(np.mean(dist_band**2))),
            P_band_max_pull=float(np.max(dist_band)),
            cs2_rms_pull=res_cs['rms_pull'], cs2_signed_pull=res_cs['signed_mean_pull'],
            eps_rms_pull=res_ep['rms_pull'],
        ))
    chi2_table[mname] = rows
    # Find lowest mu_I_min with P_rms_pull <= 1.0 and P_band_rms_pull <= 1.0
    m1 = next((r['mu_I_min'] for r in rows if r['P_rms_pull'] <= 1.0), '>3.0')
    m15 = next((r['mu_I_min'] for r in rows if r['P_rms_pull'] <= 1.5), '>3.0')
    mb1 = next((r['mu_I_min'] for r in rows if r['P_band_rms_pull'] <= 1.0), '>3.0')
    print(f"  {mname:22s}: muI_min(X=1, rms<=1)={str(m1):>4s}, (rms<=1.5)={str(m15):>4s}, (band rms<=1)={str(mb1):>4s} | at 2.0 GeV: pull={rows[4]['P_signed_pull']:+.2f}, cs2_pull={rows[4]['cs2_signed_pull']:+.2f} | at 2.6 GeV: pull={rows[7]['P_signed_pull']:+.2f}")
out['chi2_table'] = chi2_table

# ===========================================================================
# PART 5: Full convergence table for 2D HDL (at g = 2.0, both none & gapped)
# ===========================================================================
print("\n=== PART 5: Convergence, P_L^{0i}, and UV-cutoff tables (g = 2.0) ===")
conv_2d = []
for Nw, Nk_h, nu, nuu in [(24, 8, 32, 32), (36, 11, 48, 48), (48, 15, 64, 64), (60, 19, 80, 64)]:
    rc = f2.solve_2d_hdl(2.0, Nw=Nw, Nk_half=Nk_h, n_u=nu, nu_u=nuu, include_Z=True,
                         include_antiparticle=True, include_PL0i=True, Delta_scr_mode='none', tol=1e-9, max_it=250)
    conv_2d.append(dict(
        Nw=Nw, Nk=2*Nk_h+3, nu=nu, nu_u=nuu,
        D0=float(rc['D0']), D_pole=float(rc['D_pole']), Z_pole=float(rc['Z_pole']),
        dP_over_pfree=float(rc['dP_over_pfree']), dP_over_bcs_D0=float(rc['dP_over_bcs_D0']),
        dP_over_bcs_Dp=float(rc['dP_over_bcs_Dp']),
        it=rc['it'], errD=float(rc['errD']),
    ))
    print(f"  (Nw={Nw}, Nk={2*Nk_h+3}, nu={nu}, nu_u={nuu}): D0={rc['D0']:.6f}, Dp={rc['D_pole']:.6f}, Z={rc['Z_pole']:.5f}, dP/pF={rc['dP_over_pfree']:.6f}, dP/BCS={rc['dP_over_bcs_D0']:.4f}")
out['convergence_2d_g2'] = conv_2d

ablation_2d = []
for label, kw in [
    ('no_PL0i_nuu28', dict(include_PL0i=False, nu_u=28, k_max=3.0, w_max=6.0, Nw=36, Nk_half=11)),
    ('no_PL0i_nuu48', dict(include_PL0i=False, nu_u=48, k_max=3.0, w_max=6.0, Nw=36, Nk_half=11)),
    ('PL0i_nuu48_k3_w6', dict(include_PL0i=True, nu_u=48, k_max=3.0, w_max=6.0, Nw=36, Nk_half=11)),
    ('PL0i_nuu64_k3_w6', dict(include_PL0i=True, nu_u=64, k_max=3.0, w_max=6.0, Nw=36, Nk_half=11)),
    ('PL0i_nuu48_k6_w6', dict(include_PL0i=True, nu_u=48, k_max=6.0, w_max=6.0, Nw=36, Nk_half=11)),
    ('PL0i_nuu48_k10_w6', dict(include_PL0i=True, nu_u=48, k_max=10.0, w_max=6.0, Nw=36, Nk_half=11)),
    ('PL0i_nuu48_k3_w12', dict(include_PL0i=True, nu_u=48, k_max=3.0, w_max=12.0, Nw=36, Nk_half=11)),
    ('PL0i_nuu48_k6_w12', dict(include_PL0i=True, nu_u=48, k_max=6.0, w_max=12.0, Nw=40, Nk_half=15)),
    ('PL0i_nuu48_k10_w20', dict(include_PL0i=True, nu_u=48, k_max=10.0, w_max=20.0, Nw=44, Nk_half=18)),
    ('no_PL0i_k6_w12', dict(include_PL0i=False, nu_u=48, k_max=6.0, w_max=12.0, Nw=40, Nk_half=15)),
]:
    ra = f2.solve_2d_hdl(2.0, n_u=48, include_Z=True, include_antiparticle=True, Delta_scr_mode='none', tol=1e-9, max_it=250, **kw)
    ablation_2d.append(dict(
        label=label, **kw,
        D0=float(ra['D0']), D_pole=float(ra['D_pole']), Z_pole=float(ra['Z_pole']),
        dP_over_pfree=float(ra['dP_over_pfree']), dP_over_bcs_D0=float(ra['dP_over_bcs_D0']),
        dP_over_bcs_Dp=float(ra['dP_over_bcs_Dp']),
    ))
    print(f"  {label:20s}: D0={ra['D0']:.6f}, Dp={ra['D_pole']:.6f}, Z={ra['Z_pole']:.5f}, dP/pF={ra['dP_over_pfree']:.6f}, dP/BCS(D0)={ra['dP_over_bcs_D0']:.4f}")
out['ablation_pl0i_and_cutoff_g2'] = ablation_2d

# Also save compact lattice summary for plotting/checking
lat_summary = []
for target in np.linspace(1.0, 3.14, 22):
    i = int(np.argmin(np.abs(mu_I_lat - target)))
    lat_summary.append(dict(
        mu_I=float(mu_I_lat[i]), mu=float(0.5*mu_I_lat[i]),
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
