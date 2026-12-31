#!/usr/bin/env python3
"""
Parsimonious Eulerian-only bivariate multifractal models for PC-006737.
Fits 6 parametric models (+ 0-param SL94 + 1D Burgers vortex filament!) STRICTLY
to published Eulerian longitudinal, transverse, and mixed structure-function
and velocity-gradient scaling exponents (arXiv:2601.12528, arXiv:2002.11900).
NO Lagrangian and NO acceleration data are ever used in fitting!

Outputs:
- outputs/model_results.json  (all models, bootstrap CIs, convergence, ablations, finite-Rl, LC)
- outputs/model_comparison.csv
- outputs/bootstrap_summary.csv
- outputs/grid_convergence.csv
- outputs/local_convective.csv
"""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from scipy.optimize import least_squares, brentq

HERE = Path(__file__).parent
DATA = json.loads((HERE / 'data' / 'dns_benchmarks.json').read_text())

EUL_LONG = [tuple(x) for x in DATA['eulerian_calibration']['zeta_long']['points_p_val_err']]
EUL_TRAN = [tuple(x) for x in DATA['eulerian_calibration']['zeta_tran']['points_p_val_err']]
EUL_MIXED = [tuple(x) for x in DATA['eulerian_calibration']['zeta_mixed']['points_p1_p2_val_err']]
EUL_ALL_SF = [(p, 0.0, z, e) for p, z, e in EUL_LONG] + [(0.0, p, z, e) for p, z, e in EUL_TRAN] + EUL_MIXED
EUL_GL = [tuple(x) for x in DATA['eulerian_calibration']['xi_long_fit']]
EUL_GT = [tuple(x) for x in DATA['eulerian_calibration']['xi_tran_fit']]

# Out-of-sample benchmarks (ONLY for scoring / comparison!)
LAG_BS23 = {int(k): v for k, v in DATA['out_of_sample_benchmarks']['lagrangian_2307']['current_dns'].items()}
LAG_SAW15 = {int(k): v for k, v in DATA['out_of_sample_benchmarks']['lagrangian_2307']['sawford_2015'].items()}
LAG_MOR04 = {int(k): v for k, v in DATA['out_of_sample_benchmarks']['lagrangian_2307']['mordant_2004'].items()}
LAG_XU06 = {int(k): v for k, v in DATA['out_of_sample_benchmarks']['lagrangian_2307']['xu_2006'].items()}
ADJ_BLK = DATA['eulerian_calibration']['adjusted_widened_sensitivity']
EUL_ADJ_SF = (
    [(p, 0.0, z, e) for p, z, e in ADJ_BLK['zeta_long']]
    + [(0.0, p, z, e) for p, z, e in ADJ_BLK['zeta_tran']]
    + [tuple(x) for x in ADJ_BLK['zeta_mixed']]
)
ACC_TAB1 = DATA['out_of_sample_benchmarks']['acceleration_2202']['table1_dns']
DIFF_EPS_DNS = {int(k): v for k, v in DATA['out_of_sample_benchmarks']['acceleration_2202']['fig3b_diff_eps_ge240'].items()}
DIFF_OMG_DNS = {int(k): v for k, v in DATA['out_of_sample_benchmarks']['acceleration_2202']['fig3b_diff_omg_ge240'].items()}
ALAC_AC2 = DATA['out_of_sample_benchmarks']['local_convective_2210']['aC2_over_aK2']
ALAC_AL2 = DATA['out_of_sample_benchmarks']['local_convective_2210']['aL2_over_aK2']
A0_PTS = DATA['out_of_sample_benchmarks']['acceleration_2202']['a0_vs_Rlambda']
C4_PTS = DATA['out_of_sample_benchmarks']['acceleration_2202']['C4_vs_Rlambda']
HCHI_PTS = DATA['out_of_sample_benchmarks']['acceleration_2202']['H_chi_vs_Rlambda']

# ==============================================================================
# Exact Dinkelbach Evaluator from zeta(p1, p2)
# ==============================================================================
def eval_from_zeta(zfn, sf_data=EUL_ALL_SF, gl_data=EUL_GL, gt_data=EUL_GT):
    def z(p1, p2):
        return float(zfn(p1, p2))

    def xi(n1, n2):
        n = n1 + n2
        p1 = brentq(lambda x: z(x, float(n2)) + x + n2 - 2.0*n, 0.0, 3.0*n + 6.0, xtol=1e-12)
        return 2.0*(p1 + n2) - 3.0*n

    def acc_A(p):
        chi = brentq(lambda x: z(x, 2.0*p) + x - p, 0.0, p + 6.0, xtol=1e-12)
        return 2.0*chi - 0.5*p

    def acc_B(p):
        chi = brentq(lambda x: z(0.0, 2.0*p + x) + x - p, 0.0, p + 6.0, xtol=1e-12)
        return 2.0*chi - 0.5*p

    def acc_uv(p):
        chi = brentq(lambda x: z(x + p, float(p)) + x - p, 0.0, p + 6.0, xtol=1e-12)
        return 2.0*chi - 0.5*p

    def acc_omg(p):
        R = brentq(lambda x: z(x, 1.5*p) + x - 1.5*p, 0.0, 2.0*p + 6.0, xtol=1e-12)
        return 2.0*R - 1.5*p

    def acc_eps(p):
        chi = brentq(lambda x: z(x + 2.0*p, 0.0) + x - p, 0.0, p + 6.0, xtol=1e-12)
        return 2.0*chi - 0.5*p

    def lag_vv(p):
        return brentq(lambda e: z(0.0, p + e) - e, 0.0, 6.0, xtol=1e-12)

    def lag_vu(p):
        return brentq(lambda e: z(e, float(p)) - e, 0.0, 6.0, xtol=1e-12)

    def lag_uu(p):
        return brentq(lambda e: z(p + e, 0.0) - e, 0.0, 6.0, xtol=1e-12)

    out = {
        'xi_L': {str(n): xi(n, 0) for n in [3, 4, 6, 8]},
        'xi_T': {str(n): xi(0, n) for n in [2, 4, 6, 8]},
        'acc_A': {str(p): acc_A(p) for p in [1, 2, 3, 4, 5, 6, 8]},
        'acc_B': {str(p): acc_B(p) for p in [1, 2, 3, 4, 5, 6, 8]},
        'acc_uv': {str(p): acc_uv(p) for p in [2, 4, 6, 8]},
        'acc_omg': {str(p): acc_omg(p) for p in [1, 2, 3, 4, 5, 6, 8]},
        'acc_eps': {str(p): acc_eps(p) for p in [1, 2, 3, 4, 5, 6, 8]},
        'acc_C': {str(p): 0.5*p + xi(0, p) for p in [2, 4, 6, 8]},
        'lag_vv': {str(p): lag_vv(p) for p in range(1, 11)},
        'lag_vu': {str(p): lag_vu(p) for p in range(1, 11)},
        'lag_uu': {str(p): lag_uu(p) for p in range(1, 11)},
    }
    out['F4_acc_A'] = out['acc_A']['4'] - 2.0*out['acc_A']['2']
    out['F6_acc_A'] = out['acc_A']['6'] - 3.0*out['acc_A']['2']
    out['cancel_deficit_A'] = {str(p): out['acc_A'][str(p)] - out['acc_C'][str(p)] for p in [2, 4, 6, 8]}
    out['diff_eps_A'] = {str(p): out['acc_A'][str(p)] - out['acc_eps'][str(p)] for p in [1, 2, 3, 4, 5, 6]}
    out['diff_omg_A'] = {str(p): out['acc_A'][str(p)] - out['acc_omg'][str(p)] for p in [1, 2, 3, 4, 5, 6]}
    z2vv = out['lag_vv']['2']
    z2vu = out['lag_vu']['2']
    out['lag_vv_norm'] = {str(p): out['lag_vv'][str(p)] / z2vv for p in range(1, 11)}
    out['lag_vu_norm'] = {str(p): out['lag_vu'][str(p)] / z2vu for p in range(1, 11)}
    out['sf_rms'] = float(np.sqrt(np.mean([(z(p1, p2) - zv)**2 for p1, p2, zv, _ in sf_data])))
    out['grad_rms'] = float(np.sqrt(np.mean(
        [(xi(n, 0) - x)**2 for n, x, _ in gl_data] + [(xi(0, n) - x)**2 for n, x, _ in gt_data]
    )))
    # Out-of-sample errors vs DNS / experimental benchmarks
    out['lag_vv_rms_bs23'] = float(np.sqrt(np.mean([(out['lag_vv_norm'][str(p)] - LAG_BS23[p][0])**2 for p in range(1, 11)])))
    out['lag_vv_rms_saw15'] = float(np.sqrt(np.mean([(out['lag_vv_norm'][str(p)] - LAG_SAW15[p][0])**2 for p in range(4, 11)])))
    out['lag_vv_rms_mor04'] = float(np.sqrt(np.mean([(out['lag_vv_norm'][str(p)] - LAG_MOR04[p][0])**2 for p in range(4, 11)])))
    out['lag_vv_rms_xu06'] = float(np.sqrt(np.mean([(out['lag_vv_norm'][str(p)] - LAG_XU06[p][0])**2 for p in range(4, 11)])))
    out['lag_vu_rms_saw15'] = float(np.sqrt(np.mean([(out['lag_vu_norm'][str(p)] - LAG_SAW15[p][0])**2 for p in range(4, 11)])))
    out['acc_err_A_p46'] = float(np.sqrt(0.5*((out['acc_A']['4']-1.60)**2 + (out['acc_A']['6']-3.95)**2)))
    out['acc_err_B_p46'] = float(np.sqrt(0.5*((out['acc_B']['4']-1.60)**2 + (out['acc_B']['6']-3.95)**2)))
    out['acc_err_omg_p46'] = float(np.sqrt(0.5*((out['acc_omg']['4']-1.60)**2 + (out['acc_omg']['6']-3.95)**2)))
    out['acc_err_eps_p46'] = float(np.sqrt(0.5*((out['acc_eps']['4']-1.60)**2 + (out['acc_eps']['6']-3.95)**2)))
    # Hill C_4 consistency (MF prediction for beta_{4,0} and beta_{0,4})
    z40 = z(4.0, 0.0); z04 = z(0.0, 4.0)
    out['beta_MF_40'] = 0.5*(4.0 - 3.0*z40)
    out['beta_MF_04'] = 0.5*(4.0 - 3.0*z04)
    out['zeta_2_Hill_MF'] = (2*float(out['xi_L']['4']) - float(out['xi_L']['4'])*z40 + 2*out['beta_MF_40']) / (4.0 - z40)
    return out

# ==============================================================================
# Model Families (ALL strictly concave and admissible with h1, h2 >= 0!)
# ==============================================================================
def make_M0_sl94_1dfil(params=None):
    # 0 free parameters: classic SL94 (h*=1/9, gamma=2/3) + 1D vortex filament (h1=1/9, h2=0, D=1)
    def z(p1, p2):
        pe = p1 + p2
        zb = pe/9.0 + 2.0*(1.0 - (2.0/3.0)**(pe/3.0))
        zf = 2.0 + p1/9.0
        return min(zb, zf)
    return z

def make_M0b_sl94_1dfil_ridge(params):
    # 1 free parameter (s_f): width of axial H\"older distribution on the 1D vortex filament ridge (h2=0, D<=1)
    (s_f,) = params
    def z(p1, p2):
        pe = p1 + p2
        zb = pe/9.0 + 2.0*(1.0 - (2.0/3.0)**(pe/3.0))
        h1b = max(0.0, 1.0/9.0 - s_f*s_f*p1)
        zf = 2.0 + p1*h1b + 0.5*((h1b - 1.0/9.0)/s_f)**2
        return min(zb, zf)
    return z

def make_M1_bln(params):
    # 5 free params: Truncated Bivariate Log-Normal on h1>=0, h2>=0 (exact analytic quadratic Legendre!)
    h01, h02, s1, s2, rho = params
    det = 1.0 - rho*rho
    inv11 = 1.0 / (s1*s1*det)
    inv22 = 1.0 / (s2*s2*det)
    inv12 = -rho / (s1*s2*det)
    def z(p1, p2):
        best = 0.5*(inv11*h01*h01 + 2.0*inv12*h01*h02 + inv22*h02*h02)  # (0, 0)
        h1i = h01 - s1*s1*p1 - rho*s1*s2*p2
        h2i = h02 - rho*s1*s2*p1 - s2*s2*p2
        if h1i >= 0.0 and h2i >= 0.0:
            val = p1*h01 + p2*h02 - 0.5*(s1*s1*p1*p1 + 2.0*rho*s1*s2*p1*p2 + s2*s2*p2*p2)
            if val < best:
                best = val
        h1b = h01 + (inv12*h02 - p1) / inv11
        if h1b >= 0.0:
            d1 = h1b - h01
            val = p1*h1b + 0.5*(inv11*d1*d1 - 2.0*inv12*d1*h02 + inv22*h02*h02)
            if val < best:
                best = val
        h2b = h02 + (inv12*h01 - p2) / inv22
        if h2b >= 0.0:
            d2 = h2b - h02
            val = p2*h2b + 0.5*(inv11*h01*h01 - 2.0*inv12*h01*d2 + inv22*d2*d2)
            if val < best:
                best = val
        return best
    return z

def D_M1_bln(params, HH1, HH2):
    h01, h02, s1, s2, rho = params
    det = 1.0 - rho*rho
    u1 = (HH1 - h01)/s1; u2 = (HH2 - h02)/s2
    return 3.0 - 0.5/det*(u1*u1 - 2.0*rho*u1*u2 + u2*u2)

def make_M2_bsl(params):
    # 6 params: Bivariate Compound Log-Poisson (exact concavity, a2=0 transverse saturation)
    a1, c0, g0, c1, g1, c2 = params
    def z(p1, p2):
        return a1*p1 + c0*(1.0 - g0**(p1 + p2)) + c1*(1.0 - g1**p1) + c2*(1.0 - g0**p2)
    return z

def make_M3_bp2(params):
    # 3 params: Minimal 2-state joint binary cascade (bulk + transverse filament state h2=0)
    h0, w1, h11 = params
    def z(p1, p2):
        w0 = 1.0 - w1
        a0 = -(p1 + p2)*h0*np.log(2.0) + np.log(w0)
        a1 = -p1*h11*np.log(2.0) + np.log(w1)
        mx = max(a0, a1)
        return -(mx + np.log(np.exp(a0 - mx) + np.exp(a1 - mx))) / np.log(2.0)
    return z

def make_M3b_bp3(params):
    # 6 params: 3-state joint binary cascade (bulk + filament h2=0 + isotropic core)
    h10, h20, w1, h11, w2, h12 = params
    def z(p1, p2):
        w0 = 1.0 - w1 - w2
        if w0 <= 1e-6:
            return 100.0
        a0 = -(p1*h10 + p2*h20)*np.log(2.0) + np.log(w0)
        a1 = -p1*h11*np.log(2.0) + np.log(w1)
        a2 = -(p1 + p2)*h12*np.log(2.0) + np.log(w2)
        mx = max(a0, a1, a2)
        return -(mx + np.log(np.exp(a0 - mx) + np.exp(a1 - mx) + np.exp(a2 - mx))) / np.log(2.0)
    return z

def make_M4_bsy_fil(params):
    # 5 params: Bivariate SY2021-type isotropic bulk + transverse vortex-filament ridge (h2=0)
    zL, bL, zT, h1f, s_f = params
    def z(p1, p2):
        pe = p1 + p2
        zb = zL*pe / (pe + bL)
        h1b = max(0.0, h1f - s_f*s_f*p1)
        zf = p1*h1b + 0.5*((h1b - h1f)/s_f)**2 + zT
        return min(zb, zf)
    return z

def D_M4_bsy_fil(params, HH1, HH2):
    zL, bL, zT, h1f, s_f = params
    # Bulk: isotropic h1=h2=h with SY2021 spectrum D_SY(h) = 3 - zL - bL*h + 2*sqrt(zL*bL*h)
    D_bulk = np.where(np.abs(HH1 - HH2) <= 1e-12,
                      3.0 - zL - bL*HH1 + 2.0*np.sqrt(np.maximum(zL*bL*HH1, 0.0)), -50.0)
    D_fil = np.where(HH2 == 0.0, 3.0 - zT - 0.5*((HH1 - h1f)/s_f)**2, -50.0)
    return np.maximum(D_bulk, D_fil)

def make_M5_sl_fil(params):
    # 5 params: 4/5-exact SL-like isotropic bulk + transverse filament ridge (h2=0)
    zT, h1f, s_f, a_sl, g_sl = params
    def z(p1, p2):
        C = (1.0 - 3.0*a_sl) / (1.0 - g_sl)
        pe = p1 + p2
        zb = a_sl*pe + C*(1.0 - g_sl**(pe/3.0))
        h1b = max(0.0, h1f - s_f*s_f*p1)
        zf = p1*h1b + 0.5*((h1b - h1f)/s_f)**2 + zT
        return min(zb, zf)
    return z

MODEL_SPECS = [
    ('M0_SL94_1DFil_0p',  make_M0_sl94_1dfil,        None, None, None),
    ('M0b_SL94_1DFil_1p', make_M0b_sl94_1dfil_ridge, [0.08], ([0.01], [0.40])),
    ('M1_BLN_5p',         make_M1_bln,               [0.37, 0.38, 0.16, 0.18, 0.88], ([0.30,0.30,0.05,0.05,-0.95], [0.50,0.50,0.35,0.35,0.97])),
    ('M2_BSL_6p',         make_M2_bsl,               [0.04, 2.7, 0.88, 0.2, 0.90, 0.6], ([0.0,0.0,0.4,0.0,0.4,0.0], [0.2,8.0,0.98,12.0,0.98,4.0])),
    ('M3_BP2_3p',         make_M3_bp2,               [0.43, 0.16, 0.02], ([0.30,0.01,0.0], [0.70,0.49,0.40])),
    ('M3b_BP3_6p',        make_M3b_bp3,              [0.50, 0.53, 0.15, 0.03, 0.31, 0.30], ([0.30,0.30,0.01,0.0,0.01,0.0], [0.65,0.65,0.49,0.40,0.49,0.35])),
    ('M4_BSY_Fil_5p',     make_M4_bsy_fil,           [6.5, 16.0, 2.06, 0.12, 0.10], ([4.0,8.0,1.8,0.0,0.02], [12.0,35.0,2.5,0.35,0.40])),
    ('M5_SL_Fil_5p',      make_M5_sl_fil,            [2.04, 0.11, 0.09, 0.0, 0.75], ([1.8,0.0,0.02,0.0,0.3], [2.5,0.35,0.40,0.22,0.85])),
]

def fit_model(make_z, x0, bounds, sf_data=EUL_ALL_SF, gl_data=EUL_GL, gt_data=EUL_GT, use_grad=True):
    if x0 is None:
        return [], eval_from_zeta(make_z(), sf_data, gl_data, gt_data), 0.0, 0
    def resid(params):
        zfn = make_z(params)
        r = [(zfn(p1, p2) - z) / e for p1, p2, z, e in sf_data]
        if use_grad:
            for n, xv, e in gl_data:
                p1 = brentq(lambda x: zfn(x, 0.0) + x - 2.0*n, 0.0, 3.0*n + 6.0)
                r.append(((2.0*p1 - 3.0*n) - xv) / e)
            for n, xv, e in gt_data:
                p1 = brentq(lambda x: zfn(x, float(n)) + x + n - 2.0*n, 0.0, 3.0*n + 6.0)
                r.append(((2.0*(p1 + n) - 3.0*n) - xv) / e)
        return np.array(r)
    res = least_squares(resid, x0, bounds=bounds, max_nfev=800)
    ev = eval_from_zeta(make_z(res.x), sf_data, gl_data, gt_data)
    chi2 = float(np.sum(res.fun**2))
    dof = max(1, len(res.fun) - len(res.x))
    return res.x.tolist(), ev, chi2 / dof, len(res.x)

def main():
    results = {'models': {}, 'convergence': [], 'bootstrap': {}, 'ablations': {}, 'finite_Rl': {}, 'local_convective': {}, 'hill_audit': {}}

    # --- 1. Fit all 8 model specifications strictly to Eulerian data ---
    print("=== 1. Eulerian-Only Bivariate Multifractal Models ===")
    csv_rows = []
    fitted_params = {}
    for spec in MODEL_SPECS:
        name, make_z, x0, bnd = spec[0], spec[1], spec[2], spec[3]
        params, ev, chi2_red, k = fit_model(make_z, x0, bnd)
        fitted_params[name] = params
        results['models'][name] = {'k': k, 'params': params, 'chi2_red': chi2_red, 'eval': ev}
        print(f"  {name:18s}: k={k} chi2/dof={chi2_red:5.2f} SF={ev['sf_rms']:.4f} Gr={ev['grad_rms']:.4f} | "
              f"A=({ev['acc_A']['2']:.3f}, {ev['acc_A']['4']:.3f}, {ev['acc_A']['6']:.3f}, {ev['acc_A']['8']:.3f}) | "
              f"B=({ev['acc_B']['4']:.3f}, {ev['acc_B']['6']:.3f}) | "
              f"Lvv(8,10)=({ev['lag_vv_norm']['8']:.3f}, {ev['lag_vv_norm']['10']:.3f}) | "
              f"Lvu(10)={ev['lag_vu_norm']['10']:.3f}")
        csv_rows.append([
            name, k, round(chi2_red, 3), round(ev['sf_rms'], 4), round(ev['grad_rms'], 4),
            round(ev['acc_A']['2'], 4), round(ev['acc_A']['4'], 4), round(ev['acc_A']['6'], 4), round(ev['acc_A']['8'], 4),
            round(ev['F4_acc_A'], 4), round(ev['F6_acc_A'], 4),
            round(ev['acc_B']['4'], 4), round(ev['acc_B']['6'], 4),
            round(ev['acc_omg']['4'], 4), round(ev['acc_omg']['6'], 4),
            round(ev['acc_eps']['4'], 4), round(ev['acc_eps']['6'], 4),
            round(ev['acc_C']['2'], 4), round(ev['acc_C']['4'], 4), round(ev['acc_C']['6'], 4), round(ev['acc_C']['8'], 4),
            round(ev['lag_vv']['2'], 4), round(ev['lag_vv_norm']['4'], 4), round(ev['lag_vv_norm']['6'], 4),
            round(ev['lag_vv_norm']['8'], 4), round(ev['lag_vv_norm']['10'], 4),
            round(ev['lag_vu_norm']['10'], 4), round(ev['xi_L']['3'], 4),
            round(ev['lag_vv_rms_bs23'], 4), round(ev['lag_vv_rms_saw15'], 4),
            round(ev['lag_vv_rms_mor04'], 4), round(ev['lag_vv_rms_xu06'], 4),
        ])

    # --- 1b. Exact M0 bulk-vs-filament crossover p_c for Candidate A ---
    def m0_bulk_A(p_val):
        def zb(p1, p2):
            pe = p1 + p2
            return pe/9.0 + 2.0*(1.0 - (2.0/3.0)**(pe/3.0))
        chi = brentq(lambda x: zb(x, 2.0*p_val) + x - p_val, 0.0, p_val + 5.0, xtol=1e-12)
        return 2.0*chi - 0.5*p_val
    p_c_m0 = float(brentq(lambda pv: m0_bulk_A(pv) - (1.3*pv - 3.6), 2.0, 4.0, xtol=1e-12))
    results['models']['M0_SL94_1DFil_0p']['crossover_check'] = {
        'p_c': round(p_c_m0, 4),
        'p3_bulk': round(m0_bulk_A(3.0), 4),
        'p3_filament': round(1.3*3.0 - 3.6, 4),
    }
    print(f"  M0 bulk/filament crossover: p_c={p_c_m0:.4f} (at p=3: bulk={m0_bulk_A(3.0):.4f} vs fil={1.3*3.0-3.6:.4f})")

    # --- 2. Grid convergence check vs exact Dinkelbach root-finding (N_h = 81, 161, 321, 641) ---
    print("\n=== 2. Numerical Convergence: Discrete (h1, h2) Grid vs Exact Dinkelbach ===")
    p_m1 = fitted_params['M1_BLN_5p']
    ex_m1 = results['models']['M1_BLN_5p']['eval']
    p_m4 = fitted_params['M4_BSY_Fil_5p']
    ex_m4 = results['models']['M4_BSY_Fil_5p']['eval']
    for Nh in [81, 161, 321, 641]:
        h = np.linspace(0.0, 0.85, Nh)
        HH1, HH2 = np.meshgrid(h, h, indexing='ij')
        # M1 BLN
        D1 = D_M1_bln(p_m1, HH1, HH2)
        h1v, h2v, Dv = HH1.ravel(), HH2.ravel(), D1.ravel()
        def g_accA(p):
            return float(2.0*np.max((p*(1.0 - 2.0*h2v) - 3.0 + Dv)/(1.0 + h1v)) - 0.5*p)
        def g_lagvv(p):
            return float(np.min((p*h2v + 3.0 - Dv)/(1.0 - h2v)))
        a2, a4, a6, a8 = g_accA(2), g_accA(4), g_accA(6), g_accA(8)
        lv10 = g_lagvv(10)
        err_m1 = max(abs(a2-ex_m1['acc_A']['2']), abs(a4-ex_m1['acc_A']['4']),
                     abs(a6-ex_m1['acc_A']['6']), abs(a8-ex_m1['acc_A']['8']), abs(lv10-ex_m1['lag_vv']['10']))
        # M4 BSY+Fil (include exact diagonal h1=h2 and ridge h2=0!)
        D4 = D_M4_bsy_fil(p_m4, HH1, HH2)
        m4_ok = D4 > -40.0
        h14, h24, Dv4 = HH1[m4_ok], HH2[m4_ok], D4[m4_ok]
        a4_m4 = float(2.0*np.max((4*(1.0 - 2.0*h24) - 3.0 + Dv4)/(1.0 + h14)) - 2.0)
        a6_m4 = float(2.0*np.max((6*(1.0 - 2.0*h24) - 3.0 + Dv4)/(1.0 + h14)) - 3.0)
        err_m4 = max(abs(a4_m4 - ex_m4['acc_A']['4']), abs(a6_m4 - ex_m4['acc_A']['6']))
        row = {'N_h': Nh, 'dh': round(float(h[1]-h[0]), 6),
               'M1_a2': round(a2, 5), 'M1_a4': round(a4, 5), 'M1_a6': round(a6, 5), 'M1_a8': round(a8, 5),
               'M1_lag10': round(lv10, 5), 'M1_max_err': float(err_m1),
               'M4_a4': round(a4_m4, 5), 'M4_a6': round(a6_m4, 5), 'M4_max_err': float(err_m4)}
        results['convergence'].append(row)
        print(f"  N_h={Nh:3d} (dh={h[1]-h[0]:.5f}): M1 max|grid-exact|={err_m1:.2e}, M4 max|grid-exact|={err_m4:.2e}")

    # --- 3. Parametric Monte Carlo Bootstrap Uncertainty Propagation (B=200) ---
    print("\n=== 3. Bootstrap Uncertainty Propagation (B=200 Eulerian Resamples) ===")
    rng = np.random.default_rng(20260673)
    B = 200
    boot_rows = []
    for mname, make_z, x_opt, bnd in [
        ('M1_BLN_5p',     make_M1_bln,     fitted_params['M1_BLN_5p'],     ([0.30,0.30,0.05,0.05,-0.95], [0.50,0.50,0.35,0.35,0.97])),
        ('M4_BSY_Fil_5p', make_M4_bsy_fil, fitted_params['M4_BSY_Fil_5p'], ([4.0,8.0,1.8,0.0,0.02], [12.0,35.0,2.5,0.35,0.40])),
        ('M5_SL_Fil_5p',  make_M5_sl_fil,  fitted_params['M5_SL_Fil_5p'],  ([1.8,0.0,0.02,0.0,0.3], [2.5,0.35,0.40,0.22,0.85])),
    ]:
        keys = ['a2', 'a4', 'a6', 'a8', 'F4', 'F6', 'a4_B', 'a6_B', 'L4', 'L6', 'L8', 'L10', 'L10_vu', 'xi30', 'dC6', 'dC8']
        samples = {k: [] for k in keys}
        param_samples = []
        for _ in range(B):
            sf_b = [(p1, p2, z + rng.normal(0.0, e), e) for p1, p2, z, e in EUL_ALL_SF]
            # Keep exact constraints (3,0)=1 and (1,2)=1 fixed? No, resample w/ tiny e=0.005 already!
            gl_b = [(n, x + rng.normal(0.0, e), e) for n, x, e in EUL_GL]
            gt_b = [(n, x + rng.normal(0.0, e), e) for n, x, e in EUL_GT]
            try:
                pb, evb, _, _ = fit_model(make_z, x_opt, bnd, sf_b, gl_b, gt_b)
                param_samples.append(pb)
                samples['a2'].append(evb['acc_A']['2'])
                samples['a4'].append(evb['acc_A']['4'])
                samples['a6'].append(evb['acc_A']['6'])
                samples['a8'].append(evb['acc_A']['8'])
                samples['F4'].append(evb['F4_acc_A'])
                samples['F6'].append(evb['F6_acc_A'])
                samples['a4_B'].append(evb['acc_B']['4'])
                samples['a6_B'].append(evb['acc_B']['6'])
                samples['L4'].append(evb['lag_vv_norm']['4'])
                samples['L6'].append(evb['lag_vv_norm']['6'])
                samples['L8'].append(evb['lag_vv_norm']['8'])
                samples['L10'].append(evb['lag_vv_norm']['10'])
                samples['L10_vu'].append(evb['lag_vu_norm']['10'])
                samples['xi30'].append(evb['xi_L']['3'])
                samples['dC6'].append(evb['cancel_deficit_A']['6'])
                samples['dC8'].append(evb['cancel_deficit_A']['8'])
            except Exception:
                continue
        summary = {}
        for k in keys:
            arr = np.array(samples[k])
            summary[k] = {'mean': float(np.mean(arr)), 'std': float(np.std(arr)),
                          'p025': float(np.percentile(arr, 2.5)), 'p975': float(np.percentile(arr, 97.5))}
            boot_rows.append([mname, k, round(summary[k]['mean'], 4), round(summary[k]['std'], 4),
                              round(summary[k]['p025'], 4), round(summary[k]['p975'], 4)])
        results['bootstrap'][mname] = {'n_ok': len(param_samples), 'summary': summary}
        print(f"  {mname} (n={len(param_samples)}/{B}): "
              f"a2={summary['a2']['mean']:.3f}[{summary['a2']['p025']:.3f},{summary['a2']['p975']:.3f}] "
              f"a4={summary['a4']['mean']:.3f}[{summary['a4']['p025']:.3f},{summary['a4']['p975']:.3f}] "
              f"a6={summary['a6']['mean']:.3f}[{summary['a6']['p025']:.3f},{summary['a6']['p975']:.3f}] "
              f"a8={summary['a8']['mean']:.3f}[{summary['a8']['p025']:.3f},{summary['a8']['p975']:.3f}] "
              f"L10={summary['L10']['mean']:.3f}[{summary['L10']['p025']:.3f},{summary['L10']['p975']:.3f}]")

    # --- 4. Ablations: SF-only, drop p=3 signed kink, xi_{0,8}=2.80 & 2.85, Fig. 1 legend, adjusted/widened ---
    print("\n=== 4. Input Ablation / Sensitivity Checks (M1_BLN_5p & M4_BSY_Fil_5p) ===")
    sf_nop3 = [x for x in EUL_ALL_SF if not (x[0] == 3.0 and x[1] == 0.0)]
    gl_fig1 = [(3, 0.140, 0.015), (4, 0.390, 0.015), (6, 1.190, 0.035), (8, 2.460, 0.080)]
    gt_280 = [(4, 0.420, 0.015), (6, 1.316, 0.030), (8, 2.800, 0.080)]
    gt_fig1 = [(4, 0.420, 0.015), (6, 1.320, 0.030), (8, 2.800, 0.080)]
    gt_285 = [(4, 0.420, 0.015), (6, 1.316, 0.030), (8, 2.850, 0.100)]
    for mname, make_z, x0, bnd in [
        ('M1_BLN_5p', make_M1_bln, fitted_params['M1_BLN_5p'], ([0.30,0.30,0.05,0.05,-0.95], [0.50,0.50,0.35,0.35,0.97])),
        ('M4_BSY_Fil_5p', make_M4_bsy_fil, fitted_params['M4_BSY_Fil_5p'], ([4.0,8.0,1.8,0.0,0.02], [12.0,35.0,2.5,0.35,0.40])),
    ]:
        abls = {}
        for aname, sf_, gl_, gt_, ug_ in [
            ('SF_only', EUL_ALL_SF, EUL_GL, EUL_GT, False),
            ('drop_p3_signed', sf_nop3, EUL_GL, EUL_GT, True),
            ('xi08_2.80_legend', EUL_ALL_SF, EUL_GL, gt_280, True),
            ('fig1_legend_grad', EUL_ALL_SF, gl_fig1, gt_fig1, True),
            ('xi08_2.85_fig3ast', EUL_ALL_SF, EUL_GL, gt_285, True),
            ('adjusted_widened', EUL_ADJ_SF, EUL_GL, EUL_GT, True),
        ]:
            pa, eva, _, _ = fit_model(make_z, x0, bnd, sf_, gl_, gt_, use_grad=ug_)
            abls[aname] = {'params': pa, 'a2': eva['acc_A']['2'], 'a4': eva['acc_A']['4'],
                           'a6': eva['acc_A']['6'], 'a8': eva['acc_A']['8'],
                           'L4_vv': eva['lag_vv_norm']['4'], 'L6_vv': eva['lag_vv_norm']['6'],
                           'L8_vv': eva['lag_vv_norm']['8'], 'L10_vv': eva['lag_vv_norm']['10']}
            print(f"  {mname} [{aname:17s}]: a2={eva['acc_A']['2']:.3f} a4={eva['acc_A']['4']:.3f} "
                  f"a6={eva['acc_A']['6']:.3f} a8={eva['acc_A']['8']:.3f} L10={eva['lag_vv_norm']['10']:.3f}")
        results['ablations'][mname] = abls

    # --- 5. Finite-R_lambda bivariate Laplace integral (M1_BLN_5p, clean U_eff normalization) ---
    print("\n=== 5. Finite-R_lambda Integral Convergence (M1_BLN_5p, U_eff = (<eps>L)^{1/3}) ===")
    h = np.linspace(0.0, 0.85, 201); dh = h[1] - h[0]
    HH1, HH2 = np.meshgrid(h, h, indexing='ij')
    D1 = D_M1_bln(fitted_params['M1_BLN_5p'], HH1, HH2)
    Rls = np.array([140., 240., 390., 650., 1300., 5000., 50000., 500000.])
    def lap_int(p, mode='A'):
        vals = []
        for Rl in Rls:
            Re = 0.40 / 15.0 * Rl**2  # exact Re = (C_eps/15) R_lambda^2 with asymptotic C_eps=0.40
            denom = (1.0 + HH1) if mode != 'B' else (1.0 + HH2)
            ln_eta = -np.log(Re) / denom
            if mode in ('A', 'B'):
                log_i = (p*(2.0*HH2 - 1.0) + 3.0 - D1) * ln_eta
                pref = Re**(-0.25*p)
            elif mode == 'eps':
                log_i = (0.75*p*(3.0*HH1 - 1.0) + 3.0 - D1) * ln_eta
                pref = 1.0
            else:
                log_i = (0.75*p*(HH1 + 2.0*HH2 - 1.0) + 3.0 - D1) * ln_eta
                pref = 1.0
            mx = np.max(log_i)
            vals.append(float(pref * np.exp(mx) * np.sum(np.exp(log_i - mx)) * dh * dh))
        return np.array(vals)
    fin = {}
    for p in [1, 2, 3, 4, 5, 6]:
        va = lap_int(p, 'A'); ve = lap_int(p, 'eps'); vo = lap_int(p, 'omg')
        sl_dns = float(np.polyfit(np.log10(Rls[1:5]), np.log10(va[1:5]), 1)[0])
        sl_hi = float(np.log(va[-1]/va[-2])/np.log(Rls[-1]/Rls[-2]))
        de_dns = float(np.polyfit(np.log10(Rls[1:5]), np.log10((va/ve)[1:5]), 1)[0])
        do_dns = float(np.polyfit(np.log10(Rls[1:5]), np.log10((va/vo)[1:5]), 1)[0])
        fin[str(p)] = {
            'slope_240_1300': round(sl_dns, 4), 'slope_50k_500k': round(sl_hi, 4),
            'asymptote_exact': round(ex_m1['acc_A'][str(p)], 4),
            'd_eps_240_1300': round(de_dns, 4), 'd_eps_dns': DIFF_EPS_DNS.get(p),
            'd_omg_240_1300': round(do_dns, 4), 'd_omg_dns': DIFF_OMG_DNS.get(p),
        }
        print(f"  p={p}: slope[240-1300]={sl_dns:.3f} -> [50k-500k]={sl_hi:.3f} -> exact={ex_m1['acc_A'][str(p)]:.3f} | "
              f"d_eps={de_dns:.3f} (DNS {DIFF_EPS_DNS.get(p,'-')}) | d_omg={do_dns:.3f} (DNS {DIFF_OMG_DNS.get(p,'-')})")
    results['finite_Rl'] = fin

    # --- 6. Local-convective decomposition & Hill 2002 audit ---
    print("\n=== 6. Local-Convective Decomposition (arXiv:2210.15877) ===")
    c_fit = float(ALAC_AC2[-1][1] / ALAC_AC2[-1][0])  # c = <|a_C|^2>/(a_K^2 R_lambda) at R_lambda=650
    a0_dict = dict(A0_PTS)
    lc_rows = []
    for (rl, ac2), (_, al2) in zip(ALAC_AC2, ALAC_AL2):
        a2_diff = ac2 - al2
        a2_bs22 = 3.0 * a0_dict[rl]
        rho_dns = -np.sqrt(al2 / ac2)
        rho_pred = -np.sqrt(1.0 - a2_bs22 / (c_fit * rl))
        lc_rows.append([rl, ac2, al2, round(a2_diff, 3), round(a2_bs22, 3),
                        round(float(rho_dns), 5), round(float(rho_pred), 5),
                        round(float(abs(rho_dns - rho_pred)), 5)])
        print(f"  R_lambda={rl:5.0f}: aC2={ac2:7.3f} aL2={al2:7.3f} (aC2-aL2={a2_diff:6.3f} vs 3a0={a2_bs22:6.3f}) "
              f"rho_LC={rho_dns:.4f} (pred={rho_pred:.4f})")
    # Also evaluate pure M1 MF scaling anchored at DNS <|a|^2>/a_K^2 = aC2 - aL2 = 13.236 at R_lambda=650
    a2_m1_lc = results['models']['M1_BLN_5p']['eval']['acc_A']['2']
    aC2_m1_lc = results['models']['M1_BLN_5p']['eval']['acc_C']['2']
    anchor_650 = (ALAC_AC2[-1][1] - ALAC_AL2[-1][1]) / ALAC_AC2[-1][1]
    pure_m1_lc = []
    for (rl, ac2), (_, al2) in zip(ALAC_AC2, ALAC_AL2):
        rho_dns = -np.sqrt(al2 / ac2)
        ratio_mf = anchor_650 * (rl / 650.0)**(a2_m1_lc - aC2_m1_lc)
        rho_mf = -np.sqrt(max(0.0, 1.0 - ratio_mf))
        pure_m1_lc.append([rl, round(float(rho_dns), 5), round(float(rho_mf), 5), round(float(abs(rho_mf - rho_dns)), 5)])
    print("  Pure M1 scaling anchored at <|a|^2>/a_K^2=13.236 (R_lambda=650) abs errs:", [r[3] for r in pure_m1_lc])

    results['local_convective'] = {
        'c_at_650': round(c_fit, 5),
        'rows': lc_rows,
        'pure_M1_anchored_650': pure_m1_lc,
        'predicted_exponents_M1': {
            'aC_p': results['models']['M1_BLN_5p']['eval']['acc_C'],
            'a_A_p': results['models']['M1_BLN_5p']['eval']['acc_A'],
            'cancel_deficit': results['models']['M1_BLN_5p']['eval']['cancel_deficit_A'],
        },
        'predicted_exponents_M4': {
            'aC_p': results['models']['M4_BSY_Fil_5p']['eval']['acc_C'],
            'a_A_p': results['models']['M4_BSY_Fil_5p']['eval']['acc_A'],
            'cancel_deficit': results['models']['M4_BSY_Fil_5p']['eval']['cancel_deficit_A'],
        },
    }

    # --- 6b. Reproducible 16-realization 3D solenoidal Gaussian FFT check of Hill-Wilczak factor of 4 ---
    rng_fft = np.random.default_rng(20260673)
    N_fft, k0_fft, n_real = 64, 3.0, 16
    dx_fft = 2.0 * np.pi / N_fft
    k1_fft = np.fft.fftfreq(N_fft, d=dx_fft) * 2.0 * np.pi
    kx, ky, kz = np.meshgrid(k1_fft, k1_fft, k1_fft, indexing='ij')
    k2 = kx**2 + ky**2 + kz**2
    k2_safe = np.where(k2 > 0.0, k2, 1.0)
    Ek_fft = (k2**2) * np.exp(-k2 / k0_fft**2)
    amp_fft = np.sqrt(np.where(k2 > 0.0, Ek_fft / (4.0 * np.pi * k2_safe), 0.0))
    r_idx = np.arange(1, N_fft // 2)
    r_vals = r_idx * dx_fft
    gp2_list, I_hw_list = [], []
    ks_fft = [kx, ky, kz]
    for _ in range(n_real):
        wh = [np.fft.fftn(rng_fft.standard_normal((N_fft, N_fft, N_fft))) for _ in range(3)]
        kdotw = kx*wh[0] + ky*wh[1] + kz*wh[2]
        uh = [amp_fft * (wh[m] - ks_fft[m]*kdotw/k2_safe) for m in range(3)]
        u = [np.fft.ifftn(uhi).real for uhi in uh]
        std_u = np.sqrt(np.mean(u[0]**2 + u[1]**2 + u[2]**2) / 3.0)
        u = [ui / std_u for ui in u]
        rhs_h = np.zeros((N_fft, N_fft, N_fft), dtype=complex)
        for i in range(3):
            for j in range(3):
                rhs_h -= ks_fft[i] * ks_fft[j] * np.fft.fftn(u[i] * u[j])
        ph = np.where(k2 > 0.0, rhs_h / k2_safe, 0.0)
        gp = [np.fft.ifftn(1j * ks_fft[i] * ph).real for i in range(3)]
        gp2_list.append(float(np.mean(gp[0]**2 + gp[1]**2 + gp[2]**2)))
        D1111 = np.zeros(len(r_idx)); D2222 = np.zeros(len(r_idx)); D1122 = np.zeros(len(r_idx))
        for s_i, s in enumerate(r_idx):
            d0x = np.roll(u[0], -s, axis=0) - u[0]; d1x = np.roll(u[1], -s, axis=0) - u[1]; d2x = np.roll(u[2], -s, axis=0) - u[2]
            d1y = np.roll(u[1], -s, axis=1) - u[1]; d0y = np.roll(u[0], -s, axis=1) - u[0]; d2y = np.roll(u[2], -s, axis=1) - u[2]
            d2z = np.roll(u[2], -s, axis=2) - u[2]; d0z = np.roll(u[0], -s, axis=2) - u[0]; d1z = np.roll(u[1], -s, axis=2) - u[1]
            D1111[s_i] = (np.mean(d0x**4) + np.mean(d1y**4) + np.mean(d2z**4)) / 3.0
            D2222[s_i] = (np.mean(d1x**4) + np.mean(d2x**4) + np.mean(d0y**4) + np.mean(d2y**4) + np.mean(d0z**4) + np.mean(d1z**4)) / 6.0
            D1122[s_i] = (np.mean(d0x**2*d1x**2) + np.mean(d0x**2*d2x**2) + np.mean(d1y**2*d0y**2) +
                          np.mean(d1y**2*d2y**2) + np.mean(d2z**2*d0z**2) + np.mean(d2z**2*d1z**2)) / 6.0
        ig = (D1111 + D2222 - 6.0*D1122) / (r_vals**3)
        I_hw_list.append(float(simpson(np.concatenate([[0.0], ig]), x=np.concatenate([[0.0], r_vals]))))
    gp2_mean = float(np.mean(gp2_list))
    I_hw_mean = float(np.mean(I_hw_list))
    fft_check = {
        'N': N_fft, 'k0': k0_fft, 'n_realizations': n_real,
        'gradp2_mean': round(gp2_mean, 4),
        'four_times_I_mean': round(4.0 * I_hw_mean, 4),
        'ratio_with_factor4': round(4.0 * I_hw_mean / gp2_mean, 4),
        'ratio_without_factor4': round(I_hw_mean / gp2_mean, 4),
    }
    print(f"  3D Gaussian FFT Hill-Wilczak check (N={N_fft}, {n_real} real.): ratio(4*I/<|grad p|^2>)={fft_check['ratio_with_factor4']:.4f} vs {fft_check['ratio_without_factor4']:.4f} without factor 4")

    # Hill 2002 / BS2022 Eq. (17) audit including C_eps(R_lambda) drift
    l_eta = DATA['eulerian_calibration']['zeta_long']['iyer2020_notes']['dns_L_over_eta']
    ceps_vals = {int(k): v / (15.0**(-0.75) * float(k)**1.5) for k, v in l_eta.items()}
    rls_ce = np.array(sorted(ceps_vals.keys()), dtype=float)
    ce_arr = np.array([ceps_vals[int(k)] for k in rls_ce])
    ce_sl_all = float(np.polyfit(np.log10(rls_ce), np.log10(ce_arr), 1)[0])
    ce_sl_hi = float(np.log(ce_arr[-1]/ce_arr[-2]) / np.log(rls_ce[-1]/rls_ce[-2]))
    c4_sl_all = float(np.polyfit(np.log10([p[0] for p in C4_PTS]), np.log10([p[1] for p in C4_PTS]), 1)[0])
    c4_sl_hi = float(np.log(C4_PTS[-1][1]/C4_PTS[-2][1]) / np.log(C4_PTS[-1][0]/C4_PTS[-2][0]))
    a0_hi = [(r, v) for r, v in A0_PTS if r >= 240]
    a0_sl = float(np.polyfit(np.log10([p[0] for p in a0_hi]), np.log10([p[1] for p in a0_hi]), 1)[0])
    results['hill_audit'] = {
        'C_eps_from_Iyer2020': {str(int(k)): round(float(v), 4) for k, v in ceps_vals.items()},
        'C_eps_slope_140_1300': round(ce_sl_all, 4),
        'C_eps_slope_650_1300': round(ce_sl_hi, 4),
        'C4_beta_obs_240_1300': round(c4_sl_all, 4),
        'C4_beta_obs_650_1300': round(c4_sl_hi, 4),
        'delta_beta_from_Ceps_140_1300': round(-1.30*ce_sl_all, 4),
        'delta_beta_from_Ceps_650_1300': round(-1.30*ce_sl_hi, 4),
        'beta_MF_M1_40': round(ex_m1['beta_MF_40'], 4),
        'beta_MF_M1_04': round(ex_m1['beta_MF_04'], 4),
        'zeta_2_Hill_BS2022_DNS': round((2*0.387 - 0.387*1.30 + 2*0.20)/(4.0 - 1.30), 4),
        'zeta_2_Hill_MF_K62': round((2*0.387 - 0.387*1.28 + 2*0.08)/(4.0 - 1.28), 4),
        'zeta_2_Hill_M1_MF': round(ex_m1['zeta_2_Hill_MF'], 4),
        'a0_OLS_240_1300': round(a0_sl, 4),
        'H_chi_mean_ge240': round(float(np.mean([v for r, v in HCHI_PTS if r >= 240])), 4),
        'H_chi_std_ge240': round(float(np.std([v for r, v in HCHI_PTS if r >= 240])), 4),
        'gaussian_fft_check': fft_check,
    }
    print("\n=== 7. Hill (2002) / BS2022 Audit ===")
    print(json.dumps(results['hill_audit'], indent=2))

    # Write outputs
    out_dir = HERE / 'outputs'
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / 'model_results.json').write_text(json.dumps(results, indent=2))
    with (out_dir / 'model_comparison.csv').open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['model', 'k', 'chi2_dof', 'sf_rms', 'grad_rms',
                    'a2_A', 'a4_A', 'a6_A', 'a8_A', 'F4_A', 'F6_A',
                    'a4_B', 'a6_B', 'a4_omg', 'a6_omg', 'a4_eps', 'a6_eps',
                    'aC2', 'aC4', 'aC6', 'aC8',
                    'lag_z2_raw', 'L4_vv', 'L6_vv', 'L8_vv', 'L10_vv', 'L10_vu',
                    'xi_3_0', 'lag_vv_rms_bs23', 'lag_vv_rms_saw15', 'lag_vv_rms_mor04', 'lag_vv_rms_xu06'])
        w.writerows(csv_rows)
    with (out_dir / 'bootstrap_summary.csv').open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['model', 'observable', 'mean', 'std', 'p025', 'p975'])
        w.writerows(boot_rows)
    with (out_dir / 'grid_convergence.csv').open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(list(results['convergence'][0].keys()))
        for r in results['convergence']:
            w.writerow(list(r.values()))
    with (out_dir / 'local_convective.csv').open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['R_lambda', 'aC2_over_aK2', 'aL2_over_aK2', 'aC2_minus_aL2', '3_a0_BS22', 'rho_LC_DNS', 'rho_LC_pred', 'abs_err'])
        w.writerows(lc_rows)
    print(f"\nSaved all outputs under {out_dir}")

if __name__ == '__main__':
    main()
