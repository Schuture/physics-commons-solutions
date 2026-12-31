"""
Quantitative analysis of published moderate-Re_lambda clustering exponent data:
- Ireland, Bragg & Collins (2016), JFM 796, 617-658 (arXiv:1507.07026, Fig. 22b vector-digitized;
  total RDF fit c_1 = 3 - D_2 on 0.75 <= r/eta <= 2.75, including slings, R_lambda = 88..597)
- Codispoti, Meyer & Jenny (2025), Phys. Fluids 37, 015161 (arXiv:2410.14549, Table tab:corr;
  polynomial fit on r/eta in {0.5, 1, 1.5, 2} at R_lambda = 418: St=0.2 -> alpha=0.36, St=1.0 -> alpha=0.67)
- Also prints exact CT1, CT2, ZT, ZT+DNS comparison curves from IBC16 Fig. 22b.
- Tests constant plateau vs log-drift vs power-law drift vs algebraic saturation, with AIC/BIC
  and 95% CIs, explicitly noting the extrapolation uncertainty from R_lambda=597 to 1e4
  and the caveat that finite-r total RDF c_1 != sling-free small-r Lyapunov alpha_Lyap.
"""

import argparse
import csv
import json
import os
import numpy as np
from scipy import stats


def load_ibc16(path):
    data = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            rl = int(r['R_lambda'])
            st = round(float(r['St']), 3)
            c1 = float(r['c1'])
            data.setdefault(st, []).append((rl, c1))
    for st in data:
        data[st].sort()
    return data


def load_curves(path):
    curves = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            curves.setdefault(r['curve'], []).append((float(r['St']), float(r['c1'])))
    return curves


def aic_bic(y, yhat, k):
    n = len(y)
    rss = np.sum((y - yhat) ** 2)
    sigma2 = max(rss / n, 1e-30)
    loglik = -0.5 * n * (np.log(2 * np.pi * sigma2) + 1.0)
    aic = 2 * k - 2 * loglik
    # Small-sample AICc
    aicc = aic + (2 * k * (k + 1)) / max(n - k - 1, 1)
    bic = k * np.log(n) - 2 * loglik
    return rss, aic, aicc, bic


def analyze_st(Re, y):
    Re = np.asarray(Re, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(y)
    x_ln = np.log(Re)

    # Model 0: Constant plateau y = a
    yhat0 = np.full_like(y, y.mean())
    rss0, aic0, aicc0, bic0 = aic_bic(y, yhat0, 1)
    se0 = np.std(y, ddof=1) / np.sqrt(n)

    # Model 1: Logarithmic drift y = a + b * ln(Re)
    lr1 = stats.linregress(x_ln, y)
    yhat1 = lr1.intercept + lr1.slope * x_ln
    rss1, aic1, aicc1, bic1 = aic_bic(y, yhat1, 2)
    tcrit = stats.t.ppf(0.975, n - 2)
    b_ci = (lr1.slope - tcrit * lr1.stderr, lr1.slope + tcrit * lr1.stderr)
    # Predicted shift from Re=597 to 1e4 with 95% CI
    dln = np.log(1e4 / 597.0)
    d_alpha_1e4 = lr1.slope * dln
    d_alpha_1e4_ci = (b_ci[0] * dln, b_ci[1] * dln)
    # Impact on (eta / 2R)^alpha for representative cloud ratio eta/(2R) = 50 (e.g. eta~1mm, R~10um)
    # ratio_factor = (50)**(d_alpha)
    pred_1e4_ci = (
        float(lr1.intercept + lr1.slope * np.log(1e4) - tcrit * np.sqrt(rss1 / (n - 2)) * np.sqrt(1/n + (np.log(1e4) - x_ln.mean())**2 / np.sum((x_ln - x_ln.mean())**2))),
        float(lr1.intercept + lr1.slope * np.log(1e4) + tcrit * np.sqrt(rss1 / (n - 2)) * np.sqrt(1/n + (np.log(1e4) - x_ln.mean())**2 / np.sum((x_ln - x_ln.mean())**2))),
    )

    # Model 2: Power law ln(y) = a + gamma * ln(Re) (fitted in original y space via curve or log space)
    lr2 = stats.linregress(x_ln, np.log(y))
    yhat2 = np.exp(lr2.intercept + lr2.slope * x_ln)
    rss2, aic2, aicc2, bic2 = aic_bic(y, yhat2, 2)
    g_ci = (lr2.slope - tcrit * lr2.stderr, lr2.slope + tcrit * lr2.stderr)

    # Model 3: Re_lambda^{-1/2} saturation: y = a* + c * Re^{-0.5}
    x_inv = Re ** (-0.5)
    lr3 = stats.linregress(x_inv, y)
    yhat3 = lr3.intercept + lr3.slope * x_inv
    rss3, aic3, aicc3, bic3 = aic_bic(y, yhat3, 2)

    return {
        'n': n,
        'Re_values': Re.tolist(),
        'c1_values': [round(v, 5) for v in y.tolist()],
        'const': {
            'mean': float(y.mean()), 'se': float(se0), 'rss': float(rss0),
            'AICc': float(aicc0), 'BIC': float(bic0),
        },
        'log_drift': {
            'intercept': float(lr1.intercept), 'slope': float(lr1.slope),
            'slope_se': float(lr1.stderr), 'slope_95ci': [float(b_ci[0]), float(b_ci[1])],
            'p_value': float(lr1.pvalue), 'r2': float(lr1.rvalue ** 2),
            'rss': float(rss1), 'AICc': float(aicc1), 'BIC': float(bic1),
            'pred_1e4': float(lr1.intercept + lr1.slope * np.log(1e4)),
            'pred_1e4_95ci_mean': [pred_1e4_ci[0], pred_1e4_ci[1]],
            'delta_alpha_597_to_1e4': float(d_alpha_1e4),
            'delta_alpha_597_to_1e4_95ci': [float(d_alpha_1e4_ci[0]), float(d_alpha_1e4_ci[1])],
        },
        'power_law': {
            'prefactor': float(np.exp(lr2.intercept)), 'gamma': float(lr2.slope),
            'gamma_se': float(lr2.stderr), 'gamma_95ci': [float(g_ci[0]), float(g_ci[1])],
            'p_value': float(lr2.pvalue), 'rss': float(rss2),
            'AICc': float(aicc2), 'BIC': float(bic2),
            'pred_1e4': float(np.exp(lr2.intercept + lr2.slope * np.log(1e4))),
        },
        'sat_inv_sqrt': {
            'alpha_star': float(lr3.intercept), 'c': float(lr3.slope),
            'p_value': float(lr3.pvalue), 'rss': float(rss3),
            'AICc': float(aicc3), 'BIC': float(bic3),
        },
    }


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_data = os.path.normpath(os.path.join(script_dir, '..', 'data'))
    parser = argparse.ArgumentParser()
    parser.add_argument('--data-dir', default=default_data)
    parser.add_argument('--out', default=None)
    args = parser.parse_args()
    out_path = args.out or os.path.join(args.data_dir, 'literature_analysis.json')

    ibc = load_ibc16(os.path.join(args.data_dir, 'ibc16_fig22b_digitized.csv'))
    curves = load_curves(os.path.join(args.data_dir, 'ibc16_fig22b_curves.csv'))
    out = {'ibc16_fits': {}, 'ct_comparison_R597': {}, 'codispoti25': {
        'R_lambda': 418,
        'St_0.2': {'d2': 2.64, 'alpha': 0.36, 'ibc16_R398': 0.2838, 'ibc16_R597': 0.2854,
                   'diff_vs_ibc16_R398': round(0.36 - 0.2838, 4),
                   'note': 'Different r/eta fit window ({0.5,1,1.5,2} polynomial vs [0.75,2.75] power law) & N_p; NOT a pure Re_lambda shift.'},
        'St_1.0': {'d2': 2.33, 'alpha': 0.67, 'ibc16_R398': 0.6820, 'ibc16_R597': 0.6765,
                   'diff_vs_ibc16_R398': round(0.67 - 0.6820, 4)},
    }}

    target_sts = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 2.0, 3.0]
    print('=== IBC16 Fig. 22(b) total-RDF c_1(St, R_lambda) trend tests (R_lambda = 88..597) ===')
    print(f'{"St":>5s} {"mean":>7s} {"b(lnR)":>8s} {"95% CI":>18s} {"p":>7s} {"d(597->1e4)":>12s} {"dBIC(log-c)":>12s} {"sat a*":>7s}')
    for st in target_sts:
        pairs = ibc[st]
        Re = [p[0] for p in pairs]
        c1 = [p[1] for p in pairs]
        res = analyze_st(Re, c1)
        out['ibc16_fits'][f'St={st}'] = res
        ld = res['log_drift']
        dbic = ld['BIC'] - res['const']['BIC']
        print(
            f'{st:5.2f} {res["const"]["mean"]:7.4f} {ld["slope"]:+8.4f} '
            f'[{ld["slope_95ci"][0]:+.4f},{ld["slope_95ci"][1]:+.4f}] {ld["p_value"]:7.3f} '
            f'{ld["delta_alpha_597_to_1e4"]:+12.4f} {dbic:+12.2f} {res["sat_inv_sqrt"]["alpha_star"]:7.4f}'
        )

    # Compare IBC16 R_lambda=597 against CT2 (Eq. SUr proxy!) and CT1
    print('\n=== IBC16 R_lambda=597 DNS vs CT2 (fluid-only weak-compressibility) & CT1 ===')
    for cname in ['CT2', 'CT1', 'ZT', 'ZT_DNS']:
        pts = np.array(curves[cname])
        interp = {}
        for st in [0.05, 0.1, 0.15, 0.2, 0.3]:
            if pts[0, 0] <= st <= pts[-1, 0]:
                val = float(np.interp(np.log10(st), np.log10(pts[:, 0]), pts[:, 1]))
                dns_val = dict(ibc.get(st, [])).get(597, None)
                interp[f'St={st}'] = {'curve': val, 'ibc_R597': dns_val,
                                      'rel_excess': (val - dns_val) / dns_val if dns_val else None}
        out['ct_comparison_R597'][cname] = interp
        print(cname, {k: (round(v['curve'], 4), round(v['rel_excess'], 3) if v['rel_excess'] is not None else None) for k, v in interp.items()})

    # Collision-rate sensitivity (eta/(2R) = 50 -> R~10um, eta~1mm)
    print('\n=== Sensitivity of smooth-flow clustering factor (eta/2R)^alpha for eta/2R = 50 ===')
    sens = {}
    for st in [0.05, 0.1, 0.2, 0.3]:
        res = out['ibc16_fits'][f'St={st}']
        da_lo, da_hi = res['log_drift']['delta_alpha_597_to_1e4_95ci']
        f_lo, f_hi = 50.0 ** da_lo, 50.0 ** da_hi
        sens[f'St={st}'] = {
            'delta_alpha_95ci': [da_lo, da_hi],
            'factor_eta_over_2R_50_95ci': [float(f_lo), float(f_hi)],
        }
        print(f'St={st:.2f}: d_alpha(597->1e4) 95%CI = [{da_lo:+.3f}, {da_hi:+.3f}] => 50^(d_alpha) in [{f_lo:.2f}x, {f_hi:.2f}x]')
    out['collision_factor_sensitivity_R50'] = sens

    # Compute exact power-law scaling of CT2(St) / St^2 (should be flat if pure St^2!)
    ct2 = np.array(curves['CT2'])
    mask = ct2[:, 0] <= 0.12
    ratio = ct2[mask, 1] / (ct2[mask, 0] ** 2)
    print(f'\nCT2 / St^2 at R_lambda=597 (St<=0.12): mean={ratio.mean():.3f}, std={ratio.std():.3f} (exact St^2 quadratic!)')
    out['ct2_over_St2_R597'] = {'mean': float(ratio.mean()), 'std': float(ratio.std())}

    # Note: In IBC16 CT2 uses B_nl = 0.056 -> prefactor 1/(12*B_nl) = 1.4881,
    # whereas Eq. (SUr) has 1/(2*|lambda_3|*tau_eta)!
    # For typical |lambda_3|*tau_eta ~ 0.18..0.22, 1/(2*|lambda_3|*tau_eta) ~ 2.27..2.78 (1.5x to 1.9x LARGER than CT2!).
    print(f'Prefactor note: IBC16 CT2 uses 1/(12*B_nl)=1/(12*0.056)={1/(12*0.056):.3f}; '
          f'if |lam3|*tau_eta=0.20, SUr uses 1/(2*0.20)={1/(2*0.20):.3f} ({(12*0.056)/(2*0.20):.2f}x larger!).')

    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f'\nSaved {out_path}')


if __name__ == '__main__':
    main()
