"""Leading-order charged-Higgs test of the two archived thermal examples.

Run with python3 bs_mixing.py. Uses only Python's standard library. Inputs
m_H+ and rho_tt come from results_main.json. The top-only box functions are
those of Modak & Oda, arXiv:2007.08141, Eqs. (47)-(50). For the exclusion
criterion use the approximate boundary discussed around Fig. 5 in
arXiv:2509.14708, not the older flavor fit in the loop-function reference.
"""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
VEV = 246.22                # GeV, as in model.Step2_g2HDM
MW = 80.377                 # GeV
MT = 172.69                 # GeV, fixed model input
MT_TEST = 163.0             # GeV, sensitivity test only, also changes y_t
REF_MASS, REF_RHO = 382.0, 0.30  # approximate reference point, not a new fit
# Absolute scale for illustration. These inputs do not define the Fig. 5 test.
DM_SM, SIG_SM = 18.23, 0.63           # ps^-1, arXiv:2402.04224v1 Eq. (31)
DM_EXP, STAT, SYST = 17.766, 0.004, 0.004  # ps^-1, HFLAV arXiv:2411.18639 Eq. (66)


def box_functions(mhp, mt=MT):
    """Return I_WW, I_WH / xi^2, I_HH / xi^4 for nondegenerate masses.

    xi = |rho_tt| / y_t. All functions use the same overall normalization
    (I_WW = 4 S_0(y_W) / y_W). The mixed function includes both orderings.
    """
    if not (mhp > mt > MW):
        raise ValueError("This evaluation is for m_H+ > m_t > m_W")
    w, h, x = (mt / MW)**2, (mt / mhp)**2, (mhp / MW)**2
    ww = 1 + (9*(1-w) - 6)/(1-w)**2 - 6*w**2*math.log(w)/(1-w)**3
    wh = h * ((2*x-8)*math.log(h)/((1-x)*(1-h)**2)
              + 6*x*math.log(w)/((1-x)*(1-w)**2)
              - (8-2*w)/((1-w)*(1-h)))
    hh = h * ((1+h)/(1-h)**2 + 2*h*math.log(h)/(1-h)**3)
    return ww, wh, hh


def integrated_boxes(mhp, mt=MT, n=4096):
    """Cross-check by quadrature of the positive rational integrands in §5.2."""
    if n < 2 or n % 2:
        raise ValueError("Simpson quadrature needs an even number of panels")
    a, b = (MW / mt)**2, (mhp / mt)**2

    def kernels(u):
        v = a * (1-u)
        dw, dh = u + v, u + b*(1-u)
        return ((u*u + 8*u*v + 4*v*v)/dw**2,
                2*u*(u + 4*v)/(dw*dh),
                (u/dh)**2)

    values = [kernels(i/n) for i in range(n+1)]
    weights = [1] + [4 if i % 2 else 2 for i in range(1, n)] + [1]
    return tuple(math.fsum(w*k for w, k in zip(weights, column))/(3*n)
                 for column in zip(*values))


def shifts(mhp, rho, mt=MT):
    """Fractional contributions to Delta M_s / Delta M_s^SM - 1."""
    ww, wh, hh = box_functions(mhp, mt)
    xi2 = (abs(rho) * VEV / (math.sqrt(2) * mt))**2
    return xi2 * wh / ww, xi2**2 * hh / ww


def reference_shift(mt=MT):
    return sum(shifts(REF_MASS, REF_RHO, mt))


def equivalent_rho(mhp, mt=MT):
    """Solve A r^2 + B r^4 = reference_shift for positive r = |rho_tt|."""
    a, b = shifts(mhp, 1., mt)
    d = reference_shift(mt)
    return math.sqrt(2*d / (a + math.sqrt(a*a + 4*b*d)))


def evaluate(mhp, rho, mt=MT):
    wh, hh = shifts(mhp, rho, mt)
    shift = wh + hh
    ref = reference_shift(mt)
    ratio = 1 + shift
    pred, sig = DM_SM * ratio, SIG_SM * ratio
    direct = box_functions(mhp, mt)
    check = integrated_boxes(mhp, mt)
    diff = max(abs(x-y) for x, y in zip(direct, check))
    if diff > 1e-10 or min(direct) <= 0:
        raise ArithmeticError(f"Box-function cross-check failed at {mhp} GeV")
    return {
        "mHp_GeV": mhp, "rho_tt": [complex(rho).real, complex(rho).imag],
        "abs_rho_tt": abs(rho), "mt_GeV": mt,
        "yt": math.sqrt(2) * mt / VEV,
        "xi": abs(rho) * VEV / (math.sqrt(2) * mt),
        "I_WW": direct[0], "I_WH_per_xi2": direct[1], "I_HH_per_xi4": direct[2],
        "max_abs_difference_quadrature": diff,
        "WH_fraction_of_SM": wh, "HH_fraction_of_SM": hh,
        "relative_shift": shift, "DeltaMs_over_SM": ratio,
        "shift_over_Fig5_reference": shift / ref,
        "approx_abs_rho_at_reference_shift": equivalent_rho(mhp, mt),
        "illustrative_DeltaMs_ps_inv": pred,
        "propagated_SM_error_ps_inv": sig,
        "illustrative_residual_over_combined_error":
            (pred - DM_EXP)/math.sqrt(sig**2 + STAT**2 + SYST**2),
    }


def calculate(main):
    data = {
        "method": "Top-only LO, common VLL evolution. Compare positive shift to approximate Fig. 5 boundary in arXiv:2509.14708. No new confidence level.",
        "inputs": {"v_GeV": VEV, "mW_GeV": MW, "mt_GeV": MT,
                   "DeltaMs_SM_ps_inv": DM_SM, "sigma_SM_ps_inv": SIG_SM,
                   "DeltaMs_exp_ps_inv": DM_EXP, "stat_ps_inv": STAT, "syst_ps_inv": SYST},
        "reference": evaluate(REF_MASS, REF_RHO),
        "mt_sensitivity": {"reference": evaluate(REF_MASS, REF_RHO, MT_TEST)},
    }
    for key in ("BM_A", "BM_B"):
        bm = main[key]
        mhp, rho = bm["spectrum"]["mHp_GeV"], complex(*bm["params"]["rho_tt"])
        row = evaluate(mhp, rho)
        row["excluded_by_Fig5_comparison"] = row["relative_shift"] > reference_shift()
        data[key] = row
        data["mt_sensitivity"][key] = evaluate(mhp, rho, MT_TEST)
    return data


def annotate(results):
    """Attach the two tested ratios and decisions to run_all.py output."""
    data = calculate(results)
    for key in ("BM_A", "BM_B"):
        row = data[key]
        results[key]["constraints"]["Bs_mixing"] = {
            "method": data["method"],
            "DeltaMs_over_SM": row["DeltaMs_over_SM"],
            "reference_DeltaMs_over_SM": data["reference"]["DeltaMs_over_SM"],
            "excluded_by_Fig5_comparison": row["excluded_by_Fig5_comparison"],
        }


def main():
    data = calculate(json.loads((HERE / "results_main.json").read_text()))
    for key in ("reference", "BM_A", "BM_B"):
        row = data[key]
        print(f"{key:10s}  {row['mHp_GeV']:g} GeV   "
              f"WH {row['WH_fraction_of_SM']:+.4%}   HH {row['HH_fraction_of_SM']:+.4%}   "
              f"total {row['relative_shift']:+.4%}   "
              f"DeltaMs {row['illustrative_DeltaMs_ps_inv']:.4f} ps^-1   "
              f"excluded {row.get('excluded_by_Fig5_comparison', 'reference')}")
    (HERE / "bs_mixing.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
