"""Check negative-argument quadrature in the two archived washout calculations.

Hold Treh, the 40-temperature cooling grid and the rate prescription fixed.
For each direct JB evaluation below the spline range compare the production
quadrature with two changes of variables around the logarithmic endpoint.
"""
from functools import lru_cache
import json
import math
from pathlib import Path
from unittest.mock import patch
import warnings

from scipy.integrate import IntegrationWarning, quad

import model
from pheno_rge import compute_sphaleron_washout

HERE = Path(__file__).resolve().parent


def transformed(a):
    # For these negative bosonic arguments there is no interior log zero.
    c = math.sqrt(-a)
    if not 0 < c < 2 * math.pi:
        raise ValueError(f"Additional interior zeros must be split at a={a}")

    def lower(theta):
        # x = c sin(theta), sqrt(-a-x^2) = c cos(theta)
        x, y = c*math.sin(theta), c*math.cos(theta)
        return x*x*y*math.log(2*math.sin(y/2)) if y > 0 else 0.

    def upper(e):
        # e = sqrt(x^2-c^2), x^2 dx = e x de
        return e*math.hypot(e, c)*math.log(-math.expm1(-e)) if e > 0 else 0.

    def integrate(f, hi):
        return quad(f, 0., hi, epsabs=2e-11, epsrel=2e-11, limit=250)[0]

    return integrate(lower, math.pi/2) + integrate(upper, math.sqrt(35*(35+2*c)))


def compare(case, v_s):
    p = case["params"]
    m = model.Step2_g2HDM(p["mPhi"], p["M"], p["l2"], p["l4"], complex(*p["l5"]),
                          complex(*p["l7"]), complex(*p["rho_tt"]), mu=p["mu_GeV"],
                          scheme=p["scheme"], vS=v_s)
    hist = case["step2_history"]
    production = model._J_exact
    flagged, differences = [], {}

    @lru_cache(None)
    def check(a, fermion=False):
        if fermion or a >= -4:
            raise ValueError("Unexpected direct thermal integral in this check")
        with warnings.catch_warnings(record=True) as log:
            warnings.simplefilter("always", IntegrationWarning)
            value = production(a, False)
        messages = [str(item.message) for item in log]
        with warnings.catch_warnings():
            warnings.simplefilter("error", IntegrationWarning)
            reference = transformed(a)
        differences[a] = abs(reference-value)
        if messages:
            flagged.append({"a": a, "production": value, "transformed": reference,
                            "abs_change": differences[a], "warnings": messages})
        return reference

    with patch.object(model, "_J_exact", check):
        revised = compute_sphaleron_washout(m, hist["Treh"], hist["Tc"])
    old = case["washout"]
    return {
        "unique_direct_arguments": len(differences),
        "argument_range": [min(differences), max(differences)],
        "max_abs_change_JB": max(differences.values()),
        "flagged": flagged,
        "I_washout_original": old["I_washout"],
        "I_washout_transformed": revised["I_washout"],
        "abs_change_survival": abs(revised["survival_factor"] - old["survival_factor"]),
    }


if __name__ == "__main__":
    results = json.loads((HERE/"results_main.json").read_text())
    out = {k: compare(results[k], results["step1"]["vS_GeV"]) for k in ("BM_A", "BM_B")}
    for key, row in out.items():
        print(key, "warnings", len(row["flagged"]), "max difference in JB", row["max_abs_change_JB"],
              "washout", row["I_washout_original"], row["I_washout_transformed"])
    (HERE/"washout_check.json").write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")
