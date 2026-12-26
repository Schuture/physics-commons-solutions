#!/usr/bin/env python3
"""Print the numerical tables, compare with solution.md (--check), or refresh data rows (--write)."""
import argparse
import json
import math
from pathlib import Path
import re

from review_checks import explicit_residue, verify

HERE = Path(__file__).resolve().parent


def read(filename):
    return json.loads((HERE / filename).read_text())


def line(*cells):
    return "| " + " | ".join(map(str, cells)) + " |"


def status(r, key="status"):
    return f"`{r[key]}`"


def double_status(r):
    return status(r, "status_min") + "/" + status(r, "status_max")


def basis(r):
    return f"({r['N1']},{r['N2']})"


def pole_pair(r, digits=5):
    return f"{r['val']:.4f} ({r['ratio']:.{digits}f})"


def endpoint_pair(r, kind, digits):
    key = "exact_inf" if kind == "min" else "exact_thresh"
    # At lambda = 0 the upper reference is exactly zero under T(4) = 0.
    # Avoid displaying the finite-precision evaluation of sin(pi).
    ref = 0.0 if kind == "max" and r["lam"] == 0 else r[key]
    return f"{r['boot_' + kind]:.{digits}f} ({ref:.{digits}f})"


def tables():
    ev = read("exact_verification.json")
    br = read("bootstrap_results.json")
    supp = read("supplemental_results.json")
    review = read("review_results.json")
    diag = verify(review, verbose=False)
    out = {key: [] for key in ("1", "2", "3", "4", "5", "6", "7", "8", "8a", "8b", "8c", "9", "10", "11")}

    # The independent analytic derivative and mp.diff must agree for every scan.
    for coupling, entries in ev["exact_gB2_table"].items():
        for sB, saved in entries.items():
            ref = explicit_residue(sB, coupling)
            if not math.isclose(ref, saved, rel_tol=1e-13):
                raise ValueError(f"Mismatch in reference at {coupling}, {sB}")
    for suite, key in (
        ("A_conv_gB2", "exact"), ("A_scan_gB2", "exact"), ("A_1D_LHC", "exact_no_LHC"),
        ("B_scan_gB2", "exact_1404"), ("B_conv_gB2", "exact_1404"), ("C_finiteN_gB2", "exact_inf")
    ):
        for r in br[suite]:
            exact = ev["exact_gB2_table"][str(r["lam"])][str(r.get("sB", 2.0))]
            if (not math.isclose(r[key], exact, rel_tol=1e-13)
                    or not math.isclose(r["val"] / exact, r["ratio"], rel_tol=1e-13)):
                raise ValueError(f"Mismatch in {suite} at {r['lam']}")

    k2 = {r["lam"]: r for r in ev["theorem2_kernel_checks"]}
    for suite, point in ((br["A_scan_polefree_T43"], "4_3"),
                         (br["B_scan_polefree_T43"], "4_3"),
                         (supp["S2_polefree_T2"], "2")):
        for r in suite:
            ref = k2[r["lam"]]
            for endpoint in ("inf", "thresh"):
                if not math.isclose(r["exact_" + endpoint], ref["T_" + endpoint + "_at_" + point],
                                    rel_tol=1e-13, abs_tol=1e-35):
                    raise ValueError(f"Mismatch at lambda={r['lam']}, s={point}, endpoint={endpoint}")
    for r in (supp["S3_theorem4_convergence"] + supp["S4_finiteN_oos_all_lam"]
              + [supp["S6_lam05_N10_odd_refined"]]):
        exact = explicit_residue(2, r["lam"])
        if (not math.isclose(r["exact_inf"], exact, rel_tol=1e-13)
                or not math.isclose(r["val"] / exact, r["ratio"], rel_tol=1e-13)):
            raise ValueError(f"Mismatch in supplemental pole reference at {r['lam']}")
    for r in ev["theorem1_kernel_checks"]:
        lam = r["lam"]
        extra = ["—"] * 3
        if lam in k2:
            a = k2[lam]
            hi = a["T_thresh_at_4_3"] if lam else 0.
            extra = [f"{a['K_inf_at_4_3']:.6f}", f"{a['cauchy_rel_err']:.2e}",
                     f"$[{a['T_inf_at_4_3']:.6f}, {hi:.6f}]$"]
        out["1"].append(line(f"{lam:.2f}", f"{r['K_at_sB']:.1e}", f"{r['Kp_at_sB']:.1e}",
                             f"{r['c']:.6f}", f"{r['cauchy_rel_err']:.2e}",
                             f"{r['min_K_over_Sconj']:.4f}", f"{r['max_phase_err']:.2e}", *extra))

    adj = {(r["lam"], r["N"]): r for r in ev["exact_1404_finite_N_Adj_residual"]}
    for lam in sorted({k[0] for k in adj}):
        a, b = adj[lam, 10], adj[lam, 100]
        out["2"].append(line(f"{lam:.2f}", f"{a['j0']:.4f}", f"{a['viol_Adj_4plus']:.3e}",
                             f"{b['viol_Adj_4plus']:.3e}", f"{b['N2_times_viol']:.2f}"))

    for r in br["A_conv_gB2"]:
        out["3"].append(line(f"{r['lam']:.2f}", r["N_max"], r["M_grid"], f"{r['val']:.7f}",
                             f"{r['exact']:.7f}", f"{r['ratio']:.8f}", f"{r['os_viol']:+.2e}", status(r)))
    scan = br["A_scan_gB2"]
    for lam in sorted({r["lam"] for r in scan}):
        entries = sorted([r for r in scan if r["lam"] == lam], key=lambda r: r["sB"])
        out["4"].append(line(f"{lam:.2f}", *map(pole_pair, entries)))

    s2 = {r["lam"]: r for r in supp["S2_polefree_T2"]}
    for r in br["A_scan_polefree_T43"]:
        lam = r["lam"]
        extra = [endpoint_pair(s2[lam], kind, 5) for kind in ("min", "max")] if lam in s2 else ["—"]*2
        out["5"].append(line(f"{lam:.2f}", endpoint_pair(r, "min", 5), endpoint_pair(r, "max", 5), *extra))
    for r in br["A_1D_LHC"]:
        out["6"].append(line(f"{r['lam']:.2f}", f"{r['val']:.4f}", f"{r['exact_no_LHC']:.4f}",
                             f"{r['ratio']:.3f}", f"{r['os_viol']:+.2e}", status(r)))

    for r in br["B_scan_gB2"]:
        worst = f"{r['os_viol_I']:+.2e} ({r['os_worst_m']}, {r['os_worst_s']:.4g})"
        out["7"].append(line(f"{r['lam']:.2f}", f"{r['val']:.4f}", f"{r['exact_1404']:.4f}",
                             f"{r['ratio']:.5f}", worst, f"{r['os_min_ImA']:+.1e}",
                             f"{r['max_non_arg2_coeff']:.2e}", status(r)))
    b2 = br["B_conv_gB2"] + [r for r in review["rows"] if r["role"] == "comparison"]
    if any(r["lam"] == 0.35 for r in b2):
        # Include the corresponding Table 7 baseline for this added sequence.
        b2.extend(dict(r, N1=8, N2=4, m_max=10, M_s=100, K_th=48)
                  for r in br["B_scan_gB2"] if r["lam"] == 0.35)
    for r in sorted(b2, key=lambda r: (r["lam"], r["N1"])):
        out["8"].append(line(f"{r['lam']:.2f}", basis(r), r["m_max"], r["M_s"], r["K_th"],
                             f"{r['val']:.4f}", f"{r['ratio']:.5f}", f"{r['os_viol_I']:+.2e}",
                             f"{r['os_min_ImA']:+.1e}", f"{r['max_non_arg2_coeff']:.2e}", status(r)))

    for r, d in sorted(zip(review["rows"], diag), key=lambda rd: (rd[0]["lam"], rd[0]["N1"])):
        if r["role"] == "waves":
            worst = f"{r['os_viol_I']:+.2e} ({r['os_worst_m']}, {r['os_worst_s']:.4g})"
            out["8c"].append(line(f"{r['lam']:.2f}", basis(r), pole_pair(r),
                                  f"{d['fit']['os_viol_I']:+.2e}", f"{d['test']['within_cutoff']:+.2e}",
                                  worst, f"{r['os_min_ImA']:+.2e}", f"{status(r)} ({r['iterations']})"))
            continue
        if r["role"] not in ("review", "control"):
            continue
        lam = f"{r['lam']:.2f}"
        cutoffs = f"({r['m_max']},{r['M_s']},{r['K_th']})"
        out["8a"].append(line(lam, basis(r), cutoffs, f"{r['val']:.4f}", f"{r['exact_1404']:.4f}",
                              f"{r['ratio']:.5f}", f"{r['os_viol_I']:+.2e}",
                              f"({r['os_worst_m']},{r['os_worst_s']:.2f})", f"{r['os_min_ImA']:+.2e}",
                              f"{status(r)} ({r['iterations']})"))
        if r["role"] != "review":
            continue
        out["8b"].append(line(lam, f"{d['fit']['os_viol_I']:+.2e}", f"{d['fit80']['os_viol_I']:+.2e}",
                              f"{d['test']['within_cutoff']:+.2e}",
                              f"{d['test']['os_viol_I']:+.2e}", *(f"{v:+.5e}" for v in d["fixed_pair"][1:])))
    for r in br["B_scan_polefree_T43"]:
        out["9"].append(line(f"{r['lam']:.2f}", endpoint_pair(r, "min", 4),
                             f"{r['violI_min']:+.2e} / {r['non2_min']:.1e}", endpoint_pair(r, "max", 4),
                             f"{r['violI_max']:+.2e} / {r['non2_max']:.1e}", double_status(r)))

    c2 = {r["N"]: r for r in br["C_finiteN_polefree_lam05"]}
    for r in br["C_finiteN_gB2"]:
        extra = ["—", "—"]
        if r["lam"] == 0.5:
            a = c2[r["N"]]
            extra = [f"$[{a['min_TI']:.4f}, {a['max_TI']:.4f}]$", double_status(a)]
        out["10"].append(line(f"{r['lam']:.2f}", r["N"], f"{r['C_d']:.2f}", pole_pair(r),
                              status(r), *extra))
    for r in supp["S4_finiteN_oos_all_lam"]:
        violations = [f"{r['os_viol_' + c]:+.1e}" for c in ("I", "A", "s", "a")]
        out["11"].append(line(f"{r['lam']:.2f}", r["N"], pole_pair(r, 4), *violations, status(r)))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="fail if any saved table rows differ")
    mode.add_argument("--write", action="store_true", help="replace the data rows in solution.md")
    args = parser.parse_args()
    content = tables()
    if not (args.check or args.write):
        for key, rows in content.items():
            print(f"Table {key}\n" + "\n".join(rows) + "\n")
        return
    filename = HERE / "solution.md"
    source = filename.read_text().splitlines()
    changed = []
    for key, rows in content.items():
        caption, = [i for i, ln in enumerate(source) if re.match(rf"^\*\*Table {key}\b", ln)]
        header = next(i for i in range(caption + 1, len(source)) if source[i].startswith("|"))
        start = end = header + 2
        while end < len(source) and source[end].startswith("|"):
            end += 1
        if any(x.count("|") != source[header].count("|") for x in [source[header+1], *rows]):
            raise SystemExit(f"Inconsistent column count in Table {key}")
        if source[start:end] != rows:
            changed.append(key)
            source[start:end] = rows
    if args.write:
        filename.write_text("\n".join(source) + "\n")
        print("Updated tables", ", ".join(changed) or "(none)")
    elif changed:
        raise SystemExit("Mismatch in tables " + ", ".join(changed))
    else:
        print(f"All {len(content)} tables agree with the results and coefficient checks.")


if __name__ == "__main__":
    main()
