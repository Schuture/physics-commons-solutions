"""Recheck the reviewers' points and sample the gap using the submitted grids.

For comparison only. These finite grid solves use the submitted discretization
(including a stopping tolerance in the primal). See scan_growth.py for refinement.
"""
import csv
from pathlib import Path
from solve_pc009453 import (
    d_rozanov, solve_herglotz_faraday_primal_dual, solve_vac_sheet_min_d,
)


def main():
    with Path(__file__).with_name("table_review_baseline.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["w1", "w2", "eps", "sigma", "far_dual_over_roz", "far_primal_over_roz",
                         "primal_max_r2", "sheet_over_roz", "gap_pct_over_dual"])
        for w2, eps, grid in [(2, .1, [.7]), (5, .01, [.6]), (1.2, .01, [.9]),
                              (2, .01, sorted({k / 10 for k in range(2, 31)} |
                                             {k / 100 for k in range(55, 100, 10)}))]:
            dr = d_rozanov(1., w2, eps)
            for sigma in grid:
                h = solve_herglotz_faraday_primal_dual(1., w2, eps, sigma)
                lower = h["d_dual_cert"]
                row = [1, w2, eps, sigma, lower / dr, h["d_primal"] / dr, h["max_r2"]]
                if w2 == 2 and eps == .01:
                    sheet = solve_vac_sheet_min_d(1., w2, eps, sigma, lower)
                    row.extend([sheet / dr, 100 * (sheet / lower - 1)])
                else:
                    row.extend(["", ""])
                writer.writerow(row)
                f.flush()
                print(*row, flush=True)


if __name__ == "__main__":
    main()
