#!/usr/bin/env python3
"""Check the 0.5 BAU decision at selected extremes of the matched grids.

Select the passing cell with largest combined error in each grid and, when
present, the failing cell with smallest error. Include the extra IC24 IH
upper splitting and the in-reach IH phase failure. Refine solver tolerances
and use twice as many x values. Taking every second x isolates the effect
of the solver settings from the effect of sampling.
"""

import json
import numpy as np
import bau_propagation as bp
import revision_checks as rev
from matched_bau import PARAMS, propagate, NX
from window_reach import DATA, ETA, save, point_fisher
from small_splitting import yield_b

REFINED = dict(rtol=1.0e-9, atol=1.0e-11, atol_mu=1.0e-17, z_cut_factor=14.0)


def read_rows(file):
    return json.loads((DATA / (file + ".json")).read_text())["rows"]


def targets():
    for label in PARAMS:
        for order in ETA:
            key = label + "_" + order
            rows = read_rows("cells_" + key)
            passed = [r for r in rows if r["pass_real"]]
            failed = [r for r in rows if not r["pass_real"]]
            chosen = [(max(passed, key=lambda r: r["real"]), "largest accepted error")]
            if failed:
                chosen.append((min(failed, key=lambda r: r["real"]), "smallest rejected error"))
            if key == "IC24_IH":
                edge = max(rows, key=lambda r: r["dM_eV"])
                if not any(edge is r for r, _ in chosen):
                    chosen.append((edge, "upper splitting"))
            for r, reason in chosen:
                yield label, r, reason
    yield (
        "IC19",
        next(
            r for r in read_rows("matched_examples") if r["order"] == "IH" and r["eta_rad"] == 1.52
        ),
        "IH phase failure",
    )


def phase_controls():
    """Recheck the original IH stress test independently of the direct SVD."""
    out = []
    rev.set_nufit(PARAMS["IC19"])
    for row in read_rows("phase_checks"):
        eta = row["eta_rad"]
        if not (eta == np.pi / 2 or (row["M_GeV"] == 1.0 and eta in (1.45, 1.52, 1.60))):
            continue
        bp._RATE_CACHE.clear()
        M, U2 = row["M_GeV"], row["U2"]
        mu = row["dM_eV"] / (M * 1.0e9)
        y = np.asarray(
            [
                yield_b("IH", M, mu, x, U2, eta, **REFINED)
                for x in np.linspace(0.0, np.pi, 24, endpoint=False)
            ]
        )
        out.append(
            dict(
                M_GeV=M,
                U2=U2,
                eta_rad=eta,
                dM_eV=row["dM_eV"],
                Y=y.tolist(),
                r24=float(y.std() / np.mean(abs(y))),
                r24_original=row["refined"]["r"],
            )
        )
        print("IH stress", M, U2, eta, out[-1]["r24_original"], out[-1]["r24"], flush=True)
    return out


def solar_controls():
    """Sensitivity of the two IC19 NH threshold examples to the solar input."""
    rev.set_nufit(rev.NUFIT60_IC19_EXACT)
    controls = []
    for label, row, why in targets():
        if label != "IC19" or row["order"] != "NH":
            continue
        bp._RATE_CACHE.clear()
        M, U2, dm, eta = [row[k] for k in ("M_GeV", "U2", "dM_eV", "eta_rad")]
        detector = point_fisher("NH", M, U2, dm, eta)
        value = propagate(
            "NH", M, U2, dm, eta, detector["CR_rel"] if detector["detector_pass"] else None
        )
        controls.append(
            dict(
                reason=why,
                index=row["index"],
                original=row["real"],
                detector=detector,
                at_s12_0307=value,
            )
        )
        print("IC19 NH solar check", row["index"], row["real"], value["real"], flush=True)
    return controls


def main():
    results = []
    try:
        for label, r, why in targets():
            rev.set_nufit(PARAMS[label])
            bp._RATE_CACHE.clear()
            ref = propagate(
                r["order"],
                r["M_GeV"],
                r["U2"],
                r["dM_eV"],
                r["eta_rad"],
                r["CR_rel"],
                n=2 * NX,
                **REFINED,
            )
            ys = np.asarray(ref["Yx"])[::2]
            terms = [val for k, val in ref["components"].items() if k != "x"]
            s12 = float(np.linalg.norm(terms + [np.std(ys) / abs(ref["Y0"])]))
            flip12 = bool(np.min(ys) < 0 < np.max(ys))
            accepted = s12 <= 0.5 and not flip12
            row = dict(
                dataset=label,
                reason=why,
                index=r.get("index"),
                original=r["real"],
                original_pass=r["pass_real"],
                refined_at_12=s12,
                refined_pass_at_12=accepted,
                solver_change=abs(s12 - r["real"]),
                sampling_change=abs(s12 - ref["real"]),
                refined=ref,
            )
            results.append(row)
            print(
                label,
                r["order"],
                r.get("index"),
                r["real"],
                s12,
                ref["real"],
                r["pass_real"],
                accepted,
                ref["pass_real"],
                flush=True,
            )
        controls = phase_controls()
        solar = solar_controls()
    finally:
        rev.set_nufit(PARAMS["IC19"])
        bp._RATE_CACHE.clear()
    save(
        "bau_stability.json",
        dict(
            solver=REFINED, n_x=2 * NX, rows=results, phase_controls=controls, solar_controls=solar
        ),
    )


if __name__ == "__main__":
    main()
