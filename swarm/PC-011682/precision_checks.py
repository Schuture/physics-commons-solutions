#!/usr/bin/env python3
"""Checks on the electroweak reconstruction and SHiP boundary cells.

The reference matrix is built from the complex 3 by 2 mixing matrix at
60 decimal places, not from the trace-subtracted formula being tested.
"""

import mpmath as mp
import numpy as np
import audit_algebra as audit
import revision_checks as rev
import hnl_rates as hr
from small_splitting import symmetric_inputs
from window_reach import DATA, ETA, point_fisher, save


def check_splitting():
    rev.set_nufit(rev.IC19_HARDCODED)
    rows = []
    for order, eta in ETA.items():
        for M, u, dm in [
            (0.5, 1e-7, 0.0),
            (1.0, 3e-8, 5e-7),
            (1.0, 1e-7, 1e-4),
            (1.5, 1e-7, 10.0 ** (-8.25)),
            (1.5, 3e-8, 10.0 ** (-4.5)),
        ]:
            mu = dm / (1e9 * M)
            for x in [0.0, 0.7, np.pi / 4, np.pi / 2, 2.3]:
                y = hr.im_w_from_U2(order, M, u, mu=mu, re_w=x)
                Ms, _, gap2, rot = symmetric_inputs(order, M, mu, x, y, eta)
                with mp.workdps(60):
                    th, _, _, m4, m5 = audit.casas_ibarra_theta(
                        order, *map(mp.mpf, (M, mu, float(x), float(y), eta))
                    )
                    diag = mp.diag([m4, m5])
                    K = th.H * th
                    A = diag - (K * diag + diag * K.T) / 2
                    ev, V = mp.eighe(A * A.H)
                    ref = ev[1] - ev[0]
                    gap_error = float(abs(mp.mpf(gap2) / ref - 1))
                    array = lambda a: np.array(a.tolist(), dtype=complex)
                    # Projectors remove the arbitrary eigenvector phase.
                    p0 = array(V[:, 0] * V[:, 0].H)
                    p_error = float(np.linalg.norm(p0 - np.outer(rot[:, 0], rot[:, 0].conj())))
                    reconstruction = float(np.linalg.norm(rot @ np.diag(Ms) @ rot.T - array(A)) / M)
                    delta_ref_eV = float(1e9 * ref / (mp.sqrt(ev[1]) + mp.sqrt(ev[0])))
                rows.append(
                    dict(
                        order=order,
                        M_GeV=M,
                        U2=u,
                        DeltaM_eV=dm,
                        x=x,
                        DeltaM_sym_reference_eV=delta_ref_eV,
                        rel_gap2=gap_error,
                        projector=p_error,
                        relative_reconstruction=reconstruction,
                    )
                )
    maxima = {
        k: max(r[k] for r in rows) for k in ("rel_gap2", "projector", "relative_reconstruction")
    }
    assert max(maxima.values()) < 1e-11
    shifts = {}
    for label, params in [("IC19", rev.IC19_HARDCODED), ("IC24", rev.NUFIT60_IC24_SK)]:
        rev.set_nufit(params)
        shifts[label] = {}
        for order in ETA:
            masses = hr.light_masses_and_pmns(order, ETA[order])[0]
            shifts[label][order] = float(np.diff(masses[masses > 0]).item() * 1.0e9)
    rev.set_nufit(rev.IC19_HARDCODED)
    return dict(maxima=maxima, delta_EW_eV=shifts, cases=rows)


def detector():
    tests = [
        ("IC19", "IH", 0.50, 1.5, -5.5, -9.0),  # original low edge
        ("IC19", "IH", 0.50, 1.0, -5.5, -4.0),  # original high edge
        ("IC19", "IH", 0.50, 1.5, -7.0, -8.25),
        ("IC19", "IH", 0.50, 1.0, -7.0, -4.75),
        ("IC19", "NH", 0.50, 1.5, -7.0, -8.0),
        ("IC19", "NH", 0.50, 1.5, -7.0, -4.75),
        ("IC19", "IH", 1.35, 1.0, -7.0, -7.75),
        ("IC19", "IH", 1.35, 1.0, -7.0, -4.75),
        ("IC19", "NH", 1.00, 1.5, -7.0, -8.0),
        ("IC19", "NH", 1.00, 1.5, -7.0, -4.75),
        ("IC24", "IH", 1.35, 1.5, -7.0, -8.25),
        ("IC24", "IH", 1.35, 1.5, -7.0, -4.5),  # extra cell in IC24
        ("IC24", "NH", 1.00, 1.5, -7.0, -8.0),
        ("IC24", "NH", 1.00, 1.5, -7.0, -4.75),
    ]
    rows = []
    for label, order, eta, M, lu, ld in tests:
        rev.set_nufit(rev.IC19_HARDCODED if label == "IC19" else rev.NUFIT60_IC24_SK)
        u, dm = 10.0**lu, 10.0**ld
        values = []
        for n_p, n_true in [(32, 400), (64, 800), (128, 1600), (256, 1600)]:
            v = point_fisher(order, M, u, dm, eta, n_p=n_p, n_true=n_true)
            values.append(dict(n_p=n_p, n_true=n_true, **v))
        print(
            label,
            order,
            eta,
            M,
            lu,
            ld,
            [v["detector_pass"] for v in values],
            "SNR_Maj",
            [round(v["SNR_Maj"], 4) for v in values],
            flush=True,
        )
        rows.append(
            dict(dataset=label, order=order, M_GeV=M, eta_rad=eta, U2=u, dM_eV=dm, values=values)
        )
    rev.set_nufit(rev.IC19_HARDCODED)
    return rows


def nh_half_gev():
    """Finite-grid certificate. Even dropping CR, both SNR tests cannot pass."""
    with np.load(DATA / "fisher_maps.npz", allow_pickle=False) as f:
        m = np.flatnonzero(f["ship_M"] == 0.5).item()
        mask = f["ship_logU2"] <= -7.0
        sm, sd = (f["ship_" + s + "_NH"][m, mask, :] for s in ("sm", "sd"))
        lower = np.minimum(sm, sd)
        j, k = np.unravel_index(np.argmax(lower), lower.shape)
        maxmin = float(lower[j, k])
        return dict(
            eta_rad=0.5,
            M_GeV=0.5,
            order="NH",
            unmasked_cells=int(lower.size),
            max_of_min_SNR=maxmin,
            at_U2=float(10.0 ** f["ship_logU2"][mask][j]),
            at_dM_eV=float(10.0 ** f["ship_logdM"][k]),
            both_pass=int((lower >= 3).sum()),
        )


def main():
    small, nh = check_splitting(), nh_half_gev()
    print("Small splitting", small["maxima"])
    print("NH 0.5 GeV", nh)
    save("precision_checks.json", dict(splitting=small, nh_half_gev=nh, detector=detector()))


if __name__ == "__main__":
    main()
