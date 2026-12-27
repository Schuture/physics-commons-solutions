#!/usr/bin/env python3
"""Two sensitivity checks on the archived analysis, using the same ED caches.

(1) Match the mean energy of the singlet ensemble to the thermal mixture.
(2) Record how each B low-frequency residual was averaged, so a common
    frequency center can be used for all spins and sizes.
Both original estimators are reconstructed as a check before writing a file.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent


def energies_and_A(cache, L):
    energies, scalar = {}, {}
    for key in cache.files:
        if key.startswith("diag_E_"):
            S = int(key.split("_S")[1])
            energies.setdefault(S, []).append(cache[key])
            scalar.setdefault(S, []).append(cache[key.replace("diag_E_", "diag_A_")])
    return ({s: np.concatenate(levels) for s, levels in energies.items()},
            {s: np.concatenate(entries) / math.sqrt(L) for s, entries in scalar.items()})


def match_energy(E, A, L, beta, archive):
    """Boltzmann-reweight only the S=0 sector. Use the same momentum subset."""
    def mean(energy, values, b, mult=1):
        w = np.exp(-b * (energy - np.min(energy))) * mult
        return (float(np.average(energy, weights=w)), float(np.average(values, weights=w)))

    spins = sorted(E)
    energies = np.concatenate([E[s] for s in spins])
    obs = np.concatenate([A[s] for s in spins])
    mult = np.concatenate([np.full(E[s].shape, 2*s+1) for s in spins])
    target, a_mix = mean(energies, obs, beta, mult)
    e_same, a_same = mean(E[0], A[0], beta)
    if not math.isclose(abs(a_mix-a_same), archive["dA_murthy"], abs_tol=1e-10):
        raise ValueError(f"Common-beta result differs at L={L}, beta={beta}")

    # d<E>/db = -Var(E), so a bracketed root is unique for nonconstant energies.
    def mismatch(b):
        return mean(E[0], A[0], b)[0] - target

    b0 = float(brentq(mismatch, -3., 3., xtol=1e-14))
    e0, a0 = mean(E[0], A[0], b0)
    if abs(e0-target) > 1e-10:
        raise ValueError("Mean energy match failed")
    return {"L": L, "beta": beta, "E_mix": target, "A_mix": a_mix,
            "E_singlet_common_beta": e_same, "A_singlet_common_beta": a_same,
            "beta_singlet": b0, "E_singlet_matched": e0, "A_singlet_matched": a0}


def log_density(levels, energy):
    """Direct Gaussian kernel sum. All retained bins have >=10 nearby levels."""
    h = np.clip(1.06 * np.std(levels) * len(levels)**(-0.2), 0.35, 1.)
    norm = math.sqrt(2*math.pi) * h
    return math.log(float(np.exp(-0.5*((levels-energy)/h)**2).sum()/norm))


def B_cg(S, d):
    """Closed CG product magnitude at rank two with |d|=2, as in Part I.3."""
    u = S + (1+d)/2
    return 6 * math.sqrt(4*u*u-4) * (u*u-0.25)**2 / math.prod(2*u+j for j in range(-2,3))


def low_window(cache, E, bi, row):
    """Rebuild B at d=2 in [1,3], including the sign and the order of averaging."""
    L, S = row["L"], row["S"]
    cg = -0.5 * math.log(B_cg(S, 2)/B_cg(S, -2))
    if not math.isclose(cg, row["cg_exact"], abs_tol=1e-12):
        raise ValueError("CG convention mismatch")
    p_vals = range(1, L//2)
    cblock = {}
    initial = []
    for p in p_vals:
        prefix = f"kms_b{bi}_B_S{S}"
        plus, minus = (prefix + f"_d{sign}2_k{p}" for sign in ("p", "m"))
        if plus + "_E" in cache:
            initial.append(cache[plus+"_E"])
        if plus+"_C" in cache and minus+"_C" in cache:
            cblock[p] = [np.mean(cache[key+"_C"].astype(float), axis=0)
                         for key in (minus, plus)]
    reference = float(np.mean(np.concatenate(initial)))
    omegas = cache["om_grid"].tolist()
    centers = []
    for omega in (1, 2, 3):
        queries = [(E[t], reference + a) for t in (S-2, S+2) for a in (omega, -omega)]
        counts = [int(np.count_nonzero(abs(e-x) <= .5)) for e, x in queries]
        entry = {"omega": omega, "counts": counts}
        if min(counts) >= 10:
            lm1, lm2, lp1, lp2 = (log_density(e, x) for e, x in queries)
            entropy = (lm1+lm2-lp1-lp2)/8
            logs = [None] * len(p_vals)
            for p, channels in cblock.items():
                vals = [c[omegas.index(a)] for c in channels for a in (omega, -omega)]
                if min(vals) > 0:
                    a, b, c, d = map(math.log, vals)
                    logs[p-1] = (a+b-c-d)/4
            entry.update({"entropy": entropy, "effective_by_momentum": logs})
        centers.append(entry)

    good = [c for c in centers if "entropy" in c]
    if len(good) != row["nW"]:
        raise ValueError(f"Frequency coverage differs at L={L}, S={S}, beta_index={bi}")
    block_means = []
    for p in p_vals:
        vals = [c["effective_by_momentum"][p-1]-c["entropy"]-cg
                for c in good if c["effective_by_momentum"][p-1] is not None]
        if vals:
            block_means.append(np.mean(vals))
    avg = float(np.mean(block_means))
    se = float(np.std(block_means) / math.sqrt(len(block_means)))
    checks = ((avg, row["neg_GamS_geom"]), (se, row["neg_GamS_se"]))
    if not all(math.isclose(a, b, abs_tol=1e-7) for a,b in checks):
        raise ValueError(f"Rerun differs at L={L}, S={S}, beta_index={bi}: {checks}")
    return {"L": L, "S": S, "reference_energy": reference, "cg": cg, "centers": centers}


def extract(ed_dir, archive):
    matched, windows = [], {"0.0": [], "0.1": []}
    for L in archive["Ls"]:
        with np.load(ed_dir / f"ed_L{L}.npz") as cache:
            if cache["lam"][0] != 3. or cache["L"][0] != L or cache["d_om_kms"][0] != 1.:
                raise ValueError(f"Unexpected ED metadata for {L}")
            E, A = energies_and_A(cache, L)
            for bi, beta in enumerate((0.0, 0.1)):
                if cache["betas_PR"][bi] != beta:
                    raise ValueError("Unrecognized temperature order")
                src = archive["diagonal_eth"][f"beta={beta}"]["rows"]
                entry, = (r for r in src if r["L"] == L)
                matched.append(match_energy(E, A, L, beta, entry))
                group = archive["kms_ds_nonzero"][f"B_b{beta}_loW_1_3"]
                for row in group["rows"]:
                    if row["L"] == L:
                        windows[str(beta)].append(low_window(cache, E, bi, row))
        print(f"Reproduced original scalar and available low-window B data for L={L}")
    return {"matched_energy": matched, "low_window_B": windows}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ed-dir", type=Path, default=Path("ed_cache"))
    p.add_argument("--out", type=Path, default=HERE/"review_checks.json")
    args = p.parse_args()
    archive = json.loads((HERE/"ed_fss_summary.json").read_text(encoding="utf-8"))
    out = extract(args.ed_dir, archive)
    args.out.write_text(json.dumps(out, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print("Saved", args.out)


if __name__ == "__main__":
    main()
