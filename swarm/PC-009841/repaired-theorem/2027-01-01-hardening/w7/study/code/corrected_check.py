"""W9 corrected-site checks, including beyond the four-site truncation."""
from time import perf_counter
import argparse
import json
from pathlib import Path
import numpy as np

from bench import DATA, circuit, random
from common import pair, indices
from corrected import harmonics_corrected
from excursion import draw
from field import fit, parameters
from informative import Weights
from rect import frames, harmonics
from site_product import harmonics_sites


def all_masks():
    U = circuit(6, 0)
    R = U[:, :3]
    x = Weights(R, .5, .5, N=2)
    y = Weights(R, .5, .5, N=2, backend="corrected")
    difference = np.max(abs(x.all_degrees()[0]-y.all_degrees()[0]))
    assert difference < 1.e-11
    # Independent streams with identical seeds test the transition choices.
    T = draw(U, 3, .5, .5, 2, random(12, 6, 0), backend="subset")
    A = draw(U, 3, .5, .5, 2, random(12, 6, 0), backend="corrected")
    assert T == A
    return dict(max_error=difference, draw=A)


def large(h, N):
    m, k, a, v, degree = 18, 5, .25, 1., 6
    R = circuit(m, 0)[:, :k]
    seed = (1 << h)-1
    ix = indices(seed)
    active, inactive, _ = fit(R, pair(R), ix, parameters(a, v))
    parts = frames(R, ix, active, inactive, with_axes=True)
    sub = harmonics(ix, parts[0], N, 4)
    t = perf_counter()
    corr4 = harmonics_corrected(ix, parts, N, degree, 4)
    assert np.max(abs(sub-corr4[:3])) < 1.e-10
    print("four sites", h, perf_counter()-t, flush=True)
    corr = corr4 if h <= 4 else harmonics_corrected(ix, parts, N, degree, h)
    print("all sites", h, perf_counter()-t, flush=True)
    explicit = harmonics_sites(ix, parts, N, degree)
    print("explicit", h, perf_counter()-t, flush=True)
    assert np.max(abs(corr-explicit)) < 1.e-10
    assert np.max(abs(corr[:3]-corr4[:3])) < 1.e-10
    if h == 5:
        assert abs(corr[-1, -1]-corr4[-1, -1]) > 1.e-12
    return dict(m=m, k=k, alpha=a, nu=v, h=h, N=N, degree=degree,
                subset_error=np.max(abs(sub-corr4[:3])),
                site_error=np.max(abs(corr-explicit)),
                four_sites=corr4[:, -1].tolist(), all_sites=corr[:, -1].tolist(),
                omitted_at_degree6=corr[-1, -1]-corr4[-1, -1])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--fast", action="store_true")
    args = p.parse_args()
    results = [large(h, 2) for h in (2, 3, 4)]
    if not args.fast:
        results.append(large(5, 3))
    d = dict(test_masks=results, complete_table=all_masks())
    s = json.dumps(d, indent=2)
    if not args.fast:
        (args.data/"corrected.json").write_text(s+"\n")
    print(s)
