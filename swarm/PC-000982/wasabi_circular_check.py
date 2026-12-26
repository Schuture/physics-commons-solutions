"""Check section 3 with a separate set of leading circular Kerr fluxes.

The default is offline. To regenerate the compact central-value table, use
--extract PATH with the unmodified SMRfluxdata2025_36x36.data from the
WaSABI revision specified below. No Wolfram Language code is executed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from scipy.interpolate import RectBivariateSpline

from circular_targets import circular_window
from kerr_geodesics import kerr_isco

BASE = Path(__file__).resolve().parent
PACKED = BASE / "ref_data/wasabi_kerr_circular.json"
OUTPUT = BASE / "data/wasabi_circular_check.json"
REVISION = "44ac36f3c592f666c6d410851d33b7c1a05d0f08"
SOURCE = ("https://github.com/BlackHolePerturbationToolkit/WaSABI/blob/"
          + REVISION + "/InspiralModels/sf_data/1SF_Flux/Kerr_Circ/SMRfluxdata2025_36x36.data")
BLOB = "97eae47fd0b80978912457c5d161c3ec85251704"


def extract(path):
    """Read central values in the order printed. Keep double precision."""
    raw = path.read_bytes()
    # A checkout may normalize the upstream CRLF line endings.
    crlf = raw.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
    header = f"blob {len(crlf)}\0".encode()
    if hashlib.sha1(header + crlf).hexdigest() != BLOB:
        raise ValueError("Input data differ from the cited WaSABI revision.")
    text = path.read_text().replace("\\\n", "")
    text = re.sub(r"\x60[\d.]+", "", text).replace("*^", "e")
    text = re.sub(r"\s", "", text)
    rows = re.findall(r'<\|"a"->([^,]+),"r"->([^,]+),"inf"->Around\[([^,]+),[^]]+\],'
                      r'"hor"->Around\[([^,]+),[^]]+\]\|>', text)
    if len(rows) != 36**2:
        raise ValueError("Unexpected WaSABI source table format or length.")
    return dict(source=SOURCE, git_blob=BLOB, license="MIT, see WaSABI-LICENSE",
                attribution="Black Hole Perturbation Toolkit, WaSABI. Central values only.",
                columns=["a", "r", "flux_inf", "flux_hor"],
                rows=[list(map(float, row)) for row in rows])


def interpolation_matrix(nodes, values):
    """Barycentric Lagrange evaluation, including exact node hits."""
    gap = nodes[:, None]-nodes[None, :]
    np.fill_diagonal(gap, 1.)
    weights = 1/np.prod(gap, axis=1)
    diff = np.atleast_1d(values)[:, None]-nodes[None, :]
    on_node = diff == 0.
    matrix = weights/np.where(on_node, 1., diff)
    matrix = np.where(on_node.any(axis=1)[:, None], on_node, matrix)
    return matrix/matrix.sum(axis=1, keepdims=True)


def transform(rows):
    """Use the spin and radial variables and flux scalings in 0PAKerr.m."""
    a, p, inf, hor = np.asarray(rows, dtype=float).T
    x = np.log1p(-a)
    y = np.sqrt(np.array([kerr_isco(ai) for ai in a])/p)
    order = np.lexsort((y, x))
    X, Y, I, H = (v[order].reshape(36, 36)
                  for v in (x, y, p**5*inf, p**7.5*hor))
    if np.ptp(X, axis=1).max() > 1.e-12 or np.ptp(Y, axis=0).max() > 1.e-12:
        raise ValueError("Expected a tensor-product table in the WaSABI coordinates.")
    return X[:, 0], np.mean(Y, axis=0), I, H


def evaluate(transformed, a, radii, method):
    x, y, inf, hor = transformed
    u = np.log1p(-a)
    v = np.sqrt(kerr_isco(a)/radii)
    if not (x[0] <= u <= x[-1] and y[0] <= v.min() <= v.max() <= y[-1]):
        raise ValueError("Extrapolation outside the supplied table.")
    if method == "barycentric":
        sx = interpolation_matrix(x, u)
        sy = interpolation_matrix(y, v)
        i = sy @ (sx @ inf).ravel()
        h = sy @ (sx @ hor).ravel()
    elif method == "cubic":
        i, h = (RectBivariateSpline(x, y, field).ev(u, v) for field in (inf, hor))
    else:
        raise ValueError(method)
    return i/radii**5, h/radii**7.5


def compare(table, verbose=True):
    transformed = transform(table["rows"])
    local = json.loads((BASE / "data/circular_convergence.json").read_text())
    results = {}
    for key, rows in local["points"].items():
        a = float(key)
        p = np.array([r["p"] for r in rows])
        modes = np.asarray([r["dE_inf_hor_by_l_from_2"] for r in rows])
        tests = []
        for method in ("barycentric", "cubic"):
            inf, hor = evaluate(transformed, a, p, method)
            ref = inf + hor
            sample = [dict(p=p0, dE_tot0=value) for p0, value in zip(p, ref)]
            r = circular_window(a, sample, compare_snap=False, finite_difference=False)["one_year"]
            pct = 100*r["abs_delta_F1_over_F0"]
            diff = {str(lm): float(np.max(abs(modes[:, :lm-1].sum(axis=(1,2))/ref-1)))
                    for lm in (5, 7, 10)}
            inside = (p >= kerr_isco(a)+.50) & (p <= r["p_i"])
            observed_diff = {
                str(lm): float(np.max(abs(modes[inside, :lm-1].sum(axis=(1, 2))/ref[inside]-1)))
                for lm in (5, 7, 10)}
            if verbose:
                print(f"a={a:+.1f} {method} allowed={pct:.8f}% max |F_SN/F_ref-1|={diff}")
            tests.append(dict(method=method, allowed_percent=pct, p_i=r["p_i"],
                              S_fixed_time=r["S_fixed_time"], max_rel_total_flux=diff,
                              max_rel_at_nodes_on_inspiral=observed_diff,
                              sample_fluxes=[[float(r0),float(i),float(h)]
                                             for r0,i,h in zip(p,inf,hor)]))
        results[key] = tests
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract", type=Path, help="Optional original WaSABI data file.")
    args = parser.parse_args()
    if args.extract:
        source = extract(args.extract)
        PACKED.write_text(json.dumps(source, allow_nan=False) + "\n")
    out = compare(json.loads(PACKED.read_text()))
    OUTPUT.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
