#!/usr/bin/env python3
"""Independent verification of the scaled-up PC-011566 library and Ji-relation test.

Imports no production analysis modules. Reconstructs pair energies from compact
binaries, checks mode deduplication, band membership, A4, chi_*, Ji bin integrals,
strict E < W domain adherence, and independently recomputes 1D Schrödinger levels
and avoided-crossing Delta_0 on every reported bistable TLS hit.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
import statistics
import struct
import zipfile
from pathlib import Path

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import minimize_scalar

LOW, HIGH = math.sqrt(8.0 / 3.0), math.sqrt(3.0)
U_LO, U_HI = 0.04, 0.16


def require(cond: bool, msg: str):
    if not cond:
        raise AssertionError(msg)


def close(a, b, desc: str, tol: float = 1e-6, atol: float = 1e-9):
    if not math.isclose(float(a), float(b), rel_tol=tol, abs_tol=atol):
        raise AssertionError(f"{desc} differs: {a} vs {b}")


def read_table(p: Path):
    with p.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def check_cbin_energy(raw: bytes, expected_model: int):
    d, n, model = struct.unpack_from("<iii", raw, 0)
    L, U, P, grms = struct.unpack_from("<dddd", raw, 12)
    require((d, n, model) == (3, 500, expected_model), f"header {(d, n, model)}")
    close(n / (L ** 3), 0.58, "rho")
    pos = np.frombuffer(raw, "<f8", count=n * d, offset=44).reshape(n, d)
    sig = np.frombuffer(raw, "<f8", count=n, offset=44 + 8 * n * d)
    i, j = np.triu_indices(n, 1)
    sij = 0.5 * (sig[i] + sig[j]) * (1.0 - 0.2 * np.abs(sig[i] - sig[j]))
    dr = pos[j] - pos[i]
    dr -= L * np.rint(dr / L)
    q = (dr ** 2).sum(axis=1) / (sij ** 2)
    qc = (1.75 if model == 2 else 1.25) ** 2
    q = q[q < qc]
    terms = ({-6: 1.0}, {-3: 1.0}, {-6: 4.0, -3: -4.0})[model]

    def deriv(x, k):
        return sum(c * math.prod(range(p - k + 1, p + 1)) * (x ** (p - k)) for p, c in terms.items())

    e = float(np.sum(deriv(q, 0) - deriv(qc, 0) - (q - qc) * deriv(qc, 1) - 0.5 * ((q - qc) ** 2) * deriv(qc, 2)))
    close(e, U, "reconstructed energy", tol=1e-8)
    return U / n


def hermite_gap_weight(raw_row: dict, lam: float, size: int = 500, pad: float = 0.30, alpha: float = 0.0):
    s = np.array([float(raw_row[f"s{k}"]) for k in range(13)])
    v = np.array([float(raw_row[f"V{k}"]) for k in range(13)])
    dv = np.array([float(raw_row[f"dV{k}"]) for k in range(13)])
    L = s[-1]
    dv[[0, -1]] = 0.0
    x = np.linspace(-pad * L, (1.0 + pad) * L, size)
    t = np.clip(np.searchsorted(s, x) - 1, 0, len(s) - 2)
    h = s[t + 1] - s[t]
    u = (x - s[t]) / h
    a = v[t]
    b = h * dv[t]
    c = 3.0 * (v[t + 1] - v[t]) - 2.0 * b - h * dv[t + 1]
    d = -2.0 * (v[t + 1] - v[t]) + b + h * dv[t + 1]
    y = a + u * (b + u * (c + u * d))
    left, right = x < 0.0, x > L
    y[left] = v[0] + max(0.5, c[0] / (h[0] ** 2)) * (x[left] ** 2)
    y[right] = v[-1] + max(0.5, (c[-1] + 3.0 * d[-1]) / (h[-1] ** 2)) * ((x[right] - L) ** 2)
    if alpha != 0.0:
        y = y + alpha * x
    y -= y.min()
    rate = (lam * (size - 1) / ((1.0 + 2.0 * pad) * L)) ** 2
    ev, psi = eigh_tridiagonal(y + rate, np.full(size - 1, -0.5 * rate),
                               select="i", select_range=(0, 1), lapack_driver="stebz")
    peak = int(np.argmax(np.where(left | right, -np.inf, y)))
    mass = float((psi[:peak] ** 2).sum())
    return float(ev[1] - ev[0]), min(mass, 2.0 - mass)


def independent_delta0(raw_row: dict, lam: float, size: int = 500):
    L = float(raw_row["s12"])
    v0, v1 = float(raw_row["V0"]), float(raw_row["V12"])
    a0 = -(v1 - v0) / L
    span = max(0.25, 2.5 * abs(a0) + 0.08)
    grid = np.linspace(a0 - span, a0 + span, 41)
    vals = [hermite_gap_weight(raw_row, lam, size=size, alpha=float(a))[0] for a in grid]
    bi = int(np.argmin(vals))
    lo, hi = float(grid[max(0, bi - 2)]), float(grid[min(len(grid) - 1, bi + 2)])
    res = minimize_scalar(lambda a: hermite_gap_weight(raw_row, lam, size=size, alpha=float(a))[0],
                          bounds=(lo, hi), method="bounded", options={"xatol": 1e-8})
    st = max(1e-5, (hi - lo) * 0.02)
    res2 = minimize_scalar(lambda a: hermite_gap_weight(raw_row, lam, size=size, alpha=float(a))[0],
                           bounds=(res.x - st, res.x + st), method="bounded", options={"xatol": 1e-10})
    return float(min(res.fun, res2.fun))


def verify_scaled(root: Path):
    data = root / "data"
    summary = json.loads((data / "scaled_summary.json").read_text())
    modes = read_table(data / "scaled_modes.csv")
    comp = read_table(data / "scaled_comparison.csv")
    hits = read_table(data / "scaled_tls_hits.csv")

    ens_files = sorted(data.glob("scaled_ens_*.json"))
    require(len(ens_files) == summary["n_ensembles"] == 7, "expected 7 scaled ensembles")

    tot_cfg = tot_modes = tot_uniq = tot_I = tot_band = 0
    raw_paths_by_label = {}

    with zipfile.ZipFile(data / "scaled_raw.zip") as z:
        for ef in ens_files:
            e = json.loads(ef.read_text())
            lbl = e["label"]
            model = e["model"]
            ncfg = e["n_cfg"]
            # Spot-check energy reconstruction on first, middle, last config in each ensemble
            check_ids = sorted({0, ncfg // 2, ncfg - 1})
            for ci in check_ids:
                check_cbin_energy(z.read(f"{lbl}/cfg_{ci:04d}.cbin"), model)

            em = [r for r in modes if r["label"] == lbl]
            require(len(em) == e["n_loc"], f"{lbl} mode count")
            uniq = [r for r in em if r["keep"] == "True"]
            require(len(uniq) == e["n_unique"], f"{lbl} unique count")
            uniq_pos = [r for r in uniq if r["chi_pos"] == "True"]
            close(statistics.median(float(r["chi"]) for r in uniq_pos), e["chi_c_med"], f"{lbl} chi_med")

            in_I = [r for r in uniq_pos if U_LO <= float(r["u"]) <= U_HI]
            band_I = [r for r in in_I if LOW <= float(r["x"]) <= HIGH]
            require(len(in_I) == e["n_in_I"], f"{lbl} n_in_I")
            require(len(band_I) == e["n_band_in_I"], f"{lbl} n_band_in_I")
            expected_slope = (HIGH / ((HIGH - LOW) * 0.10)) * (len(band_I) / len(in_I))
            close(expected_slope, e["f_c_band_per_u0"], f"{lbl} f_slope")

            n_fit = sum(float(r["omega_h"]) <= e["w_fit_hi"] for r in em)
            require(n_fit == e["cnt_fit"], f"{lbl} cnt_fit")
            close(5.0 * n_fit / (3.0 * e["N"] * ncfg * (e["w_fit_hi"] ** 5)), e["A4_dof"], f"{lbl} A4")

            # Verify raw path CSV
            raw_rows = list(csv.DictReader(io.StringIO(z.read(f"{lbl}/double_wells.csv").decode("ascii"))))
            raw_paths_by_label[lbl] = raw_rows
            ok_rows = [r for r in raw_rows if int(r["ok"]) == 1 and float(r["fperp_max"]) < 0.05 and float(r["Vb"]) < 50.0]
            require(len(ok_rows) == e["n_dw_ok"], f"{lbl} ok paths")

            tot_cfg += ncfg
            tot_modes += len(em)
            tot_uniq += len(uniq)
            tot_I += len(in_I)
            tot_band += len(band_I)

    require((tot_cfg, tot_modes, tot_uniq, tot_I, tot_band) ==
            (summary["n_cfg"], summary["n_loc"], summary["n_unique"], summary["n_in_I"], summary["n_band_in_I"]),
            "summary totals")

    # Verify EVERY row of scaled_comparison.csv satisfies strict Delta_min < E_lo < E_hi < W and exact Ji quadrature
    ens_map = {json.loads(ef.read_text())["label"]: json.loads(ef.read_text()) for ef in ens_files}
    for row in comp:
        e = ens_map[row["label"]]
        lam = float(row["Lambda"])
        W = lam * ((lam * e["chi_c_med"] / 96.0) ** (1.0 / 3.0))
        close(W, row["W"], f"{row['label']} W")
        E_lo, E_hi = float(row["E_lo"]), float(row["E_hi"])
        dmin = float(row["dmin_frac"]) * W
        require(dmin < E_lo < E_hi < W, f"domain violation in {row['label']} {lam} {row['bin']}")
        wbar = (lam * e["chi_c_med"] / 2.0) ** (1.0 / 3.0)
        f_slope = float(row["f_slope"])
        if f_slope == 0.0:
            close(0.0, row["n0_band"], "zero band prediction")
        else:
            def integrand(E):
                lwe = math.log(W / E)
                w0 = wbar * (lwe ** (1.0 / 3.0))
                u0 = w0 / e["w_D"]
                return (e["rho"] * math.log(2.0 * E / dmin) / (6.0 * lam * lwe * lwe)
                        * e["A4_dof"] * (w0 ** 4) * (f_slope * u0))
            val = quad(integrand, E_lo, E_hi, epsabs=1e-14, epsrel=1e-9)[0] / (E_hi - E_lo)
            close(val, row["n0_band"], f"Ji integral {row['label']} {lam} {row['bin']}", tol=1e-5)
            if row["ratio_1b"]:
                close(float(row["n0_direct_1b"]) / val, row["ratio_1b"], "ratio_1b", tol=1e-5)
        exp_val = e["n_cfg"] * (e["N"] / e["rho"]) * (E_hi - E_lo)
        close(exp_val, row["exposure"], "exposure", tol=1e-6)
        close(int(row["K_1b"]) / exp_val, row["n0_direct_1b"], "n0_direct_1b", tol=1e-6)

    # Independently recompute 1D Schrödinger gap, side weight, and exact avoided-crossing Delta_0 on EVERY hit!
    for h in hits:
        lbl = h["label"]
        pidx = int(h["path"])
        lam = float(h["Lambda"])
        raw_row = raw_paths_by_label[lbl][pidx]
        gap, wt = hermite_gap_weight(raw_row, lam, size=500)
        close(gap, h["gap500"], f"hit gap {lbl}/{pidx}", tol=2e-6, atol=1e-9)
        close(wt, h["weight500"], f"hit weight {lbl}/{pidx}", tol=1e-5, atol=1e-8)
        d0 = independent_delta0(raw_row, lam, size=500)
        close(d0, h["Delta0_exact"], f"hit Delta0 {lbl}/{pidx}", tol=2e-3, atol=1e-7)

    # Independently verify empirical nonparametric D_L(w0) table if present
    emp_path = data / "scaled_empirical_dos.csv"
    if emp_path.exists():
        emp_rows = read_table(emp_path)
        for er in emp_rows:
            e = ens_map[er["label"]]
            w_lo, w_hi = float(er["u0_lo"]) * e["w_D"], float(er["u0_hi"]) * e["w_D"]
            ws = [float(m["omega_h"]) for m in modes if m["label"] == er["label"]]
            cnt = sum(w_lo <= w <= w_hi for w in ws)
            require(cnt == int(er["n_h_in_u0"]), f"emp DOS count {er['label']}")
            dl_emp = cnt / (3.0 * e["N"] * e["n_cfg"] * (w_hi - w_lo))
            close(dl_emp, er["DL_emp"], f"DL_emp {er['label']}")

    print(f"VERIFIED SCALED LIBRARY: {tot_cfg} configs, {tot_uniq}/{tot_modes} distinct modes, "
          f"{tot_band}/{tot_I} band hits in I, {len(comp)} matched-bin rows (all strictly E < W), "
          f"{len(hits)} TLS hits independently re-solved with avoided-crossing Delta_0.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent)
    verify_scaled(parser.parse_args().root)
