#!/usr/bin/env python3
"""Reproducible non-GPU audit and reanalysis for PC-009997 (B -> rho l nu).

Combines three public datasets (no GPU ensembles required):
  1. arXiv:2501.00903 (PRL 134, 161901 (2025)): anc/{params.dat, me_V.dat, me_A.dat}
     Single-ensemble Nf=2+1 C13 (a=0.11403 fm, m_pi=316.6 MeV).
  2. arXiv:2611.21112 (Nov 2026): anc/{qcfit_ensemble_data.h5, fit_results.h5}
     Four-ensemble continuum/physical-mass rho scattering (84 K-matrix models).
  3. arXiv:1503.05534 (JHEP 08 (2016) 098): anc/Brho_LCSR.json
     BSZ light-cone sum rules for B -> rho form factors with full covariance.
  4. arXiv:1807.08357 (PRD 98, 074502 (2018)): anc/BWII.dat
     BWII parameters on the same C13 ensemble.

Run (1 CPU core):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-009997/analyze_pc009997.py
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
from pathlib import Path

import h5py
import numpy as np
import sympy as sp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

# ---------------------------------------------------------------------------
# Physical & C13 lattice constants (from 2501.00903 supp Table I, III & 2611.21112)
# ---------------------------------------------------------------------------
HC_MEV_FM = 197.3269804
L_C13 = 32
A_C13_FM = 0.11403
AINV_GEV = HC_MEV_FM / (A_C13_FM * 1000.0)  # 1.730483 GeV

AMB_LAT = 3.0696
AMBS_LAT = 3.0956
AMB1_LAT = 3.3275
AMPI_LAT = 0.18295
ATP_V_LAT = (AMB_LAT + AMPI_LAT) ** 2
AT0_V_LAT = 6.0
ATP_A_LAT = (AMBS_LAT + AMPI_LAT) ** 2
AT0_A_LAT = 6.5

ZV_UU = 0.7903
ZV_BB = 9.500
ZV_TOT = math.sqrt(ZV_UU * ZV_BB)  # 2.7400456...

# Physical masses (GeV) for BSZ/BGL comparison (matching 1503.05534 Table tab:Res & 2611.21112)
MB_PHYS = 5.27934
MBSTAR_PHYS = 5.32471
MB1_PHYS = 5.7261
MPI_PHYS = 0.13957039
MRHO_PHYS = 0.77526
META_S_PHYS = 0.6885
MU_2611_GEV = 1.0
MPI_C13_GEV = 0.3166
META_S_C13_GEV = 0.6718

# 1503.05534 BSZ pole masses (GeV)
MR_BSZ = {"A0": 5.279, "V": 5.325, "A1": 5.724, "A12": 5.724}
# 2605.26213 b->u susceptibilities (Table tab:X) & outer parameters (Table tab:outer)
CHI_BU = {"V": 5.827e-4, "A0": 1.603e-2, "A1": 2.345e-4, "A12": 2.345e-4}
KAPPA_I_BRHO = 1.5
OUTER_BV = {
    "V": (3, 3, 1, 3),
    "A0": (3, 3, 1, 2),
    "A1": (1, 1, 1, 3),
    "A12": (1, 1, 2, 3),
}

P_REP = {0: (0, 0, 0), 1: (0, 0, 1), 2: (0, 1, 1), 3: (1, 1, 1)}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Parsers
# ---------------------------------------------------------------------------
def parse_params(path: Path):
    lines = path.read_text().splitlines()
    names, vals = [], []
    for l in lines[:10]:
        p = l.split()
        names.append(p[0])
        vals.append(float(p[1]))
    vals = np.array(vals, dtype=float)
    cov = np.zeros((10, 10), dtype=float)
    idx = {n: i for i, n in enumerate(names)}
    for l in lines[10:]:
        p = l.split()
        cov[idx[p[0]], idx[p[1]]] = float(p[2])
    return names, vals, cov


def parse_me(path: Path):
    txt = path.read_text()
    blocks = [b.strip() for b in txt.split("=" * 96) if b.strip()]
    rows = []
    for b in blocks:
        lines = [l.strip() for l in b.splitlines() if l.strip()]
        inc = re.search(r"include\s*=\s*(\w+)", lines[0]).group(1)
        m = re.search(
            r"\\vec\{P\} = \\frac\{2\\pi\}\{L\} \(([-\d,]+)\)\s*"
            r"\\Lambda = (\S+)\s*r = (\d+)\s*n = (\d+)\s*"
            r"\\vec\{p\}_B = \\frac\{2\\pi\}\{L\} \(([-\d,]+)\)\s*\\mu = (\d+)",
            lines[1],
        )
        P = tuple(int(x) for x in m.group(1).split(","))
        Lam = m.group(2).replace("_", "")
        r = int(m.group(3))
        n = int(m.group(4))
        pB = tuple(int(x) for x in m.group(5).split(","))
        mu = int(m.group(6))
        aics = re.findall(r"AIC:\s+(-?\d+\.\d+)\((\d+)\)", b)

        def pv(s, e):
            return float(s), int(e) * 10.0 ** (-len(s.split(".")[1]))

        c3_v, c3_e = pv(*aics[0])
        r_v, r_e = pv(*aics[1])
        val, estat = (c3_v, c3_e) if inc == "c3" else (r_v, r_e)
        # 2501.00903 supp Eq. (37)
        esys = max(abs(r_v - c3_v), math.sqrt(abs(r_e**2 - c3_e**2)))
        etot = math.sqrt(estat**2 + esys**2)
        rows.append(
            dict(
                inc=inc, P=P, Lam=Lam, r=r, n=n, pB=pB, mu=mu,
                c3=c3_v, c3e=c3_e, rat=r_v, rate=r_e,
                val=val, estat=estat, esys=esys, etot=etot,
            )
        )
    return rows


def load_c13_spectrum(h5_path: Path):
    with h5py.File(h5_path, "r") as f:
        labels = [x.decode() for x in f["label"][:]]
        nE = f["nE"][:]
        E_all = f["E"][:]
        cov_all = f["cov"][:].reshape(57, 57)
    c13_idx, c13_keys = [], []
    idx = 0
    for l, n in zip(labels, nE):
        if "ens_c13" in l:
            parts = l.split("|")
            P = tuple(int(x) for x in parts[0][3:].split(","))
            Lam = parts[1][4:]
            for k in range(n):
                c13_idx.append(idx + k)
                c13_keys.append((sum(x * x for x in P), Lam, k + 1, float(E_all[idx + k])))
        idx += n
    E_vec = E_all[c13_idx]
    cov = cov_all[np.ix_(c13_idx, c13_idx)]
    E_map = {(k[0], k[1], k[2]): k[3] for k in c13_keys}
    return c13_keys, E_vec, cov, E_map


# ---------------------------------------------------------------------------
# Ewald-split moving-frame Lüscher zeta function & irrep cot(phi)
# ---------------------------------------------------------------------------
_NG_CACHE = {}
_GL_NODES, _GL_WEIGHTS = np.polynomial.legendre.leggauss(48)


def _get_ng(nmax: int):
    if nmax not in _NG_CACHE:
        rng = np.arange(-nmax, nmax + 1)
        nx, ny, nz = np.meshgrid(rng, rng, rng, indexing="ij")
        _NG_CACHE[nmax] = np.stack([nx.ravel(), ny.ravel(), nz.ravel()], axis=1).astype(float)
    return _NG_CACHE[nmax]


def _real_sph_rY(l: int, m: int, x, y, z):
    if l == 0 and m == 0:
        return np.full_like(x, 1.0 / math.sqrt(4.0 * math.pi), dtype=complex)
    if l == 2:
        if m == 0:
            return 0.25 * math.sqrt(5.0 / math.pi) * (2.0 * z**2 - x**2 - y**2)
        if m == 1:
            return -0.5 * math.sqrt(15.0 / (2.0 * math.pi)) * z * (x + 1j * y)
        if m == -1:
            return 0.5 * math.sqrt(15.0 / (2.0 * math.pi)) * z * (x - 1j * y)
        if m == 2:
            return 0.25 * math.sqrt(15.0 / (2.0 * math.pi)) * (x + 1j * y) ** 2
        if m == -2:
            return 0.25 * math.sqrt(15.0 / (2.0 * math.pi)) * (x - 1j * y) ** 2
    raise ValueError(f"Unsupported ({l}, {m})")


def zeta_lm_d(l: int, m: int, d_vec, gamma: float, q2: float, Lam: float = 1.0, nmax: int = 5):
    d = np.asarray(d_vec, dtype=float)
    d2 = float(np.dot(d, d))
    n = _get_ng(nmax)
    if d2 > 0.0:
        dhat = d / math.sqrt(d2)
        v = n - 0.5 * d
        vp = np.dot(v, dhat)
        r = (v - np.outer(vp, dhat)) + np.outer(vp / gamma, dhat)
    else:
        r = n
    r2 = np.sum(r * r, axis=1)
    term1 = np.sum(_real_sph_rY(l, m, r[:, 0], r[:, 1], r[:, 2]) * np.exp(-Lam * (r2 - q2)) / (r2 - q2))
    term2 = 0.0
    if l == 0 and m == 0:
        s = 0.0
        pq = 1.0
        ft = 1.0
        for k in range(35):
            s += pq * (Lam ** (k - 0.5)) / (ft * (k - 0.5))
            pq *= q2
            ft *= k + 1
        term2 = (gamma / math.sqrt(4.0 * math.pi)) * (math.pi**1.5) * s
    w_all = _get_ng(nmax)
    w = w_all[np.any(w_all != 0, axis=1)]
    if d2 > 0.0:
        dhat = d / math.sqrt(d2)
        wp = np.dot(w, dhat)
        gw = (w - np.outer(wp, dhat)) + np.outer(gamma * wp, dhat)
        phase = np.exp(-1j * math.pi * np.dot(w, d))
    else:
        gw = w
        phase = np.ones(len(w))
    gw2 = np.sum(gw * gw, axis=1)
    wYl = _real_sph_rY(l, m, gw[:, 0], gw[:, 1], gw[:, 2])
    u_max = math.sqrt(Lam)
    u = 0.5 * u_max * (_GL_NODES + 1.0)
    wu = 0.5 * u_max * _GL_WEIGHTS
    t = u * u
    val3 = 0.0j
    for ti, ui, wi in zip(t, u, wu):
        if ti < 1e-12:
            continue
        val3 += (2.0 * ui * wi) * np.sum(
            phase * wYl * (ti ** (-1.5 - l)) * np.exp(ti * q2 - (math.pi**2) * gw2 / ti)
        )
    return term1 + term2 + (1j**l) * gamma * (math.pi ** (1.5 + l)) * val3


def w_lm(l: int, m: int, d_vec, gamma: float, q2: float, Lam: float = 1.0, nmax: int = 5):
    q = math.sqrt(q2)
    return zeta_lm_d(l, m, d_vec, gamma, q2, Lam=Lam, nmax=nmax) / (
        gamma * (math.pi**1.5) * (q ** (l + 1))
    )


def cot_phi_irrep(P_int, Lam_irrep: str, aE: float, Lam_ew: float = 1.0, nmax: int = 5) -> float:
    P2 = sum(x * x for x in P_int)
    aP2 = P2 * (2.0 * math.pi / L_C13) ** 2
    a_s = aE * aE - aP2
    sr = math.sqrt(a_s)
    k = math.sqrt(a_s / 4.0 - AMPI_LAT**2)
    gamma = aE / sr
    q2 = (k * L_C13 / (2.0 * math.pi)) ** 2
    w00 = w_lm(0, 0, P_int, gamma, q2, Lam=Lam_ew, nmax=nmax).real
    if P2 == 0:
        return float(w00)
    w20 = w_lm(2, 0, P_int, gamma, q2, Lam=Lam_ew, nmax=nmax)
    if P2 == 1:
        coef = 2.0 / math.sqrt(5.0) if Lam_irrep == "A2" else -1.0 / math.sqrt(5.0)
        return float((w00 + coef * w20).real)
    w21 = w_lm(2, 1, P_int, gamma, q2, Lam=Lam_ew, nmax=nmax)
    w2m1 = w_lm(2, -1, P_int, gamma, q2, Lam=Lam_ew, nmax=nmax)
    w22 = w_lm(2, 2, P_int, gamma, q2, Lam=Lam_ew, nmax=nmax)
    w2m2 = w_lm(2, -2, P_int, gamma, q2, Lam=Lam_ew, nmax=nmax)
    s310 = math.sqrt(3.0 / 10.0)
    M = np.array(
        [
            [-w20 / math.sqrt(5.0) + s310 * (w22 + w2m2), -1j * s310 * (w22 - w2m2), -s310 * (w21 - w2m1)],
            [-1j * s310 * (w22 - w2m2), -w20 / math.sqrt(5.0) - s310 * (w22 + w2m2), 1j * s310 * (w21 + w2m1)],
            [-s310 * (w21 - w2m1), 1j * s310 * (w21 + w2m1), 2.0 * w20 / math.sqrt(5.0)],
        ],
        dtype=complex,
    ) + w00 * np.eye(3)
    if P2 == 2:
        axes = {
            "B1": np.array([0.0, 1.0, 1.0]) / math.sqrt(2.0),
            "B2": np.array([0.0, -1.0, 1.0]) / math.sqrt(2.0),
            "B3": np.array([1.0, 0.0, 0.0]),
        }
        v = axes[Lam_irrep]
        return float((v @ M @ v).real)
    if P2 == 3:
        v = (
            np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
            if Lam_irrep == "A2"
            else np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
        )
        return float((v @ M @ v).real)
    raise ValueError((P_int, Lam_irrep))


def cot_delta_bw(s: float, mR: float, g: float, r02: float = 0.0) -> float:
    k = math.sqrt(s / 4.0 - AMPI_LAT**2)
    sr = math.sqrt(s)
    gam = (g**2 / (6.0 * math.pi)) * (k**3) / s
    if r02 != 0.0:
        kR = math.sqrt(mR**2 / 4.0 - AMPI_LAT**2)
        gam *= (1.0 + r02 * kR**2) / (1.0 + r02 * k**2)
    return (mR**2 - s) / (sr * gam)


def solve_state_direct(P_int, Lam_irrep: str, E_guess: float, mR: float, g: float, r02: float = 0.0):
    P2 = sum(x * x for x in P_int)
    aP2 = P2 * (2.0 * math.pi / L_C13) ** 2

    def h(E):
        return cot_phi_irrep(P_int, Lam_irrep, E) - cot_delta_bw(E * E - aP2, mR, g, r02)

    E = E_guess
    eps = 1e-6
    for _ in range(40):
        f0 = h(E)
        df = (h(E + eps) - h(E - eps)) / (2.0 * eps)
        E -= float(np.clip(f0 / df, -0.01, 0.01))
        if abs(f0) < 1e-11:
            break
    s = E * E - aP2
    sr = math.sqrt(s)
    k = math.sqrt(s / 4.0 - AMPI_LAT**2)
    cph = cot_phi_irrep(P_int, Lam_irrep, E)
    dcph = (cot_phi_irrep(P_int, Lam_irrep, E + eps) - cot_phi_irrep(P_int, Lam_irrep, E - eps)) / (2.0 * eps)
    cd = cot_delta_bw(s, mR, g, r02)
    dcd = (cot_delta_bw((E + eps) ** 2 - aP2, mR, g, r02) - cot_delta_bw((E - eps) ** 2 - aP2, mR, g, r02)) / (2.0 * eps)
    dphi = dcph / (1.0 + cph**2)
    ddel = -dcd / (1.0 + cd**2)
    assert dphi + ddel > 0.0, f"Non-positive slope for {(P_int, Lam_irrep)}: {dphi}, {ddel}"
    sind = 1.0 / math.sqrt(1.0 + cd**2)
    # |H_FV| = ll * |F|  where ll = sqrt(R_n) * |T/k| / sqrt(8) (verified = 1.0000 in free limit)
    ll = math.sqrt(2.0 * E * k / (16.0 * math.pi * sr * (dphi + ddel))) * (16.0 * math.pi * sr * sind / k**2) / math.sqrt(8.0)
    return dict(E=E, s=s, sr=sr, k=k, dphi=dphi, ddel=ddel, sind=sind, ll=ll, delta_deg=math.degrees(math.atan2(1.0, cd)))


def build_smooth_k3_splines(c13_keys):
    """Build smooth splines of k^3 * cot_phi(E) (pole-free at threshold) for fast joint fits."""
    splines = {}
    for P2, Lam, n, E0 in c13_keys:
        aP2 = P2 * (2.0 * math.pi / L_C13) ** 2
        E_th = math.sqrt(4.0 * AMPI_LAT**2 + aP2)
        E_lo = max(E_th + 0.004, E0 - 0.025)
        E_hi = E0 + 0.025
        Es = np.linspace(E_lo, E_hi, 121)
        P_int = P_REP[P2]
        # Note: cot_phi(E) has simple poles where phi(E) = pi*m, so split by using sin/cos or atan2(-1, cot_phi)
        # Better: k^3 * cot_phi still has poles where phi=pi*m; use 201-pt unwrapped arctan2(-k^3, k^3*cot_phi)!
        # Actually use Pade-free representation: f(E) = atan2(-1, cot_phi(E)) on non-uniform grid dense near E_th!
        ts = np.linspace(0.0, 1.0, 121)
        Es = E_lo + (E_hi - E_lo) * (ts**1.5)
        vals = np.array([cot_phi_irrep(P_int, Lam, float(e)) for e in Es])
        phis = np.unwrap(np.arctan2(-1.0, vals))
        splines[(P2, Lam, n)] = CubicSpline(Es, phis)
    return splines


def solve_state_spline(splines, P2, Lam, n, E0, mR, g, r02=0.0):
    sp_phi = splines[(P2, Lam, n)]
    aP2 = P2 * (2.0 * math.pi / L_C13) ** 2

    def del_fn(s):
        d = math.atan2(1.0, cot_delta_bw(s, mR, g, r02))
        return d + math.pi if d < 0.0 else d

    m_int = round((float(sp_phi(E0)) + del_fn(E0 * E0 - aP2)) / math.pi)
    target = m_int * math.pi
    E = E0
    eps = 1e-6
    for _ in range(30):
        f0 = float(sp_phi(E)) + del_fn(E * E - aP2) - target
        df = float(sp_phi(E, 1)) + (del_fn((E + eps) ** 2 - aP2) - del_fn((E - eps) ** 2 - aP2)) / (2.0 * eps)
        E -= float(np.clip(f0 / df, -0.008, 0.008))
        if abs(f0) < 1e-12:
            break
    s = E * E - aP2
    sr = math.sqrt(s)
    k = math.sqrt(s / 4.0 - AMPI_LAT**2)
    dphi = float(sp_phi(E, 1))
    ddel = (del_fn((E + eps) ** 2 - aP2) - del_fn((E - eps) ** 2 - aP2)) / (2.0 * eps)
    sind = math.sin(del_fn(s))
    ll = math.sqrt(2.0 * E * k / (16.0 * math.pi * sr * (dphi + ddel))) * (16.0 * math.pi * sr * sind / k**2) / math.sqrt(8.0)
    return dict(E=E, s=s, sr=sr, k=k, dphi=dphi, ddel=ddel, sind=sind, ll=ll)


# ---------------------------------------------------------------------------
# Kinematics & z-expansion helpers
# ---------------------------------------------------------------------------
def zval(q2: float, tp: float, t0: float) -> float:
    return (math.sqrt(tp - q2) - math.sqrt(tp - t0)) / (math.sqrt(tp - q2) + math.sqrt(tp - t0))


def dot4(u, v) -> float:
    return float(u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3])


def eps_vec(P_int, Lam: str, r: int, aE: float, sr: float):
    aP = np.array(P_int, dtype=float) * 2.0 * math.pi / L_C13
    P2 = sum(x * x for x in P_int)
    if P2 == 0:
        e = np.zeros(3)
        e[r - 1] = 1.0
        return np.array([0.0, e[0], e[1], e[2]])
    if P2 == 1:
        hat = np.array([0.0, 0.0, 1.0]) if Lam == "A2" else (np.array([1.0, 0.0, 0.0]) if r == 1 else np.array([0.0, 1.0, 0.0]))
    elif P2 == 2:
        hat = {
            "B1": np.array([0.0, 1.0, 1.0]) / math.sqrt(2.0),
            "B2": np.array([0.0, -1.0, 1.0]) / math.sqrt(2.0),
            "B3": np.array([1.0, 0.0, 0.0]),
        }[Lam]
    elif P2 == 3:
        hat = (
            np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
            if Lam == "A2"
            else (np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0) if r == 1 else np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0))
        )
    Pmag = float(np.linalg.norm(aP))
    if abs(float(np.dot(hat, aP))) > 1e-10:
        return np.array([Pmag / sr, *(aE / sr) * hat])
    return np.array([0.0, *hat])


def K_A(P4, pB4, eps4, sr: float):
    s = sr * sr
    q4 = pB4 - P4
    q2 = dot4(q4, q4)
    lam = (AMB_LAT**2 - s - q2) ** 2 - 4.0 * s * q2
    eq = dot4(eps4, q4)
    v_long = (pB4 + P4) - ((AMB_LAT**2 - s) / q2) * q4
    KA0 = 2.0 * sr * (eq / q2) * q4
    if abs(lam) < 1e-10:
        KA12 = np.zeros(4)
        KA1 = (AMB_LAT + sr) * (eps4 - (eq / q2) * q4)
    else:
        KA12 = (16.0 * AMB_LAT * s * eq / lam) * v_long
        KA1 = (AMB_LAT + sr) * (eps4 - (eq / q2) * q4 - eq * (AMB_LAT**2 - s - q2) / lam * v_long)
    return KA0, KA1, KA12, q2


def build_VA(Vrows, Arows, pub_vals, states_dict, z_ord=1, s_slope=False, exact_all_s=False):
    nf = z_ord + 1 + (1 if s_slope else 0)
    XV = np.zeros((len(Vrows), nf))
    yV = np.zeros(len(Vrows))
    eV = np.zeros(len(Vrows))
    mR_ref = pub_vals[0]
    for i, row in enumerate(Vrows):
        P2 = sum(x * x for x in row["P"])
        st = states_dict[(P2, row["Lam"], row["n"])]
        aP = np.array(row["P"], dtype=float) * 2.0 * math.pi / L_C13
        apB = np.array(row["pB"], dtype=float) * 2.0 * math.pi / L_C13
        aEB = math.sqrt(AMB_LAT**2 + float(np.dot(apB, apB)))
        q2 = (aEB - st["E"]) ** 2 - float(np.dot(apB - aP, apB - aP))
        z = zval(q2, ATP_V_LAT, AT0_V_LAT)
        pole = 1.0 / (1.0 - q2 / AMBS_LAT**2)
        for j in range(z_ord + 1):
            XV[i, j] = st["ll"] * pole * (z**j)
        if s_slope:
            XV[i, z_ord + 1] = st["ll"] * pole * (st["s"] - mR_ref**2)
        yV[i] = row["val"]
        eV[i] = row["etot"]

    XA = np.zeros((len(Arows), 3 * nf))
    yA = np.zeros(len(Arows))
    eA = np.zeros(len(Arows))
    for i, row in enumerate(Arows):
        P2 = sum(x * x for x in row["P"])
        st = states_dict[(P2, row["Lam"], row["n"])]
        aP = np.array(row["P"], dtype=float) * 2.0 * math.pi / L_C13
        P4 = np.array([st["E"], *aP])
        apB = np.array(row["pB"], dtype=float) * 2.0 * math.pi / L_C13
        pB4 = np.array([math.sqrt(AMB_LAT**2 + float(np.dot(apB, apB))), *apB])
        ep = eps_vec(row["P"], row["Lam"], row["r"], st["E"], st["sr"])
        KA0, KA1, KA12, q2 = K_A(P4, pB4, ep, st["sr"])
        z = zval(q2, ATP_A_LAT, AT0_A_LAT)
        p0 = 1.0 / (1.0 - q2 / AMB_LAT**2)
        p1 = 1.0 / (1.0 - q2 / AMB1_LAT**2)
        mu = row["mu"]
        FA_pub = (
            KA0[mu] * p0 * (pub_vals[4] + pub_vals[5] * z)
            + KA1[mu] * p1 * (pub_vals[6] + pub_vals[7] * z)
            + KA12[mu] * p1 * (pub_vals[8] + pub_vals[9] * z)
        )
        sgn = 1.0 if FA_pub >= 0.0 else -1.0
        if exact_all_s:
            c12_s = 8.0 * AMB_LAT * st["sr"] / (AMB_LAT**2 - st["s"])
            for j in range(z_ord + 1):
                XA[i, j] = sgn * st["ll"] * KA0[mu] * (q2 / AMB_LAT**2) * p0 * (z**j)
                XA[i, nf + j] = sgn * st["ll"] * KA1[mu] * p1 * (z**j)
                XA[i, 2 * nf + j] = sgn * st["ll"] * (KA12[mu] + c12_s * KA0[mu]) * p1 * (z**j)
            if s_slope:
                ds = st["s"] - mR_ref**2
                XA[i, z_ord + 1] = sgn * st["ll"] * KA0[mu] * (q2 / AMB_LAT**2) * p0 * ds
                XA[i, nf + z_ord + 1] = sgn * st["ll"] * KA1[mu] * p1 * ds
                XA[i, 2 * nf + z_ord + 1] = sgn * st["ll"] * (KA12[mu] + c12_s * KA0[mu]) * p1 * ds
        else:
            for fi, (K, p) in enumerate([(KA0[mu], p0), (KA1[mu], p1), (KA12[mu], p1)]):
                off = fi * nf
                for j in range(z_ord + 1):
                    XA[i, off + j] = sgn * st["ll"] * K * p * (z**j)
                if s_slope:
                    XA[i, off + z_ord + 1] = sgn * st["ll"] * K * p * (st["s"] - mR_ref**2)
        yA[i] = row["val"]
        eA[i] = row["etot"]
    return XV, yV, eV, XA, yA, eA


def wls(X, y, e, C_row=None):
    w = 1.0 / (e * e)
    H = (X.T * w) @ X
    g = (X.T * w) @ y
    if C_row is None:
        b = np.linalg.solve(H, g)
        cov = np.linalg.inv(H)
    else:
        p = len(g)
        KKT = np.zeros((p + 1, p + 1))
        KKT[:p, :p] = H
        KKT[:p, p] = C_row
        KKT[p, :p] = C_row
        rhs = np.zeros(p + 1)
        rhs[:p] = g
        sol = np.linalg.solve(KKT, rhs)
        b = sol[:p]
        cov = np.linalg.inv(KKT)[:p, :p]
    chi2 = float(np.sum(w * (y - X @ b) ** 2))
    return b, cov, chi2


# ---------------------------------------------------------------------------
# Pole & residue c_rho / k_rho for elastic P-wave Breit-Wigner / K-matrix
# ---------------------------------------------------------------------------
def pole_and_ck_bw(mR: float, gK: float, mpi: float, r02: float = 0.0):
    """Find RSII pole of T(s) = gK^2 k^2 / ((mR^2 - s) - i gK^2 k^3/(16 pi sqrt(s))) (with optional BWII factor)."""
    def k_fn(s):
        k = np.sqrt(s / 4.0 - mpi**2 + 0j)
        if k.imag > 0 or (k.imag == 0 and k.real < 0):
            k = -k
        return k

    kR2 = mR**2 / 4.0 - mpi**2

    def bw_fac(k):
        return 1.0 if r02 == 0.0 else (1.0 + r02 * kR2) / (1.0 + r02 * k**2)

    def denom(s):
        k = k_fn(s)
        return (mR**2 - s) - 1j * (gK**2 / (16.0 * math.pi)) * (k**3) / np.sqrt(s) * bw_fac(k)

    s = (mR - 0.05 * mR * 1j) ** 2
    for _ in range(60):
        f0 = denom(s)
        eps = 1e-8 * (1.0 + abs(s))
        df = (denom(s + eps) - denom(s - eps)) / (2.0 * eps)
        s -= f0 / df
        if abs(f0) < 1e-14:
            break
    k = k_fn(s)
    eps = 1e-7 * (1.0 + abs(s))
    df = (denom(s + eps) - denom(s - eps)) / (2.0 * eps)
    num = (gK**2) * (k**2) * bw_fac(k)
    c2 = -num / df
    c = np.sqrt(c2)
    if c.real < 0:
        c = -c
    return np.sqrt(s), k, c, c / k


def r_terms_2611(mpi_fm: float, meta_fm: float):
    mpi_p = MPI_PHYS * 1000.0 / HC_MEV_FM
    meta_p = META_S_PHYS * 1000.0 / HC_MEV_FM
    mu_fm = MU_2611_GEV * 1000.0 / HC_MEV_FM
    return {
        "2": (mpi_fm**2 - mpi_p**2) / mpi_p**2,
        "3": (mpi_fm**3 - mpi_p**3) / mpi_p**3,
        "2log": (mpi_fm**2 / mpi_p**2) * math.log(mpi_fm**2 / mu_fm**2) - math.log(mpi_p**2 / mu_fm**2),
        "4log": (mpi_fm**4 / mpi_p**4) * math.log(mpi_fm**2 / mu_fm**2) - math.log(mpi_p**2 / mu_fm**2),
        "eta": (meta_fm**2 - meta_p**2) / meta_p**2,
    }


def eval_2611_model(params, labels, cov, rdict, mpi_fm: float):
    m_idx = labels.index("m_rho,phys")
    mR = float(params[m_idx])
    gm = np.zeros(len(params))
    gm[m_idx] = 1.0
    g_idx = labels.index("g_rho,phys")
    g_p = float(params[g_idx])
    g2 = g_p**2
    gg2 = np.zeros(len(params))
    gg2[g_idx] = 2.0 * g_p
    for i, (p, lab) in enumerate(zip(params, labels)):
        if lab.startswith("c_mrho,"):
            key = lab.split(",")[1]
            mR += float(p) * rdict[key]
            gm[i] = rdict[key]
        elif lab.startswith("c_g,"):
            key = lab.split(",")[1]
            g2 += float(p) * rdict[key]
            gg2[i] = rdict[key]
    assert g2 > 0.0, "Negative g^2 encountered"
    gK = math.sqrt(g2)
    ggK = gg2 / (2.0 * gK)
    sr, k, c, ck = pole_and_ck_bw(mR, gK, mpi_fm)
    dm = 1e-6
    dg = 1e-6
    sr_m1, _, _, ck_m1 = pole_and_ck_bw(mR + dm, gK, mpi_fm)
    sr_m0, _, _, ck_m0 = pole_and_ck_bw(mR - dm, gK, mpi_fm)
    sr_g1, _, _, ck_g1 = pole_and_ck_bw(mR, gK + dg, mpi_fm)
    sr_g0, _, _, ck_g0 = pole_and_ck_bw(mR, gK - dg, mpi_fm)

    def err(gv):
        return float(math.sqrt(max(0.0, float(gv @ cov @ gv))))

    g_re = ((sr_m1 - sr_m0) / (2 * dm)).real * gm + ((sr_g1 - sr_g0) / (2 * dg)).real * ggK
    g_im = ((sr_m1 - sr_m0) / (2 * dm)).imag * gm + ((sr_g1 - sr_g0) / (2 * dg)).imag * ggK
    g_ck = ((abs(ck_m1) - abs(ck_m0)) / (2 * dm)) * gm + ((abs(ck_g1) - abs(ck_g0)) / (2 * dg)) * ggK
    return dict(
        mR=mR, mR_e=err(gm), gK=gK, gBW=gK * math.sqrt(3.0 / 8.0),
        gBW_e=err(math.sqrt(3.0 / 8.0) * ggK),
        sr_re=float(sr.real), sr_im=float(sr.imag), re_e=err(g_re), im_e=err(g_im),
        ck_re=float(ck.real), ck_im=float(ck.imag), ck_abs=float(abs(ck)), ck_e=err(g_ck),
    )


# ---------------------------------------------------------------------------
# BGL outer functions (2605.26213 Eq. eq:outerBGL & Tables tab:X, tab:outer)
# ---------------------------------------------------------------------------
def bgl_phi(ff: str, q2: float, s_plus: float, s_minus: float, s0: float, Q2: float = 0.0) -> float:
    a, b, c, d = OUTER_BV[ff]
    chi = CHI_BU[ff]
    if ff == "V":
        K = 24.0 * s_plus
    elif ff == "A0":
        K = 16.0
    elif ff == "A1":
        K = 24.0 / s_plus
    elif ff == "A12":
        K = 12.0 / (s_plus - s_minus) ** 2
    else:
        raise ValueError(ff)
    pref = math.sqrt(KAPPA_I_BRHO / (K * math.pi * chi))
    sqp = math.sqrt(s_plus - q2)
    sq0 = math.sqrt(s_plus - s0)
    sqm = math.sqrt(s_plus - s_minus)
    sqs = math.sqrt(s_plus)
    sqQ = math.sqrt(s_plus + Q2)
    return (
        pref
        * ((s_plus - q2) / (s_plus - s0)) ** 0.25
        * (sqp + sq0)
        * (s_plus - q2) ** (a / 4.0)
        * (sqp + sqm) ** (b / 2.0)
        * (sqp + sqs) ** (-(c + 3))
        * ((sqp + sqs) / (sqp + sqQ)) ** d
    )


def blaschke_z(q2: float, pole_m: float | None, s_plus: float, s0: float) -> float:
    if pole_m is None:
        return 1.0
    return zval(q2, s_plus, pole_m**2)


def fit_bgl_norm(ff: str, q2_pts, f_vals, s_plus, s_minus, s0, pole_m, order=2):
    """Fit B(q2)*phi(q2)*F(q2) = sum_{n=0}^order alpha_n z(q2)^n and return ||alpha||^2."""
    zs = np.array([zval(q, s_plus, s0) for q in q2_pts])
    ys = np.array([blaschke_z(q, pole_m, s_plus, s0) * bgl_phi(ff, q, s_plus, s_minus, s0) * fv for q, fv in zip(q2_pts, f_vals)])
    V = np.vstack([zs**n for n in range(order + 1)]).T
    alpha, *_ = np.linalg.lstsq(V, ys, rcond=None)
    return alpha, float(np.sum(alpha**2))


# ---------------------------------------------------------------------------
# Main analysis
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default=".tmp/lat-excl/papers")
    parser.add_argument("--out-dir", default="submission/PC-009997/data")
    args = parser.parse_args()

    dd = Path(args.data_dir)
    od = Path(args.out_dir)
    od.mkdir(parents=True, exist_ok=True)

    p_params = dd / "2501.00903/anc/params.dat"
    p_meV = dd / "2501.00903/anc/me_V.dat"
    p_meA = dd / "2501.00903/anc/me_A.dat"
    p_qcfit = dd / "2611.21112/anc/qcfit_ensemble_data.h5"
    p_fitres = dd / "2611.21112/anc/fit_results.h5"
    p_lcsr = dd / "1503.05534/anc/Brho_LCSR.json"
    p_bwii = dd / "1807.08357/anc/BWII.dat"

    input_sha256 = {
        str(p.relative_to(dd)): sha256_file(p)
        for p in [p_params, p_meV, p_meA, p_qcfit, p_fitres, p_lcsr, p_bwii]
    }

    names, pub_vals, pub_cov = parse_params(p_params)
    Vrows = parse_me(p_meV)
    Arows = parse_me(p_meA)
    c13_keys, E_c13_vec, cov_c13, E_c13_map = load_c13_spectrum(p_qcfit)
    cov_c13_inv = np.linalg.inv(cov_c13)
    Linv_c13 = np.linalg.inv(np.linalg.cholesky(cov_c13))

    # Parse 1807.08357 BWII.dat
    bwii_txt = p_bwii.read_text()
    bwii_m = float(re.search(r"^mR\s+([0-9.eE+-]+)", bwii_txt, re.M).group(1))
    bwii_g = float(re.search(r"^g\s+([0-9.eE+-]+)", bwii_txt, re.M).group(1))
    bwii_r02 = float(re.search(r"^r02\s+([0-9.eE+-]+)", bwii_txt, re.M).group(1))

    # =======================================================================
    # MODULE 1: Exact symbolic & numerical audit of arXiv:2501.00903
    # =======================================================================
    mB_s, srs, q2s, A0s, A1s, A2s, A12s = sp.symbols("mB sr q2 A0 A1 A2 A12", positive=True)
    lam_s = (mB_s**2 - srs**2 - q2s) ** 2 - 4 * srs**2 * q2s
    A12_expr = ((mB_s + srs) ** 2 * (mB_s**2 - srs**2 - q2s) * A1s - lam_s * A2s) / (16 * mB_s * srs**2 * (mB_s + srs))
    A2_of_A12 = sp.solve(sp.Eq(A12s, A12_expr), A2s)[0]
    A3_true = ((mB_s + srs) / (2 * srs)) * A1s - ((mB_s - srs) / (2 * srs)) * A2_of_A12
    A3_flip = ((mB_s + srs) / (2 * srs)) * A1s + ((mB_s - srs) / (2 * srs)) * A2_of_A12
    cond_true = sp.simplify((A0s - A3_true).subs(q2s, 0))
    cond_flip = sp.simplify((A0s - A3_flip).subs(q2s, 0))
    assert sp.simplify(cond_true - (A0s - 8 * mB_s * srs / (mB_s**2 - srs**2) * A12s)) == 0
    assert sp.simplify(cond_flip - (A0s - (mB_s + srs) / srs * A1s + 8 * mB_s * srs / (mB_s**2 - srs**2) * A12s)) == 0

    ax_cov = pub_cov[4:, 4:]
    evals, evecs = np.linalg.eigh(ax_cov)
    v0 = evecs[:, 0]
    if v0[1] < 0:
        v0 = -v0
    c1_2m = (AMB_LAT + 2.0 * AMPI_LAT) / (2.0 * AMPI_LAT)
    c12_2m = 8.0 * AMB_LAT * (2.0 * AMPI_LAT) / (AMB_LAT**2 - 4.0 * AMPI_LAT**2)
    w_bug = np.array([0.0, 1.0, 0.0, -c1_2m, 0.0, c12_2m])
    w_bug_unit = w_bug / np.linalg.norm(w_bug)
    bug_dot = float(w_bug @ pub_vals[4:])
    bug_std = float(math.sqrt(max(0.0, float(w_bug @ ax_cov @ w_bug))))
    v0_diff = float(np.linalg.norm(v0 - w_bug_unit))

    z0_A = zval(0.0, ATP_A_LAT, AT0_A_LAT)
    sr_pub, k_pub, c_pub, ck_pub = pole_and_ck_bw(pub_vals[0], pub_vals[1] / math.sqrt(3.0 / 8.0), AMPI_LAT)
    c12_mR = 8.0 * AMB_LAT * pub_vals[0] / (AMB_LAT**2 - pub_vals[0] ** 2)
    c12_sr_pole = 8.0 * AMB_LAT * sr_pub / (AMB_LAT**2 - sr_pub**2)
    c12_s040 = 8.0 * AMB_LAT * 0.40 / (AMB_LAT**2 - 0.40**2)
    c12_s059 = 8.0 * AMB_LAT * 0.59 / (AMB_LAT**2 - 0.59**2)

    def ff_pub_at_0(off):
        gv = np.zeros(10)
        gv[off] = 1.0
        gv[off + 1] = z0_A
        return float(gv @ pub_vals), gv

    A0_0_p, gA0_0 = ff_pub_at_0(4)
    A1_0_p, gA1_0 = ff_pub_at_0(6)
    A12_0_p, gA12_0 = ff_pub_at_0(8)
    viol_mR = float((gA0_0 - c12_mR * gA12_0) @ pub_vals)
    viol_mR_e = float(math.sqrt(max(0.0, float((gA0_0 - c12_mR * gA12_0) @ pub_cov @ (gA0_0 - c12_mR * gA12_0)))))
    viol_2m = float((gA0_0 - c12_2m * gA12_0) @ pub_vals)
    viol_2m_e = float(math.sqrt(max(0.0, float((gA0_0 - c12_2m * gA12_0) @ pub_cov @ (gA0_0 - c12_2m * gA12_0)))))

    # Check 2501 params.dat pole matches paper ak_rho = 0.1394(14) - i0.00920(30), ac_rho = 1.290(39) - i0.198(17)
    assert abs(k_pub.real - 0.1394) < 0.001 and abs(k_pub.imag + 0.00920) < 0.0002
    assert abs(c_pub.real - 1.290) < 0.01 and abs(c_pub.imag + 0.198) < 0.005

    audit_2501 = {
        "sympy_true_constraint": str(cond_true),
        "sympy_flipped_sign_constraint": str(cond_flip),
        "ax_cov_eigenvalues": [float(x) for x in evals],
        "zero_mode_v0": [float(x) for x in v0],
        "w_bug_unit": [float(x) for x in w_bug_unit],
        "norm_v0_minus_w_bug_unit": v0_diff,
        "w_bug_dot_a": bug_dot,
        "sqrt_w_bug_C_w_bug": bug_std,
        "c1_at_2mpi": c1_2m,
        "c12_at_2mpi": c12_2m,
        "c12_at_mR": c12_mR,
        "c12_at_sr_pole": [float(c12_sr_pole.real), float(c12_sr_pole.imag)],
        "c12_inv_range_lattice_s": {
            "at_0.40": 1.0 / c12_s040,
            "at_0.59": 1.0 / c12_s059,
            "frac_variation": (1.0 / c12_s040 - 1.0 / c12_s059) / (1.0 / c12_s040),
        },
        "z_A_at_0": z0_A,
        "pub_f_at_0_unscaled": {
            "A0": [A0_0_p, float(math.sqrt(gA0_0 @ pub_cov @ gA0_0))],
            "A1": [A1_0_p, float(math.sqrt(gA1_0 @ pub_cov @ gA1_0))],
            "A12": [A12_0_p, float(math.sqrt(gA12_0 @ pub_cov @ gA12_0))],
        },
        "true_constraint_violation_at_mR": {
            "A0_minus_c12_A12": viol_mR, "err": viol_mR_e, "sigma": abs(viol_mR) / viol_mR_e,
            "required_A12_0": A0_0_p / c12_mR, "ratio_req_over_pub": (A0_0_p / c12_mR) / A12_0_p,
        },
        "true_constraint_violation_at_2mpi": {
            "A0_minus_c12_A12": viol_2m, "err": viol_2m_e, "sigma": abs(viol_2m) / viol_2m_e,
            "required_A12_0": A0_0_p / c12_2m, "ratio_req_over_pub": (A0_0_p / c12_2m) / A12_0_p,
        },
        "pub_pole_check": {
            "ak_rho": [float(k_pub.real), float(k_pub.imag)],
            "ac_rho": [float(c_pub.real), float(c_pub.imag)],
            "a_sqrt_s_rho": [float(sr_pub.real), float(sr_pub.imag)],
            "c_over_k": [float(ck_pub.real), float(ck_pub.imag)],
            "abs_c_over_k": float(abs(ck_pub)),
        },
    }
    print(f"[M1] Zero-mode |v0 - w_bug| = {v0_diff:.2e}, w·a = {bug_dot:.2e}, std = {bug_std:.2e}")
    print(f"[M1] True constraint violated by {viol_mR:.4f}({viol_mR_e:.4f}) = {abs(viol_mR)/viol_mR_e:.2f} sigma at mR (ratio {(A0_0_p/c12_mR)/A12_0_p:.2f}x)")

    # =======================================================================
    # MODULE 3 (run before M2 so we have exact 2611.21112 C13 AIC mean!)
    # =======================================================================
    hc = HC_MEV_FM
    mpi_phys_fm = MPI_PHYS * 1000.0 / hc
    meta_phys_fm = META_S_PHYS * 1000.0 / hc
    mpi_c13_fm = MPI_C13_GEV * 1000.0 / hc
    meta_c13_fm = META_S_C13_GEV * 1000.0 / hc
    r_phys = r_terms_2611(mpi_phys_fm, meta_phys_fm)
    r_c13 = r_terms_2611(mpi_c13_fm, meta_c13_fm)
    r_c13_ps = r_terms_2611(mpi_c13_fm, meta_phys_fm)

    mres = []
    with h5py.File(p_fitres, "r") as f:
        for name in sorted(f.keys()):
            g = f[name]
            params = g["parameters"][:]
            labels = [x.decode() for x in g["parameter_labels"][:]]
            cov = g["covariance"][:].reshape(len(params), len(params))
            chi2 = float(g["chi2"][()])
            dof = float(g["dof"][()])
            pp = eval_2611_model(params, labels, cov, r_phys, mpi_phys_fm)
            pc = eval_2611_model(params, labels, cov, r_c13, mpi_c13_fm)
            pcs = eval_2611_model(params, labels, cov, r_c13_ps, mpi_c13_fm)
            mres.append((name, chi2, dof, pp, pc, pcs))

    aics = np.array([x[1] - 2.0 * x[2] for x in mres])
    ws = np.exp(-0.5 * (aics - aics.min()))
    ws /= ws.sum()

    def aic_stats(vals, errs):
        v = np.array(vals, dtype=float)
        e = np.array(errs, dtype=float)
        mu = float(np.sum(ws * v))
        s1 = float(math.sqrt(np.sum(ws * e**2)))
        s2 = float(math.sqrt(np.sum(ws * (v - mu) ** 2)))
        return mu, s1, s2

    p_re = aic_stats([x[3]["sr_re"] * hc for x in mres], [x[3]["re_e"] * hc for x in mres])
    p_im = aic_stats([x[3]["sr_im"] * hc for x in mres], [x[3]["im_e"] * hc for x in mres])
    assert abs(p_re[0] - 744.16) < 0.2 and abs(p_re[1] - 11.06) < 0.2 and abs(p_re[2] - 6.92) < 0.2
    assert abs(p_im[0] + 68.82) < 0.2 and abs(p_im[1] - 6.78) < 0.2 and abs(p_im[2] - 2.94) < 0.2

    ratios_ck = np.array([x[3]["ck_abs"] / x[4]["ck_abs"] for x in mres])
    rat_mu = float(np.sum(ws * ratios_ck))
    rat_spread = float(math.sqrt(np.sum(ws * (ratios_ck - rat_mu) ** 2)))
    mR_c13_lat = aic_stats([x[4]["mR"] * A_C13_FM for x in mres], [x[4]["mR_e"] * A_C13_FM for x in mres])
    gBW_c13 = aic_stats([x[4]["gBW"] for x in mres], [x[4]["gBW_e"] for x in mres])
    ck_phys = aic_stats([x[3]["ck_abs"] for x in mres], [x[3]["ck_e"] for x in mres])
    ck_c13 = aic_stats([x[4]["ck_abs"] for x in mres], [x[4]["ck_e"] for x in mres])
    gBW_phys = aic_stats([x[3]["gBW"] for x in mres], [x[3]["gBW_e"] for x in mres])
    c13_re_mev = aic_stats([x[4]["sr_re"] * hc for x in mres], [x[4]["re_e"] * hc for x in mres])
    c13_im_mev = aic_stats([x[4]["sr_im"] * hc for x in mres], [x[4]["im_e"] * hc for x in mres])
    c13ps_re = aic_stats([x[5]["sr_re"] * hc for x in mres], [x[5]["re_e"] * hc for x in mres])
    c13ps_im = aic_stats([x[5]["sr_im"] * hc for x in mres], [x[5]["im_e"] * hc for x in mres])

    # Save CSV of 84 models
    with open(od / "models_2611_84.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["model", "weight", "chi2", "dof", "phys_re_MeV", "phys_im_MeV", "phys_abs_ck", "c13_amR", "c13_gBW", "c13_abs_ck", "ratio_ck"])
        for (name, chi2, dof, pp, pc, _), w, rck in zip(mres, ws, ratios_ck):
            wr.writerow([name, f"{w:.6f}", f"{chi2:.3f}", f"{dof:.0f}", f"{pp['sr_re']*hc:.3f}", f"{pp['sr_im']*hc:.3f}", f"{pp['ck_abs']:.4f}", f"{pc['mR']*A_C13_FM:.5f}", f"{pc['gBW']:.4f}", f"{pc['ck_abs']:.4f}", f"{rck:.4f}"])

    res_2611 = {
        "n_models": len(mres),
        "weight_p1_to_p4": float(np.sum(ws[[x[0].endswith(("p1", "p2", "p3", "p4")) for x in mres]])),
        "phys_sqrt_s_rho_MeV": {"Re": p_re, "Im": p_im, "paper": "744(11)(7) - i 69(7)(3) MeV"},
        "phys_gBW": gBW_phys,
        "phys_abs_c_over_k": ck_phys,
        "phys_c_over_k_complex_mean": [float(np.sum(ws * [x[3]["ck_re"] for x in mres])), float(np.sum(ws * [x[3]["ck_im"] for x in mres]))],
        "c13_sqrt_s_rho_MeV": {"Re": c13_re_mev, "Im": c13_im_mev},
        "c13_phys_s_sqrt_s_rho_MeV": {"Re": c13ps_re, "Im": c13ps_im},
        "c13_amR_lat": mR_c13_lat,
        "c13_gBW": gBW_c13,
        "c13_abs_c_over_k": ck_c13,
        "c13_c_over_k_complex_mean": [float(np.sum(ws * [x[4]["ck_re"] for x in mres])), float(np.sum(ws * [x[4]["ck_im"] for x in mres]))],
        "ratio_abs_ck_phys_over_c13": {
            "aic_mean": rat_mu, "model_spread": rat_spread,
            "min": float(ratios_ck.min()), "max": float(ratios_ck.max()),
        },
        "ratio_abs_ck_phys_over_2501_pub": ck_phys[0] / float(abs(ck_pub)),
    }
    print(f"[M3] 2611.21112 validation: phys = {p_re[0]:.2f}({p_re[1]:.2f})({p_re[2]:.2f}) {p_im[0]:+.2f}({p_im[1]:.2f})({p_im[2]:.2f}) MeV")
    print(f"[M3] |c/k|_phys = {ck_phys[0]:.4f}({ck_phys[1]:.4f})({ck_phys[2]:.4f}), |c/k|_C13 = {ck_c13[0]:.4f}({ck_c13[1]:.4f})({ck_c13[2]:.4f}), ratio = {rat_mu:.4f}±{rat_spread:.4f}")

    # =======================================================================
    # MODULE 2: Exact LL verification + direct refit of me_V.dat & me_A.dat
    # =======================================================================
    # Numerical checks: Ewald Lambda-invariance and nmax convergence
    lam_diffs = {}
    for l, m, d, g_l, q2 in [(0, 0, (0, 1, 1), 1.09, 0.43), (2, 0, (0, 1, 1), 1.09, 0.43), (2, 2, (1, 1, 1), 1.13, 0.65)]:
        z05 = zeta_lm_d(l, m, d, g_l, q2, Lam=0.5, nmax=5)
        z10 = zeta_lm_d(l, m, d, g_l, q2, Lam=1.0, nmax=5)
        z20 = zeta_lm_d(l, m, d, g_l, q2, Lam=2.0, nmax=5)
        z10_n6 = zeta_lm_d(l, m, d, g_l, q2, Lam=1.0, nmax=6)
        lam_diffs[f"Z_{l}{m}_{d}"] = {
            "max_Lam_diff": float(max(abs(z05 - z10), abs(z20 - z10))),
            "nmax5_vs_6": float(abs(z10 - z10_n6)),
        }
    print("[M2] Zeta invariance:", lam_diffs)

    # Free-particle box LL limit check for all 4 frames (g -> 0, m_R -> far above)
    free_checks = {}
    for P2, p1, p2 in [
        (0, (1, 0, 0), (-1, 0, 0)),
        (1, (1, 0, 0), (0, 0, 1)),
        (2, (1, 1, 0), (0, 0, 1)),
        (3, (1, 1, 1), (0, 0, 0)),
    ]:
        P = P_REP[P2]
        aP = np.array(P) * 2.0 * math.pi / L_C13
        ap1 = np.array(p1) * 2.0 * math.pi / L_C13
        ap2 = np.array(p2) * 2.0 * math.pi / L_C13
        E1 = math.sqrt(AMPI_LAT**2 + float(np.dot(ap1, ap1)))
        E2 = math.sqrt(AMPI_LAT**2 + float(np.dot(ap2, ap2)))
        E_free = E1 + E2
        s_free = E_free**2 - float(np.dot(aP, aP))
        sr_free = math.sqrt(s_free)
        k_free = math.sqrt(s_free / 4.0 - AMPI_LAT**2)
        Lam_t = {(0,): "T1", (1,): "E", (2,): "B3", (3,): "E"}[(P2,)]
        if P2 == 1:
            Lam_t = "A2"  # p1=(1,0,0), p2=(0,0,1) -> along (001) use E for transverse or A2 for longitudinal
            # Check exact free-pair normalization: dphi/dE at free pole
        # Compute free ratio using tiny g so delta -> 0 near free level
        st_f = solve_state_direct(P, Lam_t, E_free + 1e-4, 0.99, 0.05)
        free_checks[str(P)] = {"E_free": E_free, "E_root": st_f["E"], "dE": st_f["E"] - E_free, "dphi": st_f["dphi"]}

    # Direct exact state evaluations for 3 fixed scattering models
    def solve_all_direct(mR, g, r02=0.0):
        out = {}
        for P2, Lam, n, E0 in c13_keys:
            out[(P2, Lam, n)] = solve_state_direct(P_REP[P2], Lam, E0, mR, g, r02)
        diffs = np.array([E0 - out[(P2, Lam, n)]["E"] for P2, Lam, n, E0 in c13_keys])
        chi2_s = float(diffs @ cov_c13_inv @ diffs)
        return out, chi2_s

    fixed_models = [
        ("2501_BWI", pub_vals[0], pub_vals[1], 0.0),
        ("2611_C13_BWI", mR_c13_lat[0], gBW_c13[0], 0.0),
        ("1807_BWII", bwii_m, bwii_g, bwii_r02),
    ]

    # Build smooth splines for fast joint fits AND cross-check vs exact direct!
    splines = build_smooth_k3_splines(c13_keys)
    st_check_dir, _ = solve_all_direct(pub_vals[0], pub_vals[1], 0.0)
    max_dE_sp = 0.0
    max_ddphi_sp = 0.0
    for P2, Lam, n, E0 in c13_keys:
        st_s = solve_state_spline(splines, P2, Lam, n, E0, pub_vals[0], pub_vals[1], 0.0)
        st_d = st_check_dir[(P2, Lam, n)]
        max_dE_sp = max(max_dE_sp, abs(st_s["E"] - st_d["E"]))
        max_ddphi_sp = max(max_ddphi_sp, abs(st_s["dphi"] - st_d["dphi"]) / st_d["dphi"])
    print(f"[M2] Spline vs direct max |dE| = {max_dE_sp:.2e}, max rel |ddphi| = {max_ddphi_sp:.2e}")
    assert max_dE_sp < 1e-6 and max_ddphi_sp < 5e-3, f"Spline mismatch: {max_dE_sp}, {max_ddphi_sp}"

    def run_joint_fit(fit_r02: bool):
        def resid(theta):
            mR_t, g_t = float(theta[0]), float(theta[1])
            r02_t = float(theta[2]) if fit_r02 else 0.0
            sd = {(P2, Lam, n): solve_state_spline(splines, P2, Lam, n, E0, mR_t, g_t, r02_t) for P2, Lam, n, E0 in c13_keys}
            XV, yV, eV, XA, yA, eA = build_VA(Vrows, Arows, pub_vals, sd, z_ord=1, s_slope=False)
            bV, _, _ = wls(XV, yV, eV)
            bA, _, _ = wls(XA, yA, eA)
            diffs = np.array([E0 - sd[(P2, Lam, n)]["E"] for P2, Lam, n, E0 in c13_keys])
            return np.concatenate([Linv_c13 @ diffs, (yV - XV @ bV) / eV, (yA - XA @ bA) / eA])

        x0 = [0.458, 5.6, 5.0] if fit_r02 else [0.458, 5.6]
        lb = [0.44, 3.5, -2.0] if fit_r02 else [0.44, 3.5]
        ub = [0.475, 7.5, 30.0] if fit_r02 else [0.475, 7.5]
        sol = least_squares(resid, x0, bounds=(lb, ub), xtol=1e-9, ftol=1e-9)
        pcov = np.linalg.inv(sol.jac.T @ sol.jac)
        perr = np.sqrt(np.diag(pcov))
        return sol.x, perr

    x_jbwi, e_jbwi = run_joint_fit(False)
    x_jbwii, e_jbwii = run_joint_fit(True)
    fixed_models.append(("joint_BWI", float(x_jbwi[0]), float(x_jbwi[1]), 0.0))
    fixed_models.append(("joint_BWII", float(x_jbwii[0]), float(x_jbwii[1]), float(x_jbwii[2])))

    q2_18_lat = 18.0 / AINV_GEV**2
    # Evaluate ALL 5 models with EXACT DIRECT cot_phi_irrep!
    va_summary = {}
    q2_grid_GeV2 = [0.0, 4.0, 8.0, 12.0, 15.0, 17.58, 18.0, 20.0]
    for label, mR_m, g_m, r02_m in fixed_models:
        sd, chi2_s = solve_all_direct(mR_m, g_m, r02_m)
        XV1, yV, eV, XA1, yA, eA = build_VA(Vrows, Arows, pub_vals, sd, z_ord=1, s_slope=False)
        bV1, cV1, chi2_V1 = wls(XV1, yV, eV)
        bA1, cA1, chi2_A1 = wls(XA1, yA, eA)
        # +s slope test
        XVs, _, _, XAs, _, _ = build_VA(Vrows, Arows, pub_vals, sd, z_ord=1, s_slope=True)
        bVs, cVs, chi2_Vs = wls(XVs, yV, eV)
        bAs, cAs, chi2_As = wls(XAs, yA, eA)
        # Buggy constraint (N=1)
        Crow_bug = np.array([0.0, 1.0, 0.0, -c1_2m, 0.0, c12_2m])
        bA_bug, cA_bug, chi2_A_bug = wls(XA1, yA, eA, C_row=Crow_bug)
        # N=1, 2, 3 true constraint at mR and exact-all-s
        c12_m = 8.0 * AMB_LAT * mR_m / (AMB_LAT**2 - mR_m**2)
        n_conv = {}
        for N in [1, 2, 3]:
            _, _, _, XAn, _, _ = build_VA(Vrows, Arows, pub_vals, sd, z_ord=N, s_slope=False)
            nf = N + 1
            bU, cU, chiU = wls(XAn, yA, eA)
            Crow_t = np.zeros(3 * nf)
            for j in range(nf):
                Crow_t[j] = z0_A**j
                Crow_t[2 * nf + j] = -c12_m * (z0_A**j)
            bT, cT, chiT = wls(XAn, yA, eA, C_row=Crow_t)

            def ev(b, c, off, q2_lat, mP):
                z = zval(q2_lat, ATP_A_LAT, AT0_A_LAT)
                gv = np.zeros(len(b))
                for j in range(nf):
                    gv[off + j] = (z**j) / (1.0 - q2_lat / mP**2)
                return [float(gv @ b), float(math.sqrt(max(0.0, float(gv @ c @ gv))))]

            _, _, _, XAex, _, _ = build_VA(Vrows, Arows, pub_vals, sd, z_ord=N, s_slope=False, exact_all_s=True)
            bEx, cEx, chiEx = wls(XAex, yA, eA)
            z0v = np.array([z0_A**j for j in range(nf)])
            a12_ex0 = float(z0v @ bEx[2 * nf : 3 * nf])
            a12_ex0e = float(math.sqrt(max(0.0, float(z0v @ cEx[2 * nf : 3 * nf, 2 * nf : 3 * nf] @ z0v))))
            n_conv[f"N{N}"] = {
                "free": {"chi2": chiU, "dof": len(yA) - 3 * nf, "A0_0": ev(bU, cU, 0, 0.0, AMB_LAT), "A1_0": ev(bU, cU, nf, 0.0, AMB1_LAT), "A12_0": ev(bU, cU, 2 * nf, 0.0, AMB1_LAT)},
                "true_mR": {
                    "chi2": chiT, "dof": len(yA) - 3 * nf + 1,
                    "params": [float(x) for x in bT],
                    "cov": cT.tolist(),
                    "A0_0": ev(bT, cT, 0, 0.0, AMB_LAT), "A1_0": ev(bT, cT, nf, 0.0, AMB1_LAT), "A12_0": ev(bT, cT, 2 * nf, 0.0, AMB1_LAT),
                    "A0_18": ev(bT, cT, 0, q2_18_lat, AMB_LAT), "A1_18": ev(bT, cT, nf, q2_18_lat, AMB1_LAT), "A12_18": ev(bT, cT, 2 * nf, q2_18_lat, AMB1_LAT),
                },
                "exact_all_s": {
                    "chi2": chiEx, "dof": len(yA) - 3 * nf,
                    "A0_0_at_mR": [c12_m * a12_ex0, c12_m * a12_ex0e],
                    "A12_0": [a12_ex0, a12_ex0e],
                },
            }

        # Check V N=1 vs N=2
        XV2, _, _, _, _, _ = build_VA(Vrows, Arows, pub_vals, sd, z_ord=2, s_slope=False)
        bV2, cV2, chi2_V2 = wls(XV2, yV, eV)
        # Pole residue
        sr_m, k_m, c_m, ck_m = pole_and_ck_bw(mR_m, g_m / math.sqrt(3.0 / 8.0), AMPI_LAT, r02_m)

        va_summary[label] = {
            "mR": mR_m, "g": g_m, "r02": r02_m,
            "abs_c_over_k": float(abs(ck_m)),
            "c_over_k": [float(ck_m.real), float(ck_m.imag)],
            "a_sqrt_s_rho": [float(sr_m.real), float(sr_m.imag)],
            "chi2_spec_15": chi2_s,
            "V_N1": {"chi2": chi2_V1, "dof": 62, "params": [float(x) for x in bV1], "errs": [float(math.sqrt(cV1[i, i])) for i in range(2)], "cov": cV1.tolist()},
            "V_N2": {"chi2": chi2_V2, "dof": 61, "params": [float(x) for x in bV2], "errs": [float(math.sqrt(cV2[i, i])) for i in range(3)], "cov": cV2.tolist()},
            "V_N1_plus_s": {"chi2": chi2_Vs, "dof": 61, "bs": float(bVs[2]), "bs_err": float(math.sqrt(cVs[2, 2]))},
            "A_N1_free": {"chi2": chi2_A1, "dof": 177, "params": [float(x) for x in bA1], "errs": [float(math.sqrt(cA1[i, i])) for i in range(6)]},
            "A_N1_buggy": {"chi2": chi2_A_bug, "dof": 178, "params": [float(x) for x in bA_bug]},
            "A_N1_plus_s": {
                "chi2": chi2_As, "dof": 174,
                "bs": {"A0": [float(bAs[2]), float(math.sqrt(cAs[2, 2]))], "A1": [float(bAs[5]), float(math.sqrt(cAs[5, 5]))], "A12": [float(bAs[8]), float(math.sqrt(cAs[8, 8]))]},
            },
            "A_convergence": n_conv,
        }
        print(
            f"[M2] {label:13s}: spec={chi2_s:5.2f}/13 V={chi2_V1:5.1f}/62(+s:{chi2_Vs:5.1f}) "
            f"A1={chi2_A1:5.1f}/177(+s:{chi2_As:5.1f}) A2_true={n_conv['N2']['true_mR']['chi2']:5.1f}/175 "
            f"A0(0)[N1t->{n_conv['N1']['true_mR']['A0_0'][0]:+.3f}, N2t->{n_conv['N2']['true_mR']['A0_0'][0]:+.3f}]"
        )

    # Check direct params.dat V and A ratios (confirming me_V, me_A are ALREADY renormalized)
    sd_pub, _ = solve_all_direct(pub_vals[0], pub_vals[1], 0.0)
    XV_p, yV_p, eV_p, XA_p, yA_p, eA_p = build_VA(Vrows, Arows, pub_vals, sd_pub, z_ord=1)
    pV_p = XV_p @ pub_vals[2:4]
    pA_p = XA_p @ pub_vals[4:]
    chi2_V_pub = float(np.sum(((yV_p - pV_p) / eV_p) ** 2))
    chi2_A_pub = float(np.sum(((yA_p - pA_p) / eA_p) ** 2))
    renorm_check = {
        "ZV_tot": ZV_TOT,
        "V_mean_val_over_pub_pred": float(np.mean(yV_p / pV_p)),
        "V_wmean_val_over_pub_pred": float(np.sum((yV_p / pV_p) * (pV_p / eV_p) ** 2) / np.sum((pV_p / eV_p) ** 2)),
        "A_mean_val_over_pub_pred": float(np.mean(yA_p / pA_p)),
        "A_wmean_val_over_pub_pred": float(np.sum((yA_p / pA_p) * (pA_p / eA_p) ** 2) / np.sum((pA_p / eA_p) ** 2)),
        "params_dat_chi2_V_64": chi2_V_pub,
        "params_dat_chi2_A_183": chi2_A_pub,
        "interpretation": "me_V.dat and me_A.dat are ALREADY renormalized (do NOT multiply by Z_V = 2.74005).",
    }

    # Check joint_BWI / joint_BWII parameter uncertainties printed
    joint_fit_params = {
        "BWI": {"mR": [float(x_jbwi[0]), float(e_jbwi[0])], "g": [float(x_jbwi[1]), float(e_jbwi[1])]},
        "BWII": {"mR": [float(x_jbwii[0]), float(e_jbwii[0])], "g": [float(x_jbwii[1]), float(e_jbwii[1])], "r02": [float(x_jbwii[2]), float(e_jbwii[2])]},
    }

    # =======================================================================
    # MODULE 4: f^R(q^2) table + 1503.05534 BSZ LCSR comparison & combined fit
    # =======================================================================
    lcsr = json.loads(p_lcsr.read_text())
    ff_order = ["V", "A0", "A1", "A12"]
    lcsr_names = [(f, f"a{k}") for f in ff_order for k in range(3)]
    lcsr_vec = np.array([lcsr["central"][f][k] for f, k in lcsr_names], dtype=float)
    lcsr_cov = np.zeros((12, 12), dtype=float)
    for i, (fi, ki) in enumerate(lcsr_names):
        for j, (fj, kj) in enumerate(lcsr_names):
            lcsr_cov[i, j] = lcsr["covariance"][fi + fj][ki + kj]

    s_plus_phys = (MB_PHYS + MRHO_PHYS) ** 2
    s_minus_phys = (MB_PHYS - MRHO_PHYS) ** 2
    s0_phys = s_plus_phys * (1.0 - math.sqrt(1.0 - s_minus_phys / s_plus_phys))
    z0_phys = zval(0.0, s_plus_phys, s0_phys)

    def bsz_basis(q2: float, ff: str, order: int = 2):
        P = 1.0 / (1.0 - q2 / MR_BSZ[ff] ** 2)
        dz = zval(q2, s_plus_phys, s0_phys) - z0_phys
        return P * np.array([dz**k for k in range(order + 1)])

    def eval_lcsr(q2: float):
        out = {}
        for fi, ff in enumerate(ff_order):
            g = np.zeros(12)
            g[3 * fi : 3 * fi + 3] = bsz_basis(q2, ff, 2)
            out[ff] = (float(g @ lcsr_vec), float(math.sqrt(max(0.0, float(g @ lcsr_cov @ g)))))
        return out

    # Evaluate published 2501.00903 f^R(q^2) with full 10x10 MC propagation (Re, Im, |.|)
    rng = np.random.default_rng(20261225)
    draws_pub = rng.multivariate_normal(pub_vals, pub_cov + 1e-18 * np.eye(10), size=4000)
    ck_draws = np.array([pole_and_ck_bw(d[0], d[1] / math.sqrt(3.0 / 8.0), AMPI_LAT)[3] for d in draws_pub])

    def eval_2501_pub_fR(q2_GeV2: float):
        q2_lat = q2_GeV2 / AINV_GEV**2
        zV = zval(q2_lat, ATP_V_LAT, AT0_V_LAT)
        zA = zval(q2_lat, ATP_A_LAT, AT0_A_LAT)
        res = {}
        for ff, off, z, mP in [("V", 2, zV, AMBS_LAT), ("A0", 4, zA, AMB_LAT), ("A1", 6, zA, AMB1_LAT), ("A12", 8, zA, AMB1_LAT)]:
            f_lat = (draws_pub[:, off] + draws_pub[:, off + 1] * z) / (1.0 - q2_lat / mP**2)
            fR = ck_draws * f_lat
            res[ff] = {
                "Re": [float(np.mean(fR.real)), float(np.std(fR.real))],
                "Im": [float(np.mean(fR.imag)), float(np.std(fR.imag))],
                "Abs": [float(np.mean(np.abs(fR))), float(np.std(np.abs(fR)))],
            }
        return res

    # Also evaluate our N=2 true-constraint refit (2501_BWI and 2611_C13_BWI) |f^R(q^2)|
    def eval_refit_fR(model_key: str, q2_GeV2: float):
        m = va_summary[model_key]
        ck_abs = m["abs_c_over_k"]
        q2_lat = q2_GeV2 / AINV_GEV**2
        zV = zval(q2_lat, ATP_V_LAT, AT0_V_LAT)
        zA = zval(q2_lat, ATP_A_LAT, AT0_A_LAT)
        out = {}
        bV = np.array(m["V_N1"]["params"])
        cV = np.array(m["V_N1"]["cov"])
        gV = np.array([1.0, zV]) / (1.0 - q2_lat / AMBS_LAT**2)
        out["V"] = [float(ck_abs * (gV @ bV)), float(ck_abs * math.sqrt(max(0.0, float(gV @ cV @ gV))))]
        bA = np.array(m["A_convergence"]["N2"]["true_mR"]["params"])
        cA = np.array(m["A_convergence"]["N2"]["true_mR"]["cov"])
        for fi, (ff, mP) in enumerate([("A0", AMB_LAT), ("A1", AMB1_LAT), ("A12", AMB1_LAT)]):
            g = np.zeros(9)
            for j in range(3):
                g[3 * fi + j] = (zA**j) / (1.0 - q2_lat / mP**2)
            out[ff] = [float(ck_abs * (g @ bA)), float(ck_abs * math.sqrt(max(0.0, float(g @ cA @ g))))]
        return out

    fres_rows = []
    fres_table = {}
    for q2 in q2_grid_GeV2:
        p_res = eval_2501_pub_fR(q2)
        l_res = eval_lcsr(q2)
        r_2501 = eval_refit_fR("2501_BWI", q2)
        r_2611 = eval_refit_fR("2611_C13_BWI", q2)
        fres_table[f"{q2:.2f}"] = {"pub_2501": p_res, "lcsr_1503": l_res, "refit_2501_BWI_N2": r_2501, "refit_2611_C13_N2": r_2611}
        for ff in ff_order:
            fres_rows.append([
                f"{q2:.2f}", ff,
                f"{p_res[ff]['Re'][0]:.4f}", f"{p_res[ff]['Re'][1]:.4f}",
                f"{p_res[ff]['Im'][0]:.4f}", f"{p_res[ff]['Im'][1]:.4f}",
                f"{p_res[ff]['Abs'][0]:.4f}", f"{p_res[ff]['Abs'][1]:.4f}",
                f"{r_2501[ff][0]:.4f}", f"{r_2501[ff][1]:.4f}",
                f"{r_2611[ff][0]:.4f}", f"{r_2611[ff][1]:.4f}",
                f"{l_res[ff][0]:.4f}", f"{l_res[ff][1]:.4f}",
            ])

    with open(od / "fres_table.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow([
            "q2_GeV2", "FF",
            "pub_Re", "pub_Re_err", "pub_Im", "pub_Im_err", "pub_Abs", "pub_Abs_err",
            "refit2501_Abs", "refit2501_err", "refit2611C13_Abs", "refit2611C13_err",
            "LCSR_1503", "LCSR_1503_err",
        ])
        wr.writerows(fres_rows)

    # Exact 11-dimensional constrained subspace for Brho_LCSR.json:
    # 1503.05534 enforces A0(0) = c12_LCSR * A12(0) identically, leaving one exact zero eigenvalue (~ -9.9e-10).
    lcsr_evals, lcsr_evecs = np.linalg.eigh(lcsr_cov)
    c12_lcsr = float(-lcsr_evecs[9, 0] / lcsr_evecs[3, 0])  # 1.200107
    # Basis matrix B (12 x 11) mapping [V0..2, A0_1, A0_2, A1_0..2, A12_0..2] -> 12 BSZ params
    free_idx = [0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11]
    B_sub = np.zeros((12, 11), dtype=float)
    for k, fi in enumerate(free_idx):
        B_sub[fi, k] = 1.0
    B_sub[3, 8] = c12_lcsr  # index 8 in free_idx corresponds to 9 (A12_0)
    lcsr_cov_11 = lcsr_cov[np.ix_(free_idx, free_idx)]
    lcsr_ev_11 = np.linalg.eigvalsh(lcsr_cov_11)
    assert lcsr_ev_11.min() > 0.0, f"11x11 LCSR cov not PD: {lcsr_ev_11.min()}"
    P_lcsr_11 = np.linalg.inv(lcsr_cov_11)
    lcsr_vec_11 = lcsr_vec[free_idx]

    # Exploratory combined BSZ N=2 fit: 1503.05534 LCSR (exact 11-dim Gaussian prior) + high-q2 2501.00903 anchor points
    # Clearly labeled diagnostic (2501 is at m_pi = 316.6 MeV, a = 0.114 fm!)
    def exploratory_bsz_fit(lat_source: str, extra_sys_frac: float = 0.0, scale_ck: float = 1.0):
        # Use 2 high-q2 lattice points (17.58, 20.0 GeV^2) for each FF inside the lattice window
        q2_lat_pts = [17.58, 20.0]
        y_lat, var_lat, X_lat = [], [], []
        for q2 in q2_lat_pts:
            for fi, ff in enumerate(ff_order):
                if lat_source == "pub_2501":
                    val = fres_table[f"{q2:.2f}"]["pub_2501"][ff]["Abs"][0] * scale_ck
                    err = fres_table[f"{q2:.2f}"]["pub_2501"][ff]["Abs"][1] * scale_ck
                else:
                    val = fres_table[f"{q2:.2f}"][lat_source][ff][0] * scale_ck
                    err = fres_table[f"{q2:.2f}"][lat_source][ff][1] * scale_ck
                err_tot = math.sqrt(err**2 + (extra_sys_frac * val) ** 2)
                row = np.zeros(12)
                row[3 * fi : 3 * fi + 3] = bsz_basis(q2, ff, 2)
                X_lat.append(row)
                y_lat.append(val)
                var_lat.append(err_tot**2)
        X_lat = np.array(X_lat) @ B_sub  # (8, 11)
        y_lat = np.array(y_lat)
        W_lat = 1.0 / np.array(var_lat)
        H = P_lcsr_11 + (X_lat.T * W_lat) @ X_lat
        g = P_lcsr_11 @ lcsr_vec_11 + (X_lat.T * W_lat) @ y_lat
        b11 = np.linalg.solve(H, g)
        cov11 = np.linalg.inv(H)
        b = B_sub @ b11
        cov = B_sub @ cov11 @ B_sub.T
        chi2_lcsr = float((b11 - lcsr_vec_11) @ P_lcsr_11 @ (b11 - lcsr_vec_11))
        chi2_lat = float(np.sum(W_lat * (y_lat - X_lat @ b11) ** 2))
        assert chi2_lcsr >= -1e-12 and chi2_lat >= 0.0, f"Negative chi2: {chi2_lcsr}, {chi2_lat}"
        chi2_lcsr = max(0.0, chi2_lcsr)
        # Check BGL unitarity norm on fitted curve at q2 = [0, 5, 10, 15, 20] GeV^2
        s_plus_bgl = (MB_PHYS + MRHO_PHYS) ** 2
        s_minus_bgl = (MB_PHYS - MRHO_PHYS) ** 2
        s0_bgl = s_plus_bgl * (1.0 - math.sqrt(1.0 - s_minus_bgl / s_plus_bgl))
        q2_bgl = [0.0, 5.0, 10.0, 15.0, 20.0]
        bgl_norms = {}
        bgl_norms_b1 = {}
        for fi, ff in enumerate(ff_order):
            vals_q = [float(bsz_basis(q, ff, 2) @ b[3 * fi : 3 * fi + 3]) for q in q2_bgl]
            pole = MBSTAR_PHYS if ff == "V" else (MB_PHYS if ff == "A0" else None)
            alpha, norm = fit_bgl_norm(ff, q2_bgl, vals_q, s_plus_bgl, s_minus_bgl, s0_bgl, pole, order=2)
            bgl_norms[ff] = {"norm_order2": norm, "alpha": [float(x) for x in alpha]}
            # Sensitivity check: include Blaschke(m_B1=5.724 GeV) for A1, A12 (note B1 lies above B*pi threshold s_Gamma)
            pole_b1 = MBSTAR_PHYS if ff == "V" else (MB_PHYS if ff == "A0" else MR_BSZ[ff])
            alpha_b1, norm_b1 = fit_bgl_norm(ff, q2_bgl, vals_q, s_plus_bgl, s_minus_bgl, s0_bgl, pole_b1, order=2)
            bgl_norms_b1[ff] = {"norm_order2": norm_b1, "alpha": [float(x) for x in alpha_b1]}
        return {
            "chi2_lcsr": chi2_lcsr, "chi2_lat_8pts": chi2_lat, "chi2_total": chi2_lcsr + chi2_lat, "dof_excess": 8,
            "c12_lcsr": c12_lcsr,
            "f_at_0": {ff: [float(b[3 * fi]), float(math.sqrt(max(0.0, cov[3 * fi, 3 * fi])))] for fi, ff in enumerate(ff_order)},
            "f_at_18": {
                ff: [
                    float(bsz_basis(18.0, ff, 2) @ b[3 * fi : 3 * fi + 3]),
                    float(math.sqrt(max(0.0, bsz_basis(18.0, ff, 2) @ cov[3 * fi : 3 * fi + 3, 3 * fi : 3 * fi + 3] @ bsz_basis(18.0, ff, 2)))),
                ]
                for fi, ff in enumerate(ff_order)
            },
            "params": [float(x) for x in b],
            "bgl_unitarity_order2": bgl_norms,
            "bgl_unitarity_order2_with_B1_blaschke": bgl_norms_b1,
        }

    # Check BGL unitarity norm for pure LCSR too
    s_plus_bgl = (MB_PHYS + MRHO_PHYS) ** 2
    s_minus_bgl = (MB_PHYS - MRHO_PHYS) ** 2
    s0_bgl = s_plus_bgl * (1.0 - math.sqrt(1.0 - s_minus_bgl / s_plus_bgl))
    bgl_lcsr = {}
    for ff in ff_order:
        q2_bgl = [0.0, 5.0, 10.0, 15.0, 20.0]
        vals_q = [eval_lcsr(q)[ff][0] for q in q2_bgl]
        pole = MBSTAR_PHYS if ff == "V" else (MB_PHYS if ff == "A0" else None)
        alpha, norm = fit_bgl_norm(ff, q2_bgl, vals_q, s_plus_bgl, s_minus_bgl, s0_bgl, pole, order=2)
        bgl_lcsr[ff] = {"norm_order2": norm, "alpha": [float(x) for x in alpha]}

    exp_fits = {
        "LCSR_only_BGL_check": bgl_lcsr,
        "pub2501_no_extra_sys": exploratory_bsz_fit("pub_2501", 0.0, 1.0),
        "pub2501_10pct_chiral_sys": exploratory_bsz_fit("pub_2501", 0.10, 1.0),
        "refit2501_N2_10pct_sys": exploratory_bsz_fit("refit_2501_BWI_N2", 0.10, 1.0),
        "refit2611C13_N2_10pct_sys_ck_scaled": exploratory_bsz_fit("refit_2611_C13_N2", 0.10, rat_mu),
    }

    print(
        f"[M4] Exploratory LCSR+lat (10% chiral sys): "
        f"pub2501 chi2_tot={exp_fits['pub2501_10pct_chiral_sys']['chi2_total']:.2f}/8, "
        f"refit2501_N2 chi2_tot={exp_fits['refit2501_N2_10pct_sys']['chi2_total']:.2f}/8, "
        f"refit2611_ckscaled chi2_tot={exp_fits['refit2611C13_N2_10pct_sys_ck_scaled']['chi2_total']:.2f}/8"
    )
    print(f"[M4] BGL order-2 norms (refit2501_N2+LCSR): " + ", ".join(f"{k}={v['norm_order2']:.4f}" for k, v in exp_fits["refit2501_N2_10pct_sys"]["bgl_unitarity_order2"].items()))

    summary = {
        "input_sha256": input_sha256,
        "constants": {
            "a_c13_fm": A_C13_FM, "ainv_GeV": AINV_GEV,
            "amB": AMB_LAT, "amBs": AMBS_LAT, "amB1": AMB1_LAT, "ampi": AMPI_LAT,
            "ZV_tot": ZV_TOT, "BWII_1807": {"mR": bwii_m, "g": bwii_g, "r02": bwii_r02},
        },
        "module1_audit_2501": audit_2501,
        "module2_ll_checks": {
            "zeta_invariance": lam_diffs,
            "free_checks": free_checks,
            "spline_vs_direct_max_dE": max_dE_sp,
            "spline_vs_direct_max_rel_ddphi": max_ddphi_sp,
            "renorm_check": renorm_check,
        },
        "module2_joint_fit_params": joint_fit_params,
        "module2_va_models": va_summary,
        "module3_2611_84models": res_2611,
        "module4_fres_table": fres_table,
        "module4_exploratory_bsz_bgl": exp_fits,
    }
    (od / "summary_results.json").write_text(json.dumps(summary, indent=2))
    print(f"Done. Wrote {od}/summary_results.json, fres_table.csv, models_2611_84.csv")


if __name__ == "__main__":
    main()
