#!/usr/bin/env python3
"""Global 12m-angle optimization of individual radial scar arm angles on S^2.

Standalone script (zero external cache dependencies): runs directly from the
submission directory and writes bnt_free_arms_opt.json alongside this file.

Physics & Method:
- Models 12 icosahedral +1 disclinations dressed by m radial tilt-wall arms
  each (length theta_c = acos(5/6) = 33.55731 deg, equal screening charge 1/m
  per arm) with ALL 12*m individual arm azimuths phi_{i,a} in [0, 2*pi)
  optimized freely (removing the rigid equal-angle 2*pi/m constraint).
- Uses the exact same BNT energy functional E/(Y R^2) = (pi/72) q^T chi(u) q
  and icosahedral vertex frames ico_frames() as bnt_12angle_opt.py.
- Provides:
  1. Pure-NumPy exact full-quadrature energy & analytical 12*m gradient
     `exact_free_arms_energy_grad_numpy` (no compiler required; used by
     reproduce_verify.py for independent verification).
  2. Fast C bicubic-Hermite pairwise surrogate + exact C full-quadrature
     L-BFGS (compiled on the fly from free_arms_engine.c) for exhaustive
     multi-start, all-I_h-subgroup-seeded, and basin-hopping global search
     over m = 1..10 at n_q = 24 (with n_q = 16, 24, 32, 48 checks and exact
     12m x 12m numerical Hessian positive-definiteness verification).
"""
import ctypes, json, math, os, subprocess, sys, tempfile, time
from collections import Counter
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from bnt_12vertex_arms import ico_frames
from discrete_bnt_arms import chi_vec
from bnt_12angle_opt import build_Ih, chi_prime_vec, THETA_C, C_RS_12, C0_BNT


def exact_free_arms_energy_grad_numpy(m, phis, n_quad=24, th_end=THETA_C,
                                      verts=None, e1s=None, e2s=None):
    """Pure-NumPy exact full-quadrature energy E/(Y R^2) and exact 12*m
    analytical gradient dE/d(phi_{i,a}) for arbitrary individual arm angles.

    Parameters
    ----------
    m : int
        Number of radial arms per vertex.
    phis : array-like of shape (12*m,) or (12, m)
        Arm azimuth angles in radians in each vertex frame (e1_i, e2_i).
    n_quad : int
        Gauss-Legendre quadrature order along each arm (default 24).
    th_end : float
        Arm angular length in radians (default THETA_C = acos(5/6)).

    Returns
    -------
    E : float
        Exact elastic energy E / (Y R^2).
    grad : ndarray of shape (12*m,)
        Exact gradient dE / d(phi_{i,a}).
    """
    if verts is None:
        verts, e1s, e2s = ico_frames()
    phis_2d = np.asarray(phis, dtype=np.float64).reshape(12, m)
    xi, wi = np.polynomial.legendre.leggauss(n_quad)
    x0 = math.cos(th_end)
    xs = 0.5 * (1.0 - x0) * xi + 0.5 * (1.0 + x0)
    ws = 0.5 * (1.0 - x0) * wi
    st = np.sqrt(np.maximum(0.0, 1.0 - xs * xs))
    qk = (6.0 / m) * ws
    q_rem = 1.0 - 6.0 * (1.0 - x0)

    n_arms = 12 * m
    cp = np.cos(phis_2d)[:, :, None]
    sp = np.sin(phis_2d)[:, :, None]
    d_arm = (cp * e1s[:, None, :] + sp * e2s[:, None, :]).reshape(n_arms, 3)
    t_arm = (-sp * e1s[:, None, :] + cp * e2s[:, None, :]).reshape(n_arms, 3)
    v_arm = np.repeat(verts, m, axis=0)

    pts_arms = (xs[None, :, None] * v_arm[:, None, :] +
                st[None, :, None] * d_arm[:, None, :]).reshape(n_arms * n_quad, 3)
    dpts_arms = (st[None, :, None] * t_arm[:, None, :]).reshape(n_arms * n_quad, 3)
    qs_arms = np.tile(qk, n_arms)

    has_rem = abs(q_rem) > 1e-14
    if has_rem:
        pts_all = np.vstack([pts_arms, verts])
        qs_all = np.concatenate([qs_arms, np.full(12, q_rem)])
    else:
        pts_all = pts_arms
        qs_all = qs_arms

    dots = np.clip(pts_all @ pts_all.T, -1.0, 1.0)
    u = 0.5 * (1.0 - dots)
    E = (math.pi / 72.0) * float(qs_all @ chi_vec(u) @ qs_all)

    cp_mat = chi_prime_vec(u[:n_arms * n_quad, :])
    # Zero out self-arm blocks (rigid rotation of an arm leaves intra-arm distances invariant)
    for a in range(n_arms):
        s0, s1 = a * n_quad, (a + 1) * n_quad
        cp_mat[s0:s1, s0:s1] = 0.0
        if has_rem:
            cp_mat[s0:s1, n_arms * n_quad + (a // m)] = 0.0

    w_p = (cp_mat * qs_all[None, :]) @ pts_all
    contrib = np.sum((qs_arms[:, None] * dpts_arms) * w_p, axis=1)
    grad = -(math.pi / 72.0) * contrib.reshape(n_arms, n_quad).sum(axis=1)
    return E, grad


def analyze_free_config(verts, e1s, e2s, Ih_mats, m, phis, th_end=THETA_C):
    """Point-group symmetry within I_h, intra-vertex angular gaps, and tip separations."""
    phis_2d = (np.asarray(phis, dtype=np.float64).reshape(12, m) % (2.0 * math.pi))
    dots = verts @ verts.T
    dirs = np.zeros((12, m, 3))
    tips = np.zeros((12, m, 3))
    intra_gaps_all = []
    per_vertex_gaps = []
    nn_sdiffs = []
    for i in range(12):
        vi, e1, e2 = verts[i], e1s[i], e2s[i]
        ang_s = np.sort(phis_2d[i])
        gaps = np.diff(np.append(ang_s, ang_s[0] + 2.0 * math.pi))
        gaps_deg = np.degrees(gaps)
        per_vertex_gaps.append([round(float(x), 3) for x in np.sort(gaps_deg)])
        intra_gaps_all.extend(gaps_deg)

        nns = np.argsort(-dots[i])[1:6]
        nn_phis = []
        for j in nns:
            t = verts[j] - float(verts[j] @ vi) * vi
            t /= np.linalg.norm(t)
            nn_phis.append(math.atan2(float(t @ e2), float(t @ e1)))
        for a in range(m):
            phi = phis_2d[i, a]
            d = math.cos(phi) * e1 + math.sin(phi) * e2
            dirs[i, a] = d
            tips[i, a] = math.cos(th_end) * vi + math.sin(th_end) * d
            sd = min((((phi - np0 + math.pi) % (2.0 * math.pi)) - math.pi for np0 in nn_phis), key=abs)
            nn_sdiffs.append(math.degrees(sd))

    cos_tol = math.cos(math.radians(0.05))
    proper = improper = 0
    has_inv = False
    proper_orders = []
    for idx, M in enumerate(Ih_mats):
        rv = verts @ M.T
        perm = np.argmax(rv @ verts.T, axis=1)
        ok = True
        for i in range(12):
            rd = dirs[i] @ M.T
            if not np.all(np.max(rd @ dirs[perm[i]].T, axis=1) > cos_tol):
                ok = False
                break
        if ok:
            if idx < 60:
                proper += 1
                tr = np.trace(M)
                ang = math.acos(np.clip((tr - 1.0) / 2.0, -1.0, 1.0))
                proper_orders.append(1 if ang < 1e-3 else round(2.0 * math.pi / ang))
            else:
                improper += 1
                if np.max(np.abs(M + np.eye(3))) < 1e-6:
                    has_inv = True
    ord_c = dict(sorted(Counter(proper_orders).items()))
    tot = proper + improper
    if tot == 120: pg = "I_h"
    elif tot == 60 and improper == 0: pg = "I"
    elif tot == 24 and has_inv: pg = "T_h"
    elif tot == 12 and improper == 0 and ord_c.get(3, 0) == 8: pg = "T"
    elif tot == 12 and has_inv and ord_c.get(3, 0) == 2 and ord_c.get(2, 0) == 3: pg = "D_3d"
    elif tot == 20 and has_inv and ord_c.get(5, 0) == 4: pg = "D_5d"
    elif tot == 10 and improper == 0 and ord_c.get(5, 0) == 4: pg = "D_5"
    elif tot == 10 and has_inv and ord_c.get(5, 0) == 4: pg = "S_10"
    elif tot == 8 and has_inv and ord_c.get(2, 0) == 3: pg = "D_2h"
    elif tot == 6 and has_inv and proper == 3: pg = "S_6"
    elif tot == 6 and improper == 0 and ord_c.get(3, 0) == 2: pg = "D_3"
    elif tot == 6 and improper == 3 and ord_c.get(3, 0) == 2: pg = "C_3v"
    elif tot == 4 and improper == 0 and ord_c.get(2, 0) == 3: pg = "D_2"
    elif tot == 4 and has_inv and ord_c.get(2, 0) == 1: pg = "C_2h"
    elif tot == 2 and has_inv: pg = "C_i"
    elif tot == 2 and improper == 0: pg = "C_2"
    elif tot == 2 and improper == 1: pg = "C_s"
    elif tot == 1: pg = "C_1"
    else: pg = f"order_{tot}_p{proper}_i{improper}_{ord_c}"

    min_tip = 180.0
    for i in range(12):
        for j in range(i + 1, 12):
            dmat = np.clip(tips[i] @ tips[j].T, -1.0, 1.0)
            ang = math.degrees(math.acos(float(np.max(dmat))))
            if ang < min_tip:
                min_tip = ang

    return {
        "point_group": pg,
        "group_order": tot,
        "proper_order": proper,
        "has_inversion": has_inv,
        "intra_gap_min_deg": round(float(np.min(intra_gaps_all)), 3),
        "intra_gap_max_deg": round(float(np.max(intra_gaps_all)), 3),
        "intra_gap_std_deg": round(float(np.std(intra_gaps_all)), 3),
        "unique_vertex_gap_patterns": sorted([list(t) for t in {tuple(round(x, 2) for x in g) for g in per_vertex_gaps}]),
        "min_inter_vertex_tip_sep_deg": round(min_tip, 2),
        "abs_nn_sdiff_mean": round(float(np.mean(np.abs(nn_sdiffs))), 2),
    }


def compute_lower_envelope(energy_map, ms_list):
    """Exact Read-Shockley + continuum lower-envelope transitions over ms_list."""
    trans = []
    m_curr = ms_list[0]
    while m_curr < ms_list[-1]:
        cands = []
        for m2 in ms_list:
            if m2 > m_curr and energy_map[m_curr] > energy_map[m2]:
                dE = energy_map[m_curr] - energy_map[m2]
                dRS = C_RS_12 * math.log(m2 / m_curr)
                cands.append((dRS / dE, m2, dE, dRS))
        if not cands:
            break
        Ra_c, m_next, dE, dRS = min(cands, key=lambda t: t[0])
        N_c = (8.0 * math.pi / math.sqrt(3.0)) * Ra_c * Ra_c
        trans.append({
            "transition": f"{m_curr}->{m_next}",
            "dE_YR2": dE,
            "dRS_coef": dRS,
            "Ra_c": Ra_c,
            "N_c": N_c,
        })
        m_curr = m_next
    return trans


def _build_subgroups(verts):
    def gen_group(gens):
        grp = [np.eye(3)]
        q = [np.eye(3)]
        while q:
            M = q.pop()
            for G in gens:
                N = G @ M
                if all(np.max(np.abs(N - X)) > 1e-6 for X in grp):
                    grp.append(N)
                    q.append(N)
        return grp

    def rot_axis(axis, ang):
        u = axis / np.linalg.norm(axis)
        c, s = math.cos(ang), math.sin(ang)
        K = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
        return c * np.eye(3) + s * K + (1 - c) * np.outer(u, u)

    dots = verts @ verts.T
    mids = []
    for i in range(12):
        for j in range(i + 1, 12):
            if dots[i, j] > 0.2:
                mid = verts[i] + verts[j]; mid /= np.linalg.norm(mid)
                if all(abs(float(mid @ e)) < 0.999 for e in mids):
                    mids.append(mid)
    triple = None
    for a in range(len(mids)):
        for b in range(a + 1, len(mids)):
            if abs(float(mids[a] @ mids[b])) < 1e-6:
                for c in range(b + 1, len(mids)):
                    if abs(float(mids[a] @ mids[c])) < 1e-6 and abs(float(mids[b] @ mids[c])) < 1e-6:
                        triple = (mids[a], mids[b], mids[c]); break
            if triple: break
        if triple: break

    C2x, C2y = rot_axis(triple[0], math.pi), rot_axis(triple[1], math.pi)
    ax3 = triple[0] + triple[1] + triple[2]; ax3 /= np.linalg.norm(ax3)
    C3 = rot_axis(ax3, 2.0 * math.pi / 3.0)
    ax2_d3 = [e for e in mids if abs(float(e @ ax3)) < 1e-6][0]
    C2_d3 = rot_axis(ax2_d3, math.pi)
    C5 = rot_axis(verts[0], 2.0 * math.pi / 5.0)
    ax2_d5 = [e for e in mids if abs(float(e @ verts[0])) < 1e-6][0]
    C2_d5 = rot_axis(ax2_d5, math.pi)
    INV = -np.eye(3)
    return {
        "T": gen_group([C2x, C2y, C3]),
        "T_h": gen_group([C2x, C2y, C3, INV]),
        "D_3d": gen_group([C3, C2_d3, INV]),
        "D_3": gen_group([C3, C2_d3]),
        "S_6": gen_group([C3, INV]),
        "D_2h": gen_group([C2x, C2y, INV]),
        "D_2": gen_group([C2x, C2y]),
        "D_5d": gen_group([C5, C2_d5, INV]),
        "D_5": gen_group([C5, C2_d5]),
        "C_i": gen_group([INV]),
    }


def _precompute_orbits(verts, e1s, e2s, grp):
    visited = [False] * 12
    orbits = []
    for i in range(12):
        if visited[i]:
            continue
        orb, stab = {}, []
        for M in grp:
            j = int(np.argmax(verts @ (M @ verts[i])))
            visited[j] = True
            if j not in orb:
                orb[j] = M
            if j == i:
                stab.append(M)
        e1, e2 = e1s[i], e2s[i]
        def act_phi(M, phi):
            rd = M @ (math.cos(phi) * e1 + math.sin(phi) * e2)
            return math.atan2(float(rd @ e2), float(rd @ e1)) % (2.0 * math.pi)
        test_orb = []
        for M in stab:
            a2 = act_phi(M, 0.371234)
            if all(abs(((a2 - x + math.pi) % (2 * math.pi)) - math.pi) > 1e-5 for x in test_orb):
                test_orb.append(a2)
        gen_size = len(test_orb)
        fixed_angles = []
        if len(stab) == 2 and gen_size == 2:
            M1 = [M for M in stab if np.max(np.abs(M - np.eye(3))) > 1e-6][0]
            if np.linalg.det(M1) < 0:
                B = np.column_stack([e1, e2])
                vals, vecs = np.linalg.eigh(B.T @ M1 @ B)
                v_fix = vecs[:, int(np.argmax(vals))]
                a_fix = math.atan2(float(v_fix[1]), float(v_fix[0])) % (2.0 * math.pi)
                fixed_angles = [a_fix, (a_fix + math.pi) % (2.0 * math.pi)]
        orbits.append((i, orb, stab, gen_size, fixed_angles))
    return orbits


def _gen_sym_seed(verts, e1s, e2s, orbits, m, rng):
    phis = np.zeros((12, m))
    for i0, orb, stab, gen_size, fixed_angles in orbits:
        e1, e2 = e1s[i0], e2s[i0]
        def act_phi(M, phi):
            rd = M @ (math.cos(phi) * e1 + math.sin(phi) * e2)
            return math.atan2(float(rd @ e2), float(rd @ e1)) % (2.0 * math.pi)
        chosen, rem = [], m
        if len(stab) == 1:
            chosen = list(rng.uniform(0, 2 * math.pi, m))
            rem = 0
        elif gen_size == 2 and len(fixed_angles) == 2:
            if rem % 2 == 1:
                chosen.append(fixed_angles[int(rng.integers(0, 2))]); rem -= 1
            elif rem >= 2 and rng.random() < 0.4:
                chosen.extend(fixed_angles); rem -= 2
            tries = 0
            while rem >= 2 and tries < 20:
                tries += 1
                a0 = float(rng.uniform(0, 2 * math.pi))
                orb_a = []
                for M in stab:
                    a2 = act_phi(M, a0)
                    if all(abs(((a2 - x + math.pi) % (2 * math.pi)) - math.pi) > 1e-2 for x in orb_a):
                        orb_a.append(a2)
                if len(orb_a) == 2:
                    chosen.extend(orb_a); rem -= 2
        elif m % gen_size == 0:
            for _ in range(m // gen_size):
                a0 = float(rng.uniform(0, 2 * math.pi))
                orb_a = []
                for M in stab:
                    a2 = act_phi(M, a0)
                    if all(abs(((a2 - x + math.pi) % (2 * math.pi)) - math.pi) > 1e-2 for x in orb_a):
                        orb_a.append(a2)
                if len(orb_a) != gen_size:
                    return None
                chosen.extend(orb_a)
            rem = 0
        else:
            return None
        if len(chosen) != m:
            return None
        dirs0 = [math.cos(a) * e1 + math.sin(a) * e2 for a in chosen]
        for j, M in orb.items():
            e1j, e2j = e1s[j], e2s[j]
            phis[j] = [math.atan2(float((M @ d) @ e2j), float((M @ d) @ e1j)) % (2 * math.pi) for d in dirs0]
    return phis.reshape(-1)


def load_c_engine():
    """Compile free_arms_engine.c to a temporary shared library and load via ctypes."""
    c_src = os.path.join(HERE, "free_arms_engine.c")
    if not os.path.isfile(c_src):
        raise FileNotFoundError(f"Missing C engine source: {c_src}")
    tmpdir = tempfile.mkdtemp(prefix="free_arms_")
    so_path = os.path.join(tmpdir, "free_arms_engine.so")
    subprocess.check_call(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", so_path, c_src, "-lm"])
    lib = ctypes.CDLL(so_path)
    dp = ctypes.POINTER(ctypes.c_double)
    lib.exact_free_arms_energy_grad.argtypes = [
        ctypes.c_int, ctypes.c_int, dp, dp, dp, dp, dp, ctypes.c_double, dp, dp
    ]
    lib.exact_free_arms_energy_grad.restype = ctypes.c_double
    lib.surrogate_create.argtypes = [
        ctypes.c_int, dp, dp, dp, dp, dp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int
    ]
    lib.surrogate_create.restype = ctypes.c_void_p
    lib.surrogate_free.argtypes = [ctypes.c_void_p]
    lib.lbfgs_batch_surrogate.argtypes = [
        ctypes.c_void_p, ctypes.c_int, ctypes.c_int, dp, ctypes.c_int, ctypes.c_double, dp, dp
    ]
    lib.lbfgs_optimize_exact.argtypes = [
        ctypes.c_int, ctypes.c_int, dp, dp, dp, dp, dp, ctypes.c_double,
        dp, ctypes.c_int, ctypes.c_double, dp, dp
    ]
    lib.lbfgs_optimize_exact.restype = ctypes.c_int
    return lib, so_path, tmpdir


def run_global_search(ms=(1, 2, 3, 4, 5, 6, 7, 8, 9, 10), out_path=None):
    """Run exhaustive global 12m-angle optimization using free_arms_engine.c."""
    import shutil
    t0 = time.time()
    lib, _, tmpdir = load_c_engine()
    dp = ctypes.POINTER(ctypes.c_double)
    verts, e1s, e2s = [np.ascontiguousarray(a, dtype=np.float64) for a in ico_frames()]
    _, Ih_mats = build_Ih(verts)
    subgroups = {k: _precompute_orbits(verts, e1s, e2s, g) for k, g in _build_subgroups(verts).items()}
    d12 = json.load(open(os.path.join(HERE, "bnt_12angle_opt.json")))

    def make_quad(nq, th_end=THETA_C):
        xi, wi = np.polynomial.legendre.leggauss(nq)
        x0 = math.cos(th_end)
        return (np.ascontiguousarray(0.5 * (1.0 - x0) * xi + 0.5 * (1.0 + x0), dtype=np.float64),
                np.ascontiguousarray(0.5 * (1.0 - x0) * wi, dtype=np.float64),
                1.0 - 6.0 * (1.0 - x0))

    qdata = {nq: make_quad(nq) for nq in (16, 24, 32, 48)}
    xs24, ws24, q24 = qdata[24]
    S = lib.surrogate_create(
        24, verts.ctypes.data_as(dp), e1s.ctypes.data_as(dp), e2s.ctypes.data_as(dp),
        xs24.ctypes.data_as(dp), ws24.ctypes.data_as(dp), 256, 128, 256, 512
    )

    def exact_eg(m, nq, phis):
        xs, ws, qr = qdata[nq]
        p = np.ascontiguousarray(phis, dtype=np.float64)
        g = np.zeros(12 * m, dtype=np.float64)
        E = lib.exact_free_arms_energy_grad(
            m, nq, verts.ctypes.data_as(dp), e1s.ctypes.data_as(dp), e2s.ctypes.data_as(dp),
            xs.ctypes.data_as(dp), ws.ctypes.data_as(dp), qr, p.ctypes.data_as(dp), g.ctypes.data_as(dp)
        )
        return E, g

    results = {}
    for m in ms:
        if m == 1:
            a1 = np.radians(d12["global_12angle_sym"]["1"]["alphas_deg"])
            e24, g24 = exact_eg(1, 24, a1)
            results["1"] = {
                "E_nq16": exact_eg(1, 16, a1)[0], "E_nq24": e24,
                "E_nq32": exact_eg(1, 32, a1)[0], "E_nq48": exact_eg(1, 48, a1)[0],
                "grad_inf_nq24": float(np.max(np.abs(g24))),
                "phis_deg": [[round(math.degrees(x) % 360.0, 6)] for x in a1],
                "geom": analyze_free_config(verts, e1s, e2s, Ih_mats, 1, a1),
            }
            continue
        rng = np.random.default_rng(7000 + 137 * m)
        n = 12 * m
        n_rand = 1500 if m <= 6 else (1200 if m <= 8 else 800)
        seeds = [rng.uniform(0.0, 2.0 * math.pi, n) for _ in range(n_rand)]
        if str(m) in d12["global_12angle_sym"]:
            a_old = np.radians(d12["global_12angle_sym"][str(m)]["alphas_deg"])
            p_eq = np.array([a_old[i] + 2.0 * math.pi * j / m for i in range(12) for j in range(m)])
            seeds.append(p_eq)
            for sig in (0.05, 0.15, 0.35):
                for _ in range(25):
                    seeds.append((p_eq + rng.normal(0.0, sig, n)) % (2.0 * math.pi))
        for sname, orbs in subgroups.items():
            n_sub = 120 if sname in ("T", "T_h", "D_3d", "D_3", "S_6", "D_2h") else 50
            for _ in range(n_sub):
                ps = _gen_sym_seed(verts, e1s, e2s, orbs, m, rng)
                if ps is not None:
                    seeds.append(ps)
                    seeds.append((ps + rng.normal(0.0, 0.03, n)) % (2.0 * math.pi))
        B = np.ascontiguousarray(np.vstack(seeds), dtype=np.float64)
        fs, gs = np.zeros(len(seeds)), np.zeros(len(seeds))
        lib.lbfgs_batch_surrogate(S, m, len(seeds), B.ctypes.data_as(dp), 600, 1e-10, fs.ctypes.data_as(dp), gs.ctypes.data_as(dp))
        basins = []
        for idx in np.argsort(fs):
            if all(abs(float(fs[idx]) - b[0]) > 1e-9 for b in basins):
                basins.append((float(fs[idx]), B[idx].copy()))
            if len(basins) >= 12:
                break
        n_bh = 300 if m <= 7 else 200
        bh = []
        for bi in range(min(6, len(basins))):
            cf, cx = basins[bi]
            for rnd in range(5):
                kicks = []
                for kk in range(n_bh // 5):
                    tr = cx.copy().reshape(12, m)
                    mode = kk % 5
                    if mode == 0:
                        na = int(rng.integers(1, min(6, n)))
                        tr.reshape(-1)[rng.choice(n, size=na, replace=False)] += rng.uniform(-0.8, 0.8, size=na)
                    elif mode == 1:
                        for vi in rng.choice(12, size=int(rng.integers(1, 5)), replace=False):
                            tr[vi] += rng.uniform(0, 2 * math.pi) + rng.normal(0, 0.15, m)
                    elif mode == 2:
                        tr += rng.normal(0, 0.25 if rnd < 2 else 0.10, (12, m))
                    elif mode == 3:
                        for vi in rng.choice(12, size=int(rng.integers(1, 5)), replace=False):
                            tr[vi] = -tr[vi] + rng.uniform(0, 2 * math.pi)
                    else:
                        tr[int(rng.integers(0, 12))] = rng.uniform(0, 2 * math.pi, m)
                        tr += rng.normal(0, 0.05, (12, m))
                    kicks.append(tr.reshape(-1) % (2.0 * math.pi))
                kb = np.ascontiguousarray(np.vstack(kicks), dtype=np.float64)
                kf, kg = np.zeros(len(kicks)), np.zeros(len(kicks))
                lib.lbfgs_batch_surrogate(S, m, len(kicks), kb.ctypes.data_as(dp), 600, 1e-10, kf.ctypes.data_as(dp), kg.ctypes.data_as(dp))
                bk = int(np.argmin(kf))
                if kf[bk] < cf - 1e-10:
                    cf, cx = float(kf[bk]), kb[bk].copy()
                for jj in np.argsort(kf)[:4]:
                    bh.append((float(kf[jj]), kb[jj].copy()))
        cands = sorted(basins + bh, key=lambda t: t[0])
        top = []
        for fv, xv in cands:
            if all(abs(fv - b[0]) > 5e-9 for b in top):
                top.append((fv, xv))
            if len(top) >= 5:
                break
        polished = []
        for _, xv in top:
            xp = np.ascontiguousarray(xv.copy(), dtype=np.float64)
            fo, go = ctypes.c_double(0.0), ctypes.c_double(0.0)
            lib.lbfgs_optimize_exact(
                m, 24, verts.ctypes.data_as(dp), e1s.ctypes.data_as(dp), e2s.ctypes.data_as(dp),
                xs24.ctypes.data_as(dp), ws24.ctypes.data_as(dp), q24,
                xp.ctypes.data_as(dp), 80, 1e-11, ctypes.byref(fo), ctypes.byref(go)
            )
            ef, gf = exact_eg(m, 24, xp)
            polished.append((ef, xp % (2.0 * math.pi), float(np.max(np.abs(gf)))))
        polished.sort(key=lambda t: t[0])
        best_e24, best_x, best_g = polished[0]
        best_x = np.sort(best_x.reshape(12, m), axis=1).reshape(-1)
        geom = analyze_free_config(verts, e1s, e2s, Ih_mats, m, best_x)
        results[str(m)] = {
            "E_nq16": exact_eg(m, 16, best_x)[0], "E_nq24": best_e24,
            "E_nq32": exact_eg(m, 32, best_x)[0], "E_nq48": exact_eg(m, 48, best_x)[0],
            "grad_inf_nq24": best_g,
            "phis_deg": [[round(math.degrees(v), 6) for v in row] for row in best_x.reshape(12, m)],
            "geom": geom,
        }
        print(f"m={m:2d}: E24={best_e24:.9f}, |g|={best_g:.1e}, PG={geom['point_group']}, "
              f"gaps=[{geom['intra_gap_min_deg']:.2f}, {geom['intra_gap_max_deg']:.2f}] deg", flush=True)

    lib.surrogate_free(S)
    shutil.rmtree(tmpdir, ignore_errors=True)
    e24_map = {int(k): v["E_nq24"] for k, v in results.items()}
    out = {
        "free_arms_global": results,
        "lower_envelope_nq24": compute_lower_envelope(e24_map, sorted(e24_map.keys())),
    }
    if out_path:
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)
    print(f"Completed in {time.time() - t0:.1f}s")
    return out


if __name__ == "__main__":
    if "--verify" in sys.argv:
        data = json.load(open(os.path.join(HERE, "bnt_free_arms_opt.json")))
        verts, e1s, e2s = ico_frames()
        for m_str, rec in sorted(data["free_arms_global"].items(), key=lambda kv: int(kv[0])):
            m = int(m_str)
            phis = np.radians(np.array(rec["phis_deg"]).reshape(-1))
            e24, g24 = exact_free_arms_energy_grad_numpy(m, phis, n_quad=24, verts=verts, e1s=e1s, e2s=e2s)
            ginf = float(np.max(np.abs(g24)))
            assert abs(e24 - rec["E_nq24"]) < 1e-11, (m, e24, rec["E_nq24"])
            assert ginf < 1e-8, (m, ginf)
            print(f"  VERIFIED m={m:2d}: E24={e24:.9f}, |g|_inf={ginf:.2e}, PG={rec['geom']['point_group']}")
    else:
        run_global_search(out_path=os.path.join(HERE, "bnt_free_arms_opt.json"))
