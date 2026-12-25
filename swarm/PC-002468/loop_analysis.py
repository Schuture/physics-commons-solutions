"""Shared utilities for Nambu-Goto loop generation, power spectrum P_n,
cusp finder Q (2411.10366 App. A), kink-angle stats, self-intersections,
and adaptive/RK evolution using libbrxn_fast.so."""
import ctypes, math, time
import numpy as np
from scipy.special import kv
from scipy.integrate import quad

def load_brxn(so_path=".tmp/PC-002468/libbrxn_fast.so"):
    lib = ctypes.CDLL(so_path)
    lib.compute_backreaction_fast.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.find_intersections.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.find_intersections.restype = ctypes.c_int
    return lib

def loop_length(da, db):
    return 0.5 * (np.linalg.norm(da, axis=1).sum() + np.linalg.norm(db, axis=1).sum())

def enforce_closure(da, db):
    """Project (da, db) to exact rest-frame closure: sum da = 0, sum db = 0, sum|da| = sum|db|."""
    sa = np.linalg.norm(da, axis=1)
    sb = np.linalg.norm(db, axis=1)
    da = da - (sa[:, None] / sa.sum()) * da.sum(axis=0, keepdims=True)
    db = db - (sb[:, None] / sb.sum()) * db.sum(axis=0, keepdims=True)
    La = np.linalg.norm(da, axis=1).sum()
    Lb = np.linalg.norm(db, axis=1).sum()
    L = 0.5 * (La + Lb)
    da = da * (L / La)
    db = db * (L / Lb)
    return da, db

def brxn_rhs(lib, da, db, eps_rel=1e-10):
    """Returns (d_da_ds, d_db_ds, diag) with closure/rest-frame adjustment per 2411.10366 Sec. III."""
    da = np.ascontiguousarray(da, dtype=np.float64)
    db = np.ascontiguousarray(db, dtype=np.float64)
    na, nb = len(da), len(db)
    dAp = np.zeros((na, 4), dtype=np.float64)
    dBp = np.zeros((nb, 4), dtype=np.float64)
    ma = ctypes.c_int(0)
    lib.compute_backreaction_fast(
        na, da.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        nb, db.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        eps_rel,
        dAp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        dBp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(ma),
    )
    sa = np.linalg.norm(da, axis=1)
    sb = np.linalg.norm(db, axis=1)
    La, Lb = sa.sum(), sb.sum()
    L = 0.5 * (La + Lb)
    dLA = np.sum(sa * dAp[:, 0])
    dLB = np.sum(sb * dBp[:, 0])
    dLavg = 0.5 * (dLA + dLB)
    GA = -2.0 * dLA / L
    GB = -2.0 * dLB / L
    # Raw d(da)/ds = sigma_a * dA'_3vec
    dda = sa[:, None] * dAp[:, 1:]
    ddb = sb[:, None] * dBp[:, 1:]
    sum_dda = dda.sum(axis=0)
    sum_ddb = ddb.sum(axis=0)
    cl_A = np.linalg.norm(sum_dda) / (abs(dLavg) + 1e-30)
    cl_B = np.linalg.norm(sum_ddb) / (abs(dLavg) + 1e-30)
    # Remove residual net spatial drift (rest frame + closure) proportional to segment length
    dda = dda - (sa[:, None] / La) * sum_dda[None, :]
    ddb = ddb - (sb[:, None] / Lb) * sum_ddb[None, :]
    # Match dLA == dLB == dLavg by tiny proportional rescaling
    a3 = da / sa[:, None]
    b3 = db / sb[:, None]
    dLA2 = np.sum(a3 * dda)
    dLB2 = np.sum(b3 * ddb)
    if abs(La) > 0:
        dda = dda + ((dLavg - dLA2) / La) * da
    if abs(Lb) > 0:
        ddb = ddb + ((dLavg - dLB2) / Lb) * db
    diag = {"Gamma_A": float(GA), "Gamma_B": float(GB), "Gamma": float(0.5*(GA+GB)),
            "cl_A": float(cl_A), "cl_B": float(cl_B), "max_act": int(ma.value)}
    return dda, ddb, diag

def find_loop_intersections(lib, da, db, max_out=64):
    da = np.ascontiguousarray(da, dtype=np.float64)
    db = np.ascontiguousarray(db, dtype=np.float64)
    ev = np.zeros((max_out, 5), dtype=np.float64)
    n = lib.find_intersections(
        len(da), da.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        len(db), db.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        max_out, ev.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    return n, ev[:min(n, max_out)]

# ---- Cusp finder & Q coefficient (2411.10366 Appendix A) ----
_H3_CACHE = {}
def _H3(a, sign):
    # Precompute on a log grid in a >= 1 (symmetric under a -> 1/a)
    if not _H3_CACHE:
        ag = np.geomspace(1.0, 1e6, 80)
        for s in (+1, -1):
            vals = []
            for av in ag:
                sa = math.sqrt(av)
                def integrand(z):
                    zp, zm = sa*z, z/sa
                    if zp > 500: return 0.0
                    k1p, k2p = kv(1/3, zp), kv(2/3, zp)
                    k1m, k2m = kv(1/3, zm), kv(2/3, zm)
                    h = (k1m*k1m + k2m*k2m)*(k1p*k1p + k2p*k2p) + s*4*k1m*k2m*k1p*k2p
                    return (z**(7/3)) * h
                v, _ = quad(integrand, 0.0, 40.0/sa, epsabs=0, epsrel=1e-5, limit=100)
                vals.append(v)
            _H3_CACHE[s] = (np.log(ag), np.array(vals))
    la = abs(math.log(max(min(a, 1e6), 1e-6)))
    xs, ys = _H3_CACHE[sign]
    return float(np.interp(la, xs, ys))

def _great_circle_intersect(a1, a2, b1, b2):
    # Two arcs on unit sphere: (a1->a2) and (b1->b2) with angle < pi.
    na = np.cross(a1, a2); nb = np.cross(b1, b2)
    nna, nnb = np.linalg.norm(na), np.linalg.norm(nb)
    if nna < 1e-14 or nnb < 1e-14:
        return None
    line = np.cross(na, nb)
    nl = np.linalg.norm(line)
    if nl < 1e-14:
        return None
    line /= nl
    for p in (line, -line):
        # Check p strictly inside both minor arcs
        if np.dot(np.cross(a1, p), na) >= 0 and np.dot(np.cross(p, a2), na) >= 0:
            if np.dot(np.cross(b1, p), nb) >= 0 and np.dot(np.cross(p, b2), nb) >= 0:
                return p
    return None

def compute_cusps_and_Q(da, db, n_phi=48):
    """Find all crossings of piecewise-linear A', B' great-circle arcs on the unit sphere,
    and compute the cusp coefficient Q (P_n = Q n^(-4/3)) using 2411.10366 App. A."""
    sa = np.linalg.norm(da, axis=1); sb = np.linalg.norm(db, axis=1)
    L = 0.5 * (sa.sum() + sb.sum())
    A3 = da / sa[:, None]; B3 = db / sb[:, None]
    na, nb = len(A3), len(B3)
    cusps = []
    pref = 32.0 * (1.5)**(1/3) / (math.pi**(7/3) * L**(2/3))
    phis = (np.arange(n_phi) + 0.5) * (math.pi / n_phi)
    dphi = math.pi / n_phi
    Q_tot = 0.0
    for i in range(na):
        i2 = (i + 1) % na
        a1, a2 = A3[i], A3[i2]
        ang_a = math.acos(max(-1.0, min(1.0, float(np.dot(a1, a2)))))
        if ang_a < 1e-12: continue
        # Uniform-energy estimate for |A''|: angle / (0.5*(sa[i]+sa[i2]))
        dsv = 0.5 * (sa[i] + sa[i2])
        alpha_m = ang_a / dsv
        for j in range(nb):
            j2 = (j + 1) % nb
            b1, b2 = B3[j], B3[j2]
            p = _great_circle_intersect(a1, a2, b1, b2)
            if p is None: continue
            ang_b = math.acos(max(-1.0, min(1.0, float(np.dot(b1, b2)))))
            if ang_b < 1e-12: continue
            dsu = 0.5 * (sb[j] + sb[j2])
            alpha_p = ang_b / dsu
            # Tangent directions in plane perpendicular to p
            tA = a2 - a1; tA -= np.dot(tA, p)*p; tA /= (np.linalg.norm(tA) + 1e-30)
            tB = b2 - b1; tB -= np.dot(tB, p)*p; tB /= (np.linalg.norm(tB) + 1e-30)
            e1 = tA
            e2 = np.cross(p, e1)
            phi_m = 0.0
            phi_p = math.atan2(float(np.dot(tB, e2)), float(np.dot(tB, e1)))
            # Azimuthal integral
            sp = np.sin(phis - phi_p); sm = np.sin(phis - phi_m)
            # Avoid exact zero at sin=0 (midpoint grid avoids phi_m=0)
            q_val = 0.0
            for k in range(n_phi):
                s1, s2 = float(sp[k]), float(sm[k])
                if abs(s1) < 1e-6 or abs(s2) < 1e-6: continue
                a_par = (alpha_m / alpha_p) * abs(s1 / s2)**3
                sgn = 1 if (s1 * s2 > 0) else -1
                q_val += _H3(a_par, sgn) / ((alpha_p * alpha_m)**(1/3) * abs(s1 * s2))
            Q_c = pref * q_val * dphi
            Q_tot += Q_c
            cusps.append({"i": i, "j": j, "dir": p.tolist(), "alpha_A": alpha_m, "alpha_B": alpha_p,
                          "ang_A": ang_a, "ang_B": ang_b, "Q": Q_c})
    return cusps, Q_tot

# ---- Kink angle statistics ----
def kink_angle_stats(da, db):
    sa = np.linalg.norm(da, axis=1); sb = np.linalg.norm(db, axis=1)
    A3 = da / sa[:, None]; B3 = db / sb[:, None]
    dA = np.sum(A3 * np.roll(A3, -1, axis=0), axis=1)
    dB = np.sum(B3 * np.roll(B3, -1, axis=0), axis=1)
    ang = np.concatenate([np.arccos(np.clip(dA, -1.0, 1.0)), np.arccos(np.clip(dB, -1.0, 1.0))])
    return {
        "n_seg": len(ang),
        "median_deg": float(np.degrees(np.median(ang))),
        "mean_deg": float(np.degrees(np.mean(ang))),
        "max_deg": float(np.degrees(np.max(ang))),
        "frac_gt_10deg": float(np.mean(ang > math.radians(10))),
        "frac_gt_30deg": float(np.mean(ang > math.radians(30))),
        "sum_theta": float(np.sum(ang)),
        "sum_theta2": float(np.sum(ang**2)),
    }

# ---- Power spectrum P_n via sphere triangulation (Fibonacci sphere) ----
def fibonacci_sphere(M_dir=1024):
    idx = np.arange(M_dir) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / M_dir)
    theta = math.pi * (1.0 + 5.0**0.5) * idx
    n = np.stack([np.sin(phi)*np.cos(theta), np.sin(phi)*np.sin(theta), np.cos(phi)], axis=1)
    # Build orthonormal tangent frame (e1, e2) perp to n
    ref = np.where(np.abs(n[:, 2:3]) < 0.9, np.array([[0., 0., 1.]]), np.array([[1., 0., 0.]]))
    e1 = np.cross(n, ref); e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(n, e1)
    return n, e1, e2

def compute_Pn(da, db, ns, M_dir=1024):
    """Exact piecewise-linear P_n formula (2411.10366 Eqs. 21-23) averaged over M_dir Fibonacci sphere directions."""
    sa = np.linalg.norm(da, axis=1); sb = np.linalg.norm(db, axis=1)
    L = 0.5 * (sa.sum() + sb.sum())
    A3 = da / sa[:, None]; B3 = db / sb[:, None]
    # Node positions A_i, B_j (start of segment i)
    A_node = np.vstack([np.zeros((1, 3)), np.cumsum(da, axis=0)[:-1]])
    B_node = np.vstack([np.zeros((1, 3)), np.cumsum(db, axis=0)[:-1]])
    v_node = np.concatenate([[0.0], np.cumsum(sa)[:-1]])
    u_node = np.concatenate([[0.0], np.cumsum(sb)[:-1]])
    # Precompute previous A'_3vec, B'_3vec
    A3_prev = np.roll(A3, 1, axis=0)
    B3_prev = np.roll(B3, 1, axis=0)

    nhat, e1, e2 = fibonacci_sphere(M_dir)
    dOmega = 4.0 * math.pi / M_dir
    ns = np.asarray(ns, dtype=np.float64)
    Pn = np.zeros(len(ns), dtype=np.float64)

    # Batch directions to stay low-RAM
    batch = 64
    for s0 in range(0, M_dir, batch):
        s1 = min(M_dir, s0 + batch)
        nh = nhat[s0:s1] # (B, 3)
        ex = e1[s0:s1]; ey = e2[s0:s1]
        # p_i = (v_i - nhat . A_i) / L  shape (B, na)
        pA = (v_node[None, :] - nh @ A_node.T) / L
        pB = (u_node[None, :] - nh @ B_node.T) / L
        denA = 1.0 - nh @ A3.T # (B, na)
        denAp = 1.0 - nh @ A3_prev.T
        denB = 1.0 - nh @ B3.T # (B, nb)
        denBp = 1.0 - nh @ B3_prev.T
        denA = np.where(np.abs(denA) < 1e-12, 1e-12, denA)
        denAp = np.where(np.abs(denAp) < 1e-12, 1e-12, denAp)
        denB = np.where(np.abs(denB) < 1e-12, 1e-12, denB)
        denBp = np.where(np.abs(denBp) < 1e-12, 1e-12, denBp)
        cxA = (ex @ A3_prev.T)/denAp - (ex @ A3.T)/denA
        cyA = (ey @ A3_prev.T)/denAp - (ey @ A3.T)/denA
        cxB = (ex @ B3_prev.T)/denBp - (ex @ B3.T)/denB
        cyB = (ey @ B3_prev.T)/denBp - (ey @ B3.T)/denB
        # Note Eq. (22) of 2411.10366: dP/dOmega = 8 pi G mu^2 * n^2 * (|I|^2|J|^2 + 4 Im Im)
        # Wait: check factor of 8 pi vs 1! Eq. (22) omits 8pi (put in Eq. 26: 8pi G mu^2)!
        # Let's check: I^{(n)} = 1/(2pi i n) sum c e^{-2pi i n p}, so n^2 |I|^2 |J|^2 has 1/(16 pi^4 n^2).
        # Multiply by 8 pi => P_n = (8 pi / (16 pi^4 n^2)) * ... = (1 / (2 pi^3 n^2)) * ...
        # We will calibrate & check sum P_n == Gamma against GV analytic 64 ln 2!
        for k, n in enumerate(ns):
            eA = np.exp(-2j * math.pi * n * pA)
            eB = np.exp(-2j * math.pi * n * pB)
            Ix = np.sum(cxA * eA, axis=1)
            Iy = np.sum(cyA * eA, axis=1)
            Jx = np.sum(cxB * eB, axis=1)
            Jy = np.sum(cyB * eB, axis=1)
            I2 = np.abs(Ix)**2 + np.abs(Iy)**2
            J2 = np.abs(Jx)**2 + np.abs(Jy)**2
            val = I2 * J2 + 4.0 * np.imag(Ix * np.conj(Iy)) * np.imag(Jx * np.conj(Jy))
            Pn[k] += np.sum(val) * dOmega
    # Factor: 8 pi * (1 / (2 pi n))^4 * n^2 = 8 pi / (16 pi^4 n^2) = 1 / (2 pi^3 n^2)
    Pn *= 1.0 / (2.0 * math.pi**3 * ns**2)
    return Pn

# ---- Adaptive RK23 (Bogacki-Shampine) integrator in s ----
def evolve_loop(lib, da0, db0, chi_targets=(0.1, 0.2, 0.3, 0.5, 0.7),
                eps_rel=1e-10, rtol=3e-3, ds_init=5e-5, ds_max=1e-3, max_steps=600,
                check_isect=False, verbose=False):
    da = da0.copy(); db = db0.copy()
    da, db = enforce_closure(da, db)
    L0 = loop_length(da, db)
    s = 0.0
    ds = ds_init
    target_idx = 0
    snapshots = {}
    history = []
    # Initial RHS
    k1a, k1b, d1 = brxn_rhs(lib, da, db, eps_rel)
    chi0 = 0.0
    history.append({"step": 0, "s": 0.0, "chi": 0.0, "L": float(L0), **d1, **kink_angle_stats(da, db)})
    if 0.0 in chi_targets:
        snapshots[0.0] = (da.copy(), db.copy(), s, dict(d1))
    chi_targets = sorted([c for c in chi_targets if c > 0.0])

    n_evals = 1
    step = 0
    t_start = time.perf_counter()
    while target_idx < len(chi_targets) and step < max_steps:
        ds = min(ds, ds_max)
        # Bogacki-Shampine RK23 (3rd order step, 2nd order error estimate, FSAL!)
        da2 = da + 0.5 * ds * k1a; db2 = db + 0.5 * ds * k1b
        k2a, k2b, _ = brxn_rhs(lib, da2, db2, eps_rel); n_evals += 1
        da3 = da + 0.75 * ds * k2a; db3 = db + 0.75 * ds * k2b
        k3a, k3b, _ = brxn_rhs(lib, da3, db3, eps_rel); n_evals += 1
        da_new = da + ds * ((2/9)*k1a + (1/3)*k2a + (4/9)*k3a)
        db_new = db + ds * ((2/9)*k1b + (1/3)*k2b + (4/9)*k3b)
        da_new, db_new = enforce_closure(da_new, db_new)
        # Check for collapsed segments
        if np.min(np.linalg.norm(da_new, axis=1)) < 1e-9*L0 or np.min(np.linalg.norm(db_new, axis=1)) < 1e-9*L0:
            ds *= 0.5
            if ds < 1e-8:
                if verbose: print("  Stopped: segment collapsed")
                break
            continue
        k4a, k4b, d4 = brxn_rhs(lib, da_new, db_new, eps_rel); n_evals += 1
        # Embedded 2nd-order solution error
        ea = ds * ((-5/72)*k1a + (1/12)*k2a + (1/9)*k3a - (1/8)*k4a)
        eb = ds * ((-5/72)*k1b + (1/12)*k2b + (1/9)*k3b - (1/8)*k4b)
        scale_a = np.maximum(np.linalg.norm(da_new, axis=1), 1e-3 * L0 / len(da))
        scale_b = np.maximum(np.linalg.norm(db_new, axis=1), 1e-3 * L0 / len(db))
        err = max(np.sqrt(np.mean(np.sum(ea**2, axis=1) / scale_a**2)),
                  np.sqrt(np.mean(np.sum(eb**2, axis=1) / scale_b**2)))
        err_ratio = err / rtol
        if err_ratio <= 1.2 or ds <= 1e-7:
            L_old = loop_length(da, db)
            L_new = loop_length(da_new, db_new)
            chi_old = 1.0 - L_old / L0
            chi_new = 1.0 - L_new / L0
            # Interpolate linearly to hit any crossed chi_targets cleanly
            while target_idx < len(chi_targets) and chi_new >= chi_targets[target_idx]:
                ct = chi_targets[target_idx]
                f = (ct - chi_old) / (chi_new - chi_old + 1e-30)
                das = da + f * (da_new - da)
                dbs = db + f * (db_new - db)
                das, dbs = enforce_closure(das, dbs)
                snapshots[ct] = (das, dbs, s + f * ds, dict(d4))
                target_idx += 1
            da, db = da_new, db_new
            k1a, k1b = k4a, k4b
            s += ds
            step += 1
            rec = {"step": step, "s": float(s), "chi": float(chi_new), "L": float(L_new), **d4, **kink_angle_stats(da, db)}
            if check_isect and (step % 5 == 0 or target_idx > 0):
                ni, _ = find_loop_intersections(lib, da, db, max_out=8)
                rec["n_isect"] = int(ni)
            history.append(rec)
            if verbose and (step % 10 == 0 or target_idx == len(chi_targets)):
                print(f"  step={step:3d} s={s:.5f} chi={chi_new:.4f} G={d4['Gamma']:.2f} ds={ds:.2e} err={err:.2e} ev={n_evals} t={time.perf_counter()-t_start:.1f}s")
            fac = 0.9 * (err_ratio + 1e-12)**(-1.0/3.0)
            ds *= min(2.0, max(0.3, fac))
        else:
            fac = 0.9 * err_ratio**(-1.0/3.0)
            ds *= max(0.25, fac)
    return snapshots, history, n_evals
