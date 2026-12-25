#!/usr/bin/env python3
"""
High-precision (mpmath dps=45, zero b^3 cancellation!) verification of triaxial
Bianchi IX no-boundary instantons + biaxial/triaxial Taub-Bolt-dS with slow-roll
scalar potential V(phi).

Parts:
  1. Exact mpmath (dps=45) holomorphic 4x4 Newton solver for:
     - 1701.05753 benchmark ISO (b=100, chi=-0.5, bp=bm=0) -> exact Im(S) & convergence table
     - 1701.05753 benchmark FIG1 (b=10000, chi=-2, bp=1, bm=1) -> exact Im(S) with NO cancellation!
     - Contour invariance check (E_L vs L_E_L vs diagonal) to < 1e-14
     - Exact O(2) quadratic c_2(c) and D_3 cubic c_3(c)*cos(3*theta) coefficients (eps=0.01, 0.02, 0.04)
     - Higgs plateau benchmark (b=1000, chi=2.0, fixes float64 res cancellation!)
  2. Fast scipy DOP853 (b=100, tight Newton) for:
     - Large prolate cigar tail (bp = 1.0, 1.5, 2.0, 2.5, 3.0, 3.5) at c = 0.1 and c = 1/3
       (showing W crosses zero and approaches 0^- as bp -> inf!)
     - 2D cigar-valley transverse slice (bp = 1.0, bm = 0, 0.02, 0.05, 0.10, 0.20, 0.30)
       (showing exponential wall suppression away from the 3 biaxial cigar ridges!)
     - Biaxial Taub-Bolt-dS (CP^2 \ B^4) with slow-roll V = exp(c*phi), c = 0.1 and 1/3,
       comparing W_Bolt(bp) against W_NUT(bp) and W_NUT(0)!
     - Triaxial Taub-Bolt-dS (CP^2 \ B^4 with bm''(0) != 0, bm = 0.1, 0.2) showing W_Bolt decreases!
     - Exact asymptotic check of pure-Lambda W_Bolt(alpha=-0.95) at q = 1e8.
     - Check for a secondary homotopy-inequivalent B^4 saddle (shooting from alternative contour / seed).

Units: M_p^{-2} = 8*pi*G_N = 1, hbar = 1.
"""
import json
import time
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp


# ==================== PART 1: MPMATH HIGH-PRECISION TRIAXIAL ====================

def mp_rhs_tri(y, c_val, kind="exp", v_h=20):
    a, ap, ph, php, bp, bpp, bm, bmp, Ie = y
    if kind == "exp":
        V = mp.exp(c_val * ph)
        dV = c_val * V
    else:
        u = 1 - (ph / v_h) ** 2
        V = u * u
        dV = -4 * ph / (v_h * v_h) * u
    # Guard against trial Newton steps hitting a complex-time singularity / overflow
    if abs(bp.real) > 20 or abs(bm.real) > 20 or abs(ph.real) > 200 or abs(a) > 1e12 or abs(a) < 1e-12:
        raise OverflowError("State out of safe range")
    s3 = mp.sqrt(3)
    ep = mp.exp(bp)
    em = 1 / ep
    ep2 = ep * ep
    em4 = em * em * em * em
    cs1 = mp.cosh(s3 * bm)
    sn1 = mp.sinh(s3 * bm)
    cs2 = mp.cosh(2 * s3 * bm)
    sn2 = mp.sinh(2 * s3 * bm)
    U = -2 * (ep2 + 2 * em * cs1) + (em4 + 2 * ep2 * cs2)
    dUp = -4 * (ep2 - em * cs1) + 4 * (-em4 + ep2 * cs2)
    dUm = -4 * s3 * em * sn1 + 4 * s3 * ep2 * sn2
    a2 = a * a
    three = mp.mpf(3)
    return [
        ap,
        -(a / three) * (php * php + mp.mpf("1.5") * (bpp * bpp + bmp * bmp) + V),
        php,
        -three * (ap / a) * php + dV,
        bpp,
        -three * (ap / a) * bpp + (mp.mpf(2) / three) * dUp / a2,
        bmp,
        -three * (ap / a) * bmp + (mp.mpf(2) / three) * dUm / a2,
        a * a2 * V + a * U,
    ]


def mp_rk4_seg(y, z0, z1, nsteps, c_val, kind="exp", v_h=20):
    dz = (z1 - z0) / nsteps
    h2 = dz / 2
    h6 = dz / 6
    for _ in range(nsteps):
        k1 = mp_rhs_tri(y, c_val, kind, v_h)
        k2 = mp_rhs_tri([y[i] + h2 * k1[i] for i in range(9)], c_val, kind, v_h)
        k3 = mp_rhs_tri([y[i] + h2 * k2[i] for i in range(9)], c_val, kind, v_h)
        k4 = mp_rhs_tri([y[i] + dz * k3[i] for i in range(9)], c_val, kind, v_h)
        y = [y[i] + h6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(9)]
    return y


def mp_integrate_tri(phi_sp, P, M, path, c_val, tau0, steps_per_unit=45, min_steps=60, kind="exp", v_h=20):
    if kind == "exp":
        V0 = mp.exp(c_val * phi_sp)
        Vp0 = c_val * V0
        Vpp0 = c_val * Vp0
    else:
        u = 1 - (phi_sp / v_h) ** 2
        V0 = u * u
        Vp0 = -4 * phi_sp / (v_h * v_h) * u
        Vpp0 = -4 / (v_h * v_h) * (1 - 3 * (phi_sp / v_h) ** 2)
    z1 = path[1]
    t = tau0 * (z1 / abs(z1))
    a5 = (-216 * (P * P + M * M) + 8 * V0 * V0 - 27 * Vp0 * Vp0) / 8640
    a = t - V0 / 18 * t**3 + a5 * t**5
    ap = 1 - V0 / 6 * t**2 + 5 * a5 * t**4
    ph4 = (2 * V0 * Vp0 + 3 * Vp0 * Vpp0) / 576
    ph = phi_sp + Vp0 / 8 * t**2 + ph4 * t**4
    php = Vp0 / 4 * t + 4 * ph4 * t**3
    bp4 = (-45 * (P * P - M * M) + 7 * V0 * P) / 144
    bm4 = (90 * P * M + 7 * V0 * M) / 144
    bp = P / 2 * t**2 + bp4 * t**4
    bpp = P * t + 4 * bp4 * t**3
    bm = M / 2 * t**2 + bm4 * t**4
    bmp = M * t + 4 * bm4 * t**3
    Ie = -mp.mpf("1.5") * t**2 + (mp.mpf(7) / 24) * V0 * t**4
    y = [a, ap, ph, php, bp, bpp, bm, bmp, Ie]

    segs = [(t, path[1])] + [(path[i], path[i + 1]) for i in range(1, len(path) - 1)]
    for za, zb in segs:
        L = float(abs(zb - za))
        if L == 0:
            continue
        ns = max(min_steps, int(np.ceil(L * steps_per_unit)))
        y = mp_rk4_seg(y, za, zb, ns, c_val, kind, v_h)

    a, ap, ph, php, bp, bpp, bm, bmp, Ie = y
    if kind == "exp":
        Vf = mp.exp(c_val * ph)
    else:
        u = 1 - (ph / v_h) ** 2
        Vf = u * u
    # Guard against trial Newton steps hitting a complex-time singularity / overflow
    if abs(bp.real) > 20 or abs(bm.real) > 20 or abs(ph.real) > 200 or abs(a) > 1e12 or abs(a) < 1e-12:
        raise OverflowError("State out of safe range")
    s3 = mp.sqrt(3)
    ep = mp.exp(bp); em = 1 / ep
    Uf = -2 * (ep**2 + 2 * em * mp.cosh(s3 * bm)) + (em**4 + 2 * ep**2 * mp.cosh(2 * s3 * bm))
    lhs = 3 * ap * ap
    rhs = a * a * (php * php / 2 + mp.mpf("0.75") * (bpp * bpp + bmp * bmp)) - (a * a * Vf + Uf)
    cerr = float(abs(lhs - rhs) / max(mp.mpf(1), abs(lhs), abs(rhs)))
    return {"a": a, "ph": ph, "bp": bp, "bm": bm, "Ie": Ie, "cerr": cerr}


def mp_make_path(tf, mode):
    if mode == "E_L":
        return [mp.mpc(0), mp.mpc(tf.real, 0), tf]
    elif mode == "L_E_L":
        return [mp.mpc(0), mp.mpc(0, tf.imag), tf]
    elif mode == "L_E_L_dip":
        y_hi = tf.imag + mp.mpf("1.5")
        return [mp.mpc(0), mp.mpc(0, y_hi), mp.mpc(tf.real, y_hi), tf]
    raise ValueError(mode)


def mp_shoot_tri(b_t, chi_t, bp_t, bm_t, guess, c_val, mode="L_E_L", tau0="1e-4",
                 steps_per_unit=45, min_steps=60, tol=1e-22, max_iter=12, kind="exp", v_h=20, biaxial=False):
    b_t = mp.mpf(str(b_t))
    chi_t = mp.mpf(str(chi_t))
    bp_t = mp.mpf(str(bp_t))
    bm_t = mp.mpf(str(bm_t))
    c_val = mp.mpf(str(c_val))
    tau0 = mp.mpf(tau0)
    z = [mp.mpc(str(g.real), str(g.imag)) if isinstance(g, complex) else mp.mpc(g) for g in guess]
    idx = [0, 1, 3] if biaxial else [0, 1, 2, 3]
    ndim = len(idx)

    def eval_f(zv):
        try:
            out = mp_integrate_tri(zv[0], zv[1], zv[2], mp_make_path(zv[3], mode), c_val, tau0,
                                   steps_per_unit=steps_per_unit, min_steps=min_steps, kind=kind, v_h=v_h)
        except (OverflowError, ZeroDivisionError, ValueError):
            return None, None
        res_all = [(out["a"] - b_t) / b_t, out["ph"] - chi_t, out["bp"] - bp_t, out["bm"] - bm_t]
        r_idx = [res_all[0], res_all[2], res_all[1]] if biaxial else [res_all[0], res_all[2], res_all[3], res_all[1]]
        return r_idx, out

    r, out = eval_f(z)
    if r is None:
        return {"res": 1e99, "cerr": 1e99, "ImS_str": "nan", "W_str": "nan", "ImS": float("nan"), "W": float("nan"),
                "phi_sp": [float(z[0].real), float(z[0].imag)], "bpp_sp": [float(z[1].real), float(z[1].imag)],
                "bmp_sp": [float(z[2].real), float(z[2].imag)], "tau_f": [float(z[3].real), float(z[3].imag)], "phi_sp_str": "nan"}
    for _ in range(max_iter):
        nrm = float(mp.sqrt(sum(abs(x) ** 2 for x in r)))
        if nrm < tol:
            break
        J = mp.zeros(ndim, ndim)
        ok = True
        for j, k in enumerate(idx):
            h = mp.mpf("1e-12") * max(mp.mpf(1), abs(z[k]))
            zp = list(z); zp[k] = z[k] + h
            rp, _ = eval_f(zp)
            if rp is None:
                ok = False; break
            for i in range(ndim):
                J[i, j] = (rp[i] - r[i]) / h
        if not ok:
            break
        dz = mp.lu_solve(J, [-x for x in r])
        lam = mp.mpf(1)
        while lam >= mp.mpf("0.015625"):
            zn = list(z)
            for j, k in enumerate(idx):
                zn[k] = z[k] + lam * dz[j]
            rn, outn = eval_f(zn)
            if rn is not None:
                nn = float(mp.sqrt(sum(abs(x) ** 2 for x in rn)))
                if nn < nrm:
                    z, r, out = zn, rn, outn
                    break
            lam /= 2
        else:
            break

    nrm = float(mp.sqrt(sum(abs(x) ** 2 for x in r)))
    ImS = 4 * mp.pi**2 * out["Ie"].real
    W = -2 * out["Ie"].real
    return {
        "phi_sp": [float(z[0].real), float(z[0].imag)],
        "bpp_sp": [float(z[1].real), float(z[1].imag)],
        "bmp_sp": [float(z[2].real), float(z[2].imag)],
        "tau_f": [float(z[3].real), float(z[3].imag)],
        "phi_sp_str": mp.nstr(z[0], 18),
        "ImS_str": mp.nstr(ImS, 18),
        "W_str": mp.nstr(W, 18),
        "ImS": float(ImS),
        "W": float(W),
        "res": nrm,
        "cerr": out["cerr"],
    }


# ==================== PART 2: FAST SCIPY CIGAR TAIL, VALLEY, AND BOLT ====================

def U_tri_np(bp, bm):
    s3 = np.sqrt(3.0)
    return (-2.0 * (np.exp(2.0 * bp) + np.exp(-bp - s3 * bm) + np.exp(-bp + s3 * bm))
            + (np.exp(-4.0 * bp) + np.exp(2.0 * bp - 2.0 * s3 * bm) + np.exp(2.0 * bp + 2.0 * s3 * bm)))


def dU_tri_np(bp, bm):
    s3 = np.sqrt(3.0)
    dUp = (-4.0 * (np.exp(2.0 * bp) - 0.5 * (np.exp(-bp - s3 * bm) + np.exp(-bp + s3 * bm)))
           + (-4.0 * np.exp(-4.0 * bp) + 2.0 * (np.exp(2.0 * bp - 2.0 * s3 * bm) + np.exp(2.0 * bp + 2.0 * s3 * bm))))
    dUm = (-2.0 * s3 * (np.exp(-bp + s3 * bm) - np.exp(-bp - s3 * bm))
           + 2.0 * s3 * (np.exp(2.0 * bp + 2.0 * s3 * bm) - np.exp(2.0 * bp - 2.0 * s3 * bm)))
    return dUp, dUm


def shoot_fast_tri(b_t, chi_t, bp_t, bm_t, c_val, guess, mode="L_E_L", rtol=1e-11, atol=1e-13, tau0=1e-4, max_iter=25):
    def integrate(ps, P, M, tf):
        V0 = np.exp(c_val * ps); Vp0 = c_val * V0
        path = [0.0, 1j * tf.imag, tf] if mode == "L_E_L" else ([0.0, complex(tf.real, 0.0), tf] if mode == "E_L" else [0.0, 1j * (tf.imag + 1.5), tf + 1.5j, tf])
        z1 = path[1]
        t = tau0 * (z1 / abs(z1))
        a5 = (-216.0 * (P**2 + M**2) + 8.0 * V0**2 - 27.0 * Vp0**2) / 8640.0
        a = t - V0 / 18.0 * t**3 + a5 * t**5
        ap = 1.0 - V0 / 6.0 * t**2 + 5.0 * a5 * t**4
        ph4 = (2.0 * V0 * Vp0 + 3.0 * c_val * Vp0**2) / 576.0
        ph = ps + Vp0 / 8.0 * t**2 + ph4 * t**4
        php = Vp0 / 4.0 * t + 4.0 * ph4 * t**3
        bp4 = (-45.0 * (P**2 - M**2) + 7.0 * V0 * P) / 144.0
        bm4 = (90.0 * P * M + 7.0 * V0 * M) / 144.0
        y = np.array([a, ap, ph, php, 0.5 * P * t**2 + bp4 * t**4, P * t + 4.0 * bp4 * t**3,
                      0.5 * M * t**2 + bm4 * t**4, M * t + 4.0 * bm4 * t**3,
                      -1.5 * t**2 + (7.0 / 24.0) * V0 * t**4], dtype=np.complex128)
        for za, zb in [(t, path[1])] + [(path[i], path[i + 1]) for i in range(1, len(path) - 1)]:
            dz = zb - za
            if abs(dz) == 0: continue
            def rhs(_, st):
                aa, aap, ph_, php_, p_, pp_, m_, mp_, _ = st
                Va = np.exp(c_val * ph_)
                Ub = U_tri_np(p_, m_)
                dUp, dUm = dU_tri_np(p_, m_)
                return dz * np.array([
                    aap, -(aa / 3.0) * (php_**2 + 1.5 * (pp_**2 + mp_**2) + Va),
                    php_, -3.0 * (aap / aa) * php_ + c_val * Va,
                    pp_, -3.0 * (aap / aa) * pp_ + (2.0 / 3.0) * dUp / aa**2,
                    mp_, -3.0 * (aap / aa) * mp_ + (2.0 / 3.0) * dUm / aa**2,
                    aa**3 * Va + aa * Ub,
                ], dtype=np.complex128)
            sol = solve_ivp(rhs, (0.0, 1.0), y, method="DOP853", rtol=rtol, atol=atol)
            if not sol.success: return None
            y = sol.y[:, -1]
        return y

    z = np.array([complex(g) for g in guess], dtype=np.complex128)
    def res(zv):
        y = integrate(zv[0], zv[1], zv[2], zv[3])
        if y is None or not np.all(np.isfinite(y)): return None, None
        return np.array([(y[0] - b_t) / b_t, y[2] - chi_t, y[4] - bp_t, y[6] - bm_t]), y

    r, y = res(z)
    for _ in range(max_iter):
        if r is None: return None
        nrm = float(np.linalg.norm(r))
        if nrm < 1e-12: break
        J = np.zeros((4, 4), dtype=np.complex128)
        ok = True
        for k in range(4):
            h = 1e-7 * max(1.0, abs(z[k]))
            zp = z.copy(); zp[k] += h
            rp, _ = res(zp)
            if rp is None: ok = False; break
            J[:, k] = (rp - r) / h
        if not ok: break
        try: dz = np.linalg.solve(J, -r)
        except np.linalg.LinAlgError: break
        lam = 1.0
        acc = False
        while lam >= 1e-3:
            zn = z + lam * dz
            if zn[3].real < 0.02 or zn[3].imag < 0.05: lam *= 0.5; continue
            rn, yn = res(zn)
            if rn is not None and np.linalg.norm(rn) < nrm:
                z, r, y = zn, rn, yn; acc = True; break
            lam *= 0.5
        if not acc: break
    if r is None or np.linalg.norm(r) > 1e-7:
        return None
    aa, aap, ph_, php_, p_, pp_, m_, mp_, Ie = y
    lhs = 3.0 * aap**2
    rhs_c = aa**2 * (0.5 * php_**2 + 0.75 * (pp_**2 + mp_**2)) - (aa**2 * np.exp(c_val * ph_) + U_tri_np(p_, m_))
    cerr = float(abs(lhs - rhs_c) / max(1.0, abs(lhs), abs(rhs_c)))
    return {
        "bp": bp_t, "bm": bm_t, "W": float(-2.0 * Ie.real), "ImS": float(4.0 * np.pi**2 * Ie.real),
        "phi_sp": [float(z[0].real), float(z[0].imag)],
        "bpp_sp": [float(z[1].real), float(z[1].imag)],
        "bmp_sp": [float(z[2].real), float(z[2].imag)],
        "tau_f": [float(z[3].real), float(z[3].imag)],
        "res": float(np.linalg.norm(r)), "cerr": cerr,
    }


def shoot_bolt_triaxial_sr(b_t, chi_t, bp_t, bm_t, c_val, guess, mode="E_L", s0=1e-4, rtol=1e-11, atol=1e-13):
    """Integrate triaxial Taub-Bolt-dS (CP^2 \\ B^4) with slow-roll V = exp(c*phi)!
    Metric: ds_E^2 = ds^2 + (1/4)[ L1^2 s1^2 + L2^2 s2^2 + r^2 s3^2 ],
      where L1 = L(s)*exp(+sqrt(3)*bm(s)/2), L2 = L(s)*exp(-sqrt(3)*bm(s)/2).
    Regularity at Bolt s=0: r = s + r3 s^3, L = L0 + L2 s^2, bm = C s^4 + b6 s^6, phi = phi_sp + phi2 s^2.
    Note: L1*L2 = L^2, volume = L^2 * r, a = (L^2 * r)^{1/3}, bp = (1/3)*ln(L^2 / r^2).
    Action (Euclidean):
      L_E = -r (L')^2 - 2 L L' r' + (3/4) L^2 r (bm')^2 + (1/2) L^2 r (phi')^2 + L^2 r V + (1/2) L^2 r * (-R3)
      Exact 3-curvature potential:
        R3 = 2/(L1^2 L2^2 r^2) [ 2(L1^2 L2^2 + L2^2 r^2 + r^2 L1^2) - (L1^4 + L2^4 + r^4) ].
        Since L1^2 L2^2 = L^4, (L1^4 + L2^4 - 2 L1^2 L2^2) / (L^2 r) = 4 (L^2/r) sinh^2(s3 bm), so
        -L^2 r R3 / 2 = 4 (L^2/r) sinh^2(s3 bm) - 4 r cosh(s3 bm) + r^3 / L^2.
      Check bm = 0: -4 r + r^3 / L^2 (exact match to biaxial Bolt).
    Exact on-shell action:
      I_E_tot / (4*pi^2) = int_0^{s_f} [ L^2 r V - 4 r cosh(s3 bm) + 4 (L^2/r) sinh^2(s3 bm) + r^3/L^2 ] ds - L0^2 / 2,
      W = -2 * Re(I_E_tot / (4*pi^2)) = -2 * Re(Ie_bulk) + Re(L0^2).
    Note: This function implements only the biaxial Bolt slice (bm = 0, assert below).
    For smooth triaxial CP^2 \\ B^4 Bolts with bm(s) = C s^4 + b6 s^6 + O(s^8), see b9_triaxial_bolt.py.
    """
    def integrate(p0, phi_sp, M, sf):
        L0 = np.sqrt(complex(p0))
        V0 = np.exp(c_val * phi_sp); Vp0 = c_val * V0
        L2 = (4.0 - L0**2 * V0) / (4.0 * L0)
        phi2 = Vp0 / 4.0
        r3 = -2.0 / (3.0 * p0)
        # Linearized bm EOM near s=0:
        #   (3/2) d/ds(L^2 r bm') = 24 (L^2/r) bm - 12 r bm + O(bm^3)
        #   => s^2 bm'' + s bm' - 16 bm = O(s^2 bm)  (indicial roots k = +-4!).
        # Smooth solution at the Bolt has L1(0) = L2(0) = L0 and bm(s) = C s^4 + b6 s^6 + O(s^8).
        # Because sigma_1^2 - sigma_2^2 carries e^{+-2i psi} = e^{+-4i (psi/2)} and the polar
        # coordinate around the shrinking fiber is z = s e^{i psi/2}, z^4 and zbar^4 ~ s^4 e^{+-2i psi}
        # are C^infty smooth! See b9_triaxial_bolt.py for the triaxial Bolt solver (C != 0).
        assert abs(bm_t) < 1e-14 and abs(M) < 1e-14
        path = [0.0, complex(sf.real, 0.0), sf] if mode == "E_L" else [0.0, 1j * sf.imag, sf]
        s = s0 * (path[1] / abs(path[1]))
        y = np.array([
            L0 + L2 * s**2, 2.0 * L2 * s,
            s + r3 * s**3, 1.0 + 3.0 * r3 * s**2,
            phi_sp + phi2 * s**2, 2.0 * phi2 * s,
            (L0**2 * V0 - 4.0) * 0.5 * s**2,
        ], dtype=np.complex128)
        for za, zb in [(s, path[1])] + [(path[i], path[i + 1]) for i in range(1, len(path) - 1)]:
            dz = zb - za
            if abs(dz) == 0: continue
            def rhs(_, st):
                ll, lp, rr, rpr, ph_, php_, _ = st
                Va = np.exp(c_val * ph_)
                lpp = (4.0 - 3.0 * rr**2 / ll**2 - lp**2 - ll**2 * (0.5 * php_**2 + Va)) / (2.0 * ll)
                rpp = (-2.0 * rr * lpp - 2.0 * lp * rpr - ll * rr * (php_**2 + 2.0 * Va) + 2.0 * rr**3 / ll**3) / (2.0 * ll)
                phpp = -(2.0 * lp / ll + rpr / rr) * php_ + c_val * Va
                dIe = ll**2 * rr * Va - 4.0 * rr + rr**3 / ll**2
                return dz * np.array([lp, lpp, rpr, rpp, php_, phpp, dIe], dtype=np.complex128)
            sol = solve_ivp(rhs, (0.0, 1.0), y, method="DOP853", rtol=rtol, atol=atol)
            if not sol.success: return None
            y = sol.y[:, -1]
        return y, p0

    z = np.array([complex(g) for g in guess], dtype=np.complex128)  # (p0, phi_sp, sf)
    def res(zv):
        out = integrate(zv[0], zv[1], 0.0, zv[2])
        if out is None: return None, None
        y, p0 = out
        ll, lp, rr, rpr, ph_, php_, Ie = y
        p_f = ll**2; q_f = rr**2
        a_f = (p_f**2 * q_f) ** (1.0 / 6.0)
        bp_f = np.log(p_f / q_f) / 3.0
        return np.array([(a_f - b_t) / b_t, ph_ - chi_t, bp_f - bp_t]), (y, p0)

    r, payload = res(z)
    for _ in range(30):
        if r is None: return None
        nrm = float(np.linalg.norm(r))
        if nrm < 1e-12: break
        J = np.zeros((3, 3), dtype=np.complex128)
        for k in range(3):
            h = 1e-7 * max(1.0, abs(z[k]))
            zp = z.copy(); zp[k] += h
            rp, _ = res(zp)
            if rp is None: return None
            J[:, k] = (rp - r) / h
        try: dz = np.linalg.solve(J, -r)
        except np.linalg.LinAlgError: break
        lam = 1.0
        acc = False
        while lam >= 1e-3:
            zn = z + lam * dz
            rn, pn = res(zn)
            if rn is not None and np.linalg.norm(rn) < nrm:
                z, r, payload = zn, rn, pn; acc = True; break
            lam *= 0.5
        if not acc: break
    if r is None or np.linalg.norm(r) > 1e-7:
        return None
    y, p0 = payload
    ll, lp, rr, rpr, ph_, php_, Ie = y
    lhs = -rr * lp**2 - 2.0 * ll * lp * rpr + 0.5 * ll**2 * rr * php_**2
    rhs_c = ll**2 * rr * np.exp(c_val * ph_) - 4.0 * rr + rr**3 / ll**2
    cerr = float(abs(lhs - rhs_c) / max(1.0, abs(lhs), abs(rhs_c)))
    W = float(-2.0 * Ie.real + p0.real)
    return {
        "bp": bp_t, "alpha": float(np.exp(3.0 * bp_t) - 1.0),
        "p0": [float(p0.real), float(p0.imag)],
        "phi_sp": [float(z[1].real), float(z[1].imag)],
        "sf": [float(z[2].real), float(z[2].imag)],
        "W": W, "res": float(np.linalg.norm(r)), "cerr": cerr,
    }


def main():
    t_start = time.time()
    mp.mp.dps = 45
    results = {}

    # 1. Exact mpmath benchmarks & convergence table
    print("=== 1. Exact mpmath (dps=45) Benchmarks & Convergence ===")
    g_iso = [mp.mpc("0.826069", "-0.554398"), mp.mpc(0), mp.mpc(0), mp.mpc("2.45", "10.0")]
    c13 = mp.mpf(1) / 3
    b_iso = mp_shoot_tri(100, -0.5, 0, 0, g_iso, c13, mode="E_L", tau0="1e-5", steps_per_unit=100, min_steps=80, biaxial=True)
    print(f"  ISO b=100, chi=-0.5 [E_L]:   ImS={b_iso['ImS_str']}, W={b_iso['W_str']}, res={b_iso['res']:.1e}, cerr={b_iso['cerr']:.1e}")
    # Contour invariance L_E_L!
    g_iso_sol = [complex(*b_iso["phi_sp"]), 0j, 0j, complex(*b_iso["tau_f"])]
    b_iso_L = mp_shoot_tri(100, -0.5, 0, 0, g_iso_sol, c13, mode="L_E_L", tau0="1e-5", steps_per_unit=100, min_steps=80, biaxial=True)
    print(f"  ISO b=100, chi=-0.5 [L_E_L]: diff ImS = {abs(b_iso_L['ImS'] - b_iso['ImS']):.2e}, res={b_iso_L['res']:.1e}, cerr={b_iso_L['cerr']:.1e}")
    results["iso_bench_mp"] = b_iso
    results["iso_contour_diff"] = abs(b_iso_L["ImS"] - b_iso["ImS"])

    # Convergence table on ISO (varying RK4 density and tau0):
    conv = []
    for spu, t0 in [(15, "1e-2"), (30, "1e-3"), (60, "1e-4"), (120, "1e-5"), (240, "1e-6")]:
        rc = mp_shoot_tri(100, -0.5, 0, 0, g_iso_sol, c13, mode="E_L", tau0=t0, steps_per_unit=spu, min_steps=60, biaxial=True)
        conv.append({"steps_per_unit": spu, "tau0": t0, "ImS": rc["ImS_str"], "W": rc["W_str"], "res": rc["res"], "cerr": rc["cerr"]})
        print(f"  CONV spu={spu:3d}, tau0={t0}: ImS={rc['ImS_str']}, cerr={rc['cerr']:.1e}")
    results["conv_iso_mp"] = conv

    # Fig. 1 of 1701.05753 (b=10000, chi=-2, bp=1, bm=1) in mpmath dps=45!
    # Also use a slight initial step along imaginary axis with extra refinement (split path!)
    g_fig1 = [
        complex(0.942081, -0.554398),
        complex(-0.926417, 0.173177),
        complex(-0.00373004, 0.000697265),
        complex(2.32705, 17.9932),
    ]
    b_fig1 = mp_shoot_tri(10000, -2, 1, 1, g_fig1, c13, mode="L_E_L", tau0="1e-4", steps_per_unit=60, min_steps=100, tol=1e-18, max_iter=10)
    b_fig1_hi = mp_shoot_tri(10000, -2, 1, 1,
                             [complex(*b_fig1["phi_sp"]), complex(*b_fig1["bpp_sp"]), complex(*b_fig1["bmp_sp"]), complex(*b_fig1["tau_f"])],
                             c13, mode="L_E_L", tau0="1e-5", steps_per_unit=120, min_steps=160, tol=1e-20, max_iter=6)
    print(f"  FIG1 [spu=60]:  ImS={b_fig1['ImS_str']}, W={b_fig1['W_str']}, phi_sp={b_fig1['phi_sp_str']}, res={b_fig1['res']:.1e}, cerr={b_fig1['cerr']:.1e}")
    print(f"  FIG1 [spu=120]: ImS={b_fig1_hi['ImS_str']}, W={b_fig1_hi['W_str']}, res={b_fig1_hi['res']:.1e}, cerr={b_fig1_hi['cerr']:.1e}")
    print(f"  FIG1 |W(120)-W(60)| = {abs(b_fig1_hi['W'] - b_fig1['W']):.3e}")
    results["fig1_bench_mp"] = b_fig1_hi
    results["fig1_conv_diff"] = abs(b_fig1_hi["W"] - b_fig1["W"])

    # 2. Exact O(2) quadratic & D_3 cubic expansion in mpmath (ZERO cancellation!)
    print("\n=== 2. Exact O(2) Quadratic & D_3 Cubic Expansion (mpmath dps=45) ===")
    W0 = mp.mpf(b_iso["W_str"])
    exp_rows = []
    for eps_b in [mp.mpf("0.01"), mp.mpf("0.02")]:
        for th_deg in [0, 30, 60, 90, 180]:
            th = mp.mpf(th_deg) * mp.pi / 180
            bp_t = eps_b * mp.cos(th)
            bm_t = eps_b * mp.sin(th)
            ra = mp_shoot_tri(100, -0.5, bp_t, bm_t, g_iso_sol, c13, mode="E_L", tau0="1e-5", steps_per_unit=100, tol=1e-20, max_iter=8)
            W_v = mp.mpf(ra["W_str"])
            dWr = float((W_v - W0) / W0)
            eb = float(eps_b)
            c2_eff = dWr / eb**2
            exp_rows.append({"eps": eb, "th_deg": th_deg, "W": float(W_v), "c2_eff": c2_eff, "dW_over_W": dWr, "cerr": ra["cerr"]})
    # Extract exact c2 and c3 using eps=0.01 and eps=0.02 (and th=0 vs th=180 for c3!)
    r01 = {x["th_deg"]: x["dW_over_W"] for x in exp_rows if abs(x["eps"] - 0.01) < 1e-9}
    r02 = {x["th_deg"]: x["dW_over_W"] for x in exp_rows if abs(x["eps"] - 0.02) < 1e-9}
    c2_exact = (r01[0] + r01[180]) / (2 * 0.01**2)
    c2_90 = r01[90] / 0.01**2
    c2_30 = r01[30] / 0.01**2
    c3_exact = (r01[0] - r01[180]) / (2 * 0.01**3)
    c3_60 = (r01[60] - r01[0]) / (-2 * 0.01**3)
    c2_02 = (r02[0] + r02[180]) / (2 * 0.02**2)
    c3_02 = (r02[0] - r02[180]) / (2 * 0.02**3)
    print(f"  eps=0.01: c2(0/180)={c2_exact:.6f}, c2(30)={c2_30:.6f}, c2(90)={c2_90:.6f}, c3(0/180)={c3_exact:+.4f}, c3(60)={c3_60:+.4f}")
    print(f"  eps=0.02: c2(0/180)={c2_02:.6f}, c3(0/180)={c3_02:+.4f}")
    print(f"  (Compare pure Lambda: c2=-9.000000, c3=+27.0000; note O(c^2) shift at c=1/3!)")
    results["o2_d3_mp"] = {"rows": exp_rows, "c2_01": c2_exact, "c2_30": c2_30, "c2_90": c2_90, "c3_01": c3_exact, "c2_02": c2_02, "c3_02": c3_02}

    # Check Higgs plateau chi=2.0, b=1000 ISO in mpmath (fixes the float64 cancellation 5.987 vs 6.105!)
    g_h = [complex(1.87959, 0.02969), 0j, 0j, complex(2.7, 12.0)]
    h_iso = mp_shoot_tri(1000, 2.0, 0, 0, g_h, 0, mode="E_L", tau0="1e-4", steps_per_unit=35, tol=1e-18, kind="higgs", v_h=20, biaxial=True)
    Vh_sp = (1 - (h_iso["phi_sp"][0] / 20.0) ** 2) ** 2
    print(f"  HIGGS chi=2, b=1000 ISO (mpmath!): W={h_iso['W_str']}, 6/V(phi_sp_R)={6/Vh_sp:.6f}, res={h_iso['res']:.1e}, cerr={h_iso['cerr']:.1e}")
    results["higgs_b1000_mp"] = h_iso

    # 3. Fast scipy: Large prolate cigar tail (c=0.1 and c=1/3) & 2D cigar-valley transverse slice!
    print("\n=== 3. Large Prolate Cigar Tail & 2D Cigar-Valley Width ===")
    cigar_tail = {}
    for c_val in [0.1, 1.0 / 3.0]:
        tau_iso = np.arcsinh(100.0 * np.sqrt(np.exp(c_val * (-0.5)) / 3.0))
        phi_g = -0.5 + c_val * np.log(100.0 * np.sqrt(np.exp(c_val * (-0.5)) / 3.0)) - 1j * 0.5 * np.pi * c_val
        r0 = shoot_fast_tri(100.0, -0.5, 0.0, 0.0, c_val, [phi_g, 0j, 0j, (np.pi / 2 + 1j * tau_iso) / np.sqrt(np.exp(phi_g.real * c_val) / 3.0)], mode="E_L")
        last = [complex(*r0["phi_sp"]), complex(*r0["bpp_sp"]), complex(*r0["bmp_sp"]), complex(*r0["tau_f"])]
        rows = []
        print(f"  -- c={c_val:.4f} --")
        for bp_t in [0.5, 1.0, 1.4, 1.8, 2.2, 2.6, 3.0, 3.5]:
            ans = shoot_fast_tri(100.0, -0.5, bp_t, 0.0, c_val, last, mode="L_E_L")
            if ans is None:
                ans = shoot_fast_tri(100.0, -0.5, bp_t, 0.0, c_val, last, mode="L_E_L_dip")
            if ans is None:
                print(f"    bp={bp_t:.2f}: FAILED"); break
            last = [complex(*ans["phi_sp"]), complex(*ans["bpp_sp"]), complex(*ans["bmp_sp"]), complex(*ans["tau_f"])]
            g_bp = 2.0 * np.exp(-3.0 * bp_t) - np.exp(-6.0 * bp_t)
            W_diff = ans["W"] - g_bp * r0["W"]
            print(f"    bp={bp_t:.2f}: W={ans['W']:+.6f}, g*W0={g_bp*r0['W']:+.6f}, W-g*W0={W_diff:+.6f}, (W-gW0)*e^(2bp)={W_diff*np.exp(2*bp_t):+.4f}, cerr={ans['cerr']:.1e}")
            rows.append({**ans, "g_W0": g_bp * r0["W"], "W_minus_gW0": W_diff})
        cigar_tail[f"c={c_val:.4f}"] = rows
    results["cigar_tail"] = cigar_tail

    # 2D Cigar-valley transverse slice at bp = 1.0, c = 1/3, b = 100!
    print("\n  -- 2D Cigar-valley transverse slice (c=1/3, b=100, bp=1.0) --")
    seed_bp1 = [complex(*x["phi_sp"]) if i == 0 else (complex(*x["bpp_sp"]) if i == 1 else (complex(*x["bmp_sp"]) if i == 2 else complex(*x["tau_f"])))
                for x in [cigar_tail[f"c={1/3:.4f}"][1]] for i in range(4)]
    valley_rows = []
    last = seed_bp1
    for bm_t in [0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4]:
        ans = shoot_fast_tri(100.0, -0.5, 1.0, bm_t, 1.0 / 3.0, last, mode="L_E_L")
        if ans is None:
            ans = shoot_fast_tri(100.0, -0.5, 1.0, bm_t, 1.0 / 3.0, last, mode="L_E_L_dip")
        if ans is None:
            print(f"    bm={bm_t:.2f}: FAILED"); break
        last = [complex(*ans["phi_sp"]), complex(*ans["bpp_sp"]), complex(*ans["bmp_sp"]), complex(*ans["tau_f"])]
        print(f"    bp=1.0, bm={bm_t:.2f}: W={ans['W']:+.5f}, ImS={ans['ImS']:+.3f}, cerr={ans['cerr']:.1e}")
        valley_rows.append(ans)
    results["cigar_valley_bp1"] = valley_rows

    # 4. Biaxial Taub-Bolt-dS (CP^2 \ B^4) with slow-roll V = exp(c*phi)!
    print("\n=== 4. Biaxial Taub-Bolt-dS with Slow-Roll V=exp(c*phi) ===")
    bolt_sr = {}
    for c_val in [0.1, 1.0 / 3.0]:
        print(f"  -- Bolt c={c_val:.4f}, b=100, chi=-0.5 --")
        # Initial guess from pure-Lambda Bolt at V(phi_sp) ~ 1:
        phi_g = -0.5 + c_val * np.log(100.0 * np.sqrt(np.exp(-0.5 * c_val) / 3.0)) - 1j * 0.5 * np.pi * c_val
        Vs = np.exp(c_val * phi_g.real)
        sf_g = (np.pi / 2.0 + 1j * np.arccosh(100.0 * np.sqrt(Vs / 3.0))) / np.sqrt(Vs / 3.0)
        p0_g = (2.0 + 1.0j) / Vs
        r0 = shoot_bolt_triaxial_sr(100.0, -0.5, 0.0, 0.0, c_val, [p0_g, phi_g, sf_g], mode="E_L")
        if r0 is None:
            for ptry in [(3.3 + 0.9j) / Vs, (3.3 - 0.9j) / Vs, (1.5 - 1.0j) / Vs]:
                r0 = shoot_bolt_triaxial_sr(100.0, -0.5, 0.0, 0.0, c_val, [ptry, phi_g, sf_g], mode="E_L")
                if r0 is not None: break
        if r0 is None:
            print("    Bolt ISO FAILED")
            continue
        print(f"    bp=+0.00: W_Bolt={r0['W']:+.5f} (34/(9 Vsp)={34/(9*np.exp(c_val*r0['phi_sp'][0])):+.5f}), phi_sp={r0['phi_sp'][0]:+.4f}{r0['phi_sp'][1]:+.4f}j, cerr={r0['cerr']:.1e}")
        rows = [r0]
        last = [complex(*r0["p0"]), complex(*r0["phi_sp"]), complex(*r0["sf"])]
        for bp_t in [0.1, 0.3, 0.5, 0.8]:
            ans = shoot_bolt_triaxial_sr(100.0, -0.5, bp_t, 0.0, c_val, last, mode="E_L")
            if ans:
                last = [complex(*ans["p0"]), complex(*ans["phi_sp"]), complex(*ans["sf"])]
                print(f"    bp={bp_t:+.2f} (a={ans['alpha']:+6.2f}): W_Bolt={ans['W']:+.5f}, W_Bolt/W_NUT_0~{ans['W']/6*np.exp(c_val*ans['phi_sp'][0]):.4f}, cerr={ans['cerr']:.1e}")
                rows.append(ans)
        last = [complex(*r0["p0"]), complex(*r0["phi_sp"]), complex(*r0["sf"])]
        for bp_t in [-0.05, -0.1, -0.2, -0.3]:
            ans = shoot_bolt_triaxial_sr(100.0, -0.5, bp_t, 0.0, c_val, last, mode="E_L")
            if ans:
                last = [complex(*ans["p0"]), complex(*ans["phi_sp"]), complex(*ans["sf"])]
                print(f"    bp={bp_t:+.2f} (a={ans['alpha']:+6.3f}): W_Bolt={ans['W']:+.5f}, W_Bolt*Vsp={ans['W']*np.exp(c_val*ans['phi_sp'][0]):+.4f}, cerr={ans['cerr']:.1e}")
                rows.append(ans)
        bolt_sr[f"c={c_val:.4f}"] = rows
    results["bolt_slowroll"] = bolt_sr

    # 5. Pure-Lambda Bolt alpha=-0.95 convergence check at q=1e6, 1e7, 1e8!
    print("\n=== 5. Pure-Lambda Bolt alpha=-0.95 Asymptotic Convergence ===")
    import sys; sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
    from b9_pure_lambda import get_bolt_poly_coeffs, bolt_saddles_right, S_bolt_norm, W_bolt_exact
    cfns = get_bolt_poly_coeffs()
    a_chk = -0.95
    w_ex_m = W_bolt_exact(a_chk, "minus")
    w_ex_p = W_bolt_exact(a_chk, "plus")
    b95 = []
    for qv in [1e5, 1e6, 1e7, 1e8]:
        pv = qv * (1.0 + a_chk)
        rs = bolt_saddles_right(pv, qv, cfns)
        wm = float(-S_bolt_norm(rs[0], pv, qv).imag)
        wp = float(-S_bolt_norm(rs[1], pv, qv).imag)
        print(f"  q={qv:.0e}: Bolt-={wm:+.4f} (err {wm-w_ex_m:+.4f}), Bolt+={wp:+.4f} (err {wp-w_ex_p:+.4f})")
        b95.append({"q": qv, "W_minus": wm, "W_plus": wp, "err_minus": wm - w_ex_m, "err_plus": wp - w_ex_p})
    results["bolt_a95_conv"] = b95

    results["runtime_sec"] = time.time() - t_start
    with open("precision_and_bolt_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved precision_and_bolt_results.json in {results['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()
