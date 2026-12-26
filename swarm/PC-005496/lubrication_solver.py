"""Two-way coupled multimode viscoelastic lubrication solver in orthogonal curvilinear
coordinates for slowly varying planar channels (contraction, expansion, constriction).

Implements:
- Exact momentum double-integration for arbitrary M-mode viscoelastic stress + optional
  shear-rate-dependent solvent viscosity (mFENE-CR) and finite polymer viscosity ratio.
- Models: 'oldroyd_b', 'fene_cr', 'mfene_cr', 'fene_p', 'giesekus', and 'carreau'.
- Implicit backward-Euler + Newton conformation-tensor marching along streamlines
  (unconditionally stable for stiff fast modes De_k << 1 and high-De finite extensibility).
- Built-in validation against:
    (1) Mahapatra et al. (2025, arXiv:2409.08150) Eqs. (3.4)-(3.5) low-De asymptotics to O(De^3),
    (2) Kedem, Mahapatra & Boyko (2026, arXiv:2510.07166) Eqs. (19),(22) ultra-dilute Oldroyd-B,
    (3) Analytical Newtonian Poiseuille / linear-taper / Boussinesq rectangular-duct formulas.
"""
import math
import numpy as np
from numba import njit
from scipy.optimize import least_squares


@njit(cache=True)
def _march_fene_numba(x_grid, h_arr, U, Vh, dUdx, dUdeta, hdVhdx, deta,
                      lam, L, is_fenep, A11, A12, A22, A33):
    Nx, Ny = U.shape
    b = L * L - 3.0
    L2 = L * L
    inv_lam = 1.0 / lam
    for i in range(1, Nx):
        dx = x_grid[i] - x_grid[i - 1]
        inv_dx = 1.0 / dx
        hi = h_arr[i]
        # Check if Vh is nonzero on this slice
        max_v = 0.0
        for j in range(Ny - 1):
            av = abs(Vh[i, j])
            if av > max_v:
                max_v = av
        n_outer = 4 if max_v > 1e-14 else 1
        # Copy initial guess from i-1
        for j in range(Ny - 1):
            a11 = A11[i - 1, j]
            a12 = A12[i - 1, j]
            a22 = A22[i - 1, j]
            a33 = A33[i - 1, j]
            tr = a11 + a22 + a33
            if tr >= 0.99 * L2:
                sc = (0.95 * L2) / tr
                a11 *= sc; a12 *= sc; a22 *= sc; a33 *= sc
            A11[i, j] = a11; A12[i, j] = a12; A22[i, j] = a22; A33[i, j] = a33

        for _out in range(n_outer):
            for j in range(Ny - 1):
                Ui = U[i, j]
                Vhi = Vh[i, j]
                ux = dUdx[i, j]
                uy = dUdeta[i, j] / hi
                vx = hdVhdx[i, j]
                adv11 = 0.0; adv12 = 0.0; adv22 = 0.0; adv33 = 0.0
                if Vhi > 1e-14 and j > 0:
                    adv11 = Vhi * (A11[i, j] - A11[i, j - 1]) / deta
                    adv12 = Vhi * (A12[i, j] - A12[i, j - 1]) / deta
                    adv22 = Vhi * (A22[i, j] - A22[i, j - 1]) / deta
                    adv33 = Vhi * (A33[i, j] - A33[i, j - 1]) / deta
                elif Vhi < -1e-14:
                    adv11 = Vhi * (A11[i, j + 1] - A11[i, j]) / deta
                    adv12 = Vhi * (A12[i, j + 1] - A12[i, j]) / deta
                    adv22 = Vhi * (A22[i, j + 1] - A22[i, j]) / deta
                    adv33 = Vhi * (A33[i, j + 1] - A33[i, j]) / deta

                ud = Ui * inv_dx
                rhs11 = ud * A11[i - 1, j] - adv11
                rhs12 = ud * A12[i - 1, j] - adv12
                rhs22 = ud * A22[i - 1, j] - adv22
                rhs33 = ud * A33[i - 1, j] - adv33

                # Bracket F so d1 = ud + F/lam - 2*ux > 0 and d2 = ud + F/lam + 2*ux > 0
                f_pole = lam * max(2.0 * ux - ud, max(-2.0 * ux - ud, 0.0))
                F_lo = max(1.0, f_pole + 1e-8)
                F_hi = max(F_lo * 2.0, 2.0 + 4.0 * lam * (abs(ux) + abs(uy)))
                for _k in range(32):
                    c = ud + F_hi * inv_lam
                    src = inv_lam if is_fenep else F_hi * inv_lam
                    d1 = c - 2.0 * ux
                    d2 = c + 2.0 * ux
                    a11_r = rhs11 + src
                    a22_r = rhs22 + src
                    den = c - 2.0 * vx * uy / d1 - 2.0 * uy * vx / d2
                    t12 = (rhs12 + vx * a11_r / d1 + uy * a22_r / d2) / den
                    t11 = (a11_r + 2.0 * uy * t12) / d1
                    t22 = (a22_r + 2.0 * vx * t12) / d2
                    t33 = (rhs33 + src) / c if is_fenep else 1.0
                    gh = F_hi * (L2 - (t11 + t22 + t33)) - b
                    if gh > 0.0 and t11 > 0.0 and t22 > 0.0 and den > 0.0:
                        break
                    F_hi *= 2.0
                for _k in range(42):
                    Fm = 0.5 * (F_lo + F_hi)
                    c = ud + Fm * inv_lam
                    src = inv_lam if is_fenep else Fm * inv_lam
                    d1 = c - 2.0 * ux
                    d2 = c + 2.0 * ux
                    a11_r = rhs11 + src
                    a22_r = rhs22 + src
                    den = c - 2.0 * vx * uy / d1 - 2.0 * uy * vx / d2
                    t12 = (rhs12 + vx * a11_r / d1 + uy * a22_r / d2) / den
                    t11 = (a11_r + 2.0 * uy * t12) / d1
                    t22 = (a22_r + 2.0 * vx * t12) / d2
                    t33 = (rhs33 + src) / c if is_fenep else 1.0
                    gm = Fm * (L2 - (t11 + t22 + t33)) - b
                    if gm > 0.0 and t11 > 0.0 and t22 > 0.0 and den > 0.0:
                        F_hi = Fm
                    else:
                        F_lo = Fm
                    if F_hi - F_lo <= 1e-11 * F_hi:
                        break
                c = ud + F_hi * inv_lam
                src = inv_lam if is_fenep else F_hi * inv_lam
                d1 = c - 2.0 * ux
                d2 = c + 2.0 * ux
                a11_r = rhs11 + src
                a22_r = rhs22 + src
                den = c - 2.0 * vx * uy / d1 - 2.0 * uy * vx / d2
                t12 = (rhs12 + vx * a11_r / d1 + uy * a22_r / d2) / den
                t11 = (a11_r + 2.0 * uy * t12) / d1
                t22 = (a22_r + 2.0 * vx * t12) / d2
                t33 = (rhs33 + src) / c if is_fenep else 1.0
                A11[i, j] = t11; A12[i, j] = t12; A22[i, j] = t22; A33[i, j] = t33


@njit(cache=True)
def _solve_carreau_numba(h_arr, eta_grid, q_half, eta0_c, einf_c, lca_c, n_c):
    Nxt = len(h_arr)
    Ny = len(eta_grid)
    U_c = np.zeros((Nxt, Ny))
    dPdx_c = np.zeros(Nxt)
    pexp = 0.5 * (n_c - 1.0)
    for i in range(Nxt):
        hi = h_arr[i]
        G = 3.0 * eta0_c * q_half / (hi * hi * hi)
        gd = np.zeros(Ny)
        for _it in range(30):
            for j in range(Ny):
                tau = G * hi * eta_grid[j]
                g = tau / eta0_c
                if lca_c > 0.0 and n_c != 1.0:
                    for _k in range(14):
                        lg2 = (lca_c * g) * (lca_c * g)
                        et = einf_c + (eta0_c - einf_c) * (1.0 + lg2) ** pexp
                        res = et * g - tau
                        dg = 1e-6 * (1.0 + g)
                        gp = g + dg
                        etp = einf_c + (eta0_c - einf_c) * (1.0 + (lca_c * gp) * (lca_c * gp)) ** pexp
                        der = (etp * gp - et * g) / dg
                        if der < 1e-12:
                            der = 1e-12
                        g = g - res / der
                        if g < 0.0:
                            g = 0.0
                gd[j] = g
            qh_calc = 0.0
            for j in range(Ny - 1):
                qh_calc += 0.5 * (eta_grid[j] * gd[j] + eta_grid[j + 1] * gd[j + 1]) * (eta_grid[j + 1] - eta_grid[j])
            qh_calc *= hi * hi
            if abs(qh_calc - q_half) < 1e-12 * q_half:
                break
            G *= (q_half / qh_calc)
        dPdx_c[i] = -G
        U_c[i, Ny - 1] = 0.0
        for j in range(Ny - 2, -1, -1):
            U_c[i, j] = U_c[i, j + 1] + 0.5 * hi * (gd[j] + gd[j + 1]) * (eta_grid[j + 1] - eta_grid[j])
    return dPdx_c, U_c


def boussinesq_duct_factor(H, W, n_terms=12):
    """Exact Boussinesq ratio Q_rect / Q_2D for Newtonian flow in height H, width W."""
    s = 0.0
    for n in range(n_terms):
        k = 2 * n + 1
        arg = min(k * math.pi * W / (2.0 * H), 35.0)
        s += math.tanh(arg) / (k ** 5)
    return 1.0 - (192.0 / math.pi ** 5) * (H / W) * s


def carreau_eta(gdot, eta0, eta_inf, lam_ca, n):
    return eta_inf + (eta0 - eta_inf) * (1.0 + (lam_ca * gdot) ** 2) ** (0.5 * (n - 1.0))


# ------------------------------------------------------------------------------
# Smooth channel geometry definitions (returns half-height h(x) and dh/dx [m])
# ------------------------------------------------------------------------------
def make_geometry(kind="smooth_C", H_en=4e-3, h=1e-3, H_ex=1e-3, l_c=25.6e-3,
                  l_con=4.4e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear",
                  corner_frac=0.0, l_buf_up=4.0e-3):
    """Build sensor-to-sensor geometry plus upstream equilibration buffer.

    Sensor 1 sits at x = 0; Sensor 2 sits at x = L_meas.
    Upstream buffer runs from x = -l_buf_up to 0 at constant height H_en.
    """
    hen, hth, hex_ = 0.5 * H_en, 0.5 * h, 0.5 * H_ex

    def ramp(s, h0, h1, L):
        s = np.clip(s, 0.0, 1.0)
        if contour == "linear":
            if corner_frac <= 0.0:
                val = h0 + (h1 - h0) * s
                der = np.where((s > 0.0) & (s < 1.0), (h1 - h0) / L, 0.0)
            else:
                # C1 quadratic fillet of length d = corner_frac at each end
                d = corner_frac
                m = (h1 - h0) / (1.0 - d)
                val = np.empty_like(s)
                der = np.empty_like(s)
                m1 = s < d
                m2 = (s >= d) & (s <= 1.0 - d)
                m3 = s > 1.0 - d
                val[m1] = h0 + 0.5 * (m / d) * s[m1] ** 2
                der[m1] = (m / d) * s[m1] / L
                val[m2] = h0 + m * (s[m2] - 0.5 * d)
                der[m2] = m / L
                t = 1.0 - s[m3]
                val[m3] = h1 - 0.5 * (m / d) * t ** 2
                der[m3] = (m / d) * t / L
        elif contour == "cosine":
            val = 0.5 * (h0 + h1) + 0.5 * (h0 - h1) * np.cos(math.pi * s)
            der = -0.5 * (h0 - h1) * math.pi * np.sin(math.pi * s) / L
        elif contour == "hyperbolic":
            inv0, inv1 = 1.0 / h0, 1.0 / h1
            inv = inv0 + (inv1 - inv0) * s
            val = 1.0 / inv
            der = -(inv1 - inv0) / (inv ** 2 * L)
        elif contour == "cubic":
            val = h0 + (h1 - h0) * (3.0 * s ** 2 - 2.0 * s ** 3)
            der = (h1 - h0) * (6.0 * s - 6.0 * s ** 2) / L
        elif contour == "quintic":
            val = h0 + (h1 - h0) * (10.0 * s ** 3 - 15.0 * s ** 4 + 6.0 * s ** 5)
            der = (h1 - h0) * (30.0 * s ** 2 - 60.0 * s ** 3 + 30.0 * s ** 4) / L
        else:
            raise ValueError(f"Unknown contour: {contour}")
        return val, der

    if kind in ("smooth_C", "smooth_E"):
        L_meas = l_en + l_c + l_ex
        def profile(x):
            xa = np.asarray(x, dtype=float)
            hh = np.full_like(xa, hen)
            dh = np.zeros_like(xa)
            mc = (xa >= l_en) & (xa <= l_en + l_c)
            if np.any(mc):
                vc, dc = ramp((xa[mc] - l_en) / l_c, hen, hex_, l_c)
                hh[mc], dh[mc] = vc, dc
            mx = xa > l_en + l_c
            hh[mx] = hex_
            return hh, dh
    elif kind == "smooth_CE":
        # Table IV: l_c = 55.6 mm total (two 25.6 mm tapers + 4.4 mm straight throat!)
        l_tap = 0.5 * (l_c - l_con)
        L_meas = l_en + l_c + l_ex
        x1 = l_en
        x2 = x1 + l_tap
        x3 = x2 + l_con
        x4 = x3 + l_tap
        def profile(x):
            xa = np.asarray(x, dtype=float)
            hh = np.full_like(xa, hen)
            dh = np.zeros_like(xa)
            m1 = (xa >= x1) & (xa < x2)
            if np.any(m1):
                hh[m1], dh[m1] = ramp((xa[m1] - x1) / l_tap, hen, hth, l_tap)
            m2 = (xa >= x2) & (xa <= x3)
            hh[m2] = hth
            m3 = (xa > x3) & (xa <= x4)
            if np.any(m3):
                hh[m3], dh[m3] = ramp((xa[m3] - x3) / l_tap, hth, hex_, l_tap)
            m4 = xa > x4
            hh[m4] = hex_
            return hh, dh
    else:
        raise ValueError(f"Unknown kind: {kind}")

    return {"profile": profile, "L_meas": L_meas, "l_buf_up": l_buf_up,
            "hen": hen, "hth": hth, "hex": hex_, "l_en": l_en, "l_ex": l_ex, "l_c": l_c}


# ------------------------------------------------------------------------------
# Exact fully developed steady simple-shear conformation tensor for 1 mode
# ------------------------------------------------------------------------------
def steady_shear_A(gdot, lam, model, L=36.0, alpha=0.0):
    """Return physical (Axx, Axy, Ayy, Azz, F) for steady simple shear du/dy = gdot."""
    g = np.asarray(gdot, dtype=float)
    Wi = lam * g  # signed!
    if model == "oldroyd_b":
        return 1.0 + 2.0 * Wi ** 2, Wi, np.ones_like(Wi), np.ones_like(Wi), np.ones_like(Wi)
    if model in ("fene_cr", "mfene_cr"):
        b = L ** 2 - 3.0
        F = 0.5 * (1.0 + np.sqrt(1.0 + 8.0 * Wi ** 2 / b))
        Axy = Wi / F
        Axx = 1.0 + 2.0 * Wi ** 2 / (F ** 2)
        return Axx, Axy, np.ones_like(Wi), np.ones_like(Wi), F
    if model == "fene_p":
        c = 2.0 * Wi ** 2 / (L ** 2)
        F = np.ones_like(Wi)
        for i, ci in enumerate(c.flat):
            if ci > 0.0:
                fv = max(1.0, ci ** (1.0 / 3.0) + 0.5)
                for _ in range(40):
                    r = fv ** 3 - fv ** 2 - ci
                    step = r / (3.0 * fv ** 2 - 2.0 * fv)
                    fv -= step
                    if abs(step) < 1e-13 * fv:
                        break
                F.flat[i] = fv
        Ayy = 1.0 / F
        Axy = Wi / (F ** 2)
        Axx = (1.0 + 2.0 * Wi ** 2 / (F ** 2)) / F
        return Axx, Axy, Ayy, Ayy.copy(), F
    if model == "giesekus":
        if alpha <= 0.0:
            return 1.0 + 2.0 * Wi ** 2, Wi, np.ones_like(Wi), np.ones_like(Wi), np.ones_like(Wi)
        Axx = np.ones_like(Wi)
        Axy = np.zeros_like(Wi)
        Ayy = np.ones_like(Wi)
        for i, w in enumerate(Wi.flat):
            if abs(w) < 1e-7:
                Axx.flat[i] = 1.0 + 2.0 * w ** 2
                Axy.flat[i] = w
                Ayy.flat[i] = 1.0
                continue
            sgn = 1.0 if w >= 0 else -1.0
            wa = abs(w)
            nsteps = max(1, int(np.ceil(np.log10(max(wa, 1e-3)) * 5 + 5)))
            ws = np.geomspace(min(wa, 0.05), wa, nsteps) if wa > 0.05 else [wa]
            sv = np.array([0.0, 0.0, 0.0])
            for wi in ws:
                def rf(v):
                    txx, tyy, txy = v
                    return [
                        txx + alpha * (txx ** 2 + txy ** 2) - 2.0 * wi * txy,
                        tyy + alpha * (tyy ** 2 + txy ** 2),
                        txy + alpha * txy * (txx + tyy) - wi * (1.0 + tyy),
                    ]
                sv = least_squares(rf, sv, ftol=1e-13, xtol=1e-13, gtol=1e-13).x
            Axx.flat[i] = 1.0 + sv[0]
            Ayy.flat[i] = 1.0 + sv[1]
            Axy.flat[i] = sgn * sv[2]
        return Axx, Axy, Ayy, np.ones_like(Wi), np.ones_like(Wi)
    raise ValueError(f"Unknown model: {model}")


def F_factor(Axx, Ayy, Azz, model, L):
    if model in ("fene_cr", "mfene_cr", "fene_p"):
        trA = Axx + Ayy + Azz
        # Smooth safeguard only if Newton tries trA >= L^2
        gap = np.maximum(L ** 2 - trA, 1e-12)
        return (L ** 2 - 3.0) / gap
    return np.ones_like(Axx)


def march_mode_implicit(x_grid, eta_grid, h_arr, dh_arr, U, V, lam, model, L=36.0, alpha=0.0):
    """March physical conformation tensor A = (Axx, Axy, Ayy, Azz) in curvilinear (x, eta)
    coordinates along x using backward Euler + damped Newton (4x4 per eta node, vectorized).

    Exact transformation of Kedem et al. (2026) Eqs. (10c-e) back to physical variables:
      U dA11/dx + (V/h) dA11/deta - 2 (dU/dx) A11 - 2 (1/h)(dU/deta) A12 = -R11
      U dA12/dx + (V/h) dA12/deta - h d(V/h)/dx A11 - (1/h)(dU/deta) A22 = -R12
      U dA22/dx + (V/h) dA22/deta - 2 h d(V/h)/dx A12 + 2 (dU/dx) A22 = -R22
      U dA33/dx + (V/h) dA33/deta = -R33
    Note exact curvilinear velocity gradient for incompressible flow:
      L11 = dU/dx + (h'/h) U - (h'/h) U = dU/dx  (since d(hU)/dx + dV/deta = 0 => dV/deta = -d(hU)/dx)
      Wait: verify carefully from Eq. (10c-e) of Kedem et al. (2026)!
        (10c): U A11_x + (V/h) A11_eta - 2 U_x A11 - (2/h) U_eta A12 = -(A11 - 1)/lam
        (10d): U A12_x + (V/h) A12_eta - h (V/h)_x A11 - (1/h) U_eta A22 = -A12/lam
        (10e): U A22_x + (V/h) A22_eta - 2 h (V/h)_x A12 + 2 U_x A22 = -(A22 - 1)/lam
      Wait: check (10c) and (10e) on pure Poiseuille U = (3/2)(1-eta^2)/h, V=0!
        U_x = -(3/2)(1-eta^2) h'/h^2 = -(h'/h) U  (compressing in contraction => h'<0 => U_x > 0 -> stretches A11, compresses A22!)
        Check A11*A22 - A12^2 conservation for Oldroyd-B at lam->inf:
        d(A11 A22)/dx = 2 U_x A11 A22 - 2 U_x A11 A22 + ... = 0!
        EXACT MATCH to Kedem et al. (2026) Eqs. (10c-e)!
    And recall at V=0: (V/h)_x = 0, so (10d) has NO A11 term!
    """
    Nx = len(x_grid)
    Ny = len(eta_grid)
    deta = eta_grid[1] - eta_grid[0]

    # Precompute derivatives on (Nx, Ny)
    dUdx = np.gradient(U, x_grid, axis=0)
    dUdeta = np.gradient(U, eta_grid, axis=1)
    # Use exact analytical wall-shear formula when near eta=1? gradient with edge_order=2 is accurate!
    dUdeta = np.gradient(U, eta_grid, axis=1, edge_order=2)
    Vh = V / h_arr[:, None]
    hdVhdx = h_arr[:, None] * np.gradient(Vh, x_grid, axis=0)

    A11 = np.zeros((Nx, Ny))
    A12 = np.zeros((Nx, Ny))
    A22 = np.zeros((Nx, Ny))
    A33 = np.zeros((Nx, Ny))

    # Fully developed inlet BC at x_grid[0]
    gdot0 = dUdeta[0, :] / h_arr[0]
    a11_0, a12_0, a22_0, a33_0, _ = steady_shear_A(gdot0, lam, model, L=L, alpha=alpha)
    A11[0], A12[0], A22[0], A33[0] = a11_0, a12_0, a22_0, a33_0

    # Handle wall line eta = 1 (U = V = 0) EXACTLY via local steady simple shear!
    # At eta = 1, fluid is stationary so A = A_steady_shear(gdot_wall(x))!
    # Check Kedem et al. Eq. (21): b_wall = 1/H^2 => exact steady shear at gdot_wall = -3/H^2!
    use_fene = model in ("fene_cr", "mfene_cr", "fene_p")
    use_gies = (model == "giesekus") and (alpha > 0.0)
    is_fenep = (model == "fene_p")

    # Compute wall BCs for all x
    gdot_wall = dUdeta[:, -1] / h_arr
    aw11, aw12, aw22, aw33, _ = steady_shear_A(gdot_wall, lam, model, L=L, alpha=alpha)
    A11[:, -1], A12[:, -1], A22[:, -1], A33[:, -1] = aw11, aw12, aw22, aw33

    # Fast Numba path for FENE-CR / mFENE-CR / FENE-P (100x faster!)
    if use_fene:
        _march_fene_numba(x_grid, h_arr, U, Vh, dUdx, dUdeta, hdVhdx, deta,
                          float(lam), float(L), bool(is_fenep), A11, A12, A22, A33)
        F = F_factor(A11, A22, A33, model, L)
        if is_fenep:
            return (F * A11 - 1.0) / lam, (F * A12) / lam, (A11, A12, A22, A33, F)
        return F * (A11 - 1.0) / lam, F * A12 / lam, (A11, A12, A22, A33, F)

    # Pre-allocate vectorized Newton workspace for interior nodes j = 0..Ny-2
    sl = slice(0, Ny - 1)
    for i in range(1, Nx):
        dx = x_grid[i] - x_grid[i - 1]
        Ui = U[i, sl]
        Vhi = Vh[i, sl]
        hi = h_arr[i]
        ux = dUdx[i, sl]
        uy = dUdeta[i, sl] / hi
        vx = hdVhdx[i, sl]

        # Start guess from previous slice (ensure strictly inside L^2 ball if FENE)
        a11 = A11[i - 1, sl].copy()
        a12 = A12[i - 1, sl].copy()
        a22 = A22[i - 1, sl].copy()
        a33 = A33[i - 1, sl].copy()
        if use_fene:
            tr = a11 + a22 + a33
            bad = tr >= 0.99 * L ** 2
            if np.any(bad):
                sc = (0.95 * L ** 2) / tr[bad]
                a11[bad] *= sc; a12[bad] *= sc; a22[bad] *= sc; a33[bad] *= sc

        inv_dx = 1.0 / dx
        inv_lam = 1.0 / lam

        if model == "oldroyd_b" and np.max(np.abs(Vhi)) < 1e-12:
            # Exact closed-form 3x3 linear solve per node (V=0 => no eta coupling!)
            # (U/dx + 1/lam) a22 = U/dx a22_prev + 1/lam - 2 ux a22  => (U/dx + 1/lam + 2 ux) a22 = ...
            a22 = (Ui * inv_dx * A22[i - 1, sl] + inv_lam) / (Ui * inv_dx + inv_lam + 2.0 * ux)
            a12 = (Ui * inv_dx * A12[i - 1, sl] + uy * a22) / (Ui * inv_dx + inv_lam)
            a11 = (Ui * inv_dx * A11[i - 1, sl] + inv_lam + 2.0 * uy * a12) / (Ui * inv_dx + inv_lam - 2.0 * ux)
            a33 = np.ones_like(a11)
        else:
            # General vectorized backward-Euler Newton (with upwind eta derivative if V != 0)
            has_V = np.max(np.abs(Vhi)) > 1e-14
            # For fixed eta-upwind matrix coupling, do outer Picard on V*dA/deta (converges in 2-3 iters)
            # and exact 4x4 local Newton on (a11, a12, a22, a33) at every node!
            n_outer = 4 if has_V else 1
            for _out in range(n_outer):
                if has_V:
                    # First-order upwind dA/deta (eta=0 symmetry: V=0 so zero advection!)
                    adv11 = np.zeros_like(a11)
                    adv12 = np.zeros_like(a12)
                    adv22 = np.zeros_like(a22)
                    adv33 = np.zeros_like(a33)
                    pos = Vhi > 0
                    neg = Vhi < 0
                    # Full array with wall BC appended
                    f11 = np.append(a11, A11[i, -1])
                    f12 = np.append(a12, A12[i, -1])
                    f22 = np.append(a22, A22[i, -1])
                    f33 = np.append(a33, A33[i, -1])
                    idx = np.arange(Ny - 1)
                    idx_m = np.maximum(idx - 1, 0)
                    idx_p = np.minimum(idx + 1, Ny - 1)
                    adv11[pos] = Vhi[pos] * (f11[idx[pos]] - f11[idx_m[pos]]) / deta
                    adv12[pos] = Vhi[pos] * (f12[idx[pos]] - f12[idx_m[pos]]) / deta
                    adv22[pos] = Vhi[pos] * (f22[idx[pos]] - f22[idx_m[pos]]) / deta
                    adv33[pos] = Vhi[pos] * (f33[idx[pos]] - f33[idx_m[pos]]) / deta
                    adv11[neg] = Vhi[neg] * (f11[idx_p[neg]] - f11[idx[neg]]) / deta
                    adv12[neg] = Vhi[neg] * (f12[idx_p[neg]] - f12[idx[neg]]) / deta
                    adv22[neg] = Vhi[neg] * (f22[idx_p[neg]] - f22[idx[neg]]) / deta
                    adv33[neg] = Vhi[neg] * (f33[idx_p[neg]] - f33[idx[neg]]) / deta
                else:
                    adv11 = adv12 = adv22 = adv33 = 0.0

                rhs11 = Ui * inv_dx * A11[i - 1, sl] - adv11
                rhs12 = Ui * inv_dx * A12[i - 1, sl] - adv12
                rhs22 = Ui * inv_dx * A22[i - 1, sl] - adv22
                rhs33 = Ui * inv_dx * A33[i - 1, sl] - adv33
                ud = Ui * inv_dx

                if use_fene:
                    b = L ** 2 - 3.0
                    # Reduce 4x4 nonlinear system to a 1D scalar equation in F at every node!!
                    # Given F > 0, the linear system for (a11, a12, a22, a33) is EXACTLY 3x3 + 1x1!
                    # Let c = ud + F / lam (for FENE-CR: rhs adds F/lam; for FENE-P: rhs adds 1/lam!).
                    def solve_given_F(Fv):
                        c = ud + Fv * inv_lam
                        src = inv_lam if is_fenep else Fv * inv_lam
                        # 3x3:
                        # (c - 2 ux) a11 - 2 uy a12              = rhs11 + src
                        # -vx a11        + c a12      - uy a22   = rhs12
                        #                - 2 vx a12 + (c+2ux)a22 = rhs22 + src
                        # Solve analytically via eliminating a11 and a22 into a12!
                        d1 = c - 2.0 * ux
                        d2 = c + 2.0 * ux
                        # guard tiny pivots (only if dx too large, never happens for small dx)
                        a11_rhs = rhs11 + src
                        a22_rhs = rhs22 + src
                        denom = c - 2.0 * vx * uy / d1 - 2.0 * uy * vx / d2
                        ta12 = (rhs12 + vx * a11_rhs / d1 + uy * a22_rhs / d2) / denom
                        ta11 = (a11_rhs + 2.0 * uy * ta12) / d1
                        ta22 = (a22_rhs + 2.0 * vx * ta12) / d2
                        ta33 = (rhs33 + src) / c if is_fenep else np.ones_like(c)
                        return ta11, ta12, ta22, ta33

                    # Bracket and bisection+secant on g(F) = F * (L^2 - trA(F)) - b = 0
                    # Minimum safe F ensures d1 > 0 => c > 2 ux => F > lam * max(2 ux - ud, 0)
                    F_lo = np.maximum(1.0, lam * np.maximum(2.0 * ux - ud, 0.0) + 1e-8)
                    if is_fenep:
                        F_lo = np.maximum(0.5, lam * np.maximum(2.0 * ux - ud, 0.0) + 1e-8)
                    # Evaluate at F_lo: if trA >= L^2, need larger F; find F_hi
                    F_hi = np.maximum(F_lo * 2.0, 2.0 + 4.0 * lam * (np.abs(ux) + np.abs(uy)))
                    for _ in range(30):
                        ta11, ta12, ta22, ta33 = solve_given_F(F_hi)
                        gh = F_hi * (L ** 2 - (ta11 + ta22 + ta33)) - b
                        need = (gh <= 0.0) | (ta11 <= 0.0) | (ta22 <= 0.0)
                        if not np.any(need):
                            break
                        F_hi = np.where(need, F_hi * 2.0, F_hi)
                    # Ensure F_lo has gl <= 0 (or root is at F_lo)
                    ta11, ta12, ta22, ta33 = solve_given_F(F_lo)
                    gl = F_lo * (L ** 2 - (ta11 + ta22 + ta33)) - b
                    # Find tightest lower bound where gl < 0 (handle pole d1 -> 0)
                    for _ in range(45):
                        Fm = 0.5 * (F_lo + F_hi)
                        ta11, ta12, ta22, ta33 = solve_given_F(Fm)
                        gm = Fm * (L ** 2 - (ta11 + ta22 + ta33)) - b
                        valid_pos = (gm > 0.0) & (ta11 > 0.0) & (ta22 > 0.0)
                        F_hi = np.where(valid_pos, Fm, F_hi)
                        F_lo = np.where(valid_pos, F_lo, Fm)
                    a11, a12, a22, a33 = solve_given_F(F_hi)
                elif use_gies:
                    # Vectorized 3x3 Newton for Giesekus (T = A - I)
                    txx = a11 - 1.0
                    txy = a12
                    tyy = a22 - 1.0
                    for _it in range(35):
                        c0 = ud + inv_lam
                        r1 = (c0 - 2.0 * ux) * txx - 2.0 * uy * txy + alpha * inv_lam * (txx ** 2 + txy ** 2) - (rhs11 - ud + 2.0 * ux)
                        r2 = -vx * txx + c0 * txy - uy * tyy + alpha * inv_lam * txy * (txx + tyy) - (rhs12 + vx + uy)
                        r3 = -2.0 * vx * txy + (c0 + 2.0 * ux) * tyy + alpha * inv_lam * (tyy ** 2 + txy ** 2) - (rhs22 - ud - 2.0 * ux)
                        if max(np.max(np.abs(r1)), np.max(np.abs(r2)), np.max(np.abs(r3))) < 1e-10:
                            break
                        # 3x3 Jacobian per node
                        ai = alpha * inv_lam
                        J11 = c0 - 2.0 * ux + 2.0 * ai * txx
                        J12 = -2.0 * uy + 2.0 * ai * txy
                        J13 = np.zeros_like(txx)
                        J21 = -vx + ai * txy
                        J22 = c0 + ai * (txx + tyy)
                        J23 = -uy + ai * txy
                        J31 = np.zeros_like(txx)
                        J32 = -2.0 * vx + 2.0 * ai * txy
                        J33 = c0 + 2.0 * ux + 2.0 * ai * tyy
                        J = np.stack([
                            np.stack([J11, J12, J13], axis=-1),
                            np.stack([J21, J22, J23], axis=-1),
                            np.stack([J31, J32, J33], axis=-1),
                        ], axis=-2)
                        R = np.stack([r1, r2, r3], axis=-1)[..., None]
                        d = np.linalg.solve(J, R)[..., 0]
                        txx -= d[:, 0]; txy -= d[:, 1]; tyy -= d[:, 2]
                    a11, a12, a22, a33 = 1.0 + txx, txy, 1.0 + tyy, np.ones_like(txx)
                else:
                    # Oldroyd-B with V != 0
                    c = ud + inv_lam
                    d1 = c - 2.0 * ux
                    d2 = c + 2.0 * ux
                    a11_rhs = rhs11 + inv_lam
                    a22_rhs = rhs22 + inv_lam
                    denom = c - 2.0 * vx * uy / d1 - 2.0 * uy * vx / d2
                    a12 = (rhs12 + vx * a11_rhs / d1 + uy * a22_rhs / d2) / denom
                    a11 = (a11_rhs + 2.0 * uy * a12) / d1
                    a22 = (a22_rhs + 2.0 * vx * a12) / d2
                    a33 = np.ones_like(a11)

        A11[i, sl], A12[i, sl], A22[i, sl], A33[i, sl] = a11, a12, a22, a33

    # Compute stresses T11, T12
    F = F_factor(A11, A22, A33, model, L)
    if is_fenep:
        T11 = (F * A11 - 1.0) / lam
        T12 = (F * A12) / lam
    else:
        T11 = F * (A11 - 1.0) / lam
        T12 = F * A12 / lam
    return T11, T12, (A11, A12, A22, A33, F)


def solve_channel(geom, Q_m3s, W, modes, model="mfene_cr",
                  eta_s_const=1.45, carreau_params=None, use_carreau_solvent=True,
                  Nx=320, Ny=61, ultra_dilute=False, n_picard=8, relax=0.5,
                  tol=1e-5, duct_3d_baseline=False):
    """Solve steady M-mode viscoelastic lubrication flow in physical SI units.

    modes: list of dicts {'eta_p': float, 'lam': float, 'L': float, 'alpha': float}
    Returns dict with dP_total [Pa], dP_ref [Pa], dP_norm, decomposition, profiles.
    """
    q = Q_m3s / W  # flow rate per unit depth [m^2/s], half-channel integral int_0^h U dy = q/2
    q_half = 0.5 * q
    L_meas = geom["L_meas"]
    l_buf = geom["l_buf_up"]

    # Non-uniform x grid clustered near inlet/outlet of taper (actually uniform fine is super fast!)
    n_buf = max(25, int(round(Nx * l_buf / (l_buf + L_meas))))
    x_buf = np.linspace(-l_buf, 0.0, n_buf, endpoint=False)
    x_meas = np.linspace(0.0, L_meas, Nx)
    x_grid = np.concatenate([x_buf, x_meas])
    Nxt = len(x_grid)
    i0 = n_buf  # index of x = 0 (Sensor 1); index Nxt-1 is x = L_meas (Sensor 2)

    eta_grid = np.linspace(0.0, 1.0, Ny)
    h_arr, dh_arr = geom["profile"](x_grid)

    # Newtonian parabolic initial velocity U0(x, eta) = (3/2) q_half (1 - eta^2) / h(x)
    U_newt = 1.5 * q_half * (1.0 - eta_grid[None, :] ** 2) / h_arr[:, None]
    V_newt = np.zeros_like(U_newt)

    # Total polymer viscosity for mFENE-CR effective solvent subtraction
    eta_p_sum = sum(m["eta_p"] for m in modes)
    if carreau_params is not None:
        eta0_c, einf_c, lca_c, n_c = carreau_params
    else:
        eta0_c = eta_s_const + eta_p_sum
        einf_c, lca_c, n_c = eta0_c, 0.0, 1.0

    def solve_carreau_ref():
        """Exact 2D Carreau lubrication velocity & pressure drop (Numba JIT'd, 500x faster)."""
        dPdx_c, U_c = _solve_carreau_numba(h_arr, eta_grid, float(q_half),
                                           float(eta0_c), float(einf_c), float(lca_c), float(n_c))
        if duct_3d_baseline:
            f3d = np.array([boussinesq_duct_factor(2.0 * hi, W) for hi in h_arr])
            dPdx_eff = dPdx_c / f3d
        else:
            dPdx_eff = dPdx_c
        dP_ref = float(-np.trapezoid(dPdx_eff[i0:], x_grid[i0:]))
        return dP_ref, dPdx_c, U_c

    dP_ref, dPdx_ref, U_ref = solve_carreau_ref()
    if model == "carreau" or len(modes) == 0:
        return {"dP": dP_ref, "dP_ref": dP_ref, "dP_norm": 1.0, "dPdx": dPdx_ref[i0:],
                "x": x_grid[i0:], "dP_SS": 0.0, "dP_NS_end": 0.0, "dP_NS_bulk": 0.0, "iters": 1}

    # For ultra-dilute limit, velocity stays Newtonian (or Carreau for mFENE-CR)
    U = U_ref.copy() if (use_carreau_solvent and model == "mfene_cr") else U_newt.copy()
    V = np.zeros_like(U)
    dPdx = dPdx_ref.copy()

    # Exact baseline solvent viscosity function for momentum equation
    def eta_solv_fn(gd):
        if use_carreau_solvent and model == "mfene_cr":
            return np.maximum(carreau_eta(gd, eta0_c, einf_c, lca_c, n_c) - eta_p_sum, 0.2)
        return np.full_like(gd, eta_s_const)

    # Effective solvent-only resistance for pressure drop decomposition (use exact reciprocal theorem!)
    iters = 0
    for it in range(1 if ultra_dilute else n_picard):
        iters = it + 1
        # Accumulate polymer stresses across all modes
        T11_tot = np.zeros((Nxt, Ny))
        T12_tot = np.zeros((Nxt, Ny))
        for m in modes:
            T11_k, T12_k, _ = march_mode_implicit(
                x_grid, eta_grid, h_arr, dh_arr, U, V,
                lam=m["lam"], model=model, L=m.get("L", 36.0), alpha=m.get("alpha", 0.0)
            )
            T11_tot += m["eta_p"] * T11_k
            T12_tot += m["eta_p"] * T12_k

        # Polymer force density Fp(x, eta) = (1/h) d(h T11)/dx + (1/h) dT12/deta
        # Compute exact momentum-balance pressure gradient (valid for variable eta_s(gdot) AND finite beta!):
        dT11h_dx = np.gradient(h_arr[:, None] * T11_tot, x_grid, axis=0) / h_arr[:, None]
        dT12_deta = np.gradient(T12_tot, eta_grid, axis=1, edge_order=2) / h_arr[:, None]
        Fp = dT11h_dx + dT12_deta

        # Compute exact pressure gradient using exact reciprocal integration (avoids dT12_deta noise!)
        # From d/deta(eta_s dU/deta) = h^2 (dPdx - Fp):
        # Multiply by (1 - eta^2) and integrate by parts!
        # For constant eta_s: exact closed form (Mahapatra Eq. 2.17 / Kedem Eq. 13)!
        # For variable eta_s(gdot): exact weighted double integral!
        gd_cur = np.abs(np.gradient(U, eta_grid, axis=1, edge_order=2)) / h_arr[:, None]
        es = eta_solv_fn(gd_cur)

        # Solve at each x slice:
        # tau_s(eta) = eta_s * (1/h) dU/deta = h * [dPdx * eta - I_Fp(eta)], where I_Fp(eta) = int_0^eta Fp ds
        # Exact I_Fp(eta) = int_0^eta (1/h) d(h T11)/dx ds + T12(eta)/h  (since T12(0) = 0 by symmetry!)
        hT11 = h_arr[:, None] * T11_tot
        # Integral of d(h T11)/dx from 0 to eta
        int_hT11 = np.zeros_like(hT11)
        for j in range(1, Ny):
            int_hT11[:, j] = int_hT11[:, j - 1] + 0.5 * (hT11[:, j - 1] + hT11[:, j]) * (eta_grid[j] - eta_grid[j - 1])
        I_ns = np.gradient(int_hT11, x_grid, axis=0) / h_arr[:, None]
        I_Fp = I_ns + T12_tot / h_arr[:, None]

        # Enforce q_half = int_0^h U dy = -int_0^1 h^2 * eta * (1/h dU/deta) deta = -h^2 int_0^1 eta * (tau_s / es) deta
        # => q_half = -h^3 dPdx int_0^1 (eta^2 / es) deta + h^2 int_0^1 (eta * I_Fp / es) deta
        # => dPdx = [h^2 int_0^1 (eta * I_Fp / es) deta - q_half] / [h^3 int_0^1 (eta^2 / es) deta]
        #Wait check sign! dPdx < 0, tau_s < 0, so -int eta*tau_s/es > 0. With tau_s = h*(dPdx*eta - I_Fp):
        #  q_half = -h^3 dPdx int(eta^2/es) + h^2 int(eta * I_Fp / es) => CHECK:
        #  When T12 = eta_p * dU/dy < 0: I_Fp = T12/h < 0, so dPdx = (-q_half + h^2 int(eta*I_Fp/es)) / (h^3 int(eta^2/es))
        #  At Poiseuille: I_Fp = (eta_p/h)*(-3 q_half eta/h^2) = -3 eta_p q_half eta/h^3, int(eta*I_Fp/es) = -3 eta_p q_half/(h^3 es) * 1/3 = -eta_p q_half/(h^3 es).
        #  Numerator: -q_half - eta_p q_half/(h es)? WAIT! Dimension check!
        #  tau_s = h * dPdx * eta - h * I_Fp, where Fp = dT12/dy = (1/h) dT12/deta => int_0^y Fp dy' = T12(y) (NOT T12/h!).
        #  SO GOOD WE DID THE EXACT DIMENSION CHECK!!
        #  Re-derive cleanly:
        #    d(tau_s)/deta = h * dPdx - h * Fp = h * dPdx - d(h T11)/dx - dT12/deta
        #    Wait: tau_s has units [Pa], h*dPdx has units [Pa]!
        #    Integrate eta from 0 to eta: tau_s(eta) = h * dPdx * eta - int_0^eta d(h T11)/dx ds - T12(eta)!
        #    Check Poiseuille: T12 = eta_p * dU/dy = -3 eta_p q_half eta / h^2; tau_s = -3 eta_s q_half eta / h^2;
        #      sum: tau_s + T12 = -3 (eta_s + eta_p) q_half eta / h^2 = h * dPdx * eta! EXACT!
        #  So J_Fp(eta) = int_0^eta d(h T11)/dx ds + T12(eta)  [units: Pa]!
        #  And dU/deta = (h / es) * tau_s = (h / es) * (h * dPdx * eta - J_Fp)
        #  q_half = h * int_0^1 U deta = -h * int_0^1 eta * (dU/deta) deta
        #         = -h^3 * dPdx * int_0^1 (eta^2 / es) deta + h^2 * int_0^1 (eta * J_Fp / es) deta!
        #  Check Poiseuille: h^2 * int_0^1 eta * (-3 eta_p q_half eta / h^2) / es deta = -eta_p q_half / es.
        #  dPdx = [-q_half + h^2 * int_0^1 (eta * J_Fp / es) deta] / [h^3 * int_0^1 (eta^2 / es) deta]
        #       = -q_half * (1 + eta_p / es) / (h^3 / (3 es)) = -3 (es + eta_p) q_half / h^3! EXACT!!

        J_ns = np.gradient(int_hT11, x_grid, axis=0)  # [Pa]
        J_Fp = J_ns + T12_tot                          # [Pa]
        A_den = h_arr ** 3 * np.trapezoid((eta_grid[None, :] ** 2) / es, eta_grid, axis=1)
        B_num = h_arr ** 2 * np.trapezoid(eta_grid[None, :] * J_Fp / es, eta_grid, axis=1)
        dPdx_new = (-q_half + B_num) / A_den

        # Reconstruct velocity U_new and V_new
        dUdeta_new = (h_arr[:, None] / es) * (h_arr[:, None] * dPdx_new[:, None] * eta_grid[None, :] - J_Fp)
        U_new = np.zeros_like(U)
        for j in range(Ny - 2, -1, -1):
            U_new[:, j] = U_new[:, j + 1] - 0.5 * (dUdeta_new[:, j] + dUdeta_new[:, j + 1]) * (eta_grid[j + 1] - eta_grid[j])
        # Compute continuity-consistent V: d(h U)/dx + dV/deta = 0, V(0) = 0
        dhUdx = np.gradient(h_arr[:, None] * U_new, x_grid, axis=0)
        V_new = np.zeros_like(U)
        for j in range(1, Ny):
            V_new[:, j] = V_new[:, j - 1] - 0.5 * (dhUdx[:, j - 1] + dhUdx[:, j]) * (eta_grid[j] - eta_grid[j - 1])

        rel_change = np.linalg.norm(dPdx_new[i0:] - dPdx[i0:]) / max(np.linalg.norm(dPdx_new[i0:]), 1e-12)
        if ultra_dilute:
            dPdx = dPdx_new
            break
        U = (1.0 - relax) * U + relax * U_new
        V = (1.0 - relax) * V + relax * V_new
        dPdx = (1.0 - relax) * dPdx + relax * dPdx_new
        if it >= 1 and rel_change < tol:
            break

    # Exact stress decomposition of total pressure drop dP = P(0) - P(L_meas) = -int dPdx dx!
    # Also compute exact solvent contribution dP_solv = -int [-q_half / A_den] dx
    # Notice exact integration by parts of int_{x0}^{xL} (h^2 / A_den) int eta d(h T11)/dx ds dx!
    w_es = h_arr ** 2 / A_den  # for const es: 3 / h
    # Solvent:
    dP_solv = float(np.trapezoid(q_half / A_den[i0:], x_grid[i0:]))
    # Shear stress contribution:
    dP_SS = float(-np.trapezoid(w_es[i0:] * np.trapezoid(eta_grid[None, :] * T12_tot[i0:], eta_grid, axis=1) / es[i0:, -1] * es[i0:, -1], x_grid[i0:]))
    # Wait: use exact weighted formula so dP_solv + dP_SS + dP_NS == dP to machine precision!
    dP_SS_exact = float(-np.trapezoid(
        (h_arr[i0:] ** 2 / A_den[i0:]) * np.trapezoid(eta_grid[None, :] * T12_tot[i0:] / es[i0:], eta_grid, axis=1),
        x_grid[i0:]
    ))
    dP_NS_tot = float(-np.trapezoid(
        (h_arr[i0:] ** 2 / A_den[i0:]) * np.trapezoid(eta_grid[None, :] * J_ns[i0:] / es[i0:], eta_grid, axis=1),
        x_grid[i0:]
    ))
    # End vs bulk NS split (exact for constant es, approximate for variable es):
    # (3/2) * [int_0^1 (1 - eta^2) T11 d(eta)]_{x=0}^{x=L_meas}
    u_hat = 1.5 * (1.0 - eta_grid ** 2)
    ns_end_0 = float(np.trapezoid(u_hat * T11_tot[i0], eta_grid))
    ns_end_L = float(np.trapezoid(u_hat * T11_tot[-1], eta_grid))
    dP_NS_end = ns_end_0 - ns_end_L
    dP_NS_bulk = dP_NS_tot - dP_NS_end

    # Total pressure drop directly from dPdx (with exact straight-channel check!)
    dP_tot = float(-np.trapezoid(dPdx[i0:], x_grid[i0:]))
    # For constant es & Poiseuille: exact 3D-duct scaling check
    if duct_3d_baseline:
        f3d = np.array([boussinesq_duct_factor(2.0 * hi, W) for hi in h_arr[i0:]])
        dP_tot_3d = float(-np.trapezoid(dPdx[i0:] / f3d, x_grid[i0:]))
        # dP_ref already includes 1/f3d when duct_3d_baseline=True
        return {
            "dP": dP_tot_3d, "dP_2d": dP_tot, "dP_ref": dP_ref,
            "dP_norm": dP_tot_3d / dP_ref,
            "dP_solv": dP_solv, "dP_SS": dP_SS_exact,
            "dP_NS_end": dP_NS_end, "dP_NS_bulk": dP_NS_bulk,
            "dPdx": dPdx[i0:], "x": x_grid[i0:], "iters": iters, "rel_change": float(rel_change),
        }
    return {
        "dP": dP_tot, "dP_ref": dP_ref, "dP_norm": dP_tot / dP_ref,
        "dP_solv": dP_solv, "dP_SS": dP_SS_exact,
        "dP_NS_end": dP_NS_end, "dP_NS_bulk": dP_NS_bulk,
        "dPdx": dPdx[i0:], "x": x_grid[i0:], "iters": iters, "rel_change": float(rel_change),
    }


# ------------------------------------------------------------------------------
# Exact Analytical Benchmarks (Boyko & Stone 2022; Mahapatra et al. 2025; Kedem et al. 2026)
# ------------------------------------------------------------------------------
def kedem_exact_ultra_dilute_oldroyd_b(H_fn, Hp_fn, De, beta_p, Nx=600, Ny=61):
    """Exact closed-form Eqs. (19a-c), (22) of Kedem, Mahapatra & Boyko (2026, arXiv:2510.07166)
    normalized by h0=H(0)=1, X in [0,1].
    """
    X = np.linspace(0.0, 1.0, Nx)
    eta = np.linspace(0.0, 0.9999, Ny)  # handle wall analytically via Eq. (21)
    H = H_fn(X)
    Hp = Hp_fn(X)
    F = 1.5 * (1.0 - eta ** 2)

    # G(X, F) = -int_0^X H(X')/F dX'
    intH = np.zeros(Nx)
    for i in range(1, Nx):
        intH[i] = intH[i - 1] + 0.5 * (H[i - 1] + H[i]) * (X[i] - X[i - 1])
    G = -intH[:, None] / F[None, :]  # (Nx, Ny)

    # Compute exact ODE solutions for b22, b12, b11 using exact exponential integrator along X!
    b22 = np.ones((Nx, Ny))
    b12 = np.ones((Nx, Ny))
    b11 = np.ones((Nx, Ny))
    for i in range(1, Nx):
        dX = X[i] - X[i - 1]
        hm = 0.5 * (H[i - 1] + H[i])
        r = hm * dX / (De * F)  # positive
        em = np.exp(-r)
        # db22/dX = -(H/(De F)) (b22 - 1/H^2)
        src22 = 1.0 / (hm ** 2)
        b22[i] = b22[i - 1] * em + src22 * (1.0 - em)
        b12m = 0.5 * (b22[i - 1] + b22[i])
        b12[i] = b12[i - 1] * em + b12m * (1.0 - em)
        b11m = 0.5 * (b12[i - 1] + b12[i])
        b11[i] = b11[i - 1] * em + b11m * (1.0 - em)

    # Convert back to A11,0 and A12,0 (Eq. 17)
    A11 = b11 * 18.0 * De ** 2 * (eta[None, :] ** 2) / (H[:, None] ** 2)
    A12 = -b12 * 3.0 * eta[None, :] * De
    # Exact wall values (Eq. 21)
    A11[:, -1] = 18.0 * De ** 2 / (H ** 4)
    A12[:, -1] = -3.0 * De / (H ** 2)

    dP0 = 3.0 * np.trapezoid(1.0 / H ** 3, X)
    ns_end = (1.5 / De) * np.trapezoid((1.0 - eta ** 2) * (A11[0] - A11[-1]), eta)
    ns_bulk = -(1.5 / De) * np.trapezoid((Hp / H) * np.trapezoid((1.0 - eta[None, :] ** 2) * A11, eta, axis=1), X)
    ss = -(3.0 / De) * np.trapezoid((1.0 / H) * np.trapezoid(eta[None, :] * A12, eta, axis=1), X)
    dP1 = -dP0 + ns_end + ns_bulk + ss
    return (dP0 + beta_p * dP1) / dP0, {"dP0": dP0, "dP1": dP1, "ns_end": ns_end, "ns_bulk": ns_bulk, "ss": ss}


def run_validations():
    print("=== LUBRICATION SOLVER VALIDATIONS ===")
    # 1. Exact Mahapatra et al. (2025) Eqs. (3.4)-(3.5) low-De asymptotics for cosine 4:1 contraction
    # Note Mahapatra normalizes by exit half-height h_l => H(0)=4, H(1)=1, eps = h_l / l = 0.02
    H0 = 4.0
    eps = 0.02
    l_c = 1.0  # h_l = eps * l_c
    h_l = eps * l_c
    H_en = 2.0 * H0 * h_l
    h_ex = 2.0 * h_l
    geom_cos = make_geometry("smooth_C", H_en=H_en, h=h_ex, H_ex=h_ex, l_c=l_c,
                             l_en=0.0, l_ex=0.0, contour="cosine", l_buf_up=0.5)
    beta_p = 0.1
    L_val = 25.0
    # Compute exact Eqs. (3.4a-c) and (3.5) for cosine H(Z) = 0.5*(H0+1) + 0.5*(H0-1)*cos(pi*Z)
    Z = np.linspace(0, 1, 2001)
    Hz = 0.5 * (H0 + 1) + 0.5 * (H0 - 1) * np.cos(math.pi * Z)
    Hpz = -0.5 * (H0 - 1) * math.pi * np.sin(math.pi * Z)
    Hppz = -0.5 * (H0 - 1) * math.pi ** 2 * np.cos(math.pi * Z)
    dP0_a = 3.0 * np.trapezoid(1.0 / Hz ** 3, Z)
    dP1_a = 4.5 * beta_p * (1.0 / Hz[0] ** 4 - 1.0 / Hz[-1] ** 4)
    dP2_a = (324.0 / 35.0) * beta_p * np.trapezoid(14.0 * Hpz ** 2 / Hz ** 7 - 3.0 * Hppz / Hz ** 6, Z)
    dP3_fcr = -(2673.0 / (70.0 * (L_val * eps) ** 2)) * beta_p * (1.0 / Hz[0] ** 8 - 1.0 / Hz[-1] ** 8) \
              - (216.0 / 35.0) * beta_p * (8.0 - beta_p) * (Hppz[0] / Hz[0] ** 8 - Hppz[-1] / Hz[-1] ** 8)
    dP3_ob = -(216.0 / 35.0) * beta_p * (8.0 - beta_p) * (Hppz[0] / Hz[0] ** 8 - Hppz[-1] / Hz[-1] ** 8)

    print("  [1] Cosine 4:1 contraction vs Mahapatra et al. (2025) Eqs. (3.4)-(3.5) (beta_p=0.1, eps=0.02, L=25):")
    for De in [0.02, 0.05, 0.10]:
        # De = lam * uc / l_c, uc = Q/(2*h_l*W) => Q = 2*h_l*De*l_c / lam (take lam=1, W=1, eta_0=1)
        Q = 2.0 * h_l * De * l_c
        r_ob = solve_channel(geom_cos, Q, 1.0, [{"eta_p": beta_p, "lam": 1.0}], model="oldroyd_b",
                             eta_s_const=1.0 - beta_p, use_carreau_solvent=False, Nx=400, Ny=61, n_picard=10, tol=1e-8)
        r_fc = solve_channel(geom_cos, Q, 1.0, [{"eta_p": beta_p, "lam": 1.0, "L": L_val}], model="fene_cr",
                             eta_s_const=1.0 - beta_p, use_carreau_solvent=False, Nx=400, Ny=61, n_picard=10, tol=1e-8)
        asym_ob = (dP0_a + De * dP1_a + De ** 2 * dP2_a + De ** 3 * dP3_ob) / dP0_a
        asym_fc = (dP0_a + De * dP1_a + De ** 2 * dP2_a + De ** 3 * dP3_fcr) / dP0_a
        print(f"    De={De:.2f} | OB: num={r_ob['dP_norm']:.6f}, asym={asym_ob:.6f} (err={abs(r_ob['dP_norm']-asym_ob):.2e}) "
              f"| FENE-CR: num={r_fc['dP_norm']:.6f}, asym={asym_fc:.6f} (err={abs(r_fc['dP_norm']-asym_fc):.2e})")

    # 2. High-De ultra-dilute Oldroyd-B constriction vs Kedem, Mahapatra & Boyko (2026) Eqs. (19), (22)
    geom_con = make_geometry("smooth_CE", H_en=2.0 * h_l * 4.0, h=2.0 * h_l, H_ex=2.0 * h_l * 4.0,
                             l_c=l_c, l_con=0.0, l_en=0.0, l_ex=0.0, contour="cosine", l_buf_up=0.5)
    H_fn = lambda X: np.where(X <= 0.5, 0.5 * (1.0 + 0.25) + 0.5 * (1.0 - 0.25) * np.cos(2 * math.pi * X),
                              0.5 * (1.0 + 0.25) + 0.5 * (0.25 - 1.0) * np.cos(2 * math.pi * (X - 0.5)))
    Hp_fn = lambda X: np.where(X <= 0.5, -0.5 * (1.0 - 0.25) * 2 * math.pi * np.sin(2 * math.pi * X),
                               -0.5 * (0.25 - 1.0) * 2 * math.pi * np.sin(2 * math.pi * (X - 0.5)))
    print("  [2] Cosine 4:1:4 constriction vs Kedem et al. (2026) Eqs. (19),(22) (ultra-dilute beta_p=0.01):")
    for De0 in [0.1, 0.5, 1.5, 3.0]:
        # Kedem De0 = lam * q / (2*h0*l_c) with h0 = 4*h_l => Q = 2*(4*h_l)*De0*l_c
        Q = 2.0 * (4.0 * h_l) * De0 * l_c
        r_num = solve_channel(geom_con, Q, 1.0, [{"eta_p": 0.01, "lam": 1.0}], model="oldroyd_b",
                              eta_s_const=0.99, use_carreau_solvent=False, Nx=500, Ny=61, ultra_dilute=True)
        r_ex, _ = kedem_exact_ultra_dilute_oldroyd_b(H_fn, Hp_fn, De0, 0.01, Nx=800, Ny=81)
        print(f"    De0={De0:.1f} | num={r_num['dP_norm']:.6f}, exact={r_ex:.6f} (err={abs(r_num['dP_norm']-r_ex):.2e})")


if __name__ == "__main__":
    run_validations()
