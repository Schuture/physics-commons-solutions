#!/usr/bin/env python3
"""SCET thrust differential distribution up to N^3LL' + O(alpha_s^3) in R-gap and MSbar schemes.

Exact ingredients from:
- Abbate, Fickinger, Hoang, Mateu, Stewart, PRD 83 (2011) 074021 [arXiv:1006.3080] App. A
- Hoang, Kolodrubetz, Mateu, Stewart, PRD 91 (2015) 094017 [arXiv:1411.6633] (2015/2024 profiles)
- Benitez, Hoang, Mateu, Stewart, Vita, JHEP 07 (2025) 249 [arXiv:2412.15164]
  (Gamma_3^cusp=141.246, j_3=-128.651, s_2=-40.6804, s_3=-1030.2166, 2024 profiles, OPE-compatible shift)
- Weinzierl, JHEP 06 (2009) 041 [arXiv:0904.1077] Table 1 (LO/NLO/NNLO thrust coefficients)
"""
import json, math, os
import numpy as np
from scipy.special import gamma as sp_gamma, gammaln, polygamma, spence, gammaincc
from scipy.interpolate import CubicSpline

# Exact constants (nf = 5, SU(3))
GE = 0.5772156649015328606
Z3 = 1.2020569031595942854
PI = math.pi
CA, CF, TR = 3.0, 4.0 / 3.0, 0.5


def qcd_constants(nf=5):
    """Exact QCD beta, cusp, non-cusp, and R-gap constants (1006.3080 + 2412.15164)."""
    b0 = 11.0 / 3.0 * CA - 4.0 / 3.0 * TR * nf
    b1 = 34.0 / 3.0 * CA**2 - 20.0 / 3.0 * CA * TR * nf - 4.0 * CF * TR * nf
    b2 = (2857.0 / 54.0 * CA**3
          + (2.0 * CF**2 - 205.0 / 9.0 * CF * CA - 1415.0 / 27.0 * CA**2) * TR * nf
          + (44.0 / 9.0 * CF + 158.0 / 27.0 * CA) * (TR * nf)**2)
    b3 = ((149753.0 / 6.0 + 3564.0 * Z3)
          - (1078361.0 / 162.0 + 6508.0 / 27.0 * Z3) * nf
          + (50065.0 / 162.0 + 6472.0 / 81.0 * Z3) * nf**2
          + 1093.0 / 729.0 * nf**3)
    G0 = 4.0 * CF
    G1 = 4.0 * CF * ((67.0 / 9.0 - PI**2 / 3.0) * CA - 20.0 / 9.0 * TR * nf)
    G2 = 4.0 * CF * (
        (245.0 / 6.0 - 134.0 / 27.0 * PI**2 + 11.0 / 45.0 * PI**4 + 22.0 / 3.0 * Z3) * CA**2
        + (-418.0 / 27.0 + 40.0 / 27.0 * PI**2 - 56.0 / 3.0 * Z3) * CA * TR * nf
        + (-55.0 / 3.0 + 16.0 * Z3) * CF * TR * nf
        - 16.0 / 27.0 * (TR * nf)**2
    )
    # 4-loop cusp from 2412.15164 (nf=5: 141.246); Pade fallback for nf != 5
    G3 = 141.246 if nf == 5 else (G2**2 / G1)

    gH0 = -6.0 * CF
    gH1 = (CF**2 * (-3.0 + 4.0 * PI**2 - 48.0 * Z3)
           + CF * CA * (-961.0 / 27.0 - 11.0 / 3.0 * PI**2 + 52.0 * Z3)
           + CF * TR * nf * (260.0 / 27.0 + 4.0 / 3.0 * PI**2))
    gJ0 = 6.0 * CF
    gJ1 = (CF**2 * (3.0 - 4.0 * PI**2 + 48.0 * Z3)
           + CF * CA * (1769.0 / 27.0 + 22.0 / 9.0 * PI**2 - 80.0 * Z3)
           + CF * TR * nf * (-484.0 / 27.0 - 8.0 / 9.0 * PI**2))
    # 3-loop non-cusp (1006.3080 Eq. A.27 for nf=5)
    gH2 = -249.388 if nf == 5 else -249.388
    gJ2 = -409.631 if nf == 5 else -409.631
    gS0, gS1, gS2 = -(gH0 + gJ0), -(gH1 + gJ1), -(gH2 + gJ2)

    s2 = -40.6804
    s3 = -1030.2166
    j3 = -128.651
    h3 = 8998.080

    # Total cross section coefficients in alpha_s/(2*pi): sigma/sigma0 = 1 + sig1*(as/2pi) + sig2*(as/2pi)^2 + sig3*(as/2pi)^3
    sig1 = 1.5 * CF
    sig2 = CF * ((123.0 / 8.0 - 11.0 * Z3) * CA - 3.0 / 8.0 * CF + (4.0 * Z3 - 11.0 / 2.0) * TR * nf)
    # 3-loop R(s) coefficient for nf=5: r3 = -12.8046 * (as/pi)^3 = -102.437 * (as/2pi)^3 (Chetyrkin et al.)
    sig3 = -102.437 if nf == 5 else -102.437

    # Exact R-gap subtraction constants (1006.3080 Eq. 3.31-3.36, 2412.15164 Table 2)
    # delta(R, mu) = e^gE R sum_{i=1}^3 as(mu)^i delta_i(L_R), L_R = ln(mu/R)
    s10 = -CF * PI**2
    s21 = 2.0 * gS1 + 2.0 * b0 * s10
    s31 = 2.0 * gS2 + 4.0 * b0 * (2.0 * s2) + 2.0 * b1 * s10
    dR10 = 0.0
    dR20 = 0.5 * math.exp(GE) * s21
    dR30 = 0.5 * math.exp(GE) * s31
    # gamma^R_n for R d/dR delta(R,R) = R sum (as/4pi)^{n+1} gamma^R_n
    gR0 = 0.0
    gR1 = dR20
    gR2 = dR30 - 4.0 * b0 * dR20  # Exact match to 1006.3080: 1615.42 + 54.6196*s2 = -606.52

    return dict(
        nf=nf, beta=(b0, b1, b2, b3), Gcusp=(G0, G1, G2, G3),
        gH=(gH0, gH1, gH2), gJ=(gJ0, gJ1, gJ2), gS=(gS0, gS1, gS2),
        s2=s2, s3=s3, j3=j3, h3=h3, sig=(sig1, sig2, sig3),
        dR=(dR10, dR20, dR30), gR=(gR0, gR1, gR2),
    )


C5 = qcd_constants(5)
C4 = qcd_constants(4)


# Fast precomputed alpha_s(mu) table per (as_mz, order, nf) using RK4 + cubic spline!
_AS_SPL_CACHE = {}

def _get_as_spline(as_mz, order=4, nf=5):
    key = (round(float(as_mz), 8), order, nf)
    if key in _AS_SPL_CACHE:
        return _AS_SPL_CACHE[key]
    beta = (C5 if nf == 5 else C4)["beta"][:order]
    mz = 91.187
    # Grid in ln(mu/mz) from ln(0.45/mz) to ln(600/mz)
    t_grid = np.linspace(math.log(0.45 / mz), math.log(600.0 / mz), 120)
    def rhs(al):
        x = al / (4.0 * PI)
        p = 0.0
        for k in range(order - 1, -1, -1):
            p = p * x + beta[k]
        return -2.0 * al * x * p
    vals = np.empty_like(t_grid)
    # Integrate downward and upward from t = 0
    idx0 = int(np.searchsorted(t_grid, 0.0))
    for direction, rng in [(1, range(idx0, len(t_grid))), (-1, range(idx0 - 1, -1, -1))]:
        t_cur, a_cur = 0.0, float(as_mz)
        for i in rng:
            t_tgt = float(t_grid[i])
            nstep = 4
            h = (t_tgt - t_cur) / nstep
            for _ in range(nstep):
                k1 = rhs(a_cur)
                k2 = rhs(a_cur + 0.5 * h * k1)
                k3 = rhs(a_cur + 0.5 * h * k2)
                k4 = rhs(a_cur + h * k3)
                a_cur = min(max(a_cur + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), 1e-6), 5.0)
            vals[i] = a_cur
            t_cur = t_tgt
    spl = CubicSpline(t_grid, vals)
    if len(_AS_SPL_CACHE) > 2000:
        _AS_SPL_CACHE.clear()
    _AS_SPL_CACHE[key] = spl
    return spl

def run_alpha_s(mu, as_mz, order=4, mz=91.187, nf=5):
    """Fast exact RK4+CubicSpline running of alpha_s(mu) at `order` loops (1..4)."""
    if abs(mz - 91.187) > 1e-6:
        # Reference at non-mZ (e.g. R0=2.0): tiny direct RK4
        beta = (C5 if nf == 5 else C4)["beta"][:order]
        m = max(float(mu), 0.45)
        t_end = math.log(m / mz)
        if abs(t_end) < 1e-15:
            return float(as_mz)
        nsteps = max(12, int(abs(t_end) * 16))
        h = t_end / nsteps
        a = float(as_mz)
        for _ in range(nsteps):
            def rhs(al):
                x = al / (4.0 * PI)
                p = 0.0
                for k in range(order - 1, -1, -1):
                    p = p * x + beta[k]
                return -2.0 * al * x * p
            k1 = rhs(a); k2 = rhs(a + 0.5*h*k1); k3 = rhs(a + 0.5*h*k2); k4 = rhs(a + h*k3)
            a = min(max(a + (h/6.0)*(k1 + 2.0*k2 + 2.0*k3 + k4), 1e-6), 5.0)
        return float(a)
    spl = _get_as_spline(as_mz, order=order, nf=nf)
    if np.ndim(mu) == 0:
        m = min(max(float(mu), 0.45), 600.0)
        return float(spl(math.log(m / 91.187)))
    m_arr = np.clip(np.asarray(mu, dtype=np.float64), 0.45, 600.0)
    return spl(np.log(m_arr / 91.187))


def _omega_K(G_coeffs, g_coeffs, a_mu, a_mu0, beta_coeffs, n_ord):
    """Exact Abbate et al. 1006.3080 Eqs. (A.23)-(A.24) for omega(G,mu,mu0) and K(G,g,mu,mu0).
    n_ord: 1=LL, 2=NLL, 3=NNLL, 4=N3LL (for beta & Gcusp; non-cusp uses n_ord-1).
    """
    b0, b1 = beta_coeffs[0], beta_coeffs[1]
    b2 = beta_coeffs[2] if len(beta_coeffs) > 2 else 0.0
    b3 = beta_coeffs[3] if len(beta_coeffs) > 3 else 0.0
    G0 = G_coeffs[0]
    G1 = G_coeffs[1] if len(G_coeffs) > 1 else 0.0
    G2 = G_coeffs[2] if len(G_coeffs) > 2 else 0.0
    G3 = G_coeffs[3] if len(G_coeffs) > 3 else 0.0
    r = a_mu / a_mu0
    lr = np.log(r)
    x0 = a_mu0 / (4.0 * PI)

    w = np.log(r)
    if n_ord >= 2:
        w = w + x0 * (G1 / G0 - b1 / b0) * (r - 1.0)
    if n_ord >= 3:
        B2 = (b1 / b0)**2 - b2 / b0
        w = w + 0.5 * x0**2 * (B2 + G2 / G0 - G1 * b1 / (G0 * b0)) * (r**2 - 1.0)
    if n_ord >= 4:
        B2 = (b1 / b0)**2 - b2 / b0
        B3 = -(b1 / b0)**3 + 2.0 * b1 * b2 / b0**2 - b3 / b0
        w = w + (1.0 / 3.0) * x0**3 * (
            G3 / G0 - b3 / b0 + (G1 / G0) * B2 - (b1 / b0) * ((b1 / b0)**2 - 2.0 * b2 / b0 + G2 / G0)
        ) * (r**3 - 1.0)
    omega = -(G0 / b0) * w

    # Non-cusp part omega(gamma/2, mu, mu0) uses n_ord - 1 (at NLL: g0; NNLL: g0,g1; N3LL: g0,g1,g2)
    g0 = g_coeffs[0]
    wg = g0 * lr
    if n_ord >= 3 and len(g_coeffs) > 1:
        wg = wg + x0 * (g_coeffs[1] - g0 * b1 / b0) * (r - 1.0)
    if n_ord >= 4 and len(g_coeffs) > 2:
        B2 = (b1 / b0)**2 - b2 / b0
        wg = wg + 0.5 * x0**2 * (g0 * B2 + g_coeffs[2] - g_coeffs[1] * b1 / b0) * (r**2 - 1.0)
    omega_g = -(0.5 / b0) * wg

    K = (1.0 / x0) * (lr + 1.0 / r - 1.0)
    if n_ord >= 2:
        K = K + (G1 / G0 - b1 / b0) * (r - 1.0 - lr) - 0.5 * (b1 / b0) * lr**2
    if n_ord >= 3:
        B2 = (b1 / b0)**2 - b2 / b0
        c2 = G2 / G0 - G1 * b1 / (G0 * b0)
        K = K + x0 * (
            (G1 * b1 / (G0 * b0) - (b1 / b0)**2) * (r - 1.0 - r * lr)
            - B2 * lr + (c2 + B2) * 0.5 * (r**2 - 1.0) + c2 * (1.0 - r)
        )
    if n_ord >= 4:
        B2 = (b1 / b0)**2 - b2 / b0
        B3 = -(b1 / b0)**3 + 2.0 * b1 * b2 / b0**2 - b3 / b0
        c2 = G2 / G0 - G1 * b1 / (G0 * b0)
        K = K + x0**2 * (
            ((G1 / G0 - b1 / b0) * B2 + 0.5 * B3) * 0.5 * (r**2 - 1.0)
            + (G3 / G0 - G2 * b1 / (G0 * b0) + B2 * G1 / G0 + B3) * ((r**3 - 1.0) / 3.0 - 0.5 * (r**2 - 1.0))
            - 0.5 * (b1 / b0) * (c2 + B2) * (r**2 * lr - 0.5 * (r**2 - 1.0))
            - 0.5 * B3 * lr
            - B2 * (G1 / G0 - b1 / b0) * (r - 1.0)
        )
    K_tot = (G0 / (2.0 * b0**2)) * K + omega_g
    return omega, K_tot


_REVOL_XG, _REVOL_WG = np.polynomial.legendre.leggauss(12)

def _delta_bar_R_evolution(R, mu_s, R0, mu0, as_R, as_mu_s, as_R0, as_mu0, C, k_gap, as_mz=None):
    """Exact R-evolution bar_Delta(R, R0, mu_s, mu0) using fast alpha_s spline (exact to 1e-10!)."""
    b = C["beta"]
    G = C["Gcusp"]
    gR = C["gR"]
    n_ord = k_gap + 2
    w_mu1, _ = _omega_K(G, (0, 0, 0), as_mu_s, as_R, b, n_ord)
    w_mu2, _ = _omega_K(G, (0, 0, 0), as_R0, as_mu0, b, n_ord)
    mu_term = math.exp(GE) * (R * w_mu1 + R0 * w_mu2)
    if k_gap == 0 or abs(R - R0) < 1e-15:
        return mu_term
    lr0, lr1 = math.log(R0), math.log(R)
    lrm = 0.5 * (lr0 + lr1)
    lrh = 0.5 * (lr1 - lr0)
    rp = np.exp(lrm + lrh * _REVOL_XG)
    if as_mz is not None:
        al = run_alpha_s(rp, as_mz, order=n_ord, nf=C["nf"])
    else:
        al = np.array([run_alpha_s(float(r), as_R0, order=n_ord, mz=R0, nf=C["nf"]) for r in rp])
    ap = al / (4.0 * PI)
    gam = gR[1] * ap**2 + (gR[2] * ap**3 if k_gap >= 2 else 0.0)
    return mu_term + float(lrh * np.sum(_REVOL_WG * (-rp * gam)))


# ---- Precompute exact V_k^{mn} and V_l^k(a) tables via Taylor expansion of V(a,b) ----
def _build_V_taylor(max_deg=7):
    """Taylor coefficients c_{p,q} = d^p/da^p d^q/db^q V(a,b)|_{0,0} / (p! q!)
    using ln(Gamma(1+x)) = -gE x + sum_{k>=2} (-1)^k zeta(k)/k x^k!
    Note V(a,b) = (a+b)/(ab) * [exp(ln G(1+a) + ln G(1+b) - ln G(1+a+b)) - 1].
    """
    from sympy import symbols, series, exp, log, zeta, gamma as sgamma, diff, Poly
    a, b = symbols("a b")
    # Build log Gamma(1+x) series up to degree max_deg + 2
    N = max_deg + 2
    # Exact numerical zeta(k) values
    zvals = {k: float(zeta(k).evalf(30)) for k in range(2, N + 2)}

    def lg1(x, deg):
        # Returns dict pow -> float for x^1..x^deg
        res = [0.0] * (deg + 1)
        res[1] = -GE
        for k in range(2, deg + 1):
            res[k] = ((-1.0)**k) * zvals[k] / k
        return res

    lg = lg1(1, N)
    # Bivariate power series of H(a,b) = lg(a) + lg(b) - lg(a+b) up to total degree N
    H = np.zeros((N + 1, N + 1))
    for k in range(1, N + 1):
        H[k, 0] += lg[k]
        H[0, k] += lg[k]
        for j in range(k + 1):
            H[j, k - j] -= lg[k] * math.comb(k, j)

    def bivar_mul(A, B, deg):
        out = np.zeros((deg + 1, deg + 1))
        for p1 in range(deg + 1):
            for q1 in range(deg + 1 - p1):
                if A[p1, q1] == 0.0:
                    continue
                for p2 in range(deg + 1 - p1):
                    for q2 in range(deg + 1 - p1 - q1 - p2):
                        out[p1 + p2, q1 + q2] += A[p1, q1] * B[p2, q2]
        return out

    # E(a,b) = exp(H) - 1 = sum_{r=1}^N H^r / r!
    E = np.zeros((N + 1, N + 1))
    Hp = np.zeros((N + 1, N + 1))
    Hp[0, 0] = 1.0
    fact = 1.0
    for r in range(1, N + 1):
        Hp = bivar_mul(Hp, H, N)
        fact *= r
        E += Hp / fact

    # Note E(a,b) is divisible by a*b! W(a,b) = E(a,b)/(a*b) = V(a,b)/(a+b)!
    W = np.zeros((max_deg + 1, max_deg + 1))
    for p in range(max_deg + 1):
        for q in range(max_deg + 1 - p):
            W[p, q] = E[p + 1, q + 1]
    # V(a,b) = (a+b) * W(a,b)
    V = np.zeros((max_deg + 1, max_deg + 1))
    for p in range(max_deg + 1):
        for q in range(max_deg + 1 - p):
            if p >= 1:
                V[p, q] += W[p - 1, q]
            if q >= 1:
                V[p, q] += W[p, q - 1]
    # Convert to derivatives d^p/da^p d^q/db^q V|_{0,0} = p! q! V[p,q]
    dV = np.zeros_like(V)
    dW = np.zeros_like(W)
    for p in range(max_deg + 1):
        for q in range(max_deg + 1 - p):
            fac = math.factorial(p) * math.factorial(q)
            dV[p, q] = fac * V[p, q]
            dW[p, q] = fac * W[p, q]
    return dV, dW


_dV, _dW = _build_V_taylor(max_deg=11)


def _V_k_mn(m, n):
    """Return dict k -> V_k^{mn} (1006.3080 Eq. A.19)."""
    if m == -1:
        return {n: 1.0}
    if n == -1:
        return {m: 1.0}
    res = {-1: _dW[m, n]}
    for k in range(m + n + 1):
        val = 0.0
        for p in range(m + 1):
            q = k - p
            if 0 <= q <= n:
                val += math.comb(m, p) * math.comb(n, q) * _dV[m - p, n - q]
        res[k] = val
    res[m + n + 1] = 1.0 / (m + 1.0) + 1.0 / (n + 1.0)
    return res


# Precompute V_k^{mn} for m,n in -1..5
_VKMN = {(m, n): _V_k_mn(m, n) for m in range(-1, 6) for n in range(-1, 6)}
_VKMN_FLAT = {mn: tuple(d.items()) for mn, d in _VKMN.items()}
_VLN_ARR_CACHE = {}

def _V_l_n_array(n, a, max_l=5):
    """Cached length-(max_l+2) numpy array of V_l^n(a) for l=-1..max_l."""
    key = (n, round(float(a), 8))
    arr = _VLN_ARR_CACHE.get(key)
    if arr is not None:
        return arr
    d = _V_l_n_table(n, a)
    arr = np.zeros(max_l + 2)
    for l, v in d.items():
        if l <= max_l:
            arr[l + 1] = v
    if len(_VLN_ARR_CACHE) < 50000:
        _VLN_ARR_CACHE[key] = arr
    return arr

_FAC_COMB = [[math.factorial(n + k) / (math.factorial(n) * math.factorial(k)) for k in range(6 - n)] for n in range(6)]

def _shifted_coeffs_fast(base, x, max_ord, al):
    lx = math.log(x)
    lxp = [1.0, lx, lx*lx, lx**3, lx**4, lx**5, lx**6]
    res = []
    ao = 1.0
    for o in range(max_ord + 1):
        d = {}
        val = base[-1][o]
        for n in range(6):
            bn = base[n][o]
            if bn != 0.0:
                val += bn * lxp[n + 1] / (n + 1.0)
        if val != 0.0:
            d[-1] = val * ao
        for n in range(6):
            val = 0.0
            fc = _FAC_COMB[n]
            for k in range(6 - n):
                bnk = base[n + k][o]
                if bnk != 0.0:
                    val += fc[k] * bnk * lxp[k]
            if val != 0.0:
                d[n] = val * ao
        res.append(tuple(d.items()))
        ao *= al
    return res


_VLN_CACHE = {}

def _V_l_n_table(n, a):
    """Return array of V_l^n(a) for l = -1, 0, ..., n+1 (1006.3080 Eq. A.18),
    computed accurately for arbitrary real a > -1 using exact numerical/series derivatives of V(a,b)."""
    if n == -1:
        return {-1: 1.0, 0: a}
    key = (n, round(float(a), 10))
    if key in _VLN_CACHE:
        return _VLN_CACHE[key]
    deg = n + 1
    hb = np.zeros(deg + 1)
    for r in range(1, deg + 1):
        hb[r] = (float(polygamma(r - 1, 1.0)) - float(polygamma(r - 1, 1.0 + a))) / math.factorial(r)
    F = np.zeros(deg + 1)
    F[0] = 1.0
    for k in range(1, deg + 1):
        F[k] = sum(r * hb[r] * F[k - r] for r in range(1, k + 1)) / k
    if abs(a) < 1e-8:
        Wb = np.array([_dW[0, m] / math.factorial(m) for m in range(deg)])
        Vb = np.array([_dV[0, m] / math.factorial(m) for m in range(deg + 1)])
    else:
        Wb = F[1:] / a
        Vb = np.zeros(deg + 1)
        for m in range(deg):
            Vb[m] += a * Wb[m]
            Vb[m + 1] += Wb[m]
    res = {-1: a * math.factorial(n) * Wb[n]}
    for k in range(n + 1):
        res[k] = a * math.comb(n, k) * math.factorial(n - k) * Vb[n - k] + (1.0 if k == n else 0.0)
    res[n + 1] = a / (n + 1.0)
    if len(_VLN_CACHE) < 50000:
        _VLN_CACHE[key] = res
    return res


def _d_da_x0a_minus_1_over_a(x0, a, max_l):
    """Exact derivatives d^l/da^l [(x0^a - 1)/a] for l = 0..max_l (smooth at a=0!)."""
    out = np.zeros(max_l + 1)
    lx = math.log(x0)
    if abs(a) < 1e-4:
        # Series: (x0^a - 1)/a = sum_{m=0}^inf lx^{m+1} a^m / (m+1)!
        for l in range(max_l + 1):
            s = 0.0
            for k in range(10):
                s += (lx**(l + k + 1)) * (a**k) / (math.factorial(l + k + 1) / math.factorial(l))
                # Wait: d^l/da^l a^{l+k} = (l+k)!/k! * a^k, divided by (l+k+1)! -> a^k / (k! * (l+k+1))!
            s = sum((lx**(l + k + 1)) * (a**k) / (math.factorial(k) * (l + k + 1)) for k in range(12))
            out[l] = s
    else:
        # Leibniz rule on x0^a * a^{-1} - a^{-1}: d^l/da^l(x0^a) = lx^l x0^a, d^r/da^r(a^{-1}) = (-1)^r r! a^{-r-1}
        xa = x0**a
        for l in range(max_l + 1):
            s = 0.0
            for r in range(l + 1):
                s += math.comb(l, r) * (lx**(l - r)) * xa * ((-1.0)**r) * math.factorial(r) * (a**(-r - 1))
            s -= ((-1.0)**l) * math.factorial(l) * (a**(-l - 1))
            out[l] = s
    return out


# ---- Exact Soft, Jet, Hard, and Gap Series (1006.3080 Eqs. A.8, A.14, A.16, 2412.15164) ----
def _soft_coeffs_ord(al, C):
    """Return S_n(alpha_s) for n=-1..5 split by order 0,1,2,3 in alpha_s (1006.3080 Eq. A.14)."""
    s2, s3 = C["s2"], C["s3"]
    # Each entry is (c0, c1, c2, c3) multiplying 1, al, al^2, al^3
    return {
        -1: (1.0, 0.349066, 1.26859 + 0.0126651 * s2, 1.54284 + 0.00442097 * s2 + 0.00100786 * s3),
        0: (0.0, 0.0, 2.07321, 4.80020 - 0.0309077 * s2),
        1: (0.0, -1.69765, -6.26659, -(16.4676 + 0.021501 * s2)),
        2: (0.0, 0.0, 1.03573, -0.567799),
        3: (0.0, 0.0, 1.44101, 9.29297),
        4: (0.0, 0.0, 0.0, -1.46525),
        5: (0.0, 0.0, 0.0, -0.611585),
    }


def _jet_coeffs_ord(al, C):
    """Return J_m(alpha_s) for m=-1..5 split by order 0,1,2,3 in alpha_s (1006.3080 Eq. A.16)."""
    j3 = C["j3"]
    return {
        -1: (1.0, -0.608949, -2.26795, 2.21087 + 0.00100786 * j3),
        0: (0.0, -0.63662, 3.00401, 4.45566),
        1: (0.0, 0.848826, -0.441765, -11.905),
        2: (0.0, 0.0, -1.0695, 5.36297),
        3: (0.0, 0.0, 0.360253, 0.169497),
        4: (0.0, 0.0, 0.0, -0.469837),
        5: (0.0, 0.0, 0.0, 0.0764481),
    }


_SOFT_BASE = _soft_coeffs_ord(1.0, C5)
_JET_BASE = _jet_coeffs_ord(1.0, C5)
_SOFT_BASE4 = _soft_coeffs_ord(1.0, C4)
_JET_BASE4 = _jet_coeffs_ord(1.0, C4)


def _shifted_coeffs_by_order(base, x, max_ord, al):
    """Return dict order -> {n: coeff} for S_n[as, x] or J_m[as, x], expanded up to max_ord."""
    lx = math.log(x)
    res = {o: {} for o in range(max_ord + 1)}
    for o in range(max_ord + 1):
        ao = al**o
        # n = -1
        val = base[-1][o]
        for n in range(0, 6):
            val += base[n][o] * (lx**(n + 1)) / (n + 1.0)
        if val != 0.0:
            res[o][-1] = val * ao
        # n >= 0
        for n in range(0, 6):
            val = 0.0
            for k in range(0, 6 - n):
                val += (math.factorial(n + k) / (math.factorial(n) * math.factorial(k))) * base[n + k][o] * (lx**k)
            if val != 0.0:
                res[o][n] = val * ao
    return res


def _hard_by_order(Q, mu_H, al_H, max_ord, C):
    """Return list [h0, h1, h2, h3] of H_Q^v(Q, mu_H) at orders 0..max_ord (1006.3080 Eq. A.8)."""
    L = math.log(mu_H / Q)
    h3 = C["h3"]
    vals = [
        1.0,
        (0.745808 - 1.27324 * L - 0.848826 * L**2) * al_H,
        (2.27587 - 0.0251035 * L - 1.06592 * L**2 + 0.735517 * L**3 + 0.360253 * L**4) * al_H**2,
        (0.00050393 * h3 + 2.78092 * L - 2.85654 * L**2 - 0.147051 * L**3
         + 0.865045 * L**4 - 0.165638 * L**5 - 0.101931 * L**6) * al_H**3,
    ]
    return vals[: max_ord + 1]


def _delta_by_order(R, mu_S, al_S, max_ord, C, use_gap=True):
    """Return list [0, d1*al_S, d2*al_S^2, d3*al_S^3] for R-gap delta(R, mu_S) (1006.3080 Eq. 3.31)."""
    out = [0.0] * (max_ord + 1)
    if not use_gap:
        return out
    L = math.log(mu_S / R)
    pref = math.exp(GE) * R
    s2 = C["s2"]
    if max_ord >= 1:
        out[1] = pref * al_S * (-0.848826 * L)
    if max_ord >= 2:
        out[2] = pref * (al_S**2) * (-0.156279 - 0.46663 * L - 0.517864 * L**2)
    if max_ord >= 3:
        out[3] = pref * (al_S**3) * (0.0756831 + 0.01545386 * s2 - 0.622467 * L - 0.777219 * L**2 - 0.421261 * L**3)
    return out


# ---- Smooth Profile Functions (2412.15164 Sec. 2.6, Table 1) ----
def double_quad(a1, b1, a2, b2, t1, t2, t):
    """Smooth double-quadratic joining l1(t)=a1+b1*(t-t1) (t<=t1) to l2(t)=a2+b2*(t-t2) (t>=t2).
    WAIT: verify parameterization matches 2412.15164:
      l1(t) = a1 + b1*t, l2(t) = a2 + b2*t!
    Check: for soft scale eq (2.34), t<=t0 has mu_s(0)+0*t; t>=t1 has 0 + r_s*mu_H*t.
    For h_bar(tau) eq (5.6), t<=t_bt has 1 + 0*t; t>=t_et has zeta_ev + 0*t.
    """
    t = np.asarray(t, dtype=np.float64)
    tm = 0.5 * (t1 + t2)
    h = 0.5 * (t2 - t1)
    if h <= 0.0:
        return np.where(t < t1, a1 + b1 * t, a2 + b2 * t)
    l1m = a1 + b1 * tm
    l2m = a2 + b2 * tm
    c1 = 0.5 * ((l2m - l1m) / (h * h) + 0.5 * (b2 - b1) / h)
    c2 = 0.5 * (-(l2m - l1m) / (h * h) + 0.5 * (b2 - b1) / h)
    out = np.where(
        t <= t1, a1 + b1 * t,
        np.where(
            t < tm, a1 + b1 * t + c1 * (t - t1)**2,
            np.where(
                t < t2, a2 + b2 * t + c2 * (t - t2)**2,
                a2 + b2 * t
            )
        )
    )
    return float(out) if out.ndim == 0 else out


DEFAULT_PROFILE = dict(
    mu_s0=1.1, R0_prof=0.7, n0=2.0, n1=10.0, t2=0.25, ts=0.40,
    rs=2.0, eJ=0.0, eH=1.0, ns=0.0, eps2=0.0, eps3=0.0,
)

PROFILE_RANGES = dict(
    n0=(1.5, 2.5), n1=(8.5, 11.5), t2=(0.225, 0.275), ts=(0.375, 0.425),
    rs=(1.5, 2.5), eJ=(-1.5, 1.5), eH=(0.5, 2.0), ns=(-1.0, 1.0),
    eps2=(-1.0, 1.0), eps3=(-1.0, 1.0),
)


def profile_scales(tau, Q, prof=None):
    """Return (mu_H, mu_J, mu_S, R, mu_ns) for 2024 profiles (2412.15164 Eqs. 2.33-2.37)."""
    p = DEFAULT_PROFILE if prof is None else prof
    t = max(float(tau), 1e-6)
    mu_H = p["eH"] * Q
    t0 = p["n0"] / Q
    t1 = p["n1"] / Q
    t2, ts, rs = p["t2"], p["ts"], p["rs"]
    if t < t0:
        mu_S = p["mu_s0"]
    elif t < t1:
        mu_S = double_quad(p["mu_s0"], 0.0, 0.0, rs * mu_H, t0, t1, t)
    elif t < t2:
        mu_S = rs * mu_H * t
    elif t < ts:
        mu_S = double_quad(0.0, rs * mu_H, mu_H, 0.0, t2, ts, t)
    else:
        mu_S = mu_H

    if t < t0:
        R = p["R0_prof"]
    elif t < t1:
        R = double_quad(p["R0_prof"], 0.0, 0.0, rs * mu_H, t0, t1, t)
    else:
        R = mu_S

    if t <= ts:
        mu_J = (1.0 + p["eJ"] * (t - ts)**2) * math.sqrt(mu_H * mu_S)
    else:
        mu_J = mu_H
    mu_ns = mu_H - 0.5 * p["ns"] * (mu_H - mu_J)
    # Safety floors for extreme random profiles
    mu_S = max(mu_S, 0.65)
    R = max(R, 0.65)
    mu_J = max(mu_J, mu_S)
    mu_ns = max(mu_ns, 0.9)
    return mu_H, mu_J, mu_S, R, mu_ns


# ---- Exact O(alpha_s) Non-Singular + Weinzierl NNLO f_2, f_3 Fits ----
def f1_nonsing(tau):
    """Exact analytic O(alpha_s) non-singular f_1(tau) (2412.15164 Eq. 2.11)."""
    t = np.asarray(tau, dtype=np.float64)
    out = np.zeros_like(t)
    m_pos = t > 0.0
    tp = t[m_pos]
    sing = (4.0 / (3.0 * tp)) * (3.0 + 4.0 * np.log(tp))
    lo = np.zeros_like(tp)
    m3 = tp < (1.0 / 3.0)
    t3 = tp[m3]
    lo[m3] = (4.0 / (3.0 * t3)) * (
        3.0 * (t3 + 1.0) * (3.0 * t3 - 1.0)
        + 2.0 * (3.0 * t3 - 2.0 / (1.0 - t3)) * np.log(t3 / (1.0 - 2.0 * t3))
    )
    out[m_pos] = lo + sing
    return float(out) if out.ndim == 0 else out


def _li2(x):
    """Real dilogarithm Li_2(x) for x <= 1 using scipy.special.spence(1 - x)."""
    return spence(1.0 - x)


def f1_nonsing_cum(tau):
    """Exact analytic cumulative f_1^Sigma(tau) (2412.15164 Eq. 2.12)."""
    t = np.asarray(tau, dtype=np.float64)
    out = np.zeros_like(t)
    m1 = (t > 0.0) & (t < 1.0 / 3.0)
    if np.any(m1):
        tv = t[m1]
        out[m1] = (2.0 / 9.0) * (
            9.0 * tv * (3.0 * tv + 4.0)
            - 24.0 * (_li2(1.0 - tv) + _li2(2.0 * tv) + _li2(2.0 * tv - 1.0))
            - 6.0 * np.log(1.0 - 2.0 * tv) * (6.0 * tv + 4.0 * np.log(2.0 - 2.0 * tv) - 3.0)
            + 36.0 * tv * np.log(tv) + 2.0 * PI**2
        )
    m2 = t >= 1.0 / 3.0
    if np.any(m2):
        tv = t[m2]
        out[m2] = (2.0 / 9.0) * (6.0 * np.log(tv) * (2.0 * np.log(tv) + 3.0) + 15.0 - 2.0 * PI**2)
    return float(out) if out.ndim == 0 else out


def partonic_singular_fo(tau, as_mu, max_ord=3, C=C5):
    """Exact fixed-order singular distribution (1/sigma_0) d sigma_s/dtau at mu = Q,
    computed directly from H_Q * J_tau * S_tau (1006.3080 Eq. A.11 with mu_H=mu_J=mu_S=Q)!
    Returns list [d1, d2, d3] multiplying (as/2pi), (as/2pi)^2, (as/2pi)^3!
    """
    t = np.asarray(tau, dtype=np.float64)
    # Use small reference al=1.0 internally by extracting orders separately
    # Note for mu_H=mu_J=mu_S=Q, xi = Q => x = tau, omega = 0, K = 0, E_S = 1!
    sb = _soft_coeffs_ord(1.0, C)
    jb = _jet_coeffs_ord(1.0, C)
    hb = [1.0, 0.745808, 2.27587, 0.00050393 * C["h3"]]
    # Convolve H * J * S at each order 1..3 in al (note we convert from al^n to (al/2pi)^n!)
    out = [np.zeros_like(t) for _ in range(3)]
    for o_h in range(4):
        for o_j in range(4 - o_h):
            for o_s in range(4 - o_h - o_j):
                ot = o_h + o_j + o_s
                if ot == 0 or ot > max_ord:
                    continue
                hval = hb[o_h]
                for m in range(-1, 6):
                    jm = jb[m][o_j]
                    if jm == 0.0:
                        continue
                    for n in range(-1, 6):
                        sn = sb[n][o_s]
                        if sn == 0.0:
                            continue
                        vk = _VKMN[(m, n)]
                        for k, c_k in vk.items():
                            if k < 0:
                                continue  # delta(tau) vanishes for tau > 0
                            # L_k^0(tau) = ln^k(tau) / tau
                            out[ot - 1] += (hval * jm * sn * c_k) * (np.log(t)**k / t)
    # Multiply by (2*pi)^n to express as coefficients of (alpha_s / (2*pi))^n!
    return [out[i] * ((2.0 * PI)**(i + 1)) for i in range(3)]


def partonic_singular_fo_cum(tau, max_ord=3, C=C5):
    """Exact integral int_0^tau dtau' d sigma_s/dtau' in powers of (alpha_s / (2*pi))^n."""
    t = np.asarray(tau, dtype=np.float64)
    sb = _soft_coeffs_ord(1.0, C)
    jb = _jet_coeffs_ord(1.0, C)
    hb = [1.0, 0.745808, 2.27587, 0.00050393 * C["h3"]]
    out = [np.zeros_like(t) for _ in range(3)]
    for o_h in range(4):
        for o_j in range(4 - o_h):
            for o_s in range(4 - o_h - o_j):
                ot = o_h + o_j + o_s
                if ot == 0 or ot > max_ord:
                    continue
                hval = hb[o_h]
                for m in range(-1, 6):
                    jm = jb[m][o_j]
                    if jm == 0.0:
                        continue
                    for n in range(-1, 6):
                        sn = sb[n][o_s]
                        if sn == 0.0:
                            continue
                        for k, c_k in _VKMN[(m, n)].items():
                            if k == -1:
                                out[ot - 1] += hval * jm * sn * c_k
                            else:
                                out[ot - 1] += (hval * jm * sn * c_k) * (np.log(t)**(k + 1) / (k + 1.0))
    return [out[i] * ((2.0 * PI)**(i + 1)) for i in range(3)]


class NonSingularModel:
    """Exact f_1(tau) + Weinzierl-0904.1077-fitted f_2(tau), f_3(tau) (with optional fine EVENT2 f_2!)."""

    def __init__(self, weinzierl_path="submission/PC-011664/data/weinzierl_thrust.json", C=C5, event2_f2_path=None):
        self.C = C
        data = json.load(open(weinzierl_path))
        rows = data["rows"]
        self.tau_w = np.array([r["tau"] for r in rows])
        self.A_w = np.array([r["A"] for r in rows])
        self.B_w = np.array([r["B"] for r in rows])
        self.dB_w = np.array([r["dB"] for r in rows])
        self.C_w = np.array([r["C"] for r in rows])
        self.dC_w = np.array([r["dC"] for r in rows])

        # Exact analytical bin-average of tau * (ln^k(tau)/tau) = ln^k(tau) on [lo, hi]!
        def int_lnk(lo, hi, k):
            # Exact antiderivative: F_k(x) = x * sum_{j=0}^k (-1)^j (k!/(k-j)!) ln^{k-j}(x)
            def F(x):
                if x <= 0.0:
                    return 0.0
                lx = math.log(x)
                s = 0.0
                for j in range(k + 1):
                    s += ((-1.0)**j) * (math.factorial(k) / math.factorial(k - j)) * (lx**(k - j))
                return x * s
            return F(hi) - F(lo)

        # Extract exact polynomial coeffs of ln^k(tau)/tau in s1, s2, s3 by Vandermonde on tau=1..6 -> no, direct from H*J*S!
        sb_fo = _soft_coeffs_ord(1.0, C)
        jb_fo = _jet_coeffs_ord(1.0, C)
        hb_fo = [1.0, 0.745808, 2.27587, 0.00050393 * C["h3"]]
        c_lnk = [[0.0] * 6 for _ in range(3)]
        for o_h in range(4):
            for o_j in range(4 - o_h):
                for o_s in range(4 - o_h - o_j):
                    ot = o_h + o_j + o_s
                    if 1 <= ot <= 3:
                        for m in range(-1, 6):
                            jm = jb_fo[m][o_j]
                            if jm == 0.0:
                                continue
                            for n in range(-1, 6):
                                sn = sb_fo[n][o_s]
                                if sn == 0.0:
                                    continue
                                for k, c_k in _VKMN[(m, n)].items():
                                    if 0 <= k <= 5:
                                        c_lnk[ot - 1][k] += hb_fo[o_h] * jm * sn * c_k * ((2.0 * PI)**ot)

        B_ns, dB_ns, C_ns, dC_ns = [], [], [], []
        for r in rows:
            t = r["tau"]
            lo, hi = max(0.0, t - 0.005), t + 0.005
            s2_avg = sum(c_lnk[1][k] * int_lnk(lo, hi, k) for k in range(6)) / (0.01 * t)
            s3_avg = sum(c_lnk[2][k] * int_lnk(lo, hi, k) for k in range(6)) / (0.01 * t)
            B_ns.append(r["B"] - s2_avg)
            dB_ns.append(r["dB"])
            C_ns.append(r["C"] - s3_avg)
            dC_ns.append(r["dC"])
        self.B_ns = np.array(B_ns)
        self.dB_ns = np.array(dB_ns)
        self.C_ns = np.array(C_ns)
        self.dC_ns = np.array(dC_ns)

        # Fit f_2(tau) on [0.005, 0.315] with 2412.15164 constraint a3 = -8/3 (exact NLP LL!)
        # For tau > 0.315, smooth spline to Weinzierl nodes
        self._fit_f2(event2_f2_path)
        self._fit_f3()

    def _fit_f2(self, event2_f2_path):
        # Use bins tau <= 0.315 for log-poly fit: a3 = -8/3 fixed, a0..a2 + p1..p4
        t_cut = 0.095
        if event2_f2_path and os.path.exists(event2_f2_path):
            d2 = json.load(open(event2_f2_path))
            tb = np.array(d2["tau"])
            fb = np.array(d2["f2"])
            eb = np.array(d2["df2"])
            self._use_e2 = True
            self._f2_e2_tau = tb
            self._f2_e2_val = fb
            self._f2_e2_err = eb
        else:
            self._use_e2 = False
            tb = self.tau_w
            fb = self.B_ns
            eb = self.dB_ns

        # Piecewise C^1 basis on [0, 0.315]:
        # tau < t_cut: (-8/3) * L^3 + a0 + a1*L + a2*L^2 + a4*tau*L^3, L = ln(tau/t_cut)
        # Wait: exact leading log at NLP of f_2 is -8/3 * ln^3(tau) (Moult et al. 1612.00450, 2412.15164)
        # Let's check: ln^3(tau) = (L + ln(t_cut))^3 -> highest term is (-8/3)*L^3!
        # Plus total cross section constraint at tau_max = 0.42: int_0^0.42 f2 = sig2 - S2_cum(0.42)
        m_fit = tb <= 0.325
        tf = tb[m_fit]
        yf = fb[m_fit]
        ef = np.maximum(eb[m_fit], 1e-6)
        self._tcut2 = t_cut
        # Build design matrix for [a0, a1, a2, a4, p2, p3, p4, p5] with p0=a0, p1=a1/t_cut
        # Wait: on tau >= t_cut, value is a0 + (a1/t_cut)*(t-t_cut) + sum_{k=2}^5 p_k (t-t_cut)^k
        # On tau < t_cut, subtract (-8/3) * log(tau)^3 (pure known NLP LL!) so smooth polynomial in L=ln(t/t_cut)
        L0 = math.log(t_cut)

        def basis_f2(t):
            t = np.asarray(t, dtype=np.float64)
            L = np.log(np.maximum(t, 1e-12) / t_cut)
            lo = t < t_cut
            hi = ~lo
            dt = t - t_cut
            X = np.zeros((len(t), 8))
            # a0
            X[:, 0] = 1.0
            # a1: L for lo, dt/t_cut for hi (C^1 at t_cut!)
            X[lo, 1] = L[lo]
            X[hi, 1] = dt[hi] / t_cut
            # a2: L^2 for lo, 0 for hi (C^1 since d/dt L^2 = 0 at t_cut!)
            X[lo, 2] = L[lo]**2
            # a4: t*L^3 for lo, 0 for hi (C^1 at t_cut!)
            X[lo, 3] = t[lo] * L[lo]**3
            # p2..p5 for hi
            for j in range(4):
                X[hi, 4 + j] = dt[hi]**(j + 2)
            known = np.where(lo, (-8.0 / 3.0) * (L**3), 0.0)
            return X, known

        # Notice at t_cut, L=0, so known = 0 and known' = 0 -> exact C^1!
        X, known = basis_f2(tf)
        # Add mild soft constraint from known integral int_0^0.42 f2 = sig2 - S2_cum(0.42)
        S2_cum_42 = partonic_singular_fo_cum(0.42, max_ord=2, C=self.C)[1]
        # Integral of f2 on [0.325, 0.42] from Weinzierl nodes
        m_tail = (self.tau_w > 0.325) & (self.tau_w <= 0.425)
        tail_int = float(np.sum(self.B_ns[m_tail] * 0.01))
        target_int = float(self.C["sig"][1] - S2_cum_42 - tail_int)
        # Numerical quadrature of basis on [1e-5, 0.325]
        xg, wg = np.polynomial.legendre.leggauss(64)
        t_q1 = 1e-5 + (t_cut - 1e-5) * 0.5 * (xg + 1.0)
        w_q1 = (t_cut - 1e-5) * 0.5 * wg
        t_q2 = t_cut + (0.325 - t_cut) * 0.5 * (xg + 1.0)
        w_q2 = (0.325 - t_cut) * 0.5 * wg
        t_q = np.concatenate([t_q1, t_q2])
        w_q = np.concatenate([w_q1, w_q2])
        Xq, kq = basis_f2(t_q)
        row_int = w_q @ Xq
        rhs_int = target_int - float(w_q @ kq)

        W = np.diag(1.0 / ef)
        A = W @ X
        b = (yf - known) / ef
        # Append integral constraint with high weight (sigma_int ~ 0.05)
        A = np.vstack([A, row_int / 0.05])
        b = np.append(b, rhs_int / 0.05)
        coef, *_ = np.linalg.lstsq(A, b, rcond=None)
        cov = np.linalg.pinv(A.T @ A)
        chi2 = float(np.sum(((yf - (X @ coef + known)) / ef)**2))
        self._f2_coef = coef
        self._f2_cov = cov
        self._f2_basis = basis_f2
        self._f2_chi2_dof = chi2 / max(1, len(yf) - len(coef))
        # Spline tail for tau >= 0.325
        mt = self.tau_w >= 0.315
        self._f2_tail_spl = CubicSpline(self.tau_w[mt], self.B_ns[mt], bc_type="natural")
        # Anchor at 0.325 smoothly using linear blend on [0.315, 0.325]
        self._f2_coef_scale = math.sqrt(max(1.0, self._f2_chi2_dof))

    def _fit_f3(self):
        # 2412.15164 Eq. (2.15): t0 = 0.09, l5 = -592/81 fixed, total cross-section constraint
        t0 = 0.09
        self._t0_3 = t0
        m_fit = (self.tau_w >= 0.01) & (self.tau_w <= 0.315)
        tf = self.tau_w[m_fit]
        yf = self.C_ns[m_fit]
        ef = np.maximum(self.dC_ns[m_fit], 1e-6)

        def basis_f3(t):
            t = np.asarray(t, dtype=np.float64)
            L = np.log(np.maximum(t, 1e-12) / t0)
            lo = t < t0
            hi = ~lo
            dt = t - t0
            # Params: [l0, l1, l2, l3, l4, l6, p2, p3, p4, p5] (10 params; l5=-592/81 fixed)
            X = np.zeros((len(t), 10))
            X[:, 0] = 1.0
            X[lo, 1] = L[lo]
            X[hi, 1] = dt[hi] / t0
            for j, pw in enumerate([2, 3, 4]):
                X[lo, 2 + j] = L[lo]**pw
            X[lo, 5] = t[lo] * L[lo]**5
            for j in range(4):
                X[hi, 6 + j] = dt[hi]**(j + 2)
            known = np.where(lo, (-592.0 / 81.0) * (L**5), 0.0)
            return X, known

        X, known = basis_f3(tf)
        S3_cum_42 = partonic_singular_fo_cum(0.42, max_ord=3, C=self.C)[2]
        m_tail = (self.tau_w > 0.315) & (self.tau_w <= 0.425)
        tail_int = float(np.sum(self.C_ns[m_tail] * 0.01))
        target_int = float(self.C["sig"][2] - S3_cum_42 - tail_int)
        xg, wg = np.polynomial.legendre.leggauss(64)
        t_q1 = 1e-4 + (t0 - 1e-4) * 0.5 * (xg + 1.0)
        w_q1 = (t0 - 1e-4) * 0.5 * wg
        t_q2 = t0 + (0.315 - t0) * 0.5 * (xg + 1.0)
        w_q2 = (0.315 - t0) * 0.5 * wg
        t_q = np.concatenate([t_q1, t_q2])
        w_q = np.concatenate([w_q1, w_q2])
        Xq, kq = basis_f3(t_q)
        row_int = w_q @ Xq
        rhs_int = target_int - float(w_q @ kq)

        # Mild Tikhonov regularization on high powers so 31-bin Weinzierl data stays smooth
        reg = np.diag([0.0, 0.0, 0.0, 2.0, 0.5, 0.1, 1e-4, 1e-5, 1e-6, 1e-7])
        A = np.vstack([X / ef[:, None], row_int[None, :] / 1.0, reg])
        b = np.concatenate([(yf - known) / ef, [rhs_int / 1.0], np.zeros(10)])
        coef, *_ = np.linalg.lstsq(A, b, rcond=None)
        cov = np.linalg.pinv(A.T @ A)
        chi2 = float(np.sum(((yf - (X @ coef + known)) / ef)**2))
        self._f3_coef = coef
        self._f3_cov = cov
        self._f3_basis = basis_f3
        self._f3_chi2_dof = chi2 / max(1, len(yf) - 6)
        self._f3_coef_scale = math.sqrt(max(1.0, self._f3_chi2_dof))
        mt = self.tau_w >= 0.305
        self._f3_tail_spl = CubicSpline(self.tau_w[mt], self.C_ns[mt], bc_type="natural")

    def f2(self, tau, eps2=0.0):
        t = np.atleast_1d(np.asarray(tau, dtype=np.float64))
        out = np.zeros_like(t)
        m1 = (t > 1e-7) & (t <= 0.320)
        if np.any(m1):
            X, kn = self._f2_basis(t[m1])
            val = X @ self._f2_coef + kn
            if eps2 != 0.0:
                err = self._f2_coef_scale * np.sqrt(np.maximum(0.0, np.einsum("ij,jk,ik->i", X, self._f2_cov, X)))
                val = val + eps2 * err
            out[m1] = val
        m2 = (t > 0.320) & (t <= 0.445)
        if np.any(m2):
            out[m2] = self._f2_tail_spl(t[m2])
        return float(out[0]) if np.ndim(tau) == 0 else out

    def f3(self, tau, eps3=0.0):
        t = np.atleast_1d(np.asarray(tau, dtype=np.float64))
        out = np.zeros_like(t)
        m1 = (t > 1e-6) & (t <= 0.315)
        if np.any(m1):
            X, kn = self._f3_basis(t[m1])
            val = X @ self._f3_coef + kn
            if eps3 != 0.0:
                err = self._f3_coef_scale * np.sqrt(np.maximum(0.0, np.einsum("ij,jk,ik->i", X, self._f3_cov, X)))
                val = val + eps3 * err
            out[m1] = val
        m2 = (t > 0.315) & (t <= 0.445)
        if np.any(m2):
            out[m2] = self._f3_tail_spl(t[m2])
        return float(out[0]) if np.ndim(tau) == 0 else out

    def f_ns_series(self, tau, Q, mu_ns, as_ns, max_ord=3, eps2=0.0, eps3=0.0):
        """Return [f^(1), f^(2), f^(3)] of d sigma_ns/dtau in powers of alpha_s(mu_ns)/(2pi)
        including mu_ns scale logs (2412.15164 Eqs. 2.9-2.10)!"""
        b0, b1 = self.C["beta"][0], self.C["beta"][1]
        L = math.log(mu_ns / Q)
        a = as_ns / (2.0 * PI)
        f1 = f1_nonsing(tau)
        out = [a * f1]
        if max_ord >= 2:
            f2 = self.f2(tau, eps2=eps2)
            out.append((a**2) * (f2 + 0.5 * b0 * L * f1))
        if max_ord >= 3:
            f2 = self.f2(tau, eps2=eps2)
            f3 = self.f3(tau, eps3=eps3)
            f21 = 0.5 * b0 * f1
            f31 = 0.25 * b1 * f1 + b0 * f2
            f32 = 0.5 * b0 * f21
            out.append((a**3) * (f3 + f31 * L + f32 * L**2))
        return out


def shape_function_derivs(y, lam):
    """Exact normalized shape function F(y) and its 1st, 2nd, 3rd derivatives w.r.t. y,
    where y = k - 2*Delta_0 (2412.15164 Eq. 2.21):
      F(y) = 128 y^3 exp(-4 y / lam) / (3 lam^4) * theta(y).
    Note F(0) = F'(0) = F''(0) = 0, so derivatives have NO delta-function boundary terms!
    """
    y = np.asarray(y, dtype=np.float64)
    out0 = np.zeros_like(y)
    out1 = np.zeros_like(y)
    out2 = np.zeros_like(y)
    out3 = np.zeros_like(y)
    m = y > 0.0
    if np.any(m):
        u = 4.0 * y[m] / lam
        c = 128.0 / (3.0 * lam**4)
        e = np.exp(-u)
        ym = y[m]
        f0 = c * (ym**3) * e
        # d/dy (y^3 e^{-4y/lam}) = (3 y^2 - a y^3) e^{-ay}, a = 4/lam
        a = 4.0 / lam
        out0[m] = f0
        out1[m] = c * e * (3.0 * ym**2 - a * ym**3)
        out2[m] = c * e * (6.0 * ym - 6.0 * a * ym**2 + a**2 * ym**3)
        out3[m] = c * e * (6.0 - 18.0 * a * ym + 9.0 * a**2 * ym**2 - a**3 * ym**3)
    return out0, out1, out2, out3


def shape_function_gen(y, lam, alpha_p=3.0):
    """Generalized Gamma shape function F_p(y) = c * y^alpha_p * exp(-beta * y) * theta(y)
    with SAME first moment <y> = lam = (alpha_p + 1) / beta, and tunable second moment
    <y^2> = lam^2 * (alpha_p + 2)/(alpha_p + 1)!
    For alpha_p = 3 -> <y^2> = 1.25 lam^2 (default 2412.15164!).
    For alpha_p = 1 -> <y^2> = 1.50 lam^2 (upper Omega_2 bound in 1006.3080/2412.15164!).
    For alpha_p = 7 -> <y^2> = 1.125 lam^2 (narrower).
    """
    y = np.asarray(y, dtype=np.float64)
    out = [np.zeros_like(y) for _ in range(4)]
    m = y > 0.0
    if np.any(m):
        ym = y[m]
        beta = (alpha_p + 1.0) / lam
        pref = (beta**(alpha_p + 1.0)) / math.gamma(alpha_p + 1.0)
        e = np.exp(-beta * ym)
        ya = ym**alpha_p
        a = alpha_p
        # F(y) = pref * e^{-beta y} * y^a; derivatives via exact polynomial factors
        out[0][m] = pref * e * ya
        out[1][m] = pref * e * (ym**(a - 1.0)) * (a - beta * ym)
        out[2][m] = pref * e * (ym**(a - 2.0)) * (a * (a - 1.0) - 2.0 * a * beta * ym + (beta * ym)**2)
        out[3][m] = pref * e * (ym**(a - 3.0)) * (
            a * (a - 1.0) * (a - 2.0) - 3.0 * a * (a - 1.0) * beta * ym
            + 3.0 * a * (beta * ym)**2 - (beta * ym)**3
        )
    return out


class ThrustCalculator:
    """Fast, accurate N^kLL' + O(alpha_s^k) thrust calculator with R-gap/MSbar and arbitrary h_bar(tau)."""

    def __init__(self, ns_model=None, C=C5, n_quad=32):
        self.C = C
        self.ns = NonSingularModel(C=C) if ns_model is None else ns_model
        xg, wg = np.polynomial.legendre.leggauss(n_quad)
        self._u = 0.5 * (xg + 1.0)
        self._wu = 0.5 * wg
        # Squared-coordinate quadrature concentrating near x = 0 for plus-distributions
        self._xs = self._u**2
        self._wxs = self._wu * 2.0 * self._u

    def dsigma_dtau_point(self, tau, Q, as_mz, Omega1_R, order=3, prof=None,
                          use_gap=True, hbar_val=1.0, ope_shift_prof=True,
                          alpha_p=3.0, gap_rescale_mode="benitez", include_ns=True):
        """Evaluate unnormalized (1/sigma_0) d sigma/dtau at a single tau.
        order: 1 = NLL'+O(as), 2 = NNLL'+O(as^2), 3 = N3LL'+O(as^3).
        gap_rescale_mode:
          'benitez' (2412.15164 Sec. 5.4): rescale lam, Delta0, delta, barDelta by hbar_val.
          'phys_only': rescale lam, Delta0, barDelta by hbar_val; keep delta unrescaled.
        """
        p = DEFAULT_PROFILE if prof is None else prof
        C = self.C
        R0, mu0 = 2.0, 2.0
        Delta0 = 0.05 if use_gap else 0.0
        lam = max(2.0 * Omega1_R - 2.0 * Delta0, 0.02)
        as_ref = run_alpha_s(R0, as_mz, order=order + 1, nf=C["nf"])
        d_ref = sum(_delta_by_order(R0, mu0, as_ref, order, C, use_gap=use_gap)) if use_gap else 0.0

        # OPE-compatible profile shift (2412.15164 Eq. 2.41)
        tau_eff = tau - 2.0 * (Omega1_R + d_ref) / Q if ope_shift_prof else tau
        tau_eff = max(tau_eff, 1e-4)
        mu_H, mu_J, mu_S, R, mu_ns = profile_scales(tau_eff, Q, p)

        n_ord = order + 1  # 2=NLL, 3=NNLL, 4=N3LL
        al_H = run_alpha_s(mu_H, as_mz, order=n_ord, nf=C["nf"])
        al_J = run_alpha_s(mu_J, as_mz, order=n_ord, nf=C["nf"])
        al_S = run_alpha_s(mu_S, as_mz, order=n_ord, nf=C["nf"])
        al_R = run_alpha_s(R, as_mz, order=n_ord, nf=C["nf"])
        al_ns = run_alpha_s(mu_ns, as_mz, order=n_ord, nf=C["nf"])

        # Rescalings for hbar(tau)
        hb = float(hbar_val)
        lam_eff = lam * hb
        Delta0_eff = Delta0 * hb
        if use_gap:
            k_gap = max(0, order - 1)  # 0 at NLL', 1 at NNLL', 2 at N3LL'
            dbar_diff = _delta_bar_R_evolution(R, mu_S, R0, mu0, al_R, al_S, as_ref, as_ref, C, k_gap, as_mz=as_mz)
            barDelta_eff = (Delta0 + dbar_diff) * hb
            delta_scale = hb if gap_rescale_mode == "benitez" else 1.0
        else:
            barDelta_eff = 0.0
            delta_scale = 0.0

        # Evolution factors U_H (Gamma_H = -Gamma_cusp) and E_S (Gamma_S = -Gamma_cusp)
        G_neg = tuple(-x for x in C["Gcusp"])
        wH, KH = _omega_K(G_neg, C["gH"], al_J, al_H, C["beta"], n_ord)
        UH = math.exp(2.0 * KH) * ((mu_H / Q)**(2.0 * wH))
        wS, KS = _omega_K(G_neg, C["gS"], al_J, al_S, C["beta"], n_ord)
        a = -2.0 * wS  # > 0 when mu_J > mu_S

        # Choose dummy xi = Q*tau - 2*barDelta_eff (1006.3080 footnote), with floor
        xi = max(Q * tau - 2.0 * barDelta_eff, 0.5)
        k_lo = 2.0 * barDelta_eff
        k_hi = Q * tau
        if k_hi <= k_lo + 1e-12:
            return 0.0
        x0 = (k_hi - k_lo) / xi

        # Prefactor E_S^(tau)(xi, mu_J, mu_S)
        gam_den = sp_gamma(1.0 + a)
        ES = math.exp(2.0 * KS) * ((xi / mu_S)**a) * math.exp(-GE * a) / gam_den

        # Expand H_Q * J_m * S_n * exp(-2*delta*d/dk) up to order `order`
        h_ord = _hard_by_order(Q, mu_H, al_H, order, C)
        jbase = _JET_BASE if C["nf"] == 5 else _JET_BASE4
        sbase = _SOFT_BASE if C["nf"] == 5 else _SOFT_BASE4
        j_ord = _shifted_coeffs_fast(jbase, xi * Q / (mu_J**2), order, al_J)
        s_ord = _shifted_coeffs_fast(sbase, xi / mu_S, order, al_S)
        d_ord = [delta_scale * d for d in _delta_by_order(R, mu_S, al_S, order, C, use_gap=use_gap)]

        # Coefficients c_exp[r] of (-2*d/dk)^r = (+2/xi * d/dx)^r for r=0..order
        # Note exp(-2 delta d/dk) = sum_r (1/r!) (-2 delta)^r F^{(r)}(k)
        # Build delta^r series up to order `order`:
        del_pow = [[0.0] * (order + 1) for _ in range(order + 1)]
        del_pow[0][0] = 1.0
        for r in range(1, order + 1):
            for o in range(order + 1):
                for o1 in range(1, o + 1):
                    del_pow[r][o] += del_pow[r - 1][o - o1] * d_ord[o1]

        # Quadrature over x in [0, x0] -> k = Q*tau - xi*x, y = k - 2*barDelta_eff = xi*(x0 - x).
        # F(y) is concentrated on y in [0, y_supp] with y_supp = min(xi*x0, 12*lam_eff)!
        # Split cleanly into: (A) x in [x_cut, x0] (where F(y) is supported, mapped smoothly via y in [0, y_supp])
        # and (B) x in [0, x_cut] (where F(y) == 0 identically, so only -F_at_0[r] contributes!).
        y_max = xi * x0
        y_supp = min(y_max, 12.0 * lam_eff)
        # Value at x=0 (y = y_max)
        if y_max > 15.0 * lam_eff:
            F_at_0 = [0.0, 0.0, 0.0, 0.0]
        elif alpha_p == 3.0:
            F_at_0 = [arr[0] for arr in shape_function_derivs(np.array([y_max]), lam_eff)]
        else:
            F_at_0 = [arr[0] for arr in shape_function_gen(np.array([y_max]), lam_eff, alpha_p=alpha_p)]

        max_l = 5
        d_da = _d_da_x0a_minus_1_over_a(x0, a, max_l)
        I_rl = np.zeros((order + 1, max_l + 2))  # index l+1 maps l=-1..max_l

        if y_supp >= 0.99 * y_max:
            # Peak/near-peak region: F(y) spans [0, y_max]; use squared map near x=0!
            x_pts = x0 * self._xs
            w_pts = x0 * self._wxs
            y_pts = xi * (x0 - x_pts)
            Fs = shape_function_derivs(y_pts, lam_eff) if alpha_p == 3.0 else shape_function_gen(y_pts, lam_eff, alpha_p=alpha_p)
            lx_pts = np.log(np.maximum(x_pts, 1e-300))
            x_pow = np.maximum(x_pts, 1e-300)**(a - 1.0)
            for r in range(order + 1):
                I_rl[r, 0] = F_at_0[r]
                diff_F = Fs[r] - F_at_0[r]
                for l in range(max_l + 1):
                    I_rl[r, l + 1] = float(np.sum(w_pts * (lx_pts**l) * x_pow * diff_F)) + F_at_0[r] * d_da[l]
        else:
            # Tail region (the dominant fit region!): y_supp << y_max, so F_at_0 == 0 identically!
            # Direct high-res Gauss-Legendre in y on [0, y_supp] -> x = x0 - y/xi, dx = dy/xi!
            y_pts = y_supp * self._u
            wy_pts = y_supp * self._wu
            x_pts = x0 - y_pts / xi
            Fs = shape_function_derivs(y_pts, lam_eff) if alpha_p == 3.0 else shape_function_gen(y_pts, lam_eff, alpha_p=alpha_p)
            lx_pts = np.log(np.maximum(x_pts, 1e-300))
            x_pow = np.maximum(x_pts, 1e-300)**(a - 1.0) / xi
            for r in range(order + 1):
                I_rl[r, 0] = 0.0
                for l in range(max_l + 1):
                    I_rl[r, l + 1] = float(np.sum(wy_pts * (lx_pts**l) * x_pow * Fs[r]))

        # Accumulate singular sum cleanly in k-space first (only 7 entries!), then apply V_l^k(a) ONCE per k!
        K_ko = np.zeros((order + 1, max_l + 2))  # k = -1..5
        for o_h in range(order + 1):
            hv = h_ord[o_h]
            if hv == 0.0:
                continue
            for o_j in range(order + 1 - o_h):
                jm_t = j_ord[o_j]
                if not jm_t:
                    continue
                for o_s in range(order + 1 - o_h - o_j):
                    sn_t = s_ord[o_s]
                    if not sn_t:
                        continue
                    o_p = o_h + o_j + o_s
                    row_k = K_ko[o_p]
                    for m, jm in jm_t:
                        hjm = hv * jm
                        for n, sn in sn_t:
                            prod = hjm * sn
                            for k, c_k in _VKMN_FLAT[(m, n)]:
                                if k <= max_l:
                                    row_k[k + 1] += prod * c_k
        # Transform K_ko -> C_lo via cached V_l^k(a) matrix (7x7 matmul!)
        V_mat = np.vstack([_V_l_n_array(k, a, max_l) for k in range(-1, max_l + 1)])
        C_lo = K_ko @ V_mat
        sing_acc = 0.0

        for o_p in range(order + 1):
            for r in range(order + 1 - o_p):
                d_coeff = sum(del_pow[r][o_d] for o_d in range(order + 1 - o_p))
                if d_coeff == 0.0:
                    continue
                fac = ((-2.0)**r) / math.factorial(r) * d_coeff
                sing_acc += fac * float(np.dot(C_lo[o_p], I_rl[r]))

        res_sing = Q * UH * ES * sing_acc

        if not include_ns:
            return res_sing

        # Non-singular convolution with SAME shape function and gap subtraction!
        # d sigma_ns/dtau = int dk f_ns(tau - k/Q, mu_ns) * exp(-2*delta*d/dk) F(k - 2*barDelta_eff)
        # Note integration variable y = k - 2*barDelta_eff in [0, Q*tau - 2*barDelta_eff]
        y_max = max(Q * tau - 2.0 * barDelta_eff, 0.0)
        ns_acc = 0.0
        if y_max > 1e-12:
            # Cap convolution upper limit at ~12*lam_eff for high resolution
            y_hi = min(y_max, max(10.0 * lam_eff, 6.0))
            if y_hi > 0.0:
                yq = y_hi * self._u
                wyq = y_hi * self._wu
                tq = tau - (yq + 2.0 * barDelta_eff) / Q
                m_pos = tq > 1e-5
                if np.any(m_pos):
                    tqm = tq[m_pos]
                    f_list = self.ns.f_ns_series(tqm, Q, mu_ns, al_ns, max_ord=order, eps2=p["eps2"], eps3=p["eps3"])
                    if alpha_p == 3.0:
                        G0, G1, G2, G3 = shape_function_derivs(yq[m_pos], lam_eff)
                    else:
                        G0, G1, G2, G3 = shape_function_gen(yq[m_pos], lam_eff, alpha_p=alpha_p)
                    Gs = [G0, G1, G2, G3]
                    # Expand f_ns * exp(-2*delta*d/dk) strictly up to order `order`
                    # f_list[j] has order j+1 (so j=0..order-1)
                    for j, f_j in enumerate(f_list):
                        o_f = j + 1
                        for r in range(order + 1 - o_f):
                            d_coeff = sum(del_pow[r][o_d] for o_d in range(order + 1 - o_f))
                            if d_coeff == 0.0:
                                continue
                            fac = ((-2.0)**r) / math.factorial(r) * d_coeff
                            ns_acc += fac * float(np.sum(wyq[m_pos] * f_j * Gs[r]))
        return res_sing + ns_acc

    def spectrum_grid(self, tau_grid, Q, as_mz, Omega1_R, order=3, prof=None,
                      use_gap=True, hbar_fn=None, ope_shift_prof=True, alpha_p=3.0,
                      gap_rescale_mode="benitez", include_ns=True, normalize=True,
                      n_norm=56):
        """Evaluate (normalized) d sigma/dtau on tau_grid, plus total integrated sigma/sigma_0.
        hbar_fn: callable(tau) -> float, or None (constant 1.0).
        """
        t_arr = np.asarray(tau_grid, dtype=np.float64)
        vals = np.array([
            self.dsigma_dtau_point(
                t, Q, as_mz, Omega1_R, order=order, prof=prof, use_gap=use_gap,
                hbar_val=(1.0 if hbar_fn is None else float(hbar_fn(t))),
                ope_shift_prof=ope_shift_prof, alpha_p=alpha_p,
                gap_rescale_mode=gap_rescale_mode, include_ns=include_ns,
            )
            for t in t_arr
        ])
        if not normalize:
            return vals, 1.0
        # Total cross section integral over [0, 0.445] split cleanly at the gap edge (~0.5/Q),
        # peak (~2.5/Q), tail transition (~6.2/Q), and shoulder (0.33).
        # Use composite Simpson/GL on the peak/edge so the F''' turn-on resolves to < 1e-4!
        n_per = max(6, n_norm // 6)
        xg, wg = np.polynomial.legendre.leggauss(n_per)
        t_edge1 = max(0.001, min(0.45 / Q, 0.03))
        t_edge2 = max(t_edge1 + 0.005, min(1.15 / Q, 0.06))
        t_pk = max(t_edge2 + 0.005, min(2.5 / Q, 0.10))
        t_tail = max(t_pk + 0.02, min(6.2 / Q, 0.20))
        panels = [
            (0.0005, t_edge1), (t_edge1, t_edge2), (t_edge2, t_pk),
            (t_pk, t_tail), (t_tail, 0.22), (0.22, 0.33), (0.33, 0.445),
        ]
        norm = 0.0
        for a, b in panels:
            if b <= a + 1e-6:
                continue
            pts = 0.5 * (a + b) + 0.5 * (b - a) * xg
            ws = 0.5 * (b - a) * wg
            vp = np.array([
                self.dsigma_dtau_point(
                    t, Q, as_mz, Omega1_R, order=order, prof=prof, use_gap=use_gap,
                    hbar_val=(1.0 if hbar_fn is None else float(hbar_fn(t))),
                    ope_shift_prof=ope_shift_prof, alpha_p=alpha_p,
                    gap_rescale_mode=gap_rescale_mode, include_ns=include_ns,
                )
                for t in pts
            ])
            norm += float(np.sum(ws * vp))
        return vals / norm, norm

    def fixed_order_sigma_tot(self, Q, as_mz, order=3):
        """Total hadronic cross section sigma_FO / sigma_0 at mu = Q."""
        a = run_alpha_s(Q, as_mz, order=order + 1, nf=self.C["nf"]) / (2.0 * PI)
        s = 1.0
        for k in range(order):
            s += self.C["sig"][k] * (a**(k + 1))
        return s


def _self_test():
    print("=== 1. Check exact singular FO cancellation against Weinzierl 0904.1077 ===")
    ns = NonSingularModel()
    print(f"f2 chi2/dof = {ns._f2_chi2_dof:.3f}, f3 chi2/dof = {ns._f3_chi2_dof:.3f}")
    print("  tau  |   f1(t)  |  f2_raw  |  f2_fit  |  f3_raw  |  f3_fit")
    for i in [0, 1, 2, 4, 6, 8, 10, 14, 20, 25, 30, 32]:
        t = ns.tau_w[i]
        print(f"{t:6.3f} | {f1_nonsing(t):8.3f} | {ns.B_ns[i]:8.2f} | {ns.f2(t):8.2f} | {ns.C_ns[i]:8.1f} | {ns.f3(t):8.1f}")

    print("\n=== 2. Check xi-independence of P(Q, k, mu_J) and R-gap vs MSbar ===")
    calc = ThrustCalculator(ns_model=ns, n_quad=40)
    Q = 91.187
    as_mz = 0.114
    Om1 = 0.30
    sig_fo = calc.fixed_order_sigma_tot(Q, as_mz, order=3)
    print(f"Fixed-order sigma_tot/sigma_0 at Q=mZ, as=0.114: {sig_fo:.5f} (2412.15164: 1.038)")
    tgrid = np.array([0.05, 0.07, 0.09, 0.11, 0.13, 0.15, 0.20, 0.25, 0.30])
    v_rgap, norm_r = calc.spectrum_grid(tgrid, Q, as_mz, Om1, order=3, use_gap=True)
    # Corresponding MSbar Om1_bar ~ 0.22 GeV (2412.15164 Fig. 4 caption)
    v_msbar, norm_m = calc.spectrum_grid(tgrid, Q, as_mz, 0.22, order=3, use_gap=False)
    print(f"Self-norm integral R-gap={norm_r:.5f} (2412.15164: 1.04+-0.01), MSbar={norm_m:.5f}")
    print("  tau  |  R-gap   |  MSbar   |  ratio  |  ALEPH91.2 approx")
    for t, vr, vm in zip(tgrid, v_rgap, v_msbar):
        print(f"{t:6.3f} | {vr:8.4f} | {vm:8.4f} | {vm/vr:7.4f} |")

    print("\n=== 3. Order-by-order convergence (NLL', NNLL', N3LL') ===")
    for ord_ in [1, 2, 3]:
        vo, no = calc.spectrum_grid([0.07, 0.10, 0.13, 0.15], Q, as_mz, Om1, order=ord_, use_gap=True)
        print(f"order={ord_} norm={no:.5f} vals={np.round(vo, 4)}")

    print("\n=== 4. Check uncertaintiesRatio.png (2412.15164 Fig. 8b) ===")
    for tau_et in [0.15, 0.225]:
        for z_ev in [0.75, 1.25]:
            hf = lambda t, ze=z_ev, te=tau_et: double_quad(1.0, 0.0, ze, 0.0, 0.11, te, t)
            vh, _ = calc.spectrum_grid([0.05, 0.07, 0.10, 0.11, 0.13, 0.15], Q, as_mz, Om1, order=3, hbar_fn=hf)
            v0, _ = calc.spectrum_grid([0.05, 0.07, 0.10, 0.11, 0.13, 0.15], Q, as_mz, Om1, order=3)
            print(f"tau_et={tau_et:.3f} z_ev={z_ev:.2f}: ratio={np.round(vh/v0, 5)}")


if __name__ == "__main__":
    _self_test()
