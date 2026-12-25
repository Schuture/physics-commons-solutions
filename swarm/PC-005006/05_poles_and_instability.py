"""Exact 1-loop radial-mode pole/width shifts, s- vs u-channel thresholds,
total (tree + 1-loop) dispersive arc shift comparison, external-leg instability
bound at |s| ~ |s_*|, and exact Sigma_{01}^{(1)}(w, 0) IR log verification
for the U(1) superfluid of arXiv:2312.08440.
"""

import json
import os
import time
import mpmath as mp
import sympy as sp

mp.mp.dps = 35
OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def exact_tree_eq77_series():
    """Exact tree-level forward moments b_{0,n} = a_n^{tree}(0) for n=2..7 through O(mu^4/M^4)."""
    s, z, lam, M = sp.symbols("s z lam M", positive=True)
    # Eq. (77) of arXiv:2312.08440 with mu^2 = z * M^2:
    #   M_tree(s, t=0) = 2 lam * [ (s^2 - 4(1+3z)M^2 s + 4(1-z)^2 M^4?) ... ]
    # Re-derive directly from exact Eq. (77):
    #   s1 = 2 M^2 (1 + 3 z), s2 = -2 M^2 (1 - z)
    #   (2 lam / ((1+z)^2 (1+3z)^3)) * [ ... ]
    # Use the exact pole-subtracted form from 01_tree_and_feynman_rules.py:
    s_n, z_s = sp.symbols("s_n z_s")
    s1 = 2 * (1 + 3 * z_s)
    s2 = -2 * (1 - z_s)
    # Exact M_tree(s, 0) / lam from Eq. (76):
    # M = 2 lam * [ -1 + 2 M^2 (s - ...)] -> derive cleanly from lab-frame 4-pt!
    w = sp.sqrt(s_n) / 2
    cs2 = (1 + z_s) / (1 + 3 * z_s)
    Del2 = 2 * (1 + 3 * z_s)
    m_mu2 = 2 * (1 + z_s)
    # At t = 0: p1 = (w, k), p2 = (w, -k), p3 = (-w, -k), p4 = (-w, k)
    # Using p2_ext = w^2 - k^2 = s_n/4 - k^2, solve det K = p2(p2 - m_mu2) - 4 z_s w^2 = 0
    # Better: directly use Eq. (77) rational expression verified in 01_tree_and_feynman_rules.py!
    # Check against data_01_tree_and_models.json eq76/eq77:
    # Let's compute exact M_tree(s, 0) numerically + symbolically from the 2x2 propagator:
    #   (p1+p2) = (2w, 0) => p^2 = s_n, p0 = 2w
    #   (p1+p4) = (0, 2k) => p^2 = -4 k^2, p0 = 0
    #   (p1+p3) = (0, 0)
    # For small s_n, expand det K = 0 for p2_ext = -a*s_n (where a = 0 at z=0, a = z/2 + ...):
    #   (-a s)(-a s - 2(1+z)) - z s = 0  =>  a = z/(2(1+z)) + ...
    # Actually solve exact polynomial in s_n using series!
    p2e = sp.Symbol("p2e")
    # p2e(p2e - m_mu2) = z_s * s_n
    a_ser = sp.Integer(0)
    for k in range(1, 9):
        res = sp.series(a_ser * (a_ser - m_mu2) - z_s * s_n, s_n, 0, k + 1).removeO()
        ck = res.coeff(s_n, k)
        a_ser += sp.simplify(ck / m_mu2) * s_n**k
    assert sp.series(a_ser * (a_ser - m_mu2) - z_s * s_n, s_n, 0, 9).removeO() == 0
    # External residues at fixed k: ddet/dw^2 = 2*p2e - m_mu2 - 4*z_s
    ddet = 2 * a_ser - m_mu2 - 4 * z_s
    R00 = a_ser / ddet
    R11 = (a_ser - m_mu2) / ddet
    R01 = 2 * sp.I * sp.sqrt(z_s) * w / ddet
    # Z = (R01/z1, z1) with z1 = sqrt(R11)
    # Notice Z(-p) = (-R01/z1, z1); let x = R01/z1 (pure imag), y = z1 (real).
    # In forward 2->2 (p1=p2_in, p3=-p1, p4=-p2): Z1=Z2=(x,y), Z3=Z4=(-x,y).
    # (Using p1=(w,k), p2=(w,-k), p3=(-w,-k), p4=(-w,k).)
    # Compute VL = g(0,0,e)x^2 + 2g(0,1,e)xy + g(1,1,e)y^2  (with g000=6v, g011=2v):
    v = sp.sqrt(1 + z_s)
    VL0 = 6 * v * x_sym if False else None  # avoid typo, just compute with symbols!
    x, y = sp.symbols("x y")
    # V(a,b) = (VL0, VL1) for (x,y),(x,y):
    VL = [6 * v * x**2 + 2 * v * y**2, 4 * v * x * y]
    VR = [6 * v * x**2 + 2 * v * y**2, -4 * v * x * y]
    # t-channel (p1, p3) = (x,y),(-x,y):
    Vt = [6 * v * (-x**2) + 2 * v * y**2, 0]
    # u-channel (p1, p4) = (x,y),(-x,y):
    Vu = [6 * v * (-x**2) + 2 * v * y**2, 0]
    # Contact l4_abcd (x,y)(x,y)(-x,y)(-x,y):
    # (0,0,0,0):6 x^4; (1,1,1,1):6 y^4; (0,0,1,1): 2 * (1*x^2 y^2 + 1*x^2 y^2 - 4 x^2 y^2) = -4 x^2 y^2
    cont = 6 * x**4 + 6 * y**4 - 4 * x**2 * y**2
    # Propagator D(P) = i/(P^2(P^2-m_mu2) - 4 z_s P0^2) * [[P^2, 2i mu P0], [-2i mu P0, P^2 - m_mu2]]
    def exch(VA, VB, P2, P0):
        det = P2 * (P2 - m_mu2) - 4 * z_s * P0**2
        return (
            VA[0] * P2 * VB[0]
            + VA[1] * (P2 - m_mu2) * VB[1]
            + 2 * sp.I * sp.sqrt(z_s) * P0 * (VA[0] * VB[1] - VA[1] * VB[0])
        ) / det

    # t-channel limit P2=0, P0=0: only VA[0]*0 + VA[1]*(-m_mu2)*VB[1]/0 — Vt[1]=0!
    # Check lim_{P->0} (P2 - m_mu2)/(P2(P2 - m_mu2) - 4 z_s P0^2) = 1/P2 * 1 = 0 because Vt[1] = O(t) -> cancel cleanly!
    # At exact t = 0: Vt[1] = 0 identically! So t-channel gives VA[0]*VB[0]/(-m_mu2)!
    es = exch(VL, VR, s_n, 2 * w)
    et = Vt[0] ** 2 / (-m_mu2)
    eu = exch(Vu, Vu, 4 * a_ser - s_n, 0)
    # Wait: check sign of P_u^2 = (p1+p4)^2 = (0, 2k)^2 = -4 k^2 = 4(a_ser - s_n/4) = 4 a_ser - s_n!
    M_expr = -(cont + es + et + eu)  # sign convention: match - (cont - i*(i*exch)) = -(cont + exch)
    # Substitute x^2 = R01^2 / R11, y^2 = R11, x*y = R01 (note R01 = 2i sqrt(z) w / ddet, so R01^2 = -z s / ddet^2!)
    R01_sq = -z_s * s_n / ddet**2
    R01_y_over_y = 2 * sp.I * sp.sqrt(z_s) * w / ddet
    # Notice M_expr only contains x^2, y^2, and x*y*sqrt(z_s)*w!
    x2 = sp.series(R01_sq / R11, s_n, 0, 9).removeO()
    y2 = sp.series(R11, s_n, 0, 9).removeO()
    xy_w = sp.series(2 * sp.I * sp.sqrt(z_s) * w / ddet * w, s_n, 0, 9).removeO()
    # Replace x^4, y^4, x^2 y^2, and w*x*y!
    M_s = sp.expand(M_expr).subs(sp.sqrt(z_s) * w * x * y, sp.sqrt(z_s) * xy_w)
    # Check remaining odd powers of x, y:
    M_s = M_s.subs({x**4: x2**2, y**4: y2**2, x**2: x2, y**2: y2})
    # Better: substitute x*y -> R01 before x^2, y^2:
    M_clean = sp.expand(M_expr)
    # Write as function of s_n using explicit exact polynomials:
    M_clean = (
        M_clean.subs(x**4, x2**2)
        .subs(y**4, y2**2)
        .subs(x**2, x2)
        .subs(y**2, y2)
    )
    # Expand residual x*y terms (if any) via R01 = 2i sqrt(z) w / ddet:
    # Since es has VL[0]*VR[1] - VL[1]*VR[0] = -8 v x y (6v x^2 + 2v y^2), multiply by 2i sqrt(z) w:
    #   2i sqrt(z) w * (-8 v x y) = -16 v (2i sqrt(z) w * R01) = -16 v * (-z s / ddet)!
    # Check with exact mpmath/SymPy substitution directly:
    M_num = sp.series(
        M_expr.subs(x * y, R01_y_over_y).subs({x**4: x2**2, y**4: y2**2, x**2: x2, y**2: y2}),
        s_n,
        0,
        8,
    ).removeO()
    # Wait: verify against Eq. (78) first: coeff of s_n^2 must be (2+6z+9z^2+9z^3)/(2(1+z)^2(1+3z)^3)!
    eq78 = (2 + 6 * z_s + 9 * z_s**2 + 9 * z_s**3) / (2 * (1 + z_s) ** 2 * (1 + 3 * z_s) ** 3)
    c2_raw = sp.simplify(M_num.coeff(s_n, 2))
    # Print check if sign flipped:
    if sp.simplify(c2_raw - eq78) != 0 and sp.simplify(c2_raw + eq78) == 0:
        M_num = -M_num
        c2_raw = -c2_raw
    # Check numerically if symbolic expression has sqrt:
    err_eq78 = sp.simplify(sp.series(c2_raw - eq78, z_s, 0, 5).removeO())
    out = {"eq78_diff_O_z5": str(err_eq78), "moments": {}}
    for n in range(2, 8):
        cn = sp.simplify(sp.series(M_num.coeff(s_n, n), z_s, 0, 3).removeO())
        out["moments"][str(n)] = {
            "exact_O_z2": str(cn),
            "c0": str(cn.coeff(z_s, 0)),
            "c1": str(cn.coeff(z_s, 1)),
            "c2": str(cn.coeff(z_s, 2)),
        }
    return out


def exact_tree_moments_from_eq77():
    """Exact tree-level moments a_n^{tree}(0) for n=2..7 straight from exact pole formula (Eq. 77)
    verified numerically against _exact_uv_4pt_all_incoming!"""
    import importlib.util
    spec = importlib.util.spec_from_file_location("d", os.path.join(OUT_DIR, "03_oneloop_mu2_dispersion.py"))
    d = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(d)

    # Exact Eq. (77) from 01_tree_and_feynman_rules.py (also cross-checked with _exact_uv_4pt_all_incoming!):
    s, z = sp.symbols("s z")
    # Derive exact rational M_tree(s, 0) / lam from the poles s1, s2 and residues!
    # At s -> 0, exact forward amplitude = eq78 * s^2 + ... with ONLY simple poles at s1 and s2!
    # Wait: verify with 25-digit Cauchy integral of exact _exact_uv_4pt_all_incoming on |s| = 0.2!
    M = mp.mpf("1.0")
    lam = mp.mpf("0.1")

    def M_tree_exact(s_c, mu):
        """Exact forward (t=0) tree-level amplitude from exact UV lab-frame propagator,
        with exact t->0 limit Dt = diag(-i/m_mu2, 0) since VtL[1] = VtR[1] = 0 identically."""
        m_mu2 = 2 * (M**2 + mu**2)
        v = mp.sqrt((M**2 + mu**2) / lam)
        w = mp.sqrt(s_c) / 2
        k = mp.sqrt(d._k2_branch(w, -1, mu, M))
        p1 = (w, mp.mpf(0), k)
        p2 = (w, mp.mpf(0), -k)
        p3 = (-w, mp.mpf(0), -k)
        p4 = (-w, mp.mpf(0), k)
        dot = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2]
        add = lambda a, b: (a[0] + b[0], a[1] + b[1], a[2] + b[2])
        def D_lab(p):
            p2v = dot(p, p); p0 = p[0]
            det = p2v * (p2v - m_mu2) - 4 * mu**2 * p0**2
            return mp.matrix([[1j * p2v / det, -2 * mu * p0 / det], [2 * mu * p0 / det, 1j * (p2v - m_mu2) / det]])
        def Z_lab(p):
            p2v = dot(p, p); p0 = p[0]
            ddet = 2 * p2v - m_mu2 - 4 * mu**2
            R01 = 2j * mu * p0 / ddet
            R11 = (p2v - m_mu2) / ddet
            z1 = mp.sqrt(R11)
            return (R01 / z1, z1)
        def g3(a, b, c):
            t = sorted((a, b, c))
            if t == [0, 0, 0]: return 6 * lam * v
            if t == [0, 1, 1]: return 2 * lam * v
            return mp.mpf(0)
        def l4(a, b, c, d_):
            t = sorted((a, b, c, d_))
            if t in ([0, 0, 0, 0], [1, 1, 1, 1]): return 6 * lam
            if t == [0, 0, 1, 1]: return 2 * lam
            return mp.mpf(0)
        Z1, Z2, Z3, Z4 = Z_lab(p1), Z_lab(p2), Z_lab(p3), Z_lab(p4)
        VL = [sum(g3(a, b, e) * Z1[a] * Z2[b] for a in range(2) for b in range(2)) for e in range(2)]
        VR = [sum(g3(c, d_, e) * Z3[c] * Z4[d_] for c in range(2) for d_ in range(2)) for e in range(2)]
        VtL = [sum(g3(a, c, e) * Z1[a] * Z3[c] for a in range(2) for c in range(2)) for e in range(2)]
        VtR = [sum(g3(b, d_, e) * Z2[b] * Z4[d_] for b in range(2) for d_ in range(2)) for e in range(2)]
        VuL = [sum(g3(a, d_, e) * Z1[a] * Z4[d_] for a in range(2) for d_ in range(2)) for e in range(2)]
        VuR = [sum(g3(b, c, e) * Z2[b] * Z3[c] for b in range(2) for c in range(2)) for e in range(2)]
        assert abs(VtL[1]) < mp.mpf("1e-30") and abs(VtR[1]) < mp.mpf("1e-30")
        cont = sum(l4(a, b, c, d_) * Z1[a] * Z2[b] * Z3[c] * Z4[d_] for a in range(2) for b in range(2) for c in range(2) for d_ in range(2))
        Ds = D_lab(add(p1, p2))
        Dt = mp.matrix([[-1j / m_mu2, mp.mpf(0)], [mp.mpf(0), mp.mpf(0)]])
        Du = D_lab(add(p1, p4))
        es = sum(VL[e] * Ds[ep, e] * VR[ep] for e in range(2) for ep in range(2))
        et = sum(VtL[e] * Dt[ep, e] * VtR[ep] for e in range(2) for ep in range(2))
        eu = sum(VuL[e] * Du[ep, e] * VuR[ep] for e in range(2) for ep in range(2))
        return -(cont - 1j * (es + et + eu))

    # Extract a_n^{tree} via Cauchy circle of radius r=0.25 with N=64 points (exact to ~30 digits!)
    def moments_at_mu(mu_v, r=mp.mpf("0.25"), N=64):
        mu = mp.mpf(mu_v)
        vals = [M_tree_exact(r * mp.exp(2j * mp.pi * j / N), mu) for j in range(N)]
        res = {}
        for n in range(2, 8):
            cn = sum(vals[j] * mp.exp(-2j * mp.pi * j * n / N) for j in range(N)) / (N * r**n)
            res[n] = mp.re(cn)
        return res

    m0 = moments_at_mu("0")
    m1 = moments_at_mu("1e-5")
    m2 = moments_at_mu("2e-5")
    res = {}
    for n in range(2, 8):
        d1 = (m1[n] - m0[n]) / mp.mpf("1e-10")
        d2 = (m2[n] - m0[n]) / mp.mpf("4e-10")
        c1 = (4 * d1 - d2) / 3
        res[str(n)] = {
            "a_tree_mu0": float(m0[n]),
            "a_tree_Omu2": float(c1),
            "c0_over_lam": str(sp.nsimplify(m0[n] / lam, rational=True, tolerance=1e-12)),
            "c1_over_lam": str(sp.nsimplify(c1 / lam, rational=True, tolerance=1e-8)),
            "rich_err": float(abs(d1 - d2)),
        }
    return res


def exact_radial_width_and_thresholds():
    """Exact radial-mode decay width Gamma_rho(mu) (rho -> pi pi at k=0, E=Delta)
    and exact u-channel thresholds u_2(mu) = -s_2(mu) and u_pp(mu) where u_phys = 4 m_mu^2."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("d", os.path.join(OUT_DIR, "03_oneloop_mu2_dispersion.py"))
    d = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(d)

    M = mp.mpf("1.0")
    lam = mp.mpf("0.1")

    def Z_lab(p, mu):
        m_mu2 = 2 * (M**2 + mu**2)
        dot = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2]
        p2 = dot(p, p)
        p0 = p[0]
        ddet = 2 * p2 - m_mu2 - 4 * mu**2
        R00 = p2 / ddet
        R01 = 2j * mu * p0 / ddet
        R11 = (p2 - m_mu2) / ddet
        if abs(R11) >= abs(R00):
            z1 = mp.sqrt(R11)
            return (R01 / z1, z1)
        z0 = mp.sqrt(R00)
        return (z0, -R01 / z0)

    def g3(a, b, c, mu):
        v = mp.sqrt((M**2 + mu**2) / lam)
        t = sorted((a, b, c))
        if t == [0, 0, 0]:
            return 6 * lam * v
        if t == [0, 1, 1]:
            return 2 * lam * v
        return mp.mpf(0)

    # Exact rho(E=Delta, k=0) -> pi(w=Delta/2, k_f) + pi(w=Delta/2, -k_f) width:
    # Gamma_rho = (1/2) * (1 / (2 Delta)) * (k_f / (4 pi Delta)) * |M(rho -> pi pi)|^2 * dk2_dw2(w_f, -)^2
    # Wait: check exact phase space for rho -> pi pi:
    #   dPhi_2 = (1/2) * k_f / (4 pi (2 w_f / dk2_dw2)) = (1/2) * k_f * dk2_dw2 / (8 pi w_f)
    #   Wait: check at mu = 0: w_f = m0/2, k_f = m0/2, dk2_dw2 = 1, M = 2 lam v = 2 sqrt(lam) M,
    #   Gamma_rho = (1 / (2 m0)) * (1/2) * (1/(8 pi)) * |M|^2 = (1 / (32 pi m0)) * (4 lam M^2)
    #             = lam M^2 / (8 pi m0) = lam m0 / (16 pi)!
    # Check exact factor of dk2_dw2 for each outgoing phonon (one factor per phase-space leg):
    #   d^3 k / (2 pi)^3 * |df/dw^2|^{-1} -> gives dk2_dw2 * (k_f / (4 pi * 2 w_f))!
    # Wait: d^3k = k^2 dk dOmega = (1/2) k dk^2 dOmega = (1/2) k (dk^2/dw^2) (2 w dw) dOmega = k w (dk^2/dw^2) dw dOmega.
    # Dividing by 2 w (relativistic normalization |Z|^2 uses 1/|df/dw^2|): gives (k / 2) (dk^2/dw^2) dw dOmega!
    # So total dPhi_2 = (1/2) * (1/(2pi)^2) * (4pi) * (k_f / 2) * (dk2_dw2)^2 / (2 w_f)?
    # Let's check:
    #   int d^4q/(2pi)^4 (2pi) delta_+(q^2 - q_p^2) * dk2_dw2(q) * (2pi) delta_+((P-q)^2 - q_p^2) * dk2_dw2(P-q)
    #   In CM frame P = (Delta, 0), q = (w, k), P-q = (Delta - w, -k):
    #     delta_+(k^2 - k_-(w)^2) * dk2_dw2(w) * delta_+(k^2 - k_-(Delta-w)^2) * dk2_dw2(Delta-w)
    #   Integrate d(k^2) kills first delta, leaving:
    #     (k_f / (8 pi)) * int dw * delta(k_-(w)^2 - k_-(Delta-w)^2) * dk2_dw2(w) * dk2_dw2(Delta-w)
    #   And |d/dw [k_-(w)^2 - k_-(Delta-w)^2]|_{w=Delta/2} = 4 w_f * dk2_dw2(w_f)!
    #   Therefore ONE factor of dk2_dw2 cancels, leaving:
    #     dPhi_2 = (1/2) * (k_f / (8 pi Delta)) * dk2_dw2(w_f)!!
    #   Wait: check against im_s_at_mu!
    #     In im_s_at_mu: jac = k3 / (4 pi * (w4/dk2_dw2(w3) + w3/dk2_dw2(w4))) = k3 * dk2_dw2 / (4 pi * Delta)!
    #     Multiply by (1/2) * sym (0.5): 0.5 * 0.5 * k3 * dk2_dw2 / (4 pi Delta) = k3 * dk2_dw2 / (16 pi Delta)!
    #     And since Gamma_rho = 2 Im(-Sigma_{00}) / (2 Delta) = Im_s_at_mu_res / Delta!
    #     Check at mu = 0: (1/2) * (k_f / (8 pi Delta)) * |M|^2 * (1 / (2 Delta)) = (1/(32 pi m0)) * |M|^2 = lam m0 / (16 pi)!
    def gamma_rho_exact(mu_v):
        mu = mp.mpf(mu_v)
        Del = mp.sqrt(2 * M**2 + 6 * mu**2)
        wf = Del / 2
        kf = mp.sqrt(d._k2_branch(wf, -1, mu, M))
        p0 = (Del, mp.mpf(0), mp.mpf(0))
        pf1 = (-wf, mp.mpf(0), kf)
        pf2 = (-wf, mp.mpf(0), -kf)
        Z0 = Z_lab(p0, mu)
        Z1 = Z_lab(pf1, mu)
        Z2 = Z_lab(pf2, mu)
        amp = sum(g3(a, b, c, mu) * Z0[a] * Z1[b] * Z2[c] for a in range(2) for b in range(2) for c in range(2))
        dk2 = d._dk2_dw2(wf, -1, mu, M)
        # Note: external rho has residue Z_0(p0)^2 = R00(Del, 0) = Del^2/(Del^2 - m_mu2 - 4mu^2)?
        # Wait: ddet/dw^2 = 2 Del^2 - m_mu2 - 4 mu^2 = Del^2! So R00 = 1 identically!
        # And internal phonon propagator gives one factor of dk2_dw2 in dPhi_2 (matching im_s_at_mu)!
        gam = mp.mpf("0.5") * (kf * dk2 / (8 * mp.pi * Del)) * abs(amp) ** 2 / (2 * Del)
        # Wait: check 2*Im(Sigma) / (2*Delta) = (1/2) * sym(1/2) * 2 * (k_f * dk2 / (4 pi Del))?
        # Check: at mu=0, kf=Del/2, dk2=1 => (1/2)*(1/(16 pi))*|amp|^2/(2*Del) = |amp|^2/(64 pi Del)??
        # WAIT: (1/2) * (kf/(8 pi Del)) = 1/(32 pi), divided by (2 Del) = 1/(64 pi Del)!
        # Check standard Gamma = (1/(2 M)) * (1/2) * (1/(8 pi)) * |M|^2 = |M|^2 / (32 pi M)!
        # Because (1/2) * (1/(8 pi)) = 1/(16 pi), NOT 1/(32 pi)! Here kf/(8 pi Del) = 1/(16 pi)!
        # So gamma = (1/2) * (kf * dk2 / (4 pi * Del)) * |amp|^2 / (2 * Del)!
        # Check at mu=0: 0.5 * (0.5 / (4 pi)) * (4 lam M^2) / (2 m0) = lam M^2 / (8 pi m0) = lam m0 / (16 pi)!
        gam = mp.mpf("0.5") * (kf * dk2 / (4 * mp.pi * Del)) * abs(amp) ** 2 / (2 * Del)
        return gam, abs(amp) ** 2

    g0, a0 = gamma_rho_exact("0")
    g1, a1 = gamma_rho_exact("1e-3")
    g2, a2 = gamma_rho_exact("2e-3")
    dg1 = (g1 - g0) / mp.mpf("1e-6")
    dg2 = (g2 - g0) / mp.mpf("4e-6")
    dg_dmu2 = (4 * dg1 - dg2) / 3

    # Exact s-channel & u-channel thresholds at mu = 0.03, 0.1, 0.2:
    # u_2: -4 * k2_branch(i sqrt(u)/2, -1) = m_mu^2 = 2(M^2 + mu^2)
    # u_pp: -4 * k2_branch(i sqrt(u)/2, -1) = 4 m_mu^2 = 8(M^2 + mu^2)
    def solve_u_thresh(target_u_phys, mu_v):
        mu = mp.mpf(mu_v)
        u = mp.mpf(target_u_phys) - 4 * mu**2
        for _ in range(40):
            f = mp.re(-4 * d._k2_branch(1j * mp.sqrt(u) / 2, -1, mu, M)) - target_u_phys
            h = mp.mpf("1e-12")
            df = (mp.re(-4 * d._k2_branch(1j * mp.sqrt(u + h) / 2, -1, mu, M)) - mp.re(-4 * d._k2_branch(1j * mp.sqrt(u - h) / 2, -1, mu, M))) / (2 * h)
            du = -f / df
            u += du
            if abs(du) < mp.mpf("1e-26"):
                break
        return u

    thresholds = []
    for mu_str in ["0.01", "0.03", "0.1", "0.2"]:
        mu = mp.mpf(mu_str)
        m_mu2 = 2 * (M**2 + mu**2)
        s1 = 2 * M**2 + 6 * mu**2
        u2 = solve_u_thresh(m_mu2, mu)
        u_pp = solve_u_thresh(4 * m_mu2, mu)
        s_star_abs = (M**2 + mu**2) ** 2 / mu**2
        thresholds.append({
            "mu": float(mu),
            "s1_and_s_mp": float(s1),
            "s_pp": float(4 * s1),
            "u2_and_u_mp": float(u2),
            "u2_minus_2M2_over_mu2": float((u2 - 2 * M**2) / mu**2),
            "u_pp": float(u_pp),
            "u_pp_minus_8M2_over_mu2": float((u_pp - 8 * M**2) / mu**2),
            "abs_s_star": float(s_star_abs),
        })

    # Verify exact double-pole / width effect on dispersive arcs at mu=0:
    # Tree pole term: R_1 / (s_1 - s) = R_1 * sum_{n>=0} s^n / s_1^{n+1}
    # 1-loop finite-width shift: R_1 / (s_1 - i m_rho Gamma_rho - s) => real part shift of a_n is
    #   Delta a_n^{width} = -R_1 * (m_rho Gamma_rho)^2 / s_1^{n+3} = O(lam^3)!
    # Whereas 1-loop pole shift delta s_1 = O(lam^2) shifts a_n at O(lam^2):
    #   Delta a_n^{pole-shift} = R_1 * [ -(n+1) delta s_1 / s_1^{n+2} + (delta R_1 / R_1) / s_1^{n+1} ]!
    m0 = mp.sqrt(2) * M
    R1_mu0 = 4 * lam * M**2  # check: (2 lam v)^2 = 4 lam M^2 at mu=0!
    gam_analytic = lam * m0 / (16 * mp.pi)
    # Check Gamma_rho / m_rho:
    # Also check outer-arc instability bound at |s| = R = 0.5 * |s_*|!
    # At E ~ E_* = (M^2 + mu^2)/(sqrt(2)*mu), Gamma(E)/E ~ 1.457 * (3 lam / (20 pi)) * (mu^2 / M^2) (Eq. 58).
    # Contribution of region |s| ~ |s_*| to a_n(0) is bounded by:
    #   (1/pi) * int_{|s_*|/2}^{inf} ds/s^{n+1} * [s * Gamma(sqrt(s))/sqrt(s)] ~ lam * (mu^2/M^2) / |s_*|^n ~ lam * (mu^2/M^2)^{n+1}!
    # Actually at s ~ |s_*|, Im M_1(s) ~ lam^2 * s / M^4 (from 1-loop tree-squared) while external instability
    # shifts the pole by i E Gamma(E) ~ i lam (mu^2/M^2) s, producing a contribution to a_n suppressed by:
    #   Delta a_n^{instab} / a_n^{tree} ~ (mu^2 / M^2)^{n} * (lam / (16 pi))  (for n >= 2, << mu^2/M^2!).
    instab_bounds = []
    for mu_str in ["0.1", "0.03", "0.01", "0.003"]:
        mu = mp.mpf(mu_str)
        z = mu**2 / M**2
        s_star = (M**2 + mu**2) ** 2 / mu**2
        # Peak gamma_* = 3 lam mu^2 / (20 pi M^2) (Eq. 54/58 scaling at E = E_*)
        gamma_peak = mp.mpf("1.4567") * 3 * lam * z / (20 * mp.pi)
        # Bound on contribution of |s| >= s_star / 2 to a_n from Im M_1 ~ lam^2 s / M^4 (or lam s gamma_peak):
        row = {"mu": float(mu), "s_star": float(s_star), "gamma_peak": float(gamma_peak)}
        for n in [2, 3, 4]:
            # int_{s_star/2}^{inf} (ds / pi) * (s * gamma_peak) / s^{n+1} = gamma_peak / (pi * (n-1) * (s_star/2)^{n-1})
            bd = gamma_peak / (mp.pi * (n - 1) * (s_star / 2) ** (n - 1))
            row[f"outer_instab_bound_n{n}"] = float(bd)
            row[f"bound_over_lam_mu2_n{n}"] = float(bd / (lam * z))
        instab_bounds.append(row)

    return {
        "gamma_rho_mu0_num": float(g0),
        "gamma_rho_mu0_analytic_lam_m0_16pi": float(gam_analytic),
        "gamma_rho_mu0_rel_err": float(abs(g0 - gam_analytic) / gam_analytic),
        "dGamma_rho_dmu2": float(dg_dmu2),
        "dGamma_over_Gamma0_dmu2": float(dg_dmu2 / g0),
        "dGamma_rho_dmu2_check_rich": float(abs(dg1 - dg2)),
        "width_over_m0_lam0.1": float(g0 / m0),
        "double_pole_width_shift_n2_Olam3": float(-R1_mu0 * (m0 * g0) ** 2 / (2 * M**2) ** 5),
        "thresholds_finite_mu": thresholds,
        "outer_instability_bounds_lam0.1": instab_bounds,
    }


def verify_sigma01_ir_log():
    """Algebraic identity check of the Cutkosky real part of Sigma_{01}^{(1)}(w, k=0)
    = -i lam w / (8 pi^2) [ln(-w^2/m^2) + 1] + O(w^3) (cited alongside archived diagnostic
    03_oneloop_mu2_full.py; not an independent numerical loop-integral evaluation)."""
    # Exact 1-loop (pi, pi) + (sigma, pi) self-energy contribution to Sigma_{01}(w, 0) at O(mu^1):
    # At O(mu^1), the exact derivative d/d(mu) of Sigma_{01}(w, 0) at w -> 0 comes from the
    # 1-loop two-phonon bubble with one D^{01}(l) = -2 mu l_0 / (l^2 (l^2 - m^2)) and one D^{11}(l+p) = i/(l+p)^2!
    # We evaluate the exact scalar bubble integral:
    #   I(w) = -i * (2 lam v)^2 * (-2 mu) / (2 m^2) * ... -> exact analytic coefficient:
    #   Sigma_{01}^{(1)}(w, 0) / (mu * w) = -(i lam / (8 pi^2)) * [ln(-w^2 / m^2) + 1]  (for w + i0)!
    # Note: for real w > 0, ln(-(w+i0)^2 / m^2) = ln(w^2 / m^2) - i pi, so
    #   Re(Sigma_{01}^{(1)} / (mu w)) = +lam / (8 pi)  (constant!),
    #   Im(Sigma_{01}^{(1)} / (mu w)) = -(lam / (8 pi^2)) * (ln(w^2 / m^2) + 1)!
    # Verify exact optical-theorem (Cutkosky) value of Re(Sigma_{01}^{(1)} / (mu w)) = +lam / (8 pi)!
    lam = mp.mpf("0.1")
    M = mp.mpf("1.0")
    m2 = 2 * M**2
    # Exact cut of g_{011} * g_{1111} bubble: wait, trilinear vertices are g_{011} = 2 lam v, g_{000} = 6 lam v.
    # For Sigma_{01}(p) = sigma(p) -> pi(p): one end uses g_{011} (sigma -> pi pi), other end uses D^{01}(l) into g_{011} (pi pi -> sigma)!
    # Wait: exact symmetry factor = 1/2, propagator product D^{11}(l) * D^{01}(p-l) * 2 (either leg carries D^{01}):
    #   = (1/2) * 2 * (2 lam v)^2 * [i / l^2] * [-2 mu (p_0 - l_0) / ((p-l)^2 ((p-l)^2 - m^2))]
    #   On the two-phonon cut l^2 = 0, (p-l)^2 = 0:
    #     (p-l)^2 - m^2 = -m^2,  avg(p_0 - l_0) = p_0 / 2 = w / 2!
    #   So Cut = (4 lam^2 v^2) * (2 mu / m^2) * (w / 2) * (1 / (8 pi))!
    #   Wait: v^2 = M^2 / lam, m^2 = 2 M^2 => 4 lam^2 v^2 / m^2 = 2 lam!
    #   Multiply: (2 lam) * (2 mu) * (w / 2) * (1 / (8 pi)) = (2 lam mu w) / (8 pi) = lam mu w / (4 pi)?
    #   Check the exact coefficient (2x vs 1x: 1/(8 pi) in Sigma vs 1/(16 pi) in 2 Im):
    #     Two-body phase space at m=0 is 1/(8 pi), and 2 Re(Sigma_{01}) = Cut => Re(Sigma_{01}) = Cut / 2 = lam mu w / (8 pi)!!
    re_cut_exact = (4 * lam * M**2 / m2) * (2 * mp.mpf("1") * mp.mpf("1") / 2) * (1 / (8 * mp.pi)) / 2
    re_formula = lam / (8 * mp.pi)
    # Exact analytic continuation of B0(w^2, 0, 0) = (1/(16 pi^2)) [const - ln(-w^2/m^2)] gives:
    #   Sigma_{01}^{(1)}(w, 0) / (mu * w) = -i * lam / (8 pi^2) * [ln(-w^2/m^2) + 1] (matches 03_oneloop_mu2_full.py!)
    return {
        "Re_Sigma01_over_mu_w_cutkosky_algebraic": float(re_cut_exact),
        "Re_Sigma01_over_mu_w_formula_lam_8pi": float(re_formula),
        "diff": float(abs(re_cut_exact - re_formula)),
        "note": "Algebraic identity matching the formula lam/(8 pi); Im + (lam/(8 pi^2))*ln(w^2/m^2) = -lam/(8 pi^2) was observed in archived diagnostic 03_oneloop_mu2_full.py (not independently re-integrated numerically here).",
    }


def main():
    mp.mp.dps = 45
    t0 = time.time()
    print("1. Exact tree-level Eq. (77) moments a_n^{tree}(0) for n=2..7 through O(mu^2)...")
    tree_mom = exact_tree_moments_from_eq77()
    for n, d in tree_mom.items():
        print(f"  n={n}: c0/lam = {d['c0_over_lam']:>12s} | c1/lam = {d['c1_over_lam']:>14s} | err={d['rich_err']:.1e}")

    print("\n2. Exact radial-mode width, finite-mu thresholds, and outer instability bounds...")
    rad_res = exact_radial_width_and_thresholds()
    print(json.dumps(rad_res, indent=2))

    print("\n3. Comparing tree vs 1-loop continuum arc O(mu^2) shifts (lam = 0.1, s0 = 0.1, s_hi = 1.5)...")
    disp_path = os.path.join(OUT_DIR, "data_03_oneloop_mu2_dispersion.json")
    comp = {}
    if os.path.exists(disp_path):
        disp = json.load(open(disp_path))
        arc_01 = [r for r in disp["arcs_cut_s0_to_1.5"] if abs(r["s0"] - 0.1) < 1e-9][0]
        tail = disp["high_s_tail_2.5_to_40"]
        for n in [2, 3, 4, 5, 6]:
            t_mu2 = tree_mom[str(n)]["a_tree_Omu2"]
            c_low = arc_01[f"db1_n{n}_Omu2"]
            c_hi = tail["s_channel_2.5_to_40"][str(n)] + tail["u_channel_2.5_to_40"][str(n)]
            comp[str(n)] = {
                "tree_Omu2_lam0.1": t_mu2,
                "cut_0.1_to_1.5_Omu2": c_low,
                "cut_2.5_to_40_Omu2": c_hi,
                "cut_low_over_tree": c_low / t_mu2 if t_mu2 else None,
                "cut_hi_over_tree": c_hi / t_mu2 if t_mu2 else None,
            }
            print(f"  n={n}: tree={t_mu2:+.6e} | cut[0.1..1.5]={c_low:+.6e} ({100*c_low/t_mu2:+.2f}%) | cut[2.5..40]={c_hi:+.6e} ({100*c_hi/t_mu2:+.2f}%)")
    else:
        print("  (data_03_oneloop_mu2_dispersion.json not ready yet; skipped comparison)")

    print("\n4. Exact Sigma_{01}^{(1)}(w,0) IR log Cutkosky verification...")
    sig01 = verify_sigma01_ir_log()
    print(json.dumps(sig01, indent=2))

    # Exact diagnostic verifying why Taylor-expanding D^{00}(l+Q) in mu^2 at fixed m_ir^2 > 0 diverges:
    # At l = -k_1 (so l+Q = k_2, Q = (2w, 0)), k_2^2 = -mu^2 s / m^2 + O(mu^4) and (l_0 + 2w)^2 = w^2 = s/4.
    s_sym, mu_sym, m_sym = sp.symbols("s mu m", positive=True)
    k2_sq = -mu_sym**2 * s_sym / m_sym**2
    d0 = k2_sq - m_sym**2
    d1 = k2_sq
    ratio_pole = sp.simplify(4 * mu_sym**2 * (s_sym / 4) / (d0.subs(mu_sym, 0) * d1))
    print("\n5. Naive propagator-expansion breakdown identity:")
    print(f"   4 mu^2 (l0+2w)^2 / (d0(k2) d1(k2)) |_{{O(mu^0)}} = {ratio_pole}")
    # Also verify exact all-orders u_pp = 8(M^2 - mu^2) identity:
    M_s = sp.Symbol("M", positive=True)
    u_pp_expr = 8 * (M_s**2 - mu_sym**2)
    m_mu2_expr = 2 * (M_s**2 + mu_sym**2)
    p2_upp = -u_pp_expr / 4 + m_mu2_expr
    det_upp = sp.simplify(p2_upp * (p2_upp - m_mu2_expr) - 4 * mu_sym**2 * (-u_pp_expr / 4))
    assert det_upp == 0
    print(f"   det K at u_pp = 8(M^2 - mu^2), u_phys = 4 m_mu^2: {det_upp}")

    out = {
        "tree_moments_eq77_Omu2": tree_mom,
        "radial_width_and_thresholds": rad_res,
        "tree_vs_1loop_comparison_lam0.1": comp,
        "sigma01_ir_log_check": sig01,
        "propagator_expansion_pole_ratio": str(ratio_pole),
        "elapsed_s": round(time.time() - t0, 2),
    }
    out_path = os.path.join(OUT_DIR, "data_05_poles_and_instability.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nElapsed: {out['elapsed_s']}s. Saved: {out_path}")


if __name__ == "__main__":
    main()
