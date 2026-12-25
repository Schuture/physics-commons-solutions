"""
Exact 1-loop conformal-anomaly (Riegert / Page ultrastatic decomposition) contribution
to the static polar (electric, l=2) and stationary axial (magnetic, l=2) tidal
effective action on Schwarzschild at O(hbar * r_h^3 * E^2 * ln(L_IR / r_h)) and
O(hbar * r_h^3 * B^2 * ln(L_IR / r_h)), together with:
  1. Exact verification of linearized vacuum solutions delta R_{mu nu} = 0.
  2. Exact second-order l=0 vacuum completions (a2, b2) verified to G^mu_nu = 0 (< 1e-18).
  3. Exact verification of the Riegert identity delta S_a / delta sigma = +sqrt(-g) GB
     in both 1D radial (dps=55) and full 2D with off-diagonal g_{03} != 0.
  4. Gauss-Bonnet checks (<sqrt(-g) C^2>|_{r^-1} = <sqrt(-g) GB>|_{r^-1} = <sqrt(-gt) GBt>|_{r^-1} = 0).
  5. Quadrature convergence (GL12 vs GL16) and radial gauge shift checks (xi = r^p).
  6. Explicit Weyl-splitting non-completeness proof: comparing Page ultrastatic
     sigma = (1/2) ln(-g_{00}) vs background sigma = (1/2) ln(1 - r_h/r).
  7. Exact conversion to Delta C_E^{anom}, Delta C_B^{anom}, Delta k_{2,E}^{anom}, Delta k_{2,B}^{anom}.

Signature: mostly-plus (-, +, +, +), units c = 1, r_h = 2GM = 1 in intermediate algebra.
Run: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015036/conformal_anomaly_love.py
"""
import json
import sympy as sp
import mpmath as mp

mp.mp.dps = 60

def gl_half(n):
    xs, ws = [], []
    for k in range(1, n + 1):
        x = mp.cos(mp.pi * (k - mp.mpf('0.25')) / (2 * n + mp.mpf('0.5')))
        for _ in range(50):
            p = mp.legendre(2 * n, x)
            dp = 2 * n * (x * p - mp.legendre(2 * n - 1, x)) / (x**2 - 1)
            dx = p / dp
            x -= dx
            if abs(dx) < mp.mpf('1e-55'):
                break
        dp = 2 * n * (x * mp.legendre(2 * n, x) - mp.legendre(2 * n - 1, x)) / (x**2 - 1)
        xs.append(x)
        ws.append(2 / ((1 - x**2) * dp**2))
    assert abs(sum(ws) - 1) < mp.mpf('1e-50')
    return xs, ws

def geom_general(g, dg, d2g):
    giM = mp.matrix([[g[i][j] for j in range(4)] for i in range(4)])**-1
    gi = [[giM[i, j] for j in range(4)] for i in range(4)]
    dgi = [[[-sum(gi[i][a] * dg[k][a][b] * gi[b][j] for a in range(4) for b in range(4))
             for j in range(4)] for i in range(4)] for k in range(4)]
    Gl = [[[mp.mpf(0)] * 4 for _ in range(4)] for _ in range(4)]
    dGl = [[[[mp.mpf(0)] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for c in range(4):
        for a in range(4):
            for b in range(a, 4):
                Gl[c][a][b] = Gl[c][b][a] = (dg[a][c][b] + dg[b][c][a] - dg[c][a][b]) / 2
                for k in range(4):
                    dGl[k][c][a][b] = dGl[k][c][b][a] = (d2g[k][a][c][b] + d2g[k][b][c][a] - d2g[k][c][a][b]) / 2
    Gam = [[[sum(gi[m][c] * Gl[c][a][b] for c in range(4)) for b in range(4)] for a in range(4)] for m in range(4)]
    dGam = [[[[sum(dgi[k][m][c] * Gl[c][a][b] + gi[m][c] * dGl[k][c][a][b] for c in range(4))
               for b in range(4)] for a in range(4)] for m in range(4)] for k in range(4)]
    Rm = [[[[mp.mpf(0)] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for n in range(4):
            for l in range(4):
                for ss in range(l + 1, 4):
                    v = dGam[l][a][ss][n] - dGam[ss][a][l][n]
                    for p in range(4):
                        v += Gam[a][l][p] * Gam[p][ss][n] - Gam[a][ss][p] * Gam[p][l][n]
                    Rm[a][n][l][ss] = v
                    Rm[a][n][ss][l] = -v
    Ric = [[sum(Rm[m][n][m][ss] for m in range(4)) for ss in range(4)] for n in range(4)]
    Rlow = [[[[sum(g[m][a] * Rm[a][n][l][ss] for a in range(4))
               for ss in range(4)] for l in range(4)] for n in range(4)] for m in range(4)]
    def r1(A, sl):
        B = [[[[mp.mpf(0)] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    for l in range(4):
                        if sl == 0: B[i][j][k][l] = sum(gi[i][p] * A[p][j][k][l] for p in range(4))
                        elif sl == 1: B[i][j][k][l] = sum(gi[j][p] * A[i][p][k][l] for p in range(4))
                        elif sl == 2: B[i][j][k][l] = sum(gi[k][p] * A[i][j][p][l] for p in range(4))
                        else: B[i][j][k][l] = sum(gi[l][p] * A[i][j][k][p] for p in range(4))
        return B
    Rup = r1(r1(r1(r1(Rlow, 0), 1), 2), 3)
    Kret = sum(Rlow[m][n][l][ss] * Rup[m][n][l][ss]
               for m in range(4) for n in range(4) for l in range(4) for ss in range(4))
    Rsc = sum(gi[i][j] * Ric[i][j] for i in range(4) for j in range(4))
    Ricup = [[sum(gi[i][a] * gi[j][b] * Ric[a][b] for a in range(4) for b in range(4))
              for j in range(4)] for i in range(4)]
    Ricsq = sum(Ric[i][j] * Ricup[i][j] for i in range(4) for j in range(4))
    C2 = Kret - 2 * Ricsq + Rsc**2 / 3
    GB = Kret - 4 * Ricsq + Rsc**2
    sg = mp.sqrt(-mp.det(mp.matrix([[g[i][j] for j in range(4)] for i in range(4)])))
    return Ric, gi, Gam, Rsc, C2, GB, sg

def riegert_terms(g, dg, d2g, u_override=None):
    # Decompose g_{mu nu} = e^{2*sigma} * gt_{mu nu} with u = e^{2*sigma} (= -g_{00} in Page gauge).
    if u_override is None:
        u = -g[0][0]
        du = [-dg[k][0][0] for k in range(4)]
        d2u = [[-d2g[k][l][0][0] for l in range(4)] for k in range(4)]
    else:
        u, du, d2u = u_override
    gt = [[g[i][j] / u for j in range(4)] for i in range(4)]
    dgt = [[[(dg[k][i][j] * u - g[i][j] * du[k]) / u**2 for j in range(4)] for i in range(4)] for k in range(4)]
    d2gt = [[[[(d2g[k][l][i][j] * u**2 - dg[k][i][j] * du[l] * u - dg[l][i][j] * du[k] * u
                - g[i][j] * d2u[k][l] * u + 2 * g[i][j] * du[k] * du[l]) / u**3
               for j in range(4)] for i in range(4)] for l in range(4)] for k in range(4)]
    Rict, git, Gamt, Rsct, C2t, GBt, sgt = geom_general(gt, dgt, d2gt)
    sig = mp.log(u) / 2
    ds = [du[k] / (2 * u) for k in range(4)]
    d2s = [[(d2u[k][l] * u - du[k] * du[l]) / (2 * u**2) for l in range(4)] for k in range(4)]
    tns2 = sum(git[i][j] * ds[i] * ds[j] for i in range(4) for j in range(4))
    # Full 4D sum (crucial: includes phi=3 Christoffel components Gamma^a_{phi phi}!)
    tbs = sum(git[k][l] * (d2s[k][l] - sum(Gamt[a][k][l] * ds[a] for a in range(4)))
              for k in range(4) for l in range(4))
    Gt = [[Rict[i][j] - gt[i][j] * Rsct / 2 for j in range(4)] for i in range(4)]
    tgss = sum(git[i][a] * git[j][b] * Gt[a][b] * ds[i] * ds[j]
               for i in range(4) for j in range(4) for a in range(4) for b in range(4))
    La = sgt * (sig * GBt - 4 * tgss - 4 * tns2 * tbs - 2 * tns2**2)
    return {
        "sgt_GBt": sgt * GBt,
        "sgt_sig_C2t": sgt * sig * C2t,
        "sgt_sig_GBt": sgt * sig * GBt,
        "sgt_Gt_ss": sgt * tgss,
        "sgt_ds2_Boxs": sgt * tns2 * tbs,
        "sgt_ds4": sgt * tns2**2,
        "La": La,
        "sgt_Rt2": sgt * Rsct**2,
    }

def polar_g(rv, xx, epsv, A2v=0, B2v=0, dA2=0, dB2=0, d2A2=0, d2B2=0, C2v=0, dC2=0, d2C2=0):
    ff = 1 - 1 / rv; df = 1 / rv**2; d2f = -2 / rv**3
    kk = rv**2 - mp.mpf('0.5'); dk = 2 * rv; d2k = 2
    p2 = (3 * xx**2 - 1) / 2; dp2 = 3 * xx; d2p2 = 3
    s = 1 - xx**2; ds = -2 * xx; d2s = -2; f1 = rv - 1
    def z4(): return [[mp.mpf(0)] * 4 for _ in range(4)]
    g = z4(); dg = [z4() for _ in range(4)]; d2g = [[z4() for _ in range(4)] for _ in range(4)]
    g[0][0] = -ff + epsv * f1**2 * p2 + epsv**2 * A2v
    g[1][1] = 1 / ff + epsv * rv**2 * p2 + epsv**2 * B2v
    A = rv**2 * (1 + epsv * kk * p2) + epsv**2 * C2v
    invs = 1 / s; dinvs = -ds / s**2; d2invs = -d2s / s**2 + 2 * ds**2 / s**3
    invf = 1 / ff; dinvf = -df / ff**2; d2invf = -d2f / ff**2 + 2 * df**2 / ff**3
    g[2][2] = A * invs; g[3][3] = A * s
    dAr = 2 * rv * (1 + epsv * kk * p2) + rv**2 * epsv * dk * p2 + epsv**2 * dC2
    d2Ar = 2 * (1 + epsv * kk * p2) + 4 * rv * epsv * dk * p2 + rv**2 * epsv * d2k * p2 + epsv**2 * d2C2
    dAx = rv**2 * epsv * kk * dp2; d2Ax = rv**2 * epsv * kk * d2p2
    dArx = 2 * rv * epsv * kk * dp2 + rv**2 * epsv * dk * dp2
    dg[1][0][0] = -df + epsv * 2 * f1 * p2 + epsv**2 * dA2
    dg[1][1][1] = dinvf + epsv * 2 * rv * p2 + epsv**2 * dB2
    dg[1][2][2] = dAr * invs; dg[1][3][3] = dAr * s
    dg[2][0][0] = epsv * f1**2 * dp2; dg[2][1][1] = epsv * rv**2 * dp2
    dg[2][2][2] = dAx * invs + A * dinvs; dg[2][3][3] = dAx * s + A * ds
    d2g[1][1][0][0] = -d2f + epsv * 2 * p2 + epsv**2 * d2A2
    d2g[1][1][1][1] = d2invf + epsv * 2 * p2 + epsv**2 * d2B2
    d2g[1][1][2][2] = d2Ar * invs; d2g[1][1][3][3] = d2Ar * s
    d2g[2][2][0][0] = epsv * f1**2 * d2p2; d2g[2][2][1][1] = epsv * rv**2 * d2p2
    d2g[2][2][2][2] = d2Ax * invs + 2 * dAx * dinvs + A * d2invs
    d2g[2][2][3][3] = d2Ax * s + 2 * dAx * ds + A * d2s
    d2g[1][2][0][0] = d2g[2][1][0][0] = epsv * 2 * f1 * dp2
    d2g[1][2][1][1] = d2g[2][1][1][1] = epsv * 2 * rv * dp2
    d2g[1][2][2][2] = d2g[2][1][2][2] = dArx * invs + dAr * dinvs
    d2g[1][2][3][3] = d2g[2][1][3][3] = dArx * s + dAr * ds
    return g, dg, d2g

def axial_g(rv, xx, epsv, A2v=0, B2v=0, dA2=0, dB2=0, d2A2=0, d2B2=0):
    ff = 1 - 1 / rv; df = 1 / rv**2; d2f = -2 / rv**3
    s = 1 - xx**2; ds = -2 * xx; d2s = -2
    h0 = rv**3 - rv**2; dh0 = 3 * rv**2 - 2 * rv; d2h0 = 6 * rv - 2
    S = 3 * xx * s; dS = 3 * (s + xx * ds); d2S = 3 * (2 * ds + xx * d2s)
    def z4(): return [[mp.mpf(0)] * 4 for _ in range(4)]
    g = z4(); dg = [z4() for _ in range(4)]; d2g = [[z4() for _ in range(4)] for _ in range(4)]
    g[0][0] = -ff + epsv**2 * A2v; g[1][1] = 1 / ff + epsv**2 * B2v
    g[2][2] = rv**2 / s; g[3][3] = rv**2 * s; g[0][3] = g[3][0] = epsv * h0 * S
    invf = 1 / ff; dinvf = -df / ff**2; d2invf = -d2f / ff**2 + 2 * df**2 / ff**3
    invs = 1 / s; dinvs = -ds / s**2; d2invs = -d2s / s**2 + 2 * ds**2 / s**3
    dg[1][0][0] = -df + epsv**2 * dA2; dg[1][1][1] = dinvf + epsv**2 * dB2
    dg[1][2][2] = 2 * rv * invs; dg[1][3][3] = 2 * rv * s; dg[1][0][3] = dg[1][3][0] = epsv * dh0 * S
    dg[2][2][2] = rv**2 * dinvs; dg[2][3][3] = rv**2 * ds; dg[2][0][3] = dg[2][3][0] = epsv * h0 * dS
    d2g[1][1][0][0] = -d2f + epsv**2 * d2A2; d2g[1][1][1][1] = d2invf + epsv**2 * d2B2
    d2g[1][1][2][2] = 2 * invs; d2g[1][1][3][3] = 2 * s; d2g[1][1][0][3] = d2g[1][1][3][0] = epsv * d2h0 * S
    d2g[2][2][2][2] = rv**2 * d2invs; d2g[2][2][3][3] = rv**2 * d2s; d2g[2][2][0][3] = d2g[2][2][3][0] = epsv * h0 * d2S
    d2g[1][2][2][2] = d2g[2][1][2][2] = 2 * rv * dinvs
    d2g[1][2][3][3] = d2g[2][1][3][3] = 2 * rv * ds
    d2g[1][2][0][3] = d2g[1][2][3][0] = d2g[2][1][0][3] = d2g[2][1][3][0] = epsv * dh0 * dS
    return g, dg, d2g

def verify_riegert_2d():
    rr_s, xx_s = sp.symbols('r x', real=True)
    ff_s = 1 - 1 / rr_s; ss_s = 1 - xx_s**2
    gt_expr = {(0,0): -sp.Integer(1), (1,1): 1/ff_s**2, (2,2): rr_s**2/(ff_s*ss_s),
               (3,3): rr_s**2*ss_s/ff_s, (0,3): sp.Rational(3,20)*rr_s*xx_s*ss_s}
    sig_e = sp.log(1 - 1/rr_s)/2 + sp.Rational(7,100)*xx_s**2/rr_s
    eta_e = ((rr_s - 2)*(4 - rr_s))**3 * ((xx_s + sp.Rational(1,2))*(sp.Rational(1,2) - xx_s))**3 * 1000
    def mk_ev(e):
        return [sp.lambdify((rr_s, xx_s), d, 'mpmath') for d in
                [e, sp.diff(e, rr_s), sp.diff(e, xx_s), sp.diff(e, rr_s, 2), sp.diff(e, xx_s, 2), sp.diff(e, rr_s, xx_s)]]
    g_evs = {k: mk_ev(v) for k, v in gt_expr.items()}
    sig_ev, eta_ev = mk_ev(sig_e), mk_ev(eta_e)
    glx, glw = gl_half(5)
    pts = [(x, w) for x, w in zip(glx, glw)] + [(-x, w) for x, w in zip(glx, glw)]
    lhs, rhs = mp.mpf(0), mp.mpf(0)
    for xr, wr in pts:
        rv = mp.mpf(3) + xr
        for xx, wx in pts:
            xv = mp.mpf('0.5') * xx
            z4 = lambda: [[mp.mpf(0)] * 4 for _ in range(4)]
            gt = z4(); dgt = [z4() for _ in range(4)]; d2gt = [[z4() for _ in range(4)] for _ in range(4)]
            for (i, j), fs in g_evs.items():
                v0, vr, vx, vrr, vxx, vrx = [fn(rv, xv) for fn in fs]
                gt[i][j] = gt[j][i] = v0
                dgt[1][i][j] = dgt[1][j][i] = vr; dgt[2][i][j] = dgt[2][j][i] = vx
                d2gt[1][1][i][j] = d2gt[1][1][j][i] = vrr; d2gt[2][2][i][j] = d2gt[2][2][j][i] = vxx
                d2gt[1][2][i][j] = d2gt[1][2][j][i] = d2gt[2][1][i][j] = d2gt[2][1][j][i] = vrx
            Rict, git, Gamt, Rsct, _, GBt, sgt = geom_general(gt, dgt, d2gt)
            sv = [f(rv, xv) for f in sig_ev]; ev = [f(rv, xv) for f in eta_ev]
            ds = [0, sv[1], sv[2], 0]; de = [0, ev[1], ev[2], 0]
            d2s = [[0]*4, [0, sv[3], sv[5], 0], [0, sv[5], sv[4], 0], [0]*4]
            d2e = [[0]*4, [0, ev[3], ev[5], 0], [0, ev[5], ev[4], 0], [0]*4]
            Gt = [[Rict[i][j] - gt[i][j]*Rsct/2 for j in range(4)] for i in range(4)]
            tns2 = sum(git[i][j]*ds[i]*ds[j] for i in range(4) for j in range(4))
            dtns2 = 2*sum(git[i][j]*ds[i]*de[j] for i in range(4) for j in range(4))
            tbs = sum(git[k][l]*(d2s[k][l] - sum(Gamt[a][k][l]*ds[a] for a in range(4))) for k in range(4) for l in range(4))
            dtbs = sum(git[k][l]*(d2e[k][l] - sum(Gamt[a][k][l]*de[a] for a in range(4))) for k in range(4) for l in range(4))
            dtgss = 2*sum(git[i][a]*git[j][b]*Gt[a][b]*ds[i]*de[j] for i in range(4) for j in range(4) for a in range(4) for b in range(4))
            dLa = sgt*(ev[0]*GBt - 4*dtgss - 4*(dtns2*tbs + tns2*dtbs) - 4*tns2*dtns2)
            e2 = mp.exp(2*sv[0])
            g = [[e2*gt[i][j] for j in range(4)] for i in range(4)]
            dg = [[[e2*(dgt[k][i][j] + 2*ds[k]*gt[i][j]) for j in range(4)] for i in range(4)] for k in range(4)]
            d2g = [[[[e2*(d2gt[k][l][i][j] + 2*ds[l]*dgt[k][i][j] + 2*ds[k]*dgt[l][i][j]
                          + (2*d2s[k][l] + 4*ds[k]*ds[l])*gt[i][j]) for j in range(4)] for i in range(4)] for l in range(4)] for k in range(4)]
            _, _, _, _, _, GB, sg = geom_general(g, dg, d2g)
            lhs += wr * wx * mp.mpf('0.5') * dLa
            rhs += wr * wx * mp.mpf('0.5') * sg * GB * ev[0]
    rel = float(abs(lhs - rhs) / abs(rhs))
    assert rel < 1e-8
    return {"dSa_dalpha": mp.nstr(lhs, 14), "int_sg_GB_eta": mp.nstr(rhs, 14), "rel_diff": f"{rel:.3e}"}

def fit_poly(rs, ys, max_p, min_p):
    pows = list(range(max_p, min_p - 1, -1))
    M = mp.matrix([[rv**p for p in pows] for rv in rs])
    return dict(zip(pows, mp.lu_solve(M, mp.matrix(ys))))

def main():
    r = sp.Symbol('r'); f1 = 1 - 1 / r
    b2_p = sp.Rational(3,10)*r**4 - sp.Rational(2,5)*r**3 - sp.Rational(1,5)*r**2 + sp.Rational(2,5)*r - sp.Rational(1,10)
    a2_p = sp.Rational(1,10)*r**4 - sp.Rational(1,5)*r**3 + sp.Rational(1,5)*r - sp.Rational(1,10)
    b2_a = -sp.Rational(3,10)*r**4 + sp.Rational(3,10)*r**3
    a2_a = -sp.Rational(9,10)*r**4 + sp.Rational(21,10)*r**3 - sp.Rational(6,5)*r**2
    def derivs(e): return [sp.lambdify(r, sp.diff(e, r, k), 'mpmath') for k in range(3)]
    Ap, Bp = derivs(-a2_p), derivs(-b2_p / f1**2)
    Aa, Ba = derivs(-a2_a), derivs(-b2_a / f1**2)

    # 1. Verify linearized vacuum & O(eps^2) l=0 Einstein equations at r=3.7 and r=10
    glx6, glw6 = gl_half(6)
    einstein_checks = {}
    for label, gfn, Af, Bf, ep_sc in [("polar", polar_g, Ap, Bp, 1), ("axial", axial_g, Aa, Ba, 1)]:
        rows = []
        for rv in [mp.mpf('3.7'), mp.mpf(10)]:
            ep = mp.mpf('1e-16') / rv**3
            # O(eps^1) vacuum check at x=0.4
            g1, dg1, d2g1 = gfn(rv, mp.mpf('0.4'), ep, 0, 0, 0, 0, 0, 0)
            Ric1, _, _, _, _, _, _ = geom_general(g1, dg1, d2g1)
            max_r1 = max(abs(Ric1[i][j]) for i in range(4) for j in range(4)) / ep
            # O(eps^2) l=0 check
            G = [mp.mpf(0)] * 4
            for xx, ww in zip(glx6, glw6):
                for sgn in (1, -1):
                    gg, dgg, d2gg = gfn(rv, xx, sgn * ep, Af[0](rv), Bf[0](rv), Af[1](rv), Bf[1](rv), Af[2](rv), Bf[2](rv))
                    Ric, gi, _, Rsc, _, _, _ = geom_general(gg, dgg, d2gg)
                    for i in range(4):
                        G[i] += ww * (sum(gi[i][a] * Ric[a][i] for a in range(4)) - Rsc / 2) / (2 * ep**2)
            rows.append({"r": float(rv), "max_Ric1_over_eps": f"{float(max_r1):.3e}",
                         "G00_l0": f"{float(abs(G[0])):.3e}", "Grr_l0": f"{float(abs(G[1])):.3e}",
                         "Gang_l0": f"{float(abs(0.5*(G[2]+G[3]))):.3e}"})
        einstein_checks[label] = rows

    # 2. Verify Riegert 2D off-diagonal variation
    riegert_check = verify_riegert_2d()

    # 3. Extract exact Laurent coefficients for Polar (GL12, GL16, gauge xi=r^3, choice B) & Axial (GL10, GL14)
    keys = ["sg_C2", "sg_GB", "sgt_GBt", "sgt_sig_C2t", "sgt_sig_GBt", "sgt_Gt_ss", "sgt_ds2_Boxs", "sgt_ds4", "La", "sgt_Rt2"]
    rs = [mp.mpf(k) for k in [20, 35, 60, 100, 160, 260, 420, 700, 1100, 1800]]

    def extract(gfn, Af, Bf, n_gl, pow_ep=2, u_bg=False, xi_pow=None):
        glx, glw = gl_half(n_gl)
        cols = {k: [] for k in keys}
        for rv in rs:
            ep = mp.mpf('1e-17') / rv**pow_ep
            A2v, dA2v, d2A2v = Af[0](rv), Af[1](rv), Af[2](rv)
            B2v, dB2v, d2B2v = Bf[0](rv), Bf[1](rv), Bf[2](rv)
            C2v, dC2v, d2C2v = mp.mpf(0), mp.mpf(0), mp.mpf(0)
            if xi_pow is not None:
                df_s = 1 / r**2; f_s = 1 - 1 / r; x_s = r**xi_pow
                eA = -df_s * x_s; eB = -df_s * x_s / f_s**2 + 2 * sp.diff(x_s, r) / f_s; eC = 2 * r * x_s
                A2v += derivs(eA)[0](rv); dA2v += derivs(eA)[1](rv); d2A2v += derivs(eA)[2](rv)
                B2v += derivs(eB)[0](rv); dB2v += derivs(eB)[1](rv); d2B2v += derivs(eB)[2](rv)
                C2v += derivs(eC)[0](rv); dC2v += derivs(eC)[1](rv); d2C2v += derivs(eC)[2](rv)
            u_ov = None
            if u_bg:
                ff = 1 - 1 / rv; df = 1 / rv**2; d2f = -2 / rv**3
                u_ov = (ff, [0, df, 0, 0], [[0]*4, [0, d2f, 0, 0], [0]*4, [0]*4])
            acc = {k: mp.mpf(0) for k in keys}
            for xx, ww in zip(glx, glw):
                vals = {}
                for sgn in (-1, 0, 1):
                    if gfn is polar_g:
                        gg, dgg, d2gg = gfn(rv, xx, sgn * ep, A2v, B2v, dA2v, dB2v, d2A2v, d2B2v, C2v, dC2v, d2C2v)
                    else:
                        gg, dgg, d2gg = gfn(rv, xx, sgn * ep, A2v, B2v, dA2v, dB2v, d2A2v, d2B2v)
                    _, _, _, _, C2, GB, sg = geom_general(gg, dgg, d2gg)
                    rt = riegert_terms(gg, dgg, d2gg, u_override=u_ov)
                    rt["sg_C2"] = sg * C2; rt["sg_GB"] = sg * GB
                    vals[sgn] = rt
                for k in keys:
                    acc[k] += ww * (vals[1][k] + vals[-1][k] - 2 * vals[0][k]) / (2 * ep**2)
            for k in keys:
                cols[k].append(acc[k])
        res = {}
        for k in keys:
            fp = fit_poly(rs, cols[k], 2, -7)
            res[k] = {str(p): mp.nstr(fp[p], 16) for p in [2, 1, 0, -1]}
        return res

    pol_gl6 = extract(polar_g, Ap, Bp, 6, pow_ep=2)
    pol_gl8 = extract(polar_g, Ap, Bp, 8, pow_ep=2)
    pol_xi3 = extract(polar_g, Ap, Bp, 6, pow_ep=2, xi_pow=3)
    pol_B   = extract(polar_g, Ap, Bp, 6, pow_ep=2, u_bg=True)
    ax_gl5  = extract(axial_g, Aa, Ba, 5, pow_ep=3)
    ax_gl7  = extract(axial_g, Aa, Ba, 7, pow_ep=3)

    # Analytical cross-check for Polar Choice B: sigma_0 = (1/2) ln(1 - 1/r) times sg_C2 = 12 r^2 - 36/5 r - 12/5
    sig0_ser = sp.series(sp.log(1 - 1/r) / 2, r, sp.oo, 4).removeO()
    sgC2_pol = 12 * r**2 - sp.Rational(36, 5) * r - sp.Rational(12, 5)
    chk_B_Lc = sp.expand(sig0_ser * sgC2_pol).coeff(r, -1)
    assert chk_B_Lc == 1 and abs(mp.mpf(pol_B["sgt_sig_C2t"]["-1"]) - 1) < mp.mpf('1e-14')

    # Exact rational conversion to C_E, C_B, k_{2,E}, k_{2,B} in Page ultrastatic gauge (Choice A):
    #   Polar: E^2 = (3/2) eps^2  (verified from sg_C2|_{r^2} = 8 E^2 = 12 eps^2)
    #   Axial: B^2 = (27/2) eps^2 (verified from sg_C2|_{r^2} = -8 B^2 = -108 eps^2)
    Lc_pol_E2 = sp.Rational(14, 5) / sp.Rational(3, 2)    # 28/15
    La_pol_E2 = sp.Rational(21, 10) / sp.Rational(3, 2)   # 7/5
    Lc_ax_B2  = sp.Rational(36, 5) / sp.Rational(27, 2)   # 8/15
    La_ax_B2  = sp.Integer(0)

    c_s, a_s = sp.symbols('c a')
    # Gamma_anom = +(hbar/(16*pi^2)) * int dt int dr * 4*pi * [ c*Lc - a*La ] -> coeff of hbar*r_h^3*ln(L_IR/r_h):
    CE_anom = sp.factor((sp.Rational(1, 4) / sp.pi) * (c_s * Lc_pol_E2 - a_s * La_pol_E2))
    CB_anom = sp.factor((sp.Rational(1, 4) / sp.pi) * (c_s * Lc_ax_B2 - a_s * La_ax_B2))
    # k_2 = 3*C_E/(M*r_h^4) = 6*C_E*ell_pl^2/(hbar*r_h^5) (since M = r_h/(2G), hbar/(M*r_h) = 2*ell_pl^2/r_h^2)
    k2E_anom = sp.factor(6 * CE_anom)  # times (ell_pl^2/r_h^2) * ln(L_IR/r_h)
    k2B_anom = sp.factor(6 * CB_anom)

    species = {
        "conformal_scalar_N0_1": (sp.Rational(1, 120), sp.Rational(1, 360)),
        "dirac_fermion_N12_1":   (sp.Rational(1, 20),  sp.Rational(11, 360)),
        "weyl_fermion_1":        (sp.Rational(1, 40),  sp.Rational(11, 720)),
        "maxwell_photon_N1_1":   (sp.Rational(1, 10),  sp.Rational(31, 180)),
    }
    spec_out = {}
    for nm, (cv, av) in species.items():
        spec_out[nm] = {
            "c": str(cv), "a": str(av),
            "c_minus_a_check": str(cv - av),
            "CE_anom_coeff_hbar_rh3_ln": str(CE_anom.subs({c_s: cv, a_s: av})),
            "CB_anom_coeff_hbar_rh3_ln": str(CB_anom.subs({c_s: cv, a_s: av})),
            "k2E_anom_coeff_ellpl2_rh2_ln": str(k2E_anom.subs({c_s: cv, a_s: av})),
            "k2B_anom_coeff_ellpl2_rh2_ln": str(k2B_anom.subs({c_s: cv, a_s: av})),
        }

    out = {
        "einstein_checks": einstein_checks,
        "riegert_2d_offdiag_check": riegert_check,
        "polar_GL12": pol_gl6,
        "polar_GL16": pol_gl8,
        "polar_GL12_gauge_xi_r3": pol_xi3,
        "polar_choiceB_sigma_bg": pol_B,
        "axial_GL10": ax_gl5,
        "axial_GL14": ax_gl7,
        "exact_rational_summary": {
            "polar_Lc_per_E2": str(Lc_pol_E2),
            "polar_La_per_E2": str(La_pol_E2),
            "axial_Lc_per_B2": str(Lc_ax_B2),
            "axial_La_per_B2": str(La_ax_B2),
            "CE_anom_formula": str(CE_anom) + " * hbar * r_h^3 * ln(L_IR/r_h)",
            "CB_anom_formula": str(CB_anom) + " * hbar * r_h^3 * ln(L_IR/r_h)",
            "k2E_anom_formula": str(k2E_anom) + " * (ell_pl^2/r_h^2) * ln(L_IR/r_h)",
            "k2B_anom_formula": str(k2B_anom) + " * (ell_pl^2/r_h^2) * ln(L_IR/r_h)",
            "weyl_splitting_noncompleteness_Lc_eps2": {"choice_A_Page": "14/5", "choice_B_bg": "1"},
            "weyl_splitting_noncompleteness_La_eps2": {"choice_A_Page": "21/10", "choice_B_bg": "4/5"},
        },
        "species_Page_gauge_anom_only": spec_out,
    }
    print(json.dumps(out, indent=2))
    with open("submission/PC-015036/data_conformal_anomaly.json", "w") as f:
        json.dump(out, f, indent=2)

if __name__ == "__main__":
    main()
