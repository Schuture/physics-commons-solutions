"""
Build independent Feynman-gauge 1-loop electron Compton tensor C library
(l_feynman.c -> libl_feynman.so) with photon mass lambda, and verify:
  1. Exact Ward identity k^mu L_{mu nu}^Feyn(k, lambda) = 0 at finite lambda > 0
  2. Exact gauge invariance: L^Feyn(k, lambda -> 0) == L^Yennie(k) pointwise!
"""
import sympy as sp
import numpy as np
import subprocess, ctypes, os

I2 = sp.eye(2); Z2 = sp.zeros(2)
s1 = sp.Matrix([[0, 1], [1, 0]])
s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
s3 = sp.Matrix([[1, 0], [0, -1]])
g0 = sp.BlockMatrix([[I2, Z2], [Z2, -I2]]).as_explicit()
g1 = sp.BlockMatrix([[Z2, s1], [-s1, Z2]]).as_explicit()
g2 = sp.BlockMatrix([[Z2, s2], [-s2, Z2]]).as_explicit()
g3 = sp.BlockMatrix([[Z2, s3], [-s3, Z2]]).as_explicit()
gam_dn = [g0, -g1, -g2, -g3]
eta = [1, -1, -1, -1]
I4 = sp.eye(4)
P0 = (I4 + g0) / 4

def slash(v):
    res = sp.zeros(4)
    for i in range(4):
        res += v[i] * gam_dn[i]
    return res

def trP0(M):
    return sp.expand((P0 * M).trace())

def dot(a, b):
    return sum(eta[i] * a[i] * b[i] for i in range(4))

def g_contract(M):
    res = sp.zeros(4)
    for a in range(4):
        res += eta[a] * gam_dn[a] * M * gam_dn[a]
    return res

k0E, kz, x, z = sp.symbols('k0E kz x z', real=True)
k0 = sp.I * k0E
p = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
k = [k0, sp.Integer(0), sp.Integer(0), kz]
pmk = [p[i] - k[i] for i in range(4)]
ps = slash(p); pmks = slash(pmk)
Q_v = [p[i] - z * k[i] for i in range(4)]
A_v = [p[i] - x * Q_v[i] for i in range(4)]
B_v = [pmk[i] - x * Q_v[i] for i in range(4)]
As_v = slash(A_v); Bs_v = slash(B_v)
A0_v = [(1 - x) * p[i] for i in range(4)]
As0_v = slash(A0_v)

def re_im_c(e):
    e2 = sp.expand(e)
    return sp.ccode(sp.re(e2)), sp.ccode(sp.im(e2))

entries = [(0,0), (1,1), (3,3), (0,3), (3,0)]
c_lines = [
    '#include <math.h>',
    '#include <complex.h>',
    'void eval_L_feynman(double k0E, double kz, double lam2, int nx, const double *xs, const double *wxs,',
    '                    int nz, const double *zs, const double *wzs,',
    '                    double *out_sig, double *out_lam, double *out_xi) {',
    '  double kE2 = k0E*k0E + kz*kz;',
    '  double complex k0 = I*k0E;',
    '  double complex prop = -kE2 - 2.0*k0;',
    '  double complex invP = 1.0 / prop;',
    '  double complex invP2 = invP * invP;',
    '  double complex s00=0, s11=0, s33=0, s03=0;',
    '  double complex l00=0, l11=0, l33=0, l03=0, l30=0;',
    '  double complex x00=0, x11=0, x33=0, x03=0, x30=0;',
    '  // --- Sigma ---',
    '  for (int i=0; i<nx; i++) {',
    '    double x = xs[i], w = wxs[i];',
    '    double D0 = x*x + (1.0-x)*lam2;',
    '    double complex DS = D0 + x*(1.0-x)*(2.0*k0 + kE2);',
    '    double complex lg = clog(D0 / DS);',
    '    double complex cI = 4.0*lg + 4.0*x*(1.0-x*x)/D0;',
    '    double complex cQ = -2.0*(1.0-x)*lg - 4.0*x*(1.0-x*x)/D0;',
]
# Compute trP0(gam_mu (pmks+1) (cI*I4 + cQ*pmks) (pmks+1) gam_nu) / prop^2
for (mu, nu), nm in zip(entries, ['s00','s11','s33','s03','s30']):
    if nm == 's30': continue
    tI = trP0(gam_dn[mu] * (pmks + I4) * (pmks + I4) * gam_dn[nu])
    tQ = trP0(gam_dn[mu] * (pmks + I4) * pmks * (pmks + I4) * gam_dn[nu])
    rI, iI = re_im_c(tI); rQ, iQ = re_im_c(tQ)
    c_lines.append(f'    {nm} += w * invP2 * (cI*(({rI})+I*({iI})) + cQ*(({rQ})+I*({iQ})));')
c_lines.append('  }')

# --- Vertex ---
# EXACT Z1 = Z2 subtraction: Lambda_R^mu(p, q) = Lambda^mu(p, q) + (dSigma/dqslash|_{q=1}) * gamma^mu!
# Where dSigma/dqslash|_{q=1} = int_0^1 dx [ 2*(1-x)*log(D0) + 2*(1-x) + 4*x*(1-x*x)/D0 ]
#   (1D integral over x, matching int_0^1 dz = 1!)
# So Lambda_R^mu = int_0^1 dx [ (2*x*(-log(DV)-2) + dSig_x) * gam_mu - (x/DV) * g^a(As+1)gam_mu(Bs+1)g_a ]
c_lines.append('''
  for (int i=0; i<nx; i++) {
    double x = xs[i], wx = wxs[i];
    double D0 = x*x + (1.0-x)*lam2;
    double dSig_x = 2.0*(1.0-x)*log(D0) + 2.0*(1.0-x) + 4.0*x*(1.0-x*x)/D0;
    for (int j=0; j<nz; j++) {
      double z = zs[j], w = wx * wzs[j];
      double complex DV = D0 + 2.0*x*(1.0-x)*z*k0 + x*z*(1.0-x*z)*kE2;
      double complex c_gam = -2.0*x*(clog(DV) + 2.0) + dSig_x;
      double complex m_x_DV = -x / DV;
''')
for (mu, nu), nm in zip(entries, ['l00','l11','l33','l03','l30']):
    tg = trP0(gam_dn[mu] * (pmks + I4) * gam_dn[nu])
    tV = trP0(g_contract((As_v + I4) * gam_dn[mu] * (Bs_v + I4)) * (pmks + I4) * gam_dn[nu])
    rg, ig = re_im_c(tg); rV, iV = re_im_c(tV)
    c_lines.append(f'      {nm} += w * invP * (c_gam*(({rg})+I*({ig})) + m_x_DV*(({rV})+I*({iV})));')
c_lines.append('    }\n  }')

# --- Spanning photon (jellyfish) ---
# Numerator: gamma^a (As_v + 1) gamma_mu (Bs_v + 1) gamma_nu (As_v + 1) gamma_a
# Quadratic in l': gamma^a (-l'_slash) gamma_mu (-l'_slash) gamma_nu (As_v+1) gamma_a
#                + gamma^a (-l'_slash) gamma_mu (Bs_v+1) gamma_nu (-l'_slash) gamma_a
#                + gamma^a (As_v+1) gamma_mu (-l'_slash) gamma_nu (-l'_slash) gamma_a
# with l'_b l'_c -> eta_b delta_{bc} (1/4) l'^2, and n=4 integral gives:
#   const term: +x^2*(1-z) / D_V^2
#   quad term:  -x^2*(1-z) / (2 D_V) * (1/4) * sum_b eta_b [...]
print("Computing spanning photon Feynman-gauge numerators...")
def span_const(mu, nu):
    return g_contract((As_v + I4) * gam_dn[mu] * (Bs_v + I4) * gam_dn[nu] * (As_v + I4))

def span_quad(mu, nu):
    res = sp.zeros(4)
    for b in range(4):
        gb = gam_dn[b]
        res += eta[b] * g_contract(
            gb * gam_dn[mu] * gb * gam_dn[nu] * (As_v + I4)
            + gb * gam_dn[mu] * (Bs_v + I4) * gam_dn[nu] * gb
            + (As_v + I4) * gam_dn[mu] * gb * gam_dn[nu] * gb
        )
    return res

c_lines.append('''
  for (int i=0; i<nx; i++) {
    double x = xs[i], wx = wxs[i];
    double D0 = x*x + (1.0-x)*lam2;
    for (int j=0; j<nz; j++) {
      double z = zs[j], w = wx * wzs[j];
      double complex DV = D0 + 2.0*x*(1.0-x)*z*k0 + x*z*(1.0-x*z)*kE2;
      double wt = x*x*(1.0-z);
      double complex fC = wt / (DV * DV);
      double complex fQ = -wt / (2.0 * DV);
''')
for (mu, nu), nm in zip(entries, ['x00','x11','x33','x03','x30']):
    tc = trP0(span_const(mu, nu))
    tq = trP0(span_quad(mu, nu))
    rc, ic = re_im_c(tc); rq, iq = re_im_c(tq)
    c_lines.append(f'      {nm} += w * (fC*(({rc})+I*({ic})) + fQ*(({rq})+I*({iq})));')
c_lines.append('    }\n  }')

c_lines.append('''
  out_sig[0] = 2.0 * creal(s00);
  out_sig[1] = 2.0 * creal(s11);
  out_sig[2] = 2.0 * creal(s33);
  out_sig[3] = 2.0 * cimag(s03);

  out_lam[0] = 4.0 * creal(l00);
  out_lam[1] = 4.0 * creal(l11);
  out_lam[2] = 4.0 * creal(l33);
  out_lam[3] = 2.0 * cimag(l03 + l30);

  out_xi[0] = 2.0 * creal(x00);
  out_xi[1] = 2.0 * creal(x11);
  out_xi[2] = 2.0 * creal(x33);
  out_xi[3] = cimag(x03 + x30);
}
''')

with open('submission/PC-007020/l_feynman.c', 'w') as f:
    f.write('\n'.join(c_lines))
print("Compiling l_feynman.c...")
subprocess.check_call(['gcc', '-O3', '-shared', '-fPIC', 'submission/PC-007020/l_feynman.c', '-lm', '-o', 'submission/PC-007020/libl_feynman.so'])

lib_y = ctypes.CDLL(os.path.abspath('submission/PC-007020/libl_yennie.so'))
lib_f = ctypes.CDLL(os.path.abspath('submission/PC-007020/libl_feynman.so'))
sig_y = [ctypes.c_double, ctypes.c_double, ctypes.c_int, np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64),
         ctypes.c_int, np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64),
         np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64)]
lib_y.eval_L_yennie.argtypes = sig_y
lib_f.eval_L_feynman.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_double] + sig_y[2:]

def make_mapped_gl(N, p=4):
    t, w = np.polynomial.legendre.leggauss(N)
    u = 0.5*(t+1); wu = 0.5*w
    return (np.ascontiguousarray(np.concatenate([0.5*u**p, 1-0.5*u**p])),
            np.ascontiguousarray(np.concatenate([0.5*p*u**(p-1)*wu, 0.5*p*u**(p-1)*wu])))

xs, wxs = make_mapped_gl(64, 5)
print("\n=== GAUGE INVARIANCE TEST: FEYNMAN (lam -> 0) vs YENNIE (lam = 0) ===")
for k0E_v, kz_v in [(0.7, 1.3), (0.1, 0.2), (1.0, 0.5), (5.0, 3.0)]:
    sy, ly, xy = np.zeros(4), np.zeros(4), np.zeros(4)
    lib_y.eval_L_yennie(k0E_v, kz_v, len(xs), xs, wxs, len(xs), xs, wxs, sy, ly, xy)
    ty = sy + ly + xy
    print(f"\nPoint (k0E={k0E_v}, kz={kz_v}):")
    print(f"  Yennie (sig/lam/xi): l00=({sy[0]:+.6f}, {ly[0]:+.6f}, {xy[0]:+.6f}) -> tot={ty[0]:+.10f}, l11={ty[1]:+.10f}")
    for l2 in [1e-4, 1e-6, 1e-8]:
        sf, lf, xf = np.zeros(4), np.zeros(4), np.zeros(4)
        lib_f.eval_L_feynman(k0E_v, kz_v, l2, len(xs), xs, wxs, len(xs), xs, wxs, sf, lf, xf)
        tf = sf + lf + xf
        w0 = k0E_v * tf[0] + kz_v * tf[3]
        w3 = -k0E_v * tf[3] + kz_v * tf[2]
        # Check BOTH +tf and -tf!
        print(f"  Feyn l2={l2:.0e}: l00=({sf[0]:+.6f}, {lf[0]:+.6f}, {xf[0]:+.6f}) -> tot={tf[0]:+.10f}, l11={tf[1]:+.10f}, diff(+)=({abs(tf[0]-ty[0]):.2e},{abs(tf[1]-ty[1]):.2e}), diff(-)=({abs(tf[0]+ty[0]):.2e},{abs(tf[1]+ty[1]):.2e}), |w|=({abs(w0):.1e},{abs(w3):.1e})")
