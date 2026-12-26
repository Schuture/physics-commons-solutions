"""
Generate exact C-level expressions for L_{00}, L_{11}, L_{03}, L_{33}
of the Yennie-gauge 1-loop electron factor (hep-ph/0012372 Eqs. 8, 15-18, 31-33),
check exact Ward identity to machine precision, reproduce:
  - hep-ph/0012372 Eq. (46): -13.0676322...
  - arXiv:2203.07515 Eqs. (23)-(24): J_SigmaP = -0.114395(1), 2J_LambdaP = 0.977677(1), J_XiP = -0.293172(1)
and inspect the k_E -> 0 and k_E -> inf asymptotics of F_L^(1) and F_T^(1)!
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

k0, kz, x, z, Delta_sym = sp.symbols('k0 kz x z Delta')
p = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
k = [k0, sp.Integer(0), sp.Integer(0), kz]
pmk = [p[i] - k[i] for i in range(4)]
Q = [-p[i] + z * k[i] for i in range(4)]
p_dot_k = dot(p, k)
k2 = dot(k, k)
p_dot_Q = dot(p, Q)
Q2 = dot(Q, Q)

ps = slash(p); ks = slash(k); pmks = slash(pmk); Qs = slash(Q)

# Note: for Euclidean k0 = i * k0E, kz real, we evaluate L_{00}, L_{11}, L_{33}, L_{03}
# as functions of (k0E, kz, x, z)!
k0E = sp.Symbol('k0E', real=True)
kE2 = sp.Symbol('kE2', real=True)

def build_F1_mu(mu):
    gm = gam_dn[mu]
    term1 = 3 * gm * (k2 - 2 * p_dot_k + (2 - x) * Delta_sym)
    g_p_gm_pmk_g = sp.zeros(4); g_Q_gm_pmk_g = sp.zeros(4); g_p_gm_Q_g = sp.zeros(4)
    for a in range(4):
        g_p_gm_pmk_g += eta[a] * gam_dn[a] * (ps + I4) * gm * (pmks + I4) * gam_dn[a]
        g_Q_gm_pmk_g += eta[a] * gam_dn[a] * Qs * gm * (pmks + I4) * gam_dn[a]
        g_p_gm_Q_g   += eta[a] * gam_dn[a] * (ps + I4) * gm * Qs * gam_dn[a]
    term2 = -x * (
        3 * g_p_gm_pmk_g - 6 * dot(pmk, Q) * gm + g_Q_gm_pmk_g + g_p_gm_Q_g
        + 2 * gm * (pmks + I4) * Qs + 2 * Qs * (ps + I4) * gm
    )
    term3 = x**2 * (2 * Qs * gm * Qs + Q2 * gm)
    return term1 + term2 + term3

def build_F2_mu(mu):
    gm = gam_dn[mu]
    return 2 * x * (1 - x) * gm * (pmks + I4) * (Qs * ps * Qs - ps * Q2)

def build_spanning():
    Na = [[gam_dn[mu]*(5*ps - 3*ks)*gam_dn[nu] + 4*eta[mu]*I4*(1 if mu==nu else 0)
           + x*(Qs*gam_dn[nu]*gam_dn[mu] + gam_dn[nu]*gam_dn[mu]*Qs + 4*gam_dn[mu]*Qs*gam_dn[nu])
           for nu in range(4)] for mu in range(4)]
    mid = ps + x*Qs - ks + I4
    mid0 = ps + x*Qs - ks
    Nb = [[2*(Qs*gam_dn[mu]*mid*gam_dn[nu] + gam_dn[mu]*mid*gam_dn[nu]*Qs)
           - 12*(1-2*x)*gam_dn[mu]*Qs*gam_dn[nu]
           - 2*x*Qs*gam_dn[nu]*mid0*gam_dn[mu]*Qs
           + 4*x*Q2*eta[mu]*(1 if mu==nu else 0)*I4
           + (2*x*Q2 + 8*p_dot_Q)*gam_dn[mu]*mid*gam_dn[nu]
           for nu in range(4)] for mu in range(4)]
    Nc = [[4*p_dot_Q*gam_dn[mu]*ps*gam_dn[nu] + 2*gam_dn[mu]*Qs*gam_dn[nu]
           for nu in range(4)] for mu in range(4)]
    Nsing = [[4*gam_dn[mu]*(pmks + I4)*gam_dn[nu] for nu in range(4)] for mu in range(4)]
    Nd = [[8*(p_dot_Q**2 - Q2)*gam_dn[mu]*mid*gam_dn[nu] for nu in range(4)] for mu in range(4)]
    M1 = [[-2*Na[mu][nu] for nu in range(4)] for mu in range(4)]
    M2 = [[Nb[mu][nu] + 2*(1-x)*Nc[mu][nu] + 3*Nsing[mu][nu] for nu in range(4)] for mu in range(4)]
    M3 = [[-2*(1-x)*Nd[mu][nu] for nu in range(4)] for mu in range(4)]
    return M1, M2, M3

print("Building traces...")
# Compute dir(k) for (0,0), (1,1), (3,3), (0,3) and note:
# For L_full(k) = L_dir(k) + L_dir(-k)^T (with L_lam symmetrized L_lam + L_lam^T),
# at k = (i k0E, 0, 0, kz):
#   L_full(k) = 2 * Re[ L_dir(k) ] for (0,0),(1,1),(3,3) (even in k0!)
#   and 2 * i * Im[ (L_dir+L_dir^T)/2 ] for (0,3) (odd in k0!).
# Wait: verify with exact complex evaluation!
F1_0 = build_F1_mu(0); F1_1 = build_F1_mu(1); F1_3 = build_F1_mu(3)
F2_0 = build_F2_mu(0); F2_1 = build_F2_mu(1); F2_3 = build_F2_mu(3)
M1, M2, M3 = build_spanning()

# Note: Delta(k) = x + 2*i*k0E*(1-x)*z + kE2*z*(1-x*z) = D_r + i*D_i
# And k2 - 2*k0 = -kE2 - 2*i*k0E
# Let's keep k0 = i*k0E symbolically and split into Re, Im!
def ccode_expr(e):
    # Replace k0 -> I*k0E, kz^2 -> kE2 - k0E^2
    e2 = sp.expand(e.subs(k0, sp.I*k0E))
    re = sp.simplify(sp.re(e2))
    im = sp.simplify(sp.im(e2))
    return sp.ccode(re), sp.ccode(im)

# Wait: make k0E, kz, x, z, Delta_sym symbols with real assumptions for re/im
k0Er, kzr, xr, zr, Dr, Di = sp.symbols('k0E kz x z Dr Di', real=True)
def to_re_im(e):
    e2 = sp.expand(e.subs({k0: sp.I*k0Er, kz: kzr, x: xr, z: zr, Delta_sym: Dr + sp.I*Di}))
    return sp.ccode(sp.re(e2)), sp.ccode(sp.im(e2))

# Build direct traces for (0,0), (1,1), (3,3), (0,3) and (3,0)
entries = [(0,0), (1,1), (3,3), (0,3), (3,0)]
F_map = {0: (F1_0, F2_0), 1: (F1_1, F2_1), 3: (F1_3, F2_3)}

c_lines = [
    '#include <math.h>',
    '#include <complex.h>',
    'typedef struct { double l00, l11, l33, l03_im; } Lcomp;',
    'static inline double complex c_eval_sig(int mu, int nu, double k0E, double kz, double x) {',
    '  double kE2 = k0E*k0E + kz*kz;',
    '  double complex d1 = x + kE2*(1.0-x) + 2.0*I*k0E*(1.0-x);',
    '  double complex f = -3.0*x / d1;',
]
# Sigma traces
for mu, nu in entries:
    t = trP0(gam_dn[mu] * pmks * gam_dn[nu])
    r, im = to_re_im(t)
    c_lines.append(f'  if (mu=={mu} && nu=={nu}) return f * (({r}) + I*({im}));')
c_lines.append('  return 0.0;\n}')

# Full C routine to compute L_sig, 2*L_lam_sym, L_xi for a given (k0E, kz) using 1D/2D Gauss-Legendre
# Notice endpoint behavior near x=0: use substitution x = t^3 or composite GL / tanh-sinh!
c_lines.append('''
static void eval_integrand_lam(double k0E, double kz, double x, double z,
    double complex *o00, double complex *o11, double complex *o33, double complex *o03, double complex *o30) {
  double kE2 = k0E*k0E + kz*kz;
  double Dr = x + kE2*z*(1.0 - x*z);
  double Di = 2.0*k0E*(1.0 - x)*z;
  double complex D = Dr + I*Di;
  double complex invD = 1.0 / D;
  double complex invD2 = invD * invD;
  double complex invP = 1.0 / (-kE2 - 2.0*I*k0E);
''')
for (mu, nu), name in zip(entries, ['o00','o11','o33','o03','o30']):
    t1 = trP0(F_map[mu][0] * (pmks + I4) * gam_dn[nu])
    t2 = trP0(F_map[mu][1] * (pmks + I4) * gam_dn[nu])
    r1, i1 = to_re_im(t1); r2, i2 = to_re_im(t2)
    c_lines.append(f'  *{name} = invP * ( (({r1})+I*({i1}))*invD + (({r2})+I*({i2}))*invD2 );')
c_lines.append('}')

c_lines.append('''
static void eval_integrand_xi(double k0E, double kz, double x, double z,
    double complex *o00, double complex *o11, double complex *o33, double complex *o03, double complex *o30) {
  double kE2 = k0E*k0E + kz*kz;
  double Dr = x + kE2*z*(1.0 - x*z);
  double Di = 2.0*k0E*(1.0 - x)*z;
  double complex D = Dr + I*Di;
  double complex invD = 1.0 / D;
  double complex invD2 = invD * invD;
  double complex invD3 = invD2 * invD;
  double wt = x * (1.0 - z);
''')
for (mu, nu), name in zip(entries, ['o00','o11','o33','o03','o30']):
    t1 = trP0(M1[mu][nu]); t2 = trP0(M2[mu][nu]); t3 = trP0(M3[mu][nu])
    r1, i1 = to_re_im(t1); r2, i2 = to_re_im(t2); r3, i3 = to_re_im(t3)
    c_lines.append(f'  *{name} = wt * ( (({r1})+I*({i1}))*invD + (({r2})+I*({i2}))*invD2 + (({r3})+I*({i3}))*invD3 );')
c_lines.append('}')

# Also add analytic 1D integral? No, write fast tanh-sinh / mapped composite GL in C!
c_lines.append('''
void eval_L_yennie(double k0E, double kz, int nx, const double *xs, const double *wxs,
                   int nz, const double *zs, const double *wzs,
                   double *out_sig, double *out_lam, double *out_xi) {
  // out_*: [l00, l11, l33, l03_im] for full symmetric tensor (dir(k)+dir(-k)^T),
  // normalized WITHOUT alpha/(4*pi) (same normalization as 0012372 Eqs. 8, 15, 31).
  double complex s00=0, s11=0, s33=0, s03=0;
  for (int i=0; i<nx; i++) {
    double x = xs[i], w = wxs[i];
    s00 += w * c_eval_sig(0,0,k0E,kz,x);
    s11 += w * c_eval_sig(1,1,k0E,kz,x);
    s33 += w * c_eval_sig(3,3,k0E,kz,x);
    s03 += w * c_eval_sig(0,3,k0E,kz,x);
  }
  out_sig[0] = 2.0 * creal(s00);
  out_sig[1] = 2.0 * creal(s11);
  out_sig[2] = 2.0 * creal(s33);
  out_sig[3] = 2.0 * cimag(s03);

  double complex l00=0, l11=0, l33=0, l03=0, l30=0;
  double complex x00=0, x11=0, x33=0, x03=0, x30=0;
  for (int i=0; i<nx; i++) {
    double x = xs[i], wx = wxs[i];
    for (int j=0; j<nz; j++) {
      double z = zs[j], w = wx * wzs[j];
      double complex a00,a11,a33,a03,a30;
      eval_integrand_lam(k0E, kz, x, z, &a00,&a11,&a33,&a03,&a30);
      l00 += w*a00; l11 += w*a11; l33 += w*a33; l03 += w*a03; l30 += w*a30;
      eval_integrand_xi(k0E, kz, x, z, &a00,&a11,&a33,&a03,&a30);
      x00 += w*a00; x11 += w*a11; x33 += w*a33; x03 += w*a03; x30 += w*a30;
    }
  }
  // 2*L_lam_sym = L_lam + L_lam^T, then + (k->-k)^T => 2*Re diag, 2*Im(l03+l30)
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

with open('submission/PC-007020/l_yennie.c', 'w') as f:
    f.write('\n'.join(c_lines))
print("Wrote l_yennie.c, compiling...")
subprocess.check_call(['gcc', '-O3', '-shared', '-fPIC', 'submission/PC-007020/l_yennie.c', '-lm', '-o', 'submission/PC-007020/libl_yennie.so'])

lib = ctypes.CDLL(os.path.abspath('submission/PC-007020/libl_yennie.so'))
lib.eval_L_yennie.argtypes = [
    ctypes.c_double, ctypes.c_double,
    ctypes.c_int, np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64),
    ctypes.c_int, np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64),
    np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64),
]

def make_mapped_gl(N, p=4):
    # Composite / power-mapped GL: x = t^p handles x->0, (1-x)->0 singularities smoothly!
    # Split [0,1] into [0,0.5] mapped from 0 and [0.5,1] mapped from 1!
    t, w = np.polynomial.legendre.leggauss(N)
    u = 0.5 * (t + 1.0); wu = 0.5 * w
    x1 = 0.5 * u**p; wx1 = 0.5 * p * u**(p-1) * wu
    x2 = 1.0 - 0.5 * u**p; wx2 = 0.5 * p * u**(p-1) * wu
    xs = np.ascontiguousarray(np.concatenate([x1, x2]))
    ws = np.ascontiguousarray(np.concatenate([wx1, wx2]))
    return xs, ws

def eval_L(k0E, kz, N=64, p=4):
    xs, wxs = make_mapped_gl(N, p)
    osig = np.zeros(4); olam = np.zeros(4); oxi = np.zeros(4)
    lib.eval_L_yennie(k0E, kz, len(xs), xs, wxs, len(xs), xs, wxs, osig, olam, oxi)
    return osig, olam, oxi, osig + olam + oxi

print("\n=== Ward identity check with power-mapped GL ===")
for k0E, kz in [(0.7, 1.3), (0.01, 0.02), (10.0, 20.0), (1e-3, 3e-3)]:
    _, _, _, lt = eval_L(k0E, kz, N=48, p=4)
    w0 = k0E * lt[0] + kz * lt[3]
    w3 = -k0E * lt[3] + kz * lt[2]
    print(f"k0E={k0E:6g}, kz={kz:6g}: l00={lt[0]:+.10e}, l11={lt[1]:+.10e}, |w0|={abs(w0):.2e}, |w3|={abs(w3):.2e}")

print("\n=== Benchmark 1: arXiv:2203.07515 Eqs. (23)-(24) ===")
# J_SigmaP = -0.114395(1), 2*J_LambdaP = 0.977677(1), J_XiP = -0.293172(1), sum = 0.570110!
# Recall Eq. (19) & (22):
#   Delta E_pol^Ps = (alpha^7 m)/(pi^3 n^3) * (1/4) * int d^4k/(i pi^2 k^4) L_{mu nu}(k) H^{mu nu}(k) * 2 k^2 I1(k) * Gtilde(k, m)
# Note Euclidean: d^4k/(i pi^2 k^4) -> (2/pi) int_0^inf (dk/k) int_0^pi dtheta sin^2(theta)
# Remember I1(k) = int_0^1 dv v^2 (1 - v^2/3) / (4 + (1-v^2)*k^2) = analytic!
def I1_func(kE2):
    if kE2 < 1e-6:
        # series in kE2: int_0^1 v^2(1-v^2/3)/4 * (1 - (1-v^2)kE2/4 + ...)
        return (1/3 - 1/15)/4 - kE2/16*(1/3 - 2/15 - 1/5 + 1/21) # exact below via GL
    t, w = np.polynomial.legendre.leggauss(64)
    v = 0.5*(t+1); wv = 0.5*w
    return np.sum(wv * v**2 * (1 - v**2/3) / (4 + (1 - v**2)*kE2))

# Note factor between our L_{mu nu} (which has 1/(4) from alpha/(4pi) already stripped, and direct+crossed included!)
# Check: H_{mu nu}(k) * Gtilde(k, m) = (k^2 g_{mu0}g_{nu0} - (g_{mu0}k_nu+g_{nu0}k_mu)k0 + g_{mu nu}k0^2) / (k0^2 - k^4/4)
# In Euclidean: F_L^H = -4 / (kE^2 + 4 cos^2 theta), F_T^H = +4 cos^2 theta / (kE^2 + 4 cos^2 theta)
# Contract L_{mu nu} H^{mu nu} = F_L^L * F_L^H + 2 * F_T^L * F_T^H!
# Integrate with (2/pi) int_0^inf dkE/kE int_0^pi dtheta sin^2(theta) * (2 kE^2 I1(kE^2))
# Note: factor of 1/2 for direct+crossed (since L already has dir+cr = 2*dir), and 1/(4*pi) from alpha/(4*pi) -> check overall constant against 2203.07515!
xs_in, wxs_in = make_mapped_gl(36, 4)
# Outer integration: kE = tan(phi) for phi in (0, pi/2), theta in (0, pi/2) (symmetric around pi/2!)
tp, wp = np.polynomial.legendre.leggauss(48)
phis = 0.5*(tp+1)*0.5*np.pi; wphis = 0.5*wp*0.5*np.pi
tt, wt = np.polynomial.legendre.leggauss(32)
th = 0.5*(tt+1)*0.5*np.pi; wth = 0.5*wt*0.5*np.pi

J_s, J_l, J_x = 0.0, 0.0, 0.0
for phi, wphi in zip(phis, wphis):
    kE = np.tan(phi)
    dk_over_k = wphi / (np.sin(phi) * np.cos(phi))  # sec^2/tan = 1/(sin cos)
    kE2 = kE * kE
    I1v = I1_func(kE2)
    fac_k = dk_over_k * (2.0 / np.pi) * (2.0 * kE2 * I1v)
    for t_i, w_i in zip(th, wth):
        c = np.cos(t_i); s = np.sin(t_i)
        k0E = kE * c; kz = kE * s
        #Factor 2 because theta in [0, pi/2] instead of [0, pi]!
        wt_ang = 2.0 * w_i * s * s
        denom_H = kE2 + 4.0 * c * c
        FL_H = -4.0 / denom_H
        FT_H =  4.0 * c * c / denom_H
        osig, olam, oxi = np.zeros(4), np.zeros(4), np.zeros(4)
        lib.eval_L_yennie(k0E, kz, len(xs_in), xs_in, wxs_in, len(xs_in), xs_in, wxs_in, osig, olam, oxi)
        # Note: our FL = l00 / s^2, FT = l11
        # Wait: factor of 1/(4*2*4) = ... compute raw ratio to 2203.07515!
        for J_acc, vec in [(0, osig), (1, olam), (2, oxi)]:
            c_val = (vec[0]/(s*s)) * FL_H + 2.0 * vec[1] * FT_H
            if J_acc == 0: J_s += fac_k * wt_ang * c_val
            elif J_acc == 1: J_l += fac_k * wt_ang * c_val
            else: J_x += fac_k * wt_ang * c_val

# In 2203.07515 Eq. (22): pref is (1/4) * (1/4) * (1/2) ... print with 1/32 and 1/16 and 1/8!
for div in [1, 2, 4, 8, 16, 32, 64]:
    print(f"div={div:2d}: J_sig={J_s/div:+.6f}, 2J_lam={J_l/div:+.6f}, J_xi={J_x/div:+.6f}, sum={(J_s+J_l+J_x)/div:+.6f}")
print("REF 2203.07515 Eq. (23)-(24): J_sig=-0.114395(1), 2J_lam=+0.977677(1), J_xi=-0.293172(1), sum=+0.5701(2)")

print("\n=== Benchmark 2: hep-ph/0012372 Eq. (46) (muonium M->inf recoil) ===")
# Check muonium recoil! H_mu_nu -> -H_mu_nu(k) with Gtilde=1 -> FL_H = -1/cos^2(theta) (PV!), FT_H = 1!
# Wait: PV integral of 1/cos^2(theta) is handled by subtracting f(theta=pi/2) or using cos^2 - eps^2 / (cos^2 + eps^2)^2!
for kE in [1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0, 1000.0]:
    for t_val in [0.1, np.pi/4, 1.4]:
        c, s = np.cos(t_val), np.sin(t_val)
        _, _, _, lt = eval_L(kE*c, kE*s, N=48, p=4)
        FL = lt[0]/(s*s); FT = lt[1]
        print(f"kE={kE:7.1e} th={t_val:.2f}: FL={FL:+.8e} (kE*FL={kE*FL:+.6e}), FT={FT:+.8e} (kE*FT={kE*FT:+.6e})")
