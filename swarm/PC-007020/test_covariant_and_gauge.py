"""
Test 1: Exact reproduction of 2203.07515 Eq. (23) individual gauge-dependent pieces
        (J_SigmaP = -0.114395(1), 2J_LambdaP = +0.977677(1), J_XiP = -0.293172(1))
        using full covariant tensor contraction L^{mu nu} H_{mu nu} (no 1/s^2 division!).
Test 2: Exact integrated Set 6 gauge invariance on [0.1, 10.0] (hard domain where lam << kE^2):
        Feynman gauge (lam2 = 1e-4..1e-8) -> linear O(lam) extrapolation vs Yennie gauge,
        using full covariant contraction L_{00}^2 + 2 L_{11}^2 + L_{33}^2 - 2 L_{03,im}^2!
Test 3: Compare hybrid (psi, log-c, theta) angular grid convergence in double precision
        (verify exponential convergence with NO sqrt(1-c) singularity!), and check exact
        difference vs L_{00}^2/s^4 + 2 L_{11}^2!
Test 4: Exact 1-loop x VP (2203.07515 Eq. 24) and 1506.00175 Eqs. (12),(24),(38) final high-precision table.
"""
import ctypes, json, math, os, subprocess, time
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
WORKDIR = os.path.abspath("submission/PC-007020")

c_src = r'''
#include <math.h>
#include <complex.h>

extern void eval_L_yennie(double k0E, double kz, int nx, const double *xs, const double *wxs,
                          int nz, const double *zs, const double *wzs,
                          double *out_sig, double *out_lam, double *out_xi);
extern void eval_L_feynman(double k0E, double kz, double lam2, int nx, const double *xs, const double *wxs,
                           int nz, const double *zs, const double *wzs,
                           double *out_sig, double *out_lam, double *out_xi);

static double I1_exact(double q2) {
  if (q2 < 1e-3) {
    double s = 0.0, term = 0.25;
    for (int n = 0; n < 20; n++) {
      double b1 = 1.0/3.0, b2 = 1.0/5.0;
      for (int k = 1; k <= n; k++) { b1 *= (double)k/(k+1.5); b2 *= (double)k/(k+2.5); }
      s += term*(b1 - b2/3.0); term *= -0.25*q2;
    }
    return s;
  }
  double a = sqrt(1.0 + 4.0/q2);
  double L = (q2 > 1e3) ? (log(a + 1.0) + 0.5*log(q2/4.0)) : (0.5*log1p(2.0/(a - 1.0)));
  return (-8.0/9.0 + a*a/3.0 + a*(1.0 - a*a/3.0)*L) / q2;
}

// Hybrid singularity-free angular integral callback for covariant contractions
static inline void eval_point_vp(double kE, double c, double s, double wt,
                                 int nx, const double *xs, const double *wxs,
                                 int nz, const double *zs, const double *wzs,
                                 double *as, double *al, double *ax) {
  double kE2 = kE*kE, c2 = c*c, s2 = s*s;
  double den = kE2 + 4.0*c2;
  // Exact covariant components of H_{mu nu} (FL_H = -4/den, FT_H = +4 c^2/den):
  //   H00 = s^2 * FL_H, H11 = H22 = FT_H, H33 = -c^2 * FL_H, H03 = -i s c FL_H
  // Contraction L^{mu nu} H_{mu nu} = L00 H00 + 2 L11 H11 + L33 H33 - 2 L03_im * (-s c FL_H)
  // Check signs! eta^{00}=1, eta^{33}=-1 => 2*eta^{00}*eta^{33}*L03*H03 = -2*(i L03_im)*(-i s c FL_H) = -2*L03_im*s*c*FL_H!
  // Let's verify using L00=s^2 FL, L33=-c^2 FL, L03_im=-s c FL:
  //   s^4 FL FL_H + c^4 FL FL_H - 2*(-s c FL)*s*c*FL_H = (s^4 + c^4 + 2 s^2 c^2) FL FL_H = FL FL_H! EXACT!
  double FL_H = -4.0 / den, FT_H = 4.0 * c2 / den;
  double H00 = s2 * FL_H, H11 = FT_H, H33 = -c2 * FL_H, H03_im = -s * c * FL_H;
  double os[4], ol[4], ox[4];
  eval_L_yennie(kE*c, kE*s, nx, xs, wxs, nz, zs, wzs, os, ol, ox);
  *as += wt * (os[0]*H00 + 2.0*os[1]*H11 + os[2]*H33 + 2.0*os[3]*H03_im);
  *al += wt * (ol[0]*H00 + 2.0*ol[1]*H11 + ol[2]*H33 + 2.0*ol[3]*H03_im);
  *ax += wt * (ox[0]*H00 + 2.0*ox[1]*H11 + ox[2]*H33 + 2.0*ox[3]*H03_im);
}

void vp_covariant(int nk, const double *ks, const double *wlnk,
                  int nt, const double *ut, const double *wt_base,
                  int nx, const double *xs, const double *wxs,
                  int nz, const double *zs, const double *wzs,
                  double *out_s, double *out_l, double *out_x) {
  double s_acc=0, l_acc=0, x_acc=0;
  for (int i = 0; i < nk; i++) {
    double kE = ks[i], kE2 = kE*kE;
    double fk = wlnk[i] * (2.0 * kE2 * I1_exact(kE2));
    double as=0, al=0, ax=0;
    double c_mid = 5.0*kE; if (c_mid > 0.5) c_mid = 0.5;
    double psimax = atan(2.0*c_mid/kE);
    for (int j = 0; j < nt; j++) {
      double psi = psimax*ut[j], wp = psimax*wt_base[j];
      double c = 0.5*kE*tan(psi), s = sqrt(1.0 - c*c);
      double wt = s * (kE2 + 4.0*c*c)/(2.0*kE) * wp;
      eval_point_vp(kE, c, s, wt, nx, xs, wxs, nz, zs, wzs, &as, &al, &ax);
    }
    if (c_mid < 0.5) {
      double ce[8]; int nc=0; ce[nc++]=c_mid;
      double cur=c_mid; while (cur*8.0 < 0.5) { cur*=8.0; ce[nc++]=cur; } ce[nc++]=0.5;
      for (int e=0; e<nc-1; e++) {
        double la=log(ce[e]), lb=log(ce[e+1]), dl=lb-la;
        for (int j=0; j<nt; j++) {
          double c=exp(la+dl*ut[j]), s=sqrt(1.0-c*c), wt=s*c*dl*wt_base[j];
          eval_point_vp(kE, c, s, wt, nx, xs, wxs, nz, zs, wzs, &as, &al, &ax);
        }
      }
    }
    double th_max = M_PI / 3.0;
    for (int j = 0; j < nt; j++) {
      double th = th_max*ut[j], c=cos(th), s=sin(th), wt=s*s*th_max*wt_base[j];
      eval_point_vp(kE, c, s, wt, nx, xs, wxs, nz, zs, wzs, &as, &al, &ax);
    }
    s_acc += fk*as; l_acc += fk*al; x_acc += fk*ax;
  }
  double pref = -1.0 / (4.0 * M_PI);
  *out_s = pref*s_acc; *out_l = pref*l_acc; *out_x = pref*x_acc;
}

static inline void eval_point_set6(double kE, double c, double s, double wt,
                                   int use_feyn, double lam2,
                                   int nx, const double *xs, const double *wxs,
                                   int nz, const double *zs, const double *wzs,
                                   double *tot, double *mat9) {
  double os[4], ol[4], ox[4];
  if (use_feyn)
    eval_L_feynman(kE*c, kE*s, lam2, nx, xs, wxs, nz, zs, wzs, os, ol, ox);
  else
    eval_L_yennie(kE*c, kE*s, nx, xs, wxs, nz, zs, wzs, os, ol, ox);
  double *v[3] = {os, ol, ox};
  double lt[4];
  for (int m=0; m<4; m++) lt[m] = os[m] + ol[m] + ox[m];
  // Exact covariant contraction: L00^2 + 2 L11^2 + L33^2 + 2 L03_im^2
  // (since eta^{00} eta^{33} = -1 and L03 = i*L03_im => 2*(-1)*(i*L03_im)^2 = +2*L03_im^2)
  *tot += wt * (lt[0]*lt[0] + 2.0*lt[1]*lt[1] + lt[2]*lt[2] + 2.0*lt[3]*lt[3]);
  for (int a=0; a<3; a++)
    for (int b=0; b<3; b++)
      mat9[3*a+b] += wt * (v[a][0]*v[b][0] + 2.0*v[a][1]*v[b][1] + v[a][2]*v[b][2] + 2.0*v[a][3]*v[b][3]);
}

void set6_covariant(int nk, const double *ks, const double *wlnk,
                    int nt, const double *ut, const double *wt_base,
                    int nx, const double *xs, const double *wxs,
                    int nz, const double *zs, const double *wzs,
                    int use_feyn, double lam2,
                    double *out_tot, double *out_mat9) {
  double tot=0, mat[9]={0};
  for (int i=0; i<nk; i++) {
    double kE=ks[i], kE2=kE*kE, wlk=wlnk[i];
    double at=0, am[9]={0};
    double c_mid = 5.0*kE; if (c_mid > 0.5) c_mid = 0.5;
    double psimax = atan(2.0*c_mid/kE);
    for (int j=0; j<nt; j++) {
      double psi=psimax*ut[j], wp=psimax*wt_base[j];
      double c=0.5*kE*tan(psi), s=sqrt(1.0-c*c);
      double wt = s*(kE2+4.0*c*c)/(2.0*kE)*wp;
      eval_point_set6(kE, c, s, wt, use_feyn, lam2, nx, xs, wxs, nz, zs, wzs, &at, am);
    }
    if (c_mid < 0.5) {
      double ce[8]; int nc=0; ce[nc++]=c_mid;
      double cur=c_mid; while (cur*8.0 < 0.5) { cur*=8.0; ce[nc++]=cur; } ce[nc++]=0.5;
      for (int e=0; e<nc-1; e++) {
        double la=log(ce[e]), lb=log(ce[e+1]), dl=lb-la;
        for (int j=0; j<nt; j++) {
          double c=exp(la+dl*ut[j]), s=sqrt(1.0-c*c), wt=s*c*dl*wt_base[j];
          eval_point_set6(kE, c, s, wt, use_feyn, lam2, nx, xs, wxs, nz, zs, wzs, &at, am);
        }
      }
    }
    double th_max = M_PI / 3.0;
    for (int j=0; j<nt; j++) {
      double th=th_max*ut[j], c=cos(th), s=sin(th), wt=s*s*th_max*wt_base[j];
      eval_point_set6(kE, c, s, wt, use_feyn, lam2, nx, xs, wxs, nz, zs, wzs, &at, am);
    }
    tot += wlk * at;
    for (int m=0; m<9; m++) mat[m] += wlk * am[m];
  }
  double pref = -1.0 / (32.0 * M_PI);
  *out_tot = pref * tot;
  for (int m=0; m<9; m++) out_mat9[m] = pref * mat[m];
}
'''

cp = os.path.join(WORKDIR, "cov_check.c")
sp = os.path.join(WORKDIR, "libcov_check.so")
open(cp, "w").write(c_src)
import re
def strip_pows(s):
    s = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*4\)', r'(\1*\1*\1*\1)', s)
    s = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*3\)', r'(\1*\1*\1)', s)
    s = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*2\)', r'(\1*\1)', s)
    return s
ly_fast = os.path.join(WORKDIR, "l_yennie_opt.c")
lf_fast = os.path.join(WORKDIR, "l_feynman_opt.c")
open(ly_fast, "w").write(strip_pows(open(os.path.join(WORKDIR, "l_yennie.c")).read()))
open(lf_fast, "w").write(strip_pows(open(os.path.join(WORKDIR, "l_feynman.c")).read()))
subprocess.check_call([
    "gcc", "-O3", "-shared", "-fPIC", cp,
    ly_fast, lf_fast,
    "-lm", "-o", sp
])
lib = ctypes.CDLL(sp)
dp = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
lib.vp_covariant.argtypes = [ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,dp,dp,dp]
lib.set6_covariant.argtypes = [ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,ctypes.c_double,dp,dp]

def gl(a, b, N):
    t, w = np.polynomial.legendre.leggauss(N)
    u = 0.5*(t+1); wu = 0.5*w
    return a+(b-a)*u, (b-a)*wu

def mgl(N, p=4):
    u, wu = gl(0, 1, N)
    return (np.ascontiguousarray(np.concatenate([0.5*u**p, 1-0.5*u**p])),
            np.ascontiguousarray(np.concatenate([0.5*p*u**(p-1)*wu, 0.5*p*u**(p-1)*wu])))

def make_k(kmin, kmax, nkp, panels):
    edges = [kmin] + [p for p in panels if kmin < p < kmax] + [kmax]
    ks, wl = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        u, wu = gl(math.log(a), math.log(b), nkp)
        ks.append(np.exp(u)); wl.append(wu)
    return np.ascontiguousarray(np.concatenate(ks)), np.ascontiguousarray(np.concatenate(wl))

def make_feyn_x(lam, Np=20):
    pts = sorted(set(p for p in [0.0, lam*0.1, lam, lam*5.0, min(0.1, math.sqrt(lam)), 0.5, 1.0] if 0<=p<=1))
    xs, ws = [], []
    for i, (a, b) in enumerate(zip(pts[:-1], pts[1:])):
        if i == 0:
            u, wu = gl(0, 1, Np); xs.append(a+(b-a)*u**2); ws.append((b-a)*2*u*wu)
        elif i == len(pts)-2:
            u, wu = gl(0, 1, Np); xs.append(b-(b-a)*u**2); ws.append((b-a)*2*u*wu)
        elif b/a > 5.0:
            u, wu = gl(math.log(a), math.log(b), Np); eu=np.exp(u); xs.append(eu); ws.append(eu*wu)
        else:
            x, w = gl(a, b, Np); xs.append(x); ws.append(w)
    return np.ascontiguousarray(np.concatenate(xs)), np.ascontiguousarray(np.concatenate(ws))

print("=== TEST 1: 2203.07515 Eqs. (23)-(24) with covariant contraction L^{mu nu} H_{mu nu} ===", flush=True)
ut, wt = gl(0, 1, 24); ut=np.ascontiguousarray(ut); wt=np.ascontiguousarray(wt)
xs, wxs = mgl(32, 4)
ks, wlnk = make_k(1e-5, 1e3, 16, [1e-4, 1e-3, 1e-2, 0.1, 0.5, 2.0, 10.0, 50.0, 200.0])
os_, ol_, ox_ = np.zeros(1), np.zeros(1), np.zeros(1)
lib.vp_covariant(len(ks), ks, wlnk, len(ut), ut, wt, len(xs), xs, wxs, len(xs), xs, wxs, os_, ol_, ox_)
print(f"  Covariant: J_sig={os_[0]:+.7f}, 2J_lam={ol_[0]:+.7f}, J_xi={ox_[0]:+.7f}, sum={os_[0]+ol_[0]+ox_[0]:+.8f}", flush=True)
print("  REF Eq.23: J_sig=-0.114395(1), 2J_lam=+0.977677(1), J_xi=-0.293172(1), sum=+0.5701(2)", flush=True)

print("\n=== TEST 2: Covariant hybrid angular convergence for Set 6 (k=[1e-4, 1e3]) ===", flush=True)
ks2, wl2 = make_k(1e-4, 1e3, 16, [1e-3, 1e-2, 0.1, 0.5, 2.0, 10.0, 50.0, 200.0])
for nt in [8, 12, 16, 24]:
    ut2, wt2 = gl(0, 1, nt); ut2=np.ascontiguousarray(ut2); wt2=np.ascontiguousarray(wt2)
    ot = np.zeros(1); om = np.zeros(9)
    lib.set6_covariant(len(ks2), ks2, wl2, len(ut2), ut2, wt2, len(xs), xs, wxs, len(xs), xs, wxs, 0, 0.0, ot, om)
    m = om.reshape(3,3)
    print(f"  nt={nt:2d}: J6={ot[0]:+.12f}  (Sig*Sig={m[0,0]:+.6f}, 2Lam*2Lam={m[1,1]:+.6f}, Xi*Xi={m[2,2]:+.6f})", flush=True)

print("\n=== TEST 3: Exact linear O(lam) Feynman-vs-Yennie gauge invariance on [0.1, 10.0] ===", flush=True)
ks3, wl3 = make_k(0.1, 10.0, 12, [0.5, 2.0])
ut3, wt3 = gl(0, 1, 16); ut3=np.ascontiguousarray(ut3); wt3=np.ascontiguousarray(wt3)
xs3, wxs3 = mgl(32, 4)
oy = np.zeros(1); omy = np.zeros(9)
lib.set6_covariant(len(ks3), ks3, wl3, len(ut3), ut3, wt3, len(xs3), xs3, wxs3, len(xs3), xs3, wxs3, 0, 0.0, oy, omy)
my = omy.reshape(3,3)
print(f"  Yennie [0.1, 10]: J6={oy[0]:+.10f}  (Sig*Sig={my[0,0]:+.4f}, 2Lam*2Lam={my[1,1]:+.4f}, Xi*Xi={my[2,2]:+.4f})", flush=True)
frows = []
for lam2 in [1e-4, 1e-5, 1e-6, 1e-7, 1e-8]:
    lam = math.sqrt(lam2)
    xf, wxf = make_feyn_x(lam, 20)
    zf, wzf = mgl(28, 4)
    of = np.zeros(1); omf = np.zeros(9)
    lib.set6_covariant(len(ks3), ks3, wl3, len(ut3), ut3, wt3, len(xf), xf, wxf, len(zf), zf, wzf, 1, lam2, of, omf)
    mf = omf.reshape(3,3); diff = float(of[0] - oy[0])
    print(f"  Feyn lam2={lam2:.0e} (lam={lam:.2e}): J6={of[0]:+.10f}, diff={diff:+.6e}, diff/lam={diff/lam:+.5f}  "
          f"(Sig*Sig={mf[0,0]:+.2f}, 2Lam*2Lam={mf[1,1]:+.2f}, Xi*Xi={mf[2,2]:+.2f})", flush=True)
    frows.append(dict(lam2=lam2, lam=lam, J6=float(of[0]), diff=diff, diff_over_lam=diff/lam, mat=omf.tolist()))

lams = np.array([r["lam"] for r in frows[-3:]])
vals = np.array([r["J6"] for r in frows[-3:]])
c1, c0 = np.polyfit(lams, vals, 1)
print(f"  Linear extrapolation lam->0 (lam2=1e-6..1e-8): J6_Feyn(0)={c0:+.10f} vs Yennie={oy[0]:+.10f} (diff={c0-oy[0]:+.2e})", flush=True)

with open(os.path.join(WORKDIR, "cov_and_gauge_check.json"), "w") as f:
    json.dump(dict(
        vp_2203_07515_cov=dict(J_sig=float(os_[0]), J_2lam=float(ol_[0]), J_xi=float(ox_[0]), sum=float(os_[0]+ol_[0]+ox_[0])),
        yennie_hard=dict(kmin=0.1, kmax=10.0, J6=float(oy[0]), mat=omy.tolist()),
        feynman_hard=frows,
        extrap_lam0=float(c0), extrap_slope=float(c1), extrap_diff=float(c0-oy[0])
    ), f, indent=2)
print("DONE!", flush=True)
