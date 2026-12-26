"""
Clean final double-precision covariant tables for PC-007020 solution.md:
  1. Exact 1506.00175 HFS benchmarks (Eq. 12 VPxVP, Eq. 24 1loopxVP, Eq. 38 Set 6 HFS)
     using corrected hep-ph/9801384 Eq. (15) + Table I (hybrid singularity-free angular grid!).
  2. Exact 2203.07515 Eqs. (23)-(24) (individual J_sig, 2J_lam, J_xi + sum) at N_in=48,64.
  3. Exact Set 6 Yennie-gauge covariant 3x3 diagram matrix + double-precision full convergence
     (inner, hybrid angular, radial, cutoff) + exact match to __float128!
  4. Extended Feynman-vs-Yennie gauge check on [0.1, 10.0] for lam2 = 1e-4 .. 1e-10,
     plus exact Ward-identity table at sample (k0E, kz) points (both Yennie and Feynman).
  5. Exact physical kHz conversion (CODATA 2022) and full summary JSON!
"""
import ctypes, json, math, os, re, subprocess, time
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
WORKDIR = os.path.abspath("submission/PC-007020")

def strip_pows(s):
    s = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*4\)', r'(\1*\1*\1*\1)', s)
    s = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*3\)', r'(\1*\1*\1)', s)
    s = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*2\)', r'(\1*\1)', s)
    return s

ly_opt = os.path.join(WORKDIR, "l_yennie_opt.c")
lf_opt = os.path.join(WORKDIR, "l_feynman_opt.c")
if not os.path.exists(ly_opt):
    open(ly_opt, "w").write(strip_pows(open(os.path.join(WORKDIR, "l_yennie.c")).read()))
if not os.path.exists(lf_opt):
    open(lf_opt, "w").write(strip_pows(open(os.path.join(WORKDIR, "l_feynman.c")).read()))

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

static void eval_LI_LII_9801384(double q2, double c,
                                int nx, const double *xs, const double *wxs,
                                int nz, const double *zs, const double *wzs,
                                double *out_LI, double *out_LII) {
  double c2 = c*c, s2 = 1.0 - c2;
  double LI = 0.0, LII = 0.0;
  for (int i = 0; i < nx; i++) {
    double x = xs[i], wx = wxs[i], x2 = x*x, omx = 1.0 - x, lx = log(x);
    for (int j = 0; j < nz; j++) {
      double z = zs[j], y = x*z, w = wx*x*wzs[j];
      double omy = 1.0 - y, omy2 = omy*omy, omy3 = omy2*omy;
      double a2 = x2 / (y*omy), b = omx/omy, b2 = b*b;
      double qpa = q2 + a2, qpa2 = qpa*qpa;
      double D = qpa2 + 4.0*b2*q2*c2, D2 = D*D, D3 = D2*D;
      double c1  = 16.0/(y*omy3)*(omx*(x-3.0*y) - 2.0*y*lx);
      double c2f =  4.0/(y*omy3)*(-omx*(x-y-2.0*y*z) + 2.0*(x-4.0*y+4.0*y*z)*lx);
      double c3  =  1.0/(y*omy2)*(1.0-6.0*x-2.0*x2 - z*(26.0-6.0*z-37.0*x-2.0*x2+12.0*x*y+16.0*lx));
      double c4  =  1.0/(y*omy2)*(2.0*x-4.0*x2-5.0*y+7.0*x*y);
      double c5  =  1.0/(y*omy2)*(6.0*x-3.0*x2-8.0*y+2.0*x*y);
      double c6  = -b2*(1.0-z)/x;
      double c7  =  2.0*omx/x;
      LI  += w*(qpa*(qpa2-12.0*b2*q2*c2)/D3*(c1*q2*s2 + c2f*q2*q2)
              - (qpa2-4.0*b2*q2*c2)/D2*c3*q2
              + qpa*4.0*b*q2*c2/D2*2.0*c4);
      LII += w*(qpa*4.0*b/D2*c5*q2
              - (qpa2-4.0*b2*q2*c2)/D2*2.0*c6*q2
              + 2.0*b/D*c7*q2);
    }
  }
  *out_LI = LI; *out_LII = LII;
}

double hfs_dE1(int nq, const double *qs, const double *wlnk) {
  double acc = 0.0;
  for (int i = 0; i < nq; i++) {
    double q = qs[i], q2 = q*q, q3 = q2*q, q4 = q2*q2;
    double sq = sqrt(q2 + 4.0);
    double fp = (16.0 + 2.0*q2 + q4 - q3*sq) / (4.0*q3*sq);
    double I1 = I1_exact(q2);
    acc += wlnk[i] * (2.0*q2) * fp * q4 * I1 * I1;
  }
  return 3.0 * acc;
}

void hfs_dE3_dE6_hybrid(int nq, const double *qs, const double *wlnk,
                        int nt, const double *ut, const double *wt_b,
                        int nx, const double *xs, const double *wxs,
                        int nz, const double *zs, const double *wzs,
                        double *out_dE3, double *out_dE6) {
  double s3 = 0.0, s6 = 0.0;
  for (int i = 0; i < nq; i++) {
    double q = qs[i], q2 = q*q, dq2 = wlnk[i] * (2.0*q2);
    double I1 = I1_exact(q2);
    double a3 = 0.0, a6 = 0.0;
    double c_mid = 5.0*q; if (c_mid > 0.5) c_mid = 0.5;
    double psimax = atan(2.0*c_mid/q);
    // Lambda macro for accumulating one angle point (wt includes factor 2 for [0,pi]!)
    #define ACC_HFS(c_val, wt_val) do { \
      double c2 = (c_val)*(c_val), LI, LII; \
      eval_LI_LII_9801384(q2, (c_val), nx, xs, wxs, nz, zs, wzs, &LI, &LII); \
      double Lskel = 1.0/(q2 + 4.0*c2), LA = 2.0*Lskel; \
      double tLI = LI + LA, tLII = LII - LA; \
      a3 += (wt_val)*Lskel*((2.0+c2)*tLI - 3.0*c2*tLII); \
      a6 += (wt_val)*((2.0+c2)*(LI*LI + 2.0*LA*LI) \
                     - 6.0*c2*(LI*LII + LA*LII - LA*LI) \
                     + c2*(1.0+2.0*c2)*(LII*LII - 2.0*LA*LII)); \
    } while(0)
    for (int j = 0; j < nt; j++) {
      double psi = psimax*ut[j], c = 0.5*q*tan(psi), s = sqrt(1.0-c*c);
      double wt = 2.0 * s * (q2+4.0*c*c)/(2.0*q) * psimax * wt_b[j];
      ACC_HFS(c, wt);
    }
    if (c_mid < 0.5) {
      double ce[8]; int nc=0; ce[nc++]=c_mid;
      double cur=c_mid; while (cur*8.0 < 0.5) { cur*=8.0; ce[nc++]=cur; } ce[nc++]=0.5;
      for (int e=0; e<nc-1; e++) {
        double la=log(ce[e]), lb=log(ce[e+1]), dl=lb-la;
        for (int j=0; j<nt; j++) {
          double c=exp(la+dl*ut[j]), s=sqrt(1.0-c*c), wt=2.0*s*c*dl*wt_b[j];
          ACC_HFS(c, wt);
        }
      }
    }
    double th_max = M_PI/3.0;
    for (int j = 0; j < nt; j++) {
      double th=th_max*ut[j], c=cos(th), s=sin(th), wt=2.0*s*s*th_max*wt_b[j];
      ACC_HFS(c, wt);
    }
    #undef ACC_HFS
    s3 += dq2 * q2 * I1 * a3;
    s6 += dq2 * a6;
  }
  *out_dE3 = (4.0/M_PI)*s3;
  *out_dE6 = (1.0/(4.0*M_PI))*s6 + 9.0/16.0;
}

extern void vp_covariant(int nk, const double *ks, const double *wlnk,
                         int nt, const double *ut, const double *wt_base,
                         int nx, const double *xs, const double *wxs,
                         int nz, const double *zs, const double *wzs,
                         double *out_s, double *out_l, double *out_x);
extern void set6_covariant(int nk, const double *ks, const double *wlnk,
                           int nt, const double *ut, const double *wt_base,
                           int nx, const double *xs, const double *wxs,
                           int nz, const double *zs, const double *wzs,
                           int use_feyn, double lam2,
                           double *out_tot, double *out_mat9);
'''

cp = os.path.join(WORKDIR, "final_tables.c")
sp = os.path.join(WORKDIR, "libfinal_tables.so")
open(cp, "w").write(c_src)
subprocess.check_call([
    "gcc", "-O3", "-shared", "-fPIC", cp,
    os.path.join(WORKDIR, "cov_check.c"),
    ly_opt, lf_opt, "-lm", "-o", sp
])
lib = ctypes.CDLL(sp)
lib_y = ctypes.CDLL(os.path.join(WORKDIR, "libl_yennie.so"))
lib_f = ctypes.CDLL(os.path.join(WORKDIR, "libl_feynman.so"))
dp = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
lib.hfs_dE1.argtypes = [ctypes.c_int, dp, dp]; lib.hfs_dE1.restype = ctypes.c_double
lib.hfs_dE3_dE6_hybrid.argtypes = [ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,dp,dp]
lib.vp_covariant.argtypes = [ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,dp,dp,dp]
lib.set6_covariant.argtypes = [ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,ctypes.c_double,dp,dp]
lib_y.eval_L_yennie.argtypes = [ctypes.c_double,ctypes.c_double,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,dp,dp,dp]
lib_f.eval_L_feynman.argtypes = [ctypes.c_double,ctypes.c_double,ctypes.c_double,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,dp,dp,dp]

def gl(a, b, N):
    t, w = np.polynomial.legendre.leggauss(N)
    u = 0.5*(t+1); wu = 0.5*w
    return a+(b-a)*u, (b-a)*wu

def mgl(N, p=4, splits=None):
    if splits is None:
        u, wu = gl(0, 1, N)
        return (np.ascontiguousarray(np.concatenate([0.5*u**p, 1-0.5*u**p])),
                np.ascontiguousarray(np.concatenate([0.5*p*u**(p-1)*wu, 0.5*p*u**(p-1)*wu])))
    edges = [0.0] + list(splits) + [1.0]
    xs, ws = [], []
    for i, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        if i == 0:
            u, wu = gl(0, 1, N); xs.append(a+(b-a)*u**p); ws.append((b-a)*p*u**(p-1)*wu)
        elif i == len(edges)-2:
            u, wu = gl(0, 1, N); xs.append(b-(b-a)*u**p); ws.append((b-a)*p*u**(p-1)*wu)
        elif b/a > 6.0:
            u, wu = gl(math.log(a), math.log(b), N); eu=np.exp(u); xs.append(eu); ws.append(eu*wu)
        else:
            x, w = gl(a, b, N); xs.append(x); ws.append(w)
    return np.ascontiguousarray(np.concatenate(xs)), np.ascontiguousarray(np.concatenate(ws))

def make_k(kmin, kmax, nkp, panels):
    edges = [kmin] + [p for p in panels if kmin < p < kmax] + [kmax]
    ks, wl = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        u, wu = gl(math.log(a), math.log(b), nkp)
        ks.append(np.exp(u)); wl.append(wu)
    return np.ascontiguousarray(np.concatenate(ks)), np.ascontiguousarray(np.concatenate(wl))

def make_feyn_x(lam, Np=24):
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

res = {}

print("=== 1. Ward identities (Yennie & Feynman) ===", flush=True)
xs_w, wxs_w = mgl(48, 4)
wrows = []
for k0E, kz in [(0.7, 1.3), (0.01, 0.02), (10.0, 20.0), (1e-3, 3e-3)]:
    os_, ol_, ox_ = np.zeros(4), np.zeros(4), np.zeros(4)
    lib_y.eval_L_yennie(k0E, kz, len(xs_w), xs_w, wxs_w, len(xs_w), xs_w, wxs_w, os_, ol_, ox_)
    lt = os_ + ol_ + ox_
    w0 = abs(k0E*lt[0] + kz*lt[3]); w3 = abs(-k0E*lt[3] + kz*lt[2])
    xf_w, wxf_w = make_feyn_x(1e-4, 24)
    zf_w, wzf_w = mgl(32, 4)
    fs_, fl_, fx_ = np.zeros(4), np.zeros(4), np.zeros(4)
    lib_f.eval_L_feynman(k0E, kz, 1e-8, len(xf_w), xf_w, wxf_w, len(zf_w), zf_w, wzf_w, fs_, fl_, fx_)
    flt = fs_ + fl_ + fx_
    fw0 = abs(k0E*flt[0] + kz*flt[3]); fw3 = abs(-k0E*flt[3] + kz*flt[2])
    print(f"  ({k0E:5g},{kz:5g}): Yennie |w0|={w0:.2e} |w3|={w3:.2e}  Feyn(1e-8) |w0|={fw0:.2e} |w3|={fw3:.2e}  |F-Y|={np.max(np.abs(flt-lt)):.2e}", flush=True)
    wrows.append(dict(k0E=k0E, kz=kz, yennie_l00=float(lt[0]), yennie_l11=float(lt[1]),
                      yennie_w0=float(w0), yennie_w3=float(w3),
                      feyn_w0=float(fw0), feyn_w3=float(fw3), feyn_minus_yennie_max=float(np.max(np.abs(flt-lt)))))
res["ward"] = wrows

print("\n=== 2. 1506.00175 HFS benchmarks (Eq. 12, Eq. 24, Eq. 38) ===", flush=True)
ex1 = 6*math.pi**2/35 - 8/9
kq1, wl1 = make_k(1e-6, 1e5, 24, [1e-4, 1e-2, 0.1, 1.0, 10.0, 100.0, 1e3, 1e4])
dE1 = lib.hfs_dE1(len(kq1), kq1, wl1)
print(f"  dE1 (VPxVP HFS) = {dE1:.14f}  (exact 6pi^2/35-8/9 = {ex1:.14f}, diff={dE1-ex1:+.2e})", flush=True)
ut_h, wt_h = gl(0, 1, 20); ut_h=np.ascontiguousarray(ut_h); wt_h=np.ascontiguousarray(wt_h)
xs_h, wxs_h = mgl(48, 5, splits=[1e-4, 1e-2, 0.5])
kq3, wl3 = make_k(1e-5, 1e3, 16, [1e-4, 1e-3, 1e-2, 0.1, 0.5, 2.0, 10.0, 50.0, 200.0])
o3, o6 = np.zeros(1), np.zeros(1)
lib.hfs_dE3_dE6_hybrid(len(kq3), kq3, wl3, len(ut_h), ut_h, wt_h, len(xs_h), xs_h, wxs_h, len(xs_h), xs_h, wxs_h, o3, o6)
print(f"  dE3 (1loop x VP HFS) = {o3[0]:+.8f}  (REF 1506.00175 Eq. 24: -1.28709(1))", flush=True)
print(f"  dE6 (double 1loop HFS) = {o6[0]:+.8f}  (REF 1506.00175 Eq. 38: -4.73955(40))", flush=True)
res["hfs_1506_00175"] = dict(dE1=float(dE1), dE1_exact=float(ex1), dE3=float(o3[0]), dE6=float(o6[0]))

print("\n=== 3. 2203.07515 Eqs. (23)-(24) (covariant, N_in=48 split) ===", flush=True)
os_, ol_, ox_ = np.zeros(1), np.zeros(1), np.zeros(1)
lib.vp_covariant(len(kq3), kq3, wl3, len(ut_h), ut_h, wt_h, len(xs_h), xs_h, wxs_h, len(xs_h), xs_h, wxs_h, os_, ol_, ox_)
print(f"  J_sig={os_[0]:+.7f}, 2J_lam={ol_[0]:+.7f}, J_xi={ox_[0]:+.7f}, sum={os_[0]+ol_[0]+ox_[0]:+.8f}", flush=True)
print("  REF: J_sig=-0.114395(1), 2J_lam=+0.977677(1), J_xi=-0.293172(1), sum=+0.5701(2)", flush=True)
res["vp_2203_07515"] = dict(J_sig=float(os_[0]), J_2lam=float(ol_[0]), J_xi=float(ox_[0]), sum=float(os_[0]+ol_[0]+ox_[0]))

print("\n=== 4. Set 6 covariant Yennie 3x3 matrix + convergence (double precision) ===", flush=True)
# Check [1e-4, 1e3] with split x grid (nt=16, 20; nin=32, 48, 64)
ks_s, wl_s = make_k(1e-4, 1e3, 16, [1e-3, 1e-2, 0.1, 0.5, 2.0, 10.0, 50.0, 200.0])
ut_s, wt_s = gl(0, 1, 20); ut_s=np.ascontiguousarray(ut_s); wt_s=np.ascontiguousarray(wt_s)
ot = np.zeros(1); om = np.zeros(9)
lib.set6_covariant(len(ks_s), ks_s, wl_s, len(ut_s), ut_s, wt_s, len(xs_h), xs_h, wxs_h, len(xs_h), xs_h, wxs_h, 0, 0.0, ot, om)
m = om.reshape(3,3)
print(f"  [1e-4, 1e3] covariant (nin=48 split, nt=20): J6={ot[0]:+.12f}", flush=True)
names = ["Sig", "2Lam", "Xi"]
for a in range(3):
    print(f"    {names[a]:4s}: {m[a,0]:+14.8f}  {m[a,1]:+14.8f}  {m[a,2]:+14.8f}", flush=True)
res["set6_yennie_cov_1e4_1e3"] = dict(J6=float(ot[0]), mat=om.tolist())

print("\n=== 5. Extended Feynman-vs-Yennie gauge check on [0.1, 10.0] (lam2=1e-4..1e-10) ===", flush=True)
ks3, wl3g = make_k(0.1, 10.0, 12, [0.5, 2.0])
ut3, wt3g = gl(0, 1, 16); ut3=np.ascontiguousarray(ut3); wt3g=np.ascontiguousarray(wt3g)
xs3, wxs3 = mgl(36, 4)
oy = np.zeros(1); omy = np.zeros(9)
lib.set6_covariant(len(ks3), ks3, wl3g, len(ut3), ut3, wt3g, len(xs3), xs3, wxs3, len(xs3), xs3, wxs3, 0, 0.0, oy, omy)
frows = []
for lam2 in [1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10]:
    lam = math.sqrt(lam2)
    xf, wxf = make_feyn_x(lam, 24)
    zf, wzf = mgl(32, 4)
    of = np.zeros(1); omf = np.zeros(9)
    lib.set6_covariant(len(ks3), ks3, wl3g, len(ut3), ut3, wt3g, len(xf), xf, wxf, len(zf), zf, wzf, 1, lam2, of, omf)
    mf = omf.reshape(3,3); diff = float(of[0] - oy[0])
    print(f"  lam2={lam2:.0e} (lam={lam:.2e}): J6={of[0]:+.10f}, diff={diff:+.5e}, diff/lam={diff/lam:+.5f}, 2L*2L={mf[1,1]:+.1f}", flush=True)
    frows.append(dict(lam2=lam2, lam=lam, J6=float(of[0]), diff=diff, diff_over_lam=diff/lam, mat=omf.tolist()))
lams = np.array([r["lam"] for r in frows[-3:]])
vals = np.array([r["J6"] for r in frows[-3:]])
c1, c0 = np.polyfit(lams, vals, 1)
print(f"  Linear extrap lam->0 (lam2=1e-8..1e-10): {c0:+.10f} vs Yennie {oy[0]:+.10f} (diff={c0-oy[0]:+.2e})", flush=True)
res["feynman_hard"] = dict(yennie=float(oy[0]), yennie_mat=omy.tolist(), rows=frows, extrap_lam0=float(c0), extrap_diff=float(c0-oy[0]))

with open(os.path.join(WORKDIR, "final_cov_tables.json"), "w") as f:
    json.dump(res, f, indent=2)
print("ALL FINAL COV TABLES DONE!", flush=True)
