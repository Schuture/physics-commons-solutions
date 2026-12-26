"""
Build and run high-precision Set 6 (hard spin-independent double-one-loop-electron-factor
two-photon exchange in positronium) computation using single-threaded C (OMP_NUM_THREADS=1).

Generates submission/PC-007020/set6_driver.c (reusing exact SymPy-derived formulas from
l_yennie.c and l_feynman.c, optimized to compute only l00 and l11 with hoisted powers),
compiles libset6.so, checks agreement against libl_yennie.so & libl_feynman.so to <1e-14,
and outputs:
  - convergence_set6.json
  - f6_profile.csv
  - feynman_gauge_set6.json
  - benchmark_summary.json
"""
import ctypes, json, math, os, re, subprocess, time
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
WORKDIR = os.path.abspath("submission/PC-007020")

def extract_body(path, tag):
    txt = open(path).read()
    m = re.search(tag, txt, re.S)
    if not m:
        raise RuntimeError(f"Could not find {tag} in {path}")
    return m.group(1)

def optimize_pows(expr):
    # Replace pow(var, 2/3/4) with multiplications for ~3x faster C inner loop
    expr = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*4\)', r'(\1*\1*\1*\1)', expr)
    expr = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*3\)', r'(\1*\1*\1)', expr)
    expr = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*2\)', r'(\1*\1)', expr)
    return expr

# Parse o00 and o11 from l_yennie.c
y_txt = open(os.path.join(WORKDIR, "l_yennie.c")).read()
y_lam_00 = optimize_pows(re.search(r'eval_integrand_lam.*?\*o00 = (.*?);\n', y_txt, re.S).group(1))
y_lam_11 = optimize_pows(re.search(r'eval_integrand_lam.*?\*o11 = (.*?);\n', y_txt, re.S).group(1))
y_xi_00  = optimize_pows(re.search(r'eval_integrand_xi.*?\*o00 = (.*?);\n', y_txt, re.S).group(1))
y_xi_11  = optimize_pows(re.search(r'eval_integrand_xi.*?\*o11 = (.*?);\n', y_txt, re.S).group(1))

# Parse s00,s11,l00,l11,x00,x11 from l_feynman.c
f_txt = open(os.path.join(WORKDIR, "l_feynman.c")).read()
f_s00 = optimize_pows(re.search(r's00 \+= (.*?);\n', f_txt, re.S).group(1))
f_s11 = optimize_pows(re.search(r's11 \+= (.*?);\n', f_txt, re.S).group(1))
f_l00 = optimize_pows(re.search(r'l00 \+= (.*?);\n', f_txt, re.S).group(1))
f_l11 = optimize_pows(re.search(r'l11 \+= (.*?);\n', f_txt, re.S).group(1))
f_x00 = optimize_pows(re.search(r'x00 \+= (.*?);\n', f_txt, re.S).group(1))
f_x11 = optimize_pows(re.search(r'x11 \+= (.*?);\n', f_txt, re.S).group(1))

c_code = f'''
#include <math.h>
#include <complex.h>

void eval_yennie_00_11(double k0E, double kz,
                       int nx, const double *xs, const double *wxs,
                       int nz, const double *zs, const double *wzs,
                       double *sig2, double *lam2, double *xi2) {{
  double kE2 = k0E*k0E + kz*kz;
  double complex invP = 1.0 / (-kE2 - 2.0*I*k0E);
  double complex s00 = 0.0, s11 = 0.0;
  for (int i = 0; i < nx; i++) {{
    double x = xs[i], w = wxs[i];
    double complex d1 = x + kE2*(1.0-x) + 2.0*I*k0E*(1.0-x);
    double complex f = (-3.0*x / d1) * (1.0 - I*k0E);
    s00 += w * f;
    s11 += w * f;
  }}
  sig2[0] = 2.0 * creal(s00);
  sig2[1] = 2.0 * creal(s11);

  double complex l00 = 0.0, l11 = 0.0, x00 = 0.0, x11 = 0.0;
  for (int i = 0; i < nx; i++) {{
    double x = xs[i], wx = wxs[i];
    double omx = 1.0 - x;
    for (int j = 0; j < nz; j++) {{
      double z = zs[j], w = wx * wzs[j];
      double Dr = x + kE2*z*(1.0 - x*z);
      double Di = 2.0*k0E*omx*z;
      double complex invD = 1.0 / (Dr + I*Di);
      double complex invD2 = invD * invD;
      double complex invD3 = invD2 * invD;
      double wt = x * (1.0 - z);
      l00 += w * ({y_lam_00});
      l11 += w * ({y_lam_11});
      x00 += w * ({y_xi_00});
      x11 += w * ({y_xi_11});
    }}
  }}
  lam2[0] = 4.0 * creal(l00);
  lam2[1] = 4.0 * creal(l11);
  xi2[0]  = 2.0 * creal(x00);
  xi2[1]  = 2.0 * creal(x11);
}}

void eval_feynman_00_11(double k0E, double kz, double lam2_ph,
                        int nx, const double *xs, const double *wxs,
                        int nz, const double *zs, const double *wzs,
                        double *sig2, double *lam2, double *xi2) {{
  double kE2 = k0E*k0E + kz*kz;
  double complex k0 = I*k0E;
  double complex invP = 1.0 / (-kE2 - 2.0*k0);
  double complex invP2 = invP * invP;
  double complex s00=0.0, s11=0.0, l00=0.0, l11=0.0, x00=0.0, x11=0.0;
  for (int i = 0; i < nx; i++) {{
    double x = xs[i], w = wxs[i];
    double D0 = x*x + (1.0-x)*lam2_ph;
    double complex DS = D0 + x*(1.0-x)*(2.0*k0 + kE2);
    double complex lg = clog(D0 / DS);
    double complex cI = 4.0*lg + 4.0*x*(1.0-x*x)/D0;
    double complex cQ = -2.0*(1.0-x)*lg - 4.0*x*(1.0-x*x)/D0;
    s00 += {f_s00};
    s11 += {f_s11};
  }}
  for (int i = 0; i < nx; i++) {{
    double x = xs[i], wx = wxs[i];
    double D0 = x*x + (1.0-x)*lam2_ph;
    double dSig_x = 2.0*(1.0-x)*log(D0) + 2.0*(1.0-x) + 4.0*x*(1.0-x*x)/D0;
    for (int j = 0; j < nz; j++) {{
      double z = zs[j], w = wx * wzs[j];
      double complex DV = D0 + 2.0*x*(1.0-x)*z*k0 + x*z*(1.0-x*z)*kE2;
      double complex c_gam = -2.0*x*(clog(DV) + 2.0) + dSig_x;
      double complex m_x_DV = -x / DV;
      double wt = x*x*(1.0-z);
      double complex fC = wt / (DV * DV);
      double complex fQ = -wt / (2.0 * DV);
      l00 += {f_l00};
      l11 += {f_l11};
      x00 += {f_x00};
      x11 += {f_x11};
    }}
  }}
  sig2[0] = 2.0 * creal(s00);
  sig2[1] = 2.0 * creal(s11);
  lam2[0] = 4.0 * creal(l00);
  lam2[1] = 4.0 * creal(l11);
  xi2[0]  = 2.0 * creal(x00);
  xi2[1]  = 2.0 * creal(x11);
}}

// Build composite mapped GL on [0,1] for small-kE or small-lam handling in C!
// Caller supplies (xs, wxs) and (zs, wzs) arrays (allows exact adaptive panels!).
void eval_f6_at_k(double kE, int nt, const double *us, const double *wus,
                  int nx, const double *xs, const double *wxs,
                  int nz, const double *zs, const double *wzs,
                  int use_feyn, double lam2_ph,
                  double *out_tot, double *out_FL2, double *out_2FT2,
                  double *out_mat9) {{
  // Computes integrand f6(kE) such that:
  //   J_6 = int_0^inf (dkE/kE) f6(kE)
  //   f6(kE) = -(1/(32*pi)) int_0^1 dc sqrt(1-c^2) [FL^2 + 2 FT^2]
  // Note: maps c = (kE/2) * tan(psi) for psi in [0, atan(2/kE)].
  // When kE > 2, also smooth; for kE < 1, resolves Lorentzian peak at c ~ kE/2!
  double kE2 = kE * kE;
  double psimax = atan(2.0 / kE);
  double acc_FL2 = 0.0, acc_2FT2 = 0.0;
  double mat[9] = {{0}};
  for (int j = 0; j < nt; j++) {{
    double psi = us[j] * psimax;
    double wp = wus[j] * psimax;
    double c = 0.5 * kE * tan(psi);
    if (c >= 1.0) continue;
    double c2 = c*c, s2 = 1.0 - c2, s = sqrt(s2);
    double dc = (kE2 + 4.0*c2) / (2.0*kE) * wp;
    double wt = s * dc;
    double s2v[2], l2v[2], x2v[2];
    if (use_feyn)
      eval_feynman_00_11(kE*c, kE*s, lam2_ph, nx, xs, wxs, nz, zs, wzs, s2v, l2v, x2v);
    else
      eval_yennie_00_11(kE*c, kE*s, nx, xs, wxs, nz, zs, wzs, s2v, l2v, x2v);
    double fl[3] = {{ s2v[0]/s2, l2v[0]/s2, x2v[0]/s2 }};
    double ft[3] = {{ s2v[1],    l2v[1],    x2v[1]    }};
    double flt = fl[0] + fl[1] + fl[2];
    double ftt = ft[0] + ft[1] + ft[2];
    acc_FL2  += wt * (flt * flt);
    acc_2FT2 += wt * (2.0 * ftt * ftt);
    for (int a = 0; a < 3; a++)
      for (int b = 0; b < 3; b++)
        mat[3*a + b] += wt * (fl[a]*fl[b] + 2.0*ft[a]*ft[b]);
  }}
  double pref = -1.0 / (32.0 * M_PI);
  *out_FL2  = pref * acc_FL2;
  *out_2FT2 = pref * acc_2FT2;
  *out_tot  = pref * (acc_FL2 + acc_2FT2);
  for (int m = 0; m < 9; m++) out_mat9[m] = pref * mat[m];
}}

static double I1_exact(double q2) {{
  if (q2 < 1e-3) {{
    double s = 0.0, term = 0.25;
    for (int n = 0; n < 20; n++) {{
      double b1 = 1.0/3.0, b2 = 1.0/5.0;
      for (int k = 1; k <= n; k++) {{ b1 *= (double)k/(k+1.5); b2 *= (double)k/(k+2.5); }}
      s += term*(b1 - b2/3.0); term *= -0.25*q2;
    }}
    return s;
  }}
  double a = sqrt(1.0 + 4.0/q2);
  double L = (q2 > 1e3) ? (log(a + 1.0) + 0.5*log(q2/4.0)) : (0.5*log1p(2.0/(a - 1.0)));
  return (-8.0/9.0 + a*a/3.0 + a*(1.0 - a*a/3.0)*L) / q2;
}}

void eval_vp_1loop_fast(int nk, const double *ks, const double *wlnk,
                        int nt, const double *us, const double *wus,
                        int nx, const double *xs, const double *wxs,
                        int nz, const double *zs, const double *wzs,
                        double *out_s, double *out_l, double *out_x) {{
  double s_acc = 0.0, l_acc = 0.0, x_acc = 0.0;
  for (int i = 0; i < nk; i++) {{
    double kE = ks[i], kE2 = kE*kE;
    double fk = wlnk[i] * (2.0 * kE2 * I1_exact(kE2));
    double psimax = atan(2.0 / kE);
    double as = 0.0, al = 0.0, ax = 0.0;
    for (int j = 0; j < nt; j++) {{
      double psi = us[j]*psimax, wp = wus[j]*psimax, c = 0.5*kE*tan(psi);
      if (c >= 1.0) continue;
      double c2 = c*c, s2 = 1.0-c2, s = sqrt(s2);
      double dc = (kE2 + 4.0*c2)/(2.0*kE)*wp, wt = s*dc;
      double den = kE2 + 4.0*c2;
      double FL_H = -4.0/den, FT_H = 4.0*c2/den;
      double s2v[2], l2v[2], x2v[2];
      eval_yennie_00_11(kE*c, kE*s, nx, xs, wxs, nz, zs, wzs, s2v, l2v, x2v);
      as += wt * ((s2v[0]/s2)*FL_H + 2.0*s2v[1]*FT_H);
      al += wt * ((l2v[0]/s2)*FL_H + 2.0*l2v[1]*FT_H);
      ax += wt * ((x2v[0]/s2)*FL_H + 2.0*x2v[1]*FT_H);
    }}
    s_acc += fk*as; l_acc += fk*al; x_acc += fk*ax;
  }}
  double pref = -1.0 / (4.0 * M_PI);
  *out_s = pref*s_acc; *out_l = pref*l_acc; *out_x = pref*x_acc;
}}
'''

c_path = os.path.join(WORKDIR, "set6_driver.c")
so_path = os.path.join(WORKDIR, "libset6.so")
with open(c_path, "w") as f:
    f.write(c_code)
subprocess.check_call(["gcc", "-O3", "-shared", "-fPIC", c_path, "-lm", "-o", so_path])

lib = ctypes.CDLL(so_path)
lib_y = ctypes.CDLL(os.path.join(WORKDIR, "libl_yennie.so"))
lib_f = ctypes.CDLL(os.path.join(WORKDIR, "libl_feynman.so"))
dp = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")

lib.eval_yennie_00_11.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, dp, ctypes.c_int, dp, dp, dp, dp, dp]
lib.eval_feynman_00_11.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, dp, ctypes.c_int, dp, dp, dp, dp, dp]
lib.eval_f6_at_k.argtypes = [ctypes.c_double, ctypes.c_int, dp, dp, ctypes.c_int, dp, dp, ctypes.c_int, dp, dp, ctypes.c_int, ctypes.c_double, dp, dp, dp, dp]
lib.eval_vp_1loop_fast.argtypes = [ctypes.c_int, dp, dp, ctypes.c_int, dp, dp, ctypes.c_int, dp, dp, ctypes.c_int, dp, dp, dp, dp, dp]
lib_y.eval_L_yennie.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, dp, ctypes.c_int, dp, dp, dp, dp, dp]
lib_f.eval_L_feynman.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, dp, ctypes.c_int, dp, dp, dp, dp, dp]

def gl_panel(a, b, N):
    t, w = np.polynomial.legendre.leggauss(N)
    u = 0.5*(t+1.0); wu = 0.5*w
    return a + (b-a)*u, (b-a)*wu

def mapped_gl(N, p=4, splits=None):
    if splits is None:
        u, wu = gl_panel(0.0, 1.0, N)
        x1 = 0.5 * u**p; wx1 = 0.5 * p * u**(p-1) * wu
        x2 = 1.0 - 0.5 * u**p; wx2 = 0.5 * p * u**(p-1) * wu
        return np.ascontiguousarray(np.concatenate([x1, x2])), np.ascontiguousarray(np.concatenate([wx1, wx2]))
    else:
        # Composite GL across [0, s1, s2, ..., 1], power-mapped on first panel if p>1
        edges = [0.0] + list(splits) + [1.0]
        xs, ws = [], []
        for idx in range(len(edges)-1):
            a, b = edges[idx], edges[idx+1]
            if idx == 0 and p > 1:
                u, wu = gl_panel(0.0, 1.0, N)
                xs.append(a + (b-a)*u**p); ws.append((b-a)*p*u**(p-1)*wu)
            elif idx == len(edges)-2 and p > 1:
                u, wu = gl_panel(0.0, 1.0, N)
                xs.append(b - (b-a)*u**p); ws.append((b-a)*p*u**(p-1)*wu)
            else:
                x, w = gl_panel(a, b, N)
                xs.append(x); ws.append(w)
        return np.ascontiguousarray(np.concatenate(xs)), np.ascontiguousarray(np.concatenate(ws))

def make_feyn_x_grid(lam, N_per_panel=24):
    # Resolves x ~ lam boundary layer AND x -> 0, x -> 1 cleanly!
    # Log-graded panels from 0 to 1 anchored at lam:
    pts = [0.0, lam*0.1, lam, lam*5.0, min(0.1, math.sqrt(lam)), 0.5, 1.0]
    pts = sorted(set(p for p in pts if 0.0 <= p <= 1.0))
    xs, ws = [], []
    for i in range(len(pts)-1):
        a, b = pts[i], pts[i+1]
        if b - a <= 0: continue
        if i == 0:
            u, wu = gl_panel(0.0, 1.0, N_per_panel)
            xs.append(a + (b-a)*u**2); ws.append((b-a)*2.0*u*wu)
        elif i == len(pts)-2:
            u, wu = gl_panel(0.0, 1.0, N_per_panel)
            xs.append(b - (b-a)*u**2); ws.append((b-a)*2.0*u*wu)
        elif b/a > 5.0:
            u, wu = gl_panel(math.log(a), math.log(b), N_per_panel)
            eu = np.exp(u)
            xs.append(eu); ws.append(eu*wu)
        else:
            x, w = gl_panel(a, b, N_per_panel)
            xs.append(x); ws.append(w)
    return np.ascontiguousarray(np.concatenate(xs)), np.ascontiguousarray(np.concatenate(ws))

def make_k_grid(kmin, kmax, N_per_panel, panels=None):
    if panels is None:
        u, wu = gl_panel(math.log(kmin), math.log(kmax), N_per_panel)
        return np.ascontiguousarray(np.exp(u)), np.ascontiguousarray(wu)
    edges = [kmin] + [p for p in panels if kmin < p < kmax] + [kmax]
    ks, wlnks = [], []
    for i in range(len(edges)-1):
        u, wu = gl_panel(math.log(edges[i]), math.log(edges[i+1]), N_per_panel)
        ks.append(np.exp(u)); wlnks.append(wu)
    return np.ascontiguousarray(np.concatenate(ks)), np.ascontiguousarray(np.concatenate(wlnks))

def make_psi_grid(N, split_frac=None):
    if split_frac is None:
        u, wu = gl_panel(0.0, 1.0, N)
        return np.ascontiguousarray(u), np.ascontiguousarray(wu)
    u1, w1 = gl_panel(0.0, split_frac, N)
    u2, w2 = gl_panel(split_frac, 1.0, N)
    return np.ascontiguousarray(np.concatenate([u1, u2])), np.ascontiguousarray(np.concatenate([w1, w2]))

def eval_set6_integral(ks, wlnks, us, wus, xs, wxs, zs, wzs, use_feyn=0, lam2=0.0):
    tot = 0.0; fl2 = 0.0; ft2 = 0.0; mat = np.zeros(9)
    ot, ofl, oft = np.zeros(1), np.zeros(1), np.zeros(1)
    om = np.zeros(9)
    for kE, wlnk in zip(ks, wlnks):
        lib.eval_f6_at_k(float(kE), len(us), us, wus, len(xs), xs, wxs, len(zs), zs, wzs,
                         int(use_feyn), float(lam2), ot, ofl, oft, om)
        tot += wlnk * ot[0]
        fl2 += wlnk * ofl[0]
        ft2 += wlnk * oft[0]
        mat += wlnk * om
    return tot, fl2, ft2, mat

print("=== 0. Self-consistency check: optimized driver vs reference libl_yennie/libl_feynman ===", flush=True)
xs_t, wxs_t = mapped_gl(24, 4)
max_err_y = 0.0; max_err_f = 0.0
for k0E, kz in [(0.7, 1.3), (0.01, 0.02), (10.0, 20.0), (1e-4, 1e-4), (50.0, 3.0)]:
    os_, ol_, ox_ = np.zeros(4), np.zeros(4), np.zeros(4)
    s2, l2, x2 = np.zeros(2), np.zeros(2), np.zeros(2)
    lib_y.eval_L_yennie(k0E, kz, len(xs_t), xs_t, wxs_t, len(xs_t), xs_t, wxs_t, os_, ol_, ox_)
    lib.eval_yennie_00_11(k0E, kz, len(xs_t), xs_t, wxs_t, len(xs_t), xs_t, wxs_t, s2, l2, x2)
    err = max(np.max(np.abs(os_[:2]-s2)), np.max(np.abs(ol_[:2]-l2)), np.max(np.abs(ox_[:2]-x2)))
    max_err_y = max(max_err_y, err)
    lib_f.eval_L_feynman(k0E, kz, 1e-4, len(xs_t), xs_t, wxs_t, len(xs_t), xs_t, wxs_t, os_, ol_, ox_)
    lib.eval_feynman_00_11(k0E, kz, 1e-4, len(xs_t), xs_t, wxs_t, len(xs_t), xs_t, wxs_t, s2, l2, x2)
    errf = max(np.max(np.abs(os_[:2]-s2)), np.max(np.abs(ol_[:2]-l2)), np.max(np.abs(ox_[:2]-x2)))
    max_err_f = max(max_err_f, errf)
print(f"  max |diff_yennie| = {max_err_y:.2e},  max |diff_feynman| = {max_err_f:.2e}", flush=True)
assert max_err_y < 1e-13 and max_err_f < 1e-13

print("\n=== 1. Check f6(kE) profile & IR/UV asymptotics ===", flush=True)
k_prof = np.array([1e-5, 2e-5, 5e-5, 1e-4, 2e-4, 5e-4, 1e-3, 2e-3, 5e-3,
                   1e-2, 2e-2, 5e-2, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 5.0,
                   10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0, 3000.0, 1e4])
us_p, wus_p = make_psi_grid(48, 0.5)
xs_p, wxs_p = mapped_gl(48, 5, splits=[1e-4, 1e-2, 0.5])
prof_rows = []
for kE in k_prof:
    # For very small kE, add tiny split at kE^2 for x!
    if kE < 5e-3:
        x_s, wx_s = mapped_gl(36, 4, splits=[kE*kE, kE, 0.05, 0.5])
        z_s, wz_s = mapped_gl(36, 4, splits=[1e-2, 0.5])
    else:
        x_s, wx_s = xs_p, wxs_p
        z_s, wz_s = xs_p, wxs_p
    ot, ofl, oft, om = np.zeros(1), np.zeros(1), np.zeros(1), np.zeros(9)
    lib.eval_f6_at_k(float(kE), len(us_p), us_p, wus_p, len(x_s), x_s, wx_s, len(z_s), z_s, wz_s, 0, 0.0, ot, ofl, oft, om)
    row = dict(kE=float(kE), f6=float(ot[0]), f6_FL2=float(ofl[0]), f6_2FT2=float(oft[0]),
               ratio_IR=float(ot[0]/(kE*math.log(1.0/kE)**2)) if kE<0.1 else None,
               ratio_UV=float(ot[0]*kE*kE) if kE>5 else None)
    prof_rows.append(row)
    print(f"  kE={kE:8.1e}: f6={ot[0]:+.8e} (FL2={ofl[0]:+.4e}, 2FT2={oft[0]:+.4e})  "
          + (f"f6/(kE ln^2)={row['ratio_IR']:+.6f}" if row['ratio_IR'] is not None else "")
          + (f"f6*kE^2={row['ratio_UV']:+.5f}" if row['ratio_UV'] is not None else ""), flush=True)

with open(os.path.join(WORKDIR, "f6_profile.csv"), "w") as f:
    f.write("kE,f6,f6_FL2,f6_2FT2\n")
    for r in prof_rows:
        f.write(f"{r['kE']:.12e},{r['f6']:.15e},{r['f6_FL2']:.15e},{r['f6_2FT2']:.15e}\n")

# Fit exact IR tail f6(kE) = kE*(A ln^2(1/kE) + B ln(1/kE) + C) on [1e-5, 5e-4]
ir_pts = [r for r in prof_rows if r["kE"] <= 5e-4]
L = np.array([math.log(1.0/r["kE"]) for r in ir_pts])
y_ir = np.array([r["f6"]/r["kE"] for r in ir_pts])
X_ir = np.column_stack([L**2, L, np.ones_like(L)])
coef_ir, *_ = np.linalg.lstsq(X_ir, y_ir, rcond=None)
A_ir, B_ir, C_ir = coef_ir
res_ir = np.max(np.abs((y_ir - X_ir@coef_ir)/y_ir))
# Exact integral int_0^{k0} dkE (A ln^2(1/kE) + B ln(1/kE) + C) = k0*(A(L0^2 + 2L0 + 2) + B(L0 + 1) + C)
def ir_tail(k0):
    L0 = math.log(1.0/k0)
    return k0 * (A_ir*(L0*L0 + 2.0*L0 + 2.0) + B_ir*(L0 + 1.0) + C_ir)

# Fit UV tail f6(kE) = (D ln^2 kE + E ln kE + F) / kE^2 on [200, 1e4]
uv_pts = [r for r in prof_rows if r["kE"] >= 100.0]
Lu = np.array([math.log(r["kE"]) for r in uv_pts])
y_uv = np.array([r["f6"]*r["kE"]**2 for r in uv_pts])
X_uv = np.column_stack([Lu**2, Lu, np.ones_like(Lu)])
coef_uv, *_ = np.linalg.lstsq(X_uv, y_uv, rcond=None)
D_uv, E_uv, F_uv = coef_uv
res_uv = np.max(np.abs((y_uv - X_uv@coef_uv)/y_uv))
# Test also power-law exponent on UV tail!
Lu2 = np.array([math.log(r["kE"]) for r in prof_rows if r["kE"] >= 1000.0])
y_uv_log = np.array([math.log(-r["f6"]) for r in prof_rows if r["kE"] >= 1000.0])
uv_slope = (y_uv_log[-1] - y_uv_log[0]) / (Lu2[-1] - Lu2[0])
# int_{kmax}^inf (dk/k) f6(k) ~ f6(kmax) / (-uv_slope)
def uv_tail_est(kmax):
    # Integrate (D ln^2 k + E ln k + F) / k^3 dk from kmax to inf!
    # int_kmax^inf ln^m(k)/k^3 dk = (1/kmax^2) * [ ln^m/2 + m ln^{m-1}/4 + m(m-1)/8 ]
    Lm = math.log(kmax)
    return (D_uv*(0.5*Lm*Lm + 0.5*Lm + 0.25) + E_uv*(0.5*Lm + 0.25) + 0.5*F_uv) / (kmax*kmax)

print(f"\n  IR fit [1e-5..5e-4]: A={A_ir:+.6f} (exact -16/9 = {-16/9:+.6f}), B={B_ir:+.6f}, C={C_ir:+.6f}, max_rel_res={res_ir:.2e}")
print(f"  IR tail(1e-4) = {ir_tail(1e-4):+.6e},  IR tail(1e-5) = {ir_tail(1e-5):+.6e}")
print(f"  UV fit [100..1e4]:   D={D_uv:+.6f}, E={E_uv:+.6f}, F={F_uv:+.6f}, max_rel_res={res_uv:.2e}, log-log slope [1e3..1e4]={uv_slope:.3f}")
print(f"  UV tail(3e2)  = {uv_tail_est(3e2):+.6e},  UV tail(1e3)  = {uv_tail_est(1e3):+.6e},  UV tail(1e4)  = {uv_tail_est(1e4):+.6e}", flush=True)

print("\n=== 2. Convergence table: inner (N_in, p), angular N_psi, radial N_k, cutoffs ===", flush=True)
panels_k = [1e-3, 1e-2, 0.1, 0.5, 2.0, 10.0, 50.0, 200.0]
conv = {"inner": [], "angular": [], "radial": [], "cutoff": [], "split_check": []}

t0 = time.time()
print("  --- 2a. Inner grid convergence (at k=[1e-4, 1e3], N_k=16/panel, N_psi=32 split 0.5) ---", flush=True)
ks_b, wlnks_b = make_k_grid(1e-4, 1e3, 16, panels_k)
us_b, wus_b = make_psi_grid(32, 0.5)
for nin, p in [(16, 4), (24, 4), (32, 4), (48, 4), (64, 4), (48, 5), (64, 6)]:
    xs, wxs = mapped_gl(nin, p)
    tot, fl2, ft2, mat = eval_set6_integral(ks_b, wlnks_b, us_b, wus_b, xs, wxs, xs, wxs)
    dt = time.time() - t0
    print(f"    N_in={nin:2d} (2N={2*nin:3d}), p={p}: J6={tot:+.10f}  (FL2={fl2:+.9f}, 2FT2={ft2:+.9f})  [{dt:.1f}s]", flush=True)
    conv["inner"].append(dict(N_in=nin, p=p, J6=tot, FL2=fl2, FT2=ft2))
    t0 = time.time()

print("  --- 2b. Angular grid convergence (N_in=48 p=4, N_k=16/panel, k=[1e-4, 1e3]) ---", flush=True)
xs_a, wxs_a = mapped_gl(48, 4)
for npsi, spf in [(16, None), (24, None), (32, None), (48, None), (32, 0.5), (48, 0.5), (64, 0.5)]:
    us, wus = make_psi_grid(npsi, spf)
    tot, fl2, ft2, mat = eval_set6_integral(ks_b, wlnks_b, us, wus, xs_a, wxs_a, xs_a, wxs_a)
    print(f"    N_psi={npsi:2d}, split={str(spf):4s}: J6={tot:+.10f}  (FL2={fl2:+.9f}, 2FT2={ft2:+.9f})", flush=True)
    conv["angular"].append(dict(N_psi=npsi, split=spf, J6=tot, FL2=fl2, FT2=ft2))

print("  --- 2c. Radial grid convergence (N_in=48 p=4, N_psi=32 split 0.5, k=[1e-4, 1e3]) ---", flush=True)
for nk_p in [8, 12, 16, 24, 32]:
    ks, wlnks = make_k_grid(1e-4, 1e3, nk_p, panels_k)
    tot, fl2, ft2, mat = eval_set6_integral(ks, wlnks, us_b, wus_b, xs_a, wxs_a, xs_a, wxs_a)
    print(f"    N_k/panel={nk_p:2d} (tot={len(ks):3d}): J6={tot:+.10f}", flush=True)
    conv["radial"].append(dict(N_k_per_panel=nk_p, N_k_total=len(ks), J6=tot))

print("  --- 2d. Cutoff convergence (including IR/UV tail estimates!) ---", flush=True)
for kmin, kmax in [(1e-3, 1e2), (1e-4, 3e2), (1e-4, 1e3), (1e-5, 1e3), (1e-5, 3e3)]:
    pks = [1e-4, 1e-3, 1e-2, 0.1, 0.5, 2.0, 10.0, 50.0, 200.0, 1e3]
    ks, wlnks = make_k_grid(kmin, kmax, 16, pks)
    xs_c, wxs_c = mapped_gl(48, 5, splits=[1e-4, 1e-2, 0.5]) if kmin <= 1e-5 else (xs_a, wxs_a)
    tot, fl2, ft2, mat = eval_set6_integral(ks, wlnks, us_b, wus_b, xs_c, wxs_c, xs_c, wxs_c)
    irt = ir_tail(kmin); uvt = uv_tail_est(kmax)
    print(f"    [{kmin:.0e},{kmax:.0e}]: raw={tot:+.10f}, ir_tail={irt:+.3e}, uv_tail={uvt:+.3e}, raw+tails={tot+irt+uvt:+.10f}", flush=True)
    conv["cutoff"].append(dict(kmin=kmin, kmax=kmax, raw=tot, ir_tail=irt, uv_tail=uvt, total=tot+irt+uvt, mat=mat.tolist(), FL2=fl2, FT2=ft2))

print("\n=== 3. High-precision production run + one step finer! ===", flush=True)
prod_configs = [
    ("prod",  1e-5, 3e3, 20, 48, 48, 5, [1e-4, 1e-2, 0.5]),
    ("finer", 1e-5, 3e3, 24, 64, 64, 5, [1e-5, 1e-3, 1e-2, 0.5]),
]
for label, kmin, kmax, nkp, npsi, nin, p, sp_in in prod_configs:
    t0 = time.time()
    pks = [1e-4, 1e-3, 1e-2, 0.1, 0.5, 2.0, 10.0, 50.0, 200.0, 1e3]
    ks, wlnks = make_k_grid(kmin, kmax, nkp, pks)
    us, wus = make_psi_grid(npsi, 0.5)
    xs, wxs = mapped_gl(nin, p, splits=sp_in)
    tot, fl2, ft2, mat = eval_set6_integral(ks, wlnks, us, wus, xs, wxs, xs, wxs)
    irt = ir_tail(kmin); uvt = uv_tail_est(kmax)
    dt = time.time() - t0
    print(f"  [{label:5s}] raw={tot:+.10f}, +tails={tot+irt+uvt:+.10f}  (FL2={fl2:+.9f}, 2FT2={ft2:+.9f})  [{dt:.1f}s]", flush=True)
    conv[label] = dict(kmin=kmin, kmax=kmax, nkp=nkp, npsi=npsi, nin=nin, p=p, splits=sp_in,
                       raw=tot, ir_tail=irt, uv_tail=uvt, total=tot+irt+uvt,
                       FL2=fl2, FT2=ft2, mat=mat.tolist())
    m = mat.reshape(3, 3)
    print(f"    3x3 matrix (Sigma, 2Lambda, Xi):", flush=True)
    names = ["Sig", "2Lam", "Xi"]
    for a in range(3):
        print(f"      {names[a]:4s}: {m[a,0]:+12.6f}  {m[a,1]:+12.6f}  {m[a,2]:+12.6f}", flush=True)
    print(f"    sum(mat)={m.sum():+.10f}, max|mat-mat^T|={np.max(np.abs(m-m.T)):.2e}", flush=True)

with open(os.path.join(WORKDIR, "convergence_set6.json"), "w") as f:
    json.dump(conv, f, indent=2)

print("\n=== 4. High-precision 2203.07515 Eq. (24) benchmark (1-loop x VP) ===", flush=True)
vp_res = []
for nkp, npsi, nin in [(16, 32, 32), (24, 48, 48)]:
    ks, wlnks = make_k_grid(1e-5, 1e3, nkp, [1e-4, 1e-3, 1e-2, 0.1, 0.5, 2.0, 10.0, 50.0, 200.0])
    us, wus = make_psi_grid(npsi, 0.5)
    xs, wxs = mapped_gl(nin, 5, splits=[1e-4, 1e-2, 0.5])
    os_, ol_, ox_ = np.zeros(1), np.zeros(1), np.zeros(1)
    lib.eval_vp_1loop_fast(len(ks), ks, wlnks, len(us), us, wus, len(xs), xs, wxs, len(xs), xs, wxs, os_, ol_, ox_)
    s_tot = float(os_[0] + ol_[0] + ox_[0])
    print(f"  ({nkp:2d},{npsi:2d},{nin:2d}): J_sig={os_[0]:+.8f}, 2J_lam={ol_[0]:+.8f}, J_xi={ox_[0]:+.8f}, sum={s_tot:+.8f}", flush=True)
    vp_res.append(dict(nkp=nkp, npsi=npsi, nin=nin, J_sig=float(os_[0]), J_2lam=float(ol_[0]), J_xi=float(ox_[0]), sum=s_tot))

with open(os.path.join(WORKDIR, "benchmark_summary.json"), "w") as f:
    json.dump(dict(vp_2203_07515=vp_res, ir_fit=[A_ir, B_ir, C_ir], uv_fit=[D_uv, E_uv, F_uv], uv_slope=uv_slope), f, indent=2)

print("\n=== 5. Integrated gauge-invariance test: Feynman gauge (lam2 -> 0) vs Yennie gauge ===", flush=True)
# Use a fixed medium-precision outer grid [1e-3, 1e2] for direct apples-to-apples comparison!
ks_g, wlnks_g = make_k_grid(1e-3, 1e2, 12, [1e-2, 0.1, 0.5, 2.0, 10.0])
us_g, wus_g = make_psi_grid(24, 0.5)
xs_yg, wxs_yg = mapped_gl(36, 4)
jy, jy_fl, jy_ft, jy_mat = eval_set6_integral(ks_g, wlnks_g, us_g, wus_g, xs_yg, wxs_yg, xs_yg, wxs_yg, 0, 0.0)
print(f"  Yennie [1e-3,1e2]: J6={jy:+.8f}  (Sig*Sig={jy_mat[0]:+.4f}, 2Lam*2Lam={jy_mat[4]:+.4f}, Xi*Xi={jy_mat[8]:+.4f})", flush=True)

feyn_rows = []
for lam2 in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7]:
    lam = math.sqrt(lam2)
    xs_fg, wxs_fg = make_feyn_x_grid(lam, 18)
    zs_fg, wzs_fg = mapped_gl(24, 4)
    jf, jf_fl, jf_ft, jf_mat = eval_set6_integral(ks_g, wlnks_g, us_g, wus_g, xs_fg, wxs_fg, zs_fg, wzs_fg, 1, lam2)
    diff = jf - jy
    print(f"  Feyn lam2={lam2:.0e} (lam={lam:.2e}): J6={jf:+.8f}, diff={diff:+.6e}, diff/lam={diff/lam:+.4f}  "
          f"(Sig*Sig={jf_mat[0]:+.2f}, 2Lam*2Lam={jf_mat[4]:+.2f}, Xi*Xi={jf_mat[8]:+.2f})", flush=True)
    feyn_rows.append(dict(lam2=lam2, lam=lam, J6=jf, diff=diff, FL2=jf_fl, FT2=jf_ft, mat=jf_mat.tolist()))

# Linear extrapolation in lam on smallest 3 lam2 values:
lams = np.array([r["lam"] for r in feyn_rows[-3:]])
vals = np.array([r["J6"] for r in feyn_rows[-3:]])
coef = np.polyfit(lams, vals, 1)
print(f"  Linear extrapolation lam->0 (last 3 points): J6_Feyn(0) = {coef[1]:+.8f}  vs Yennie = {jy:+.8f}  (diff = {coef[1]-jy:+.2e})", flush=True)

with open(os.path.join(WORKDIR, "feynman_gauge_set6.json"), "w") as f:
    json.dump(dict(kmin=1e-3, kmax=1e2, yennie=jy, yennie_mat=jy_mat.tolist(),
                   feynman=feyn_rows, extrap_linear=float(coef[1]), extrap_slope=float(coef[0])), f, indent=2)
print("ALL DONE!", flush=True)
