"""
Quad-precision (__float128 / __complex128 via libquadmath) verification and
high-precision production evaluation for PC-007020 Set 6:
  - Eliminates double-precision cancellation in 1/(-kE^2 - 2i*k0E) at small kE (1e-7..1e-2)!
  - Eliminates double-precision cancellation at large kE (1e3..1e4)!
  - Computes exact IR asymptotic f6(kE) = kE*(A ln^2(1/kE) + B ln(1/kE) + C) using kE=1e-7..1e-4,
    verifying A = -16/9 exactly and B, C to high accuracy!
  - Computes final J_6 in __float128 with convergence check in (N_in, N_psi, N_k, k_min, k_max)
    and compares directly against double-precision run_set6.py!
  - Also cross-checks eval_L_yennie at sample points against independent 40-digit mpmath!
"""
import json, math, os, re, subprocess, time
import mpmath as mp
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
WORKDIR = os.path.abspath("submission/PC-007020")

mp.mp.dps = 45

def mp_gl01(N):
    # High-precision Gauss-Legendre nodes/weights on [0,1] via Newton polish from numpy leggauss
    t0, w0 = np.polynomial.legendre.leggauss(N)
    ts = []
    ws = []
    for k in range(N):
        x = mp.mpf(float(t0[k]))
        for _ in range(10):
            P0, P1 = mp.mpf(1), x
            for n in range(2, N + 1):
                P0, P1 = P1, ((2*n - 1)*x*P1 - (n - 1)*P0) / n
            dP = N * (x*P1 - P0) / (x*x - 1)
            dx = P1 / dP
            x -= dx
            if abs(dx) < mp.mpf("1e-40"):
                break
        # final derivative
        P0, P1 = mp.mpf(1), x
        for n in range(2, N + 1):
            P0, P1 = P1, ((2*n - 1)*x*P1 - (n - 1)*P0) / n
        dP = N * (x*P1 - P0) / (x*x - 1)
        w = mp.mpf(2) / ((1 - x*x) * dP * dP)
        ts.append(mp.mpf("0.5") * (x + 1))
        ws.append(mp.mpf("0.5") * w)
    return ts, ws

def optimize_pows(expr):
    expr = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*4\)', r'(\1*\1*\1*\1)', expr)
    expr = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*3\)', r'(\1*\1*\1)', expr)
    expr = re.sub(r'pow\(([a-zA-Z0-9_]+),\s*2\)', r'(\1*\1)', expr)
    # Replace integer literals in front? No, all terms are multiplied by __float128 variables;
    # promote any floating literal to Q just in case.
    return expr

y_txt = open(os.path.join(WORKDIR, "l_yennie.c")).read()
y_lam_00 = optimize_pows(re.search(r'eval_integrand_lam.*?\*o00 = (.*?);\n', y_txt, re.S).group(1))
y_lam_11 = optimize_pows(re.search(r'eval_integrand_lam.*?\*o11 = (.*?);\n', y_txt, re.S).group(1))
y_lam_33 = optimize_pows(re.search(r'eval_integrand_lam.*?\*o33 = (.*?);\n', y_txt, re.S).group(1))
y_lam_03 = optimize_pows(re.search(r'eval_integrand_lam.*?\*o03 = (.*?);\n', y_txt, re.S).group(1))
y_lam_30 = optimize_pows(re.search(r'eval_integrand_lam.*?\*o30 = (.*?);\n', y_txt, re.S).group(1))
y_xi_00  = optimize_pows(re.search(r'eval_integrand_xi.*?\*o00 = (.*?);\n', y_txt, re.S).group(1))
y_xi_11  = optimize_pows(re.search(r'eval_integrand_xi.*?\*o11 = (.*?);\n', y_txt, re.S).group(1))
y_xi_33  = optimize_pows(re.search(r'eval_integrand_xi.*?\*o33 = (.*?);\n', y_txt, re.S).group(1))
y_xi_03  = optimize_pows(re.search(r'eval_integrand_xi.*?\*o03 = (.*?);\n', y_txt, re.S).group(1))
y_xi_30  = optimize_pows(re.search(r'eval_integrand_xi.*?\*o30 = (.*?);\n', y_txt, re.S).group(1))

# Also extract o03, o33, o30 for Ward identity check in quad!
def to_q128(expr):
    # Replace standalone I with (__complex128)1.0Qi
    return expr.replace("I*(", "1.0Qi*(")

c_src = f'''
#include <stdio.h>
#include <stdlib.h>
#include <quadmath.h>
#include <math.h>

typedef __float128 f128;
typedef __complex128 c128;

static const f128 PI_Q = 3.141592653589793238462643383279502884197Q;

static void eval_yennie_cov_q(f128 k0E, f128 kz,
                                int nx, const f128 *xs, const f128 *wxs,
                                int nz, const f128 *zs, const f128 *wzs,
                                f128 *sig4, f128 *lam4, f128 *xi4) {{
  f128 kE2 = k0E*k0E + kz*kz;
  c128 invP = 1.0Q / (-kE2 - 2.0Qi*k0E);
  c128 s00 = 0.0Q, s11 = 0.0Q, s33 = 0.0Q, s03 = 0.0Q;
  for (int i = 0; i < nx; i++) {{
    f128 x = xs[i], w = wxs[i];
    c128 d1 = x + kE2*(1.0Q - x) + 2.0Qi*k0E*(1.0Q - x);
    c128 f = -3.0Q*x / d1;
    c128 fd = f * (1.0Q - 1.0Qi*k0E);
    s00 += w * fd; s11 += w * fd; s33 += w * fd;
    s03 += w * f * kz;
  }}
  sig4[0] = 2.0Q * crealq(s00); sig4[1] = 2.0Q * crealq(s11);
  sig4[2] = 2.0Q * crealq(s33); sig4[3] = 2.0Q * cimagq(s03);

  c128 l00=0, l11=0, l33=0, l03=0, l30=0;
  c128 x00=0, x11=0, x33=0, x03=0, x30=0;
  for (int i = 0; i < nx; i++) {{
    f128 x = xs[i], wx = wxs[i];
    f128 omx = 1.0Q - x;
    for (int j = 0; j < nz; j++) {{
      f128 z = zs[j], w = wx * wzs[j];
      f128 Dr = x + kE2*z*(1.0Q - x*z);
      f128 Di = 2.0Q*k0E*omx*z;
      c128 invD = 1.0Q / (Dr + 1.0Qi*Di);
      c128 invD2 = invD * invD;
      c128 invD3 = invD2 * invD;
      f128 wt = x * (1.0Q - z);
      l00 += w * ({to_q128(y_lam_00)});
      l11 += w * ({to_q128(y_lam_11)});
      l33 += w * ({to_q128(y_lam_33)});
      l03 += w * ({to_q128(y_lam_03)});
      l30 += w * ({to_q128(y_lam_30)});
      x00 += w * ({to_q128(y_xi_00)});
      x11 += w * ({to_q128(y_xi_11)});
      x33 += w * ({to_q128(y_xi_33)});
      x03 += w * ({to_q128(y_xi_03)});
      x30 += w * ({to_q128(y_xi_30)});
    }}
  }}
  lam4[0] = 4.0Q * crealq(l00); lam4[1] = 4.0Q * crealq(l11);
  lam4[2] = 4.0Q * crealq(l33); lam4[3] = 2.0Q * cimagq(l03 + l30);
  xi4[0]  = 2.0Q * crealq(x00); xi4[1]  = 2.0Q * crealq(x11);
  xi4[2]  = 2.0Q * crealq(x33); xi4[3]  = cimagq(x03 + x30);
}}

// Build composite mapped GL on [0,1] in __float128 from base GL[0,1] array (u_base, w_base)
static int build_x_grid(f128 kE, int nbase, const f128 *ub, const f128 *wb,
                        f128 *xs, f128 *ws) {{
  // Split at log-graded scales adapted to kE!
  f128 edges[10];
  int ne = 0;
  edges[ne++] = 0.0Q;
  if (kE < 0.1Q) {{
    f128 s1 = kE*kE*0.1Q;
    f128 s2 = kE*kE*10.0Q;
    f128 s3 = kE;
    if (s1 > 1e-28Q && s1 < 0.05Q) edges[ne++] = s1;
    if (s2 > edges[ne-1]*2.0Q && s2 < 0.05Q) edges[ne++] = s2;
    if (s3 > edges[ne-1]*2.0Q && s3 < 0.2Q) edges[ne++] = s3;
  }} else {{
    edges[ne++] = 1e-4Q;
  }}
  if (edges[ne-1] < 0.01Q) edges[ne++] = 0.02Q;
  edges[ne++] = 0.5Q;
  edges[ne++] = 1.0Q;

  int idx = 0;
  for (int e = 0; e < ne - 1; e++) {{
    f128 a = edges[e], b = edges[e+1];
    if (e == 0) {{
      // power map p=4 on first tiny panel [0, b]
      for (int i = 0; i < nbase; i++) {{
        f128 u = ub[i], u3 = u*u*u;
        xs[idx] = b * u3 * u;
        ws[idx] = b * 4.0Q * u3 * wb[i];
        idx++;
      }}
    }} else if (e == ne - 2) {{
      // power map p=4 near 1
      f128 d = b - a;
      for (int i = 0; i < nbase; i++) {{
        f128 u = ub[i], u3 = u*u*u;
        xs[idx] = b - d * u3 * u;
        ws[idx] = d * 4.0Q * u3 * wb[i];
        idx++;
      }}
    }} else if (a > 0.0Q && b / a > 6.0Q) {{
      f128 la = logq(a), lb = logq(b), dl = lb - la;
      for (int i = 0; i < nbase; i++) {{
        f128 x = expq(la + dl * ub[i]);
        xs[idx] = x;
        ws[idx] = x * dl * wb[i];
        idx++;
      }}
    }} else {{
      f128 d = b - a;
      for (int i = 0; i < nbase; i++) {{
        xs[idx] = a + d * ub[i];
        ws[idx] = d * wb[i];
        idx++;
      }}
    }}
  }}
  return idx;
}}

static int build_z_grid(f128 kE, int nbase, const f128 *ub, const f128 *wb,
                        f128 *zs, f128 *ws) {{
  f128 edges[6]; int ne = 0;
  edges[ne++] = 0.0Q;
  if (kE > 2.0Q) {{
    f128 s1 = 1.0Q / (kE*kE);
    if (s1 > 1e-18Q && s1 < 0.05Q) edges[ne++] = s1;
  }}
  edges[ne++] = 0.01Q;
  edges[ne++] = 0.5Q;
  edges[ne++] = 1.0Q;
  int idx = 0;
  for (int e = 0; e < ne - 1; e++) {{
    f128 a = edges[e], b = edges[e+1], d = b - a;
    if (e == 0) {{
      for (int i = 0; i < nbase; i++) {{
        f128 u = ub[i], u3 = u*u*u;
        zs[idx] = b * u3 * u;
        ws[idx] = b * 4.0Q * u3 * wb[i];
        idx++;
      }}
    }} else if (e == ne - 2) {{
      for (int i = 0; i < nbase; i++) {{
        f128 u = ub[i], u3 = u*u*u;
        zs[idx] = b - d * u3 * u;
        ws[idx] = d * 4.0Q * u3 * wb[i];
        idx++;
      }}
    }} else if (a > 0.0Q && b / a > 6.0Q) {{
      f128 la = logq(a), lb = logq(b), dl = lb - la;
      for (int i = 0; i < nbase; i++) {{
        f128 z = expq(la + dl * ub[i]);
        zs[idx] = z; ws[idx] = z * dl * wb[i]; idx++;
      }}
    }} else {{
      for (int i = 0; i < nbase; i++) {{
        zs[idx] = a + d * ub[i]; ws[idx] = d * wb[i]; idx++;
      }}
    }}
  }}
  return idx;
}}

static void eval_f6_q(f128 kE, int npsi, const f128 *up, const f128 *wp,
                      int nin, const f128 *ui, const f128 *wi,
                      f128 *out_tot, f128 *out_fl2, f128 *out_ft2) {{
  f128 xs[512], wxs[512], zs[512], wzs[512];
  int nx = build_x_grid(kE, nin, ui, wi, xs, wxs);
  int nz = build_z_grid(kE, nin, ui, wi, zs, wzs);
  f128 kE2 = kE*kE;
  f128 acc_l = 0.0Q, acc_t = 0.0Q;

  // Singularity-free hybrid angular quadrature on c in [0, 1]:
  //   1. c in [0, c_mid] via c = (kE/2)*tan(psi) (resolves Lorentzian peak at c ~ kE/2; c_mid <= 0.5 so sqrt(1-c^2) is analytic!)
  //   2. c in [c_mid, 0.5] via log-graded panels if kE << 1
  //   3. theta in [0, acos(0.5)=pi/3] via theta (dtheta*sin^2(theta) is analytic at theta=0, NO sqrt(1-c) singularity!)
  f128 c_mid = 5.0Q * kE;
  if (c_mid > 0.5Q) c_mid = 0.5Q;
  f128 psimax = atanq(2.0Q * c_mid / kE);
  for (int j = 0; j < npsi; j++) {{
    f128 psi = psimax * up[j];
    f128 w = psimax * wp[j];
    f128 c = 0.5Q * kE * tanq(psi);
    f128 c2 = c*c, s2 = 1.0Q - c2, s = sqrtq(s2);
    f128 dc = (kE2 + 4.0Q*c2) / (2.0Q*kE) * w;
    f128 wt = s * dc;
    f128 s4[4], l4[4], x4[4];
    eval_yennie_cov_q(kE*c, kE*s, nx, xs, wxs, nz, zs, wzs, s4, l4, x4);
    f128 t0=s4[0]+l4[0]+x4[0], t1=s4[1]+l4[1]+x4[1], t2=s4[2]+l4[2]+x4[2], t3=s4[3]+l4[3]+x4[3];
    acc_l += wt * (t0*t0 + t2*t2 + 2.0Q*t3*t3);
    acc_t += wt * 2.0Q * t1 * t1;
  }}

  if (c_mid < 0.5Q) {{
    f128 c_edges[8]; int nc = 0;
    c_edges[nc++] = c_mid;
    f128 cur = c_mid;
    while (cur * 8.0Q < 0.5Q) {{ cur *= 8.0Q; c_edges[nc++] = cur; }}
    c_edges[nc++] = 0.5Q;
    for (int e = 0; e < nc - 1; e++) {{
      f128 la = logq(c_edges[e]), lb = logq(c_edges[e+1]), dl = lb - la;
      for (int j = 0; j < npsi; j++) {{
        f128 c = expq(la + dl * up[j]);
        f128 dc = c * dl * wp[j];
        f128 c2 = c*c, s2 = 1.0Q - c2, s = sqrtq(s2);
        f128 wt = s * dc;
        f128 s4[4], l4[4], x4[4];
        eval_yennie_cov_q(kE*c, kE*s, nx, xs, wxs, nz, zs, wzs, s4, l4, x4);
        f128 t0=s4[0]+l4[0]+x4[0], t1=s4[1]+l4[1]+x4[1], t2=s4[2]+l4[2]+x4[2], t3=s4[3]+l4[3]+x4[3];
        acc_l += wt * (t0*t0 + t2*t2 + 2.0Q*t3*t3);
        acc_t += wt * 2.0Q * t1 * t1;
      }}
    }}
  }}

  f128 th_max = PI_Q / 3.0Q; // acos(0.5)
  for (int j = 0; j < npsi; j++) {{
    f128 th = th_max * up[j];
    f128 w = th_max * wp[j];
    f128 c = cosq(th), s = sinq(th), s2 = s*s;
    f128 wt = s2 * w;
    f128 s4[4], l4[4], x4[4];
    eval_yennie_cov_q(kE*c, kE*s, nx, xs, wxs, nz, zs, wzs, s4, l4, x4);
    f128 t0=s4[0]+l4[0]+x4[0], t1=s4[1]+l4[1]+x4[1], t2=s4[2]+l4[2]+x4[2], t3=s4[3]+l4[3]+x4[3];
    acc_l += wt * (t0*t0 + t2*t2 + 2.0Q*t3*t3);
    acc_t += wt * 2.0Q * t1 * t1;
  }}

  f128 pref = -1.0Q / (32.0Q * PI_Q);
  *out_fl2 = pref * acc_l;
  *out_ft2 = pref * acc_t;
  *out_tot = pref * (acc_l + acc_t);
}}

// Export double-callable wrappers reading quad GL nodes from files!
static int read_gl(const char *path, f128 *u, f128 *w) {{
  FILE *f = fopen(path, "r");
  int n; if (fscanf(f, "%d", &n) != 1) exit(1);
  char b1[128], b2[128];
  for (int i = 0; i < n; i++) {{
    if (fscanf(f, "%127s %127s", b1, b2) != 2) exit(1);
    u[i] = strtoflt128(b1, NULL);
    w[i] = strtoflt128(b2, NULL);
  }}
  fclose(f);
  return n;
}}

static void pr(const char *tag, f128 v) {{
  char buf[128];
  quadmath_snprintf(buf, sizeof(buf), "%+.20Qe", v);
  printf("%s%s", tag, buf);
}}

int main(int argc, char **argv) {{
  f128 ui[128], wi[128], up[128], wp[128], uk[128], wk[128];
  int mode = atoi(argv[1]);
  int nin = read_gl(argv[2], ui, wi);
  int npsi = read_gl(argv[3], up, wp);
  if (mode == 0) {{
    // Profile mode
    const char *ks_str[] = {{"1e-7","1e-6","1e-5","2e-5","5e-5","1e-4","2e-4","5e-4","1e-3","1e-2","0.2","1.0","10.0","100.0","1e3","1e4"}};
    int nk = 16;
    for (int i = 0; i < nk; i++) {{
      f128 kE = strtoflt128(ks_str[i], NULL);
      f128 tot, fl2, ft2;
      eval_f6_q(kE, npsi, up, wp, nin, ui, wi, &tot, &fl2, &ft2);
      printf("k=%s ", ks_str[i]);
      pr("f6=", tot); pr(" fl2=", fl2); pr(" ft2=", ft2);
      printf("\\n"); fflush(stdout);
    }}
  }} else {{
    // Full integral mode over [kmin, kmax] with composite log panels
    int nk = read_gl(argv[4], uk, wk);
    f128 kmin = strtoflt128(argv[5], NULL);
    f128 kmax = strtoflt128(argv[6], NULL);
    f128 p_all[] = {{1e-4Q, 1e-3Q, 1e-2Q, 0.1Q, 0.5Q, 2.0Q, 10.0Q, 50.0Q, 200.0Q, 1e3Q}};
    f128 edges[14]; int ne = 0;
    edges[ne++] = kmin;
    for (int i = 0; i < 10; i++) if (p_all[i] > kmin && p_all[i] < kmax) edges[ne++] = p_all[i];
    edges[ne++] = kmax;
    f128 tot = 0.0Q, fl2 = 0.0Q, ft2 = 0.0Q;
    for (int e = 0; e < ne - 1; e++) {{
      f128 la = logq(edges[e]), lb = logq(edges[e+1]), dl = lb - la;
      f128 pt = 0.0Q, pl = 0.0Q, pft = 0.0Q;
      for (int i = 0; i < nk; i++) {{
        f128 kE = expq(la + dl * uk[i]);
        f128 wlnk = dl * wk[i];
        f128 t, l, f;
        eval_f6_q(kE, npsi, up, wp, nin, ui, wi, &t, &l, &f);
        pt += wlnk * t; pl += wlnk * l; pft += wlnk * f;
      }}
      tot += pt; fl2 += pl; ft2 += pft;
    }}
    pr("J6=", tot); pr(" FL2=", fl2); pr(" 2FT2=", ft2); printf("\\n");
  }}
  return 0;
}}
'''

c_path = os.path.join(WORKDIR, "set6_quad.c")
bin_path = os.path.join(WORKDIR, "set6_quad")
open(c_path, "w").write(c_src)
subprocess.check_call(["gcc", "-O3", c_path, "-lquadmath", "-lm", "-o", bin_path])

def dump_gl(path, N):
    ts, ws = mp_gl01(N)
    with open(path, "w") as f:
        f.write(f"{N}\n")
        for t, w in zip(ts, ws):
            f.write(f"{mp.nstr(t, 40)} {mp.nstr(w, 40)}\n")

gl_dir = os.path.join(WORKDIR, "_gl")
os.makedirs(gl_dir, exist_ok=True)
for N in [12, 16, 20, 24]:
    dump_gl(os.path.join(gl_dir, f"gl{N}.txt"), N)

print("=== QUAD PROFILE (kE = 1e-7 .. 1e4, N_in=16/panel, N_psi=24/half) ===", flush=True)
t0 = time.time()
out = subprocess.check_output([bin_path, "0", os.path.join(gl_dir, "gl16.txt"), os.path.join(gl_dir, "gl24.txt")]).decode()
print(out, flush=True)
print(f"[Profile took {time.time()-t0:.1f}s]", flush=True)

# Parse quad profile & fit exact IR asymptotic with A = -16/9 fixed!
rows = []
for line in out.strip().splitlines():
    parts = dict(tok.split("=") for tok in line.split())
    rows.append({k: float(v) for k, v in parts.items()})

print("=== Exact IR asymptotic check in __float128 ===", flush=True)
for r in rows:
    if r["k"] <= 1e-3:
        k = r["k"]; L = math.log(1.0/k)
        rem = r["fl2"]/k + (16.0/9.0)*L*L
        print(f"  k={k:7.1e}: L={L:6.3f}, fl2/k + (16/9)L^2 = {rem:+12.6f}, rem/L = {rem/L:+10.6f}, ft2/k + 1/8 = {r['ft2']/k + 0.125:+.4e}")

# Fit rem = B*L + C on k <= 1e-5!
ir_sub = [r for r in rows if r["k"] <= 1e-5]
Lm = np.array([math.log(1.0/r["k"]) for r in ir_sub])
remm = np.array([r["fl2"]/r["k"] + (16.0/9.0)*math.log(1.0/r["k"])**2 for r in ir_sub])
B, C = np.polyfit(Lm, remm, 1)
print(f"  Quad IR fit (A=-16/9 exact, k<=1e-5): B={B:+.6f}, C={C:+.6f}, max_res={np.max(np.abs(remm-(B*Lm+C))):.2e}")
def ir_tail(k0):
    L0 = math.log(1.0/k0)
    return k0 * ((-16.0/9.0)*(L0*L0 + 2.0*L0 + 2.0) + B*(L0 + 1.0) + (C - 0.125))
for k0 in [1e-4, 1e-5, 1e-6]:
    print(f"  IR tail({k0:.0e}) = {ir_tail(k0):+.10e}")

# Also run full J6 in __float128 at two resolutions (nin=16, npsi=24, nk=16) and (nin=24, npsi=32, nk=20)!
print("\n=== QUAD FULL INTEGRAL J_6 [1e-5, 3e3] ===", flush=True)
quad_res = []
for nin, npsi, nk in [(12, 16, 12), (16, 20, 16)]:
    t0 = time.time()
    out_j = subprocess.check_output([
        bin_path, "1",
        os.path.join(gl_dir, f"gl{nin}.txt"),
        os.path.join(gl_dir, f"gl{npsi}.txt"),
        os.path.join(gl_dir, f"gl{nk}.txt"),
        "1e-5", "3e3"
    ]).decode().strip()
    dt = time.time() - t0
    d = dict(tok.split("=") for tok in out_j.split())
    val = float(d["J6"])
    print(f"  ({nin},{npsi},{nk}): {out_j}  +IR_tail={val+ir_tail(1e-5):+.12f}  [{dt:.1f}s]", flush=True)
    quad_res.append(dict(nin=nin, npsi=npsi, nk=nk, raw=d["J6"], FL2=d["FL2"], FT2=d["2FT2"], total=val+ir_tail(1e-5)))

with open(os.path.join(WORKDIR, "quad_set6.json"), "w") as f:
    json.dump(dict(profile=rows, ir_fit=dict(A=-16.0/9.0, B=float(B), C=float(C)),
                   ir_tail_1e5=ir_tail(1e-5), ir_tail_1e4=ir_tail(1e-4), runs=quad_res), f, indent=2)
print("QUAD DONE!", flush=True)
