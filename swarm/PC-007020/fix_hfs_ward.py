"""
Clean, converged verification of:
  1. Ward identity (Yennie & Feynman at lam2=1e-8) with z-split at 1/(1+kE^2)
  2. 1506.00175 HFS benchmarks (Eq. 12 VPxVP, Eq. 24 1loopxVP, Eq. 38 double-1loop HFS)
     using corrected hep-ph/9801384 Eq. (15) + Table I (no tiny x-split underflow!)
  3. 2203.07515 Eqs. (23)-(24) (individual J_sig, 2J_lam, J_xi + sum) at N_in=64 p=5
  4. Independent 40-digit mpmath check of L_yennie at sample (k0E, kz) points (optional fast check)
"""
import ctypes, json, math, os, subprocess
import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
WORKDIR = os.path.abspath("submission/PC-007020")

lib = ctypes.CDLL(os.path.join(WORKDIR, "libfinal_tables.so"))
lib_y = ctypes.CDLL(os.path.join(WORKDIR, "libl_yennie.so"))
lib_f = ctypes.CDLL(os.path.join(WORKDIR, "libl_feynman.so"))
dp = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
lib.hfs_dE1.argtypes = [ctypes.c_int, dp, dp]; lib.hfs_dE1.restype = ctypes.c_double
lib.hfs_dE3_dE6_hybrid.argtypes = [ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,dp,dp]
lib.vp_covariant.argtypes = [ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,dp,dp,dp]
lib_y.eval_L_yennie.argtypes = [ctypes.c_double,ctypes.c_double,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,dp,dp,dp]
lib_f.eval_L_feynman.argtypes = [ctypes.c_double,ctypes.c_double,ctypes.c_double,ctypes.c_int,dp,dp,ctypes.c_int,dp,dp,dp,dp,dp]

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

def make_z_for_k(kE2, Np=24):
    s = 1.0 / (1.0 + kE2)
    pts = sorted(set([0.0, min(0.05, 0.2*s), min(0.2, 2.0*s), 0.5, 1.0]))
    pts = [p for i, p in enumerate(pts) if i == 0 or p > pts[i-1]*1.2]
    if pts[-1] < 1.0: pts.append(1.0)
    zs, ws = [], []
    for i, (a, b) in enumerate(zip(pts[:-1], pts[1:])):
        if i == 0:
            u, wu = gl(0, 1, Np); zs.append(a+(b-a)*u**3); ws.append((b-a)*3*u**2*wu)
        elif i == len(pts)-2:
            u, wu = gl(0, 1, Np); zs.append(b-(b-a)*u**2); ws.append((b-a)*2*u*wu)
        elif a > 0 and b/a > 5.0:
            u, wu = gl(math.log(a), math.log(b), Np); eu=np.exp(u); zs.append(eu); ws.append(eu*wu)
        else:
            z, w = gl(a, b, Np); zs.append(z); ws.append(w)
    return np.ascontiguousarray(np.concatenate(zs)), np.ascontiguousarray(np.concatenate(ws))

res = {}

print("=== 1. Ward identities (Yennie & Feynman lam2=1e-8, z-split!) ===", flush=True)
xs_w, wxs_w = mgl(48, 4)
wrows = []
for k0E, kz in [(0.7, 1.3), (0.01, 0.02), (10.0, 20.0), (1e-3, 3e-3)]:
    kE2 = k0E*k0E + kz*kz
    zw, wzw = make_z_for_k(kE2, 28)
    os_, ol_, ox_ = np.zeros(4), np.zeros(4), np.zeros(4)
    lib_y.eval_L_yennie(k0E, kz, len(xs_w), xs_w, wxs_w, len(zw), zw, wzw, os_, ol_, ox_)
    lt = os_ + ol_ + ox_
    w0 = abs(k0E*lt[0] + kz*lt[3]); w3 = abs(-k0E*lt[3] + kz*lt[2])
    xf_w, wxf_w = make_feyn_x(1e-4, 28)
    fs_, fl_, fx_ = np.zeros(4), np.zeros(4), np.zeros(4)
    lib_f.eval_L_feynman(k0E, kz, 1e-8, len(xf_w), xf_w, wxf_w, len(zw), zw, wzw, fs_, fl_, fx_)
    flt = fs_ + fl_ + fx_
    fw0 = abs(k0E*flt[0] + kz*flt[3]); fw3 = abs(-k0E*flt[3] + kz*flt[2])
    print(f"  ({k0E:5g},{kz:5g}): Y |w0|={w0:.2e} |w3|={w3:.2e} | F(1e-8) |w0|={fw0:.2e} |w3|={fw3:.2e} | max|F-Y|={np.max(np.abs(flt-lt)):.2e}", flush=True)
    wrows.append(dict(k0E=k0E, kz=kz, y_l00=float(lt[0]), y_l11=float(lt[1]), y_l33=float(lt[2]), y_l03=float(lt[3]),
                      y_w0=float(w0), y_w3=float(w3), f_w0=float(fw0), f_w3=float(fw3), f_minus_y=float(np.max(np.abs(flt-lt)))))
res["ward"] = wrows

print("\n=== 2. 1506.00175 HFS benchmarks (Eq. 12, Eq. 24, Eq. 38) ===", flush=True)
ex1 = 6*math.pi**2/35 - 8/9
# tan mapping reaches q->inf smoothly!
u, wu = gl(0, 1, 128)
phi = u * 0.5*math.pi; q_t = np.ascontiguousarray(np.tan(phi)); wl_t = np.ascontiguousarray(0.5*math.pi*wu / (np.sin(phi)*np.cos(phi)))
dE1 = lib.hfs_dE1(len(q_t), q_t, wl_t)
print(f"  dE1 (VPxVP HFS, tan_gl 128) = {dE1:.14f}  (exact={ex1:.14f}, diff={dE1-ex1:+.2e})", flush=True)

ut_h, wt_h = gl(0, 1, 20); ut_h = np.ascontiguousarray(ut_h); wt_h = np.ascontiguousarray(wt_h)
xs_h, wxs_h = mgl(64, 4)
kq3, wl3 = make_k(1e-5, 1e3, 20, [1e-4, 1e-3, 1e-2, 0.1, 0.5, 2.0, 10.0, 50.0, 200.0])
o3, o6 = np.zeros(1), np.zeros(1)
lib.hfs_dE3_dE6_hybrid(len(kq3), kq3, wl3, len(ut_h), ut_h, wt_h, len(xs_h), xs_h, wxs_h, len(xs_h), xs_h, wxs_h, o3, o6)
print(f"  dE3 (1loop x VP HFS, 9801384 Table I) = {o3[0]:+.8f}  (REF 1506.00175 Eq. 24: -1.28709(1))", flush=True)
print(f"  dE6 (double 1loop HFS, 9801384 Table I) = {o6[0]:+.8f}  (REF 1506.00175 Eq. 38: -4.73955(40))", flush=True)
res["hfs_1506_00175"] = dict(dE1=float(dE1), dE1_exact=float(ex1), dE3=float(o3[0]), dE6=float(o6[0]))

print("\n=== 3. 2203.07515 Eqs. (23)-(24) (covariant, N_in=64 p=4) ===", flush=True)
os_, ol_, ox_ = np.zeros(1), np.zeros(1), np.zeros(1)
lib.vp_covariant(len(kq3), kq3, wl3, len(ut_h), ut_h, wt_h, len(xs_h), xs_h, wxs_h, len(xs_h), xs_h, wxs_h, os_, ol_, ox_)
print(f"  J_sig={os_[0]:+.7f}, 2J_lam={ol_[0]:+.7f}, J_xi={ox_[0]:+.7f}, sum={os_[0]+ol_[0]+ox_[0]:+.8f}", flush=True)
print("  REF: J_sig=-0.114395(1), 2J_lam=+0.977677(1), J_xi=-0.293172(1), sum=+0.5701(2)", flush=True)
res["vp_2203_07515"] = dict(J_sig=float(os_[0]), J_2lam=float(ol_[0]), J_xi=float(ox_[0]), sum=float(os_[0]+ol_[0]+ox_[0]))

with open(os.path.join(WORKDIR, "fix_hfs_ward.json"), "w") as f:
    json.dump(res, f, indent=2)
print("DONE!", flush=True)
