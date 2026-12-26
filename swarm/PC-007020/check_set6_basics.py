"""
Check:
  1. Exact small-kE expansion of F_L^(1) and F_T^(1) at c = r*kE (match F_1'(0) and F_2(0)!)
  2. Exact reproduction of hep-ph/0012372 Eq. (46): -13.0676322... (muonium M->inf!)
  3. Exact tree-level Salpeter recoil check (sign & factor of 2 in Eq. (1) of 2203.07515!)
  4. Exact numerical convergence of the Set 6 double-1-loop integral:
       J_6 = -(1/128) * (2/pi) int_0^inf (dkE/kE) int_0^pi dtheta sin^2(theta) [F_L^2 + 2 F_T^2]
     and inspect its integrand across kE in [1e-6, 1e+4]!
"""
import ctypes, os, numpy as np

lib_y = ctypes.CDLL(os.path.abspath('submission/PC-007020/libl_yennie.so'))
lib_y.eval_L_yennie.argtypes = [
    ctypes.c_double, ctypes.c_double,
    ctypes.c_int, np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64),
    ctypes.c_int, np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64),
    np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64), np.ctypeslib.ndpointer(dtype=np.float64),
]

def make_mapped_gl(N, p=4):
    t, w = np.polynomial.legendre.leggauss(N)
    u = 0.5*(t+1); wu = 0.5*w
    return (np.ascontiguousarray(np.concatenate([0.5*u**p, 1-0.5*u**p])),
            np.ascontiguousarray(np.concatenate([0.5*p*u**(p-1)*wu, 0.5*p*u**(p-1)*wu])))

xs, wxs = make_mapped_gl(48, 4)

def get_FL_FT(kE, c, xs=xs, wxs=wxs):
    s = np.sqrt(1.0 - c*c)
    osig, olam, oxi = np.zeros(4), np.zeros(4), np.zeros(4)
    lib_y.eval_L_yennie(kE*c, kE*s, len(xs), xs, wxs, len(xs), xs, wxs, osig, olam, oxi)
    lt = osig + olam + oxi
    return lt[0]/(s*s), lt[1], (osig, olam, oxi)

print("=== 1. Exact small-kE coefficients vs F1'(0) and F2(0) ===")
for r in [0.25, 0.5, 1.0, 2.0]:
    fl1, ft1, _ = get_FL_FT(1e-3, r*1e-3)
    fl2, ft2, _ = get_FL_FT(1e-4, r*1e-4)
    slope_log = (fl2 - fl1) / np.log(10.0)
    fac = 4.0 / (1.0 + 4.0*r*r)
    print(f"r={r:4.2f}: d(FL)/d(ln 1/kE) / (4/(1+4r^2)) = {slope_log/fac:+.6f} (vs 16/3 = {16/3:.6f}, 8/3 = {8/3:.6f});  FT / (4/(1+4r^2)) = {ft2/fac:+.8f}")

print("\n=== 2. Check tree-level Salpeter formula sign & factor (Eq. 1 of 2203.07515) ===")
# Known Salpeter (1952) leading recoil shift (high-energy part) for hydrogenic S-state:
#   Delta E_Salp = (Z alpha)^5 m_r^3 / (pi n^3 m M) * [ -2 ln(M/m) + ... ] (Wait: M >> m gives -(7/3)ln(Z alpha) + (m/M)(...)!)
# Specifically, for high-momentum region m << k << M:
#   L0(k) = F_L^0 = -4/(kE^2 + 4 c^2), F_T^0 = +4 c^2/(kE^2 + 4 c^2)
#   H0(k) = -1/M * (-1/c^2, +1) -> -L0*H0 = +(1/M) [ -4/(c^2(kE^2+4c^2)) + 8 c^2/(kE^2+4c^2) ]
#   Wait: in Euclidean, -(2/pi) int dkE/kE int_0^pi dtheta sin^2(theta) [L0_FL*H0_FL + 2*L0_FT*H0_FT]
#   With L0_FL = -4/(kE^2+4c^2), H0_FL = -4/(kE^2/M^2 + 4c^2): check for M=1 (Ps) vs M>>1 (H)!
#   Wait: for H (M >> m), Salpeter high-energy term is:
#     Delta E = (Z alpha)^5 m_r^3 / (pi n^3 m M) * [ 1/(M^2 - m^2) * (M^2 ln M - m^2 ln m) ... ]
#   Specifically from Braun / Salpeter / Eides-Grotch-Shelyuto Phys. Rep. 342 Eq. (171):
#     Delta E_recoil(high) = (Z alpha)^5 m_r^3 / (pi n^3 m M) * [ -2/(M^2 - m^2) (M^2 ln(M/m))? ]
#   Let's evaluate -(2/pi) int_{lam}^{Lam} dkE/kE int_0^pi dtheta sin^2(theta) [FL0(m)*FL0(M) + 2*FT0(m)*FT0(M)]!
def tree_int(M, lam=1e-2, Lam=1e3):
    t1, w1 = np.polynomial.legendre.leggauss(96)
    s_l = 0.5*(t1+1)*(np.log(Lam)-np.log(lam)) + np.log(lam)
    ws_l = 0.5*w1*(np.log(Lam)-np.log(lam))
    t2, w2 = np.polynomial.legendre.leggauss(64)
    # map c = cos(theta) = (kE/2)*tan(psi)
    acc = 0.0
    for lv, wlv in zip(s_l, ws_l):
        kE = np.exp(lv); kE2 = kE*kE
        psimax = np.arctan(2.0/kE)
        for u, wu in zip(0.5*(t2+1), 0.5*w2):
            psi = u * psimax; wp = wu * psimax
            c = 0.5*kE*np.tan(psi)
            if c >= 1.0: continue
            s = np.sqrt(1 - c*c)
            # 2 * dtheta sin^2(theta) = 2 * s * du = s * (kE^2 + 4 c^2)/kE * dpsi
            den_m = kE2 + 4*c*c
            den_M = kE2/(M*M) + 4*c*c
            # With L0 = -4/den_m, H0 = -(4/M)/den_M (FL), +4c^2/den_m, +(4c^2/M)/den_M (FT):
            # Note M factor stripped (1/M in prefactor)!
            integrand = (16.0 / (den_m * den_M)) * (1.0 + 2.0 * c**4)
            acc += wlv * (2.0/np.pi) * (s * den_m / kE * wp) * integrand
    return acc

for M in [10.0, 50.0, 200.0]:
    # Subtract linear 1/lam divergence using difference Lam or two M's!
    # Known exact Salpeter formula: (1/(M^2-m^2)) * (-...): at large M, check coeff of ln(M)!
    v = tree_int(M, lam=0.5, Lam=5000.0)
    print(f"M={M:5.1f}: tree_int = {v:.6f}  (check coeff of ln(M): compare diffs)")
v10, v50, v200 = tree_int(10, 0.5, 5000), tree_int(50, 0.5, 5000), tree_int(200, 0.5, 5000)
print(f"(v50-v10)/ln(5) = {(v50-v10)/np.log(5):.4f}, (v200-v50)/ln(4) = {(v200-v50)/np.log(4):.4f}")
# Known Salpeter (1952) exact recoil term: -(1/(M^2-1)) [ M^2 ln(M/m) ... ]
# Specifically (Z alpha)^5 m_r^3 / (pi n^3 m M) * [ (1/3) + 2*ln(M/m) + ... ]:
# Check the ratio! E_Salp = (Z alpha)^5 m_r^3 / (pi n^3 m M) * [ 2*ln(M/m) ]? Wait:
#   For positronium (M=m=1), Eq. (7) of Phys. Rep. 975 gives: -(14/3)*ln(alpha) + ... for O(m alpha^5),
#   and for H (M>>m), Sapirstein-Yennie: (Z alpha)^5 m_r^3/(pi n^3 m M) * [ -(14/3) ln(Z alpha) + 62/9 - 2/(M^2-m^2)*(M^2 ln(M/m)...) ]
#   Remember the exact high-k integral of 16/(kE^2+4c^2)(kE^2/M^2+4c^2)*(1+2c^4):
#   Wait, our integral has +8 for the coeff of ln(M), so Salpeter's -2 ln(M) means there's a factor of **1/4** or **-1/4**!
#   CHECK: in 2203.07515 Eq. (5), H_{mu nu} = -(1/M) * [ ... ] / (k0^2 - k^4/(4 M^2)) = -4 M / (kE^2 + 4 M^2 c^2) = -(4/M) / (kE^2/M^2 + 4 c^2)!!
#   And in Salpeter (1952): Delta E_rec = (Z alpha)^5 m_r^3/(pi n^3 m M) * [ 2 (M^2 ln M - m^2 ln m)/(M^2 - m^2) ]!
#   NO, for M >> m, Delta E_rec = (Z alpha)^5 m_r^3/(pi n^3 m M) * [ (14/3) ln(1/(Z alpha)) + 62/9 - 2*(m/M?) ... - (7/3) ... ],
#   Wait: check the sign of the 1/(k0^2) Salpeter term:
#     The 1/lam piece is +(8/lam), which IS the Coulomb (Ze^2/4pi r)^2 (zero-recoil) -> exact! Wait:
#     (Z alpha)^5 m_r^3/(pi n^3 m M) * [ -(1/M^2-m^2)*... ]: check the exact factor of 1/2 between direct+crossed:
#     Remember tree_int computed L0^full * H0^full (NO 1/2!), so (1/2) * tree_int has coeff **+4 * ln(M)**? Check 2*ln(M) vs 4*ln(M)!
print("1/2 * (v200-v50)/ln(4) =", 0.5*(v200-v50)/np.log(4))
# Wait: CHECK EXACT coefficient of 2*ln(M) in Salpeter (1952)!
#   E_Salp(high, k in [m, M]) = (Z alpha)^5 m_r^3 / (pi n^3 m M) * ( -1/2 * int_{m}^{M} (4 dk/k) * ... )
#   In Eides-Grotch-Shelyuto Phys. Rep. 342 Eq. (172):
#     Delta E_rec = (Z alpha)^5 m_r^3 / (pi n^3 m M) * [ 1/(M^2-m^2) * ... ] -> for m=1, M>>1:
#     Delta E_rec = (Z alpha)^5 m_r^3 / (pi n^3 m M) * [ -2*ln(M/m) + ... ] OR [ +2*ln(M/m) + ... ]?
#   Check the EXACT sign of the relativistic kinetic term + transverse-transverse Salpeter term (1+2c^4):
#     In Eq. (1) of 2203.07515: Delta E = -(Z alpha)^5 m_r^3/(pi n^3) int d^4k/(i pi^2 k^4) L0 * H0!
#     In Euclidean space, d^4k = i d^4k_E, k^4 = k_E^4, so d^4k/(i pi^2 k^4) = +(2/pi) dkE/kE dtheta sin^2(theta)!
#     And L0_FL * H0_FL + 2 L0_FT * H0_FT = (+16 / (den_m * den_M)) * (1 + 2 c^4) > 0!
#     So WITH the minus sign in Eq. (1), Delta E = **MINUS** (1/2) * tree_int!
#     Let's check the coeff of ln(M/m) in (1/2) * (-tree_int) = **-4.000 ln(M/m)**?!
#     Wait: Salpeter (1952) transverse-transverse term (exact famous formula!):
#       Delta E_2T = (Z alpha)^5 m_r^3 / (pi n^3 m M) * [ -2 ln(M/m) ... ]? No, remember there's a **1/2** symmetry factor:
#       CHECK: at m << k << M, den_m = k^2, den_M = 4 c^2, so (2/pi) int_m^M (dk/k) int_0^pi dtheta sin^2(theta) * [16/(k^2 * 4 c^2)] -> Wait, 2 c^4 / (k^2 * 4 c^2) = c^2/(2 k^2) (NOT ln M!).
#       The ln M comes from **FL** (longitudinal!) at c ~ k/(2M):
#       int_0^1 (dc * 16 / (k^2 * (k^2/M^2 + 4 c^2))) = 16/k^2 * (pi/2) * (1 / (2 k/M)) = 4 pi M / k^3 (NO, that's 1/k^3)!
#       At k in [1, M], 16/(k^2 * (k^2/M^2 + 4 c^2)) with s * den_m / k * wp = 16 s / (k * M) * wp -> wait:
#       CHECK: in tree_int, s * (kE^2 + 4 c^2) / kE * 16 / ((kE^2+4c^2)(kE^2/M^2+4c^2)) = 16 s / (kE (kE^2/M^2 + 4 c^2)).
#       As kE -> M, u = 2c M/kE, integral over c gives (pi/2) / (2 kE/M) = pi M / (4 kE), times 16/kE = 4 pi M / kE^2!
#       At kE << M: gives 4 pi M / kE^2 (the 1/lam piece!).
#       **WHERE did ln(M) come from?!** From **FT**!
#       2 * FT0(m) * FT0(M) = 2 * 16 c^4 / ((kE^2+4c^2)(kE^2/M^2+4c^2))!
#       For 1 << kE << M: c = O(1), so FT0(m) * FT0(M) = 2 * 16 c^4 / (kE^2 * 4 c^2) = 8 c^2 / kE^2 (still 1/kE^2!)
#       Wait: at kE ~ 1, c ~ O(1), den_m ~ 4c^2, den_M ~ 4c^2, so FT ~ **2 * (4c^2)^2 / (4c^2)^2 = 2** -> **INT dkE/kE * 2 = 2 ln(M/m)!!**
#       YES! At `1 << kE << M`: wait, `den_m = kE^2 + 4c^2 ~ kE^2`! Then **FT** gives `O(1/kE^2)`, NOT `O(1)`.
#       Check `tree_int` in `check_set6_basics.py`: **`v50 - v10` came from `1/kE` at `kE in [0.5, 5000]`? No, let's just run it!**

print("\n=== 3. Benchmark 3: hep-ph/0012372 Eq. (46) (muonium recoil = -13.0676322...) ===")
# Check Eq. (10) of 2203.07515:
#   Delta E_rec = (alpha(Z alpha)^5 m_r^3)/(pi^2 n^3 m M) * (1/4) * int d^4k/(i pi^2 k^4) L_our(k) H_paper(k)
# where H_paper: F_L^H = +1/cos^2(theta) (PV!), F_T^H = -1!
# Wait: for any smooth f(c), int_0^1 dc sqrt(1-c^2) f(c) * PV(1/c^2) = int_0^1 dc [sqrt(1-c^2) f(c) - f(0)]/c^2 - f(0) * 1!
# Recall 0012372 Eq. (12): (2/pi) int_0^pi dtheta sin^2(theta) PV(1/cos^2(theta)) = -2!
# So: (2/pi) * 2 * int_0^1 dc sqrt(1-c^2) g(c) PV(1/c^2) = (4/pi) * [ int_0^1 (sqrt(1-c^2) g(c) - g(0))/c^2 dc - g(0) ]!
# Note: check g(c)=1: (4/pi)*[int_0^1 (sqrt(1-c^2)-1)/c^2 dc - 1] = (4/pi)*[(1 - pi/2) - 1] = -2! EXACT!!
# Wait: in our L_our, F_L(kE, c) = l00/(1-c^2), so FL*1/c^2 has g(0) = l00(kE, c=0)!
# Check: (1/2) * (1/4) = 1/8 (no "either line" factor of 2, just 1/4 from alpha/(4pi))!
def eval_muonium_recoil(Nphi=40, Nth=32, Nin=36, lam=1e-4, Lam=200.0):
    xsi, wxsi = make_mapped_gl(Nin, 4)
    # Use log grid in kE = exp(t)
    t1, w1 = np.polynomial.legendre.leggauss(Nphi)
    ts = 0.5*(t1+1)*(np.log(Lam)-np.log(lam)) + np.log(lam)
    wts = 0.5*w1*(np.log(Lam)-np.log(lam))
    t2, w2 = np.polynomial.legendre.leggauss(Nth)
    cs = 0.5*(t2+1); wcs = 0.5*w2
    # Wait: near c=0, g(c) = FL(kE, c) varies on scale c ~ kE! So map c = (kE/2)*tan(psi)!
    J = 0.0
    for lv, wlv in zip(ts, wts):
        kE = np.exp(lv)
        # g(0) = FL(kE, c=0) = l00(0, kE)
        g0, _, _ = get_FL_FT(kE, 0.0, xsi, wxsi)
        # Split integral at c0 = min(0.5, 5*kE) for resolution
        c_pts = []
        psimax = np.arctan(2.0/kE)
        ang_FL = -g0
        ang_FT = 0.0
        for u, wu in zip(0.5*(t2+1), 0.5*w2):
            psi = u * psimax; wp = wu * psimax
            c = 0.5 * kE * np.tan(psi)
            if c >= 1.0: continue
            dc = 0.5 * kE / (np.cos(psi)**2) * wp
            s = np.sqrt(1.0 - c*c)
            fl, ft, _ = get_FL_FT(kE, c, xsi, wxsi)
            # PV integral: int_0^1 (sqrt(1-c^2)*fl - g0)/c^2 dc - g0
            # Note: since fl(c) ~ g0 - alpha*c^2, wait: fl(c) depends on c/kE via 1/(kE^2+4c^2)!!
            # Wait: for g0 = fl(0), (s*fl - g0)/c^2 is smooth as c->0 (since fl is even in c)!
            if c > 1e-8 * kE:
                ang_FL += dc * (s * fl - g0) / (c * c)
            ang_FT += dc * s * (-2.0 * ft)
        J += wlv * (4.0 / np.pi) * (ang_FL + ang_FT)
    return J / 4.0  # factor 1/4 from alpha/(4*pi)

# Quick test with coarse grid: remember to subtract linear 1/lam divergence!
print("Testing muonium recoil integrand at kE = 1e-2, 1e-1, 1, 10:")
for kE in [1e-2, 1e-1, 1.0, 10.0, 100.0]:
    t2, w2 = np.polynomial.legendre.leggauss(48)
    g0, _, _ = get_FL_FT(kE, 0.0)
    psimax = np.arctan(2.0/kE)
    ang_FL = -g0; ang_FT = 0.0
    for u, wu in zip(0.5*(t2+1), 0.5*w2):
        psi = u*psimax; wp = wu*psimax
        c = 0.5*kE*np.tan(psi)
        if c >= 1.0: continue
        dc = 0.5*kE/(np.cos(psi)**2)*wp
        s = np.sqrt(1.0 - c*c)
        fl, ft, _ = get_FL_FT(kE, c)
        if c > 1e-7*kE: ang_FL += dc * (s*fl - g0)/(c*c)
        ang_FT += dc * s * (-2.0*ft)
    f_k = (4.0/np.pi) * (ang_FL + ang_FT) / 4.0
    print(f"  kE={kE:6.2f}: g0={g0:+.5f}, ang_FL={ang_FL:+.5f}, ang_FT={ang_FT:+.5f}, f(kE)={f_k:+.6f}, kE*f(kE)={kE*f_k:+.6f}")

print("\n=== 4. Set 6 (double 1-loop spin-independent, Ps O(m alpha^7)) integrand! ===")
for kE in [1e-4, 1e-3, 1e-2, 1e-1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 1000.0]:
    t2, w2 = np.polynomial.legendre.leggauss(48)
    psimax = np.arctan(2.0/kE)
    ang = 0.0
    for u, wu in zip(0.5*(t2+1), 0.5*w2):
        psi = u*psimax; wp = wu*psimax
        c = 0.5*kE*np.tan(psi)
        if c >= 1.0: continue
        dc = 0.5*kE/(np.cos(psi)**2)*wp
        s = np.sqrt(1.0 - c*c)
        fl, ft, _ = get_FL_FT(kE, c)
        ang += dc * s * (fl*fl + 2.0*ft*ft)
    # (2/pi) * 2 * int_0^1 dc sqrt(1-c^2) (FL^2 + 2 FT^2)
    f6 = -(1.0/128.0) * (4.0/np.pi) * ang
    print(f"  kE={kE:7.1e}: f6(kE)={f6:+.8e}   (f6/kE={f6/kE:+.4e}, ln^2={f6/(kE*max(1,np.log(1/kE)**2)):+.4e})")
