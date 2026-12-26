#!/usr/bin/env python3
"""PC-002650 Phase A: Exact analytical + numerical comparison of X-line orientation criteria."""
import json, math
import numpy as np
import sympy as sp

# ============================================================
# 1. SymPy exact small-asymmetry expansions around b=1, r=1
# ============================================================
a, th, b, r = sp.symbols('alpha theta b r', real=True, positive=True)
eps, db, dr = sp.symbols('epsilon delta_b delta_r', real=True)

# Coordinate frame: B1 = B1*(cos(a) m + sin(a) l), B2 = B2*(cos(th-a) m - sin(th-a) l)
# Reconnecting components: B1L = sin(a), B2L = b*sin(th-a) (units of B1)
# Guide components: B1M = cos(a), B2M = b*cos(th-a) (units of B1)
B1L = sp.sin(a)
B2L = b * sp.sin(th - a)
B1M = sp.cos(a)
B2M = b * sp.cos(th - a)

# Log-objectives (maximizing log f is equivalent to maximizing f > 0)
log_Hesse = 2 * sp.log(B1L * B2L)
# Swisdak & Drake (2007) Eq. (7): v_A,asym^2 = B1L B2L (B1L+B2L) / (B1L*r + B2L)
log_SD = sp.log(B1L) + sp.log(B2L) + sp.log(B1L + B2L) - sp.log(B1L * r + B2L)
# Cassak & Shay (2007) Eq. (19): E_CS = [B1L B2L / (B1L+B2L)] * v_A,asym
#   = (B1L B2L)^(3/2) / [(B1L+B2L)^(1/2) (B1L*r + B2L)^(1/2)]
log_CS = sp.Rational(3, 2) * (sp.log(B1L) + sp.log(B2L)) - sp.Rational(1, 2) * sp.log(B1L + B2L) - sp.Rational(1, 2) * sp.log(B1L * r + B2L)
# Liu+18 text (suspected typo: exponent 1/2 instead of 3/2)
log_L18txt = sp.Rational(1, 2) * (sp.log(B1L) + sp.log(B2L)) - sp.Rational(1, 2) * sp.log(B1L + B2L) - sp.Rational(1, 2) * sp.log(B1L * r + B2L)
# Sonnerup (1974): B1M - B2M = 0
eq_Son = B1M - B2M
# Equal reconnecting field: B1L - B2L = 0 (puts resonant surface z_s = 0!)
eq_EqRec = B1L - B2L

def small_asym_shift(expr, is_eq=False, name=""):
    """Solve d(expr)/da = 0 (or expr = 0) to 1st order in (db, dr) with b=1+s*db, r=1+s*dr, a=th/2+s*da."""
    s = sp.symbols('s', real=True)
    da = sp.symbols('da', real=True)
    f = expr if is_eq else sp.diff(expr, a)
    f_sub = f.subs({b: 1 + s * db, r: 1 + s * dr, a: th / 2 + s * da})
    c0 = sp.simplify(f_sub.subs(s, 0))
    c1 = sp.simplify(sp.diff(f_sub, s).subs(s, 0))
    sol = sp.simplify(sp.solve(c1, da)[0])
    # Also try trigsimp for crisp form
    sol = sp.trigsimp(sol)
    # Verify numerically with a concrete point (th=pi/2, db=0.01, dr=-0.02)
    print(f"  {name:18s}: c0={c0},  alpha - theta/2 = {sol}")
    return sol

print("=== 1. SymPy Exact 1st-Order Expansions (b = 1+db, r = 1+dr) ===")
sol_H = small_asym_shift(log_Hesse, False, "Hesse13 / Bisect")
sol_Son = small_asym_shift(eq_Son, True, "Sonnerup74")
sol_EqRec = small_asym_shift(eq_EqRec, True, "B1L=B2L (z_s=0)")
sol_SD = small_asym_shift(log_SD, False, "Swisdak-Drake07")
sol_CS = small_asym_shift(log_CS, False, "Cassak-Shay07")
sol_L18t = small_asym_shift(log_L18txt, False, "L18-text(1/2)")

# Also check Tearing Delta' and l_s^-1 at k = kc/2 for fixed delta:
# Delta' ~ 4(B1L^2+B2L^2)/[k delta^2 (B1L+B2L)^2] - 2k
# k_c = sqrt(2(B1L^2+B2L^2)) / [delta (B1L+B2L)]
# At k = k_c/2: k*Delta' = 3*(B1L^2+B2L^2)/[delta^2 (B1L+B2L)^2]  (independent of b,r? NO: depends on B1L/B2L!)
# WAIT! Check: (B1L^2+B2L^2)/(B1L+B2L)^2 = (1 + x^2)/(1+x)^2 is MINIMUM at x=1 (symmetric) and grows as x->0 or inf!
B1L_s, B2L_s = sp.sin(a), b * sp.sin(th - a)
# At z_s, tanh(z_s/delta) = (B1L - B2L)/(B1L + B2L)
ts = (B1L_s - B2L_s) / (B1L_s + B2L_s)
BM_zs = (B1M + B2M) / 2 + (B2M - B1M) / 2 * ts  # guide field at z_s
# Simplify BM_zs!
BM_zs_simp = sp.simplify(BM_zs)
print(f"  Guide field at z_s: BM(z_s) = {BM_zs_simp}")
# Note: (B1M*B2L + B2M*B1L) / (B1L+B2L) = b*sin(th) / (sin(a) + b*sin(th-a)) !!
check_id = sp.simplify(BM_zs - b * sp.sin(th) / (B1L_s + B2L_s))
print(f"  Identity check BM(z_s) - b*sin(th)/(B1L+B2L) = {check_id}")
# Thus l_s^-1 = 2 B1L B2L / [delta (B1L+B2L) |BM(z_s)|] = 2 B1L B2L / [delta * b * sin(th)] !!
# WHOA! Look at that cancellation! (B1L+B2L) cancels identically!!
# WAIT: check! l_s^-1 = [2 sin(a) sin(th-a)] / [delta * sin(th)] !!
# Verify! B1L*B2L = b*sin(a)*sin(th-a), divide by b*sin(th) => b cancels TOO!!
log_lsinv = sp.log(sp.sin(a) * sp.sin(th - a))
print("  EXACT RESULT: l_s^-1(alpha) = 2 sin(a) sin(th-a) / (delta sin(th)) -- INDEPENDENT of b, so maximized at alpha = th/2!")
# Now check gamma_thin ~ d_e(z_s) * k_c/2 * v_the(z_s) / l_s
# Since d_e ~ n(z_s)^(-1/2) and v_the ~ T_e(z_s)^(1/2), d_e * v_the ~ sqrt(T_e/n) = sqrt(p_e) / n!
# Let's double check with Liu+18 exact equilibrium FIRST before generalizing!

# ============================================================
# 2. Exact numerical evaluator for any (b, r, th, beta1, Ti_Te, delta_di)
# ============================================================
def eval_criteria_curves(b_val, r_val, th_rad, beta1=1.0, Ti_Te=5.0, delta_di=0.8,
                         uniform_T=True, mi_me=25.0, n_ang=3601):
    """Evaluate all orientation criteria on alpha in (0, th).
    Equilibrium: B(z) = (B1+B2)/2 + (B2-B1)/2 * tanh(z/delta)
      Side 1 (z -> -inf): B = B1*(cos a, sin a), rho = 1, p1 = beta1 * B1^2 / 2 (with mu0=1)
      Side 2 (z -> +inf): B = B2*(cos(th-a), -sin(th-a)), rho = r, p2 = p1 + (B1^2 - B2^2)/2
      Pressure balance requires p2 > 0 <=> beta1 > b^2 - 1 (for b > 1).
    """
    al = np.linspace(1e-4 * th_rad, (1.0 - 1e-4) * th_rad, n_ang)
    B1L = np.sin(al)
    B2L = b_val * np.sin(th_rad - al)
    B1M = np.cos(al)
    B2M = b_val * np.cos(th_rad - al)

    # 1. Hesse et al. (2013) / Bisection
    f_Hesse = (B1L * B2L) ** 2

    # 2. Sonnerup (1974): equal guide field B1M = B2M
    cos_th = math.cos(th_rad)
    if cos_th < min(b_val, 1.0 / b_val):
        al_Son = math.atan2(1.0 - b_val * cos_th, b_val * math.sin(th_rad))
        if al_Son < 0: al_Son += math.pi
    else:
        al_Son = float('nan')

    # 3. Swisdak & Drake (2007): v_A,asym
    vA2 = B1L * B2L * (B1L + B2L) / (r_val * B1L + B2L)
    f_SD = np.sqrt(np.maximum(vA2, 0.0))

    # 4. Cassak & Shay (2007) Eq. (19): E_CS = [B1L B2L / (B1L+B2L)] * v_A,asym
    f_CS = (B1L * B2L / (B1L + B2L)) * f_SD

    # 5. Liu+18 text (1/2 exponent check)
    f_L18t = np.sqrt(B1L * B2L) / np.sqrt((B1L + B2L) * (r_val * B1L + B2L))

    # 6. Liu+18 Eq (4) & modified d_e-scale oblique tearing for linear-tanh equilibrium
    # Pressure balance (mu0=1, B1=1):
    p1 = 0.5 * beta1
    p2 = p1 + 0.5 * (1.0 - b_val ** 2)
    valid_pb = p2 > 0.0
    if valid_pb:
        ts = (B1L - B2L) / (B1L + B2L)  # tanh(z_s/delta)
        # B at z_s (pure guide field, since F(z_s)=0)
        BM_zs = b_val * math.sin(th_rad) / (B1L + B2L)
        B_zs_sq = BM_zs ** 2
        # Total pressure at z_s
        p_tot = p1 + 0.5
        p_zs = p_tot - 0.5 * B_zs_sq
        # Species pressure split (uniform Ti/Te)
        fe = 1.0 / (1.0 + Ti_Te)
        pe_zs = fe * p_zs
        # Density profile: if uniform T, n(z) = p(z)/T; else linear tanh in n
        if uniform_T:
            # T = p1/1 = p2/r => requires r = p2/p1! Fall back to linear tanh n(z) if inconsistent
            if abs(r_val - p2 / p1) < 1e-3:
                T_uni = p1
                n_zs = p_zs / T_uni
                Te_zs = fe * T_uni
            else:
                n_zs = 0.5 * (1.0 + r_val) + 0.5 * (r_val - 1.0) * ts
                Te_zs = pe_zs / n_zs
        else:
            n_zs = 0.5 * (1.0 + r_val) + 0.5 * (r_val - 1.0) * ts
            Te_zs = pe_zs / n_zs

        # Local d_e(z_s) = d_e1 / sqrt(n_zs) where d_e1 = d_i1 / sqrt(mi_me)
        de_zs = (1.0 / math.sqrt(mi_me)) / np.sqrt(np.maximum(n_zs, 1e-12))
        vthe_zs = np.sqrt(np.maximum(2.0 * Te_zs * mi_me, 0.0))  # in v_A1 units

        # Tearing Delta' at k = kc/2 (Liu+18 Eq 3 generalized)
        # kc * delta = sqrt(2*(B1L^2+B2L^2)) / (B1L + B2L)
        kc_delta = np.sqrt(2.0 * (B1L ** 2 + B2L ** 2)) / (B1L + B2L)
        k_val = 0.5 * kc_delta / delta_di
        Delta_prime = 4.0 * (B1L ** 2 + B2L ** 2) / (k_val * delta_di ** 2 * (B1L + B2L) ** 2) - 2.0 * k_val
        ls_inv = 2.0 * B1L * B2L / (delta_di * b_val * math.sin(th_rad))

        # Thick-sheet tearing: gamma ~ d_e^2 * Delta' * k * v_the / l_s
        f_tear_thick = (de_zs ** 2) * Delta_prime * k_val * vthe_zs * ls_inv
        # Thin-sheet (d_e-scale) tearing: Delta' d_e -> 1 => gamma ~ d_e * k * v_the / l_s
        f_tear_thin = de_zs * k_val * vthe_zs * ls_inv

        # Diamagnetic drift suppression metric (Swisdak et al. 2003/2010):
        # At z_s, |V_iL* - V_eL*| / (2 v_A,asym), where V_iL* = (B_M / (n B^2)) dp_i/dz
        # Since dp/dz = -d(B^2/2)/dz = -B . dB/dz, and at z_s, B = BM_zs * m_hat:
        #   dp/dz|_{z_s} = -BM_zs * [(B2M - B1M)/(2*delta)] * (1 - ts^2)
        dBM_dz = (B2M - B1M) / (2.0 * delta_di) * (1.0 - ts ** 2)
        dp_dz = -BM_zs * dBM_dz
        # Total diamagnetic drift difference |V_i* - V_e*| = |dp/dz| / (e n |BM_zs|) (in ion units, factor d_i1)
        # Note |BM_zs| cancels in numerator/denominator!
        V_dia = np.abs(dp_dz) / (np.maximum(n_zs, 1e-12) * np.maximum(np.abs(BM_zs), 1e-12))
        dia_ratio = V_dia / (2.0 * np.maximum(f_SD, 1e-12))
        # Also global Swisdak 2010 ratio using |beta2 - beta1| vs 2*(delta/d_i)*tan(th/2):
        # Note side-specific beta_j = 2*p_j / B_j^2
        beta2 = 2.0 * p2 / (b_val ** 2)
        swisdak_global = abs(beta1 - beta2) / (2.0 * delta_di * math.tan(0.5 * th_rad))
        # Diamagnetic-penalized SD/CS proxy: v_out_eff = max(0, v_A,asym - 0.5*V_dia)
        f_SD_dia = np.maximum(0.0, f_SD - 0.5 * V_dia)
    else:
        f_tear_thick = f_tear_thin = dia_ratio = f_SD_dia = None
        swisdak_global = float('nan')

    deg = np.degrees(al)
    def argmax_deg(arr):
        if arr is None or np.all(np.isnan(arr)) or np.max(arr) <= 0:
            return float('nan')
        return float(deg[int(np.nanargmax(arr))])

    res = {
        "bisect": 0.5 * math.degrees(th_rad),
        "Sonnerup": math.degrees(al_Son) if not math.isnan(al_Son) else float('nan'),
        "SD": argmax_deg(f_SD),
        "CS": argmax_deg(f_CS),
        "L18txt": argmax_deg(f_L18t),
        "tear_thick": argmax_deg(f_tear_thick),
        "tear_thin": argmax_deg(f_tear_thin),
        "SD_dia": argmax_deg(f_SD_dia),
        "dia_ratio_at_bisect": float(dia_ratio[n_ang // 2]) if valid_pb else float('nan'),
        "swisdak_global": float(swisdak_global),
        "valid_pb": valid_pb,
    }
    return res, (deg, f_SD, f_CS, f_L18t, f_tear_thick, f_tear_thin)

# ============================================================
# 3. Validate directly against Liu et al. (2018, arXiv:1805.07774)!
# ============================================================
print("\n=== 2. Benchmark vs Liu et al. (2018, arXiv:1805.07774) ===")
# B1 = (-0.5, 1.0), B2 = (1.5, 1.0) => |B1|=sqrt(1.25), |B2|=sqrt(3.25), n1=1, n2=1/3, T=3/8 (in B0^2/n0)
B1_l18 = math.hypot(0.5, 1.0)
B2_l18 = math.hypot(1.5, 1.0)
b_l18 = B2_l18 / B1_l18
r_l18 = 1.0 / 3.0
# Angle between B1=(-0.5,1) and B2=(1.5,1):
ang_B1_y = math.atan2(0.5, 1.0)   # B1 is at +26.565 deg from +y0 (towards -x0)
ang_B2_y = math.atan2(1.5, 1.0)   # B2 is at +56.310 deg from +y0 (towards +x0)
th_l18 = ang_B1_y + ang_B2_y      # 82.875 deg
# Pressure balance: p1 = n1 * T = 3/8 B0^2, B1^2/2 = 1.25/2 = 5/8 B0^2 => beta1 = 2*(3/8)/1.25 = 0.6
# Check p2 = (1/3)*(3/8) = 1/8, B2^2/2 = 3.25/2 = 13/8 => p2 + B2^2/2 = 14/8 = 7/4? Wait T=3/8 B0^2/(4pi n0) vs 8pi:
# In L18: T = 3 B0^2 / (8 pi n0), so p1 = 3/8 (B0^2/pi) = 3/4 (B0^2/2pi) => beta1 = 2*p1 / B1^2 = 0.75 / 1.25 = 0.6?
# Check: p1 + B1^2/8pi = (3 + 1.25)/8pi = 4.25/8pi; p2 + B2^2/8pi = (1 + 3.25)/8pi = 4.25/8pi! EXACT!
# So beta1 = (3/8pi)/(1.25/8pi) = 3/1.25 = 2.4!! (factor of 4pi: beta = 8pi p / B^2 = 3 / 1.25 = 2.4!)
beta1_l18 = 3.0 / 1.25
res_l18, _ = eval_criteria_curves(b_l18, r_l18, th_l18, beta1=beta1_l18, Ti_Te=5.0, delta_di=0.8, uniform_T=True, mi_me=25.0)
# Convert alpha (from B1) to Liu+18's theta_box (from y0, negative = tilted toward bisector):
# Bisector is at alpha = th/2 = 41.4375 deg from B1, which is 26.565 - 41.4375 = -14.8725 deg from y0!
print(f"  b={b_l18:.4f}, r={r_l18:.4f}, theta={math.degrees(th_l18):.2f} deg, beta1={beta1_l18:.2f}")
print(f"  Verify p2/p1 = {(0.5*beta1_l18 + 0.5*(1-b_l18**2))/(0.5*beta1_l18):.4f} (should be 1/3 = 0.3333)")
print("  Predicted angles in Liu+18 frame (deg from y0; L18 quoted: bisect=-14.87, tear_d_e=-13.8, tear=-8, 3D PIC=-13):")
for k in ["bisect", "Sonnerup", "SD", "CS", "L18txt", "tear_thick", "tear_thin", "SD_dia"]:
    ang_l18 = math.degrees(ang_B1_y) - res_l18[k] if not math.isnan(res_l18[k]) else float('nan')
    print(f"    {k:12s}: alpha={res_l18[k]:6.2f} deg  ->  theta_L18={ang_l18:7.2f} deg")
print(f"    dia_ratio@bisect = {res_l18['dia_ratio_at_bisect']:.3f}, swisdak_global = {res_l18['swisdak_global']:.3f}")

# ============================================================
# 4. Compare 1D exact shooting/FD Delta' vs Liu+18 analytic Delta'
# ============================================================
def exact_fd_delta_prime(b_val, th_rad, al_rad, k_val, delta=1.0, Zmax=10.0, N=2001):
    """Solve psi'' = (k^2 + F''/F) psi on (-Zmax, z_s) and (z_s, Zmax) with decaying BCs,
    using exact asymptotic behavior psi ~ e^{-k|z|} and Frobenius jump at z_s."""
    B1L = math.sin(al_rad)
    B2L = b_val * math.sin(th_rad - al_rad)
    ts = (B1L - B2L) / (B1L + B2L)
    if abs(ts) >= 0.999:
        return float('nan')
    zs = delta * math.atanh(ts)
    # Use log-derivative / shooting in Riccati? Simpler: note F = c0 - c1*tanh(z/d)
    # Near z_s, F(z) = F'(z_s)*eps + (1/2)F''(z_s)*eps^2; note F''/F = (2/d^2)*sech^2*tanh / (ts - tanh)
    # On each side, integrate psi inward from +-Zmax with psi=1, psi' = -+k to z_s +- eps,
    # Wait: logarithmic term from F''(z_s)/F'(z_s) cancels in [psi'/psi]_{zs-eps}^{zs+eps} as long as eps is identical!
    # Check: d^2 psi/dz^2 = (k^2 + a_1/eps) psi => psi(eps) = 1 + a_1 eps ln|eps| + c_+- eps => [psi'/psi] = c_+ - c_-!
    def shoot(side):
        eps = 1e-4 * delta
        z0 = side * Zmax
        z1 = zs + side * eps
        M = 1500
        h = (z1 - z0) / M
        # RK4 for y = [psi, dpsi/dz]
        c0 = 0.5 * (B1L - B2L)
        c1 = 0.5 * (B1L + B2L)
        def rhs(z, y0, y1):
            thz = math.tanh(z / delta)
            sh2 = 1.0 - thz * thz
            F = c0 - c1 * thz
            Fpp = (2.0 * c1 / (delta * delta)) * sh2 * thz
            return y1, (k_val * k_val + Fpp / F) * y0
        y0, y1 = 1.0, -side * k_val
        z = z0
        for _ in range(M):
            k1a, k1b = rhs(z, y0, y1)
            k2a, k2b = rhs(z + 0.5*h, y0 + 0.5*h*k1a, y1 + 0.5*h*k1b)
            k3a, k3b = rhs(z + 0.5*h, y0 + 0.5*h*k2a, y1 + 0.5*h*k2b)
            k4a, k4b = rhs(z + h, y0 + h*k3a, y1 + h*k3b)
            y0 += (h/6.0)*(k1a + 2*k2a + 2*k3a + k4a)
            y1 += (h/6.0)*(k1b + 2*k2b + 2*k3b + k4b)
            z += h
            # Rescale to avoid overflow
            if abs(y0) > 1e6:
                y1 /= y0; y0 = 1.0
        return y1 / y0
    # Subtract singular part: a1*(ln|eps| + 1) cancels between +eps and -eps!
    return shoot(+1) - shoot(-1)

print("\n=== 3. Exact 1D Eigenproblem Delta' vs Analytic Eq. (3) (b=b_L18, th=82.87 deg, k*d=0.5) ===")
for al_deg in [15, 25, 35, 41.44, 50, 60, 70]:
    al_r = math.radians(al_deg)
    B1L = math.sin(al_r); B2L = b_l18 * math.sin(th_l18 - al_r)
    k = 0.5
    dp_ana = 4*(B1L**2 + B2L**2)/(k*(B1L+B2L)**2) - 2*k
    dp_num = exact_fd_delta_prime(b_l18, th_l18, al_r, k, delta=1.0)
    print(f"  alpha={al_deg:5.2f} deg: Delta'_ana*d = {dp_ana:6.3f}, Delta'_exact*d = {dp_num:6.3f}, ratio = {dp_num/dp_ana:.3f}")

# ============================================================
# 5. Global 3D phase map across (b, r, theta)
# ============================================================
print("\n=== 4. Global Phase Map: Near-Bisection Fraction & Max Divergence ===")
b_grid = [1.0, 1.25, 1.5, 2.0, 3.0, 4.0, 6.0]
r_grid = [0.05, 0.1, 0.2, 0.333, 0.5, 1.0, 2.0, 4.0]
th_grid = [30, 45, 60, 75, 90, 110, 130, 150, 170]

# Store compact summary
rows = []
near5 = {k: 0 for k in ["Sonnerup", "SD", "CS", "tear_thick", "tear_thin", "SD_dia"]}
tot = 0
for bv in b_grid:
    # Choose valid pressure-balanced beta1 = max(2.0, 1.25*(bv**2 - 1) + 0.5) so p2 > 0
    beta1_v = max(1.5, 1.2 * (bv ** 2 - 1.0) + 0.4)
    for rv in r_grid:
        for thd in th_grid:
            res, _ = eval_criteria_curves(bv, rv, math.radians(thd), beta1=beta1_v, Ti_Te=5.0, delta_di=0.8, uniform_T=False, mi_me=25.0)
            bis = res["bisect"]
            rec = {"b": bv, "r": rv, "theta": thd, "beta1": round(beta1_v, 2), "bisect": round(bis, 2)}
            for k in near5:
                v = res[k]
                rec[k] = round(v, 2) if not math.isnan(v) else None
                if not math.isnan(v) and abs(v - bis) < 5.0:
                    near5[k] += 1
            # Spread across physical rate/outflow/tearing criteria (SD, CS, tear_thick, tear_thin)
            vals = [res[k] for k in ["bisect", "SD", "CS", "tear_thick", "tear_thin"] if not math.isnan(res[k])]
            rec["spread_core"] = round(max(vals) - min(vals), 2)
            rec["max_dev_SD_CS"] = round(max(abs(res["SD"] - bis), abs(res["CS"] - bis)), 2)
            rows.append(rec)
            tot += 1

print(f"Total grid points: {tot} (with p2 > 0 enforced)")
for k, cnt in near5.items():
    print(f"  |alpha_{k:10s} - theta/2| < 5 deg: {cnt:3d}/{tot} ({100*cnt/tot:5.1f}%)")

# Print top 10 highest-divergence magnetopause-like equilibria (r < 1 when b > 1, since stronger B has lower n!)
mp_rows = [x for x in rows if x["b"] >= 1.5 and x["r"] <= 0.5 and 60 <= x["theta"] <= 150]
mp_rows.sort(key=lambda x: -x["max_dev_SD_CS"])
print("\n=== 5. Top 8 Magnetopause-like High-Divergence Equilibria (b>=1.5, r<=0.5, 60<=theta<=150) ===")
print(f"{'b':>4} {'r':>5} {'th':>4} {'b1':>5} | {'bis':>5} {'Son':>6} {'SD':>6} {'CS':>6} {'t_tk':>6} {'t_tn':>6} {'SDdia':>6} | {'|dSD-CS|':>8}")
for x in mp_rows[:8]:
    fmt = lambda v: f"{v:6.1f}" if v is not None else "   N/A"
    print(f"{x['b']:4.1f} {x['r']:5.2f} {x['theta']:4d} {x['beta1']:5.2f} | {x['bisect']:5.1f} {fmt(x['Sonnerup'])} {fmt(x['SD'])} {fmt(x['CS'])} {fmt(x['tear_thick'])} {fmt(x['tear_thin'])} {fmt(x['SD_dia'])} | {x['max_dev_SD_CS']:8.2f}")

# Print exact opposite-density case (b>=2, r>=2) where SD and CS pull in opposite direction!
opp_rows = [x for x in rows if x["b"] >= 2.0 and x["r"] >= 2.0 and 60 <= x["theta"] <= 150]
opp_rows.sort(key=lambda x: -x["max_dev_SD_CS"])
print("\n=== 6. Top 5 High-b, High-r Equilibria (b>=2, r>=2) ===")
for x in opp_rows[:5]:
    fmt = lambda v: f"{v:6.1f}" if v is not None else "   N/A"
    print(f"{x['b']:4.1f} {x['r']:5.2f} {x['theta']:4d} {x['beta1']:5.2f} | {x['bisect']:5.1f} {fmt(x['Sonnerup'])} {fmt(x['SD'])} {fmt(x['CS'])} {fmt(x['tear_thick'])} {fmt(x['tear_thin'])} {fmt(x['SD_dia'])} | {x['max_dev_SD_CS']:8.2f}")

# Save full phase map
with open(".tmp/pc002650/phase_map.json", "w") as f:
    json.dump({"near5_counts": near5, "total": tot, "rows": rows}, f, indent=2)
print("\nSaved .tmp/pc002650/phase_map.json")
