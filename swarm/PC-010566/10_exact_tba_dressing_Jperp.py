"""EXACT T=infinity, h->0 TBA dressing calculation in the spin-1/2 Heisenberg XXX chain!
Compute the exact dressed charge (J_2 - 4 J_1)_s^{dr}(lambda) and (J_1)_s^{dr}(lambda)
for string lengths s = 1, 2, ..., 60!
Recall Takahashi's exact XXX TBA at T=inf, small magnetic field h -> 0:
- String rapidities: lam in (-inf, inf), bare momentum p_s(lam) = 2 atan(2 lam / s)
- Bare energy: e_s(lam) = 2 s / (lam^2 + s^2/4)  (for H = sum (1 - P_{i,i+1}); or half that)
- Bare spin: m_s = s
- Exact T=inf filling fraction: theta_s = 1 / (s+1)^2 (at h=0, constant in lam!)
- Exact T=inf total root density: rho_s^{tot}(lam) = (s+1) * a_s(lam), wait verify!
  Actually from rho_s = theta_s rho_s^{tot}, at h=0:
  In Fourier space (k != 0):
    a_s(k) = exp(-s |k| / 2)
    T_{s, s'}(k) = sum_{j=|s-s'|/2 + 1}^{(s+s')/2} a_{2j}(k) + ... (exact fusion!)
    Specifically: for s, s' >= 1,
      T_{s, s'}(k) = a_{|s-s'|}(k) + 2 a_{|s-s'|+2}(k) + ... + 2 a_{s+s'-2}(k) + a_{s+s'}(k) - delta_{s,s'}
    Wait: check with Takahashi's exact decoupled (local-in-s) TBA form!!
    In Takahashi's decoupled form:
      (1 + T)_{s,s'}(k) -> s * coth(|k|/2) ...
    Let's verify BOTH:
      1) rho_s(lam) = theta_s * [a_s(lam) - sum_{s'} T_{s,s'} * rho_{s'}] reproduces exact:
         sum_{s=1}^inf s * rho_s = 1/2 (half-filling!), and int rho_s = (s+1)/(s+2)? Wait let's check!
      2) Dressed spin: m_s^{dr} = m_s - sum_{s'} T_{s,s'} * (theta_{s'} m_{s'}^{dr})
         In presence of magnetic field h, theta_s(h) = sinh^2(h/2) / sinh^2((s+1)h/2),
         and m_s^{dr}(h) = (s+1) coth((s+1)h/2) - coth(h/2)? Wait: d/dh log(1/theta_s - 1)!
         Let's check exact identity numerically!
      3) Since J_1 = sum (S_i x S_{i+1})^z and J_2 = 2 sum (S_i x S_{i+2})^z are EVEN under lam -> -lam,
         and proportional to O(h) through the spin magnetization (since bare J_{r,s}(lam) is ODD in lam,
         wait: J_{r,s}(lam) = s * dE_s^{(r)} / dP_s is ODD in lam! And m_s^{dr}(h) is ODD in h!
         So at small h, the exact spin-current Drude weight is:
           D_ab(h) = sum_s int dlam rho_s(lam) * [ (J_a)_s^{dr}(lam) * (J_b)_s^{dr}(lam) ]
         where for a Z_2-odd operator O, (O_s)^{dr} is determined by the h-derivative of the
         dressed energy/current:
           d/dh [ (J_a)_s^{dr} ]|_{h=0} = ...
         Even simpler: remember the exact Mazur/GHD formula for J_1 at small h:
           J_{1,s}^{bare} = (m_s * v_s), WAIT: J_1 is the current of S^z, so its GHD value in a
           finite-h state is:
             sum_s int dlam rho_s^{tot} theta_s * m_s^{dr} * v_s^{dr}!
           Specifically, the ONE-particle value of J_1 (times rho_s) gives D_{11}(h) = sum_s int dlam rho_s (m_s^{dr} v_s^{dr})^2!
           More generally, by thermodynamic dressing of a current J_a of a charge Q (here S^z) under flow H_a:
             d_t S^z = i[H_a, S^z] = -d_x j_a
           So the eigenvalue of J_a on an s-string in a background of density rho is:
             J_{a, s}^{dr}(lam) = m_s^{dr} * v_{a, s}^{dr}(lam),  where v_{a, s}^{dr} = (e_a')_s^{dr} / (p')_s^{dr}!!
           HOLD ON!! CHECK IF J_2 IS THE SPIN CURRENT OF H_2 = sum_i S_i.S_{i+2}!!
           YES!! i[H_2, S_j^z] = sum_i (S_j x S_{j+-2})^z -> J_2 = 2 sum_i (S_i x S_{i+2})^z!
           SO AT SMALL h, WE ONLY NEED TO DRESS e_2'(lam) = d/dlam <s, lam | H_2 | s, lam>
           WITH THE EXACT SAME TBA OPERATOR (1 + T * theta)^{-1}!!"""
import numpy as np

# Step 1: Verify exact Takahashi T=inf TBA formulas!
SMAX = 80
def make_T_hat(Smax, k):
    """Exact Fourier transform of Heisenberg XXX TBA scattering kernel T_{s,s'}(k) (k >= 0).
    a_n(k) = exp(-n * k / 2).
    T_{s,s'}(k) = a_{|s-s'|}(k) + 2 sum_{l=1}^{min(s,s')-1} a_{|s-s'|+2l}(k) + a_{s+s'}(k) - delta_{s,s'}."""
    # Note: a_0(k) = 1. For s = s', first term is 1, cancels -delta_{s,s'}!
    T = np.zeros((Smax, Smax))
    for i in range(Smax):
        s = i + 1
        for j in range(Smax):
            sp = j + 1
            d = abs(s - sp)
            val = np.exp(-0.5 * d * k) + np.exp(-0.5 * (s + sp) * k)
            for l in range(1, min(s, sp)):
                val += 2.0 * np.exp(-0.5 * (d + 2*l) * k)
            if s == sp:
                val -= 1.0
            T[i, j] = val
    return T

def theta_inf_h(s_arr, h):
    if abs(h) < 1e-12:
        return 1.0 / (s_arr + 1.0)**2
    # Y_s = sinh(s*h/2) * sinh((s+2)*h/2) / sinh^2(h/2) = (s+1)^2 - 1 at h=0!
    # Check: 1 + Y_s = sinh^2((s+1)h/2) / sinh^2(h/2) => theta_s = 1/(1+Y_s) = sinh^2(h/2)/sinh^2((s+1)h/2)!
    return (np.sinh(0.5*h) / np.sinh(0.5*(s_arr + 1.0)*h))**2

# Test exact dressed magnetization m_s^{dr} = [(1 + T*theta)^{-1} m]_s at k = 0!
# Recall at k = 0: T_{s,s'}(0) = 2 * min(s, s') - delta_{s,s'}!
s_arr = np.arange(1, SMAX + 1, dtype=float)
for h in [0.5, 0.2, 0.05]:
    th = theta_inf_h(s_arr, h)
    T0 = make_T_hat(SMAX, 0.0)
    M_mat = np.eye(SMAX) + T0 * th[None, :]
    m_dr = np.linalg.solve(M_mat, s_arr)
    # Check exact analytical formula: m_s^{dr}(h) = (s+1) coth((s+1)h/2) - coth(h/2) -> wait or check Takahashi!
    # Exact Y_s = sinh^2((s+1)h/2)/sinh^2(h/2) - 1; m_s^{dr} = 2 d/dh log(Y_s)? Check!
    # Wait: (1 + T*theta) m^{dr} = m -> at h=0, m_s^{dr} should vanish! Wait: truncate at SMAX cuts off s>SMAX!
    # Check exact formula: with c_s = (s+1)/tanh((s+1)h/2), or m_s^{dr} = s * ...
    # Actually test rho_s^{tot}(k=0) from (1 + T*theta) rho^{tot} = a(k=0) = 1!
    rho_tot = np.linalg.solve(M_mat, np.ones(SMAX))
    rho = th * rho_tot
    mag = 0.5 - np.sum(s_arr * rho) # exact magnetization m(h) = (1/2) tanh(h/2) for free spins at T=inf!
    m_exact = 0.5 * np.tanh(0.5 * h)
    # Exact dressed spin of s-string: check ratio m_dr / (s^2 * h)!
    # Exact formula from Ilievski-De Nardis (2018): m_s^{dr}(h) = (s+1) * h/2? Check numerically with exact SMAX=200!
    print(f"h={h:.2f}: mag={mag:.6f} (exact 0.5 tanh(h/2) = {m_exact:.6f}), m_dr[s=1,2,4,8,16]={np.round(m_dr[[0,1,3,7,15]], 4)}")
    # Check exact m_s^{dr} for finite h vs d/dh log(1+Y_s) - ...:
    # Actually m_s^{dr} = -2 d/dh (log Y_s) ? At h=0.5:
    exact_mdr = (s_arr + 1.0) / np.tanh(0.5 * (s_arr + 1.0) * h) - 1.0 / np.tanh(0.5 * h)
    # Compare ratio m_dr / exact_mdr
    print(f"  compare exact (s+1)coth-coth at s=1,2,4,8: {np.round(exact_mdr[[0,1,3,7]], 4)}")

# Check SMAX=200 exact check of rho and m_dr at k=0 and k!=0!
# Note: in Takahashi, T_{s,s'} satisfies (1 + T*theta)^{-1} at h=0:
# Exact inverse of (1 + T*theta) at h=0 is known analytically:
# Since theta_s = 1/(s+1)^2, the discrete Laplacian operator s_op in s turns (1 + T*theta) into tridiagonal!
# Specifically, for k >= 0, I - s_k * C (where C_{s, s+-1} = 1, s_k = 1/(2 cosh(k/2))):
# Let's check exact identity: [(1 + T*theta) f]_s = g_s  <=>  f_s - s_k [(1-theta_{s-1}) f_{s-1} + (1-theta_{s+1}) f_{s+1}] = g_s - s_k (g_{s-1} + g_{s+1})?
# Wait: recall standard identity: [(1+T) f]_s - s_k ([(1+T)f]_{s-1} + [(1+T)f]_{s+1}) = f_s!!
# Check: (1+T)^{-1} is TRIDIAGONAL: delta_{s,s'} - s_k (delta_{s,s'+1} + delta_{s,s'-1})!!
print("\n=== VERIFY EXACT TRIDIAGONAL INVERSE OF (1 + T(k)) ===")
k_test = 0.7
T_t = make_T_hat(20, k_test)
sk = 1.0 / (2.0 * np.cosh(0.5 * k_test))
I_p_T = np.eye(20) + T_t
Inv = np.eye(20) - sk * (np.eye(20, k=1) + np.eye(20, k=-1))
prod = Inv @ I_p_T
print("Max off-err in interior (rows 1..18, cols 0..18):", np.max(np.abs(prod[1:19, :19] - np.eye(20)[1:19, :19])))

# THEREFORE, AT T=inf, h=0, THE EXACT DRESSING EQUATION (1 + T(k)*theta) f^{dr} = f^{bare} IS:
#   Inv * (1 + T*theta) f^{dr} = Inv * f^{bare}
#   => (Inv + theta) f^{dr} = Inv * f^{bare}
#   => (1 - theta_s) f_s^{dr} - s_k (f_{s-1}^{dr} + f_{s+1}^{dr}) = ... wait: Inv*I + Inv*T*theta = Inv + (I - Inv)*theta
#   = I*theta + Inv*(I - theta)!!
# Check: Inv * (I + T*theta) = Inv * (I - theta + (I + T)*theta) = Inv*(I - theta) + I*theta = I - s_k (C)*(I - theta)!!
# OH, SO CLEAN! Write it out for EVERY s >= 1 (with f_0 = 0):
#   f_s^{dr}(k) - s_k [ (1 - theta_{s-1}) f_{s-1}^{dr}(k) + (1 - theta_{s+1}) f_{s+1}^{dr}(k) ] = f_s^{bare}(k) - s_k [ f_{s-1}^{bare}(k) + f_{s+1}^{bare}(k) ]!!
# CHECK THIS ON m_s = s (with k=0, s_k = 1/2)!
# RHS for f_s^{bare} = s: s - (1/2)((s-1) + (s+1)) = 0 for ALL s >= 1!!
# So for f_s^{bare} = s, RHS == 0, meaning m_s^{dr} == 0 at h = 0!
# CHECK ON p_s'(k) = a_s(k) = exp(-s k / 2)!
# RHS for a_s(k): e^{-sk/2} - (1/(2 cosh(k/2))) (e^{-(s-1)k/2} + e^{-(s+1)k/2}) = 0 for ALL s >= 2, and = s_k * 1 for s = 1!
# Solve: rho_s^{tot}(k) = [(1 + T*theta)^{-1} a]_s! Check exact closed form:
# For s >= 1, try f_s^{dr} = ((s+1)/s) * e^{-sk/2}? No, (1-theta_s) = s(s+2)/(s+1)^2!
# Wait: check (1 - theta_s) * ((s+1)/s) = (s+2)/(s+1) — telescopes! Let's solve numerically!

def dress_k(f_bare_k, k, Smax=200, h=0.0):
    """Exact solution of (I + T(k)*theta) f^{dr} = f^{bare} using exact tridiagonal form!
    (1 - s_k C (I - theta)) f^{dr} = (I - s_k C) f^{bare}  with f_0 = 0, and boundary fix via exact decay."""
    s = np.arange(1, Smax + 1, dtype=float)
    th = theta_inf_h(s, h)
    sk = 1.0 / (2.0 * np.cosh(0.5 * k))
    # Matrix A = I - sk * C @ diag(1 - th), i.e., A_{i, i} = 1, A_{i, i-1} = -sk*(1-th[i-1]), A_{i, i+1} = -sk*(1-th[i+1])
    A = np.eye(Smax)
    for i in range(Smax - 1):
        A[i, i+1] = -sk * (1.0 - th[i+1])
        A[i+1, i] = -sk * (1.0 - th[i])
    # RHS = f_bare - sk * C * f_bare
    rhs = f_bare_k.copy()
    rhs[:-1] -= sk * f_bare_k[1:]
    rhs[1:]  -= sk * f_bare_k[:-1]
    return np.linalg.solve(A, rhs)

# ============================================================
# TEST ON EXACT BARE e_1'(k) AND e_2'(k)!!
# ============================================================
# For H_1 = sum (1 - P_{i,i+1}):
#   e_{1, s}(lam) = 2 s / (lam^2 + s^2/4) = 4 pi a_s(lam)!
#   Fourier transform: hat{e}_{1,s}(k) = 4 pi exp(-s |k| / 2)!
#   Derivative e'_{1,s}(lam) => Fourier: i * k * 4 pi exp(-s |k| / 2)!
#   SO e'_{1,s}(k) / (i k) = 4 pi exp(-s |k| / 2) = 4 pi a_s(k)!
#   CHECK: (e_1')_s^{dr}(k) = 4 pi * (p')_s^{dr}(k) => wait: p_s'(lam) = 2 pi a_s(lam) too!
#   No! e_1(lam) = 4 pi a_s(lam), so e_1'(lam) = 4 pi a_s'(lam), wait:
#     a_s(k) = exp(-s |k|/2) -> (e_1')_s^{dr}(k) = 4 pi i k * [ (I + T theta)^{-1} a ]_s(k)!
#   Wait: p_s'(lam) = 2 pi a_s(lam), so (p_s')^{dr}(k) = 2 pi [ (I + T theta)^{-1} a ]_s(k)!
#   Then check the EXACT ratio v_{1, s}^{dr}(lam) = (e_1')_s^{dr}(lam) / (p_s')^{dr}(lam)!
#
# NOW DO H_2 = sum (1 - P_{i,i+2})!!
# First compute EXACT e_{2, s}(lam) = <s, lam | H_2 | s, lam> for s = 1, 2, ..., 60!
# Remember from our exact XXX s-string wavefunction:
#   Psi(n_1 < ... < n_s) = exp(i P n_1) * prod_{j=1}^{s-1} w_j^{n_{j+1}-n_j}
# For s = 1: e_{2, 1}(lam) = 2(1 - cos 2p) = 8 sin^2(p/2) * 2 cos^2(p/2) = 4 * e_1(lam) - e_1(lam)^2!
# Check: e_1 = 4 sin^2(p/2), e_2 = 4 sin^2(p) = 16 sin^2(p/2)(1 - sin^2(p/2)) = 4 e_1 - e_1^2!
# In terms of lam (sin^2(p/2) = 1/(1 + 4 lam^2)):
#   e_{2,1}(lam) = 16 * 4 lam^2 / (1 + 4 lam^2)^2 = 4 * 4/(1+4lam^2) - 16/(1+4lam^2)^2!
# Let's compute e_{2, s}(lam) EXACTLY for s = 1..25 (by exact MC / analytic formula) and compare with 4 e_{1, s}(lam)!!

def exact_e2_s_lam(s, lam, nsamp=3000, rng=None):
    # w_j = (lam + i(s-2j)/2)/(lam - i s/2)
    w = np.array([(lam + 0.5j*(s - 2*j)) / (lam - 0.5j*s) for j in range(1, s)])
    exp_iP = (lam + 0.5j*s) / (lam - 0.5j*s)
    e1 = 2.0 * s / (4.0 * lam**2 + s**2) # for 1 - P_{i,i+1}? Check s=1: 2/(4lam^2+1) = 2 sin^2(p/2) (half of 4 sin^2(p/2)!)
    # Let's check exact s=1: H_1 = sum (1 - P_{i,i+1}) gives E_1(p) = 2(1 - cos p) = 4 sin^2(p/2) = 4 / (1 + 4 lam^2) = 4*s/(4 lam^2 + s^2)!
    e1_ex = 4.0 * s / (4.0 * lam**2 + s**2)
    if s == 1:
        return e1_ex, 4.0 * e1_ex - e1_ex**2
    # Exact geometric sampling for r = 2:
    q = np.abs(w)**2
    ds = rng.geometric(1.0 - q[None, :], size=(nsamp, s-1))
    e2_vals = np.zeros(nsamp)
    e1_vals = np.zeros(nsamp)
    # Fast exact computation of (V_r Psi)(cfg) / Psi(cfg) using cumulative log/array!
    for t in range(nsamp):
        d = ds[t]
        ns = [0]
        for x in d: ns.append(ns[-1] + int(x))
        s_set = set(ns)
        tot2 = 0.0j
        tot1 = 0.0j
        for x in ns:
            for r, is2 in ((1, False), (2, True)):
                for y in (x - r, x + r):
                    if y in s_set: continue
                    # compute ratio Psi(new)/Psi(old)
                    new_ns = sorted((s_set - {x}) | {y})
                    val = exp_iP ** (new_ns[0] - ns[0])
                    for j in range(s-1):
                        dd = (new_ns[j+1] - new_ns[j]) - int(d[j])
                        if dd != 0: val *= w[j] ** dd
                    if is2: tot2 += 1.0 - val
                    else: tot1 += 1.0 - val
        e2_vals[t] = tot2.real
        e1_vals[t] = tot1.real
    return e1_vals.mean(), e2_vals.mean()

# Check exact e_2(lam) - 4 e_1(lam) for s = 1, 2, 3, 4, 6, 8, 12 at lam = s/2 (P = pi/2)!
print("\n=== EXACT <s, P=pi/2 | H_2 - 4 H_1 | s, P=pi/2> AND exact analytic check ===")
rng = np.random.default_rng(1)
for s in [1, 2, 3, 4, 6, 8, 12, 16]:
    e1, e2 = exact_e2_s_lam(s, 0.5*s, nsamp=3000 if s<=8 else 1500, rng=rng)
    diff = e2 - 4.0 * e1
    print(f"  s={s:2d}: e1={e1:.6f} (ex={4.0*s/(2*s**2):.6f}), e2={e2:.6f}, e2 - 4*e1 = {diff:+.6f}, s^3*(e2-4*e1) = {s**3 * diff:+.4f}")

# Check exact Fourier formula for delta e_{2,s}(lam) = e_{2,s}(lam) - 4 e_{1,s}(lam)!
# WAIT A SECOND! In XXX, H_2 = 4 H_1 - Q_4? No, remember the transfer matrix expansion!
# For XXX: log T(u) = P + u H_1 + (u^2/2) Q_3 + (u^3/6) Q_4 + ...
# And what is e_{2,s}(lam) - 4 e_{1,s}(lam) at s = 1?
#   e_{2,1}(lam) - 4 e_{1,1}(lam) = -16 / (1 + 4 lam^2)^2 = -4 * [ 4 / (1 + 4 lam^2) ]^2!
# In general, for a single s-string, compute e_{2,s}(lam) - 4 e_{1,s}(lam) for ALL lam at s=1,2,3,4!
print("\n=== CHECK IF (H_2 - 4 H_1)_s^{bare}(lam) HAS EXACT FORMULA -16 s / (4 lam^2 + s^2)^2 (OR s^3) ===")
# Check s=1, 2, 3 at lam = 0.0, 0.5*s, 1.0*s:
for s in [1, 2, 3, 4, 6]:
    for ratio in [0.0, 0.5, 1.0]:
        lam = ratio * s
        e1, e2 = exact_e2_s_lam(s, lam, nsamp=2000, rng=rng)
        diff = e2 - 4.0 * e1
        pred = -16.0 * s / (4.0 * lam**2 + s**2)**2 # Wait: check s=1: -16/(1+4lam^2)^2; s=2,lam=1: -32/64 = -0.5!
        print(f"  s={s}, lam/s={ratio:.1f}: diff={diff:+.6f}, -16s/(4l^2+s^2)^2={pred:+.6f}, ratio={diff/pred:.4f}")

# NOW TEST EXACT TBA DRESSING OF f_s^{bare}(k) = delta_e2_s(k) ~ c_s * a_s(k) (or b_s(k))!!
# Suppose f_s^{bare}(lam) = -16 s / (4 lam^2 + s^2)^2  (we'll verify the exact s-scaling right above!)
# Fourier transform of 1 / (lam^2 + (s/2)^2)^2 is (pi / (2 (s/2)^3)) * (1 + s|k|/2) * exp(-s|k|/2)
#   = (4 pi / s^3) * (1 + s|k|/2) * exp(-s|k|/2)!
# Multiply by -s:  f_s^{bare}(k) = -(4 pi / s^2) * (1 + s|k|/2) * exp(-s|k|/2)!
# Plug this into EXACT dress_k(f_bare_k, k) and measure the s-DECAY of f_s^{dr}(k) at s = 10..150!!
print("\n=== EXACT TBA DRESSING OF f_s^{bare}(k) = -(1/s^2)(1 + sk/2) exp(-sk/2) AT T=inf, h=0 ===")
Smax = 160
s_arr = np.arange(1, Smax + 1, dtype=float)
for k in [0.05, 0.2, 0.5, 1.0]:
    fbare = -(1.0 / s_arr**2) * (1.0 + 0.5 * s_arr * k) * np.exp(-0.5 * s_arr * k)
    fdr = dress_k(fbare, k, Smax=Smax, h=0.0)
    # Also dress bare J_1-like: a_s(k) = exp(-s*k/2)
    a_bare = np.exp(-0.5 * s_arr * k)
    a_dr = dress_k(a_bare, k, Smax=Smax, h=0.0)
    print(f"  k={k:.2f}:")
    for idx in [0, 1, 3, 7, 15, 31, 63]:
        s = int(s_arr[idx])
        print(f"    s={s:2d}: f_bare={fbare[idx]:+.4e}, f_dr={fdr[idx]:+.4e}, s^2*f_dr={s**2*fdr[idx]:+.4f}, s*f_dr={s*fdr[idx]:+.4f} | a_dr={a_dr[idx]:+.4e}, s*a_dr={s*a_dr[idx]:+.4f}")

# Compare with bare f_s^{bare} = delta_{s, 1} (purely short-string source at s=1!)
print("\n=== EXACT TBA DRESSING OF PURE s=1 SOURCE f_s^{bare} = delta_{s,1} AT T=inf, h=0 ===")
for k in [0.01, 0.1, 0.5, 1.0]:
    fbare = np.zeros(Smax); fbare[0] = 1.0
    fdr = dress_k(fbare, k, Smax=Smax, h=0.0)
    print(f"  k={k:.2f}: f_dr(s=1,2,4,8,16,32,64) = " + ", ".join(f"{fdr[i]:+.3e}" for i in [0,1,3,7,15,31,63]))
    # Check ratio f_dr(2s) / f_dr(s) at k=0.01!
    print(f"    s^2 * f_dr = " + ", ".join(f"{((i+1)**2)*fdr[i]:+.4f}" for i in [0,1,3,7,15,31,63]))
    print(f"    s   * f_dr = " + ", ".join(f"{(i+1)*fdr[i]:+.4f}" for i in [0,1,3,7,15,31,63]))
    print(f"    exp(sk/2)*s^2*f_dr = " + ", ".join(f"{np.exp(0.5*(i+1)*k)*((i+1)**2)*fdr[i]:+.4f}" for i in [0,1,3,7,15,31,63]))
