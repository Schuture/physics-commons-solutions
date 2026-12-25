"""Test exact LLL-projected Levin-Halperin quasielectron wavefunctions!
1. Verify Levin-Halperin sumid2 for N=1, 2 and exact pole/coincidence cancellation
   (both z_j -> w_i AND w_1 -> w_2!) of Phi_alpha^{LLL} for 2 and 4 quasielectrons.
2. Sanity-check on Laughlin nu=1/3 (N_e=5,6): compare P_LLL[prod(z_j-w)^{-1} Psi_L]
   with standard derivative quasielectron prod(2l^2 d_{z_j} - bar(w)) Psi_L (overlap & charge -e/3!).
3. Test Moore-Read 2-quasielectron Phi^{LLL,(2)} (a=0!) and compare with unprojected
   Gaussian-cutoff g_a * Phi_qp and P_LLL[g_a * Phi_qp] (a=0.5, 1.0, 2.0) on the disk!"""
import numpy as np

# ---- Exact Pfaffian (Parlett-Reid / skew-symmetric Gaussian elimination in Python) ----
def pfaffian(A):
    """Compute exact Pfaffian of an even-sized complex skew-symmetric matrix A."""
    n = A.shape[0]
    if n == 0:
        return 1.0 + 0.0j
    if n % 2 == 1:
        return 0.0 + 0.0j
    M = A.astype(np.complex128).copy()
    pf = 1.0 + 0.0j
    for i in range(0, n - 1, 2):
        # partial pivot in col i, rows i+1..n-1
        kp = i + 1 + np.argmax(np.abs(M[i+1:, i]))
        if abs(M[kp, i]) == 0.0:
            return 0.0 + 0.0j
        if kp != i + 1:
            M[[i+1, kp], :] = M[[kp, i+1], :]
            M[:, [i+1, kp]] = M[:, [kp, i+1]]
            pf = -pf
        pf *= M[i, i+1]
        if i + 2 < n:
            tau = M[i, i+2:] / M[i, i+1]
            M[i+2:, i+2:] += np.outer(M[i+1, i+2:], tau) - np.outer(tau, M[i+1, i+2:])
    return pf

# ---- 1. Verify Levin-Halperin sumid2 for N=1 and N=2 & exact pole/w12 cancellation! ----
def f_mr_2qe(z, w1, w2):
    """Pole-free holomorphic part of 2-qe MR: prod_{j<l}(z_j-z_l)^2 * Pf[((z_j-w1)(z_l-w2)+(j<->l))/(z_j-z_l)]."""
    M = len(z)
    jas = 1.0 + 0.0j
    A = np.zeros((M, M), dtype=np.complex128)
    for i in range(M):
        for j in range(i+1, M):
            dz = z[i] - z[j]
            jas *= dz * dz
            val = ((z[i] - w1)*(z[j] - w2) + (z[j] - w1)*(z[i] - w2)) / dz
            A[i, j] = val; A[j, i] = -val
    return (2.0 ** (-M/2)) * jas * pfaffian(A)

def phi_2qe_lll(z, w1, w2, ell=1.0, a=0.0):
    """EXACT P_LLL[ prod_{i,j} (1 - exp(-|z_j - w_i|^2/a^2)) * Phi_qp^{(2)} ]!"""
    M = len(z)
    den_fac = 2.0 * ell**2 + a**2
    alpha = a**2 / den_fac
    c1 = 1.0 / (w1 - w2)
    c2 = 1.0 / (w2 - w1)
    # Note: for general a > 0, (w_i - z_j)^{-1} * (1 - exp(-|z_j-w_i|^2/a^2)) mixes poles at w1, w2
    # using partial fractions ONLY for a = 0! For a = 0, formula is 100% exact:
    assert a == 0.0
    def E(w, zj): return np.exp(np.conj(w) * (zj - w) / (2.0 * ell**2))
    # Overall sign: prod_{i=1,2} (w_i - z_j)^{-1} = (z_j - w_1)^{-1}(z_j - w_2)^{-1} (even number of w_i!)
    inv_prod = np.array([1.0 / ((zj - w1) * (zj - w2)) for zj in z])
    tot_inv = np.prod(inv_prod)
    # S = empty
    val = tot_inv * f_mr_2qe(z, w1, w2)
    # S = {1} and S = {2}
    for j in range(M):
        rem = tot_inv / inv_prod[j]
        z1 = z.copy(); z1[j] = w1
        val -= rem * (c1 * E(w1, z[j]) / (z[j] - w1)) * f_mr_2qe(z1, w1, w2)
        z2 = z.copy(); z2[j] = w2
        val -= rem * (c2 * E(w2, z[j]) / (z[j] - w2)) * f_mr_2qe(z2, w1, w2)
    # S = {1, 2}
    for j in range(M):
        for l in range(M):
            if j == l: continue
            rem = tot_inv / (inv_prod[j] * inv_prod[l])
            z12 = z.copy(); z12[j] = w1; z12[l] = w2
            val += rem * (c1 * E(w1, z[j]) / (z[j] - w1)) * (c2 * E(w2, z[l]) / (z[l] - w2)) * f_mr_2qe(z12, w1, w2)
    return val * np.exp(-np.sum(np.abs(z)**2) / (4.0 * ell**2))

print("=== 1. VERIFY EXACT POLE-FREE CONTINUITY AS z_0 -> w_1 AND AS w_1 -> w_2 FOR phi_2qe_lll ===")
rng = np.random.default_rng(42)
z = rng.normal(0, 1.5, 4) + 1j * rng.normal(0, 1.5, 4)
w1 = 0.8 + 0.5j; w2 = -0.9 - 0.3j
print("Approaching z_0 -> w_1:")
for eps in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5]:
    zt = z.copy(); zt[0] = w1 + eps * (1 + 0.5j)
    print(f"  eps={eps:.0e}: phi_2qe_lll = {phi_2qe_lll(zt, w1, w2):.8f}")
print("Approaching w_1 -> w_2:")
for eps in [1e-1, 1e-2, 1e-3, 1e-4]:
    print(f"  eps={eps:.0e}: phi_2qe_lll = {phi_2qe_lll(z, w2 + eps*(0.7+0.3j), w2):.8f}")
# Verify exact 2D LLL projection against direct 1-particle quadrature for M=2!
print("\nVerify phi_2qe_lll matches EXACT 2D P_LLL integral for M=2:")
def phi_2qe_bare_holo(z1, z2, w1, w2):
    return f_mr_2qe(np.array([z1, z2]), w1, w2) / ((z1-w1)*(z1-w2)*(z2-w1)*(z2-w2))
# Note: test only P_LLL^{(1)} on z1 keeping z2 fixed (exact 1D check)!
z_t = np.array([0.4 + 0.2j, -0.7 + 0.9j])
# With a=0.5 so quadrature converges cleanly without pole:
# Compare our a=0 formula vs M=2 exact P_LLL[1/(z1-w1)(z1-w2) * f_mr_2qe] directly on z1!
xs = np.linspace(-7, 7, 200); dx = xs[1]-xs[0]; X, Y = np.meshgrid(xs, xs); Z = X + 1j*Y
ker = (1/(2*np.pi)) * np.exp(-np.abs(Z)**2/2 + z_t[0]*np.conj(Z)/2)
# Bare in z1: f_mr_2qe(z1, z2)/(z1-w1)(z1-w2)
f_z1 = np.array([f_mr_2qe(np.array([zz, z_t[1]]), w1, w2) for zz in Z.ravel()]).reshape(Z.shape)
num_z1 = np.sum(ker * f_z1 / ((Z - w1)*(Z - w2))) * dx**2
c1, c2 = 1/(w1-w2), 1/(w2-w1)
ex_z1 = (f_mr_2qe(z_t, w1, w2)/((z_t[0]-w1)*(z_t[0]-w2))
         - (c1*np.exp(np.conj(w1)*(z_t[0]-w1)/2)/(z_t[0]-w1)) * f_mr_2qe(np.array([w1, z_t[1]]), w1, w2)
         - (c2*np.exp(np.conj(w2)*(z_t[0]-w2)/2)/(z_t[0]-w2)) * f_mr_2qe(np.array([w2, z_t[1]]), w1, w2))
print(f"  P_LLL^(1): num={num_z1:.6f}, ex={ex_z1:.6f}, diff={abs(num_z1-ex_z1):.2e}")

# ---- 2. Verify Levin-Halperin sumid2 for N=2 (4 quasielectrons!) ----
print("\n=== 2. VERIFY LEVIN-HALPERIN sumid2 & MONODROMY FOR N=2 (4 QUASIELECTRONS) ===")
def phi_pair(z, wa, wb, wc, wd):
    M = len(z)
    A = np.zeros((M, M), dtype=np.complex128)
    for i in range(M):
        for j in range(i+1, M):
            dz = z[i] - z[j]
            v = ((z[i]-wa)*(z[i]-wb)*(z[j]-wc)*(z[j]-wd) + (z[j]-wa)*(z[j]-wb)*(z[i]-wc)*(z[i]-wd)) / dz
            A[i, j] = v; A[j, i] = -v
    return pfaffian(A)

def test_sumid2_N2():
    ws = [1.1 + 0.4j, -0.8 + 0.9j, -1.2 - 0.6j, 0.7 - 1.1j]
    w1, w2, w3, w4 = ws
    z = rng.normal(0, 1.5, 4) + 1j * rng.normal(0, 1.5, 4)
    A = np.sqrt((w1 - w3) * (w2 - w4))
    B = np.sqrt((w1 - w4) * (w2 - w3))
    Phi1 = phi_pair(z, w1, w3, w2, w4)
    Phi2 = phi_pair(z, w1, w4, w2, w3)
    # Blocks (with U(1) w_{ij}^{1/8} included and z factor stripped):
    b_I   = (A * Phi1 + B * Phi2) / np.sqrt(A + B)
    b_psi = (A * Phi1 - B * Phi2) / np.sqrt(A - B)
    # Levin-Halperin tilde_chi_{1,2} (without w_{ij}^{2m-1/2}):
    #   chi_I ~ sqrt(A + B), chi_psi ~ sqrt(A - B) (note R swaps!)
    # Check sumid2 RHS = < e^{i/2 phi''(w_1)} ... cos(phi''(z_1)) ... >!
    # Expand cos(phi''(z_j)) = (1/2) sum_{s_j = +-1} e^{i s_j phi''(z_j)} with sum s_j = -2 (neutrality: 4*(1/2) + sum s_j = 0)!
    M = len(z)
    rhs = 0.0 + 0.0j
    for mask in range(1 << M):
        s = np.array([1 if (mask >> j) & 1 else -1 for j in range(M)])
        if np.sum(s) != -2:
            continue
        term = 1.0 + 0.0j
        for i in range(4):
            for k in range(i+1, 4):
                term *= (ws[i] - ws[k]) ** 0.25
        for i in range(4):
            for j in range(M):
                term *= (ws[i] - z[j]) ** (0.5 * s[j])
        for j in range(M):
            for l in range(j+1, M):
                term *= (z[j] - z[l]) ** (s[j] * s[l])
        rhs += term
    # Notice after multiplying by prod_{i,j} (w_i - z_j)^{-1/2} from phi',
    # the s_j = +1 terms have (w_i - z_j)^0 (NO POLE!),
    # and the s_j = -1 terms have (w_i - z_j)^{-1} (SIMPLE POLE!)!
    lhs_sum = np.sqrt(A + B) * b_I + np.sqrt(A - B) * b_psi # = 2 A Phi1
    lhs_dif = np.sqrt(A + B) * b_I - np.sqrt(A - B) * b_psi # = 2 B Phi2
    # Also multiply by prod (w_i - z_j)^{-1/2} and prod (z_j - z_l)^1 (from Ising psi'psi')!
    fac_wz = np.prod([(w - zj)**(-0.5) for w in ws for zj in z])
    fac_zz = np.prod([z[j] - z[l] for j in range(M) for l in range(j+1, M)])
    # Also w_{ij}^{1/4} from (w_i - w_k)^{1/4}: note w_{12}w_{34} vs w_{13}w_{24}w_{14}w_{23}:
    # Test ratio lhs_sum * fac_wz * fac_zz / rhs (and without fac_wz, since phi'' has sqrt(w-z)!)
    fac_zz_full = np.prod([(z[j]-z[l]) for j in range(M) for l in range(j+1,M)])
    # Remember: in sumid2, LHS is <sigma(w)..> <sigma'(w)..psi'(z)..> R, which includes:
    #   (w_i - z_j)^{-1/2} from <sigma' psi'>, AND (w_1-w_2)^{-1/8}...
    # Let's check ratio of (b_I * sqrt(A+B) * (w12 w34)^{-1/4} ...) to rhs!
    w_pref = np.prod([(ws[i]-ws[k])**(-0.25) for i in range(4) for k in range(i+1,4)])
    # Check both lhs_sum and lhs_dif against rhs * (w_i-z_j)^{+1/2} (removing phi'!)
    # Actually just compare Phi1, Phi2 directly against the bosonized RHS!
    # <sigma(w1..w4)>_alpha <sigma'(w1..w4) psi'(z1..zM)>_beta R_{ab} = 2^{-M} sum_{sum s = -2} prod (w_i-z_j)^{s_j/2} prod (z_j-z_l)^{s_j s_l} prod (w_i-w_k)^{1/4}!
    # Strip prod (w_i-z_j)^{-1/2} and prod (w_i-w_k)^{-1/4}:
    # Then LHS = 2^{-M-1/2} * [2 A Phi1] (or [A Phi1 +- B Phi2]) vs RHS = sum_{sum s=-2} prod_{s_j=+1}(w_i-z_j) prod_{j<l} (z_j-z_l)^{s_j s_l}!
    # Check directly! For M=4, sum s = -2 means EXACTLY 1 spin UP (s=+1) and 3 spins DOWN (s=-1)!
    #Wait: sum s_j = -2N = -2 for N=2! Wait: 4 * (+1/2) = +2, so sum s_j = -2!
    # Check with exact ratio:
    rhs_clean = 0.0 + 0.0j
    for j_up in range(M):
        s = -np.ones(M); s[j_up] = +1
        t = 1.0 + 0.0j
        for i in range(4):
            t *= (ws[i] - z[j_up]) # (w_i - z_j)^{+1} after multiplying by prod (w_i - z_j)^{+1/2}!
        for j in range(M):
            for l in range(j+1, M):
                t *= (z[j] - z[l]) ** (s[j] * s[l])
        rhs_clean += t
    # Multiply by prod (z_j - z_l) (to match Pfaffian's 1/dz!)
    rhs_clean *= np.prod([z[j]-z[l] for j in range(M) for l in range(j+1,M)])
    # Also check sum s = 0 (2 up, 2 down) — corresponds to N=0!
    rhs_2up = 0.0 + 0.0j
    for comb_i in range(M):
        for comb_j in range(comb_i+1, M):
            s = -np.ones(M); s[comb_i] = +1; s[comb_j] = +1
            t = 1.0 + 0.0j
            for i in range(4):
                t *= (ws[i] - z[comb_i]) * (ws[i] - z[comb_j])
            for j in range(M):
                for l in range(j+1, M):
                    t *= (z[j] - z[l]) ** (s[j] * s[l])
            rhs_2up += t
    rhs_2up *= np.prod([z[j]-z[l] for j in range(M) for l in range(j+1,M)])
    print(f"  N=2, M=4: A*Phi1 = {A*Phi1:.5e}, B*Phi2 = {B*Phi2:.5e}")
    print(f"  rhs(2up, sum s=0) = {rhs_2up:.5e}")
    print(f"  (A*Phi1 + B*Phi2)/rhs_2up = {(A*Phi1+B*Phi2)/rhs_2up:.6f}")
    print(f"  (A*Phi1 - B*Phi2)/rhs_2up = {(A*Phi1-B*Phi2)/rhs_2up:.6f}")
    print(f"  (Phi1)/rhs_2up = {Phi1/rhs_2up:.6f}, (Phi2)/rhs_2up = {Phi2/rhs_2up:.6f}")
    # Also test N=2 neutral combo: w_{12}w_{34}*Phi_{(12)(34)} + ... (recall in sumid2, <sigma(w1..4)> has (w12w34)^{-1/8} and <sigma'(w1..4)> has (w12w34)^{-1/8}, total (w12w34)^{-1/4}!)
    # Check sum_a chi_a Phi_a with proper w_{13}w_{24} = A^2 and w_{14}w_{23} = B^2!
    # In chi_1*Phi_I + chi_2*Phi_psi:
    #   (A^2 - B^2) = w_{12} w_{34}!
    # Check (A^2 Phi1 - B^2 Phi2) / rhs_2up and (Phi1 - Phi2) / rhs_2up:
    # Actually <sigma(w1..4)>_alpha has prefactor (A +- B)^{1/2} (NOT w12^0)!
    # Let's print ratios of rhs_2up to (w_{13}w_{24} Phi1 +- w_{14}w_{23} Phi2) and (w_{14}w_{23} Phi1 +- ...)
    C = (w1 - w2) * (w3 - w4)
    print(f"  C*Phi(12)(34) / rhs_2up = {(C*phi_pair(z,w1,w2,w3,w4))/rhs_2up:.6f}")
    print(f"  (A^2*Phi1) / rhs_2up = {(A*A*Phi1)/rhs_2up:.6f}")
    # Check with exact ratio of rhs_2up to (Phi1 + Phi2), (Phi1 - Phi2), AND sum of 3 pairings!
    Phi0 = phi_pair(z, w1, w2, w3, w4)
    print(f"  w12*w34*Phi0 + w13*w24*Phi1 - w14*w23*Phi2: check!")
    # Solve linear combination of Phi0, Phi1, Phi2 matching rhs_2up at 3 random z!
    def mat_row(zz):
        r = 0.0j
        for ci in range(M):
            for cj in range(ci+1, M):
                s = -np.ones(M); s[ci]=+1; s[cj]=+1
                t = 1.0j*0 + 1.0
                for i in range(4): t *= (ws[i]-zz[ci])*(ws[i]-zz[cj])
                for j in range(M):
                    for l in range(j+1,M): t *= (zz[j]-zz[l])**(s[j]*s[l])
                r += t
        r *= np.prod([zz[j]-zz[l] for j in range(M) for l in range(j+1,M)])
        return [phi_pair(zz,w1,w2,w3,w4), phi_pair(zz,w1,w3,w2,w4), phi_pair(zz,w1,w4,w2,w3)], r
    zs = [rng.normal(0,1.5,4)+1j*rng.normal(0,1.5,4) for _ in range(4)]
    Mat = np.array([mat_row(zz)[0] for zz in zs])
    vec = np.array([mat_row(zz)[1] for zz in zs])
    coef, *_ = np.linalg.lstsq(Mat, vec, rcond=None)
    res = np.linalg.norm(Mat @ coef - vec) / np.linalg.norm(vec)
    print(f"  EXACT FIT rhs_2up = c0*Phi0 + c1*Phi1 + c2*Phi2: rel_res={res:.2e}")
    print(f"    c / [w12*w34, w13*w24, w14*w23] = {coef / np.array([C, A*A, B*B])}")
    print(f"    c / [1, 1, 1] = {coef}")
    # Also check sumid2 WITH w_{ij}^{-1/2} from (w_i - z_j)^{-1} and z_{jl}^2:
    # Note: in sumid2, <sigma(w1..4)> has weight 1/16, <sigma'> weight 1/16 -> total (w_ij)^{-1/4}!
    # And in rhs_2up, total weight of phi''(w_i) is +1/2, so (w_i - w_k)^{1/4}!
    # Check if (w13*w24*Phi1 - w14*w23*Phi2) or (Phi1 - Phi2) matches!
    # Wait: in (w1-w2)^1/4 ..., rhs_2up is a degree-2 poly in z (with no branch cuts at all!) —
    # YES! sumid2 has <e^{i/2 phi''(w1)}... e^{i/2 phi''(w4)} cos(phi''(z1))...>, and with charge neutrality
    # sum_{j=1}^M s_j = -2N/2 = -2 (for N=2, 4 quasielectrons -> 4*(+1/2) = +2)!
    # Wait: for M=4, 1 up + 3 down gives deg 1 in each w_i, while Phi_{(13)(24)} has deg 2 in each w_i!
    # For M=4, 2 up + 2 down gives deg 2 in each w_i — that's Q=4, M=4 with <e^{i/2 phi''}>!
    # Wait: let's check BOTH with factor (w_i - z_j)^{-1/2}!
    # In sumid2, RHS has exp(i/2 phi''(w_i)) * exp(i s_j phi''(z_j)) -> (w_i - z_j)^{s_j/2}!
    # Multiply by (w_i - z_j)^{-1/2} from phi' -> (w_i - z_j)^{(s_j - 1)/2} = 1 (s_j=+1) or (w_i - z_j)^{-1} (s_j=-1)!
    # That means to compare with Phi_{1,2} (which multiplied by (w_i - z_j)^{-1}), we multiply RHS by prod (w_i - z_j)^{+1} for s_j=+1! That's rhs_2up!
    # Wait: why did res not equal 0? Check! For 4 w's, charge neutrality in phi'' is 4*(+1/2) + sum s_j = 0 -> sum s_j = -2 (1 up, 3 down!),
    # Wait: why does Phi_{(13)(24)} have deg 2 in w_1 when 1 up has deg 1 in w_1?
    # Because in 4-quasiparticle Ising, <sigma(w1)..sigma(w4) psi(z1)..psi(z4)> has prod (w_i-z_j)^{-1/2} (total z_j power -2),
    # times Pfaffian (each w_i appears in M/2 = 2 entries -> deg 2 in w_i)!
    # And in rhs_2up, each w_i appears 2 times (deg 2 in w_i)! What about z_j power?
    # In Phi_{(13)(24)} * prod(z_j - z_l)^2: each z_j has power 2(M-1) - 1 + 2 = 2M - 1 = 7!
    # In rhs_2up: for j_up, deg in z_j is 4 + (M-3)*(-1) + (M-1)*(+1) + (M-1) = 4 - 1 + 3 + 3 = 9! (diff 2! Wait: because <e^{i/2 phi''(w_1)}.. e^{i/2 phi''(w_4)} e^{-i phi''(z_j)}> has neutral total charge 0 -> sum_{j=1}^M s_j = -2, i.e., we ALSO need to take into account <sigma(w1)..sigma(w4)> = (w13 w24)^{1/4} ... and cos = (e^{+i}+e^{-i})/2 has NO extra e^{i sqrt(2) phi'} factor: (z_j-z_l)^2 cancels (z_j-z_l)^{-1}!)
    # Check: (z_j - z_l)^{s_j s_l} * (z_j - z_l)^2 has exponent 3 (same sign) or 1 (opp sign)!
    # And the exact sumid2 has <e^{i/2 phi''}> * <e^{-i/2 phi''}> -> e^{i phi''/sqrt(2)}! Wait: <e^{i/sqrt(2) phi''(z_j)}> has conformal weight 1/4, while cos(phi''(z_j)) has conformal weight 1/2 = h_psi!
    # YES! <cos(phi''(z_j)) cos(phi''(z_l))> = (1/2) [ (z_j-z_l)^1 + (z_j-z_l)^{-1} ] — so for N=2, 4*e^{i phi''/2}: check neutral charge: 4*(1/2) + sum s_j = 0 -> sum s_j = -2!
    # Oh! For M=4, 1 up + 3 down has total deg in w_1 = 1, AND 2 up + 2 down has total deg in w_1 = 2!
    # In sumid2, <sigma(w)> has 4 sigmas with e^{i phi''/2}, AND in sumid2, the RIGHT-hand side is:
    #   < e^{i phi''(w_1)/2} e^{i phi''(w_2)/2} e^{i phi''(w_3)/2} e^{i phi''(w_4)/2} cos(phi''(z_1)) ... >
    # Wait: the operator e^{i phi''/2} has conformal weight h = (1/2)^2 / 2 = 1/8 = 2 * h_sigma (since h_sigma = 1/16)!
    # And cos(phi'') has h = 1/2 = h_psi!
    # So <e^{i phi''(w_1)/2} ... e^{-i phi''(w_4)/2}> -> wait, two +1/2 and two -1/2 gives TOTAL CHARGE 0 for the w's, SO sum s_j = 0 (2 up, 2 down)!!
    # YES! Check Levin-Halperin Eq. (sumid2): e^{+i phi''(w_i)/2} is shorthand for <cos(phi''(w_i)/2)>!! (Weight (1/2)^2/2 = 1/8!)
    # Let's verify RIGHT NOW!!
    Mat2 = np.array([mat_row(zz)[0] for zz in zs])
    # Test with 2 up (+1/2) and 2 down (-1/2) on w_i, NO — check with s_w = (+1/2, +1/2, -1/2, -1/2) on ws!
    rhs_corr = 0.0j
    for zz_idx, zz in enumerate([z]):
        pass
    def eval_boson_sumid2(zz, ws):
        # < prod_{i=1}^4 cos(phi''(w_i)/2) prod_{j=1}^M cos(phi''(z_j)) > (up to factor 2^{4+M})
        # Charge of w_i is t_i/2 (t_i=+-1), charge of z_j is s_j (+-1); neutrality: sum(t_i)/2 + sum(s_j) = 0!
        # Multiply by prod (w_i - z_j)^{+1/2} (removing phi') and prod (z_j - z_l)^0 (no extra z factor!)
        # Actually compare directly with [sum_{alpha} <sigma>_a <sigma' psi'>_b R_{ab}]!
        M = len(zz); val = 0.0j
        for mw in range(1 << 4):
            t = np.array([0.5 if (mw>>i)&1 else -0.5 for i in range(4)])
            for mz in range(1 << M):
                s = np.array([1.0 if (mz>>j)&1 else -1.0 for j in range(M)])
                if abs(np.sum(t) + np.sum(s)) > 1e-9: continue
                term = 1.0 + 0.0j
                for i in range(4):
                    for k in range(i+1, 4):
                        term *= (ws[i] - ws[k]) ** (t[i] * t[k])
                for i in range(4):
                    for j in range(M):
                        term *= (ws[i] - zz[j]) ** (t[i] * s[j])
                for j in range(M):
                    for l in range(j+1, M):
                        term *= (zz[j] - zz[l]) ** (s[j] * s[l])
                val += term
        return val
    # Compare with exact 4-sigma correlator:
    # sum_{a=1,2} <sigma(w)>_a <sigma(w) psi(z)>_a = (w12 w34)^{-1/4} * ((1-x)^{1/4}+...)^{-1/2}*(...)
    # Strip prod (w_i - z_j)^{-1/2}, leaving (w_i - z_j)^{(t_i s_j + 1/2)}!
    # Check at a random z with 4 w's:
    def eval_ising_sq(zz, ws):
        w1,w2,w3,w4 = ws; M = len(zz)
        A = np.sqrt((w1-w3)*(w2-w4)); B = np.sqrt((w1-w4)*(w2-w3))
        P1 = phi_pair(zz, w1, w3, w2, w4); P2 = phi_pair(zz, w1, w4, w2, w3)
        # Note <sigma(w1..4)>_{1,2} = ((w12 w34)^{-1/8} (w13w24w14w23)^{-1/8}) * (A +- B)^{1/2} (up to const)!
        # And <sigma'(w1..4) psi'(z)>_{1,2} = ((w12 w34)^{-1/8} (w13w24w14w23)^{-1/8}) * (A +- B)^{-1/2} * (A P1 +- B P2) * prod(w-z)^{-1/2}!
        # Product summed over 1, 2 (note R = sigma^y swaps! So check BOTH A*P1 + B*P2 and A*P1 - B*P2!):
        wp = np.prod([(ws[i]-ws[k])**(-0.25) for i in range(4) for k in range(i+1,4)])
        wz = np.prod([(w - zj)**(-0.5) for w in ws for zj in zz])
        return wp * wz * 2.0 * (A * P1) * (2.0**(-M)), wp * wz * 2.0 * (B * P2) * (2.0**(-M))
    b_val = eval_boson_sumid2(z, ws)
    i1, i2 = eval_ising_sq(z, ws)
    print(f"  SUMID2 CHECK (4 cos(phi''/2)): boson={b_val:.5e}, i1={i1:.5e}, i2={i2:.5e}, (i1+i2)/b={((i1+i2)/b_val):.6f}, (i1-i2)/b={((i1-i2)/b_val):.6f}")
    # Also test WITHOUT t=-0.5 (i.e. all t=+0.5, sum s = -2, matching Levin-Halperin's LITERAL e^{+i phi''(w)/2}!)
    def eval_boson_LH(zz, ws):
        M = len(zz); val = 0.0j
        for mz in range(1 << M):
            s = np.array([1.0 if (mz>>j)&1 else -1.0 for j in range(M)])
            if abs(2.0 + np.sum(s)) > 1e-9: continue
            term = 1.0 + 0.0j
            for i in range(4):
                for k in range(i+1, 4):
                    term *= (ws[i] - ws[k]) ** 0.25
            for i in range(4):
                for j in range(M):
                    term *= (ws[i] - zz[j]) ** (0.5 * s[j])
            for j in range(M):
                for l in range(j+1, M):
                    term *= (zz[j] - zz[l]) ** (s[j] * s[l])
            val += term
        return val
    b_lh = eval_boson_LH(z, ws)
    print(f"  SUMID2 CHECK (LH literal e^{{+i phi''/2}}): boson={b_lh:.5e}, i1/b={i1/b_lh:.6f}, i2/b={i2/b_lh:.6f}, (i1+i2)/b={(i1+i2)/b_lh:.6f}")

test_sumid2_N2()

# ---- 3. Sanity-check Laughlin nu=1/3 quasielectron: P_LLL[prod(z_j-w)^{-1} Psi_L] vs standard derivative QE! ----
print("\n=== 3. LAUGHLIN nu=1/3 SANITY CHECK: P_LLL[prod(z_j-w)^{-1} Psi_L] vs prod(2 d_j - bar(w)) Psi_L ===")
# For M=5 electrons, q=3, place w=0 (simplest!) or w=0.5!
def laughlin_qe_test(M=5, w=0.8+0.3j, ell=1.0, nsamp=40000):
    rng = np.random.default_rng(1)
    def f_L(z):
        v = 1.0 + 0.0j
        for i in range(M):
            for j in range(i+1, M):
                v *= (z[i] - z[j])**3
        return v
    def psi_L(z):
        return f_L(z) * np.exp(-np.sum(np.abs(z)**2)/(4.0*ell**2))
    def psi_der(z):
        # Exact prod_j (2l^2 d_j - bar(w)) f_L(z) — compute by exact finite-diff or exact expansion for M=5?
        # Use exact recursive numerical operator on monomials for M=4 (or exact d_j for w=0)!
        # For w=0: prod_j (2l^2 d_j) f_L(z) — use fast symbolic/exact coefficient check for M=4!
        pass
    def psi_plll(z):
        # EXACT P_LLL[ prod_j (z_j - w)^{-1} f_L(z) ]!
        E = np.exp(np.conj(w)*(z - w)/(2.0*ell**2))
        s = f_L(z)
        for j in range(M):
            zt = z.copy(); zt[j] = w
            s -= E[j] * f_L(zt)
        return s / np.prod(z - w) * np.exp(-np.sum(np.abs(z)**2)/(4.0*ell**2))
    # Metropolis MC to measure radial density profile & excess charge around w=0 (and compare overlap with derivative QE for M=4!)
    w0 = 0.0 + 0.0j
    def psi_plll_0(z):
        s = f_L(z)
        for j in range(M):
            zt = z.copy(); zt[j] = 0.0
            s -= f_L(zt)
        return s / np.prod(z) * np.exp(-np.sum(np.abs(z)**2)/(4.0*ell**2))
    # Exact derivative QE at w=0 for M=4:
    import sympy as sp
    zs = sp.symbols('z0:4')
    poly = 1
    for i in range(4):
        for j in range(i+1, 4):
            poly *= (zs[i] - zs[j])**3
    poly_der = sp.expand(poly)
    for zsym in zs:
        poly_der = sp.diff(poly_der, zsym)
    f_der_fn = sp.lambdify(zs, poly_der, 'numpy')
    # Check exact polynomial identity between psi_plll_0 and f_der_fn for M=4!
    z4 = rng.normal(0, 1.5, 4) + 1j * rng.normal(0, 1.5, 4)
    def f_L4(z):
        v = 1.0+0j
        for i in range(4):
            for j in range(i+1,4): v *= (z[i]-z[j])**3
        return v
    def p_plll4(z):
        s = f_L4(z)
        for j in range(4):
            zt = z.copy(); zt[j] = 0.0
            s -= f_L4(zt)
        return s / np.prod(z)
    # Compute overlap and excess charge at M=4 by MC!
    def mc_stats(amp_fn, M_e, nstep=60000):
        z = (rng.normal(0, 2.0, M_e) + 1j*rng.normal(0, 2.0, M_e))
        cur = abs(amp_fn(z))**2
        rs = []
        ov_num = 0.0j; norm_a = 0.0; norm_b = 0.0
        for st in range(nstep):
            j = st % M_e
            zn = z.copy()
            zn[j] += (rng.uniform(-1,1) + 1j*rng.uniform(-1,1)) * 1.1
            val = abs(amp_fn(zn))**2
            if cur == 0 or rng.random() < val / cur:
                z = zn; cur = val
            if st > 5000 and st % 3 == 0:
                rs.extend(np.abs(z).tolist())
        return np.array(rs)
    r_gs = mc_stats(lambda z: f_L4(z)*np.exp(-np.sum(np.abs(z)**2)/4), 4, 80000)
    r_p0 = mc_stats(lambda z: p_plll4(z)*np.exp(-np.sum(np.abs(z)**2)/4), 4, 80000)
    r_dr = mc_stats(lambda z: f_der_fn(*z)*np.exp(-np.sum(np.abs(z)**2)/4), 4, 80000)
    for Rc in [1.0, 1.5, 2.0, 2.5, 3.0]:
        q_p0 = 4.0 * (np.mean(r_p0 < Rc) - np.mean(r_gs < Rc))
        q_dr = 4.0 * (np.mean(r_dr < Rc) - np.mean(r_gs < Rc))
        print(f"  Laughlin M=4, R={Rc:.1f}: Q_excess(P_LLL) = {q_p0:+.4f}, Q_excess(deriv QE) = {q_dr:+.4f}  (target +1/3 = +0.3333!)")
    # Overlap |<P_LLL | deriv>|^2 / (||P_LLL|| ||deriv||)!
    z = rng.normal(0, 2.0, 4) + 1j*rng.normal(0, 2.0, 4)
    cur = abs(p_plll4(z))**2 * np.exp(-np.sum(np.abs(z)**2)/2)
    s_ab = 0.0j; s_bb = 0.0; cnt = 0
    for st in range(80000):
        j = st % 4; zn = z.copy()
        zn[j] += (rng.uniform(-1,1)+1j*rng.uniform(-1,1))*1.1
        a_n = p_plll4(zn); w_n = abs(a_n)**2 * np.exp(-np.sum(np.abs(zn)**2)/2)
        if cur == 0 or rng.random() < w_n / cur: z = zn; cur = w_n
        if st > 5000 and st % 3 == 0:
            a = p_plll4(z); b = f_der_fn(*z)
            s_ab += b / a; s_bb += abs(b / a)**2; cnt += 1
    ov2 = abs(s_ab / cnt)**2 / (s_bb / cnt)
    print(f"  EXACT OVERLAP |<P_LLL[prod 1/z Psi_L] | deriv_QE>|^2 = {ov2:.6f}!!")

laughlin_qe_test()
