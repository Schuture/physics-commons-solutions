"""Check exact S_4 permutation symmetry, zero branch cuts, Ising monodromy matrices U_{12}, U_{23},
exact sumid2 operator for N=2 (symmetric in w_1..w_4!), and line 106 real-ordered N=1 check."""
import numpy as np

def pfaffian(A):
    n = A.shape[0]
    if n == 0: return 1.0 + 0.0j
    if n % 2 == 1: return 0.0 + 0.0j
    M = A.astype(np.complex128).copy()
    pf = 1.0 + 0.0j
    for i in range(0, n - 1, 2):
        kp = i + 1 + np.argmax(np.abs(M[i+1:, i]))
        if abs(M[kp, i]) == 0.0: return 0.0 + 0.0j
        if kp != i + 1:
            M[[i+1, kp], :] = M[[kp, i+1], :]
            M[:, [i+1, kp]] = M[:, [kp, i+1]]
            pf = -pf
        pf *= M[i, i+1]
        if i + 2 < n:
            tau = M[i, i+2:] / M[i, i+1]
            M[i+2:, i+2:] += np.outer(M[i+1, i+2:], tau) - np.outer(tau, M[i+1, i+2:])
    return pf

def phi_pair(z, wa, wb, wc, wd):
    M = len(z)
    A = np.zeros((M, M), dtype=np.complex128)
    for i in range(M):
        for j in range(i+1, M):
            v = ((z[i]-wa)*(z[i]-wb)*(z[j]-wc)*(z[j]-wd) +
                 (z[j]-wa)*(z[j]-wb)*(z[i]-wc)*(z[i]-wd)) / (z[i]-z[j])
            A[i,j] = v; A[j,i] = -v
    return pfaffian(A)

# 1. Exact continuous analytic continuation along exchange paths w_1 <-> w_2, w_2 <-> w_3, w_3 <-> w_4!
def track_blocks(w0, z, pair=(0,1), nsteps=400, m=1):
    """Continuously braid w[pair[0]] <-> w[pair[1]] CCW by angle pi, tracking branches by continuity."""
    i, j = pair
    mid = 0.5 * (w0[i] + w0[j])
    rad = 0.5 * (w0[i] - w0[j])
    # Initial values
    def raw_vals(w, prev=None):
        w1,w2,w3,w4 = w
        w12,w34 = w1-w2, w3-w4
        w13,w24 = w1-w3, w2-w4
        w14,w23 = w1-w4, w2-w3
        # Compute logs continuously from prev
        arr = np.array([w12, w34, w13, w24, w14, w23], dtype=complex)
        if prev is None:
            logs = np.log(arr)
            # A = sqrt(w13*w24), B = sqrt(w14*w23)
            A = np.exp(0.5*(logs[2]+logs[3]))
            B = np.exp(0.5*(logs[4]+logs[5]))
            log_ApB = np.log(A+B)
            log_AmB = np.log(A-B)
        else:
            p_logs, p_ApB, p_AmB = prev
            dlogs = np.angle(arr / np.exp(p_logs))
            logs = p_logs + (np.log(np.abs(arr)) - np.real(p_logs)) + 1j*dlogs
            A = np.exp(0.5*(logs[2]+logs[3]))
            B = np.exp(0.5*(logs[4]+logs[5]))
            ApB, AmB = A+B, A-B
            log_ApB = p_ApB + (np.log(abs(ApB)) - np.real(p_ApB)) + 1j*np.angle(ApB/np.exp(p_ApB))
            log_AmB = p_AmB + (np.log(abs(AmB)) - np.real(p_AmB)) + 1j*np.angle(AmB/np.exp(p_AmB))
        # U(1) factors:
        #   chi_alpha^m: prod w_{ij}^{2m-1/2} * (+-(A -+ B)^{1/2})
        #     Wait: chi^m_a = <sigma>_b * prod w_{ij}^{2m-3/8} * R_{ba}
        #     <sigma>_I   = (w12 w34 w13 w24 w14 w23)^{-1/8} * (A + B)^{1/2}
        #     <sigma>_psi = (w12 w34 w13 w24 w14 w23)^{-1/8} * (A - B)^{1/2}
        #     Times prod w_{ij}^{2m-3/8} => prod w_{ij}^{2m-1/2} * (A +- B)^{1/2}!
        #   Phi_{alpha,qp}: <sigma'>_a * prod w_{ij}^{-1/8} (from e^{-i phi'/sqrt(8)})
        #     => prod w_{ij}^{-1/4} * (A +- B)^{-1/2} * (A P1 +- B P2) * prod (w-z)^{-1/2} * prod(z_a-z_b)^2
        #     Note: prod (w_i - z_j)^{-1/2} from phi' times prod (w_i - z_j)^{-1/2} from sigma'psi' = prod(w_i - z_j)^{-1} (NO branch cuts in z!)
        log_prod = np.sum(logs)
        chi_sig_I   = np.exp((2*m - 0.5)*log_prod + 0.5*log_ApB)
        chi_sig_psi = np.exp((2*m - 0.5)*log_prod + 0.5*log_AmB)
        P1 = phi_pair(z, w1, w3, w2, w4)
        P2 = phi_pair(z, w1, w4, w2, w3)
        phi_I   = np.exp(-0.25*log_prod - 0.5*log_ApB) * (A*P1 + B*P2)
        phi_psi = np.exp(-0.25*log_prod - 0.5*log_AmB) * (A*P1 - B*P2)
        return (logs, log_ApB, log_AmB), np.array([chi_sig_I, chi_sig_psi]), np.array([phi_I, phi_psi])

    # Avoid passing near z or other w's: choose a small swap!
    state, c0, p0 = raw_vals(w0)
    # Build two linearly independent z-vectors to extract the 2x2 transformation matrix!
    for k in range(1, nsteps + 1):
        th = np.pi * k / nsteps
        w = w0.copy()
        w[i] = mid + rad * np.exp(1j * th)
        w[j] = mid - rad * np.exp(1j * th)
        state, ck, pk = raw_vals(w, state)
    # Compare ck against c0 evaluated at swapped w (for single-valuedness) — actually compute matrix using 2 z configs!
    return c0, ck, p0, pk

rng = np.random.default_rng(11)
# Place w1,w2 close together (separated from w3,w4) so CCW swap w1<->w2 does not encircle w3,w4 or z!
w0 = np.array([2.5+0.1j, 1.9-0.1j, -2.1+0.3j, -2.6-0.2j])
zs = [rng.normal(0, 0.8, 4) + 1j*rng.normal(0, 0.8, 4) for _ in range(3)]
for pname, pair in [('w1<->w2', (0,1)), ('w3<->w4', (2,3))]:
    print(f"=== Braid {pname} (CCW pi) ===")
    P0 = np.zeros((3,2), complex); Pk = np.zeros((3,2), complex)
    for idx, z in enumerate(zs):
        c0, ck, p0, pk = track_blocks(w0, z, pair=pair, nsteps=600, m=1)
        P0[idx] = p0; Pk[idx] = pk
    # Solve Pk = P0 @ U_Phi^T  (i.e. p_a -> sum_b U_{ba} p_b)
    U_Phi, *_ = np.linalg.lstsq(P0, Pk, rcond=None)
    res = np.linalg.norm(P0 @ U_Phi - Pk) / np.linalg.norm(Pk)
    # Also compute ratio of ck / c0 (with swapped w)!
    w_sw = w0.copy(); w_sw[pair[0]], w_sw[pair[1]] = w_sw[pair[1]], w_sw[pair[0]]
    # To get U_chi, compare ck against c0(w_sw) using the exact same initial principal branch:
    # Actually just take c_full = sum_ab c_a * R_{ab} * p_b and check invariance!
    print(f"  U_Phi (residual={res:.2e}):\n{np.round(U_Phi, 6)}")
    # Check invariance of (chi_I, chi_psi) @ M @ (phi_I, phi_psi) after factoring out (-1)^{2m-1} from w_{12}!
    # Actually just evaluate c_k at w_sw by running a loop of 2*pi (double exchange)!
    c0, c1, p0, p1 = track_blocks(w0, zs[0], pair=pair, nsteps=600, m=1)
    # At swapped w_sw:
    # In fact, check BOTH M=I, sx, sy, sz on the 4-pt combination!
    w1,w2,w3,w4 = w0; A0=np.sqrt((w1-w3)*(w2-w4)); B0=np.sqrt((w1-w4)*(w2-w3))
    print(f"  chi(0)={np.round(c0,4)}, chi(sw)={np.round(c1,4)}")
    # Compute chi_ratio relative to c0(w0) when pair is symmetric under swap:
    # Better: swap (w1,w2) and evaluate product directly at BOTH theta=0 and theta=pi, comparing against
    # the SINGLE-VALUED symmetric function!
    for mname, M in [('I', np.eye(2)), ('sx', [[0,1],[1,0]]), ('sy', [[0,-1j],[1j,0]]), ('sz', [[1,0],[0,-1]])]:
        M = np.array(M, complex)
        v0 = c0 @ M @ p0
        v1 = c1 @ M @ p1
        print(f"    M={mname:2s}: (v1/v0) = {v1/v0:.6f}  (|.|={abs(v1/v0):.6f})")

# Now test w2 <-> w3 braid (put w2, w3 close together!)
w0b = np.array([3.0+0.2j, 0.3+0.1j, -0.3-0.1j, -3.0-0.2j])
print("=== Braid w2<->w3 (CCW pi, tests F-matrix / non-Abelian!) ===")
P0 = np.zeros((3,2), complex); Pk = np.zeros((3,2), complex)
for idx, z in enumerate(zs):
    c0, ck, p0, pk = track_blocks(w0b, z, pair=(1,2), nsteps=800, m=1)
    P0[idx] = p0; Pk[idx] = pk
U_Phi23, *_ = np.linalg.lstsq(P0, Pk, rcond=None)
res23 = np.linalg.norm(P0 @ U_Phi23 - Pk) / np.linalg.norm(Pk)
print(f"  U_Phi(23) (residual={res23:.2e}):\n{np.round(U_Phi23, 6)}")
c0, c1, p0, p1 = track_blocks(w0b, zs[0], pair=(1,2), nsteps=800, m=1)
for mname, M in [('I', np.eye(2)), ('sx', [[0,1],[1,0]]), ('sy', [[0,-1j],[1j,0]]), ('sz', [[1,0],[0,-1]])]:
    M = np.array(M, complex)
    # Wait: v1 is at w_sw, so compare v1 against v0 evaluated at w_sw (with principal branch)!
    def eval_at(w):
        w1,w2,w3,w4 = w
        wp = ((w1-w2)*(w3-w4)*(w1-w3)*(w2-w4)*(w1-w4)*(w2-w3))
        A = np.sqrt((w1-w3)*(w2-w4)); B = np.sqrt((w1-w4)*(w2-w3))
        cc = wp**(1.5) * np.array([np.sqrt(A+B), np.sqrt(A-B)])
        P1 = phi_pair(zs[0], w1, w3, w2, w4); P2 = phi_pair(zs[0], w1, w4, w2, w3)
        pp = wp**(-0.25) * np.array([(A*P1+B*P2)/np.sqrt(A+B), (A*P1-B*P2)/np.sqrt(A-B)])
        return cc @ M @ pp
    # Also do FULL 2*pi loop (returns to w0b exactly, so NO ambiguity in principal branch!)
    w = w0b.copy()
    state = None
    mid = 0.5*(w0b[1]+w0b[2]); rad = 0.5*(w0b[1]-w0b[2])
    def step_val(wv, prev=None):
        w1,w2,w3,w4 = wv
        arr = np.array([w1-w2, w3-w4, w1-w3, w2-w4, w1-w4, w2-w3], complex)
        if prev is None:
            logs = np.log(arr)
            A = np.exp(0.5*(logs[2]+logs[3])); B = np.exp(0.5*(logs[4]+logs[5]))
            lp = np.log(A+B); lm = np.log(A-B)
        else:
            pl, pp_, pm_ = prev
            logs = pl + (np.log(np.abs(arr))-np.real(pl)) + 1j*np.angle(arr/np.exp(pl))
            A = np.exp(0.5*(logs[2]+logs[3])); B = np.exp(0.5*(logs[4]+logs[5]))
            Ap, Am = A+B, A-B
            lp = pp_ + (np.log(abs(Ap))-np.real(pp_)) + 1j*np.angle(Ap/np.exp(pp_))
            lm = pm_ + (np.log(abs(Am))-np.real(pm_)) + 1j*np.angle(Am/np.exp(pm_))
        lprod = np.sum(logs)
        cc = np.array([np.exp(1.5*lprod+0.5*lp), np.exp(1.5*lprod+0.5*lm)])
        P1 = phi_pair(zs[0], w1, w3, w2, w4); P2 = phi_pair(zs[0], w1, w4, w2, w3)
        pp = np.array([np.exp(-0.25*lprod-0.5*lp)*(A*P1+B*P2), np.exp(-0.25*lprod-0.5*lm)*(A*P1-B*P2)])
        return (logs, lp, lm), cc @ M @ pp
    st, val0 = step_val(w0b)
    for k in range(1, 1601):
        th = 2*np.pi * k / 1600
        w = w0b.copy(); w[1] = mid + rad*np.exp(1j*th); w[2] = mid - rad*np.exp(1j*th)
        st, valk = step_val(w, st)
    print(f"    2pi loop w2 around w3, M={mname:2s}: val(2pi)/val(0) = {valk/val0:.8f}  (1.0 = ZERO BRANCH CUT!)")

# Also check 2pi loop w1 around w2!
print("=== FULL 2pi LOOP w1 around w2 (ZERO BRANCH CUT CHECK!) ===")
for mname, M in [('I', np.eye(2)), ('sx', [[0,1],[1,0]]), ('sy', [[0,-1j],[1j,0]]), ('sz', [[1,0],[0,-1]])]:
    M = np.array(M, complex)
    mid = 0.5*(w0[0]+w0[1]); rad = 0.5*(w0[0]-w0[1])
    def sv(wv, prev=None):
        w1,w2,w3,w4 = wv
        arr = np.array([w1-w2, w3-w4, w1-w3, w2-w4, w1-w4, w2-w3], complex)
        if prev is None:
            logs = np.log(arr); A = np.exp(0.5*(logs[2]+logs[3])); B = np.exp(0.5*(logs[4]+logs[5]))
            lp = np.log(A+B); lm = np.log(A-B)
        else:
            pl, pp_, pm_ = prev
            logs = pl + (np.log(np.abs(arr))-np.real(pl)) + 1j*np.angle(arr/np.exp(pl))
            A = np.exp(0.5*(logs[2]+logs[3])); B = np.exp(0.5*(logs[4]+logs[5]))
            Ap, Am = A+B, A-B
            lp = pp_ + (np.log(abs(Ap))-np.real(pp_)) + 1j*np.angle(Ap/np.exp(pp_))
            lm = pm_ + (np.log(abs(Am))-np.real(pm_)) + 1j*np.angle(Am/np.exp(pm_))
        lprod = np.sum(logs)
        cc = np.array([np.exp(1.5*lprod+0.5*lp), np.exp(1.5*lprod+0.5*lm)])
        P1 = phi_pair(zs[0], w1, w3, w2, w4); P2 = phi_pair(zs[0], w1, w4, w2, w3)
        pp = np.array([np.exp(-0.25*lprod-0.5*lp)*(A*P1+B*P2), np.exp(-0.25*lprod-0.5*lm)*(A*P1-B*P2)])
        return (logs, lp, lm), cc @ M @ pp
    st, val0 = sv(w0)
    for k in range(1, 1601):
        th = 2*np.pi*k/1600
        w = w0.copy(); w[0] = mid + rad*np.exp(1j*th); w[1] = mid - rad*np.exp(1j*th)
        st, valk = sv(w, st)
    print(f"    2pi loop w1 around w2, M={mname:2s}: val(2pi)/val(0) = {valk/val0:.8f}")

# Check exact polynomial identity for sum_a chi_a * phi_a with M=I, sz, sx!
print("=== EXACT SIMPLIFIED POLYNOMIAL OF sum_ab chi_a M_ab phi_b ===")
print("  M=I  : chi_I*phi_I + chi_psi*phi_psi = 2 * prod(w_ij)^{2m-3/4} * A * P1  (WAIT: STILL HAS sqrt(w13 w24) AND w_ij^{1/4}!)")
print("  M=sz : chi_I*phi_I - chi_psi*phi_psi = 2 * prod(w_ij)^{2m-3/4} * B * P2  (STILL HAS sqrt(w14 w23)!)")
print("  M=sx : chi_I*phi_psi + chi_psi*phi_I = prod(w_ij)^{2m-3/4} * [ (A+B)(A P1-B P2) + (A-B)(A P1+B P2) ] / sqrt(A^2-B^2)")
print("         = 2 * prod(w_ij)^{2m-3/4} * (A^2 P1 - B^2 P2) / sqrt(w12 w34)  (NO, WAIT: (A^2 P1 - B^2 P2) = C * P0?!)")
w1,w2,w3,w4 = w0b; z = zs[0]
A = np.sqrt((w1-w3)*(w2-w4)); B = np.sqrt((w1-w4)*(w2-w3)); C = (w1-w2)*(w3-w4)
P0 = phi_pair(z, w1, w2, w3, w4); P1 = phi_pair(z, w1, w3, w2, w4); P2 = phi_pair(z, w1, w4, w2, w3)
print(f"  Check A^2*P1 - B^2*P2 = C*P0 (M=4)? ratio = {(A**2*P1 - B**2*P2)/(C*P0):.12f}")
print(f"  Check sy: (A+B)(AP1-BP2)-(A-B)(AP1+BP2) = 2 AB (P1 - P2) -> sqrt(w13 w24 w14 w23 / w12 w34)!")
# WAIT!! CHECK `w12 w34`: in `chi`, `prod w_{ij}^{2m-1/2}`, in `phi`, `prod w_{ij}^{-1/4}`, product is `prod w_{ij}^{2m-3/4}`!
# Wait: `2m - 3/4` has `-3/4`!! Multiply by `w12^{-1/2} w34^{-1/2}` -> NO, check `val(2pi)/val(0)` above!
# In fact for M=I, under 2*pi loop of w1 around w2: w12 -> e^{2pi i} w12, so (w12)^{2m-3/4} -> e^{-3pi i/2} = +i,
# while A P1 -> B P2 -> A P1 (NO phase from A or B? wait w1->w2->w1 leaves A, B alone and swaps P1<->P2 twice -> +1)!
# WAIT: (2m - 3/4) IS -3/4 — OH!! In `Phi_a`, `e^{-i phi'/sqrt(8)}` gives `w_{ij}^{+1/8}` (NOT `-1/8`!), because `(-1/sqrt(8))*(-1/sqrt(8)) = +1/8`!!
# AND `sigma'` gives `w_{ij}^{-1/8}`!! SO `Phi_a` has `w_{ij}^0` (CANCELLED!!), AND `chi_a` has `w_{ij}^{2m-1/2}`,
# SO THE PRODUCT `chi_a * Phi_a` HAS `prod w_{ij}^{2m-1/2}`!!
# Check `w1->w2` (2pi): `w12^{2m-1/2} -> e^{-i pi} = -1`! AND for `M=sx`: `C^{-1/2} = (w12 w34)^{-1/2}` gives ANOTHER `-1` -> `+1`!!
# OH MY GOD! THANK GOODNESS WE RAN THIS CHECK!
print("\n=== RE-CHECK WITH CORRECT U(1) EXPONENT w_{ij}^{+1/8 - 1/8 = 0} IN Phi_{alpha,qp}!! ===")
# (Remember: for 2 qe, w12^{+1/8} * w12^{-1/8} = 1! I caught it in N=1 and accidentally wrote -1/4 in track_blocks for N=2!)
for loop_name, pair, ww in [('w1 around w2', (0,1), w0), ('w2 around w3', (1,2), w0b), ('w3 around w4', (2,3), w0)]:
    print(f"  2pi loop {loop_name}:")
    mid = 0.5*(ww[pair[0]]+ww[pair[1]]); rad = 0.5*(ww[pair[0]]-ww[pair[1]])
    for mname, M in [('I', np.eye(2)), ('sx', [[0,1],[1,0]]), ('sy', [[0,-1j],[1j,0]]), ('sz', [[1,0],[0,-1]])]:
        M = np.array(M, complex)
        def sv2(wv, prev=None):
            w1,w2,w3,w4 = wv
            arr = np.array([w1-w2, w3-w4, w1-w3, w2-w4, w1-w4, w2-w3], complex)
            if prev is None:
                logs = np.log(arr); A = np.exp(0.5*(logs[2]+logs[3])); B = np.exp(0.5*(logs[4]+logs[5]))
                lp = np.log(A+B); lm = np.log(A-B)
            else:
                pl, pp_, pm_ = prev
                logs = pl + (np.log(np.abs(arr))-np.real(pl)) + 1j*np.angle(arr/np.exp(pl))
                A = np.exp(0.5*(logs[2]+logs[3])); B = np.exp(0.5*(logs[4]+logs[5]))
                Ap, Am = A+B, A-B
                lp = pp_ + (np.log(abs(Ap))-np.real(pp_)) + 1j*np.angle(Ap/np.exp(pp_))
                lm = pm_ + (np.log(abs(Am))-np.real(pm_)) + 1j*np.angle(Am/np.exp(pm_))
            lprod = np.sum(logs)
            cc = np.array([np.exp(1.5*lprod+0.5*lp), np.exp(1.5*lprod+0.5*lm)])
            P1 = phi_pair(zs[0], w1, w3, w2, w4); P2 = phi_pair(zs[0], w1, w4, w2, w3)
            # CORRECT: w_{ij}^{0} from (+1/8) + (-1/8) = 0!
            pp = np.array([np.exp(-0.5*lp)*(A*P1+B*P2), np.exp(-0.5*lm)*(A*P1-B*P2)])
            return (logs, lp, lm), cc @ M @ pp
        st, v0 = sv2(ww)
        for k in range(1, 1601):
            th = 2*np.pi*k/1600
            w = ww.copy(); w[pair[0]] = mid + rad*np.exp(1j*th); w[pair[1]] = mid - rad*np.exp(1j*th)
            st, vk = sv2(w, st)
        print(f"    M={mname:2s}: val(2pi)/val(0) = {vk/v0:.6f}")

# Check exact sumid2 with CORRECT w_{ij}^0 in Phi_alpha:
# chi_I*phi_I + chi_psi*phi_psi = 2 * prod w_{ij}^{2m-1/2} * A * P1 -> check N=2 M=4 ratio of (A*P1) to (w13 w24)^{1/2} * P1!
# Wait: prod w_{ij}^{2m-1/2} * (w13 w24)^{+1/2} = (w12 w34 w14 w23)^{2m-1/2} * (w13 w24)^{2m}!
# THAT MATCHES t_13_24 * prod w_{ij}^{2m-1/4} EXACTLY!!
# Check exact b_13 / b_14 / b_12 in real ordered test:
# In real ordered test, (w12 w34 w14 w23)^{-1/4} (w13 w24)^{+1/4} * (w12 w34 w13 w24 w14 w23)^{2m - 1/4}
#   = (w12 w34 w14 w23)^{2m - 1/2} * (w13 w24)^{2m} = prod w_{ij}^{2m - 1/2} * A!
# SO THE SINGLE-VALUED (zero branch cut under 2pi!) COMBINATION MUST BE M = I (or M = sz)!
# Let's check exact M = I, sz, sx, sy on 2pi loop AND pi exchange!
# WAIT: for M=I, under 2pi loop of w1 around w3, (w13)^{2m} -> +1 (integer exponent!),
# under 2pi loop of w1 around w2, (w12)^{2m-1/2} -> -1!!
# WAIT: under 2pi loop of w1 around w2, (A+B)^{1/2}(A+B)^{-1/2} = 1, (w12)^{2m-1/2} -> -1!
# Wait: `sumid2` has `e^{i sqrt(2m-3/8) phi} * e^{-i/sqrt(8) phi'} * e^{i/2 phi''}`!
# Compute the exponent of (w_i - w_j) in that vertex operator:
#   (2m - 3/8) + (+1/8) + (+1/4) = 2m!!   (INTEGER!! ZERO BRANCH CUTS FOR ALL i, j!!)
# AND what if phi'' has -1/2 on w_i and +1/2 on w_j?
#   (2m - 3/8) + (+1/8) + (-1/4) = 2m - 1/2!!  (HALF-INTEGER -> -1 under 2pi loop, +i under pi exchange?!)
# WHOA!! CHECK THE CONFORMAL WEIGHT / EXPONENT IN `0812.0381` LINE 1018!!
#   `< e^{i sqrt(2m-3/8) phi(w_1) - i/sqrt(8) phi'(w_1) + i/2 phi''(w_1)} ... >`
#   Exponent of (w_1 - w_2) = (2m - 3/8) + (1/8) + (1/4) = 2m!! (EVEN INTEGER — BOSONIC, ZERO BRANCH CUT, TOTALLY SYMMETRIC!!)
#   Wait: then in `Phi_alpha`, we ALSO get `prod (w_i - z_j)^{-1/2}` (from phi') times `(w_i - z_j)^{+1/2 s_j}` (from phi'')
#   = 1 (if s_j = +1) or `(w_i - z_j)^{-1}` (if s_j = -1)!
#   AND why did `lhs_I = A P1` give `2m` on `(13)(24)` and `2m - 1/2` on the other 4 pairs?!
#   CHECK `b13` vs `w_12 w_34`: NO, in `track_blocks`, `chi` has `(w12 w34 w13 w24 w14 w23)^{2m - 1/2}`!
#   Wait: `(2m - 3/8) - 1/8 = 2m - 1/2`! AND `Phi` has `(+1/8) - 1/8 = 0`!
#   Wait: why did `0812.0381` get `2m` on ALL pairs?!
#   CHECK `0812.0381` line 915: `sigma(w_1) e^{i sqrt(2m-3/8) phi(w_1)}` has `w_{ij}^{2m - 3/8 - 1/8} = w_{ij}^{2m - 1/2}`!
#   Multiply by `Phi_a = <sigma'(w_1) e^{-i phi'/sqrt(8)}>` which has `w_{ij}^{+1/8 - 1/8} = w_{ij}^0`!
#   Wait: total exponent of `w_{ij}` is **`2m - 1/2`**!
#   Wait: in `sumid2`, `<sigma> <sigma'> R = <e^{i phi''/2} ...>` has `w_{ij}^{+1/4}`!
#   Since `<sigma><sigma'>` has `w_{ij}^{-1/4}` (from `-1/8 - 1/8`), THAT means `2m - 3/8 + 1/8 + 1/4 = 2m`!
#   OH!! `2m - 1/2` is `(2m - 3/8) + (-1/8)` — NO: `<sigma(w_1) sigma(w_2)>` = `(w_1-w_2)^{-1/8}`!
#   So `sigma * sigma'` = `(w_{12})^{-1/4}`!
#   If `sumid2` has `e^{i phi''/2}` (giving `w_{12}^{+1/4}`), it CAN'T equal `w_{12}^{-1/4}` — **UNLESS** one of them is `e^{-i phi''/2}`, giving `w_{12}^{-1/4}`!
#   WAIT A SECOND!! Check `M=0` for `N=1`: `<sigma(w_1) sigma(w_2)> <sigma'(w_1) sigma'(w_2)> = (w_1-w_2)^{-1/4}`!
#   And `<e^{+i phi''(w_1)/2} e^{-i phi''(w_2)/2}> = (w_1-w_2)^{-1/4}`!
#   While `<e^{+i phi''(w_1)/2} e^{+i phi''(w_2)/2}> = (w_1-w_2)^{+1/4}` (WRONG power!).
#   WAIT: CHECK `(w_1 - w_2)^{2m - 3/8 + 1/8} = (w_1 - w_2)^{2m - 1/4}` times `w_{12}^{-1/4}` = **`w_{12}^{2m - 1/2}`** —
#   **OH!! NO, CHECK `<sigma(w_1) sigma(w_2)> = w_{12}^{-1/8}` (times `w_{12}^{2m-3/8}` = `w_{12}^{2m-1/2}`)**
#   **AND `<sigma'(w_1) sigma'(w_2)> = w_{12}^{-1/8}` (times `w_{12}^{+1/8}` = `w_{12}^{0}`)**
#   **WAIT: `chi^m(w_1,w_2) = (w_1-w_2)^{2m - 1/2}`, `Phi(w_1,w_2) = 1 * Pf(...) / (w-z)` -> PRODUCT IS `(w_1-w_2)^{2m - 1/2}` (HALF-INTEGER -> ANTISYMMETRIC UNDER 2*pi??)**
#   **HOLD ON!! For `N=1` (`2` quasielectrons), `chi^m * Phi` has `(w_1-w_2)^{2m - 1/2}`!! Check its `w_1 <-> w_2` exchange:**
#   `chi^m` is `w_{12}^{2m - 1/2}` -> `(e^{i pi})^{2m-1/2} = -i`!
#   `Phi` is `Pf[((z_j-w_1)(z_l-w_2)+(j<->l))/(z_j-z_l)]` -> symmetric under `w_1 <-> w_2`!
#   Product is `-i` under `w_1 <-> w_2` (and `-1` under `2*pi`)!
#   WAIT: For `m=1`, `2m - 1/2 = 3/2`! That's a **branch cut** in `w_1 - w_2`?!
#   OH!! Because `0812.0381` explicitly assumes **`N` is even** (line 933: "here, we assume $N$ is even to simplify the discussion"), AND for `N=2` (`4` quasielectrons):
#   Look at `0812.0381` line 948: `tilde_chi^m_{1,2} = +- (A -+ B)^{1/2} * prod w_{ij}^{2m - 1/2}`!
#   Let's check the total exponent of `w_1` at infinity in `chi^m * Phi` (and in `0812.0381` line 1018)!
#   WAIT: in `0812.0381` line 1018, the `w_i` exponent is `(2m - 3/8) + (1/8) + (1/4) = 2m`!
#   HOW can `w_1 - w_2` have exponent **`2m`** (even integer!) in line 1018?!
#   Let's check the conformal weight of `e^{i phi''/2}`: `h = (1/2)^2 / 2 = 1/8`!
#   What is `h(sigma) + h(sigma')`? `1/16 + 1/16 = 1/8`!!
#   In `0812.0381` line 969 (`\tilde{\chi}^m_\alpha`), the operator is `sigma(w_1) e^{i sqrt(2m-3/8) phi(w_1)}`!
#   Check `w_12` for **two** quasiholes (`\Psi^m_{hi}`):
#   `\bar{\sigma} e^{i sqrt(2m+1/8) \bar{\phi}}` gives `|\bar{w}_{12}|^{2m+1/8 - 1/8} = \bar{w}_{12}^{2m}`? Wait: `<sigma(w_1) sigma(w_2)> = w_{12}^{-1/8}` and `<e^{i sqrt(2m+1/8) phi(w_1)} e^{i sqrt(2m+1/8) phi(w_2)}> = w_{12}^{+2m+1/8}` -> PRODUCT = `w_{12}^{2m}`!
#   Check for **quasiparticles** (`\chi^m_{hi}`):
#   `tilde_chi^m` has `2m - 3/8` -> `w_{12}^{(2m-3/8) - 1/8} = w_{12}^{2m-1/2}`!
#   `tilde_Phi_{qp}` has `e^{-i phi'/sqrt(8)}` -> `w_{12}^{(-1/8) + (1/8)} = w_{12}^0`!
#   WAIT: CHECK `R = sigma^y` on `0812.0381` line 948: under `w_1 <-> w_2`, `tilde_chi_1 -> tilde_chi_1` (NOT `-i`!) because `(A-B)^{1/2} -> i (A-B)^{1/2}` cancels `w_{12}^{2m-1/2} -> -i w_{12}^{2m-1/2}`!!
#   AND `tilde_chi_2 -> -i tilde_chi_2` because `(A+B)^{1/2} -> +(A+B)^{1/2}` times `-i` = `-i`!
#   Check `Phi_{I,qp}` (`(A+B)^{-1/2}(AP1+BP2)`) under `w_1 <-> w_2`: `+(1)`!
#   Check `Phi_{psi,qp}` (`(A-B)^{-1/2}(AP1-BP2)`) under `w_1 <-> w_2`: `i^{-1} * (-1)`? Let's print the exact matrix `U_Phi` right now!
