import sys, json, itertools, time
from collections import defaultdict
from fractions import Fraction
import numpy as np
import scipy.sparse as sp
import cvxpy as cp

import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spop_sym as ss

def build_op3e2_none():
    wb = ss.gen_words(2)
    bs = []
    for wa in [w for L in range(3) for w in wb[L]]:
        for wc in [w for L in range(3) for w in wb[L]]:
            if len(wa) + len(wc) <= 3:
                bs.append(((), wa, wc))
    for w in wb[2]:
        bs.append((((w, -1, ()),), (), ()))
        bs.append(((((), -1, w),), (), ()))
    return sorted(set(bs))

def exact_ejm_atom(wa, bb, wc):
    """Exact rational/complex value of EJM <wA M_b wC> using exact Pauli algebra!
    Every Pauli product simplifies to i^k * sigma_mu (mu in {0,1,2,3}).
    EJM state on A, C given b:
      <1>_b = 1/4
      <sigma_x>_b = -(1/8) m_b^x
      <sigma_z>_b = +(1/8) m_b^z
      <sigma_x sigma_x>_b = 0
      <sigma_x sigma_z>_b = -(1/8) m_b^{pi(x,z)}   (x != z)
    Wait: check! For b=0 (1,1,1): <A_x M_0> = -1/8, <M_0 C_z> = +1/8, <A_x M_0 C_z> = -1/8!
    And without M_b (bb == -1): <1> = 1, all nontrivial Pauli = 0!
    """
    def pauli_reduce(w):
        # returns (phase in {1, 1j, -1, -1j}, mu in {0,1,2,3} where 0=I, 1=sx, 2=sy, 3=sz)
        # sx*sy = i*sz, sy*sz = i*sx, sz*sx = i*sy
        cyc = {(1,2): (1j, 3), (2,3): (1j, 1), (3,1): (1j, 2),
               (2,1): (-1j, 3), (3,2): (-1j, 1), (1,3): (-1j, 2)}
        ph = 1
        mu = 0
        for g in w:
            if mu == 0: mu = g
            elif mu == g: mu = 0
            else:
                p, m = cyc[(mu, g)]
                ph *= p; mu = m
        return ph, mu

    pA, mA = pauli_reduce(wa)
    pC, mC = pauli_reduce(wc)
    if bb == -1:
        val = pA * pC if (mA == 0 and mC == 0) else 0
    else:
        if mA == 0 and mC == 0:
            ev = Fraction(1, 4)
        elif mA != 0 and mC == 0:
            ev = Fraction(-int(ss.MS[bb, mA-1]), 8)
        elif mA == 0 and mC != 0:
            ev = Fraction(int(ss.MS[bb, mC-1]), 8)
        elif mA == mC:
            ev = Fraction(0)
        else:
            mk = ({1,2,3} - {mA, mC}).pop() - 1
            ev = Fraction(-int(ss.MS[bb, mk]), 8)
        val = pA * pC * ev
    # Convert to (re_frac, im_frac)
    if isinstance(val, complex):
        # shouldn't happen since pA, pC in {1,-1,i,-i} and ev is Fraction
        return (Fraction(0), Fraction(0))
    return val

def exact_ejm_atom_ri(wa, bb, wc):
    """Returns exact (re, im) pair of Fractions."""
    cyc = {(1,2): (0,1,3), (2,3): (0,1,1), (3,1): (0,1,2),
           (2,1): (0,-1,3), (3,2): (0,-1,1), (1,3): (0,-1,2)}
    def pr(w):
        re, im, mu = 1, 0, 0
        for g in w:
            if mu == 0: mu = g
            elif mu == g: mu = 0
            else:
                pr_, pi_, m = cyc[(mu, g)]
                re, im = re*pr_ - im*pi_, re*pi_ + im*pr_
                mu = m
        return re, im, mu
    rA, iA, mA = pr(wa)
    rC, iC, mC = pr(wc)
    rr = rA*rC - iA*iC
    ii = rA*iC + iA*rC
    if bb == -1:
        ev = Fraction(1) if (mA == 0 and mC == 0) else Fraction(0)
    else:
        if mA == 0 and mC == 0: ev = Fraction(1, 4)
        elif mA != 0 and mC == 0: ev = Fraction(-int(ss.MS[bb, mA-1]), 8)
        elif mA == 0 and mC != 0: ev = Fraction(int(ss.MS[bb, mC-1]), 8)
        elif mA == mC: ev = Fraction(0)
        else:
            mk = ({1,2,3} - {mA, mC}).pop() - 1
            ev = Fraction(-int(ss.MS[bb, mk]), 8)
    return ev * rr, ev * ii

def exact_ejm_key_real(key):
    re, im = Fraction(1), Fraction(0)
    for (wa, bb, wc) in key:
        r2, i2 = exact_ejm_atom_ri(wa, bb, wc)
        re, im = re*r2 - im*i2, re*i2 + im*r2
    return re # G48+conj avg is real part!

def rational_ldlt(M_frac):
    """Exact LDL^T factorization over Q for a symmetric matrix M_frac (list of lists of Fractions).
    If strictly positive definite, returns (True, d_list, L_mat).
    """
    n = len(M_frac)
    A = [[Fraction(x) for x in row] for row in M_frac]
    L = [[Fraction(1 if i==j else 0) for j in range(n)] for i in range(n)]
    d = [Fraction(0)] * n
    for j in range(n):
        s = A[j][j] - sum(L[j][k]*L[j][k]*d[k] for k in range(j))
        if s <= 0:
            return False, d, L
        d[j] = s
        for i in range(j+1, n):
            t = A[i][j] - sum(L[i][k]*L[j][k]*d[k] for k in range(j))
            L[i][j] = t / s
    return True, d, L

def build_and_certify():
    t0 = time.time()
    basis = build_op3e2_none()
    nb = len(basis)
    ss._CANON_CACHE.clear()

    # Build variable indexing & exact moment maps (using G48 orbits + global rev, NO irrep irrationality!)
    var_index = {(): 0}
    def get_var(k):
        v = var_index.get(k)
        if v is None:
            v = len(var_index); var_index[k] = v
        return v

    p_conj_words = [(tuple((ss.rev_word(a[0]), a[1], ss.rev_word(a[2])) for a in pref),
                     ss.rev_word(wa), ss.rev_word(wc)) for (pref, wa, wc) in basis]

    # Build exact F_v (symmetric integer matrices) for every pair (i, j)
    pair_entries = defaultdict(list)
    for i in range(nb):
        pc1, wa1r, wc1r = p_conj_words[i]
        for j in range(i, nb):
            p2, wa2, wc2 = basis[j]
            k, sgn = ss.canon_state_word(pc1 + p2, ss.mul_word(wa1r, wa2), 0, ss.mul_word(wc1r, wc2), real_mode=False)
            if k is not None:
                pair_entries[get_var(k)].append((i, j, sgn))

    # Build exact sum & z0 equalities
    eq_rows, eq_rhs, eq_desc = [], [], []
    zero_vids = set()
    keys_snapshot = list(var_index.keys())
    sum_groups, z0_groups = set(), set()
    for key in keys_snapshot:
        for idx, (wa, bb, wc) in enumerate(key):
            if bb != -1:
                others = key[:idx] + key[idx+1:]
                sum_groups.add((others, wa, wc))
                if len(wa) <= 1 and len(wc) <= 1:
                    z0_groups.add((others, wa, wc))

    for (others, wa, wc) in sorted(sum_groups):
        lhs = defaultdict(int); ok = True
        for b in range(4):
            k, sgn = ss.canon_state_word(others, wa, b, wc, real_mode=False)
            if k is not None:
                if k not in var_index: ok = False; break
                lhs[var_index[k]] += sgn
        if not ok: continue
        kr, sr = ss.canon_state_word(others, wa, -1, wc, real_mode=False)
        diff = dict(lhs)
        if kr is not None:
            if kr not in var_index: get_var(kr)
            diff[var_index[kr]] = diff.get(var_index[kr], 0) - sr
        diff = {k: v for k, v in diff.items() if v != 0}
        if diff:
            eq_rows.append(diff); eq_rhs.append(0); eq_desc.append(('sum', others, wa, wc))

    for key, vid in var_index.items():
        for (wa, bb, wc) in key:
            if bb == -1 and ((len(wa)==1 and len(wc)==0) or (len(wa)==0 and len(wc)==1)):
                zero_vids.add(vid); break

    for (others, wa, wc) in sorted(z0_groups):
        for c in ss.z0_linear_constraints_on_atom(wa, wc):
            row = defaultdict(int); ok = True
            for b in range(4):
                if c[b] == 0: continue
                k, sgn = ss.canon_state_word(others, wa, b, wc, real_mode=False)
                if k is not None:
                    if k not in var_index: ok = False; break
                    row[var_index[k]] += c[b] * sgn
            if ok:
                row = {k: v for k, v in row.items() if v != 0}
                if row:
                    eq_rows.append(row); eq_rhs.append(0); eq_desc.append(('z0', others, wa, wc, c))

    obj_raw = defaultdict(Fraction)
    for y in range(3):
        for b in range(4):
            k1, s1 = ss.canon_state_word((), (), b, (y+1,), real_mode=False)
            if k1 is not None: obj_raw[get_var(k1)] += Fraction(int(ss.MS[b, y]) * s1, 3)
            k2, s2 = ss.canon_state_word((), (y+1,), b, (), real_mode=False)
            if k2 is not None: obj_raw[get_var(k2)] -= Fraction(int(ss.MS[b, y]) * s2, 3)
    for x, y, z in itertools.permutations([0,1,2]):
        for b in range(4):
            k, sgn = ss.canon_state_word((), (x+1,), b, (z+1,), real_mode=False)
            if k is not None: obj_raw[get_var(k)] -= Fraction(int(ss.MS[b, y]) * sgn)

    nvar_all = len(var_index)
    inv_var = [None]*nvar_all
    for k, v in var_index.items(): inv_var[v] = k
    active_map = {}; inv_active = []
    for v in range(1, nvar_all):
        if v not in zero_vids:
            active_map[v] = len(inv_active); inv_active.append(v)
    n_act = len(inv_active)

    seen = set()
    eq_list, b_eq_list, kept_desc = [], [], []
    for row, rhs, desc in zip(eq_rows, eq_rhs, eq_desc):
        nr = rhs; d = {}
        for v, coef in row.items():
            if v == 0: nr -= coef
            elif v not in zero_vids: d[active_map[v]] = coef
        d = {k: v for k, v in d.items() if v != 0}
        if not d: continue
        nz = tuple(sorted(d.items()))
        sc = Fraction(nz[0][1])
        sig = (tuple((k, Fraction(v)/sc) for k, v in nz), Fraction(nr)/sc)
        if sig in seen: continue
        seen.add(sig)
        eq_list.append(d); b_eq_list.append(nr); kept_desc.append(desc)
    rc = len(eq_list)

    # 1. Build EXACT rational EJM moment matrix M0_ejm (76 x 76) and find its exact rational nullspace!
    M0_ejm = np.zeros((nb, nb), dtype=object)
    for i in range(nb):
        for j in range(nb):
            M0_ejm[i, j] = Fraction(0)
    for vid, plist in pair_entries.items():
        if vid in zero_vids: continue
        val = exact_ejm_key_real(inv_var[vid])
        for (i, j, sgn) in plist:
            M0_ejm[i, j] += sgn * val
            if i != j: M0_ejm[j, i] += sgn * val
    # Double check M0_ejm matches float EJM!
    M0_ejm_f = np.array([[float(x) for x in row] for row in M0_ejm])
    print(f"M0_ejm (76x76) min eig={np.min(np.linalg.eigvalsh(M0_ejm_f)):+.2e}, rank={np.linalg.matrix_rank(M0_ejm_f)}")

    # 2. Build H12-block-diag dual SDP using CLARABEL (high precision), lift G = sum U_r Q_r U_r^T!
    irreps = ss.build_irrep_projectors(basis)
    U_dense = [(nm, U.toarray()) for nm, U in irreps]
    # Also find exact irrep kernel bases? Better: lift directly into FULL 76x76 H12-invariant matrix G!
    # Wait: compute block matrices C_r and P_r in float64 to solve SDP first
    block_consts = [np.zeros((U.shape[1], U.shape[1])) for _, U in U_dense]
    block_P = []
    block_triples = [([], [], []) for _ in U_dense]
    for vid, plist in pair_entries.items():
        if vid in zero_vids: continue
        ii = np.array([t[0] for t in plist], dtype=np.int32)
        jj = np.array([t[1] for t in plist], dtype=np.int32)
        ss_v = np.array([t[2] for t in plist], dtype=np.float64)
        mask = ii != jj
        F_v = sp.csr_matrix((np.concatenate([ss_v, ss_v[mask]]),
                             (np.concatenate([ii, jj[mask]]), np.concatenate([jj, ii[mask]]))), shape=(nb, nb))
        for ri, (_, U) in enumerate(U_dense):
            B = 0.5*(U.T @ (F_v @ U) + (U.T @ (F_v @ U)).T)
            if vid == 0: block_consts[ri] += B
            else:
                av = active_map[vid]; kr = U.shape[1]
                nzr, nzc = np.nonzero(np.abs(B) > 1e-13)
                if len(nzr):
                    block_triples[ri][0].extend((nzr*kr+nzc).tolist())
                    block_triples[ri][1].extend([av]*len(nzr))
                    block_triples[ri][2].extend(B[nzr, nzc].tolist())
    for ri, (nm, U) in enumerate(U_dense):
        kr = U.shape[1]; rf, ca, vv = block_triples[ri]
        block_P.append(sp.csc_matrix((vv, (rf, ca)), shape=(kr*kr, n_act)))

    r_i, c_i, v_i = [], [], []
    for k, d in enumerate(eq_list):
        for av, coef in d.items():
            r_i.append(k); c_i.append(av); v_i.append(float(coef))
    A_eq = sp.csc_matrix((v_i, (r_i, c_i)), shape=(rc, n_act))
    b_eq = np.array([float(x) for x in b_eq_list])
    obj_const = obj_raw.get(0, Fraction(0))
    obj_vec = np.zeros(n_act)
    obj_vec_q = [Fraction(0)] * n_act
    for v, coef in obj_raw.items():
        if v in active_map:
            obj_vec_q[active_map[v]] = coef
            obj_vec[active_map[v]] = float(coef)

    y_var = cp.Variable(rc)
    Q_vars = [cp.Variable((U.shape[1], U.shape[1]), PSD=True) for _, U in U_dense]
    stat = obj_vec - A_eq.T @ y_var + sum(block_P[ri].T @ cp.vec(Q_vars[ri], order='C') for ri in range(len(U_dense)))
    d_obj = float(obj_const) + b_eq @ y_var + sum(cp.sum(cp.multiply(Q_vars[ri], block_consts[ri])) for ri in range(len(U_dense)))
    prob = cp.Problem(cp.Minimize(d_obj), [stat == 0])
    prob.solve(solver='CLARABEL', tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11, max_iter=500)
    print(f"Dual SDP status={prob.status}, d_obj={d_obj.value:.13f}, stat_res={np.max(np.abs(stat.value)):.2e}")

    # Build FULL 76x76 H12-invariant PSD matrix G_raw = sum_r (avg over H12 of U_r Q_r U_r^T)!
    # Build H12 representation matrices R_h (76 x 76 integer signed permutation matrices!)
    idx_map = {e: i for i, e in enumerate(basis)}
    R_mats = []
    for g in ss.H12:
        R = np.zeros((nb, nb), dtype=float)
        for k, e in enumerate(basis):
            ne, sgn = ss.apply_h12_to_basis_elem(g, e)
            R[idx_map[ne], k] = sgn
        R_mats.append(R)
    G_raw = np.zeros((nb, nb), dtype=float)
    for ri, (nm, U) in enumerate(U_dense):
        Q = 0.5*(Q_vars[ri].value + Q_vars[ri].value.T)
        # Note: for std (2D), averaging over H12 replicates Q across both (1,1) and (2,2) with factor 1/2!
        # Verify: Tr( (1/12 sum R_h U Q U^T R_h^T) M ) = Tr(Q U^T M U) for EVERY H12-invariant M!
        tmp = U @ Q @ U.T
        for R in R_mats:
            G_raw += (1.0/12.0) * (R @ tmp @ R.T)
    G_raw = 0.5*(G_raw + G_raw.T)
    # Check G_raw matches stat & d_obj!
    # Check Tr(G_raw F_v)
    def build_F_dense(vid):
        F = np.zeros((nb, nb), dtype=float)
        for (i, j, sgn) in pair_entries.get(vid, []):
            F[i, j] += sgn
            if i != j: F[j, i] += sgn
        return F
    st_G = obj_vec - A_eq.T @ y_var.value + np.array([np.sum(G_raw * build_F_dense(inv_active[av])) for av in range(n_act)])
    d_G = float(obj_const) + b_eq @ y_var.value + np.sum(G_raw * build_F_dense(0))
    evG = np.linalg.eigvalsh(G_raw)
    print(f"G_raw: min_eig={evG[0]:+.2e}, rank(>1e-6)={int(np.sum(evG>1e-6))}, st_G={np.max(np.abs(st_G)):.2e}, d_G={d_G:.13f}")
    print(f"  ||G_raw @ M0_ejm|| = {np.linalg.norm(G_raw @ M0_ejm_f):.2e}, smallest nonzero eig = {evG[evG>1e-6][0]:.5f}")

    # 3. Compute EXACT RATIONAL basis K (76 x k) of ker(M0_ejm) using sympy!
    import sympy as sp_sym
    M0_sp = sp_sym.Matrix([[sp_sym.Rational(x.numerator, x.denominator) for x in row] for row in M0_ejm])
    ns_vecs = M0_sp.nullspace()
    k_null = len(ns_vecs)
    print(f"EXACT ker(M0_ejm) dim = {k_null} (so rank M0_ejm = {nb - k_null})")
    # Convert K to integer/Fraction matrix (clear denominators per col!)
    K_q = []
    K_f = np.zeros((nb, k_null), dtype=float)
    for col_i, vec in enumerate(ns_vecs):
        col_f = [Fraction(int(v.p), int(v.q)) for v in vec]
        K_q.append(col_f)
        for r in range(nb):
            K_f[r, col_i] = float(col_f[r])
    # Transpose to shape (nb, k_null) as list of lists
    K_mat_q = [[K_q[c][r] for c in range(k_null)] for r in range(nb)]
    # Check G_raw = K_f @ G_red @ K_f.T!
    G_red_f = np.linalg.pinv(K_f) @ G_raw @ np.linalg.pinv(K_f).T
    G_red_f = 0.5*(G_red_f + G_red_f.T)
    recon_err = np.linalg.norm(K_f @ G_red_f @ K_f.T - G_raw)
    print(f"  K_f @ G_red_f @ K_f.T recon err = {recon_err:.2e}, min_eig(G_red_f) = {np.min(np.linalg.eigvalsh(G_red_f)):.6f}")

    # 4. Exact rational H12-symmetrization of K G_red K^T!
    # Wait: even better! Project G_raw onto exact rational affine subspace:
    #   variables: upper triangle of G_red (k*(k+1)/2) + y (rc)
    #   NO — K_mat_q @ G_red @ K_mat_q^T is symmetric; we don't even need G_red to be strictly H12-invariant
    #   because the certificate directly averages over ALL 48 elements of G48 in the verifier!
    #   Wait: if G_red is symmetric PSD (strictly PD!), then G = K G_red K^T is PSD, AND
    #   Tr(G F_v) matches obj_vec - A_eq^T y EXACTLY!
    #   EVEN CLEANER: round (G_red_f, y_var.value) to rationals with denominator DEN,
    #   compute the tiny rational residual (n_act + 1 linear equations!) in Fraction,
    #   and solve the underdetermined linear system M * delta = -residual for a TINY exact rational delta
    #   (using exact normal eqs or float-init + rational last-pivot elimination on n_act+1 free variables of G_red + y)!
    DEN = 10**7
    G_red_q = [[Fraction(int(round(G_red_f[i, j] * DEN)), DEN) for j in range(k_null)] for i in range(k_null)]
    for i in range(k_null):
        for j in range(i+1, k_null):
            G_red_q[j][i] = G_red_q[i][j]
    y_q = [Fraction(int(round(y_var.value[i] * DEN)), DEN) for i in range(rc)]

    # Build exact linear system: variables = u = (G_red_q[i,j] for i<=j, y_q[0..rc-1])
    # Wait: instead of solving over ALL 2000+ entries of G_red_q in Fraction,
    # pick a small subset of ~n_act+1 free variables (or compute exact float minimum-norm delta, round to 10^12,
    # and fix ONLY the remaining n_act+1 pivots in exact Fraction)!
    # Better: use numpy least-squares to get delta_f solving M * delta_f = -res_f to 1e-15!
    # Build constraint matrix M (shape (n_act + 1) x (k*(k+1)//2 + rc)) in float:
    # Equations:
    #   for av in 0..n_act-1: sum_{i<=j} c_{av,ij} dG_{ij} - sum_m A[m, av] dy_m = -res_st[av]
    #   constant eq:          sum_{i<=j} c_{const,ij} dG_{ij} + sum_m b[m] dy_m = 4 - d_obj_cur
    # Note: c_{vid, ij} = (2 if i!=j else 1) * (K^T F_vid K)[i, j]!
    print("Building reduced kernel coefficient matrices K^T F_vid K...", flush=True)
    # Build sparse list of nonzero F_v
    M_KTFK = {} # vid (0 or active_vid) -> k_null x k_null float
    for vid in [0] + inv_active:
        plist = pair_entries.get(vid, [])
        if not plist: continue
        mat = np.zeros((nb, nb), dtype=float)
        for (i, j, sgn) in plist:
            mat[i, j] += sgn
            if i != j: mat[j, i] += sgn
        M_KTFK[vid] = K_f.T @ mat @ K_f

    # Compute EXACT residual of (G_red_q, y_q) in float first (Wait: exact Fraction!)
    def comp_exact_G_res(Grq, yq):
        # Compute Gq = K_q @ Grq @ K_q^T (using float check + exact Fraction only on active!)
        # Actually use exact integer arithmetic by clearing denominators of K_mat_q, Grq, yq!
        pass

    # Faster: choose ONLY rc + n_act + 1 well-conditioned columns of M (actually all y[0..rc-1] + pivot diag/offdiag of G_red)
    # via exact QR / pivoted LU so the correction matrix is only (n_act+1) x (n_act+1)!
    n_tri = k_null * (k_null + 1) // 2
    tri_pairs = [(i, j) for i in range(k_null) for j in range(i, k_null)]
    n_tot = n_tri + rc
    M_f = np.zeros((n_act + 1, n_tot), dtype=float)
    for av in range(n_act):
        vid = inv_active[av]
        if vid in M_KTFK:
            B = M_KTFK[vid]
            for ti, (i, j) in enumerate(tri_pairs):
                M_f[av, ti] = B[i, j] * (2.0 if i != j else 1.0)
    for m, d in enumerate(eq_list):
        for av, coef in d.items():
            M_f[av, n_tri + m] = -float(coef)
    if 0 in M_KTFK:
        B0 = M_KTFK[0]
        for ti, (i, j) in enumerate(tri_pairs):
            M_f[n_act, ti] = B0[i, j] * (2.0 if i != j else 1.0)
    for m, bv in enumerate(b_eq_list):
        M_f[n_act, n_tri + m] = float(bv)

    # The 125th row (d_obj == 4) is automatically implied by the 124 stationarity rows + G M0_ejm = 0 + S_TGB(EJM) = 4!
    # Drop the 125th row and solve the exact 124x124 full-rank system, then ASSERT d_obj == 4 exactly!
    M_f_124 = M_f[:n_act, :]
    u_sv, sv, vt_sv = np.linalg.svd(M_f_124, full_matrices=False)
    print(f"M_f_124 shape={M_f_124.shape}, rank={np.sum(sv > 1e-10)}/{n_act}, min_sv={sv[-1]:.3e}")
    from scipy.linalg import qr as sp_qr
    _, _, piv = sp_qr(M_f_124, pivoting=True)
    rk = int(np.sum(sv > 1e-10))
    piv_cols = sorted(piv[:rk].tolist())
    assert rk == n_act, f"Not full row rank: {rk} < {n_act}"

    # Build EXACT rational RHS = -res(G_red_q, y_q) and EXACT rational submatrix M_sub (125 x 125)!!
    # First clear denominator of K_mat_q to integer matrix K_int (76 x k_null)!
    from math import lcm
    k_den = 1
    for r in range(nb):
        for c in range(k_null):
            k_den = lcm(k_den, K_mat_q[r][c].denominator)
    print(f"  K_mat_q common denom = {k_den}")
    K_int = np.array([[int(K_mat_q[r][c] * k_den) for c in range(k_null)] for r in range(nb)], dtype=object)

    # Helper: compute exact integer K_int^T F_vid K_int (k_null x k_null)
    def exact_KTFK_int(vid):
        plist = pair_entries.get(vid, [])
        res = np.zeros((k_null, k_null), dtype=object)
        if not plist:
            return res
        # Sparse multiply! For each (i, j, sgn): add sgn*(K_int[i,:]^T K_int[j,:] + K_int[j,:]^T K_int[i,:])
        for (i, j, sgn) in plist:
            ri = K_int[i, :]
            if i == j:
                res += sgn * np.outer(ri, ri)
            else:
                rj = K_int[j, :]
                res += sgn * (np.outer(ri, rj) + np.outer(rj, ri))
        return res

    print("  Computing exact integer K^T F_vid K...", flush=True)
    # Build integer G_red_int = G_red_q * DEN (symmetric int)
    # Then exact Tr(G F_vid) = sum_{i,j} G_red_int[i,j] * KTFK_int[i,j] / (DEN * k_den^2)
    G_red_int = np.array([[int(G_red_q[i][j] * DEN) for j in range(k_null)] for i in range(k_null)], dtype=object)
    y_int = [int(y_q[m] * DEN) for m in range(rc)]

    # Compute exact residual vector (scaled by DEN * k_den^2 * 3, to clear obj 1/3!)
    # Check obj_raw denominators: divide by 3!
    SCALE = DEN * k_den * k_den * 3
    KTFK_cache = {}
    res_int = [0] * (n_act + 1)
    for av in range(n_act):
        vid = inv_active[av]
        B = exact_KTFK_int(vid)
        KTFK_cache[vid] = B
        tr_term = int(np.sum(G_red_int * B)) * 3 # / (DEN * k_den^2 * 3)
        obj_term = int(obj_vec_q[av] * 3) * DEN * k_den * k_den
        eq_term = 0
        for m, d in enumerate(eq_list):
            if av in d:
                eq_term += int(d[av]) * y_int[m]
        eq_term *= k_den * k_den * 3
        res_int[av] = obj_term - eq_term + tr_term

    B0 = exact_KTFK_int(0)
    KTFK_cache[0] = B0
    tr0 = int(np.sum(G_red_int * B0)) * 3
    obj0 = int((obj_const - Fraction(4)) * 3) * DEN * k_den * k_den
    eq0 = sum(int(b_eq_list[m]) * y_int[m] for m in range(rc)) * k_den * k_den * 3
    res_int[n_act] = obj0 + eq0 + tr0
    print(f"  initial float max|res| = {max(abs(r)/SCALE for r in res_int):.3e}")

    # Solve exact rational system for ONLY piv_cols (125 x 125) over Q using flint/sympy/direct float-precond Gaussian elim!
    # Wait: use sympy Matrix on 125 x 125? Let's scale each row appropriately!
    # Unknowns delta_u[p] for p in piv_cols:
    #   if p < n_tri: delta_G_red[i,j] (rational, multiplying 3 * B[i,j] * (2 if i!=j else 1) / k_den^2)
    #   if p >= n_tri: delta_y[m] (rational, multiplying 3 * (-A[m,av] or b[m]))
    # Even simpler: solve in Python using Fraction? 125x125 Gauss-Jordan in sympy or fractions takes ~2s if sparse!
    # First solve float64 iteratively to get high-precision, wait: sympy LUsolve on 125x125 exact integers!
    # Better: pick piv_cols preferring y columns first + sparse diagonal/low-index G_red columns, so M_sub is super sparse!
    # Use float check that M_sub delta = -res keeps G_red strictly PD!
    M_sub_f = M_f_124[:, piv_cols]
    delta_f = np.linalg.solve(M_sub_f, np.array([-r/SCALE for r in res_int[:n_act]], dtype=float))
    G_test = np.array([[float(x) for x in row] for row in G_red_q])
    for idx_p, p in enumerate(piv_cols):
        if p < n_tri:
            i, j = tri_pairs[p]
            G_test[i, j] += delta_f[idx_p]
            G_test[j, i] += delta_f[idx_p] if i != j else 0.0
    print(f"  predicted delta max={np.max(np.abs(delta_f)):.3e}, predicted min_eig(G_red)={np.min(np.linalg.eigvalsh(G_test)):+.6f}")
    assert np.min(np.linalg.eigvalsh(G_test)) > 1e-5, "Predicted G_red not strictly PD! Increase DEN!"

    print("  Solving exact 124x124 rational system via sympy...", flush=True)
    rows_sp = []
    for av in range(n_act):
        vid = inv_active[av]
        B = KTFK_cache[vid]
        row = []
        for p in piv_cols:
            if p < n_tri:
                i, j = tri_pairs[p]
                coef = int(B[i, j]) * (2 if i != j else 1) * 3
                row.append(coef)
            else:
                m = p - n_tri
                coef = -int(eq_list[m].get(av, 0)) * k_den * k_den * 3
                row.append(coef)
        rows_sp.append(row)
    rhs_sp = sp_sym.Matrix([sp_sym.Rational(-r, DEN) for r in res_int[:n_act]])
    M_sp = sp_sym.Matrix(rows_sp)
    sol_sp = M_sp.LUsolve(rhs_sp)
    print(f"  EXACT rational solve done in {time.time()-t0:.2f}s!")

    # Apply exact rational correction to (G_red_q, y_q)
    for idx_p, p in enumerate(piv_cols):
        dp = Fraction(int(sol_sp[idx_p].p), int(sol_sp[idx_p].q))
        if p < n_tri:
            i, j = tri_pairs[p]
            G_red_q[i][j] += dp
            if i != j:
                G_red_q[j][i] += dp
        else:
            y_q[p - n_tri] += dp

    # Verify EXACT d_obj == 4!
    tr0_q = sum(G_red_q[i][j] * int(B0[i, j]) for i in range(k_null) for j in range(k_null)) / (k_den * k_den)
    d_obj_q = obj_const + sum(int(b_eq_list[m]) * y_q[m] for m in range(rc)) + tr0_q
    print(f"  EXACT d_obj_q = {d_obj_q} (expected 4)")
    assert d_obj_q == Fraction(4), f"d_obj_q != 4: {d_obj_q}"

    # Verify EXACT rational LDL^T positive definiteness of G_red_q!!
    ok_pd, d_list, L_mat = rational_ldlt(G_red_q)
    print(f"  EXACT rational LDL^T positive definite? {ok_pd} (k_null={k_null})")
    if ok_pd:
        print(f"  min d_j = {float(min(d_list)):.6e}, max d_j = {float(max(d_list)):.6e}")
    else:
        raise RuntimeError("G_red_q failed exact LDL^T! Try larger DEN!")

    # Construct exact Gram vectors v_j in Q^76 so that G* = sum_{j=0}^{k_null-1} d_j * v_j v_j^T!
    # Wait: G* = K G_red K^T = K L D L^T K^T = (K L) D (K L)^T!
    # So v_j = column j of (K_mat_q @ L_mat)!!
    KL = [[sum(K_mat_q[r][t] * L_mat[t][j] for t in range(k_null)) for j in range(k_null)] for r in range(nb)]
    gram_terms = []
    for j in range(k_null):
        dj = d_list[j]
        vj = [KL[r][j] for r in range(nb)]
        nz = [(r, f'{vj[r].numerator}/{vj[r].denominator}') for r in range(nb) if vj[r] != 0]
        gram_terms.append({'d': f'{dj.numerator}/{dj.denominator}', 'v': nz})

    # Convert kept_desc & y_q into JSON-serializable exact certificate!
    eq_cert = []
    for m, (desc, yv) in enumerate(zip(kept_desc, y_q)):
        if yv == 0: continue
        if desc[0] == 'sum':
            _, others, wa, wc = desc
            eq_cert.append({'type': 'sum', 'y': f'{yv.numerator}/{yv.denominator}',
                            'others': [[list(a[0]), a[1], list(a[2])] for a in others],
                            'wa': list(wa), 'wc': list(wc)})
        else:
            _, others, wa, wc, c = desc
            eq_cert.append({'type': 'z0', 'y': f'{yv.numerator}/{yv.denominator}',
                            'others': [[list(a[0]), a[1], list(a[2])] for a in others],
                            'wa': list(wa), 'wc': list(wc), 'c': list(c)})

    cert = {
        'basis': [[[[list(a[0]), a[1], list(a[2])] for a in pref], list(wa), list(wc)] for (pref, wa, wc) in basis]
    }
    cert['bound'] = '4'
    cert['gram_terms'] = gram_terms
    cert['eq_terms'] = eq_cert
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert_exact_4.json')
    with open(out_path, 'w') as f:
        json.dump(cert, f)
    print(f"Saved EXACT rational certificate to {out_path} ({os.path.getsize(out_path)} bytes), total_t={time.time()-t0:.2f}s")

if __name__ == '__main__':
    build_and_certify()
