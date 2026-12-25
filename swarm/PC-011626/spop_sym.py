import itertools
import time
from collections import defaultdict
import numpy as np
import scipy.sparse as sp
import cvxpy as cp

# ============================================================
# Symmetry-reduced (G48 orbits + H12 = S_3 x Z_2 Wedderburn blocks)
# exact state-polynomial SDP for PC-011626 (EJM bilocal witness)
# with Bob's EXACT 4-outcome projective algebra: M_0, M_1, M_2, M_3
# (equivalently B^y commuting involutions with B^1 B^2 B^3 = +I).
# ============================================================

MS = np.array([
    [+1, +1, +1],
    [+1, -1, -1],
    [-1, +1, -1],
    [-1, -1, +1],
], dtype=int)

def mul_word(w1, w2):
    out = list(w1)
    for x in w2:
        if out and out[-1] == x:
            out.pop()
        else:
            out.append(x)
    return tuple(out)

def rev_word(w):
    return w[::-1]

def build_group():
    G = []
    signs_list = [s for s in itertools.product([-1, 1], repeat=3) if s[0]*s[1]*s[2] == 1]
    for pi in itertools.permutations([0, 1, 2]):
        inv_pi = [0, 0, 0]
        for i, p in enumerate(pi):
            inv_pi[p] = i
        for s in signs_list:
            bmap = []
            for b in range(4):
                v = tuple(s[inv_pi[y]] * MS[b, inv_pi[y]] for y in range(3))
                bp = [k for k in range(4) if tuple(MS[k]) == v][0]
                bmap.append(bp)
            for sw in (False, True):
                G.append((pi, s, tuple(bmap), sw))
    return G

G48 = build_group()

# Stabilizer of b=0 in G48: s = (+1,+1,+1), all pi in S_3, sw in {False, True} -> order 12
H12 = [g for g in G48 if g[1] == (1, 1, 1)]
assert len(H12) == 12

def perm_sign(pi):
    inv = 0
    for i in range(3):
        for j in range(i+1, 3):
            if pi[i] > pi[j]:
                inv += 1
    return 1 if inv % 2 == 0 else -1

# Standard 2D orthogonal irrep of S_3 acting on (e1, e2, e3) with e1+e2+e3=0:
# Orthonormal basis of zero-sum plane: u1 = (1,-1,0)/sqrt(2), u2 = (1,1,-2)/sqrt(6)
_U_STD = np.array([
    [1/np.sqrt(2), 1/np.sqrt(6)],
    [-1/np.sqrt(2), 1/np.sqrt(6)],
    [0.0, -2/np.sqrt(6)],
], dtype=float) # columns are orthonormal

def s3_std_mat(pi):
    # P_pi[pi[i], i] = 1
    P = np.zeros((3, 3), dtype=float)
    for i in range(3):
        P[pi[i], i] = 1.0
    return _U_STD.T @ P @ _U_STD

def apply_g_to_word(g, w):
    pi, s, bmap, sw = g
    sgn = 1
    out = []
    for x in w:
        xi = x - 1
        out.append(pi[xi] + 1)
        sgn *= s[xi]
        if sw:
            sgn = -sgn
    return tuple(out), sgn

def apply_g_to_atom(g, atom):
    wa, bb, wc = atom
    pi, s, bmap, sw = g
    if sw:
        t_wa, s1 = apply_g_to_word(g, wc)
        t_wc, s2 = apply_g_to_word(g, wa)
    else:
        t_wa, s1 = apply_g_to_word(g, wa)
        t_wc, s2 = apply_g_to_word(g, wc)
    t_b = -1 if bb == -1 else bmap[bb]
    return (t_wa, t_b, t_wc), s1 * s2

def apply_h12_to_basis_elem(g, elem):
    """Apply g in H12 (s=(1,1,1), fixes b=0) to basis element (pref, wa, wc).
    pref is a tuple of atoms (uA, bb, uC). Returns (new_elem, sign).
    """
    pref, wa, wc = elem
    pi, s, bmap, sw = g
    sgn = 1
    new_pref = []
    for a in pref:
        na, sa = apply_g_to_atom(g, a)
        new_pref.append(na)
        sgn *= sa
    new_pref = tuple(sorted(new_pref))
    if sw:
        nwa, s1 = apply_g_to_word(g, wc)
        nwc, s2 = apply_g_to_word(g, wa)
    else:
        nwa, s1 = apply_g_to_word(g, wa)
        nwc, s2 = apply_g_to_word(g, wc)
    sgn *= s1 * s2
    return (new_pref, nwa, nwc), sgn

def build_irrep_projectors(basis):
    """Decompose span(basis) into 6 orthogonal blocks under H12 = S_3 x Z_2.
    For the 2D irrep 'std', only keep the (1,1) matrix-unit subspace (multiplicity space),
    which suffices identically for PSDness of any H12-invariant symmetric matrix!
    Returns list of (name, U) where U has shape (|basis|, k) with orthonormal columns.
    """
    nb = len(basis)
    idx_map = {e: i for i, e in enumerate(basis)}
    # Group basis into H12 orbits for tiny fast per-orbit decomposition!
    visited = [False] * nb
    blocks = {name: [] for name in ['triv+', 'triv-', 'sign+', 'sign-', 'std+', 'std-']}
    for start in range(nb):
        if visited[start]:
            continue
        # BFS orbit
        orbit = []
        queue = [start]
        visited[start] = True
        while queue:
            u = queue.pop()
            orbit.append(u)
            for g in H12:
                ne, _ = apply_h12_to_basis_elem(g, basis[u])
                if ne not in idx_map:
                    raise ValueError(f"Basis not H12-closed! Missing {ne} from {basis[u]}")
                v = idx_map[ne]
                if not visited[v]:
                    visited[v] = True
                    queue.append(v)
        orbit.sort()
        m = len(orbit)
        loc = {u: k for k, u in enumerate(orbit)}
        # Build representation matrices on this orbit (shape 12 x m x m)
        mats = []
        for g in H12:
            M = np.zeros((m, m), dtype=float)
            for k, u in enumerate(orbit):
                ne, sgn = apply_h12_to_basis_elem(g, basis[u])
                M[loc[idx_map[ne]], k] = sgn
            mats.append(M)
        # Build projectors for each of the 6 blocks
        for sw_sign_name, sw_sgn in [('+', 1), ('-', -1)]:
            P_triv = np.zeros((m, m))
            P_sign = np.zeros((m, m))
            P_std11 = np.zeros((m, m))
            for g, M in zip(H12, mats):
                pi, _, _, sw = g
                chi_sw = sw_sgn if sw else 1
                ps = perm_sign(pi)
                sm = s3_std_mat(pi)
                P_triv += (1.0/12.0) * chi_sw * M
                P_sign += (1.0/12.0) * chi_sw * ps * M
                P_std11 += (2.0/12.0) * chi_sw * sm[0, 0] * M
            for ir_name, P in [(f'triv{sw_sign_name}', P_triv),
                               (f'sign{sw_sign_name}', P_sign),
                               (f'std{sw_sign_name}', P_std11)]:
                P = 0.5 * (P + P.T)
                evals, evecs = np.linalg.eigh(P)
                keep = evals > 0.5
                if np.any(keep):
                    for col in evecs[:, keep].T:
                        blocks[ir_name].append((orbit, col))
    out = []
    for name, vecs in blocks.items():
        if not vecs:
            continue
        rows, cols, data = [], [], []
        for j, (orbit, col) in enumerate(vecs):
            for k, u in enumerate(orbit):
                if abs(col[k]) > 1e-13:
                    rows.append(u); cols.append(j); data.append(col[k])
        U = sp.csc_matrix((data, (rows, cols)), shape=(nb, len(vecs)))
        out.append((name, U))
    return out

def canon_single_lam(wA, b, wC, real_mode=False):
    if b is None:
        b = -1
    if b == -1:
        atoms = []
        if wA:
            wa = min(wA, rev_word(wA)) if real_mode else wA
            atoms.append((wa, -1, ()))
        if wC:
            wc = min(wC, rev_word(wC)) if real_mode else wC
            atoms.append(((), -1, wc))
        atoms.sort()
        return tuple(atoms)
    else:
        return ((wA, b, wC),)

_CANON_CACHE = {}

def canon_state_word(lams, wA, b, wC, real_mode=False, use_global_rev=True):
    if b is None:
        b = -1
    all_lams = [(a[0], -1 if a[1] is None else a[1], a[2]) for a in lams]
    if b != -1 or wA or wC:
        all_lams.extend(canon_single_lam(wA, b, wC, real_mode=real_mode))
    all_lams = [a for a in all_lams if (a[0] or a[1] != -1 or a[2])]
    if not all_lams:
        return (), 1
    ck = (tuple(sorted(all_lams)), real_mode, use_global_rev)
    if ck in _CANON_CACHE:
        return _CANON_CACHE[ck]

    best_key = None
    best_sgn = 1
    revs = (False, True) if use_global_rev else (False,)
    for g in G48:
        t_atoms = []
        sgn = 1
        for atom in ck[0]:
            na, sa = apply_g_to_atom(g, atom)
            t_atoms.append(na)
            sgn *= sa
        for rv in revs:
            if rv:
                r_atoms = [(rev_word(wa), bb, rev_word(wc)) for (wa, bb, wc) in t_atoms]
            else:
                r_atoms = t_atoms
            if real_mode:
                r_atoms = [
                    (min(wa, rev_word(wa)), -1, min(wc, rev_word(wc))) if bb == -1 else (wa, bb, wc)
                    for (wa, bb, wc) in r_atoms
                ]
            r_atoms_t = tuple(sorted(r_atoms))
            if best_key is None or r_atoms_t < best_key:
                best_key = r_atoms_t
                best_sgn = sgn
            elif r_atoms_t == best_key and sgn == -best_sgn:
                _CANON_CACHE[ck] = (None, 0)
                return None, 0
    _CANON_CACHE[ck] = (best_key, best_sgn)
    return best_key, best_sgn

def z0_linear_constraints_on_atom(wA, wC):
    out = []
    la, lc = len(wA), len(wC)
    if la == 0 and lc == 0:
        for y in range(3):
            out.append(tuple(int(MS[b, y]) for b in range(4)))
    elif la == 1 and lc == 0:
        x = wA[0] - 1
        out.append((1, 1, 1, 1))
        for y in range(3):
            if y != x:
                out.append(tuple(int(MS[b, y]) for b in range(4)))
    elif la == 0 and lc == 1:
        z = wC[0] - 1
        out.append((1, 1, 1, 1))
        for y in range(3):
            if y != z:
                out.append(tuple(int(MS[b, y]) for b in range(4)))
    elif la == 1 and lc == 1:
        x, z = wA[0] - 1, wC[0] - 1
        out.append((1, 1, 1, 1))
        for y in range(3):
            if len({x, y, z}) <= 2:
                out.append(tuple(int(MS[b, y]) for b in range(4)))
    return out

def solve_sym_sdp(basis, real_mode=False, use_Z0=True, extra_eq_level=0,
                  solver='CLARABEL', tol=1e-8, label='', verify_ejm=True,
                  max_iter=300, use_block_diag=True, include_b0_sum=False):
    """Solve H12-block-diagonalized state-poly SDP on the given H12-closed basis of block b=0."""
    t0 = time.time()
    nb = len(basis)
    _CANON_CACHE.clear()

    # Check H12 closure & build irrep projectors
    if use_block_diag:
        irreps = build_irrep_projectors(basis)
        block_sizes = [(nm, U.shape[1]) for nm, U in irreps]
    else:
        irreps = [('full', sp.eye(nb, format='csc'))]
        block_sizes = [('full', nb)]

    var_index = {(): 0}
    def get_var(key):
        vid = var_index.get(key)
        if vid is None:
            vid = len(var_index)
            var_index[key] = vid
        return vid

    # Assemble sparse moment matrix per variable id? No, assemble sparse COO (i, j, vid, sgn)
    # Better: group by vid -> sparse matrix F_vid, OR directly compute B_r(vid) = U_r^T F_vid U_r!
    # Wait: for fast assembly with nb <= 500, looping i<=j fills dict vid -> list of (i, j, sgn)!
    p_conj_words = []
    for (pref, wa, wc) in basis:
        pc = tuple((rev_word(a[0]), a[1], rev_word(a[2])) for a in pref)
        p_conj_words.append((pc, rev_word(wa), rev_word(wc)))

    # Accumulate matrix entries as vid -> (rows, cols, vals) (symmetric upper + lower!)
    # Even faster: accumulate per pair (i,j) with vid != None
    pair_entries = defaultdict(list) # vid -> [(i, j, sgn), ...]
    for i in range(nb):
        pc1, wa1r, wc1r = p_conj_words[i]
        for j in range(i, nb):
            p2, wa2, wc2 = basis[j]
            wa = mul_word(wa1r, wa2)
            wc = mul_word(wc1r, wc2)
            key, sgn = canon_state_word(pc1 + p2, wa, 0, wc, real_mode=real_mode)
            if key is None:
                continue
            vid = get_var(key)
            pair_entries[vid].append((i, j, sgn))

    # Build linear equalities on var_index
    eq_rows = []
    eq_rhs = []

    zero_vids = set()
    if use_Z0:
        for key, vid in var_index.items():
            for (wa, bb, wc) in key:
                if bb == -1 and ((len(wa) == 1 and len(wc) == 0) or (len(wa) == 0 and len(wc) == 1)):
                    zero_vids.add(vid)
                    break

    keys_snapshot = list(var_index.keys())
    sum_groups = set()
    z0_groups = set()
    for key in keys_snapshot:
        for idx, (wa, bb, wc) in enumerate(key):
            if bb != -1:
                others = key[:idx] + key[idx+1:]
                sum_groups.add((others, wa, wc))
                if use_Z0 and len(wa) <= 1 and len(wc) <= 1:
                    z0_groups.add((others, wa, wc))

    for (others, wa, wc) in sum_groups:
        lhs = defaultdict(int)
        all_present = True
        for b in range(4):
            k, sgn = canon_state_word(others, wa, b, wc, real_mode=real_mode)
            if k is not None:
                if k not in var_index:
                    all_present = False
                    break
                lhs[var_index[k]] += sgn
        if not all_present:
            continue
        kr, sr = canon_state_word(others, wa, -1, wc, real_mode=real_mode)
        diff = dict(lhs)
        if kr is not None:
            if kr not in var_index:
                get_var(kr)
            diff[var_index[kr]] = diff.get(var_index[kr], 0) - sr
        diff = {k: v for k, v in diff.items() if v != 0}
        if diff:
            eq_rows.append(diff); eq_rhs.append(0.0)

    # Extra Z=0 closure: also check atoms (wa, -1, wc) that factorize? Already done by canon!
    if use_Z0:
        for key, vid in var_index.items():
            for (wa, bb, wc) in key:
                if bb == -1 and ((len(wa) == 1 and len(wc) == 0) or (len(wa) == 0 and len(wc) == 1)):
                    zero_vids.add(vid)
                    break
        for (others, wa, wc) in z0_groups:
            for c in z0_linear_constraints_on_atom(wa, wc):
                row = defaultdict(int)
                all_present = True
                for b in range(4):
                    if c[b] == 0:
                        continue
                    k, sgn = canon_state_word(others, wa, b, wc, real_mode=real_mode)
                    if k is not None:
                        if k not in var_index:
                            all_present = False
                            break
                        row[var_index[k]] += c[b] * sgn
                if all_present:
                    row = {k: v for k, v in row.items() if v != 0}
                    if row:
                        eq_rows.append(row); eq_rhs.append(0.0)

    # Ensure objective variables exist
    obj_raw = defaultdict(float)
    for y in range(3):
        for b in range(4):
            k1, s1 = canon_state_word((), (), b, (y+1,), real_mode=real_mode)
            if k1 is not None:
                obj_raw[get_var(k1)] += (1.0/3.0) * MS[b, y] * s1
            k2, s2 = canon_state_word((), (y+1,), b, (), real_mode=real_mode)
            if k2 is not None:
                obj_raw[get_var(k2)] -= (1.0/3.0) * MS[b, y] * s2
    for x, y, z in itertools.permutations([0, 1, 2]):
        for b in range(4):
            k, sgn = canon_state_word((), (x+1,), b, (z+1,), real_mode=real_mode)
            if k is not None:
                obj_raw[get_var(k)] -= MS[b, y] * sgn

    nvar_all = len(var_index)
    # Substitute var[0] = 1 and var[zv] = 0!
    active_map = {} # old vid -> new vid
    n_act = 0
    for v in range(1, nvar_all):
        if v not in zero_vids:
            active_map[v] = n_act
            n_act += 1

    # Reduce eq_rows with substitution
    seen = set()
    r_idx, c_idx, vals, rhs_list = [], [], [], []
    rc = 0
    for row, rhs in zip(eq_rows, eq_rhs):
        new_rhs = rhs
        new_row = {}
        for v, coef in row.items():
            if v == 0:
                new_rhs -= coef
            elif v in zero_vids:
                continue
            else:
                new_row[active_map[v]] = coef
        new_row = {k: v for k, v in new_row.items() if abs(v) > 1e-13}
        if not new_row:
            if abs(new_rhs) > 1e-11:
                raise ValueError(f"Inconsistent eq: rhs={new_rhs}")
            continue
        nz = tuple(sorted(new_row.items()))
        scale = nz[0][1]
        sig = (tuple((k, round(v/scale, 10)) for k, v in nz), round(new_rhs/scale, 10))
        if sig in seen:
            continue
        seen.add(sig)
        for k, v in nz:
            r_idx.append(rc); c_idx.append(k); vals.append(float(v))
        rhs_list.append(float(new_rhs))
        rc += 1

    # Objective vector on active vars + constant
    obj_const = obj_raw.get(0, 0.0)
    obj_vec = np.zeros(n_act)
    for v, coef in obj_raw.items():
        if v in active_map:
            obj_vec[active_map[v]] = coef

    # Optional: verify EJM feasibility before solving!
    if verify_ejm:
        sx = np.array([[0,1],[1,0]], dtype=complex)
        sy = np.array([[0,-1j],[1j,0]], dtype=complex)
        sz = np.array([[1,0],[0,-1]], dtype=complex)
        paulis = [sx, sy, sz]
        psi_m = np.array([0, 1, -1, 0], dtype=complex) / np.sqrt(2)
        rho_s = np.outer(psi_m, psi_m.conj())
        rho_ejm = np.kron(rho_s, rho_s)
        def bloch_ket(v):
            v = np.array(v, dtype=float); v /= np.linalg.norm(v)
            eta = v[2]; phi = np.arctan2(v[1], v[0])
            return np.array([np.sqrt((1+eta)/2)*np.exp(-1j*phi/2),
                             np.sqrt((1-eta)/2)*np.exp(1j*phi/2)], dtype=complex)
        M_ejm = []
        for m in MS:
            vp, vm = bloch_ket(m), bloch_ket(-m)
            pb = ((np.sqrt(3)+1)/(2*np.sqrt(2)))*np.kron(vp, vm) + ((np.sqrt(3)-1)/(2*np.sqrt(2)))*np.kron(vm, vp)
            M_ejm.append(np.outer(pb, pb.conj()))
        I4 = np.eye(4, dtype=complex); I2 = np.eye(2, dtype=complex)
        def wop(w):
            r = I2
            for idx in w: r = r @ paulis[idx-1]
            return r
        def eat(a):
            wa, bb, wc = a
            opB = I4 if bb == -1 else M_ejm[bb]
            return np.trace(rho_ejm @ np.kron(np.kron(wop(wa), opB), wop(wc)))
        ejm_vals = np.zeros(n_act)
        for key, vid in var_index.items():
            if vid in active_map:
                val = 1.0 + 0j
                for a in key:
                    val *= eat(a)
                ejm_vals[active_map[vid]] = val.real
        if rc > 0:
            Ae = sp.csc_matrix((vals, (r_idx, c_idx)), shape=(rc, n_act))
            max_eq_res = np.max(np.abs(Ae @ ejm_vals - np.array(rhs_list)))
        else:
            max_eq_res = 0.0
        ejm_obj = obj_const + obj_vec @ ejm_vals
        # Also verify EJM moments satisfy every irrep block PSD!
        if max_eq_res > 1e-10 or abs(ejm_obj - 4.0) > 1e-10:
            print(f"  [WARN EJM CHECK] max_eq_res={max_eq_res:.3e}, ejm_obj={ejm_obj:.8f} (real_mode={real_mode})")

    # Build CVXPY problem with Wedderburn block matrices!
    # For each active var v (plus constant v=0!), compute B_r = U_r^T F_v U_r (symmetrized).
    # Efficiently: build dense/sparse F_v via COO -> matrix mul U_r^T F_v U_r!
    # Wait: for fast assembly, build M_full as list of (vid, sym_mat) entries?
    # Better: build sparse P_r (k_r^2 x n_act) and const_r (k_r x k_r)!
    t_asm = time.time()
    # Map basis entries to active variables + constant
    # Build one sparse CSC per irrep block mapping [1; x_act] -> vec(B_r)
    x_act = cp.Variable(n_act) if n_act > 0 else None
    constraints = []
    if rc > 0 and n_act > 0:
        A_eq = sp.csc_matrix((vals, (r_idx, c_idx)), shape=(rc, n_act))
        constraints.append(A_eq @ x_act == np.array(rhs_list))

    # Build matrices F_v sparsely once, only for vids in {0} U active_map!
    used_vids = [0] + [v for v in range(1, nvar_all) if v in active_map and v in pair_entries]
    # Fast transform: compute U_r^T F_v U_r for each r and each v using pre-extracted dense U_r arrays!
    U_dense = [(nm, U.toarray()) for nm, U in irreps]
    block_consts = [np.zeros((U.shape[1], U.shape[1])) for _, U in U_dense]
    block_triples = [([], [], []) for _ in U_dense] # (row_flat, col_act, val)

    # For each vid in pair_entries:
    for vid, plist in pair_entries.items():
        if vid in zero_vids:
            continue
        # Build sparse sym matrix F (or just loop small plist directly into U^T F U!)
        ii = np.array([t[0] for t in plist], dtype=np.int32)
        jj = np.array([t[1] for t in plist], dtype=np.int32)
        ss = np.array([t[2] for t in plist], dtype=np.float64)
        # Note: for i != j, add both (i,j) and (j,i)
        mask = (ii != jj)
        rows_f = np.concatenate([ii, jj[mask]])
        cols_f = np.concatenate([jj, ii[mask]])
        data_f = np.concatenate([ss, ss[mask]])
        # F_v @ U_r directly using CSR!
        F_v = sp.csr_matrix((data_f, (rows_f, cols_f)), shape=(nb, nb))
        for ri, (_, U) in enumerate(U_dense):
            # Only touch nonzero rows/cols of F_v!
            B = U.T @ (F_v @ U)
            B = 0.5 * (B + B.T)
            if vid == 0:
                block_consts[ri] += B
            else:
                av = active_map[vid]
                kr = U.shape[1]
                # Store nonzeros in flattened C order
                nzr, nzc = np.nonzero(np.abs(B) > 1e-13)
                if len(nzr) > 0:
                    flat = (nzr * kr + nzc).tolist()
                    block_triples[ri][0].extend(flat)
                    block_triples[ri][1].extend([av] * len(flat))
                    block_triples[ri][2].extend(B[nzr, nzc].tolist())

    B_vars = []
    for ri, (nm, U) in enumerate(U_dense):
        kr = U.shape[1]
        C0 = block_consts[ri]
        rf, ca, vv = block_triples[ri]
        B_var = cp.Variable((kr, kr), PSD=True)
        if vv:
            P = sp.csc_matrix((vv, (rf, ca)), shape=(kr * kr, n_act))
            constraints.append(cp.vec(B_var, order='C') == C0.reshape(-1) + P @ x_act)
        else:
            constraints.append(B_var == C0)
        B_vars.append((nm, B_var))

    if verify_ejm and n_act > 0:
        min_ejm_eig = 1e9
        for ri, (nm, U) in enumerate(U_dense):
            kr = U.shape[1]
            rf, ca, vv = block_triples[ri]
            mat = block_consts[ri].copy().reshape(-1)
            if vv:
                P = sp.csc_matrix((vv, (rf, ca)), shape=(kr * kr, n_act))
                mat += P @ ejm_vals
            mat = mat.reshape(kr, kr)
            me = np.min(np.linalg.eigvalsh(0.5*(mat+mat.T)))
            min_ejm_eig = min(min_ejm_eig, me)
        if min_ejm_eig < -1e-9:
            print(f"  [WARN EJM EIG] min_ejm_eig={min_ejm_eig:.3e} (real_mode={real_mode})")
        else:
            print(f"  [EJM OK] max_eq_res={max_eq_res:.2e}, obj={ejm_obj:.8f}, min_block_eig={min_ejm_eig:+.2e}")

    obj_expr = obj_const + (obj_vec @ x_act if n_act > 0 else 0.0)
    prob = cp.Problem(cp.Maximize(obj_expr), constraints)
    t1 = time.time()
    print(f"[{label}] |basis|={nb}, blocks={block_sizes}, n_act={n_act}, n_eq={rc}, asm_t={t1-t0:.2f}s", flush=True)
    opts = {}
    if solver == 'CLARABEL':
        opts = dict(tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=max_iter)
    elif solver == 'SCS':
        opts = dict(eps=tol, max_iters=100000)
    prob.solve(solver=solver, **opts)
    print(f"  STATUS={prob.status}, OPT={prob.value:.10f}, solve_t={time.time()-t1:.2f}s, total_t={time.time()-t0:.2f}s", flush=True)
    return prob.value, prob, x_act, var_index, active_map, B_vars

# Helper generators for H12-closed bases!
def gen_words(max_len):
    wb = {0: [()]}
    for L in range(1, max_len + 1):
        wb[L] = [w + (g,) for w in wb[L-1] for g in (1,2,3) if not w or w[-1] != g]
    return wb

def basis_deg(max_op_deg, lam_atoms=(), max_prod=0, max_tot_deg=None, extra_items=()):
    """Build H12-closed basis: (pref, wa, wc) with len(wa)+len(wc) <= max_op_deg (and pref from lam_atoms)."""
    wb = gen_words(max_op_deg)
    all_w = [w for L in range(max_op_deg + 1) for w in wb[L]]
    if max_tot_deg is None:
        max_tot_deg = max_op_deg
    # Build prefixes closed under H12
    prefs = {()}
    lam_set = sorted(set(lam_atoms))
    if max_prod >= 1:
        for a in lam_set:
            prefs.add((a,))
    if max_prod >= 2:
        for i in range(len(lam_set)):
            for j in range(i, len(lam_set)):
                prefs.add(tuple(sorted((lam_set[i], lam_set[j]))))
    # Close prefs under H12
    basis = set()
    for p in prefs:
        dp = sum(len(a[0]) + len(a[2]) + (1 if a[1] != -1 else 0) for a in p)
        for wa in all_w:
            for wc in all_w:
                if dp + len(wa) + len(wc) <= max_tot_deg:
                    basis.add((p, wa, wc))
    for item in extra_items:
        basis.add(item)
    # Force exact H12 closure
    changed = True
    while changed:
        changed = False
        new_items = set()
        for e in basis:
            for g in H12:
                ne, _ = apply_h12_to_basis_elem(g, e)
                if ne not in basis:
                    new_items.add(ne)
        if new_items:
            basis |= new_items
            changed = True
    return sorted(basis)

if __name__ == '__main__':
    wb2 = gen_words(2)
    wb3 = gen_words(3)
    # Scalar atoms of degree 2 on A and C (nonzero under Z=0!)
    lam_deg2_AC = [((w, -1, ())) for w in wb2[2]] + [((), -1, w) for w in wb2[2]]
    lam_deg3_chiral = [((1,2,3),-1,()), ((3,2,1),-1,()), ((), -1, (1,2,3)), ((), -1, (3,2,1))]
    lam_deg1_M = [((x,), b, ()) for x in (1,2,3) for b in range(4)] + [((), b, (z,)) for z in (1,2,3) for b in range(4)]
    lam_deg2_M = [((x,), b, (z,)) for x in (1,2,3) for z in (1,2,3) for b in range(4) if x != z]

    # Run a fast, sharp progression!
    # 1. d_op=3, no lam (complex & real)
    b3 = basis_deg(3)
    solve_sym_sdp(b3, real_mode=False, label='d3_nolam_C')
    solve_sym_sdp(b3, real_mode=True, label='d3_nolam_R')

    # 2. d_op=2 + lam_deg2_AC + lam_deg3_chiral (tot<=4? keep selective!)
    b2_lam2 = basis_deg(2, lam_atoms=lam_deg2_AC, max_prod=1, max_tot_deg=3)
    solve_sym_sdp(b2_lam2, real_mode=False, label='d2_lam2_tot3_C')
    solve_sym_sdp(b2_lam2, real_mode=True, label='d2_lam2_tot3_R')

    # 3. d_op=3 + lam_deg2_AC on deg<=1 words (adds λ(a_1 a_2) * {1, a_i, c_j}!)
    extra_3 = []
    for a in lam_deg2_AC:
        for w in [()] + [(1,),(2,),(3,)]:
            extra_3.append(((a,), w, ()))
            extra_3.append(((a,), (), w))
    b3_lam2 = basis_deg(3, extra_items=extra_3)
    solve_sym_sdp(b3_lam2, real_mode=False, label='d3_lam2w1_C')
    solve_sym_sdp(b3_lam2, real_mode=True, label='d3_lam2w1_R')

    # 4. d_op=3 + lam_deg3_chiral on {1, a_i, c_j} + lam_deg1_M on {1}!
    extra_3c = []
    for a in lam_deg3_chiral:
        extra_3c.append(((a,), (), ()))
        for x in (1,2,3):
            extra_3c.append(((a,), (x,), ()))
            extra_3c.append(((a,), (), (x,)))
    for a in lam_deg1_M:
        extra_3c.append(((a,), (), ()))
    b3_ch = basis_deg(3, extra_items=extra_3 + extra_3c)
    solve_sym_sdp(b3_ch, real_mode=False, label='d3_lam23M_C')
    solve_sym_sdp(b3_ch, real_mode=True, label='d3_lam23M_R')
