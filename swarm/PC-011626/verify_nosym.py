import itertools, time
from collections import defaultdict
import numpy as np
import scipy.sparse as sp
import cvxpy as cp

# ============================================================
# ZERO-SYMMETRY, COMPLEX HERMITIAN independent verification SDP
# for PC-011626: NO G48 symmetry, NO H12 block-diag, NO global rev!
# Uses Bob's EXACT 4-outcome projective algebra M_0, M_1, M_2, M_3.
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
        if out and out[-1] == x: out.pop()
        else: out.append(x)
    return tuple(out)

def rev_word(w):
    return w[::-1]

def gen_words(max_len):
    wb = {0: [()]}
    for L in range(1, max_len + 1):
        wb[L] = [w + (g,) for w in wb[L-1] for g in (1,2,3) if not w or w[-1] != g]
    return wb

def canon_no_sym(lams, wa, bb, wc):
    """ZERO symmetry, ZERO conjugation averaging! ONLY exact bilocal factorization
    lambda(wA wC) = lambda(wA) lambda(wC) and L(s * v) = L(s * lambda(v))."""
    atoms = list(lams)
    if bb == -1:
        if wa: atoms.append((wa, -1, ()))
        if wc: atoms.append(((), -1, wc))
    else:
        atoms.append((wa, bb, wc))
    atoms = [a for a in atoms if a[0] or a[1] != -1 or a[2]]
    atoms.sort()
    return tuple(atoms)

def conj_key(key):
    return tuple(sorted((rev_word(wa), bb, rev_word(wc)) for (wa, bb, wc) in key))

def z0_linear_constraints_on_atom(wA, wC):
    out = []
    la, lc = len(wA), len(wC)
    if la == 0 and lc == 0:
        for y in range(3): out.append(tuple(int(MS[b, y]) for b in range(4)))
    elif la == 1 and lc == 0:
        x = wA[0] - 1
        out.append((1, 1, 1, 1))
        for y in range(3):
            if y != x: out.append(tuple(int(MS[b, y]) for b in range(4)))
    elif la == 0 and lc == 1:
        z = wC[0] - 1
        out.append((1, 1, 1, 1))
        for y in range(3):
            if y != z: out.append(tuple(int(MS[b, y]) for b in range(4)))
    elif la == 1 and lc == 1:
        x, z = wA[0] - 1, wC[0] - 1
        out.append((1, 1, 1, 1))
        for y in range(3):
            if len({x, y, z}) <= 2: out.append(tuple(int(MS[b, y]) for b in range(4)))
    return out

def solve_nosym_complex(d_op=2, lam_deg2=True, max_tot_deg=3, use_Z0=True):
    t0 = time.time()
    wb = gen_words(d_op)
    all_w = [w for L in range(d_op + 1) for w in wb[L]]
    prefs = [()]
    if lam_deg2:
        wb2 = gen_words(2)
        for w in wb2[2]:
            prefs.append(((w, -1, ()),))
            prefs.append((((), -1, w),))
    basis = []
    for p in prefs:
        dp = sum(len(a[0]) + len(a[2]) for a in p)
        for wa in all_w:
            for wc in all_w:
                if dp + len(wa) + len(wc) <= max_tot_deg:
                    basis.append((p, wa, wc))
    nb = len(basis)
    print(f"[NO-SYM COMPLEX] |basis|={nb} x 4 blocks, |prefs|={len(prefs)}")

    # Complex variables: split into real variables x_re, x_im!
    # For each canonical key K: let Kc = conj_key(K).
    # Choose canonical pair rep = min(K, Kc).
    # If K == Kc: real var only (im = 0).
    # If K != Kc: re var (same for K and Kc), im var (+im for K=rep, -im for K=Kc).
    key_to_var = {} # key -> (re_idx, im_idx, im_sgn)  (re_idx=-1 means const 1, im_idx=-1 means 0)
    re_list = []
    im_list = []
    def register_key(k):
        if k in key_to_var:
            return key_to_var[k]
        if k == ():
            key_to_var[k] = (-1, -1, 0)
            return key_to_var[k]
        kc = conj_key(k)
        if k == kc:
            ri = len(re_list); re_list.append(k)
            key_to_var[k] = (ri, -1, 0)
        else:
            rep = min(k, kc); oth = max(k, kc)
            ri = len(re_list); re_list.append(rep)
            ii = len(im_list); im_list.append(rep)
            key_to_var[rep] = (ri, ii, +1)
            key_to_var[oth] = (ri, ii, -1)
        return key_to_var[k]

    # Collect entries for 4 blocks b = 0, 1, 2, 3
    # M_b is Hermitian: store upper triangle i <= j
    block_entries = [[] for _ in range(4)]
    for b in range(4):
        for i in range(nb):
            p1, wa1, wc1 = basis[i]
            p1c = tuple((rev_word(a[0]), a[1], rev_word(a[2])) for a in p1)
            wa1r, wc1r = rev_word(wa1), rev_word(wc1)
            for j in range(i, nb):
                p2, wa2, wc2 = basis[j]
                wa = mul_word(wa1r, wa2)
                wc = mul_word(wc1r, wc2)
                k = canon_no_sym(p1c + p2, wa, b, wc)
                ri, ii, isgn = register_key(k)
                block_entries[b].append((i, j, ri, ii, isgn))

    # Collect sum_b and Z=0 equations (on both real and imag parts!)
    eqs_re, rhs_re = [], []
    eqs_im, rhs_im = [], []
    all_keys = list(key_to_var.keys())
    sum_groups = set()
    z0_groups = set()
    for k in all_keys:
        for idx, (wa, bb, wc) in enumerate(k):
            if bb != -1:
                others = k[:idx] + k[idx+1:]
                sum_groups.add((others, wa, wc))
                if use_Z0 and len(wa) <= 1 and len(wc) <= 1:
                    z0_groups.add((others, wa, wc))

    def add_complex_eq(coeff_by_key):
        # sum_{k} c_k * L(k) = 0 -> real and imag eqs
        er, ei = defaultdict(float), defaultdict(float)
        rr, ri_rhs = 0.0, 0.0
        for k, c in coeff_by_key.items():
            if c == 0: continue
            r_id, i_id, isgn = register_key(k)
            if r_id == -1:
                rr -= c
            else:
                er[r_id] += c
            if i_id != -1:
                ei[i_id] += c * isgn
        er = {a: v for a, v in er.items() if abs(v) > 1e-13}
        ei = {a: v for a, v in ei.items() if abs(v) > 1e-13}
        if er or abs(rr) > 1e-13:
            eqs_re.append(er); rhs_re.append(rr)
        if ei or abs(ri_rhs) > 1e-13:
            eqs_im.append(ei); rhs_im.append(ri_rhs)

    for (others, wa, wc) in sum_groups:
        ks = [canon_no_sym(others, wa, b, wc) for b in range(4)]
        if all(kk in key_to_var for kk in ks):
            d = defaultdict(float)
            for kk in ks: d[kk] += 1.0
            kr = canon_no_sym(others, wa, -1, wc)
            d[kr] -= 1.0
            add_complex_eq(d)

    if use_Z0:
        for (others, wa, wc) in z0_groups:
            for c in z0_linear_constraints_on_atom(wa, wc):
                ks = [canon_no_sym(others, wa, b, wc) for b in range(4)]
                if all(c[b] == 0 or ks[b] in key_to_var for b in range(4)):
                    d = defaultdict(float)
                    for b in range(4):
                        if c[b] != 0: d[ks[b]] += float(c[b])
                    add_complex_eq(d)
        # Also any key with (wa,-1,()) len=1 or ((),-1,wc) len=1 is 0!
        for k in list(key_to_var.keys()):
            for (wa, bb, wc) in k:
                if bb == -1 and ((len(wa)==1 and len(wc)==0) or (len(wa)==0 and len(wc)==1)):
                    add_complex_eq({k: 1.0})
                    break

    # Objective S/3 - T (real!)
    obj_d = defaultdict(float)
    for y in range(3):
        for b in range(4):
            obj_d[canon_no_sym((), (), b, (y+1,))] += (1.0/3.0) * MS[b, y]
            obj_d[canon_no_sym((), (y+1,), b, ())] -= (1.0/3.0) * MS[b, y]
    for x, y, z in itertools.permutations([0,1,2]):
        for b in range(4):
            obj_d[canon_no_sym((), (x+1,), b, (z+1,))] -= MS[b, y]
    nre, nim = len(re_list), len(im_list)
    nvar = nre + nim
    obj_vec = np.zeros(nvar)
    for k, c in obj_d.items():
        r_id, i_id, isgn = register_key(k)
        assert r_id >= 0 and i_id == -1
        obj_vec[r_id] += c

    # Build CVXPY problem with 4 REALIFIED 2*nb x 2*nb PSD blocks [[R, -I], [I, R]] >= 0!
    x = cp.Variable(nvar)
    constraints = []
    rows_e, cols_e, data_e, rhss = [], [], [], []
    seen = set()
    rc = 0
    for er, rr in zip(eqs_re, rhs_re):
        nz = tuple(sorted((a, v) for a, v in er.items()))
        if not nz: continue
        sig = ('r', tuple((a, round(v/nz[0][1], 9)) for a, v in nz), round(rr/nz[0][1], 9))
        if sig in seen: continue
        seen.add(sig)
        for a, v in nz:
            rows_e.append(rc); cols_e.append(a); data_e.append(v)
        rhss.append(rr); rc += 1
    for ei, ri_rhs in zip(eqs_im, rhs_im):
        nz = tuple(sorted((nre + a, v) for a, v in ei.items()))
        if not nz: continue
        sig = ('i', tuple((a, round(v/nz[0][1], 9)) for a, v in nz), round(ri_rhs/nz[0][1], 9))
        if sig in seen: continue
        seen.add(sig)
        for a, v in nz:
            rows_e.append(rc); cols_e.append(a); data_e.append(v)
        rhss.append(ri_rhs); rc += 1
    if rc > 0:
        constraints.append(sp.csc_matrix((data_e, (rows_e, cols_e)), shape=(rc, nvar)) @ x == np.array(rhss))

    # Each complex Hermitian M_b = R_b + i I_b >= 0 <=> [[R_b, -I_b],[I_b, R_b]] >= 0
    N2 = 2 * nb
    for b in range(4):
        rf, ca, vv = [], [], []
        c0 = np.zeros((N2, N2))
        for (i, j, r_id, i_id, isgn) in block_entries[b]:
            if r_id == -1:
                c0[i, j] += 1.0; c0[i+nb, j+nb] += 1.0
                if i != j:
                    c0[j, i] += 1.0; c0[j+nb, i+nb] += 1.0
            else:
                rf.extend([i*N2+j, (i+nb)*N2+(j+nb)]); ca.extend([r_id, r_id]); vv.extend([1.0, 1.0])
                if i != j:
                    rf.extend([j*N2+i, (j+nb)*N2+(i+nb)]); ca.extend([r_id, r_id]); vv.extend([1.0, 1.0])
            if i_id != -1:
                s = float(isgn); vidx = nre + i_id
                # -I at (i, j+nb), +I at (i+nb, j)
                rf.extend([i*N2+(j+nb), (i+nb)*N2+j]); ca.extend([vidx, vidx]); vv.extend([-s, s])
                if i != j:
                    # I[j,i] = -I[i,j] => -I[j,i] = +s at (j, i+nb), I[j,i] = -s at (j+nb, i)
                    rf.extend([j*N2+(i+nb), (j+nb)*N2+i]); ca.extend([vidx, vidx]); vv.extend([s, -s])
        # Use complex Hermitian variable directly if small, or realified PSD!
        Mb = cp.Variable((N2, N2), PSD=True)
        P = sp.csc_matrix((vv, (rf, ca)), shape=(N2*N2, nvar))
        constraints.append(cp.vec(Mb, order='C') == c0.reshape(-1) + P @ x)

    prob = cp.Problem(cp.Maximize(obj_vec @ x), constraints)
    print(f"  nre={nre}, nim={nim}, n_eq={rc}, 4 blocks of {N2}x{N2}, asm_t={time.time()-t0:.2f}s", flush=True)
    t1 = time.time()
    prob.solve(solver='CLARABEL', tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200)
    print(f"  STATUS={prob.status}, OPT={prob.value:.10f}, solve_t={time.time()-t1:.2f}s", flush=True)
    return prob.value

if __name__ == '__main__':
    # Use small d_op=2, lam_deg2=True, max_tot_deg=2? First try max_tot_deg=2 (only lam2*1 + deg<=2), then 3!
    # Wait: d_op=2, |words|<=2 is 1+3+6=10, |wA|+|wC|<=2 is 1+6+21=28; with lam2 (12 prefs) max_tot_deg=3: 28 + 12*7 = 112 (so N2=224 too big!).
    # Instead use exact same basis size as d2_lam2_tot3_C: only use ((), -1, w) and (w, -1, ()) with |wA|+|wC|<=1, Wait: in d2_lam2_tot3_C:
    #   nb = 28 + 12*7 = 112? Wait: why was nb=148 in d2_lam2_tot3_C?! Because 12 prefs * 10? Let's check!
    #   With 12 prefs * 7 = 84 + 64? Wait: d2_lam2_tot3_C had basis_deg(2, ..., max_tot_deg=3) -> wA,wC with |wA|+|wC|<=2 (28) + 12*(1+3+3)=84 = 112? Wait why 148?
    #   Oh! 12 * 10? No, for dp=2, max_tot_deg=3 allows len(wa)+len(wc)<=1 (7 terms). For dp=0, max_tot_deg=3 allowed len(wa)+len(wc)<=3 (88? No, 1+6+21+60=88!)! 88 + 12*5? 12*(1+6)=84? Wait: 64 + 84 = 148! Because max_op_deg=2 only has |wA|<=2, |wC|<=2, |wA|+|wC|<=3 (64 terms)!
    # So to keep N2 tiny in NO-SYM verification, test smaller subset FIRST: only wA,wC with |wA|+|wC|<=2 and prefs=lam_deg2 on {1}!
    # Actually 4 blocks of 2*(28+12*1)=80 fits easily in SCS/CLARABEL? Let's check!
    solve_nosym_complex(d_op=2, lam_deg2=True, max_tot_deg=2, use_Z0=True)
