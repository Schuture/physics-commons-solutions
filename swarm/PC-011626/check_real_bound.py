"""Verify real-quantum-theory upper bound S_TGB_real < 4 independently:
1. Check d2_lam2_tot3_R and d3_lam23M_R against 10 random REAL bilocal strategies
   (d=2, 3, 4) with brute-force G48 averaging.
2. Solve ZERO-SYMMETRY REAL SDP on op2+lam2_w0 to cross-check spop_sym real_mode=True.
3. Also test higher REAL SDP level to see how tight the real bound gets!
"""
import os, sys, itertools, time
from collections import defaultdict
import numpy as np
import scipy.sparse as sp
import cvxpy as cp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spop_sym as ss

def rand_orth(d, rng):
    Z = rng.normal(size=(d, d))
    Q, R = np.linalg.qr(Z)
    return Q @ np.diag(np.sign(np.diag(R)))

def rand_real_inv(d, r, rng):
    Q = rand_orth(d, rng)
    return Q @ np.diag([1.0]*r + [-1.0]*(d-r)) @ Q.T

def rand_real_bilocal(dA, dC, rng):
    psi1 = rng.normal(size=dA*dA); psi1 /= np.linalg.norm(psi1)
    psi2 = rng.normal(size=dC*dC); psi2 /= np.linalg.norm(psi2)
    rho = np.kron(np.outer(psi1, psi1), np.outer(psi2, psi2))
    A = [rand_real_inv(dA, int(rng.integers(1, dA)), rng) for _ in range(3)]
    C = [rand_real_inv(dC, int(rng.integers(1, dC)), rng) for _ in range(3)]
    dB = dA * dC
    QB = rand_orth(dB, rng)
    cuts = sorted(rng.choice(range(1, dB), size=3, replace=False)) if dB > 4 else [1,2,3]
    groups = [range(0, cuts[0]), range(cuts[0], cuts[1]), range(cuts[1], cuts[2]), range(cuts[2], dB)]
    M = [sum(np.outer(QB[:, k], QB[:, k]) for k in gr) for gr in groups]
    return rho, A, C, M, dA, dB, dC

def check_real_on_random(basis, label):
    rng = np.random.default_rng(123)
    nb = len(basis)
    irreps = ss.build_irrep_projectors(basis)
    U_dense = [(nm, U.toarray()) for nm, U in irreps]
    ss._CANON_CACHE.clear()
    for trial, (dA, dC) in enumerate([(2,2), (2,3), (3,3), (2,4), (4,2)]):
        rho, A, C, M, dA, dB, dC = rand_real_bilocal(dA, dC, rng)
        IB = np.eye(dB)
        def wop(ops, w):
            r = np.eye(ops[0].shape[0])
            for i in w: r = r @ ops[i-1]
            return r
        cache = {}
        def av(a):
            if a not in cache:
                wa, bb, wc = a
                cache[a] = float(np.trace(rho @ np.kron(np.kron(wop(A, wa), IB if bb==-1 else M[bb]), wop(C, wc))))
            return cache[a]
        def g48(atoms):
            tot = 0.0
            for g in ss.G48:
                sg = 1; v = 1.0
                for a in atoms:
                    na, sa = ss.apply_g_to_atom(g, a)
                    sg *= sa; v *= av(na)
                tot += sg * v
            return tot / 48.0
        M0 = np.zeros((nb, nb))
        max_err = 0.0
        for i, (p1, wa1, wc1) in enumerate(basis):
            p1c = tuple((ss.rev_word(a[0]), a[1], ss.rev_word(a[2])) for a in p1)
            wa1r, wc1r = ss.rev_word(wa1), ss.rev_word(wc1)
            for j in range(i, nb):
                p2, wa2, wc2 = basis[j]
                wa = ss.mul_word(wa1r, wa2); wc = ss.mul_word(wc1r, wc2)
                val = g48(p1c + p2 + ((wa, 0, wc),))
                M0[i, j] = M0[j, i] = val
                if trial == 0:
                    k, sgn = ss.canon_state_word(p1c + p2, wa, 0, wc, real_mode=True)
                    cval = 0.0 if k is None else sgn * g48(k)
                    max_err = max(max_err, abs(val - cval))
        min_eig = min(float(np.min(np.linalg.eigvalsh(U.T @ M0 @ U))) for _, U in U_dense)
        if trial == 0:
            print(f"[{label}] trial 0 ({dA}x{dC}): canon_real vs brute G48 max_err={max_err:.3e}, min_eig={min_eig:+.2e}")
        else:
            print(f"[{label}] trial {trial} ({dA}x{dC}): min_eig={min_eig:+.2e}")
        assert max_err < 1e-13 and min_eig > -1e-12

def solve_nosym_real_op2_lam2():
    t0 = time.time()
    wb = ss.gen_words(2)
    all_w = [w for L in range(3) for w in wb[L]]
    prefs = [()] + [((w, -1, ()),) for w in wb[2]] + [(((), -1, w),) for w in wb[2]]
    basis = [(p, wa, wc) for p in prefs for wa in all_w for wc in all_w
             if sum(len(a[0])+len(a[2]) for a in p) + len(wa) + len(wc) <= 2]
    nb = len(basis)
    def canon_r(atoms):
        out = []
        for (wa, bb, wc) in atoms:
            if bb == -1:
                if wa: out.append((min(wa, ss.rev_word(wa)), -1, ()))
                if wc: out.append(((), -1, min(wc, ss.rev_word(wc))))
            else:
                out.append((wa, bb, wc))
        out.sort()
        return tuple(out)
    def rev_k(k):
        return canon_r([(ss.rev_word(a[0]), a[1], ss.rev_word(a[2])) for a in k])
    k2v = {(): -1}; nvar = 0
    def reg(k):
        nonlocal nvar
        k = min(k, rev_k(k))
        if k not in k2v: k2v[k] = nvar; nvar += 1
        return k2v[k]
    blocks = [[] for _ in range(4)]
    for b in range(4):
        for i, (p1, wa1, wc1) in enumerate(basis):
            p1c = tuple((ss.rev_word(a[0]), a[1], ss.rev_word(a[2])) for a in p1)
            wa1r, wc1r = ss.rev_word(wa1), ss.rev_word(wc1)
            for j in range(i, nb):
                p2, wa2, wc2 = basis[j]
                k = canon_r(p1c + p2 + ((ss.mul_word(wa1r, wa2), b, ss.mul_word(wc1r, wc2)),))
                blocks[b].append((i, j, reg(k)))
    # sum & z0 eqs
    all_k = list(k2v.keys())
    sg, zg = set(), set()
    for k in all_k:
        for idx, (wa, bb, wc) in enumerate(k):
            if bb != -1:
                oth = k[:idx] + k[idx+1:]
                sg.add((oth, wa, wc))
                if len(wa)<=1 and len(wc)<=1: zg.add((oth, wa, wc))
    eqs, rhss = [], []
    def addeq(d):
        er = defaultdict(float); rhs = 0.0
        for k, v in d.items():
            if v == 0: continue
            vid = reg(k)
            if vid == -1: rhs -= v
            else: er[vid] += v
        er = {a: v for a, v in er.items() if abs(v)>1e-13}
        if er or abs(rhs)>1e-13: eqs.append(er); rhss.append(rhs)
    for (oth, wa, wc) in sg:
        ks = [canon_r(oth+((wa,b,wc),)) for b in range(4)]
        if all(min(kk, rev_k(kk)) in k2v for kk in ks):
            d = defaultdict(float)
            for kk in ks: d[kk] += 1.0
            d[canon_r(oth+((wa,-1,wc),))] -= 1.0
            addeq(d)
    for (oth, wa, wc) in zg:
        for c in ss.z0_linear_constraints_on_atom(wa, wc):
            ks = [canon_r(oth+((wa,b,wc),)) for b in range(4)]
            if all(c[b]==0 or min(ks[b], rev_k(ks[b])) in k2v for b in range(4)):
                d = defaultdict(float)
                for b in range(4):
                    if c[b]: d[ks[b]] += float(c[b])
                addeq(d)
    for k in list(k2v.keys()):
        for (wa, bb, wc) in k:
            if bb == -1 and ((len(wa)==1 and len(wc)==0) or (len(wa)==0 and len(wc)==1)):
                addeq({k: 1.0}); break
    obj = np.zeros(nvar)
    for y in range(3):
        for b in range(4):
            obj[reg(canon_r((((),b,(y+1,)),)))] += (1/3)*ss.MS[b,y]
            obj[reg(canon_r((((y+1,),b,()),)))] -= (1/3)*ss.MS[b,y]
    for x,y,z in itertools.permutations([0,1,2]):
        for b in range(4):
            obj[reg(canon_r((((x+1,),b,(z+1,)),)))] -= ss.MS[b,y]
    x = cp.Variable(nvar)
    cons = []
    seen = set(); ri, ci, vi, rl = [], [], [], []; rc = 0
    for er, rr in zip(eqs, rhss):
        nz = tuple(sorted(er.items()))
        if not nz: continue
        sig = (tuple((a, round(v/nz[0][1], 9)) for a, v in nz), round(rr/nz[0][1], 9))
        if sig in seen: continue
        seen.add(sig)
        for a, v in nz: ri.append(rc); ci.append(a); vi.append(v)
        rl.append(rr); rc += 1
    if rc: cons.append(sp.csc_matrix((vi, (ri, ci)), shape=(rc, nvar)) @ x == np.array(rl))
    for b in range(4):
        c0 = np.zeros((nb, nb)); rf, ca, vv = [], [], []
        for (i, j, vid) in blocks[b]:
            if vid == -1:
                c0[i, j] += 1.0
                if i != j: c0[j, i] += 1.0
            else:
                rf.append(i*nb+j); ca.append(vid); vv.append(1.0)
                if i != j: rf.append(j*nb+i); ca.append(vid); vv.append(1.0)
        Mb = cp.Variable((nb, nb), PSD=True)
        cons.append(cp.vec(Mb, order='C') == c0.reshape(-1) + sp.csc_matrix((vv, (rf, ca)), shape=(nb*nb, nvar)) @ x)
    prob = cp.Problem(cp.Maximize(obj @ x), cons)
    prob.solve(solver='CLARABEL', tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=200)
    print(f"[NO-SYM REAL op2_lam2_w0] nb={nb}x4, nvar={nvar}, n_eq={rc}, status={prob.status}, OPT={prob.value:.10f}, t={time.time()-t0:.1f}s")

if __name__ == '__main__':
    wb2 = ss.gen_words(2)
    lam2 = [((w,-1,())) for w in wb2[2]] + [((), -1, w) for w in wb2[2]]
    lam3c = [((1,2,3),-1,()), ((3,2,1),-1,()), ((), -1, (1,2,3)), ((), -1, (3,2,1))]
    lam1M = [((x,), b, ()) for x in (1,2,3) for b in range(4)] + [((), b, (z,)) for z in (1,2,3) for b in range(4)]
    ex3 = []
    for a in lam2:
        for w in [()]+[(1,),(2,),(3,)]:
            ex3 += [((a,), w, ()), ((a,), (), w)]
    ex3c = []
    for a in lam3c:
        for w in [()]+[(1,),(2,),(3,)]:
            ex3c += [((a,), w, ()), ((a,), (), w)]
    for a in lam1M: ex3c.append(((a,), (), ()))
    b_r = ss.basis_deg(3, extra_items=ex3+ex3c)
    check_real_on_random(b_r, 'd3_lam23M_R')
    # Check real op2_lam2_w0 sym vs no-sym!
    b2_w0 = ss.basis_deg(2, extra_items=[((a,),(),()) for a in lam2])
    ss.solve_sym_sdp(b2_w0, real_mode=True, label='SYM_REAL_op2_lam2_w0', verify_ejm=False)
    solve_nosym_real_op2_lam2()
