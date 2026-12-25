"""Build and verify an exact-rational SoS upper bound S_TGB_real <= 77/20 = 3.85 < 4
for ALL real quantum bilocal strategies with Z = 0 (bonus theorem separating
real from complex quantum theory on the TGB witness!)."""
import sys, json, itertools, time, os
from collections import defaultdict
from fractions import Fraction
import numpy as np
import scipy.sparse as sp
import cvxpy as cp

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

def rational_ldlt(M_frac):
    n = len(M_frac)
    A = [[Fraction(x) for x in row] for row in M_frac]
    L = [[Fraction(1 if i==j else 0) for j in range(n)] for i in range(n)]
    d = [Fraction(0)] * n
    for j in range(n):
        s = A[j][j] - sum(L[j][k]*L[j][k]*d[k] for k in range(j))
        if s <= 0: return False, d, L
        d[j] = s
        for i in range(j+1, n):
            t = A[i][j] - sum(L[i][k]*L[j][k]*d[k] for k in range(j))
            L[i][j] = t / s
    return True, d, L

def main():
    t0 = time.time()
    basis = build_op3e2_none()
    nb = len(basis)
    TARGET = Fraction(77, 20) # 3.85 < 4 (SDP opt on op3e2_none_R is 3.819631!)
    ss._CANON_CACHE.clear()
    irreps = ss.build_irrep_projectors(basis)
    U_dense = [(nm, U.toarray()) for nm, U in irreps]

    var_index = {(): 0}
    def get_var(k):
        v = var_index.get(k)
        if v is None: v = len(var_index); var_index[k] = v
        return v
    p_conj_words = [(tuple((ss.rev_word(a[0]), a[1], ss.rev_word(a[2])) for a in pref),
                     ss.rev_word(wa), ss.rev_word(wc)) for (pref, wa, wc) in basis]
    pair_entries = defaultdict(list)
    for i in range(nb):
        pc1, wa1r, wc1r = p_conj_words[i]
        for j in range(i, nb):
            p2, wa2, wc2 = basis[j]
            k, sgn = ss.canon_state_word(pc1 + p2, ss.mul_word(wa1r, wa2), 0, ss.mul_word(wc1r, wc2), real_mode=True)
            if k is not None:
                pair_entries[get_var(k)].append((i, j, sgn))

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
            k, sgn = ss.canon_state_word(others, wa, b, wc, real_mode=True)
            if k is not None:
                if k not in var_index: ok = False; break
                lhs[var_index[k]] += sgn
        if not ok: continue
        kr, sr = ss.canon_state_word(others, wa, -1, wc, real_mode=True)
        diff = dict(lhs)
        if kr is not None:
            if kr not in var_index: get_var(kr)
            diff[var_index[kr]] = diff.get(var_index[kr], 0) - sr
        diff = {k: v for k, v in diff.items() if v != 0}
        if diff: eq_rows.append(diff); eq_rhs.append(0); eq_desc.append(('sum', others, wa, wc))
    for key, vid in var_index.items():
        for (wa, bb, wc) in key:
            if bb == -1 and ((len(wa)==1 and len(wc)==0) or (len(wa)==0 and len(wc)==1)):
                zero_vids.add(vid); break
    for (others, wa, wc) in sorted(z0_groups):
        for c in ss.z0_linear_constraints_on_atom(wa, wc):
            row = defaultdict(int); ok = True
            for b in range(4):
                if c[b] == 0: continue
                k, sgn = ss.canon_state_word(others, wa, b, wc, real_mode=True)
                if k is not None:
                    if k not in var_index: ok = False; break
                    row[var_index[k]] += c[b] * sgn
            if ok:
                row = {k: v for k, v in row.items() if v != 0}
                if row: eq_rows.append(row); eq_rhs.append(0); eq_desc.append(('z0', others, wa, wc, c))

    obj_raw = defaultdict(Fraction)
    for y in range(3):
        for b in range(4):
            k1, s1 = ss.canon_state_word((), (), b, (y+1,), real_mode=True)
            if k1 is not None: obj_raw[get_var(k1)] += Fraction(int(ss.MS[b, y]) * s1, 3)
            k2, s2 = ss.canon_state_word((), (y+1,), b, (), real_mode=True)
            if k2 is not None: obj_raw[get_var(k2)] -= Fraction(int(ss.MS[b, y]) * s2, 3)
    for x, y, z in itertools.permutations([0,1,2]):
        for b in range(4):
            k, sgn = ss.canon_state_word((), (x+1,), b, (z+1,), real_mode=True)
            if k is not None: obj_raw[get_var(k)] -= Fraction(int(ss.MS[b, y]) * sgn)

    nvar_all = len(var_index)
    active_map = {}; inv_active = []
    for v in range(1, nvar_all):
        if v not in zero_vids:
            active_map[v] = len(inv_active); inv_active.append(v)
    n_act = len(inv_active)
    seen = set(); eq_list, b_eq_list, kept_desc = [], [], []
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

    # Solve strictly interior dual feasibility with d_obj == 77/20 (maximizing margin!)
    block_consts = [np.zeros((U.shape[1], U.shape[1])) for _, U in U_dense]
    block_P = []; block_triples = [([], [], []) for _ in U_dense]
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
        for av, coef in d.items(): r_i.append(k); c_i.append(av); v_i.append(float(coef))
    A_eq = sp.csc_matrix((v_i, (r_i, c_i)), shape=(rc, n_act))
    b_eq = np.array([float(x) for x in b_eq_list])
    obj_const = obj_raw.get(0, Fraction(0))
    obj_vec_q = [Fraction(0)]*n_act; obj_vec = np.zeros(n_act)
    for v, coef in obj_raw.items():
        if v in active_map: obj_vec_q[active_map[v]] = coef; obj_vec[active_map[v]] = float(coef)

    # Strictly interior point at d_obj <= 77/20: solve analytic-center-like (maximize eps s.t. Q_r >= eps I)
    y_var = cp.Variable(rc)
    eps = cp.Variable()
    Q_vars = [cp.Variable((U.shape[1], U.shape[1]), PSD=True) for _, U in U_dense]
    stat = obj_vec - A_eq.T @ y_var + sum(block_P[ri].T @ cp.vec(Q_vars[ri], order='C') for ri in range(len(U_dense)))
    d_obj = float(obj_const) + b_eq @ y_var + sum(cp.sum(cp.multiply(Q_vars[ri], block_consts[ri])) for ri in range(len(U_dense)))
    cons = [stat == 0, d_obj <= float(TARGET)]
    for Q in Q_vars:
        cons.append(Q - eps * np.eye(Q.shape[0]) >> 0)
    prob = cp.Problem(cp.Maximize(eps), cons)
    prob.solve(solver='CLARABEL', tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=300)
    print(f"Real dual margin SDP: status={prob.status}, eps={eps.value:.6f}, d_obj={d_obj.value:.10f}")

    # Lift to FULL 76x76 H12-invariant PSD matrix G_raw (strictly PD: min_eig >= eps!)
    idx_map = {e: i for i, e in enumerate(basis)}
    R_mats = []
    for g in ss.H12:
        R = np.zeros((nb, nb))
        for k, e in enumerate(basis):
            ne, sgn = ss.apply_h12_to_basis_elem(g, e)
            R[idx_map[ne], k] = sgn
        R_mats.append(R)
    G_raw = np.zeros((nb, nb))
    for ri, (nm, U) in enumerate(U_dense):
        Q = 0.5*(Q_vars[ri].value + Q_vars[ri].value.T)
        tmp = U @ Q @ U.T
        for R in R_mats: G_raw += (1.0/12.0) * (R @ tmp @ R.T)
    G_raw = 0.5*(G_raw + G_raw.T)
    print(f"G_raw min_eig = {np.min(np.linalg.eigvalsh(G_raw)):+.6f}")

    # Round G_raw and y_var to DEN = 10^4! Because min_eig > 0 strictly, exact projection perturbation is ~1e-4 << eps!
    DEN = 10**4
    G_q = [[Fraction(int(round(G_raw[i, j]*DEN)), DEN) for j in range(nb)] for i in range(nb)]
    for i in range(nb):
        for j in range(i+1, nb): G_q[j][i] = G_q[i][j]
    y_q = [Fraction(int(round(y_var.value[m]*DEN)), DEN) for m in range(rc)]

    # Build exact linear system on (G_q diag + upper tri, y_q) for 100 stationarity + 1 target eq (101 eqs!)
    # Use sympy LUsolve on 101 well-conditioned columns!
    def build_F_dense(vid):
        F = np.zeros((nb, nb))
        for (i, j, sgn) in pair_entries.get(vid, []):
            F[i, j] += sgn
            if i != j: F[j, i] += sgn
        return F
    tri_pairs = [(i, j) for i in range(nb) for j in range(i, nb)]
    n_tri = len(tri_pairs)
    M_f = np.zeros((n_act + 1, n_tri + rc))
    F_maps = {}
    for av in range(n_act):
        vid = inv_active[av]; F = build_F_dense(vid); F_maps[vid] = F
        for ti, (i, j) in enumerate(tri_pairs):
            if F[i, j] != 0: M_f[av, ti] = F[i, j] * (2.0 if i != j else 1.0)
    for m, d in enumerate(eq_list):
        for av, coef in d.items(): M_f[av, n_tri + m] = -float(coef)
    F0 = build_F_dense(0)
    for ti, (i, j) in enumerate(tri_pairs):
        if F0[i, j] != 0: M_f[n_act, ti] = F0[i, j] * (2.0 if i != j else 1.0)
    for m, bv in enumerate(b_eq_list): M_f[n_act, n_tri + m] = float(bv)

    from scipy.linalg import qr as sp_qr
    sv = np.linalg.svd(M_f, compute_uv=False)
    print(f"M_f shape={M_f.shape}, rank={int(np.sum(sv>1e-10))}/{n_act+1}, min_sv={sv[-1]:.3e}")
    assert int(np.sum(sv > 1e-10)) == n_act + 1
    _, _, piv = sp_qr(M_f, pivoting=True)
    piv_cols = sorted(piv[:n_act+1].tolist())

    # Exact residuals (scaled by DEN * 60 to clear 3 and 20!)
    res_q = [Fraction(0)]*(n_act+1)
    for av in range(n_act):
        vid = inv_active[av]
        tr_q = sum(G_q[i][j] * sgn * (2 if i!=j else 1) for (i, j, sgn) in pair_entries.get(vid, []))
        eq_q = sum(int(d[av]) * y_q[m] for m, d in enumerate(eq_list) if av in d)
        res_q[av] = obj_vec_q[av] - eq_q + tr_q
    tr0_q = sum(G_q[i][j] * sgn * (2 if i!=j else 1) for (i, j, sgn) in pair_entries.get(0, []))
    eq0_q = sum(int(b_eq_list[m]) * y_q[m] for m in range(rc))
    res_q[n_act] = (obj_const - TARGET) + eq0_q + tr0_q
    print(f"  initial max|res| = {max(float(abs(r)) for r in res_q):.3e}")

    import sympy as sp_sym
    rows_sp = []
    for av in range(n_act):
        vid = inv_active[av]; F = F_maps[vid]; row = []
        for p in piv_cols:
            if p < n_tri:
                i, j = tri_pairs[p]; row.append(int(round(F[i, j] * (2 if i!=j else 1))))
            else:
                row.append(-int(eq_list[p - n_tri].get(av, 0)))
        rows_sp.append(row)
    row0 = []
    for p in piv_cols:
        if p < n_tri:
            i, j = tri_pairs[p]; row0.append(int(round(F0[i, j] * (2 if i!=j else 1))))
        else:
            row0.append(int(b_eq_list[p - n_tri]))
    rows_sp.append(row0)
    rhs_sp = sp_sym.Matrix([sp_sym.Rational((-r).numerator, (-r).denominator) for r in res_q])
    sol_sp = sp_sym.Matrix(rows_sp).LUsolve(rhs_sp)
    for idx_p, p in enumerate(piv_cols):
        dp = Fraction(int(sol_sp[idx_p].p), int(sol_sp[idx_p].q))
        if p < n_tri:
            i, j = tri_pairs[p]; G_q[i][j] += dp
            if i != j: G_q[j][i] += dp
        else:
            y_q[p - n_tri] += dp

    # Verify exact LDL^T of G_q (full 76x76)!
    ok_pd, d_list, L_mat = rational_ldlt(G_q)
    print(f"  EXACT rational LDL^T of 76x76 G_q PD? {ok_pd} (min d={float(min(d_list)):.6e})")
    assert ok_pd

    # Verify exact raw polynomial identity in real algebra (lambda(wA)=lambda(rev(wA)), lambda(wC)=lambda(rev(wC)))!
    # Build Gram vectors v_j = col j of L_mat (since G_q = L D L^T)!
    gram_terms = []
    for j in range(nb):
        nz = [(r, f'{L_mat[r][j].numerator}/{L_mat[r][j].denominator}') for r in range(nb) if L_mat[r][j] != 0]
        gram_terms.append({'d': f'{d_list[j].numerator}/{d_list[j].denominator}', 'v': nz})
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
        'basis': [[[[list(a[0]), a[1], list(a[2])] for a in pref], list(wa), list(wc)] for (pref, wa, wc) in basis],
        'bound': f'{TARGET.numerator}/{TARGET.denominator}',
        'real_mode': True,
        'gram_terms': gram_terms,
        'eq_terms': eq_cert,
    }
    out_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert_real_77_20.json')
    with open(out_p, 'w') as f:
        json.dump(cert, f)
    print(f"Saved {out_p} ({os.path.getsize(out_p)} bytes) in {time.time()-t0:.2f}s!")

    # Independent inline exact verification using ONLY raw real-bilocal rules!
    G48 = ss.G48
    def rc_real(atoms):
        out = []
        for (wa, bb, wc) in atoms:
            if bb == -1:
                if wa: out.append((min(wa, ss.rev_word(wa)), -1, ()))
                if wc: out.append(((), -1, min(wc, ss.rev_word(wc))))
            else:
                out.append((wa, bb, wc))
        out.sort()
        return tuple(out)
    def avg96_r(rd):
        out = defaultdict(Fraction); w = Fraction(1, 96)
        for k, coef in rd.items():
            if not coef: continue
            for g in G48:
                tk = []; sg = 1
                for a in k: na, sa = ss.apply_g_to_atom(g, a); tk.append(na); sg *= sa
                out[rc_real(tk)] += coef * sg * w
                out[rc_real([(ss.rev_word(a[0]), a[1], ss.rev_word(a[2])) for a in tk])] += coef * sg * w
        return {k: v for k, v in out.items() if v != 0}
    ug = defaultdict(Fraction)
    for t in gram_terms:
        dv = Fraction(t['d']); assert dv > 0
        nz = [(int(i), Fraction(v)) for i, v in t['v']]
        for i, vi in nz:
            p1, wa1, wc1 = basis[i]
            p1c = tuple((ss.rev_word(a[0]), a[1], ss.rev_word(a[2])) for a in p1)
            wa1r, wc1r = ss.rev_word(wa1), ss.rev_word(wc1)
            for j, vj in nz:
                p2, wa2, wc2 = basis[j]
                ug[rc_real(p1c + p2 + ((ss.mul_word(wa1r, wa2), 0, ss.mul_word(wc1r, wc2)),))] += dv * vi * vj
    lhs = defaultdict(Fraction, avg96_r(ug))
    eqr = defaultdict(Fraction)
    for et in eq_cert:
        yv = Fraction(et['y'])
        oth = tuple((tuple(a[0]), int(a[1]), tuple(a[2])) for a in et['others'])
        wa = tuple(et['wa']); wc = tuple(et['wc'])
        if et['type'] == 'sum':
            for b in range(4): eqr[rc_real(oth+((wa,b,wc),))] -= yv
            eqr[rc_real(oth+((wa,-1,wc),))] += yv
        else:
            for b in range(4):
                if et['c'][b]: eqr[rc_real(oth+((wa,b,wc),))] -= yv * et['c'][b]
    for k, v in avg96_r(eqr).items(): lhs[k] += v
    for k in list(lhs.keys()):
        if lhs[k] == 0: del lhs[k]; continue
        for (wa, bb, wc) in k:
            if bb == -1 and ((len(wa)==1 and len(wc)==0) or (len(wa)==0 and len(wc)==1)):
                del lhs[k]; break
    rhs_r = defaultdict(Fraction); rhs_r[()] = TARGET
    for y in range(3):
        for b in range(4):
            rhs_r[rc_real((((),b,(y+1,)),))] -= Fraction(int(ss.MS[b,y]), 3)
            rhs_r[rc_real((((y+1,),b,()),))] += Fraction(int(ss.MS[b,y]), 3)
    for x,y,z in itertools.permutations((0,1,2)):
        for b in range(4):
            rhs_r[rc_real((((x+1,),b,(z+1,)),))] += Fraction(int(ss.MS[b,y]))
    rhs = avg96_r(rhs_r)
    ak = set(lhs.keys()) | set(rhs.keys())
    nz_diff = [k for k in ak if lhs.get(k, Fraction(0)) != rhs.get(k, Fraction(0))]
    print(f"REAL CERT CHECK: {len(ak)} monomials, {len(nz_diff)} discrepancies!")
    assert not nz_diff
    print(f"*** EXACT RATIONAL PROOF VERIFIED: S_TGB_real <= {TARGET} (= {float(TARGET)}) < 4! ***")

if __name__ == '__main__':
    main()
