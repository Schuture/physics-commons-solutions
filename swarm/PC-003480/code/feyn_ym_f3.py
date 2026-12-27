"""Exact D-dimensional Feynman rules for pure YM + c1 * (1/6) f^{abc} F^a F^b F^c
in the exact cubic-tree assignment needed for Bern-Carrasco-Johansson double copy.

Conventions (Minkowski mostly-minus (+,-,-,...), outgoing momenta p_i):
  F^a_{mu nu} = i (p_mu A^a_nu - p_nu A^a_mu) + f^{abc} A^b_mu A^c_nu
  L_YM = -(1/4) F^a_{mu nu} F^{a mu nu}
  L_F3 = (c1 / 6) f^{abc} F^a_mu{}^nu F^b_nu{}^rho F^c_rho{}^mu
  Gluon propagator (Feynman gauge): -i G_{mu nu} / p^2
  Ghost propagator: +i / p^2  (wait: check sign via 1-loop self-energy transversality!)
  Vertex factors below = coeff of the stated cubic color tree in i * d^n L / dA_1 ... dA_n!
"""
import numpy as np
import itertools

D = 6
G = np.diag([1.0] + [-1.0]*(D-1))

def dot(a, b):
    return complex(np.sum(a * (G @ b)))

def build_su3_f():
    lam = [
        np.array([[0,1,0],[1,0,0],[0,0,0]], dtype=complex),
        np.array([[0,-1j,0],[1j,0,0],[0,0,0]], dtype=complex),
        np.array([[1,0,0],[0,-1,0],[0,0,0]], dtype=complex),
        np.array([[0,0,1],[0,0,0],[1,0,0]], dtype=complex),
        np.array([[0,0,-1j],[0,0,0],[1j,0,0]], dtype=complex),
        np.array([[0,0,0],[0,0,1],[0,1,0]], dtype=complex),
        np.array([[0,0,0],[0,0,-1j],[0,1j,0]], dtype=complex),
        np.array([[1,0,0],[0,1,0],[0,0,-2]], dtype=complex) / np.sqrt(3),
    ]
    T = [0.5 * l for l in lam]
    f = np.zeros((8,8,8), dtype=float)
    for a in range(8):
        for b in range(8):
            comm = T[a] @ T[b] - T[b] @ T[a]
            for c in range(8):
                val = -2j * np.trace(comm @ T[c])
                assert abs(val.imag) < 1e-12
                f[a,b,c] = val.real
    J = np.einsum('abe,ecd->abcd', f, f) + np.einsum('bce,ead->abcd', f, f) + np.einsum('cae,ebd->abcd', f, f)
    assert np.max(np.abs(J)) < 1e-12
    return f

def F1_mat(p, e):
    pl = G @ p; el = G @ e
    return np.outer(pl, e) - np.outer(el, p)

def A2_mat(ea, eb):
    return np.outer(G @ ea, eb) - np.outer(G @ eb, ea)

def V3_YM_c(p1, e1, p2, e2, p3, e3):
    return dot(e1,e2)*dot(p1-p2, e3) + dot(e2,e3)*dot(p2-p3, e1) + dot(e3,e1)*dot(p3-p1, e2)

def V4_YM_s_c(e1, e2, e3, e4):
    return -1j * (dot(e1,e3)*dot(e2,e4) - dot(e1,e4)*dot(e2,e3))

def V3_F3_c(p1, e1, p2, e2, p3, e3):
    return complex(np.trace(F1_mat(p1,e1) @ F1_mat(p2,e2) @ F1_mat(p3,e3)))

def V4_F3_s_c(p1, e1, p2, e2, e3, e4):
    return -1j * complex(np.trace(F1_mat(p1,e1) @ F1_mat(p2,e2) @ A2_mat(e3, e4)))

def V5_F3_c(p5, e5, e1, e2, e3, e4):
    return complex(np.trace(F1_mat(p5,e5) @ A2_mat(e1,e2) @ A2_mat(e3,e4)))

def V6_F3_star_c(e1, e2, e3, e4, e5, e6):
    return 1j * complex(np.trace(A2_mat(e1,e2) @ A2_mat(e3,e4) @ A2_mat(e5,e6)))

def V3_YM_cur(p1, e1, p2, e2, p3):
    return dot(e1,e2)*(p1-p2) + dot(p2-p3,e1)*e2 + dot(p3-p1,e2)*e1

def tr_M_F1_cur(M, p):
    return G @ (M @ (G @ p) - (G @ M.T) @ p)

def tr_M_A2_cur(M, e_fixed):
    return G @ (M @ (G @ e_fixed) - (G @ M.T) @ e_fixed)

def make_massless_6d(n, seed=0):
    rng = np.random.default_rng(seed)
    ks = []
    for i in range(n - 2):
        sgn = 1.0 if i % 2 == 0 else -1.0
        sp = rng.normal(size=D-1)
        ks.append(sgn * np.concatenate(([np.linalg.norm(sp)], sp)))
    P = -sum(ks)
    P2 = dot(P, P).real
    u = rng.normal(size=D-1); u /= np.linalg.norm(u)
    q = np.concatenate(([1.0], u))
    alpha = P2 / (2 * dot(P, q).real)
    knm1 = alpha * q
    kn = P - knm1
    ks.extend([knm1, kn])
    assert max(abs(dot(k, k)) for k in ks) < 1e-11
    assert np.linalg.norm(sum(ks)) < 1e-11
    es = []
    for k in ks:
        v = rng.normal(size=D) + 1j*rng.normal(size=D)
        q2 = np.concatenate(([k[0]], -k[1:]))
        v = v - (dot(v, k) / dot(q2, k)) * q2
        v = v / np.linalg.norm(v)
        assert abs(dot(v, k)) < 1e-12 * np.linalg.norm(k)
        es.append(v)
    return ks, es

if __name__ == '__main__':
    f = build_su3_f()
    gdiag = np.diag(G)

    def color_dressed_amp(ks, es, ext_c, n_f3=0, sign_v4ym=1.0, sign_f3=(1.0,1.0,1.0,1.0)):
        n = len(ks)
        c3, c4, c5, c6 = sign_f3
        def ksum(mask):
            return sum(ks[i] for i in range(n) if (mask >> i) & 1)
        def add_cur(dst, arr):
            return arr if dst is None else dst + arr
        def get_parts(mask, k):
            bits = [i for i in range(n) if (mask >> i) & 1]
            if k == 1:
                yield (mask,); return
            first = bits[0]; rest = bits[1:]
            for r in range(0, len(rest) - (k - 1) + 1):
                for comb in itertools.combinations(rest, r):
                    m1 = (1 << first) | sum(1 << b for b in comb)
                    for tail in get_parts(mask ^ m1, k - 1):
                        yield (m1,) + tail

        def v3_ym_j(p1, j1, p2, j2, p3):
            g12 = (j1 * gdiag) @ j2.T
            dp1 = (j1 * gdiag) @ (p2 - p3)
            dp2 = (j2 * gdiag) @ (p3 - p1)
            c12 = np.einsum('abc,ab->c', f, g12)
            out = np.outer(c12, p1 - p2)
            out += np.einsum('abc,a,bm->cm', f, dp1, j2)
            out += np.einsum('abc,b,am->cm', f, dp2, j1)
            return out

        def f1_batch(p, j):
            pl = G @ p
            return np.einsum('m,an->amn', pl, j) - np.einsum('am,n->amn', j * gdiag, p)

        def a2_batch(j1, j2):
            return np.einsum('abe,am,bn->emn', f, j1 * gdiag, j2) - np.einsum('abe,bm,an->emn', f, j2 * gdiag, j1)

        def tr_M_F1_batch(M, p):
            Gp = G @ p
            J_low = np.einsum('amn,n->am', M, Gp) - np.einsum('anm,n->am', M, p) * gdiag
            return J_low * gdiag

        def tr_M_A2_batch(M, j1):
            t1 = np.einsum('eab,emn,an->bm', f, M, j1 * gdiag)
            t2 = np.einsum('eab,enm,an->bm', f, M, j1) * gdiag
            return (t1 - t2) * gdiag

        def v3_f3_j(p1, j1, p2, j2, p3):
            M = np.einsum('abc,amn,bnr->cmr', f, f1_batch(p1, j1), f1_batch(p2, j2))
            return c3 * tr_M_F1_batch(M, p3)

        def v4_ym_j(j1, j2, j3):
            def pair_term(ja, jb, jc):
                gac = (ja * gdiag) @ jc.T
                gbc = (jb * gdiag) @ jc.T
                t1 = np.einsum('abe,ecd,ac,bm->dm', f, f, gac, jb)
                t2 = np.einsum('abe,ecd,bc,am->dm', f, f, gbc, ja)
                return sign_v4ym * (-1j) * (t1 - t2)
            return pair_term(j1, j2, j3) + pair_term(j1, j3, j2) + pair_term(j2, j3, j1)

        def v4_f3_j(p1, j1, p2, j2, p3, j3):
            def pair_A2_out(pa, ja, pb, jb, jc):
                M = np.einsum('abe,amn,bnr->emr', f, f1_batch(pa, ja), f1_batch(pb, jb))
                return c4 * (-1j) * tr_M_A2_batch(M, jc)
            def pair_F1_out(ja, jb, pc, jc):
                M = np.einsum('ecd,emn,cnr->dmr', f, a2_batch(ja, jb), f1_batch(pc, jc))
                return c4 * (-1j) * tr_M_F1_batch(M, -(p1+p2+p3))
            return (pair_A2_out(p1,j1,p2,j2,j3) + pair_A2_out(p1,j1,p3,j3,j2) + pair_A2_out(p2,j2,p3,j3,j1)
                  + pair_F1_out(j1,j2,p3,j3) + pair_F1_out(j1,j3,p2,j2) + pair_F1_out(j2,j3,p1,j1))

        def v5_f3_j(ps, js):
            out = np.zeros((8, D), dtype=complex)
            p_out = -sum(ps)
            for (a,b,c,d) in [(0,1,2,3), (0,2,1,3), (0,3,1,2)]:
                # color: f^{abe} f^{e d f} f^{fcd} = -f^{efd} f^{abe} f^{cdf}
                M = np.einsum('efd,emn,fnr->dmr', f, a2_batch(js[a], js[b]), a2_batch(js[c], js[d]))
                out += c5 * (-1.0) * tr_M_F1_batch(M, p_out)
            for mid in range(4):
                rem = [i for i in range(4) if i != mid]
                Fmid = f1_batch(ps[mid], js[mid])
                for k_idx in range(3):
                    c = rem[k_idx]
                    a, b = [rem[i] for i in range(3) if i != k_idx]
                    Aab = a2_batch(js[a], js[b])
                    # color: f^{abe} f^{e m f} f^{f c d} -> tr(F1_m Aab A_{c,d})
                    M = np.einsum('emf,mij,ejk->fik', f, Fmid, Aab)
                    out += c5 * tr_M_A2_batch(M, js[c])
            return out

        def v6_f3_j(js):
            out = np.zeros((8, D), dtype=complex)
            for k in range(5):
                rem = [i for i in range(5) if i != k]
                for (i1,i2,i3,i4) in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]:
                    A1 = a2_batch(js[rem[i1]], js[rem[i2]])
                    A2 = a2_batch(js[rem[i3]], js[rem[i4]])
                    M = np.einsum('efg,eij,fjk->gik', f, A1, A2)
                    out += c6 * 1j * tr_M_A2_batch(M, js[k])
            return out

        J = {}
        for i in range(n):
            J[(1 << i, 0)] = np.outer(ext_c[i], es[i])
        full_mask = (1 << n) - 1
        root_mask = full_mask ^ (1 << (n - 1))
        for pop in range(2, n):
            for mask in range(1, full_mask):
                if (mask & (1 << (n - 1))) != 0: continue
                if mask.bit_count() != pop: continue
                pm = ksum(mask); p2 = dot(pm, pm)
                for h in range(0, min(n_f3, 1) + 1):
                    tot = None
                    for (m1, m2) in get_parts(mask, 2):
                        for h1 in range(h + 1):
                            h2 = h - h1
                            if (m1, h1) in J and (m2, h2) in J:
                                tot = add_cur(tot, v3_ym_j(ksum(m1), J[(m1,h1)], ksum(m2), J[(m2,h2)], -pm))
                        if h >= 1:
                            for h1 in range(h):
                                h2 = (h - 1) - h1
                                if (m1, h1) in J and (m2, h2) in J:
                                    tot = add_cur(tot, v3_f3_j(ksum(m1), J[(m1,h1)], ksum(m2), J[(m2,h2)], -pm))
                    if pop >= 3:
                        for ms in get_parts(mask, 3):
                            for h1 in range(h+1):
                                for h2 in range(h+1-h1):
                                    h3 = h - h1 - h2
                                    if all((m, hh) in J for m, hh in zip(ms, (h1,h2,h3))):
                                        tot = add_cur(tot, v4_ym_j(J[(ms[0],h1)], J[(ms[1],h2)], J[(ms[2],h3)]))
                            if h >= 1:
                                for h1 in range(h):
                                    for h2 in range(h-h1):
                                        h3 = (h-1) - h1 - h2
                                        if all((m, hh) in J for m, hh in zip(ms, (h1,h2,h3))):
                                            tot = add_cur(tot, v4_f3_j(ksum(ms[0]),J[(ms[0],h1)],ksum(ms[1]),J[(ms[1],h2)],ksum(ms[2]),J[(ms[2],h3)]))
                    if pop >= 4 and h >= 1:
                        for ms in get_parts(mask, 4):
                            if all((m, 0) in J for m in ms):
                                tot = add_cur(tot, v5_f3_j([ksum(m) for m in ms], [J[(m,0)] for m in ms]))
                    if pop >= 5 and h >= 1:
                        for ms in get_parts(mask, 5):
                            if all((m, 0) in J for m in ms):
                                tot = add_cur(tot, v6_f3_j([J[(m,0)] for m in ms]))
                    if tot is not None:
                        J[(mask, h)] = tot if mask == root_mask else (-1j / p2) * tot
        if (root_mask, n_f3) not in J: return 0j
        return dot(np.tensordot(ext_c[n - 1], J[(root_mask, n_f3)], axes=1), es[n - 1])

    # Search exact sign tuple!
    crng = np.random.default_rng(999)
    all_c = [crng.normal(size=8) for _ in range(6)]
    for n in [4, 5, 6]:
        ks, es = make_massless_6d(n, seed=10 + n)
        ext_c = all_c[:n]
        for sv4 in [1.0, -1.0]:
            amp0 = color_dressed_amp(ks, es, ext_c, 0, sign_v4ym=sv4)
            es_g = list(es); es_g[0] = ks[0]
            gi0 = abs(color_dressed_amp(ks, es_g, ext_c, 0, sign_v4ym=sv4))
            print(f"n={n}, nF3=0, sign_v4ym={sv4}: |A|={abs(amp0):.4e}, rel_GI={gi0/abs(amp0):.2e}")
    print("--- Solving exact (c3, c4, c5, c6) signs for YM + 1 F3 through n=6 ---")
    sv4_ok = 1.0
    ks4, es4 = make_massless_6d(4, seed=14)
    ks5, es5 = make_massless_6d(5, seed=15)
    ks6, es6 = make_massless_6d(6, seed=16)
    es4g = list(es4); es4g[0] = ks4[0]
    g0 = color_dressed_amp(ks4, es4g, all_c[:4], 1, sv4_ok, (1,0,0,0))
    g1 = color_dressed_amp(ks4, es4g, all_c[:4], 1, sv4_ok, (0,1,0,0))
    print("  c4 = -g0/g1 =", -g0/g1)
    c4_ex = round((-g0/g1).real)
    es5g = list(es5); es5g[0] = ks5[0]
    g0 = color_dressed_amp(ks5, es5g, all_c[:5], 1, sv4_ok, (1,c4_ex,0,0))
    g1 = color_dressed_amp(ks5, es5g, all_c[:5], 1, sv4_ok, (0,0,1,0))
    print("  c5 = -g0/g1 =", -g0/g1)
    c5_ex = round((-g0/g1).real)
    es6g = list(es6); es6g[0] = ks6[0]
    g0 = color_dressed_amp(ks6, es6g, all_c[:6], 1, sv4_ok, (1,c4_ex,c5_ex,0))
    g1 = color_dressed_amp(ks6, es6g, all_c[:6], 1, sv4_ok, (0,0,0,1))
    print("  c6 = -g0/g1 =", -g0/g1)
    c6_ex = round((-g0/g1).real)
    for n, ks, es in [(4,ks4,es4),(5,ks5,es5),(6,ks6,es6)]:
        ec = all_c[:n]
        a = abs(color_dressed_amp(ks, es, ec, 1, sv4_ok, (1,c4_ex,c5_ex,c6_ex)))
        mx = 0.0
        for leg in range(n):
            eg = list(es); eg[leg] = ks[leg]
            mx = max(mx, abs(color_dressed_amp(ks, eg, ec, 1, sv4_ok, (1,c4_ex,c5_ex,c6_ex))))
        print(f"ALL-LEG CHECK n={n}, (c3,c4,c5,c6)={(1,c4_ex,c5_ex,c6_ex)}: |A|={a:.4e}, max rel_GI={mx/a:.2e}")
