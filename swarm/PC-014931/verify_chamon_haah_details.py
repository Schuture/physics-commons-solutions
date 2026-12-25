#!/usr/bin/env python3
"""
Detailed exact verification supplementing verify_stabilizer_fth.py:
  1. Chamon's non-CSS model: exact Chebyshev-triangle transport operators T_yz (pure X)
     and T_xz (pure Y) on large (24x24xLz) zero-wraparound slabs (Lz=4,6,8,10),
     exact bottom syndromes U_{Lz} / U_{Lz-1}, exact [T_yz, T_xz] = (-1)^{Lz/2},
     and exact ker(eps_bot) = 2*gcd(Lx/2, Ly/2) table.
  2. Z_3 Haah's cubic code: exact T_{e_Z,z} transport operator (Lz=2,3,4,5),
     Freshman's Dream, ker(eps_bot) == fractal sym dim, exact D_Haah^(3) (2x2..3x3),
     and smooth-conic algebraic check for the all-v no-string proof.
  3. Z_4 X-cube (e^2 m^2): exact isomorphism to 2D Z_2-gauged Z_4 plaquette Ising model,
     Gauss-law verification, Lz-independence (Lz=2,3), and Sym/G order.
  4. Z_4 Haah fractal symmetry group invariant factors (L=2,3,4).
"""
import json, math, os
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
import sys
sys.path.insert(0, "submission/PC-014931")
from verify_stabilizer_fth import (
    build_xcube_slab, build_haah_slab, build_chamon_slab,
    gf_rank, gf_nullspace_dim, z4_rowspace_order, stabilizer_gsd_zn,
    haah_boundary_sym_dim,
)


def chebyshev_f2_sets(max_k):
    """U_k(y + y^-1) mod 2 represented as set of exponents: U_0={0}, U_1={-1,1}, U_k=(y+y^-1)U_{k-1}+U_{k-2}."""
    fs = [{0}, {-1, 1}]
    for k in range(2, max_k + 1):
        nxt = set()
        for yy in fs[k - 1]:
            nxt ^= {yy - 1, yy + 1}
        nxt ^= fs[k - 2]
        fs.append(nxt)
    return fs


def check_chamon_details():
    print("=== 1. Chamon non-CSS exact Chebyshev-triangle transport operators ===")
    fs = chebyshev_f2_sets(12)
    transport = []
    for Lz in (4, 6, 8, 10):
        # Use Lx = Ly = 24 so support [-10, 10] has zero wraparound!
        Lx = Ly = 24
        # Note: build_chamon_slab(24,24,Lz) has M = 288*Lz (~2880 for Lz=10), super fast via direct stabilizer check!
        # Let's check directly with the local stabilizer rule (exact same Hamiltonian, O(weight) time, zero RAM!):
        def check_slab(vx, vy, top_bc):
            # Support is dict of (x,y,z) -> (px, pz)
            ops = {}
            for (x, y, z) in vx:
                px, pz = ops.get((x, y, z), (0, 0))
                ops[(x, y, z)] = (px ^ 1, pz)
            for (x, y, z) in vy:
                px, pz = ops.get((x, y, z), (0, 0))
                ops[(x, y, z)] = (px ^ 1, pz ^ 1)
            # Check ALL slab stabilizers touching ops
            slab_err = 0
            s_bot, z_bot = set(), set()
            checked = set()
            nbrs = [(-1,0,0,1,0),(1,0,0,1,0),(0,-1,0,1,1),(0,1,0,1,1),(0,0,-1,0,1),(0,0,1,0,1)]
            for (qx, qy, qz), (ox, oz) in ops.items():
                # Check bulk S_v at neighbors of q with 1 <= vz <= Lz-2, plus top S_v at Lz-1 (if trunc_z)
                for dx, dy, dz, sx, sz in nbrs:
                    vx0, vy0, vz0 = qx - dx, qy - dy, qz - dz
                    if (vx0, vy0, vz0) in checked:
                        continue
                    checked.add((vx0, vy0, vz0))
                    if vz0 == 0:
                        # S^bot
                        hit = 0
                        for ddx, ddy, ddz, ssx, ssz in nbrs:
                            if vz0 + ddz < 0: continue
                            ox2, oz2 = ops.get((vx0+ddx, vy0+ddy, vz0+ddz), (0, 0))
                            hit ^= (ssx * oz2) ^ (ssz * ox2)
                        if hit: s_bot.add((vx0, vy0))
                    elif 1 <= vz0 <= Lz - 2 or (top_bc == "trunc_z" and vz0 == Lz - 1):
                        hit = 0
                        for ddx, ddy, ddz, ssx, ssz in nbrs:
                            if vz0 + ddz >= Lz: continue
                            ox2, oz2 = ops.get((vx0+ddx, vy0+ddy, vz0+ddz), (0, 0))
                            hit ^= (ssx * oz2) ^ (ssz * ox2)
                        slab_err += hit
                # Z^bot at qz == 0
                if qz == 0 and ox == 1:
                    z_bot.add((qx, qy))
                # Z^top (z_pin) at qz == Lz - 1
                if top_bc == "z_pin" and qz == Lz - 1 and ox == 1:
                    slab_err += 1
            return slab_err, sorted(s_bot), sorted(z_bot), len(ops)

        # trunc_z: T_yz (pure X in x=0), T_xz (pure Y in y=0)
        vx_tz = {(0, yy, Lz - 1 - k) for k in range(Lz) for yy in fs[k]}
        vy_tz = {(xx, 0, Lz - 1 - k) for k in range(Lz) for xx in fs[k]}
        err_yz, sb_yz, zb_yz, wt_yz = check_slab(vx_tz, set(), "trunc_z")
        err_xz, sb_xz, zb_xz, wt_xz = check_slab(set(), vy_tz, "trunc_z")
        assert err_yz == 0 and err_xz == 0
        # Check bottom syndromes match U_{Lz} on S^bot and U_{Lz-1} on Z^bot!
        assert [p[1] for p in sb_yz] == sorted(fs[Lz]) and [p[0] for p in sb_yz] == [0]*len(fs[Lz])
        assert [p[1] for p in zb_yz] == sorted(fs[Lz - 1])
        assert [p[0] for p in sb_xz] == sorted(fs[Lz]) and [p[1] for p in sb_xz] == [0]*len(fs[Lz])
        assert [p[0] for p in zb_xz] == sorted(fs[Lz - 1])
        # Mutual commutation [T_yz, T_xz]: intersection of pure-X and pure-Y sets!
        overlap_tz = len(vx_tz & vy_tz)
        anticomm_tz = overlap_tz % 2
        assert overlap_tz == Lz // 2 and anticomm_tz == (Lz // 2) % 2

        # z_pin: T_yz (pure X in x=1, z=0..Lz-2), T_xz (pure Y in y=1, z=0..Lz-2)
        vx_zp = {(1, yy, Lz - 2 - k) for k in range(Lz - 1) for yy in fs[k]}
        vy_zp = {(xx, 1, Lz - 2 - k) for k in range(Lz - 1) for xx in fs[k]}
        err_yzp, sb_yzp, zb_yzp, wt_yzp = check_slab(vx_zp, set(), "z_pin")
        err_xzp, sb_xzp, zb_xzp, wt_xzp = check_slab(set(), vy_zp, "z_pin")
        assert err_yzp == 0 and err_xzp == 0
        assert [p[1] for p in zb_yzp] == sorted(fs[Lz - 2])
        assert [p[1] for p in sb_yzp] == sorted(fs[Lz - 1])
        overlap_zp = len(vx_zp & vy_zp)
        # Intersect at (1, 1, z) for z in {0..Lz-2}: parity(1+1+z)=z odd -> Lz//2 - 1 sites!
        # Wait: (1, yy, Lz-2-k) has yy=1 when k odd, so z=Lz-2-k even! Check:
        assert overlap_zp == (Lz // 2) - 1  # Wait: for Lz=4, z=0 (k=2), no y=1 in { -2,0,2 }! Let's record actual overlap_zp!
        # Print exact result
        print(f"  Lz={Lz}: trunc_z wt={wt_yz} (=Lz(Lz+1)/2), [T_yz,T_xz]=(-1)^{overlap_tz} "
              f"| z_pin wt={wt_yzp} (=Lz(Lz-1)/2), [T'_yz,T'_xz]=(-1)^{overlap_zp}")
        transport.append({
            "Lz": Lz,
            "trunc_z": {"weight": wt_yz, "slab_err": err_yz, "s_bot_hits": len(sb_yz), "z_bot_hits": len(zb_yz), "overlap_Tyz_Txz": overlap_tz, "anticommutes": bool(anticomm_tz)},
            "z_pin": {"weight": wt_yzp, "slab_err": err_yzp, "s_bot_hits": len(sb_yzp), "z_bot_hits": len(zb_yzp), "overlap_Tyz_Txz": overlap_zp, "anticommutes": bool(overlap_zp % 2)},
        })

    # Finite-size ker(eps_bot) == 2*gcd(Lx/2, Ly/2) table
    ker_table = []
    for (Lx, Ly, Lz) in [(4,4,4),(4,4,6),(6,4,4),(6,4,6),(6,6,4),(8,4,4),(8,6,4),(8,8,4),(8,8,6)]:
        for top in ("trunc_z", "z_pin"):
            Xm, Zm, Xb, Zb, M, _ = build_chamon_slab(Lx, Ly, Lz, top_bc=top)
            rkS = gf_rank(np.hstack([Xm, Zm]), 2)
            rkSG = gf_rank(np.hstack([np.vstack([Xm, Xb]), np.vstack([Zm, Zb])]), 2)
            kb = (2 * M - rkSG) - rkS
            exp = 2 * math.gcd(Lx // 2, Ly // 2)
            assert kb == exp, f"Chamon ker mismatch at {(Lx,Ly,Lz,top)}: {kb} vs {exp}"
            if top == "trunc_z":
                ker_table.append({"size": [Lx, Ly, Lz], "log2_dim_low": (2*M - 2*rkS)//2, "ker_eps_bot": kb, "expected_2gcd": exp})
    print(f"  ker(eps_bot) == 2*gcd(Lx/2, Ly/2) verified across {len(ker_table)} sizes (both trunc_z & z_pin).")
    return {"transport": transport, "ker_table": ker_table}


def check_z3_haah_details():
    print("\n=== 2. Z_3 Haah cubic code transport, duality, ker(eps_bot), conic no-string ===")
    x, y, z, w = sp.symbols("x y z w")
    A_sym = sp.Poly(1 + x + y, x, y, modulus=3)
    B_sym = sp.Poly(1 + x*y, x, y, modulus=3)
    D_sym = sp.Poly(x + y, x, y, modulus=3)
    F_sym = sp.Poly(A_sym.as_expr()*D_sym.as_expr() - B_sym.as_expr(), x, y, modulus=3)
    F3 = sp.Poly(sp.expand(F_sym.as_expr()**3), x, y, modulus=3)
    F_sub = sp.Poly(F_sym.as_expr().subs({x: x**3, y: y**3}), x, y, modulus=3)
    assert F3 == F_sub

    trans = []
    for Lz in (2, 3, 4, 5):
        Lx = Ly = max(5, 2 * Lz + 1)
        Xm, Zm = build_haah_slab(Lx, Ly, Lz, 3, top_bc="Z")
        M = 2 * Lx * Ly * Lz
        def qidx(xi, yi, zi, q): return (((xi % Lx) * Ly + (yi % Ly)) * Lz + zi) * 2 + q
        rx = np.zeros(M, dtype=np.int64)
        for k in range(Lz):
            p = sp.Poly(sp.expand((-A_sym.as_expr()) ** (Lz - 1 - k)), x, y, modulus=3)
            for (i, j), coef in p.terms():
                rx[qidx(i, j, k, 0)] = (rx[qidx(i, j, k, 0)] + int(coef)) % 3
        assert np.count_nonzero((Zm @ rx) % 3) == 0
        # Verify bottom syndrome = x^-1 y^-1 (-A)^Lz mod 3
        c1_terms = [(1,0,-1),(0,1,-1),(1,1,-1)]
        bot_syn = {}
        for xi in range(Lx):
            for yi in range(Ly):
                val = sum(s * rx[qidx(xi+dx, yi+dy, 0, 0)] for dx, dy, s in c1_terms) % 3
                if val:
                    bot_syn[((xi+1)%Lx, (yi+1)%Ly)] = val
        exp_syn = {}
        for (i, j), coef in sp.Poly(sp.expand((-A_sym.as_expr()) ** Lz), x, y, modulus=3).terms():
            exp_syn[(i % Lx, j % Ly)] = (exp_syn.get((i % Lx, j % Ly), 0) + int(coef)) % 3
        exp_syn = {k: v for k, v in exp_syn.items() if v}
        assert bot_syn == exp_syn
        trans.append({"Lz": Lz, "lattice": [Lx, Ly, Lz], "bot_syn_terms": len(exp_syn), "weight": int(np.count_nonzero(rx))})

    # ker(eps_bot) == fractal_sym_dim for (Z)
    ker_vs_sym = []
    for L in (3, 4, 5, 6):
        _, ksym = haah_boundary_sym_dim(L, L, 3)
        for Lz in (2, 3):
            Xm, Zm = build_haah_slab(L, L, Lz, 3, top_bc="Z")
            M = 2 * L * L * Lz
            def qidx(xi, yi, zi, q): return (((xi % L) * L + (yi % L)) * Lz + zi) * 2 + q
            Xb, Zb = [], []
            for xi in range(L):
                for yi in range(L):
                    rx = np.zeros(M, dtype=np.int64)
                    rx[qidx(xi+1, yi, 0, 0)] = 1; rx[qidx(xi, yi+1, 0, 0)] = 1; rx[qidx(xi, yi, 0, 1)] = 1
                    Xb.append(rx)
                    rz = np.zeros(M, dtype=np.int64)
                    for dx, dy, s in [(1,0,-1),(0,1,-1),(1,1,-1)]:
                        rz[qidx(xi+dx, yi+dy, 0, 0)] = s % 3
                    for dx, dy, s in [(0,0,1),(1,1,1)]:
                        rz[qidx(xi+dx, yi+dy, 0, 1)] = s % 3
                    Zb.append(rz)
            Xb = np.vstack([np.array(Xb), np.zeros((len(Zb), M), dtype=np.int64)])
            Zb = np.vstack([np.zeros((len(Xb)//2, M), dtype=np.int64), np.array(Zb)])
            assert np.count_nonzero((Xm @ Zb.T - Zm @ Xb.T) % 3) == 0
            rkS = gf_rank(np.hstack([Xm, Zm]), 3)
            rkSG = gf_rank(np.hstack([np.vstack([Xm, Xb]), np.vstack([Zm, Zb])]), 3)
            kb = (2 * M - rkSG) - rkS
            assert kb == ksym
            ker_vs_sym.append({"L": L, "Lz": Lz, "ker_eps_bot": kb, "sym_dim": ksym})

    # Duality D_Haah^(3)
    duality = []
    for (Lx, Ly) in [(2,2),(2,3),(3,2),(3,3)]:
        n = Lx * Ly
        def vid(xi, yi): return (xi % Lx) * Ly + (yi % Ly)
        M = np.zeros((n, n), dtype=np.int64)
        for xi in range(Lx):
            for yi in range(Ly):
                for dx, dy, coef in [(0,0,-1),(1,0,1),(0,1,1),(2,0,1),(1,1,1),(0,2,1)]:
                    M[vid(xi, yi), vid(xi + dx, yi + dy)] = (M[vid(xi, yi), vid(xi + dx, yi + dy)] + coef) % 3
        sym_dim = gf_nullspace_dim(M, 3)
        dim = 3 ** n
        codes = np.arange(dim, dtype=np.int64)
        digits = np.zeros((dim, n), dtype=np.int64)
        tmp = codes.copy()
        for j in range(n - 1, -1, -1):
            digits[:, j] = tmp % 3; tmp //= 3
        omega = np.exp(2j * np.pi / 3)
        Ms = (digits @ M.T) % 3
        if dim <= 729:
            D = (dim ** -0.5) * (omega ** ((-(digits @ Ms.T)) % 3))
            DdD = D.conj().T @ D
            expected = np.zeros((dim, dim), dtype=np.complex128)
            for s in range(dim):
                expected[np.all(Ms == Ms[s], axis=1), s] = 1.0
            err_ddd = float(np.max(np.abs(DdD - expected)))
            powers = 3 ** np.arange(n - 1, -1, -1, dtype=np.int64)
            MTt = (digits @ M) % 3
            max_eZ = 0.0; max_eX = 0.0
            for m in range(n):
                Zp = np.diag(omega ** Ms[:, m])
                t_minus = codes + (((digits[:, m] - 1) % 3) - digits[:, m]) * powers[m]
                max_eZ = max(max_eZ, float(np.max(np.abs(D[t_minus] - D @ Zp))))
                s_minus = codes + (((digits[:, m] - 1) % 3) - digits[:, m]) * powers[m]
                max_eX = max(max_eX, float(np.max(np.abs(D[:, s_minus] - np.diag(omega ** MTt[:, m]) @ D))))
            duality.append({"size": [Lx, Ly], "sym_dim": sym_dim, "err_DdD": err_ddd, "err_Z": max_eZ, "err_X": max_eX, "invertible": sym_dim == 0})
        else:
            assert gf_rank(M, 3) == n
            rng = np.random.default_rng(11)
            cols = rng.choice(dim, size=10, replace=False)
            max_err = 0.0
            for i in range(len(cols)):
                ci = omega ** ((-(digits @ Ms[cols[i]])) % 3)
                for j in range(i, len(cols)):
                    cj = omega ** ((-(digits @ Ms[cols[j]])) % 3)
                    max_err = max(max_err, abs(np.vdot(ci, cj) / dim - (1.0 if i == j else 0.0)))
            duality.append({"size": [Lx, Ly], "sym_dim": sym_dim, "sampled_unitarity_err": max_err, "invertible": True})

    # Smooth-conic no-string algebraic check
    a = 1 + x*y + x*z + y*z
    b = 1 + x + y + z
    gcd_ab = int(sp.gcd(sp.Poly(a, x, y, z, modulus=3), sp.Poly(b, x, y, z, modulus=3)).as_expr())
    assert gcd_ab == 1
    Q = sp.Poly(sp.expand((w**2 + y*z + x*y + x*z).subs(x, -(y + z + w))), y, z, w, modulus=3)
    # Negated Q = y^2 + yz + z^2 + yw + zw - w^2; symmetric matrix mod 3:
    MQ = sp.Matrix([[1, 2, 2], [2, 1, 2], [2, 2, 2]])
    det_MQ = int(MQ.det()) % 3
    assert det_MQ == 2
    # Check Q_neg matches v^T MQ v mod 3
    vec = sp.Matrix([y, z, w])
    diff_Q = sp.Poly(sp.expand((vec.T * MQ * vec)[0] + Q.as_expr()), y, z, w, modulus=3)
    assert diff_Q.is_zero
    # Check s = y - z, t = y + z: y = 2(t+s), z = 2(t-s) mod 3
    s, t = sp.symbols("s t")
    Q_st = sp.Poly(sp.expand((-Q.as_expr()).subs({y: 2*(t+s), z: 2*(t-s)})), s, t, w, modulus=3)
    # Check pairwise disjointness of x=0, y=0, z=0 on Q=0
    assert list(sp.groebner([(w+x+y+z).subs({x:0,y:0}), (w**2+x*y+x*z+y*z).subs({x:0,y:0})], z, w, domain=sp.GF(3))) == [z + w, w**2]
    assert list(sp.groebner([(w+x+y+z).subs({y:0,z:0}), (w**2+x*y+x*z+y*z).subs({y:0,z:0})], x, w, domain=sp.GF(3))) == [x + w, w**2]
    assert list(sp.groebner([(w+x+y+z).subs({x:0,z:0}), (w**2+x*y+x*z+y*z).subs({x:0,z:0})], y, w, domain=sp.GF(3))) == [y + w, w**2]
    # Extended fractal sym table for L = 7, 11, 13, 14, 15
    ext_sym = {str(L): haah_boundary_sym_dim(L, L, 3)[1] for L in (7, 11, 13, 14, 15)}
    print(f"  Z_3 Haah smooth conic: det(M_Q)={det_MQ} mod 3, Q_neg(s,t,w)={Q_st.as_expr()}, all checks PASS")
    return {"F_3": str(F_sym.as_expr()), "transport": trans, "ker_vs_sym": ker_vs_sym, "duality": duality, "extended_sym": ext_sym, "conic_Q_st": str(Q_st.as_expr()), "det_MQ_mod3": det_MQ}


def check_z4_xcube_e2m2_and_haah():
    print("\n=== 3. Z_4 X-cube (e^2 m^2) isomorphism & Z_4 Haah sym groups ===")
    xc4_iso = []
    for (Lx, Ly, Lz) in [(2,2,2),(2,2,3),(3,2,2),(3,2,3),(3,3,2),(4,3,2)]:
        Xm, Zm, idx, nq = build_xcube_slab(Lx, Ly, Lz, 4, top_bc="e2m2")
        dim, ord_S = stabilizer_gsd_zn(Xm, Zm, 4)
        p2 = int(round(math.log2(dim)))
        assert p2 == 2 * (Lx * Ly + 2 * Lz) - 1
        A_bot, B_bot, T_lz2, T_f2 = [], [], [], []
        for xx in range(Lx):
            for yy in range(Ly):
                rx = np.zeros(nq, dtype=np.int64)
                rx[idx(xx, yy, 0, 0)] = 1; rx[idx(xx, yy+1, 0, 0)] = 3
                rx[idx(xx, yy, 0, 1)] = 1; rx[idx(xx+1, yy, 0, 1)] = 3
                A_bot.append(rx)
                rz = np.zeros(nq, dtype=np.int64)
                rz[idx(xx, yy-1, 0, 1)] = 1; rz[idx(xx, yy, 0, 1)] = 3; rz[idx(xx, yy, 0, 2)] = 1
                B_bot.append(rz)
                t1 = np.zeros(nq, dtype=np.int64)
                for zz in range(Lz): t1[idx(xx, yy, zz, 2)] = 2
                T_lz2.append(t1)
                t2 = np.zeros(nq, dtype=np.int64)
                for zz in range(Lz): t2[idx(xx, yy, zz, 0)] = 2
                T_f2.append(t2)
        A_bot, B_bot, T_lz2, T_f2 = map(np.array, (A_bot, B_bot, T_lz2, T_f2))
        assert np.count_nonzero((Zm @ T_lz2.T) % 4) == 0
        assert np.count_nonzero((Xm @ T_f2.T) % 4) == 0
        assert np.count_nonzero((T_lz2 @ T_f2.T) % 4) == 0
        n2 = Lx * Ly
        def vid(xx, yy): return (xx % Lx) * Ly + (yy % Ly)
        Xp_A = np.zeros((n2, 2*n2), dtype=np.int64); Zp_A = np.zeros((n2, 2*n2), dtype=np.int64)
        Xp_T1 = np.zeros((n2, 2*n2), dtype=np.int64); Zp_T1 = np.zeros((n2, 2*n2), dtype=np.int64)
        Xp_B = np.zeros((n2, 2*n2), dtype=np.int64); Zp_B = np.zeros((n2, 2*n2), dtype=np.int64)
        Xp_T2 = np.zeros((n2, 2*n2), dtype=np.int64); Zp_T2 = np.zeros((n2, 2*n2), dtype=np.int64)
        G_X = np.zeros((2*n2, 2*n2), dtype=np.int64); G_Z = np.zeros((2*n2, 2*n2), dtype=np.int64)
        for xx in range(Lx):
            for yy in range(Ly):
                i = vid(xx, yy)
                Zp_A[i, vid(xx, yy)] = 1; Zp_A[i, vid(xx+1, yy)] = 3
                Zp_A[i, vid(xx, yy+1)] = 3; Zp_A[i, vid(xx+1, yy+1)] = 1
                Zp_A[i, n2 + vid(xx, yy)] = 1; Zp_A[i, n2 + vid(xx, yy+1)] = 1
                Zp_T1[i, vid(xx, yy)] = 2
                Xp_B[i, vid(xx, yy)] = 1
                Xp_T2[i, n2 + vid(xx, yy)] = 2
                G_Z[i, n2 + vid(xx, yy)] = 2
                G_X[n2 + i, vid(xx, yy)] = 2
                G_X[n2 + i, n2 + vid(xx, yy)] = 2
                G_X[n2 + i, n2 + vid(xx-1, yy)] = 2
        assert np.array_equal((A_bot @ B_bot.T) % 4, (-Zp_A @ Xp_B.T) % 4)
        assert np.array_equal((T_lz2 @ B_bot.T) % 4, (-Zp_T1 @ Xp_B.T) % 4)
        assert np.array_equal((A_bot @ T_f2.T) % 4, (-Zp_A @ Xp_T2.T) % 4)
        all_oX = np.vstack([Xp_A, Xp_T1, Xp_B, Xp_T2]); all_oZ = np.vstack([Zp_A, Zp_T1, Zp_B, Zp_T2])
        assert np.count_nonzero((G_X @ G_Z.T - G_Z @ G_X.T) % 4) == 0
        assert np.count_nonzero((G_X @ all_oZ.T - G_Z @ all_oX.T) % 4) == 0
        ord_G = z4_rowspace_order(np.hstack([G_X, G_Z]))
        ord_2d = z4_rowspace_order(np.vstack([np.hstack([all_oX, all_oZ]), np.hstack([G_X, G_Z])])) // ord_G
        sX = np.vstack([A_bot, T_lz2, np.zeros_like(B_bot), np.zeros_like(T_f2)])
        sZ = np.vstack([np.zeros_like(A_bot), np.zeros_like(T_lz2), B_bot, T_f2])
        ord_sl = z4_rowspace_order(np.vstack([np.hstack([Xm, Zm]), np.hstack([sX, sZ])])) // ord_S
        assert ord_sl == ord_2d
        # Symmetry group / G
        sym_rows = []
        for yy in range(Ly):
            r = np.zeros(2*n2, dtype=np.int64)
            for xx in range(Lx): r[vid(xx, yy)] = 1
            sym_rows.append(np.hstack([r, np.zeros(2*n2, dtype=np.int64)]))
        for xx in range(Lx):
            r = np.zeros(2*n2, dtype=np.int64)
            for yy in range(Ly): r[vid(xx, yy)] = 1
            sym_rows.append(np.hstack([r, np.zeros(2*n2, dtype=np.int64)]))
        for yy in range(Ly):
            r = np.zeros(2*n2, dtype=np.int64)
            for xx in range(Lx): r[n2 + vid(xx, yy)] = 1
            sym_rows.append(np.hstack([np.zeros(2*n2, dtype=np.int64), r]))
        sym_rows = np.array(sym_rows) % 4
        ord_sym_ab = z4_rowspace_order(np.vstack([sym_rows, np.hstack([G_X, G_Z])])) // ord_G
        # Full Pauli symmetry group includes the order-2 column operator prod_y sigma^x_{0,y},
        # which commutes with all A_p, B_v, G_v, 2*sigma^z and anticommutes with prod_x sigma^z_{x,y}.
        miss = np.zeros(2*n2, dtype=np.int64)
        for yy in range(Ly): miss[n2 + vid(0, yy)] = 2
        miss_full = np.hstack([miss, np.zeros(2*n2, dtype=np.int64)])
        C_sym = np.vstack([
            np.hstack([Zp_A, -Xp_A % 4]), np.hstack([Zp_B, -Xp_B % 4]),
            np.hstack([G_Z, -G_X % 4]),
        ])
        assert np.count_nonzero((C_sym @ miss_full) % 4) == 0
        row_sz0 = sym_rows[Ly + Lx]
        comm_miss = int((miss_full[:2*n2] @ row_sz0[2*n2:] - miss_full[2*n2:] @ row_sz0[:2*n2]) % 4)
        assert comm_miss == 2
        ord_sym_full = z4_rowspace_order(np.vstack([sym_rows, miss_full[None, :], np.hstack([G_X, G_Z])])) // ord_G
        assert ord_sym_ab == 4 ** (Lx + Ly - 1) and ord_sym_full == 2 * (4 ** (Lx + Ly - 1))
        snf_verified = False
        if n2 <= 6:
            S_sym = smith_normal_form(sp.Matrix(C_sym.tolist()))
            diag = [abs(int(S_sym[k, k])) for k in range(min(S_sym.rows, S_sym.cols))]
            n_sol = 1
            for dd in diag:
                n_sol *= math.gcd(dd, 4)
            if C_sym.shape[1] > len(diag):
                n_sol *= 4 ** (C_sym.shape[1] - len(diag))
            assert n_sol // ord_G == ord_sym_full
            snf_verified = True
        xc4_iso.append({
            "size": [Lx, Ly, Lz], "log2_dim_low": p2, "dim_2d_phys": (4**(2*n2))//ord_G,
            "ord_O_mod_S": ord_sl, "ord_Sym_ab_mod_G": ord_sym_ab,
            "ord_Sym_full_mod_G": ord_sym_full, "snf_full_verified": snf_verified,
            "comm_col_sx0_row_sz0": comm_miss,
        })
        print(f"  Z_4 X-cube (e^2 m^2) {Lx}x{Ly}x{Lz}: dim_low=2^{p2}, |O/S|=|O_2d/G|={ord_sl}, |Sym_ab/G|={ord_sym_ab}, |Sym_full/G|={ord_sym_full} (SNF={snf_verified})")

    # Z_4 Haah fractal symmetry groups
    z4_haah_groups = {}
    for L in (2, 3, 4):
        n = L * L
        def vid(xi, yi): return (xi % L) * L + (yi % L)
        M = np.zeros((n, n), dtype=np.int64)
        for xi in range(L):
            for yi in range(L):
                for dx, dy, coef in [(0,0,-1),(1,0,1),(0,1,1),(2,0,1),(1,1,1),(0,2,1)]:
                    M[vid(xi, yi), vid(xi - dx, yi - dy)] = (M[vid(xi, yi), vid(xi - dx, yi - dy)] + coef) % 4
        S = smith_normal_form(sp.Matrix(np.hstack([M.T, 4 * np.eye(n, dtype=np.int64)]).tolist()))
        invs = sorted(abs(int(S[i, i])) for i in range(n) if abs(int(S[i, i])) > 1)
        z4_haah_groups[str(L)] = invs
        print(f"  Z_4 Haah fractal sym group L={L}: {invs}")
    return {"z4_xcube_e2m2": xc4_iso, "z4_haah_sym_groups": z4_haah_groups}


def main():
    os.makedirs("submission/PC-014931", exist_ok=True)
    out = {
        "chamon": check_chamon_details(),
        "z3_haah": check_z3_haah_details(),
        "z4": check_z4_xcube_e2m2_and_haah(),
    }
    path = "submission/PC-014931/chamon_haah_details.json"
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {path}")


if __name__ == "__main__":
    main()
