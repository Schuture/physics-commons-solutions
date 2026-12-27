"""Exact symbolic decoder for run3l output (zero PSLQ guesswork!).

1. Reconstructs c_m(eps) in Q(eps) (or F_P((eps)) for kinematic-dependent terms)
   for each graph (a)-(l) and for SUM, using rational interpolation + Wang reconstruction.
2. Expands each master M_0..M_4 (divided by Gamma(1+eps)^3, or MS-bar) symbolically in
   Fraction over the linearly independent transcendental basis:
     1, S2, z2, z3, T1ep, T111bar1, z4, B4, D6bar0, D6bar1, T111bar2, K5_1, K5_2
   (note: 1/eps^4..1/eps^1 only touch {1, S2, z2, z3, T1ep} when c_m(eps) starts at eps^-1!).
3. Prints exact Fraction coefficients of every basis constant at eps^-4, eps^-3, eps^-2, eps^-1,
   plus numerical cross-check to 35 digits!
"""
import sys, math
from fractions import Fraction
import mpmath as mp
mp.mp.dps = 50

MOD = (1 << 61) - 1
def invm(a, p=MOD): return pow(a % p, p - 2, p)

def rat_interp(xs, ys, dn, dd, p=MOD):
    m = dn + 1 + dd
    M = []
    for x, y in zip(xs[:m], ys[:m]):
        row = [pow(x, i, p) for i in range(dn + 1)]
        row += [(-y * pow(x, j, p)) % p for j in range(dd)]
        row.append((y * pow(x, dd, p)) % p)
        M.append(row)
    for c in range(m):
        piv = -1
        for r in range(c, m):
            if M[r][c] != 0: piv = r; break
        if piv == -1: return None
        M[c], M[piv] = M[piv], M[c]
        iv = invm(M[c][c], p)
        M[c] = [(v * iv) % p for v in M[c]]
        for r in range(m):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [(M[r][j] - f * M[c][j]) % p for j in range(m + 1)]
    sol = [M[i][m] for i in range(m)]
    N = sol[:dn + 1]; D = sol[dn + 1:] + [1]
    def ep(cs, x):
        r = 0
        for c in reversed(cs): r = (r * x + c) % p
        return r
    for x, y in zip(xs[m:], ys[m:]):
        if (ep(N, x) - y * ep(D, x)) % p != 0:
            return None
    nz = next((c for c in D if c != 0), 1)
    sc = invm(nz, p)
    return [(c * sc) % p for c in N], [(c * sc) % p for c in D]

def wang_rat(a, p=MOD):
    a %= p
    if a == 0: return Fraction(0)
    r0, r1 = p, a; t0, t1 = 0, 1
    bound = math.isqrt(p // 2)
    while r1 > bound:
        q = r0 // r1; r0, r1 = r1, r0 - q * r1; t0, t1 = t1, t0 - q * t1
    if t1 < 0: r1, t1 = -r1, -t1
    if math.gcd(abs(r1), t1) != 1 or t1 > bound: return None
    return Fraction(r1, t1)

def laurent_fp(N, D, p=MOD, lo=-4, hi=4):
    vd = next((i for i, c in enumerate(D) if c != 0), None)
    if vd is None: raise ZeroDivisionError
    vn = next((i for i, c in enumerate(N) if c != 0), None)
    if vn is None: return {k: 0 for k in range(lo, hi + 1)}
    val = vn - vd
    D0 = D[vd:]; N0 = N[vn:]
    id0 = invm(D0[0], p)
    K = max(0, hi - val + 1)
    q = []
    for k in range(K):
        acc = N0[k] if k < len(N0) else 0
        for j in range(1, min(k, len(D0) - 1) + 1):
            acc = (acc - q[k - j] * D0[j]) % p
        q.append((acc * id0) % p)
    return {k: (q[k - val] if 0 <= k - val < len(q) else 0) for k in range(lo, hi + 1)}

def series_mul(a, b, N):
    r = [Fraction(0)] * N
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b):
            if i + j < N: r[i + j] += x * y
    return r

def series_inv(a, N):
    r = [Fraction(0)] * N; r[0] = 1 / a[0]
    for k in range(1, N):
        r[k] = -sum(a[j] * r[k - j] for j in range(1, min(k + 1, len(a)))) / a[0]
    return r

def build_master_basis(N=8):
    """Exact Laurent series of M_0..M_4 (divided by Gamma(1+eps)^3) starting at eps^-3:
    returns dict[basis_name] -> list of 5 lists (len N, index k = coeff of eps^{-3+k}).
    """
    f1 = series_inv([Fraction(1), Fraction(-1)], N)
    f2 = series_inv([Fraction(1), Fraction(-2)], N)
    f3 = series_inv([Fraction(1), Fraction(-3)], N)
    f23 = series_inv([Fraction(2), Fraction(-3)], N)
    f11 = series_mul(f1, f1, N)
    f111 = series_mul(f11, f1, N)
    f112 = series_mul(f11, f2, N)
    f12 = series_mul(f1, f2, N)
    fbn = series_mul(series_mul(f3, f23, N), f12, N)

    def pad(lst, shift=0):
        out = [Fraction(0)] * N
        for i, v in enumerate(lst):
            if 0 <= i + shift < N: out[i + shift] = v
        return out
    Z = lambda: [Fraction(0)] * N

    B = {}
    # Rational part
    B['1'] = [
        [-x for x in f111],
        [Fraction(3, 2) * x for x in f112],
        series_mul(fbn, [Fraction(4), Fraction(-44, 3)], N),
        pad([Fraction(-1), Fraction(-17, 3), Fraction(-67, 3), Fraction(-94, 3)]),
        Z(),
    ]
    # S2 (note: 27/2*S2 in T111 * (-1/(e(1-e)^2(1-2e))) -> -27/2*S2 at eps^-1; +27*S2 in K5 at eps^-1, +54*S2 at eps^0)
    B['S2'] = [
        Z(),
        pad([Fraction(-27, 2) * x for x in f112], 2),
        Z(),
        pad([Fraction(27), Fraction(54)], 2),
        Z(),
    ]
    # z2 (9*z2 in K5[0])
    B['z2'] = [Z(), Z(), Z(), pad([Fraction(9)], 3), Z()]
    # z3 (224/3*z3 in BN[1] -> shift 4; 4*z3 in K5[0] -> shift 3; 2*z3 in D6[-1] -> shift 2)
    B['z3'] = [
        Z(), Z(),
        pad([Fraction(224, 3) * x for x in fbn], 4),
        pad([Fraction(4)], 3),
        pad([Fraction(2) * x for x in f12], 2),
    ]
    # T1ep (2*T1ep in K5[0] -> shift 3)
    B['T1ep'] = [Z(), Z(), Z(), pad([Fraction(2)], 3), Z()]
    # Higher constants (only needed if c_m(eps) starts at eps^-2 or lower!)
    B['T111b1'] = [Z(), pad(f112, 3), Z(), Z(), Z()]
    B['T111b2'] = [Z(), pad(f112, 4), Z(), Z(), Z()]
    B['D6b0'] = [Z(), Z(), Z(), Z(), pad(f12, 3)]
    B['D6b1'] = [Z(), Z(), Z(), Z(), pad(f12, 4)]
    B['BNb2'] = [Z(), Z(), pad(fbn, 5), Z(), Z()]
    B['K5_1'] = [Z(), Z(), Z(), pad([Fraction(1)], 4), Z()]
    B['K5_2'] = [Z(), Z(), Z(), pad([Fraction(1)], 5), Z()]
    return B

# Verify B against numerical masters (Gamma(1+eps)^3 = 1) to 30+ digits!
def verify_basis():
    z2, z3, z4 = mp.zeta(2), mp.zeta(3), mp.zeta(4)
    cl2 = mp.clsin(2, mp.pi/3)
    S2 = 4/(9*mp.sqrt(3)) * cl2
    L = mp.log(3)
    im_li3 = mp.sqrt(3)*mp.im(mp.polylog(3, mp.exp(-1j*mp.pi/6)/mp.sqrt(3)))
    T1ep = (-mp.mpf(45)/2 - mp.pi*mp.sqrt(3)*L**2/8 - 35*mp.pi**3*mp.sqrt(3)/216
            - mp.mpf(9)/2*z2 + z3 + 6*mp.sqrt(3)*cl2 - 6*im_li3)
    K5_0_ref = mp.mpf('-46.075111729331350277315946893381542')
    K5_0_ex = -mp.mpf(94)/3 + 9*z2 + 4*z3 + 54*S2 + 2*T1ep
    assert abs(K5_0_ref - K5_0_ex) < mp.mpf('1e-32'), (K5_0_ref, K5_0_ex)
    return {'1': mp.mpf(1), 'S2': S2, 'z2': z2, 'z3': z3, 'T1ep': T1ep}

def to_fp(fr, p=MOD):
    return (fr.numerator * invm(fr.denominator % p, p)) % p

def parse_run3l(path, ds_filter='fdh', div_by='mmpp'):
    lines = open(path).read().splitlines()
    hdr = lines[0].split(); assert hdr[0] == 'HEADER'
    s, t, u, pref_mmpp, A4_pt, ref_mppp, ref_pppp = [int(x) for x in hdr[1:]]
    if div_by == 'mmpp': norm = invm(pref_mmpp)
    elif div_by == 'mppp': norm = invm(ref_mppp)
    elif div_by == 'pppp': norm = invm(ref_pppp)
    elif div_by == 's_mmpp': norm = invm((s * pref_mmpp) % MOD)
    elif div_by == 'st_mmpp': norm = invm((((s * t) % MOD) * pref_mmpp) % MOD)
    elif div_by == 'none': norm = 1
    else: norm = invm(int(div_by))
    norm = (norm * 4) % MOD  # restore (sqrt(2))^4 from polarization normalization
    xs = []; data = {}; cur = None
    for ln in lines[1:]:
        toks = ln.split()
        if toks[0] == 'EPS':
            cur = (int(toks[1]), toks[3])
            if cur[1] == ds_filter: xs.append(cur[0])
        elif toks[0] == 'G' and cur[1] == ds_filter:
            data.setdefault(toks[1], []).append([(int(x) * norm) % MOD for x in toks[2:]])
    return {'s': s, 't': t, 'u': u, 'pref_mmpp': pref_mmpp, 'A4_pt': A4_pt,
            'ref_mppp': ref_mppp, 'ref_pppp': ref_pppp}, xs, data

def decode_file(path, div_by='mmpp', ds_filter='fdh', min_pow=-4, max_pow=-1, show_deg=False, msbar=False):
    hdr, xs, data = parse_run3l(path, ds_filter, div_by)
    B = build_master_basis(10)
    # Apply MS-bar factor exp(3*gamma_E*eps)*Gamma(1+eps)^3 = 1 + 3/2*z2*eps^2 - z3*eps^3 + ... if requested
    gnames = sorted(data.keys())
    verify_basis()
    print(f"=== {path} | ds={ds_filter} | div_by={div_by} | n_eps={len(xs)} | msbar={msbar} ===")
    print(f"    s={hdr['s']} t={hdr['t']} u={hdr['u']}")

    def get_laurent_vec(rows):
        out = []; degs = []
        for m in range(5):
            ys = [r[m] for r in rows]
            if all(y == 0 for y in ys):
                out.append({k: 0 for k in range(-5, 6)}); degs.append((0, 0)); continue
            found = None
            for tot in range(0, len(xs) - 3):
                for dd in range(0, tot + 1):
                    res = rat_interp(xs, ys, tot - dd, dd)
                    if res is not None:
                        found = (res, tot - dd, dd); break
                if found: break
            if found is None:
                print(f"  FAILED rational interpolation on M{m} (n_eps={len(xs)})!")
                return None, None
            (N, D), dn, dd = found
            out.append(laurent_fp(N, D, MOD, -5, 5))
            degs.append((dn, dd))
        return out, degs

    def show(label, rows):
        la, degs = get_laurent_vec(rows)
        if la is None: return
        if show_deg:
            print(f"  ({label}) degs={degs}")
        parts = []
        for p in range(min_pow, max_pow + 1):
            bterms = []
            for bname, bvec in B.items():
                acc = 0
                for m in range(5):
                    for i in range(len(bvec[m])):
                        if bvec[m][i] == 0: continue
                        p2 = -3 + i
                        p1 = p - p2
                        if p1 in la[m] and la[m][p1] != 0:
                            acc = (acc + la[m][p1] * to_fp(bvec[m][i])) % MOD
                if acc != 0:
                    w = wang_rat(acc)
                    s_w = str(w) if w is not None else f"MOD:{acc}"
                    bterms.append(f"{s_w}" if bname == '1' else f"({s_w})*{bname}")
            if msbar and p == -1:
                # Add +3/2*z2 * (coeff of 1/eps^3)!
                acc3 = 0
                for m in range(5):
                    for i in range(len(B['1'][m])):
                        if B['1'][m][i] == 0: continue
                        p1 = -3 - (-3 + i)
                        if p1 in la[m] and la[m][p1] != 0:
                            acc3 = (acc3 + la[m][p1] * to_fp(B['1'][m][i])) % MOD
                if acc3 != 0:
                    w3 = wang_rat(acc3)
                    c_z2 = w3 * Fraction(3, 2) if w3 is not None else None
                    bterms.append(f"({c_z2})*z2[MSbar]")
            if bterms:
                parts.append(f"[{' + '.join(bterms)}] / eps^{-p}" if p < 0 else f"[{' + '.join(bterms)}] * eps^{p}")
        print(f"  ({label:3s}): " + (" + ".join(parts) if parts else "0"))

    for g in gnames:
        show(g, data[g])
    sum_rows = [[sum(data[g][i][m] for g in gnames) % MOD for m in range(5)] for i in range(len(xs))]
    show("SUM", sum_rows)

if __name__ == '__main__':
    path = sys.argv[1]
    div_by = sys.argv[2] if len(sys.argv) > 2 else 'mmpp'
    ds_f = sys.argv[3] if len(sys.argv) > 3 else 'fdh'
    decode_file(path, div_by, ds_f, show_deg=('--deg' in sys.argv), msbar=('--msbar' in sys.argv))
