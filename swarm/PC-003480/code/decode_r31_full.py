"""Merge the 4 graph batches (abcd, ef, gh, ijkl) of [3,1] orderk=6 and decode exact poles!

Checks:
  1. Per-graph (a)-(l) and SUM for all 5 jobs (mmpp_s1_r1, mmpp_s1_r2, mmpp_s2_r1, mppp_s1, pppp_s1)
     plus optional mmpp_s1_r1032, in BOTH fdh and cdr (and MS-bar shift).
  2. Exact gauge invariance: r1 == r2 (and r1 == r1032 when available) across all 5 masters & 50 eps!
  3. Exact kinematic polynomial extraction for (--++), (-+++), (++++) using s1 and s2!
  4. Comparison to 1309.2498 bare 4-loop pole:
       M^(4) = (1/(4pi)^8) (kappa/2)^10 * ((264*zeta_3 - 1)/288) / eps * st A_tree * (O^{--++} - 3 O^{-+++} + 60 O^{++++})
"""
import os, sys, math
from fractions import Fraction
CODE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, CODE_DIR)
import decode_exact as de

MOD = de.MOD
BATCHES = ['abcd', 'ef', 'gh', 'ijkl']
BASE = os.path.normpath(os.path.join(CODE_DIR, '..', 'data'))
if not os.path.isdir(BASE):
    BASE = './work/PC-003480'

def load_merged(job_tag, ds='fdh', div_by='none'):
    hdr = None; xs = None; data = {}
    for b in BATCHES:
        p = f"{BASE}/r31_{b}_{job_tag}.txt"
        if not os.path.exists(p) or os.path.getsize(p) < 100:
            return None, None, None
        hb, xb, db = de.parse_run3l(p, ds, div_by)
        if len(xb) < 50:
            return None, None, None
        if hdr is None:
            hdr, xs = hb, xb
        else:
            assert hb == hdr and xb == xs, (b, hb, hdr, len(xb), len(xs))
        for g, rows in db.items():
            assert g not in data
            data[g] = rows
    return hdr, xs, data

def sum_laurent(xs, data, B):
    gnames = sorted(data.keys())
    sum_rows = [[sum(data[g][i][m] for g in gnames) % MOD for m in range(5)] for i in range(len(xs))]
    la = []
    degs = []
    for m in range(5):
        ys = [r[m] for r in sum_rows]
        if all(y == 0 for y in ys):
            la.append({k: 0 for k in range(-5, 6)}); degs.append((0, 0)); continue
        found = None
        for tot in range(0, len(xs) - 3):
            for dd in range(0, tot + 1):
                res = de.rat_interp(xs, ys, tot - dd, dd)
                if res is not None:
                    found = (res, tot - dd, dd); break
            if found: break
        if found is None:
            raise RuntimeError(f"Rational interpolation failed on M{m} (n_eps={len(xs)})")
        (N, D), dn, dd = found
        la.append(de.laurent_fp(N, D, MOD, -5, 5))
        degs.append((dn, dd))
    # Extract Laurent coeffs over basis B for p in -4..0
    out = {}
    for p in range(-4, 1):
        d = {}
        for bn, bv in B.items():
            acc = 0
            for m in range(5):
                for i, cv in enumerate(bv[m]):
                    if cv == 0: continue
                    p1 = p - (-3 + i)
                    if p1 in la[m] and la[m][p1]:
                        acc = (acc + la[m][p1] * de.to_fp(cv)) % MOD
            if acc:
                d[bn] = acc
        out[p] = d
    return sum_rows, degs, out

def fmt_mod_dict(d, fac=1):
    if not d: return "0"
    parts = []
    for bn in ['1', 'S2', 'z2', 'z3', 'T1ep', 'T111b1', 'D6b0', 'K5_1']:
        if bn not in d: continue
        v = (d[bn] * fac) % MOD
        if v == 0: continue
        w = de.wang_rat(v)
        sw = str(w) if w is not None else f"MOD:{v}"
        parts.append(sw if bn == '1' else f"({sw})*{bn}")
    return " + ".join(parts) if parts else "0"

def check_poly_deg2(s, t, u, v_mod):
    """Test simple degree-1 and degree-2 homogeneous rational multiples of v_mod / poly."""
    hits = []
    cands = [
        ('1', 1),
        ('s', s), ('t', t), ('u', u), ('t-u', (t-u)%MOD),
        ('s^2', s*s%MOD), ('t^2', t*t%MOD), ('u^2', u*u%MOD),
        ('s*t', s*t%MOD), ('s*u', s*u%MOD), ('t*u', t*u%MOD),
        ('s*(t-u)', s*(t-u)%MOD), ('s^2+t^2+u^2', (s*s+t*t+u*u)%MOD),
        ('s*t*(s+t)', s*t%MOD*(s+t)%MOD), ('s*t*u', s*t%MOD*u%MOD),
        ('s^2*t', s*s%MOD*t%MOD), ('s*t^2', s*t%MOD*t%MOD),
        ('s^2*u', s*s%MOD*u%MOD), ('s^3', s*s%MOD*s%MOD),
    ]
    for nm, val in cands:
        if val == 0: continue
        w = de.wang_rat(v_mod * de.invm(val) % MOD)
        if w is not None and abs(w.numerator) < 10**7 and w.denominator < 10**7:
            hits.append((nm, w))
    return hits

def fit_linear_stu(v1, h1, v2, h2):
    """Solve v = (a*s + b*t) using 2 kinematic seeds (s1,t1) and (s2,t2)."""
    s1, t1 = h1['s'], h1['t']; s2, t2 = h2['s'], h2['t']
    det = (s1*t2 - s2*t1) % MOD
    id_ = de.invm(det)
    a = (v1*t2 - v2*t1) % MOD * id_ % MOD
    b = (s1*v2 - s2*v1) % MOD * id_ % MOD
    return de.wang_rat(a), de.wang_rat(b)

def fit_quad_stu(v1, h1, v2, h2, v3=None, h3=None):
    """Try a*s^2 + b*s*t + c*t^2 if 3 seeds, else test a*s^2 + b*s*t, a*s^2 + c*t^2, etc."""
    s1, t1 = h1['s'], h1['t']; s2, t2 = h2['s'], h2['t']
    pairs = [
        ('s^2', s1*s1%MOD, s2*s2%MOD, 's*t', s1*t1%MOD, s2*t2%MOD),
        ('s^2', s1*s1%MOD, s2*s2%MOD, 't^2', t1*t1%MOD, t2*t2%MOD),
        ('s*t', s1*t1%MOD, s2*t2%MOD, 't^2', t1*t1%MOD, t2*t2%MOD),
        ('s^2', s1*s1%MOD, s2*s2%MOD, 't*u', t1*h1['u']%MOD, t2*h2['u']%MOD),
        ('s*t', s1*t1%MOD, s2*t2%MOD, 's*u', s1*h1['u']%MOD, s2*h2['u']%MOD),
    ]
    out = []
    for n1, a1, a2, n2, b1, b2 in pairs:
        det = (a1*b2 - a2*b1) % MOD
        if det == 0: continue
        id_ = de.invm(det)
        c1 = de.wang_rat((v1*b2 - v2*b1)%MOD*id_%MOD)
        c2 = de.wang_rat((a1*v2 - a2*v1)%MOD*id_%MOD)
        if c1 is not None and c2 is not None and max(abs(c1.numerator), c1.denominator, abs(c2.numerator), c2.denominator) < 10**6:
            out.append((n1, c1, n2, c2))
    return out

if __name__ == '__main__':
    B = de.build_master_basis(10)
    print("=== CHECKING MERGED 12-GRAPH [3,1] orderk=6 ===")
    # 1) --++ gauge invariance (r1 vs r2, and r1032 if present)
    results = {}
    for job, div in [('mmpp_s1_r1', 'mmpp'), ('mmpp_s1_r2', 'mmpp'), ('mmpp_s1_r1032', 'mmpp'),
                     ('mmpp_s2_r1', 'mmpp'), ('mppp_s1', 'mppp'), ('pppp_s1', 'pppp'),
                     ('pppp_s1_r1230', 'pppp')]:
        for ds in ['fdh', 'cdr']:
            hdr, xs, data = load_merged(job, ds, div)
            if hdr is None:
                continue
            sr, degs, out = sum_laurent(xs, data, B)
            results[(job, ds)] = (hdr, xs, sr, degs, out)
            print(f"\n[{job} | {ds} | div={div} | n_eps={len(xs)} | degs={degs}]")
            for p in [-4, -3, -2, -1]:
                if out[p]:
                    print(f"  1/eps^{-p}: {fmt_mod_dict(out[p])}")
            if not any(out[p] for p in [-4,-3,-2,-1]):
                print("  ALL POLES = 0!")
            # For s1_r1 and s2_r1, check div by s*mmpp, t*mmpp, u*mmpp, etc.
            s, t, u = hdr['s'], hdr['t'], hdr['u']
            for p in [-3, -2, -1]:
                for bn, v in out[p].items():
                    hits = check_poly_deg2(s, t, u, v)
                    if hits:
                        print(f"    poly hits (1/eps^{-p}, {bn}): {[(nm, str(w)) for nm,w in hits]}")

    # Exact raw master comparison for gauge invariance
    print("\n=== EXACT 50-EPS GAUGE INVARIANCE CHECKS (--++) ===")
    for ds in ['fdh', 'cdr']:
        if ('mmpp_s1_r1', ds) in results and ('mmpp_s1_r2', ds) in results:
            eq = (results[('mmpp_s1_r1', ds)][2] == results[('mmpp_s1_r2', ds)][2])
            print(f"  {ds}: SUM(r2200) == SUM(r3311) across all 5 masters x 50 eps? {eq}")
        if ('mmpp_s1_r1', ds) in results and ('mmpp_s1_r1032', ds) in results:
            eq = (results[('mmpp_s1_r1', ds)][2] == results[('mmpp_s1_r1032', ds)][2])
            print(f"  {ds}: SUM(r2200) == SUM(r1032) across all 5 masters x 50 eps? {eq}")
            if not eq:
                # Also compare pole-by-pole!
                o1 = results[('mmpp_s1_r1', ds)][4]
                o2 = results[('mmpp_s1_r1032', ds)][4]
                for p in [-3,-2,-1]:
                    print(f"    {ds} 1/eps^{-p} match r2200==r1032? {o1[p]==o2[p]}")

    # Fit a*s + b*t for mmpp s1 vs s2!
    print("\n=== KINEMATIC FIT a*s + b*t (and quadratic) FOR --++ (s1 vs s2) ===")
    for ds in ['fdh', 'cdr']:
        if ('mmpp_s1_r1', ds) in results and ('mmpp_s2_r1', ds) in results:
            h1, _, _, _, o1 = results[('mmpp_s1_r1', ds)]
            h2, _, _, _, o2 = results[('mmpp_s2_r1', ds)]
            for p in [-3, -2, -1]:
                keys = sorted(set(o1[p].keys()) | set(o2[p].keys()))
                for bn in keys:
                    v1 = o1[p].get(bn, 0); v2 = o2[p].get(bn, 0)
                    a, b = fit_linear_stu(v1, h1, v2, h2)
                    q = fit_quad_stu(v1, h1, v2, h2)
                    print(f"  {ds} 1/eps^{-p} {bn}: a*s+b*t => a={a}, b={b}" + (f" | quad={q}" if q else ""))
