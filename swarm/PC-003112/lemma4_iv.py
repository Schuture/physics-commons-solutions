"""
Exact directed-rounding (mpmath.iv) verifier for Lemma 4 (Biased Qubit POVM Simulation).

Proves rigorously that for each (p_max, eta, eps_strict) in CERT_SPECS, setting
  eta_cert = eta + eps_strict,   a = (1 - eta_cert) * p_max,
we have 0 < a < 1 - eta_cert and:
  For EVERY 4 unit vectors u_0, u_1, u_2, u_3 in S^2 with 0 in conv(u_0..u_3),
  there exist distinct i, j in {0, 1, 2, 3} and a unit vector b in S^2 such that
      (u_i + a * z_hat) . b > eta_cert
  and -(u_j + a * z_hat) . b > eta_cert.

Zero-trust verification with tag-guided fast checking:
  1. A float64 guide with conservative 1e-6 buffers proposes an exact dyadic split
     (verified 2 * mid == lo + hi in 45-dps mpmath) or a specific kill witness tag
     (C0, C1, C2, C3, C4, C5, C6, or C7 with per-branch witness).
  2. Every single leaf box and symmetry-pruned node is independently verified in
     28-digit outward-rounded interval arithmetic (mpmath.iv) — lazily evaluating
     only the Phi(i,j) and cos() intervals needed by that witness tag! If a tag
     ever fails in mpmath.iv, the box is split further (never falsely accepted).
"""
import os, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["RAYON_NUM_THREADS"] = "1"
import numpy as np
from mpmath import iv, mp

iv.dps = 28
mp.dps = 45

# Cached exact outward-rounded constants (refreshed whenever verify_pair_iv runs)
_PI = iv.pi
_TP = 2 * _PI
_HALF_PI = _PI / 2

# Exact pairs (p_max, eta, eps_strict)
CERT_SPECS = [
    ("0.998", "0.750", "0.00001"),
    ("0.995", "0.750", "0.00005"),
    ("0.99",  "0.750", "0.0001"),
    ("0.98",  "0.750", "0.0001"),
    ("0.96",  "0.750", "0.0001"),
    ("0.91",  "0.760", "0.0001"),
    ("0.88",  "0.775", "0.0001"),
    ("0.83",  "0.785", "0.0001"),
    ("0.73",  "0.795", "0.0001"),
    ("0.60",  "0.802", "0.0001"),
    ("0.51",  "0.806", "0.0001"),
    ("0.31",  "0.811", "0.0001"),
]

def _refresh_consts():
    global _PI, _TP, _HALF_PI
    _PI = iv.pi
    _TP = 2 * _PI
    _HALF_PI = _PI / 2

def iv_sqrt_pos(x):
    lo = max(mp.mpf(0), mp.mpf(x.a))
    hi = max(mp.mpf(0), mp.mpf(x.b))
    if hi == 0:
        return iv.mpf(0)
    return iv.sqrt(iv.mpf([lo, hi]))

def iv_r_lo_hi(l_mp, h_mp):
    one = iv.mpf(1)
    sl = iv_sqrt_pos(one - iv.mpf(l_mp)**2)
    sh = iv_sqrt_pos(one - iv.mpf(h_mp)**2)
    r_lo = min(sl.a, sh.a)
    r_hi = one.b if (l_mp <= 0 <= h_mp) else max(sl.b, sh.b)
    return iv.mpf(r_lo), iv.mpf(r_hi)

def iv_acos_hi(t_lo):
    if t_lo <= -1:
        return _PI.b
    if t_lo >= 1:
        return mp.mpf(0)
    x = iv.mpf(t_lo)
    s = iv_sqrt_pos((iv.mpf(1) - x) / (iv.mpf(1) + x))
    return (2 * iv.atan2(s, iv.mpf(1))).b

def iv_phi_upper(l1, h1, l2, h2, a_iv, eta_iv):
    one = iv.mpf(1)
    eta2 = eta_iv * eta_iv
    c = one + a_iv * a_iv - eta2
    Sl1 = iv_sqrt_pos(c + 2 * a_iv * iv.mpf(l1))
    Sl2 = iv_sqrt_pos(c + 2 * a_iv * iv.mpf(l2))
    z1 = iv.mpf([l1, h1]); z2 = iv.mpf([l2, h2])
    prod = (z1 + a_iv) * (z2 + a_iv)
    N_iv = iv.mpf(Sl1.a) * iv.mpf(Sl2.a) - iv.mpf(prod.b) - eta2
    N_lo = iv.mpf(N_iv.a)
    r1_lo, r1_hi = iv_r_lo_hi(l1, h1)
    r2_lo, r2_hi = iv_r_lo_hi(l2, h2)
    if N_lo.a > 0:
        den_hi = iv.mpf(r1_hi.b) * iv.mpf(r2_hi.b)
        if den_hi.b == 0:
            return mp.mpf(0), True
        T_lo = iv.mpf(N_lo.a) / iv.mpf(den_hi.b)
        if T_lo.a > 1:
            return mp.mpf(0), True
        if T_lo.a <= -1:
            return _PI.b, False
        return iv_acos_hi(T_lo.a), False
    else:
        den_lo = iv.mpf(r1_lo.a) * iv.mpf(r2_lo.a)
        if den_lo.a == 0:
            return _PI.b, False
        T_lo = iv.mpf(N_lo.a) / iv.mpf(den_lo.a)
        if T_lo.a <= -1:
            return _PI.b, False
        if T_lo.a >= 1:
            return mp.mpf(0), True
        return iv_acos_hi(T_lo.a), False

def iv_z_lower_wS(lS, hS, lT, hT):
    w_lo = mp.mpf(0)
    if hS < 0 and hT < 0: return mp.mpf(2)
    if lS > 0 and lT > 0: return mp.mpf(2)
    if hT < 0 and hS > hT:
        v = ((-iv.mpf(hT)) / (iv.mpf(hS) - iv.mpf(hT))).a
        if v > w_lo: w_lo = v
    if lT > 0 and lS < lT:
        v = (iv.mpf(lT) / (iv.mpf(lT) - iv.mpf(lS))).a
        if v > w_lo: w_lo = v
    return w_lo

def iv_farkas_kill(cs_lo, ls, hs):
    if all(c > 0 for c in cs_lo): return True
    L = mp.mpf(0); U = None; ok = True
    for m in range(4):
        c = iv.mpf(cs_lo[m]); l = iv.mpf(ls[m])
        if l.a == 0 and c.a <= 0: ok = False; break
        if l.a > 0 and c.a < 0:
            v = ((-c) / l).b
            if v > L: L = v
        elif l.a < 0:
            v = (c / (-l)).a
            if U is None or v < U: U = v
    if ok and (U is None or L < U): return True
    L2 = mp.mpf(0); U2 = None; ok2 = True
    for m in range(4):
        c = iv.mpf(cs_lo[m]); h = iv.mpf(hs[m])
        if h.b == 0 and c.a <= 0: ok2 = False; break
        if h.b < 0 and c.a < 0:
            v = ((-c) / (-h)).b
            if v > L2: L2 = v
        elif h.b > 0:
            v = (c / h).a
            if U2 is None or v < U2: U2 = v
    if ok2 and (U2 is None or L2 < U2): return True
    return False

def iv_cos_lower(ang_hi, rlo, rhi):
    if ang_hi >= _PI.a:
        return (-iv.mpf(rhi.b)).a
    cmin = iv.cos(iv.mpf([0, ang_hi])).a
    if cmin >= 0:
        return (iv.mpf(rlo.a) * iv.mpf(cmin)).a
    return (iv.mpf(rhi.b) * iv.mpf(cmin)).a

def iv_dot_lower_angle(alo_mpf, ahi_mpf, alpha_iv, rlo, rhi):
    a_lo = iv.mpf(alo_mpf) - alpha_iv
    a_hi = iv.mpf(ahi_mpf) - alpha_iv
    if (iv.mpf(a_hi.b) - iv.mpf(a_lo.a)).b >= _TP.a:
        mc = mp.mpf(-1)
    else:
        k_lo = mp.ceil(((iv.mpf(a_lo.a) - _PI) / _TP).a)
        k_hi = mp.floor(((iv.mpf(a_hi.b) - _PI) / _TP).b)
        if k_lo <= k_hi:
            mc = mp.mpf(-1)
        else:
            mc = min(iv.cos(a_lo).a, iv.cos(a_hi).a)
    if mc >= 0:
        return (iv.mpf(rlo.a) * iv.mpf(mc)).a
    return (iv.mpf(rhi.b) * iv.mpf(mc)).a

def iv_verify_tag(tight, a_iv, eta_iv, tag):
    """Independently verify the proposed kill witness tag in exact outward-rounded mpmath.iv."""
    ls = [tight[0], tight[2], tight[4], tight[6]]
    hs = [tight[1], tight[3], tight[5], tight[7]]
    r_cache = {}
    def get_r(k):
        if k not in r_cache:
            r_cache[k] = iv_r_lo_hi(ls[k], hs[k])
        return r_cache[k]
    P_cache = {}
    def get_P(i, j):
        key = (i, j) if i < j else (j, i)
        if key not in P_cache:
            pv, zw = iv_phi_upper(ls[key[0]], hs[key[0]], ls[key[1]], hs[key[1]], a_iv, eta_iv)
            P_cache[key] = (pv, zw)
        return P_cache[key]

    kind = tag[0]
    if kind == "C0":
        _, i, j = tag
        _, zw = get_P(i, j)
        return zw
    elif kind == "C1a":
        p01, z0 = get_P(0, 1); p12, z1 = get_P(1, 2); p23, z2 = get_P(2, 3); p30, z3 = get_P(3, 0)
        return z0 or z1 or z2 or z3 or (iv.mpf(p01) + p12 + p23 + p30).b < _TP.a
    elif kind == "C1b":
        p02, z0 = get_P(0, 2); p23, z1 = get_P(2, 3); p30, z2 = get_P(3, 0); p01, z3 = get_P(0, 1); p12, z4 = get_P(1, 2)
        if z0 or z1 or z2 or z3 or z4: return True
        return max((iv.mpf(p02)+p23+p30).b, (iv.mpf(p01)+p12+p02).b) < _TP.a
    elif kind == "C1c":
        p13, z0 = get_P(1, 3); p30, z1 = get_P(3, 0); p01, z2 = get_P(0, 1); p12, z3 = get_P(1, 2); p23, z4 = get_P(2, 3)
        if z0 or z1 or z2 or z3 or z4: return True
        return max((iv.mpf(p13)+p30+p01).b, (iv.mpf(p12)+p23+p13).b) < _TP.a
    elif kind == "C2":
        _, i, j, k, l = tag
        Pij, zw = get_P(i, j)
        if zw: return True
        if Pij < _PI.a:
            c = iv.cos(iv.mpf([0, Pij]) / 2).a
            RS = (min(get_r(i)[0].a, get_r(j)[0].a) * iv.mpf(c)).a
            RT = max(get_r(k)[1].b, get_r(l)[1].b)
            if RS + RT > 0:
                w_hi = (iv.mpf(RT) / (iv.mpf(RS) + iv.mpf(RT))).b
                w_lo = iv_z_lower_wS(min(ls[i], ls[j]), max(hs[i], hs[j]), min(ls[k], ls[l]), max(hs[k], hs[l]))
                return w_lo > w_hi
        return False
    elif kind == "C3":
        _, t, i, j, k = tag
        pij, z0 = get_P(i, j); pjk, z1 = get_P(j, k); pik, z2 = get_P(i, k)
        if z0 or z1 or z2: return True
        W_sum = (iv.mpf(pij) + pjk).b
        W = min(W_sum, pik) if (iv.mpf(W_sum) + pik).b < _TP.a else W_sum
        if W < _PI.a:
            c = iv.cos(iv.mpf([0, W]) / 2).a
            RS = (min(get_r(i)[0].a, get_r(j)[0].a, get_r(k)[0].a) * iv.mpf(c)).a
            RT = get_r(t)[1].b
            if RS + RT > 0:
                w_hi = (iv.mpf(RT) / (iv.mpf(RS) + iv.mpf(RT))).b
                w_lo = iv_z_lower_wS(min(ls[i], ls[j], ls[k]), max(hs[i], hs[j], hs[k]), ls[t], hs[t])
                return w_lo > w_hi
        return False
    elif kind == "C4":
        _, s, i, j, k = tag
        RS = get_r(s)[0].a
        RT = max(get_r(i)[1].b, get_r(j)[1].b, get_r(k)[1].b)
        if RS + RT > 0:
            w_hi = (iv.mpf(RT) / (iv.mpf(RS) + iv.mpf(RT))).b
            w_lo = iv_z_lower_wS(ls[s], hs[s], min(ls[i], ls[j], ls[k]), max(hs[i], hs[j], hs[k]))
            return w_lo > w_hi
        return False
    elif kind == "C5":
        _, i = tag
        if get_r(i)[0].a <= 0: return False
        cs = []
        for m in range(4):
            if m == i:
                cs.append(get_r(i)[0].a)
            else:
                pim, zw = get_P(i, m)
                if zw: return True
                cs.append(iv_cos_lower(pim, get_r(m)[0], get_r(m)[1]))
        return iv_farkas_kill(cs, ls, hs)
    elif kind == "C6":
        _, i, j = tag
        if get_r(i)[0].a <= 0 or get_r(j)[0].a <= 0: return False
        Pij, zw = get_P(i, j)
        if zw: return True
        if Pij >= _PI.a: return False
        cs = []
        for m in range(4):
            if m == i or m == j:
                cs.append(iv_cos_lower((iv.mpf(Pij) / 2).b, get_r(m)[0], get_r(m)[1]))
            else:
                pim, z1 = get_P(i, m); pjm, z2 = get_P(j, m)
                if z1 or z2: return True
                ang = min(_PI.b, (iv.mpf(min(pim, pjm)) + iv.mpf(Pij) / 2).b)
                cs.append(iv_cos_lower(ang, get_r(m)[0], get_r(m)[1]))
        return iv_farkas_kill(cs, ls, hs)
    elif kind == "C7":
        _, br_tags = tag
        # Compute all 6 P(i,j) lazily once for all 4 branches
        P = {}
        for i in range(4):
            for j in range(i + 1, 4):
                pv, zw = get_P(i, j)
                if zw: return True
                P[(i, j)] = P[(j, i)] = pv
        alphas = [iv.mpf(0), _PI, _HALF_PI, -_HALF_PI]
        for s02 in (0, 1):
            for s13 in (0, 1):
                gl = [mp.mpf(0)] * 4
                gh = [min(_PI.b, P[(k, (k + 1) % 4)]) for k in range(4)]
                p02 = (0, 1, 2, 3) if s02 == 0 else (2, 3, 0, 1)
                p13 = (1, 2, 3, 0) if s13 == 0 else (3, 0, 1, 2)
                D02 = min(_PI.b, P[(0, 2)]); D13 = min(_PI.b, P[(1, 3)])
                for _ in range(4):
                    for (aa, bb, cc, dd), D in [(p02, D02), (p13, D13)]:
                        gh[aa] = min(gh[aa], (iv.mpf(D) - gl[bb]).b)
                        gh[bb] = min(gh[bb], (iv.mpf(D) - gl[aa]).b)
                        gl[cc] = max(gl[cc], (_TP - D - gh[dd]).a)
                        gl[dd] = max(gl[dd], (_TP - D - gh[cc]).a)
                    for k in range(4):
                        sh = sum((iv.mpf(gh[j]) for j in range(4) if j != k), iv.mpf(0)).b
                        sl = sum((iv.mpf(gl[j]) for j in range(4) if j != k), iv.mpf(0)).a
                        gl[k] = max(gl[k], (_TP - sh).a)
                        gh[k] = min(gh[k], (_TP - sl).b)
                bt = br_tags[(s02, s13)]
                if bt[0] == "empty":
                    dead = any(gl[k] > gh[k] for k in range(4)) or \
                           (iv.mpf(gl[p02[0]]) + gl[p02[1]]).a > D02 or \
                           (iv.mpf(gl[p13[0]]) + gl[p13[1]]).a > D13
                    if not dead: return False
                else:
                    _, i, a_idx = bt
                    if get_r(i)[0].a <= 0: return False
                    i1, i2, i3 = (i+1)%4, (i+2)%4, (i+3)%4
                    alo = [None]*4; ahi = [None]*4
                    alo[i] = mp.mpf(0); ahi[i] = mp.mpf(0)
                    alo[i1] = max(gl[i], (_TP - gh[i1] - gh[i2] - gh[i3]).a)
                    ahi[i1] = min(gh[i], (_TP - gl[i1] - gl[i2] - gl[i3]).b)
                    alo[i2] = max((iv.mpf(gl[i])+gl[i1]).a, (_TP - gh[i2] - gh[i3]).a)
                    ahi[i2] = min((iv.mpf(gh[i])+gh[i1]).b, (_TP - gl[i2] - gl[i3]).b)
                    alo[i3] = max((iv.mpf(gl[i])+gl[i1]+gl[i2]).a, (_TP - gh[i3]).a)
                    ahi[i3] = min((iv.mpf(gh[i])+gh[i1]+gh[i2]).b, (_TP - gl[i3]).b)
                    if a_idx == -1:
                        if not any(alo[m] > ahi[m] for m in range(4)): return False
                    else:
                        if any(alo[m] > ahi[m] for m in range(4)): continue
                        alpha_iv = alphas[a_idx]
                        cs = [iv_dot_lower_angle(alo[m], ahi[m], alpha_iv, get_r(m)[0], get_r(m)[1]) for m in range(4)]
                        if not iv_farkas_kill(cs, ls, hs): return False
        return True
    return False

# Fast float64 guide returning a specific witness tag (or None if not killed)
def _r_bounds_f(l, h):
    ra = np.sqrt(max(0.0, 1.0 - l*l)); rb = np.sqrt(max(0.0, 1.0 - h*h))
    return min(ra, rb), (1.0 if (l <= 0.0 <= h) else max(ra, rb))

def _phi_upper_f(l1, h1, l2, h2, a, eta, buf):
    c = 1.0 + a*a - eta*eta
    Sl1 = np.sqrt(max(0.0, c + 2*a*l1)); Sl2 = np.sqrt(max(0.0, c + 2*a*l2))
    prod_hi = max((l1+a)*(l2+a), (l1+a)*(h2+a), (h1+a)*(l2+a), (h1+a)*(h2+a))
    N_lo = Sl1 * Sl2 - prod_hi - eta*eta - buf
    r1_lo, r1_hi = _r_bounds_f(l1, h1); r2_lo, r2_hi = _r_bounds_f(l2, h2)
    if N_lo > 0:
        den_hi = r1_hi * r2_hi
        if den_hi <= 0: return 0.0
        T = N_lo / den_hi
        if T >= 1.0: return 0.0
        phi = np.arccos(max(-1.0, T))
    else:
        den_lo = r1_lo * r2_lo
        if den_lo <= 0: return np.pi
        T = N_lo / den_lo
        if T <= -1.0: return np.pi
        phi = np.arccos(min(1.0, T))
    return min(np.pi, phi + buf) if phi > 0.0 else 0.0

def _z_lower_wS_f(lS, hS, lT, hT):
    if hS < 0 and hT < 0: return 2.0
    if lS > 0 and lT > 0: return 2.0
    w_lo = 0.0
    if hT < 0 and hS > hT: w_lo = max(w_lo, (-hT) / (hS - hT))
    if lT > 0 and lS < lT: w_lo = max(w_lo, lT / (lT - lS))
    return w_lo

def _farkas_f(cs, ls, hs, buf):
    if cs[0] > buf and cs[1] > buf and cs[2] > buf and cs[3] > buf: return True
    b10 = 10.0 * buf
    L = 0.0; U = 1e12; ok = True
    for m in range(4):
        cm, lm = cs[m], ls[m]
        if lm == 0 and cm <= 0: ok = False; break
        if lm > 0 and cm < 0: L = max(L, (-cm) / lm)
        elif lm < 0: U = min(U, cm / (-lm))
    if ok and L < U - b10: return True
    L2 = 0.0; U2 = 1e12; ok2 = True
    for m in range(4):
        cm, hm = cs[m], hs[m]
        if hm == 0 and cm <= 0: ok2 = False; break
        if hm < 0 and cm < 0: L2 = max(L2, (-cm) / (-hm))
        elif hm > 0: U2 = min(U2, cm / hm)
    return ok2 and L2 < U2 - b10

def _cos_lo_f(ang, rlo, rhi, buf):
    ca = np.cos(min(ang, np.pi))
    return (rlo * ca if ca >= 0 else rhi * ca) - buf

def _dot_lo_f(lo, hi, alpha, rlo, rhi, buf):
    a_lo = lo - alpha; a_hi = hi - alpha
    if a_hi - a_lo >= 2*np.pi or np.ceil((a_lo - np.pi)/(2*np.pi) - 1e-15) <= np.floor((a_hi - np.pi)/(2*np.pi) + 1e-15):
        mc = -1.0 - buf
    else:
        mc = min(np.cos(a_lo), np.cos(a_hi)) - buf
    return (rlo * mc if mc >= 0 else rhi * mc) - buf

def _guide_tag(tight, a_f, eta_f, buf=1e-6):
    b10 = 10.0 * buf
    ls = [float(tight[2*k]) for k in range(4)]
    hs = [float(tight[2*k+1]) for k in range(4)]
    rs = [_r_bounds_f(ls[k], hs[k]) for k in range(4)]
    P = {}
    for i in range(4):
        for j in range(i+1, 4):
            pv = _phi_upper_f(ls[i], hs[i], ls[j], hs[j], a_f, eta_f, buf)
            if pv <= b10: return ("C0", i, j)
            P[(i, j)] = P[(j, i)] = pv
    tp = 2*np.pi - b10
    if P[(0,1)]+P[(1,2)]+P[(2,3)]+P[(3,0)] <= tp: return ("C1a",)
    if max(P[(0,2)]+P[(2,3)]+P[(3,0)], P[(0,1)]+P[(1,2)]+P[(0,2)]) <= tp: return ("C1b",)
    if max(P[(1,3)]+P[(3,0)]+P[(0,1)], P[(1,2)]+P[(2,3)]+P[(1,3)]) <= tp: return ("C1c",)
    for i,j,k,l in [(0,1,2,3),(0,2,1,3),(0,3,1,2),(1,2,0,3),(1,3,0,2),(2,3,0,1)]:
        Pij = P[(i,j)]
        if Pij < np.pi - b10:
            RS = min(rs[i][0], rs[j][0]) * np.cos(0.5*Pij); RT = max(rs[k][1], rs[l][1])
            if RS + RT > 0:
                if _z_lower_wS_f(min(ls[i],ls[j]), max(hs[i],hs[j]), min(ls[k],ls[l]), max(hs[k],hs[l])) > RT/(RS+RT) + b10:
                    return ("C2", i, j, k, l)
    for t,(i,j,k) in [(3,(0,1,2)),(0,(1,2,3)),(1,(2,3,0)),(2,(3,0,1))]:
        Ws = P[(i,j)]+P[(j,k)]; W = min(Ws, P[(i,k)]) if Ws+P[(i,k)] <= tp else Ws
        if W < np.pi - b10:
            RS = min(rs[i][0], rs[j][0], rs[k][0]) * np.cos(0.5*W); RT = rs[t][1]
            if RS + RT > 0:
                if _z_lower_wS_f(min(ls[i],ls[j],ls[k]), max(hs[i],hs[j],hs[k]), ls[t], hs[t]) > RT/(RS+RT) + b10:
                    return ("C3", t, i, j, k)
    for s,(i,j,k) in [(0,(1,2,3)),(1,(0,2,3)),(2,(0,1,3)),(3,(0,1,2))]:
        RS = rs[s][0]; RT = max(rs[i][1], rs[j][1], rs[k][1])
        if RS + RT > 0:
            if _z_lower_wS_f(ls[s], hs[s], min(ls[i],ls[j],ls[k]), max(hs[i],hs[j],hs[k])) > RT/(RS+RT) + b10:
                return ("C4", s, i, j, k)
    for i in range(4):
        if rs[i][0] > 0:
            cs = [rs[i][0] - buf if m==i else _cos_lo_f(P[(i,m)], rs[m][0], rs[m][1], buf) for m in range(4)]
            if _farkas_f(cs, ls, hs, buf): return ("C5", i)
    for i in range(4):
        for j in range(i+1, 4):
            Pij = P[(i,j)]
            if rs[i][0] > 0 and rs[j][0] > 0 and Pij < np.pi - b10:
                cs = [_cos_lo_f(0.5*Pij, rs[m][0], rs[m][1], buf) if m in (i,j) else _cos_lo_f(min(np.pi, min(P[(i,m)],P[(j,m)])+0.5*Pij), rs[m][0], rs[m][1], buf) for m in range(4)]
                if _farkas_f(cs, ls, hs, buf): return ("C6", i, j)
    tp_full = 2.0 * np.pi
    alphas = [0.0, np.pi, 0.5*np.pi, -0.5*np.pi]
    br_tags = {}
    for s02 in (0, 1):
        for s13 in (0, 1):
            gl = [0.0]*4; gh = [min(np.pi, P[(k, (k+1)%4)]) for k in range(4)]
            p02 = (0,1,2,3) if s02==0 else (2,3,0,1)
            p13 = (1,2,3,0) if s13==0 else (3,0,1,2)
            D02 = min(np.pi, P[(0,2)]); D13 = min(np.pi, P[(1,3)])
            for _ in range(4):
                for (aa, bb, cc, dd), D in [(p02, D02), (p13, D13)]:
                    gh[aa] = min(gh[aa], D - gl[bb]); gh[bb] = min(gh[bb], D - gl[aa])
                    gl[cc] = max(gl[cc], tp_full - D - gh[dd]); gl[dd] = max(gl[dd], tp_full - D - gh[cc])
                for k in range(4):
                    gl[k] = max(gl[k], tp_full - sum(gh[j] for j in range(4) if j != k))
                    gh[k] = min(gh[k], tp_full - sum(gl[j] for j in range(4) if j != k))
            if any(gl[k] > gh[k] + b10 for k in range(4)) or gl[p02[0]]+gl[p02[1]] > D02 + b10 or gl[p13[0]]+gl[p13[1]] > D13 + b10:
                br_tags[(s02, s13)] = ("empty",)
                continue
            found = None
            for i in range(4):
                if rs[i][0] <= 0: continue
                i1, i2, i3 = (i+1)%4, (i+2)%4, (i+3)%4
                alo = [0.0]*4; ahi = [0.0]*4
                alo[i1] = max(gl[i], tp_full - gh[i1] - gh[i2] - gh[i3])
                ahi[i1] = min(gh[i], tp_full - gl[i1] - gl[i2] - gl[i3])
                alo[i2] = max(gl[i]+gl[i1], tp_full - gh[i2] - gh[i3])
                ahi[i2] = min(gh[i]+gh[i1], tp_full - gl[i2] - gl[i3])
                alo[i3] = max(gl[i]+gl[i1]+gl[i2], tp_full - gh[i3])
                ahi[i3] = min(gh[i]+gh[i1]+gh[i2], tp_full - gl[i3])
                if any(alo[m] > ahi[m] + b10 for m in range(4)):
                    found = ("farkas", i, -1); break
                for a_idx, alpha in enumerate(alphas):
                    cs = [_dot_lo_f(alo[m], ahi[m], alpha, rs[m][0], rs[m][1], buf) for m in range(4)]
                    if _farkas_f(cs, ls, hs, buf):
                        found = ("farkas", i, a_idx); break
                if found is not None: break
            if found is None: return None
            br_tags[(s02, s13)] = found
    return ("C7", br_tags)

def verify_pair_iv(p_str, eta_str, eps_str):
    _refresh_consts()
    t0 = time.time()
    p_iv = iv.mpf(p_str)
    eta_iv = iv.mpf(eta_str) + iv.mpf(eps_str)
    assert eta_iv.a > iv.mpf(eta_str).b
    a_iv = (iv.mpf(1) - eta_iv) * p_iv
    assert a_iv.a > 0 and (a_iv + eta_iv).b < 1
    a_f = float(a_iv.b); eta_f = float(eta_iv.b)

    stats = [0, 0, 0]
    def recurse(box_mp, depth):
        if depth > stats[2]: stats[2] = depth
        l0, h0, l1, h1, l2, h2, l3, h3 = box_mp
        l1 = max(l1, l0); l2 = max(l2, l0); l3 = max(l3, max(l0, l1))
        if l1 > h1 or l2 > h2 or l3 > h3 or max(h1, h2, h3) < 0:
            stats[1] += 1; return
        tight = [l0, h0, l1, h1, l2, h2, l3, h3]
        tag = _guide_tag(tight, a_f, eta_f, buf=1e-6)
        if tag is not None:
            if iv_verify_tag(tight, a_iv, eta_iv, tag):
                stats[0] += 1; return
        if depth >= 60:
            raise AssertionError(f"Exceeded max depth at {[float(x) for x in tight]}")
        widths = [tight[2*k+1] - tight[2*k] for k in range(4)]
        dim = max(range(4), key=lambda k: widths[k])
        mid = (tight[2*dim] + tight[2*dim+1]) / 2
        assert tight[2*dim] < mid < tight[2*dim+1] and (2 * mid == tight[2*dim] + tight[2*dim+1])
        b1 = list(tight); b1[2*dim+1] = mid
        b2 = list(tight); b2[2*dim] = mid
        recurse(b1, depth + 1)
        recurse(b2, depth + 1)

    root_mp = [mp.mpf(-1), mp.mpf(0), mp.mpf(-1), mp.mpf(1), mp.mpf(-1), mp.mpf(1), mp.mpf(-1), mp.mpf(1)]
    recurse(root_mp, 0)
    print(f"  [mpmath.iv OK] p<={p_str:>5s}, eta>={eta_str}+{eps_str}: {stats[0]:6d} leaves, {stats[1]:5d} empty, max_d={stats[2]:2d}, dt={time.time()-t0:.1f}s", flush=True)
    return stats

def verify_all_lemma4(specs=None):
    if specs is None: specs = CERT_SPECS
    print(f"=== Lemma 4 exact mpmath.iv verification ({iv.dps} dps, {len(specs)} pairs) ===", flush=True)
    out = {}
    for p_s, e_s, eps_s in specs:
        out[(p_s, e_s)] = verify_pair_iv(p_s, e_s, eps_s)
    return out

if __name__ == "__main__":
    verify_all_lemma4()
