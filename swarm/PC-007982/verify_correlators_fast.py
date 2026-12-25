import sys, math
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from ads4_lc_lib import get_3pt_closed, b_i, k_i, P1s, z as z_sym

# Fast closed-form bulk integral (NO sp.integrate!) using exact recurrence:
#   J(p, q; A, B) = int_0^oo dz1 z1^p e^{-A z1} int_0^{z1} dz2 z2^q e^{-B z2}
#   Recall: int_0^{z1} z2^q e^{-B z2} dz2 = q!/B^{q+1} * (1 - e^{-B z1} sum_{j=0}^q (B z1)^j / j!)
#   Wait: even simpler! Switch order of integration (no 1/B pole when B=0!):
#   int_0^oo dz2 z2^q e^{-B z2} int_{z2}^oo dz1 z1^p e^{-A z1}
#   = int_0^oo dz2 z2^q e^{-(A+B) z2} * p!/A^{p+1} * sum_{j=0}^p (A z2)^j / j!
#   = (p! / A^{p+1}) * sum_{j=0}^p (A^j / j!) * (q+j)! / (A+B)^{q+j+1} !!
#   Note: here A = u+w > 0 and A+B = u+v > 0 ALWAYS (so ZERO singularities even when u=w or v=w!!)!
def J_ord(p, q, A, B):
    return sum(sp.Rational(math.factorial(p) * math.factorial(q + j), math.factorial(j))
               * A**(j - p - 1) / (A + B)**(q + j + 1)
               for j in range(p + 1))

def I0_fast(p, q, u, v, w):
    # int_0^oo dz1 dz2 z1^p z2^q e^{-u z1 - v z2} * (e^{-w|z1-z2|} - e^{-w(z1+z2)})/(2w)
    t1 = J_ord(p, q, u + w, v - w)
    t2 = J_ord(q, p, v + w, u - w)
    t3 = sp.Integer(math.factorial(p) * math.factorial(q)) / ((u + w)**(p + 1) * (v + w)**(q + 1))
    return sp.together((t1 + t2 - t3) / (2 * w))

def bulk_int_fast(p, q, mm, nn, u, v, w):
    # Exact analytic int_0^oo dz1 dz2 z1^p z2^q e^{-u z1 - v z2} d_{z1}^mm d_{z2}^nn G(z1,z2;w)
    # Using exact distributional derivatives of G(z1,z2;w)!
    def df_exp(pow_z, rate, ord_):
        # coeff poly P(z) such that d_z^ord_(z^pow_z e^{-rate*z}) = P(z) e^{-rate*z}
        t = sp.Symbol('_t')
        return sp.expand(sp.diff(t**pow_z * sp.exp(-rate*t), t, ord_) * sp.exp(rate*t))
    def contact_int(f1_poly, f2_poly, rate):
        t = sp.Symbol('_t')
        prod = sp.Poly(sp.expand(f1_poly * f2_poly), t)
        return sum(c * math.factorial(pw) / rate**(pw + 1) for (pw,), c in prod.terms())
    if mm >= 2:
        t = sp.Symbol('_t')
        c = contact_int(df_exp(p, u, mm - 2), df_exp(q, v, nn), u + v) * (sp.Integer(-1)**(mm - 2 + nn))
        return sp.together(w**2 * bulk_int_fast(p, q, mm - 2, nn, u, v, w) - c)
    if nn >= 2:
        t = sp.Symbol('_t')
        c = contact_int(df_exp(p, u, mm), df_exp(q, v, nn - 2), u + v) * (sp.Integer(-1)**(mm + nn - 2))
        return sp.together(w**2 * bulk_int_fast(p, q, mm, nn - 2, u, v, w) - c)
    if mm == 0 and nn == 0:
        return I0_fast(p, q, u, v, w)
    if mm == 1 and nn == 0:
        # d_{z1} G = (-theta(z1-z2) e^{-w(z1-z2)} + theta(z2-z1) e^{-w(z2-z1)} + e^{-w(z1+z2)}) / 2
        t1 = -J_ord(p, q, u + w, v - w) / 2
        t2 = +J_ord(q, p, v + w, u - w) / 2
        t3 = sp.Integer(math.factorial(p) * math.factorial(q)) / (2 * (u + w)**(p + 1) * (v + w)**(q + 1))
        return sp.together(t1 + t2 + t3)
    if mm == 0 and nn == 1:
        t1 = +J_ord(p, q, u + w, v - w) / 2
        t2 = -J_ord(q, p, v + w, u - w) / 2
        t3 = sp.Integer(math.factorial(p) * math.factorial(q)) / (2 * (u + w)**(p + 1) * (v + w)**(q + 1))
        return sp.together(t1 + t2 + t3)
    if mm == 1 and nn == 1:
        t1 = J_ord(p, q, u + w, v - w)
        t2 = J_ord(q, p, v + w, u - w)
        t3 = sp.Integer(math.factorial(p) * math.factorial(q)) / ((u + w)**(p + 1) * (v + w)**(q + 1))
        c = sp.Integer(math.factorial(p + q)) / (u + v)**(p + q + 1)
        return sp.together(c - (w / 2) * (t1 + t2 + t3))
    raise NotImplementedError((mm, nn))

# 1. Verify propagator integrals symbolically!
u, v, w = sp.symbols('u v w', positive=True)
print("=== 1. Verify propagator integrals ===")
print("  I(0,0,0,0) - 1/((u+v)(u+w)(v+w)) =", sp.simplify(bulk_int_fast(0,0,0,0,u,v,w) - 1/((u+v)*(u+w)*(v+w))))
print("  I(0,0,1,0) - u/((u+v)(u+w)(v+w)) =", sp.simplify(bulk_int_fast(0,0,1,0,u,v,w) - u/((u+v)*(u+w)*(v+w))))
print("  I(0,0,0,1) - v/((u+v)(u+w)(v+w)) =", sp.simplify(bulk_int_fast(0,0,0,1,u,v,w) - v/((u+v)*(u+w)*(v+w))))
print("  I(0,0,1,1) - u*v/((u+v)(u+w)(v+w)) =", sp.simplify(bulk_int_fast(0,0,1,1,u,v,w) - u*v/((u+v)*(u+w)*(v+w))))
# WAIT: check I(0,0,1,0) by direct IBP: int dz1 e^{-u z1} d_{z1} G = +u int e^{-u z1} G (since G(0,z2)=0)!
# Check I(0,0,1,1): int dz1 dz2 e^{-u z1 - v z2} d_{z1} d_{z2} G = u*v * I(0,0,0,0) - [d_{z1} G(0,z2)]?
#   int dz1 e^{-u z1} d_{z1}(d_{z2} G) = -(d_{z2} G)(0, z2) + u * I(0,0,0,1). Since G(0, z2)=0 for all z2, d_{z2} G(0,z2) = 0!
#   So I(0,0,1,1) = u*v / ((u+v)(u+w)(v+w))! EXACT MATCH!
print("  I(1,1,0,0) =", sp.factor(bulk_int_fast(1,1,0,0,u,v,w)))

# 2. Verify SDGR 3-pt correlator vs Chowdhury et al. 2411.04172 eq. (sdg3pt)!
X, b12, E = sp.symbols('X b12 E')
PL_sub = (X + b12*E/3)/sp.sqrt(2)
W3_sdgr = sp.expand(PL_sub**2/E**2 + sp.sqrt(2)*(-sp.Rational(4,3)*b12)*PL_sub/E)
W3_polar = sp.expand(sum(c*E**p for (p,), c in sp.Poly(W3_sdgr*E**2, E).terms() if p < 2)/E**2)
print("\n=== 2. 3-pt SDGR correlator ===")
print("  W_3^{SDGR}(polar in E) =", sp.factor(W3_polar))

# 3. Build 4D null rational kinematics (and verify AdS4 generic-energy 4-pt correlators + Chu-Vandermonde + flat limit!)
lam_l = [(sp.Integer(1),sp.Integer(0)),(sp.Integer(1),sp.Integer(1)),(sp.Integer(1),sp.Integer(2)),(sp.Integer(1),sp.Integer(-1))]
lt3, lt4 = (sp.Integer(1),sp.Integer(3)), (sp.Integer(3),sp.Integer(-1))
lt2 = (-2*lt3[0]+lt4[0], -2*lt3[1]+lt4[1])
lt1 = (-lt3[0]-lt4[0]-lt2[0], -lt3[1]-lt4[1]-lt2[1])
lamt_l = [lt1, lt2, lt3, lt4]
bs_4 = [l[0]*lt[0] for l,lt in zip(lam_l,lamt_l)]
rs_4 = [(l[0]*lt[1]+l[1]*lt[0])/2 for l,lt in zip(lam_l,lamt_l)]
gs_4 = [-l[1]*lt[1] for l,lt in zip(lam_l,lamt_l)]
ks_flat = [(l[0]*lt[1]-l[1]*lt[0])/2 for l,lt in zip(lam_l,lamt_l)]
# Double-check nullness: r^2 + b*g = k_flat^2!
for a in range(4):
    assert rs_4[a]**2 + bs_4[a]*gs_4[a] == ks_flat[a]**2
assert all(x != 0 for x in bs_4) and all(bs_4[p[0]]+bs_4[p[1]] != 0 for p in [(0,1),(0,2),(0,3)])
print("bs_4 =", bs_4, "rs_4 =", rs_4, "ks_flat =", ks_flat)

def eval_W4_ch(perm, h_ext, w, cLR, k_map, w_sign=True):
    if cLR == 0: return sp.Integer(0)
    i1,i2,i3,i4 = perm
    l1,l2,l3,l4 = h_ext[i1], h_ext[i2], h_ext[i3], h_ext[i4]
    rL = get_3pt_closed((l1,l2,w)); rR = get_3pt_closed((l3,l4,-w))
    if rL is None or rR is None: return sp.Integer(0)
    VL_s, _ = rL; VR_s, _ = rR
    bl = [bs_4[k] for k in perm]; rl = [rs_4[k] for k in perm]; kl = [k_map[k] for k in perm]
    bw=-bl[0]-bl[1]; bm=-bl[2]-bl[3]; rw=-rl[0]-rl[1]; rm=-rl[2]-rl[3]
    k12_v = kl[0]+kl[1]; k34_v = kl[2]+kl[3]; kI_v = k_map['I'][perm]
    kw, km = sp.symbols('kw km')
    def sub_v(expr, b_l, r_l, k_l, l_l):
        P1_def = sp.Rational(1,3)*((b_l[1]-b_l[2])*r_l[0]+(b_l[2]-b_l[0])*r_l[1]+(b_l[0]-b_l[1])*r_l[2])
        sub = {b_i[0]:b_l[0], b_i[1]:b_l[1], b_i[2]:b_l[2], k_i[0]:k_l[0], k_i[1]:k_l[1], k_i[2]:k_l[2], P1s:P1_def}
        bf = b_l[0]**l_l[0]*b_l[1]**l_l[1]*b_l[2]**l_l[2]
        return sp.expand(expr.subs(sub))/bf
    VL = sub_v(VL_s, [bl[0],bl[1],bw], [rl[0],rl[1],rw], [kl[0],kl[1],kw], [l1,l2,w])
    VR = sub_v(VR_s, [bl[2],bl[3],bm], [rl[2],rl[3],rm], [kl[2],kl[3],km], [l3,l4,-w])
    pL = sp.Poly(VL, z_sym, kw); pR = sp.Poly(VR, z_sym, km)
    tot = sp.Integer(0)
    for (a, m), cL in pL.terms():
        for (b, n), cR in pR.terms():
            tot += cL*cR*(sp.Integer(-1)**(m+n))*bulk_int_fast(a, b, m, n, k12_v, k34_v, kI_v)
    return sp.simplify(cLR*tot*(sp.Integer(-1)**w if w_sign else 1))

print("\n=== 3. Exact AdS4 4-pt correlators at generic energies (k=[3,5,7,11], ks=13, kt=17, ku=19, E=26) ===")
k_gen = {0:sp.Rational(3), 1:sp.Rational(5), 2:sp.Rational(7), 3:sp.Rational(11),
         'I':{(0,1,2,3):sp.Rational(13), (1,2,3,0):sp.Rational(17), (0,2,3,1):sp.Rational(17), (0,3,1,2):sp.Rational(19)}}
ORD = [(0,1,2,3),(1,2,3,0)]
SYM = [(0,1,2,3),(0,2,3,1),(0,3,1,2)]
def C_chs_s(a,b,c):
    s=a+b+c; return sp.Rational(1, math.factorial(s-1)) if s>=2 and s%2==0 else sp.Integer(0)
al, be = sp.symbols('alpha beta')
def C_dc(p1,p2,p3,a=0):
    sl=p1[0]+p2[0]+p3[0]; sm=p1[1]+p2[1]+p3[1]; sh=sl+sm
    if sh<2 or sh%2!=0 or sl-1-a<0 or sm+a<0: return sp.Integer(0)
    return (al**(sl-1-a)/math.factorial(sl-1-a))*(be**(sm+a)/math.factorial(sm+a))

w4_sdym = sp.simplify(sum(eval_W4_ch(p, (1,1,1,-1), -1, 1, k_gen, True) for p in ORD))
w4_sdgr = sp.simplify(sum(eval_W4_ch(p, (2,2,2,-2), -2, 1, k_gen, True) for p in SYM))
w4_chs_222m2 = sp.simplify(sum(eval_W4_ch(p, (2,2,2,-2), w, C_chs_s(ph[0],ph[1],w)*C_chs_s(ph[2],ph[3],-w), k_gen, True)
                               for p in SYM for ph in [tuple((2,2,2,-2)[k] for k in p)] for w in range(-6,7)))
w4_chs_321m2 = sp.simplify(sum(eval_W4_ch(p, (3,2,1,-2), w, C_chs_s(ph[0],ph[1],w)*C_chs_s(ph[2],ph[3],-w), k_gen, True)
                               for p in SYM for ph in [tuple((3,2,1,-2)[k] for k in p)] for w in range(-6,7)))
print(f"  W_4^{{SDYM}}(1,1,1,-1) = {w4_sdym}  (approx {float(w4_sdym):.6f})")
print(f"  W_4^{{SDGR}}(2,2,2,-2) = {w4_sdgr}  (approx {float(w4_sdgr):.6f})")
print(f"  W_4^{{CHS}}(2,2,2,-2)  = {w4_chs_222m2}  (approx {float(w4_chs_222m2):.6f})")
print(f"  W_4^{{CHS}}(3,2,1,-2)  = {w4_chs_321m2}  (approx {float(w4_chs_321m2):.6f})")

for ep, ref in [(((1,1),(2,0),(0,2),(-1,-1)), w4_chs_222m2), (((2,1),(1,1),(1,0),(-1,-1)), w4_chs_321m2)]:
    he = tuple(sum(x) for x in ep)
    w4_dc = sp.Integer(0)
    for perm in SYM:
        p1,p2,p3,p4 = [ep[k] for k in perm]
        for W in range(-7,8):
            cLR = sp.expand(sum(C_dc(p1,p2,(w,W-w))*C_dc(p3,p4,(-w,w-W)) for w in range(-12,13)))
            if cLR != 0:
                w4_dc += eval_W4_ch(perm, he, W, cLR, k_gen, True)
    L=sum(x[0] for x in ep); M=sum(x[1] for x in ep); H=L+M
    fac = (al**(L-2)/math.factorial(L-2))*(be**M/math.factorial(M))*math.factorial(H-2)
    print(f"  W_4^{{CHS^2}}{ep}: diff from CV*W_4^{{CHS}} = {sp.simplify(w4_dc - fac*ref)}")

# Also check energy-scaling (flat-space limit E = eps -> 0) numerically using complex/real k_a = ks_flat[a] + eps/4
# Wait: for SDYM (1,1,1,-1) in AdS4, compute symbolic total-energy pole residue 1/E!
# Keep k1, k2, k3, k4 exact with k_a -> ks_flat[a] + eps/4 and kI -> sqrt(r_{12}^2 + b_{12}*g_{12})!
print("\n=== 4. Check exact flat-space amplitude residue at E = eps -> 0 (vanishing for chiral theories!) ===")
# Check SDYM (1,1,1,-1) using exact formula with k_a = ks_flat[a] + eps/4!
# Compute s_{12} = (r1+r2)^2 + (b1+b2)(g1+g2) - (k1+k2)^2; note k_I = sqrt(r_{12}^2 + b_{12} g_{12})!
# In the flat limit, k_I^2 = (k1+k2)^2 - s_{12} (Wait: in Euclidean AdS, k_a^2 = -r_a^2 - b_a g_a, so here k_I = sqrt(k12^2 - s12) ->
# just evaluate at exact null 4-momenta with k_a = ks_flat[a] + eps/4, using exact float high-prec (mpmath) or exact rational where k_I is rational!).
# Check ks_flat and s12 values!
for perm in SYM:
    i1,i2,i3,i4 = perm
    kI2 = (rs_4[i1]+rs_4[i2])**2 + (bs_4[i1]+bs_4[i2])*(gs_4[i1]+gs_4[i2])
    print(f"  {perm}: k1+k2={ks_flat[i1]+ks_flat[i2]}, kI^2={kI2}, s12={(ks_flat[i1]+ks_flat[i2])**2 - kI2}")
# Check SDYM 4-pt correlator total-energy pole residue directly at symbolic (b, r, kI) using exact formula!
# In I(0,0,0,0) = 1/(E EL ER), remember E_L = k1+k2+kI, E_R = k3+k4+kI, and at E=0: E_L * E_R = (k1+k2+kI)(-k1-k2+kI) = kI^2 - (k1+k2)^2 = -s_{12}!
# So the residue of 1/E in W_4^{SDYM} IS literally the flat-space amplitude [V_L V_R / (-s_{12}) + t-ch] (with k_w = +k_{12} on L, -k_{12} on R -> i.e. 4D momentum conservation!)!
# Verify numerically at eps = 1e-4, 1e-5, 1e-6 for SDYM (1,1,1,-1) and SDGR (2,2,2,-2) and CHS (3,2,1,-2)!
for name, he, Cf, ch, wr in [
    ("SDYM (1,1,1,-1)", (1,1,1,-1), lambda a,b,c: 1 if a+b+c==1 and all(abs(x)==1 for x in (a,b,c)) else 0, ORD, [-1,1]),
    ("SDGR (2,2,2,-2)", (2,2,2,-2), lambda a,b,c: 1 if a+b+c==2 and all(abs(x)==2 for x in (a,b,c)) else 0, SYM, [-2,2]),
    ("CHS  (3,2,1,-2)", (3,2,1,-2), C_chs_s, SYM, range(-6,7)),
]:
    # Substitute exact kI = sqrt(kI2) evaluated to 30 digits via mpmath/sympy.N!
    k_flat_s = {a: sp.Float(ks_flat[a], 40) for a in range(4)}
    k_flat_s['I'] = {p: sp.sqrt(sp.Float((rs_4[p[0]]+rs_4[p[1]])**2 + (bs_4[p[0]]+bs_4[p[1]])*(gs_4[p[0]]+gs_4[p[1]]), 40)) for p in set(ch)}
    # Check using exact symbolic residue: multiply each channel by E = k1+k2+k3+k4 = eps, keep eps -> 0!
    # For SDYM, I(0,0,0,0) = 1/(E EL ER); for SDGR/CHS, higher powers of 1/E appear!
    # Just evaluate at eps = 1e-3, 1e-4, 1e-5!
    # Note: on the flat-space residue, kI is fixed, so E = k1+k2+k3+k4 = eps -> 0!
    vals = []
    for eps_v in [sp.Rational(1, 100), sp.Rational(1, 1000), sp.Rational(1, 10000)]:
        km = {a: ks_flat[a] + eps_v/4 for a in range(4)}
        km['I'] = {p: sp.sqrt((rs_4[p[0]]+rs_4[p[1]])**2 + (bs_4[p[0]]+bs_4[p[1]])*(gs_4[p[0]]+gs_4[p[1]])).evalf(30) for p in set(ch)}
        val = sum(eval_W4_ch(p, he, w, Cf(tuple(he[k] for k in p)[0], tuple(he[k] for k in p)[1], w)*Cf(tuple(he[k] for k in p)[2], tuple(he[k] for k in p)[3], -w), km, True)
                  for p in ch for w in wr)
        vals.append(complex(val.evalf(20)))
    # Expected scaling if flat amplitude vanishes: E * W_4 (for SDYM), E^3 * W_4 (for SDGR), E^4 * W_4 (for CHS 3,2,1,-2)!
    p_pow = 1 if 'SDYM' in name else (3 if 'SDGR' in name else 4)
    print(f"  {name}: E^{p_pow} W_4 at E=1e-2: {abs(vals[0])*(1e-2)**p_pow:.3e}, at E=1e-3: {abs(vals[1])*(1e-3)**p_pow:.3e}, at E=1e-4: {abs(vals[2])*(1e-4)**p_pow:.3e}  (ratio 1e-3/1e-2 ~{(abs(vals[1])*(1e-3)**p_pow)/(abs(vals[0])*(1e-2)**p_pow + 1e-99):.3f}, 1e-4/1e-3 ~{(abs(vals[2])*(1e-4)**p_pow)/(abs(vals[1])*(1e-3)**p_pow + 1e-99):.3f})")

# Also check the quick NO odd-odd exact explanation (L even, M even vs L odd, M odd)!
print("\n=== 5. Check exact NO odd-odd status (Z_2 orbifold of CHS^2!) ===")
A, B = sp.symbols('A B')
for ep in [((1,1),(1,0),(1,1),(-1,0)), ((2,1),(1,1),(1,0),(0,0)), ((2,1),(1,0),(1,0),(0,0)), ((2,1),(1,1),(1,1),(0,1))]:
    p1,p2,p3,p4 = ep
    L=sum(x[0] for x in ep); M=sum(x[1] for x in ep); H=L+M
    h1,h2,h3,h4 = [sum(x) for x in ep]
    f_w = f_n = sp.Integer(0)
    for W in range(-8, 9):
        n1, n2 = h1+h2+W-1, h3+h4-W-1
        if n1<0 or n2<0 or (h1+h2+W)%2!=0: continue
        sw = sn = sp.Rational(0)
        for w in range(-10, 11):
            v = W - w
            sl1,sm1 = p1[0]+p2[0]+w, p1[1]+p2[1]+v
            sl2,sm2 = p3[0]+p4[0]-w, p3[1]+p4[1]-v
            if sl1>=1 and sm1>=0 and sl2>=1 and sm2>=0:
                val = sp.Rational(1, math.factorial(sl1-1)*math.factorial(sm1)*math.factorial(sl2-1)*math.factorial(sm2))
                sw += val
                if not ((sl1%2==1 and sm1%2==1) or (sl2%2==1 and sm2%2==1)):
                    sn += val
        f_w += sw*(A-B)**n1*(A+B)**n2
        f_n += sn*(A-B)**n1*(A+B)**n2
    print(f"  {ep} (L={L},M={M},H={H}): f_with={sp.factor(f_w)} | f_no={sp.factor(f_n)}")
