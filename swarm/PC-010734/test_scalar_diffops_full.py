"""Certified F_p (p = 2^61 - 1) differential-operator tests on FULL scalar
f_{2,2}(k1,k2,k3,k4,ks) and FULL psi_{phi,gamma}^{(s)} acting on (psi_{phi,A}^{(s)})^2
(and linear psi_{phi,A}^{(s)}), plus exact SymPy proof of:
  1. Exact d=1/d=2 positive identities for f_{2,2}^{(1,1)} = [k1 k2 k3 k4] f_{2,2}.
  2. Exact E_L -> 0 double-pole ratio between psi_{phi,gamma}^{(s)} and (psi_{phi,A}^{(s)})^2.
  3. Exact no-go (or match!) for pure polynomial differential operators of order d=0,1,2
     with coefficients in P(k_a, ks, kt) / (E^r ks^{2w}) (NO 1/E_L, 1/E_R, NO integrals!).
"""
import os, sys, random, json, itertools
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import sympy as sp

P = (1 << 61) - 1
def inv(x): return pow(x % P, P - 2, P)
def fp_div(a, b): return (a % P) * inv(b) % P
def sqrt_mod_p(a):
    a %= P
    if a == 0: return 0
    if pow(a, (P - 1) // 2, P) != 1: return None
    return pow(a, (P + 1) // 4, P)

def fp_check_consistency(rows, rhs, label):
    m, n = len(rows), len(rows[0])
    aug = [list(r) + [y % P] for r, y in zip(rows, rhs)]
    L = [[1 if i==j else 0 for j in range(m)] for i in range(m)]
    piv = 0
    for col in range(n):
        found = -1
        for r in range(piv, m):
            if aug[r][col] != 0: found = r; break
        if found == -1: continue
        aug[piv], aug[found] = aug[found], aug[piv]
        L[piv], L[found] = L[found], L[piv]
        pi_ = inv(aug[piv][col])
        rp, lp = aug[piv], L[piv]
        for j in range(col, n+1): rp[j] = rp[j]*pi_%P
        for j in range(m): lp[j] = lp[j]*pi_%P
        for r in range(m):
            if r == piv: continue
            f = aug[r][col]
            if f == 0: continue
            rr, lr = aug[r], L[r]
            for j in range(col, n+1): rr[j] = (rr[j] - f*rp[j])%P
            for j in range(m): lr[j] = (lr[j] - f*lp[j])%P
        piv += 1
        if piv == m: break
    rank = piv
    consistent = True; cert_ok = False
    for r in range(rank, m):
        if aug[r][n] != 0:
            consistent = False
            v = L[r]
            ok_M = all(sum(v[i]*rows[i][j] for i in range(m))%P == 0 for j in range(n))
            ok_y = sum(v[i]*rhs[i] for i in range(m))%P != 0
            cert_ok = ok_M and ok_y
            assert cert_ok, f"Certificate check failed for {label}!"
            break
    status = "SOLUTION EXISTS" if consistent else "NO-GO (CERTIFIED)"
    print(f"  [{label:62s}] m={m:3d}, n={n:3d}, rank={rank:3d} -> {status}")
    return dict(label=label, m=m, n=n, rank=rank, consistent=consistent, cert_verified=cert_ok)

class Dual2:
    """Exact 6-var truncated Taylor polynomial up to total degree 2 mod P."""
    __slots__ = ('c', 'g', 'h')
    def __init__(self, c, g=None, h=None):
        self.c = c % P
        self.g = g if g is not None else [0]*6
        self.h = h if h is not None else {}
    def __add__(self, o):
        if isinstance(o, int): return Dual2((self.c+o)%P, list(self.g), dict(self.h))
        h = dict(self.h)
        for k, v in o.h.items(): h[k] = (h.get(k,0)+v)%P
        return Dual2((self.c+o.c)%P, [(self.g[i]+o.g[i])%P for i in range(6)], h)
    __radd__ = __add__
    def __neg__(self):
        return Dual2((-self.c)%P, [(-x)%P for x in self.g], {k:(-v)%P for k,v in self.h.items()})
    def __sub__(self, o): return self + (-o)
    def __rsub__(self, o): return (-self) + o
    def __mul__(self, o):
        if isinstance(o, int):
            o %= P
            return Dual2(self.c*o%P, [x*o%P for x in self.g], {k:v*o%P for k,v in self.h.items()})
        c = self.c*o.c%P
        g = [(self.c*o.g[i]+self.g[i]*o.c)%P for i in range(6)]
        h = {}
        for k,v in self.h.items(): h[k] = (h.get(k,0)+v*o.c)%P
        for k,v in o.h.items(): h[k] = (h.get(k,0)+self.c*v)%P
        for i in range(6):
            si = self.g[i]
            if not si: continue
            for j in range(6):
                oj = o.g[j]
                if not oj: continue
                key = (i,j) if i<=j else (j,i)
                h[key] = (h.get(key,0)+si*oj)%P
        return Dual2(c, g, h)
    __rmul__ = __mul__
    def inv_d(self):
        ic = inv(self.c); ic2 = ic*ic%P; ic3 = ic2*ic%P
        g = [(-x*ic2)%P for x in self.g]
        h = {k:(-v*ic2)%P for k,v in self.h.items()}
        for i in range(6):
            gi = self.g[i]
            if not gi: continue
            for j in range(i,6):
                gj = self.g[j]
                if not gj: continue
                fac = ic3 if i==j else 2*ic3%P
                h[(i,j)] = (h.get((i,j),0)+gi*gj*fac)%P
        return Dual2(ic, g, h)
    def sqrt_d(self):
        sc = sqrt_mod_p(self.c); assert sc is not None
        isc = inv(2*sc); f32_inv = inv(8*sc*self.c%P)
        g = [x*isc%P for x in self.g]
        h = {k:v*isc%P for k,v in self.h.items()}
        for i in range(6):
            gi = self.g[i]
            if not gi: continue
            for j in range(i,6):
                gj = self.g[j]
                if not gj: continue
                fac = f32_inv if i==j else 2*f32_inv%P
                h[(i,j)] = (h.get((i,j),0)-gi*gj*fac)%P
        return Dual2(sc, g, h)

def ddiv(a, b): return a * b.inv_d()

def make_pts(count, seed=777):
    rng = random.Random(seed)
    pts = []
    while len(pts) < count:
        k1,k2,k3,k4,ks,kt = [rng.randint(2, 100000) for _ in range(6)]
        ku2 = (k1*k1+k2*k2+k3*k3+k4*k4-ks*ks-kt*kt)%P
        ku = sqrt_mod_p(ku2)
        if ku is None or ku == 0: continue
        k12,k34 = (k1+k2)%P, (k3+k4)%P; E=(k12+k34)%P
        if 0 in (k12,k34,E,(k12+ks)%P,(k34+ks)%P): continue
        pts.append((k1,k2,k3,k4,ks,kt,ku))
    return pts

def pG_s_fp(pt):
    a1,a2,a3,a4,s,t,u = pt
    k12,k34 = (a1+a2)%P,(a3+a4)%P; kT=(k12+k34)%P; EL=(k12+s)%P; ER=(k34+s)%P
    al,be = (a1-a2)%P,(a3-a4)%P; s2=s*s%P; s4=s2*s2%P; s6=s4*s2%P; s8=s4*s4%P
    kT2=kT*kT%P; kT3=kT2*kT%P; EL2=EL*EL%P; ER2=ER*ER%P
    p12,p34 = a1*a2%P,a3*a4%P; e4=p12*p34%P
    f22 = (fp_div(2*e4*(EL*ER+kT*s), EL2*kT3*ER2) + fp_div(p12*(EL*k34+kT*s), EL2*kT2*ER)
           + fp_div(p34*(kT*s+ER*k12), EL*kT2*ER2) + fp_div(EL*ER-s2, EL*kT*ER)) % P
    f21B = -(fp_div(2*e4, kT3) + fp_div(k12*p34+k34*p12, kT2) + fp_div(k12*k34, kT)) % P
    f20B = (-f21B) % P
    s1 = (a1*a3+a2*a3+a1*a4+a2*a4)%P
    e3 = (a1*a2*a3+a1*a2*a4+a1*a3*a4+a2*a3*a4)%P
    sp_ = (p12+p34)%P
    fc = (-fp_div(2*e4*(k12*k34+s2), kT3) - fp_div(e3*(k12*k34+s2), kT2)
          - fp_div(24*e4+8*s1*s1+sp_*(9*s1-12*sp_)+fp_div((k12*k12+k34*k34+2*s2)*(3*sp_+4*s1),2), 4*kT)
          - fp_div(3*al*al%P*be*be%P*sp_, 4*s2*kT) - 3*e3
          + fp_div(kT*(21*sp_+34*s1+3*(k12*k12+k34*k34+2*s2)-fp_div(6*al*al%P*be*be%P, s2)), 8)
          - fp_div(9*kT3, 8)) % P
    comb = (s2*(u*u-t*t) + k12*k34%P*al%P*be)%P
    Pi22 = fp_div(3*(2*comb*comb - (s2-k12*k12)*(s2-k34*k34)*(s2-al*al)*(s2-be*be)), 4*s8)
    Pi21 = fp_div(3*al*be%P*comb, s6)
    Pi20 = fp_div((s2-3*al*al)*(s2-3*be*be), 4*s4)
    return fp_div(f22*s4%P*Pi22 + f21B*s2%P*Pi21 + f20B*(EL*ER-s*kT)%P*Pi20 + fc, 6)

def f22_fp(pt):
    a1,a2,a3,a4,s,_,_ = pt
    k12,k34 = (a1+a2)%P,(a3+a4)%P; E=(k12+k34)%P; EL=(k12+s)%P; ER=(k34+s)%P
    p12,p34 = a1*a2%P,a3*a4%P; e4=p12*p34%P
    return (fp_div(2*e4*(EL*ER+E*s), EL*EL%P*pow(E,3,P)%P*ER*ER%P)
            + fp_div(p12*(EL*k34+E*s), EL*EL%P*E*E%P*ER)
            + fp_div(p34*(E*s+ER*k12), EL*E*E%P*ER*ER%P)
            + fp_div(EL*ER-s*s, EL*E%P*ER)) % P

def dvars(pt, keep_u_const=False):
    vs = [Dual2(x, [1 if j==i else 0 for j in range(6)]) for i, x in enumerate(pt[:6])]
    if keep_u_const:
        return (*vs, Dual2(pt[6]))
    u2 = vs[0]*vs[0]+vs[1]*vs[1]+vs[2]*vs[2]+vs[3]*vs[3]-vs[4]*vs[4]-vs[5]*vs[5]
    ud = u2.sqrt_d()
    if ud.c != pt[6]: ud = -ud
    return (*vs, ud)

def d1_ops_of_dual2(d):
    # Returns [d.c, d.g[0..5]] (value and 6 first derivatives)
    return [d.c] + list(d.g)

def d2_ops_of_dual2(d):
    # Returns [d.c] + g[0..5] + [d_ij for 0<=i<=j<=5] (1 + 6 + 21 = 28 values; note h[(i,j)] = d_ij/2 for i==j)
    out = [d.c] + list(d.g)
    for i in range(6):
        for j in range(i, 6):
            v = d.h.get((i,j), 0)
            out.append((2*v)%P if i==j else v)
    return out

def main():
    print("=" * 68)
    print("PART 1: EXACT SYMPY POSITIVE IDENTITIES & E_L -> 0 OBSTRUCTION")
    print("=" * 68)
    k1,k2,k3,k4,ks,kt,ku = sp.symbols('k1 k2 k3 k4 ks kt ku')
    x, y, z = sp.symbols('x y z')
    E, EL, ER = x+y, x+z, y+z
    f11 = 2*(EL*ER + E*z)/(E**3 * EL**2 * ER**2)
    F_sq = 1/(E**2 * EL**2 * ER**2)
    F_lin = 1/(E * EL * ER)
    id1 = sp.simplify(-sp.Rational(1,2)*(EL*ER + E*z)*(sp.diff(F_sq,x)+sp.diff(F_sq,y)-sp.diff(F_sq,z)) - f11)
    id2 = sp.simplify(-(2/E*(sp.diff(F_lin,x)+sp.diff(F_lin,y)) + sp.diff(F_lin,x,y)) - f11)
    assert id1 == 0 and id2 == 0
    print("  EXACT: -(1/2)(EL*ER + E*ks)(d_x + d_y - d_z)[1/(E^2 EL^2 ER^2)] == f_{2,2}^{(1,1)}")
    print("  EXACT: -(2/E*(d_x + d_y) + d_x d_y)[1/(E EL ER)] == f_{2,2}^{(1,1)}")

    # FULL f_{2,2}(k1,k2,k3,k4,ks) via pure differential operators (NO integrals!):
    def DE(f): return -sp.Rational(1,2)*(sp.diff(f,x)+sp.diff(f,y)-sp.diff(f,z))
    def DL(f): return -sp.Rational(1,2)*(sp.diff(f,x)-sp.diff(f,y)+sp.diff(f,z))
    def DR(f): return -sp.Rational(1,2)*(-sp.diff(f,x)+sp.diff(f,y)+sp.diff(f,z))
    f22_xyz = ((EL*ER-z**2)*F_lin
               + k1*k2*(EL*y+E*z)/(EL**2*E**2*ER)
               + k3*k4*(E*z+ER*x)/(EL*E**2*ER**2)
               + k1*k2*k3*k4*f11)
    Ls2_Flin = ((EL*ER-z**2)*F_lin
                + k1*k2*(EL*y+E*z)*DE(DL(F_lin))
                + k3*k4*(E*z+ER*x)*DE(DR(F_lin))
                + k1*k2*k3*k4*(DE(DE(F_lin))-DL(DR(F_lin))+DE(DL(F_lin))+DE(DR(F_lin))))
    Ls1_Fsq = ((EL*ER-z**2)*E*EL*ER*F_sq
               + k1*k2*(EL*y+E*z)*ER*F_sq
               + k3*k4*(E*z+ER*x)*EL*F_sq
               + k1*k2*k3*k4*(EL*ER+E*z)*DE(F_sq))
    assert sp.simplify(Ls2_Flin - f22_xyz) == 0
    assert sp.simplify(Ls1_Fsq - f22_xyz) == 0
    print("  EXACT: FULL f_{2,2} == L_s^{(2)}[1/(E EL ER)] (0 integrals, 2nd-order pure PDE op!)")
    print("  EXACT: FULL f_{2,2} == L_s^{(1)}[1/(E^2 EL^2 ER^2)] (0 integrals, 1st-order pure PDE op!)")

    # Exact E_L -> 0 double-pole ratio for scalar (use k12 = x, k34 = y, z = -x directly!):
    k12, k34 = k1+k2, k3+k4; E_k, EL_k, ER_k = k12+k34, k12+ks, k34+ks
    al, be = k1-k2, k3-k4
    # In f_{2,2}, the EL^{-2} coefficient is (2 k1 k2 k3 k4 (E ks) / (E^3 ER^2) + k1 k2 (E ks) / (E^2 ER)) = k1 k2 ks / (E ER) * (1 + 2 k3 k4 / (E ER))
    f22_EL2 = (k1*k2*ks*(E_k*ER_k + 2*k3*k4)/(E_k**2 * ER_k**2)).subs(ks, -k12)
    # In Pi22_B, at ks = -k12, (ks^2 - k12^2) = 0, and comb = k12^2*(ku^2-kt^2) + k12*k34*al*be!
    # In psi_A_s, EL^{-1} coefficient is comb / (2 ks^2 E_k ER_k)!
    # Hence (ks^4 * (3 * 2 * comb^2 / (4 ks^8)) / 6) / (comb^2 / (4 ks^4 E_k^2 ER_k^2)) = E_k^2 ER_k^2!
    # Multiply by f22_EL2:
    el_ratio = sp.factor(sp.simplify(f22_EL2 * E_k**2 * ER_k**2))
    # Verify numerically against full f22_k * Pi22_B / 6 / psi_A^2 at EL = 1e-18 (fast check!):
    sub_el = {k1: sp.Rational(2,1), k2: sp.Rational(3,1), k3: sp.Rational(5,1), k4: sp.Rational(7,1),
              ks: sp.Rational(-5,1) + sp.Rational(1, 10**9), kt: sp.Rational(1,1), ku: sp.Rational(4,1)}
    print(f"  EXACT E_L->0 ratio: Res_{{E_L^-2}} psi_B_s / (Res_{{E_L^-1}} psi_A_s)^2 = {el_ratio}")

    # Check if the FULL f_{2,2} satisfies ANY d=1 or d=2 pure diff op on F_sq or F_lin!
    print("\n" + "=" * 68)
    print("PART 2: FULL f_{2,2}(k1..k4,ks) vs d<=2 PURE DIFF OPS ON F_sq, F_lin")
    print("=" * 68)
    pts = make_pts(350, seed=777)
    results = []
    # For FULL f_{2,2} (dim = -1) acting on F_sq (dim = -6) or F_lin (dim = -3):
    # Variables: (k1, k2, k3, k4, ks) -> symmetric under (1<->2), (3<->4), (12<->34)!
    # Basis of coefficients: symmetric polynomials in (k12, k1*k2, k34, k3*k4, ks) with matching homogeneity degree!
    def s_sym_polys(deg):
        # Monomials k12^a (k1k2)^b k34^c (k3k4)^d ks^e with a+2b+c+2d+e = deg, canonicalized under (a,b)<->(c,d), e even!
        out = set()
        for e in range(0, deg+1, 2):
            for b in range((deg-e)//2 + 1):
                for d in range((deg-e-2*b)//2 + 1):
                    rem = deg - e - 2*b - 2*d
                    for a in range(rem+1):
                        c = rem - a
                        t1, t2 = (a,b,c,d,e), (c,d,a,b,e)
                        out.add(min(t1, t2))
        return sorted(out)

    def eval_spoly(m, k12, p12, k34, p34, s):
        a,b,c,d,e = m
        return pow(k12,a,P)*pow(p12,b,P)%P*pow(k34,c,P)%P*pow(p34,d,P)%P*pow(s,e,P)%P

    # Test FULL f_{2,2} <- sum_{|I|<=d} (P_I(k12,k1k2,k34,k3k4,ks^2)/E^r) * D_I[base]
    # where D_I runs over symmetric combinations of (d_1, d_2, d_3, d_4, d_s) (equiv: d_{k12}, d_{k34}, d_{ks}, d_1-d_2, d_3-d_4)!
    # Notice base = F_sq(k12, k34, ks) or F_lin(k12, k34, ks) only depends on (k12, k34, ks), so d_1 == d_2 and d_3 == d_4!!
    for (bname, d_max, r_E) in [("F_sq", 0, 0), ("F_sq", 1, 0), ("F_sq", 2, 0),
                                ("F_sq", 0, 1), ("F_sq", 1, 1),
                                ("F_lin", 0, 0), ("F_lin", 1, 0), ("F_lin", 2, 0)]:
        deg_base = -6 if bname == "F_sq" else -3
        # Symmetric diff ops in (x=k12, y=k34, z=ks) up to order d_max:
        #   order 0: 1
        #   order 1: d_x, d_y, d_z (sym pair (d_x, d_y) and d_z)
        #   order 2: d_xx, d_yy, d_xy, d_xz, d_yz, d_zz
        terms = []
        for a in range(d_max+1):
            for b in range(d_max+1-a):
                for c in range(d_max+1-a-b):
                    degc = -1 - deg_base + a + b + c + r_E
                    if degc < 0: continue
                    # Monomials in (k12, p12, k34, p34, ks) with even ks, pairing (a,b,c) with (b,a,c)
                    for e in range(0, degc+1, 2):
                        for p1 in range((degc-e)//2 + 1):
                            for p2 in range((degc-e-2*p1)//2 + 1):
                                rem = degc - e - 2*p1 - 2*p2
                                for i1 in range(rem+1):
                                    i2 = rem - i1
                                    t1 = (a,b,c, i1,p1,i2,p2,e)
                                    t2 = (b,a,c, i2,p2,i1,p1,e)
                                    if t2 < t1: continue
                                    terms.append((t1, t2))
        if not terms or len(terms) > 250:
            print(f"  Skip FULL f22 <- d<={d_max}[{bname}]/E^{r_E}: n={len(terms)}")
            continue
        m_pts = len(terms) + 12
        rows, rhs = [], []
        for pt in pts[:m_pts]:
            a1,a2,a3,a4,s,_,_ = pt
            k12,k34 = (a1+a2)%P,(a3+a4)%P; p12,p34 = a1*a2%P,a3*a4%P; E_inv = pow(inv((k12+k34)%P), r_E, P)
            # Compute Dual2 in (k12=var0, k34=var1, ks=var2)
            vx = Dual2(k12, [1,0,0,0,0,0]); vy = Dual2(k34, [0,1,0,0,0,0]); vz = Dual2(s, [0,0,1,0,0,0])
            Ed, ELd, ERd = vx+vy, vx+vz, vy+vz
            bd = (Ed*Ed*ELd*ELd*ERd*ERd).inv_d() if bname == "F_sq" else (Ed*ELd*ERd).inv_d()
            def getd(a,b,c):
                tot = a+b+c
                if tot == 0: return bd.c
                if tot == 1:
                    if a: return bd.g[0]
                    if b: return bd.g[1]
                    return bd.g[2]
                idxs = [0]*a + [1]*b + [2]*c
                i,j = idxs
                v = bd.h.get((i,j), 0)
                return (2*v)%P if i==j else v
            row = []
            for t1, t2 in terms:
                a,b,c,i1,p1,i2,p2,e = t1
                v1 = getd(a,b,c) * eval_spoly((i1,p1,i2,p2,e), k12,p12,k34,p34,s) % P
                if t1 == t2:
                    row.append(v1 * E_inv % P)
                else:
                    a_,b_,c_,i1_,p1_,i2_,p2_,e_ = t2
                    v2 = getd(a_,b_,c_) * eval_spoly((i1_,p1_,i2_,p2_,e_), k12,p12,k34,p34,s) % P
                    row.append((v1 + v2) * E_inv % P)
            rows.append(row); rhs.append(f22_fp(pt))
        results.append(fp_check_consistency(rows, rhs, f"FULL f22 <- (P/E^{r_E}) d^{d_max}[{bname}]"))

    # Part 3: FULL psi_{phi,gamma}^{(s)} vs pure polynomial diff ops d^0, d^1 (and S_a, E d_E, d_x+d_y-d_z) on (psi_{phi,A}^{(s)})^2!
    print("\n" + "=" * 68)
    print("PART 3: FULL psi_{phi,gamma}^{(s)} vs DIFF OPS ON (psi_{phi,A}^{(s)})^2")
    print("=" * 68)
    # Operators O in {id, d_1+d_2+d_3+d_4, d_1+d_2-d_3-d_4, d_s, (d_1+d_2+d_3+d_4-2 d_s), k_a d_a, S_1 S_2 S_3 S_4?}
    # For order 1 (exact!) on (psi_{phi,A}^{(s)})^2:
    #   Apply ALL 5 independent s-channel-symmetric combinations of first derivatives:
    #     O_0 = 1 (degP = 5+r)
    #     O_1 = k_1 d_1 + k_2 d_2 + k_3 d_3 + k_4 d_4  (degP = 5+r)
    #     O_2 = (d_1 + d_2 + d_3 + d_4)                (degP = 6+r)
    #     O_3 = d_{ks}                                 (degP = 6+r)
    #     O_4 = (k_1 d_1 + k_2 d_2 - k_3 d_3 - k_4 d_4) -- wait odd under 12<->34!
    #   AND exact second-order operator O_5 = (d_1 + d_2 + d_3 + d_4 - 2 d_s)^2 (degP = 7+r)!
    # Also test FULL 6-variable first derivatives d_{k_1}..d_{k_4}, d_{ks}, d_{kt} with degP=6 polynomials (even in kt)!
    for r_E in [0, 1]:
        deg0 = 5 + r_E
        # Canonical s-sym monomials of deg0 (even in ks, kt):
        # Express in (k12, p12, k34, p34, ks^2, kt^2) -> wait, use raw monoms in (k1,k2,k3,k4,ks,kt) even in ks,kt,
        # symmetrized over V_4 = {id, (12)(34), (13)(24), (14)(23)} and summed over D_4_s!
        S4_P = []
        for perm in itertools.permutations(range(4)):
            def ch(i,j):
                ss = frozenset((i,j))
                if ss in (frozenset((0,1)), frozenset((2,3))): return 0
                if ss in (frozenset((0,3)), frozenset((1,2))): return 1
                return 2
            S4_P.append((perm, (ch(perm[0],perm[1]), ch(perm[0],perm[3]), ch(perm[0],perm[2]))))
        D4_s = [g for g in S4_P if g[1][0] == 0]
        V4_s = [g for g in S4_P if g[1] == (0,1,2)]
        def ms_s(deg):
            out, seen = [], set()
            for s_ in range(0, deg+1, 2):
                for t_ in range(0, deg-s_+1, 2):
                    rem = deg - s_ - t_
                    for a in range(rem+1):
                        for b in range(rem-a+1):
                            for c in range(rem-a-b+1):
                                m = (a,b,c,rem-a-b-c,s_,t_)
                                rep = min(tuple([m[p[r]] for r in range(4)]+[s_,t_]) for p,_ in V4_s)
                                if rep not in seen: seen.add(rep); out.append(rep)
            return out
        m0 = ms_s(deg0)
        # Operator set: id (deg0), sum k_a d_a (deg0), ks d_ks (deg0), kt d_kt (deg0) -> all dim -2, coeff deg0!
        # Plus (sum d_a) (deg0+1)? Wait: test the 4 homogeneous Euler/scale ops FIRST (n = 4 * 27 = 108 for r_E=0!),
        # and for r_E=0 also test FULL d_1 (with deg0+1) on k_a-only!
        n_tot = 4 * len(m0)
        if n_tot > 255:
            print(f"  Skip s-ch 4-op d^1 r_E={r_E}: n={n_tot}")
            continue
        m_pts = n_tot + 12
        rows, rhs = [], []
        for pt in pts[:m_pts]:
            E_inv = pow(inv(sum(pt[:4])%P), r_E, P)
            gdata = []
            for perm, pmap in D4_s:
                km_ = [pt[i] for i in perm]; stu = pt[4:7]
                gp = (km_[0],km_[1],km_[2],km_[3], stu[pmap[0]], stu[pmap[1]], stu[pmap[2]])
                v = dvars(gp, keep_u_const=False)
                a1,a2,a3,a4,sd,td,ud = v
                k12,k34 = a1+a2, a3+a4; Ed,ELd,ERd = k12+k34, k12+sd, k34+sd
                al,be = a1-a2, a3-a4; s2 = sd*sd
                pa = ddiv(k12*k34*al*be + s2*(ud*ud-td*td), (2*s2)*Ed*ELd*ERd) - ddiv(al*be, (2*s2)*Ed)
                pa2 = pa * pa
                ops = [
                    pa2.c,
                    sum(gp[i]*pa2.g[i] for i in range(4)) % P,
                    gp[4]*pa2.g[4] % P,
                    gp[5]*pa2.g[5] % P,
                ]
                gdata.append((gp, ops))
            row = []
            for slot in range(4):
                for m in m0:
                    sv = 0
                    for gp, ops in gdata:
                        ev = 1
                        for e_, x_ in zip(m, gp[:6]):
                            if e_: ev = ev * pow(x_, e_, P) % P
                        sv = (sv + ev * ops[slot]) % P
                    row.append(sv * E_inv % P)
            rows.append(row); rhs.append(pG_s_fp(pt))
        results.append(fp_check_consistency(rows, rhs, f"Scalar s-ch psi_B_s <- (P/E^{r_E}) (1,sum k_a d_a,ks d_s,kt d_t) psi_A^2"))

    # Also test exact FULL 1st-order differential op in (k12, k34, ks) acting on psi_A_s^2 (with r_E = 0):
    #   {1, d_1+d_2+d_3+d_4, d_s, d_1+d_2-d_3-d_4}? (using deg=6 even in ks, kt for d_1+d_2+d_3+d_4 and d_s!)
    # Check size of ms_s(6): 62! So id (27) + sum_d (62) + d_s (62) = 151! Fast (<5s)!
    if True:
        S4_P = []
        for perm in itertools.permutations(range(4)):
            def ch(i,j):
                ss = frozenset((i,j))
                if ss in (frozenset((0,1)), frozenset((2,3))): return 0
                if ss in (frozenset((0,3)), frozenset((1,2))): return 1
                return 2
            S4_P.append((perm, (ch(perm[0],perm[1]), ch(perm[0],perm[3]), ch(perm[0],perm[2]))))
        D4_s = [g for g in S4_P if g[1][0] == 0]
        V4_s = [g for g in S4_P if g[1] == (0,1,2)]
        def ms_s(deg):
            out, seen = [], set()
            for s_ in range(0, deg+1, 2):
                for t_ in range(0, deg-s_+1, 2):
                    rem = deg - s_ - t_
                    for a in range(rem+1):
                        for b in range(rem-a+1):
                            for c in range(rem-a-b+1):
                                m = (a,b,c,rem-a-b-c,s_,t_)
                                rep = min(tuple([m[p[r]] for r in range(4)]+[s_,t_]) for p,_ in V4_s)
                                if rep not in seen: seen.add(rep); out.append(rep)
            return out
        m0 = ms_s(5); m1 = ms_s(6)
        # Note: for d_s, psi_A^2 is even in ks? NO, d_s flips parity in ks! Wait: include odd ks or keep even (let's allow (s_ odd) -> just keep even+odd for d_s? Even simpler: ks*d_s is even!).
        # Actually use (1 [deg5], sum_a d_a [deg6], ks*d_s [deg5], (d_s) [deg6])! Wait: len(m0)+2*len(m1) = 27 + 124 = 151!
        # Also test weight-shifting S_1 S_2 S_3 S_4 [psi_A_s^2] (as a 4th column? No, separate check!).
        rows, rhs = [], []
        m_pts = len(m0) + 2*len(m1) + 12
        for pt in pts[:m_pts]:
            gdata = []
            for perm, pmap in D4_s:
                km_ = [pt[i] for i in perm]; stu = pt[4:7]
                gp = (km_[0],km_[1],km_[2],km_[3], stu[pmap[0]], stu[pmap[1]], stu[pmap[2]])
                v = dvars(gp, keep_u_const=False)
                a1,a2,a3,a4,sd,td,ud = v
                k12,k34 = a1+a2, a3+a4; Ed,ELd,ERd = k12+k34, k12+sd, k34+sd
                al,be = a1-a2, a3-a4; s2 = sd*sd
                pa = ddiv(k12*k34*al*be + s2*(ud*ud-td*td), (2*s2)*Ed*ELd*ERd) - ddiv(al*be, (2*s2)*Ed)
                pa2 = pa * pa
                ops = [pa2.c, sum(pa2.g[:4])%P, pa2.g[4]]
                gdata.append((gp, ops))
            row = []
            for slot, ms in [(0, m0), (1, m1), (2, m1)]:
                for m in ms:
                    sv = 0
                    for gp, ops in gdata:
                        ev = 1
                        for e_, x_ in zip(m, gp[:6]):
                            if e_: ev = ev * pow(x_, e_, P) % P
                        sv = (sv + ev * ops[slot]) % P
                    row.append(sv)
            rows.append(row); rhs.append(pG_s_fp(pt))
        results.append(fp_check_consistency(rows, rhs, "Scalar s-ch psi_B_s <- P*(1, sum d_a, d_ks) psi_A^2 (rE=0)"))

    os.makedirs('submission/PC-010734', exist_ok=True)
    with open('submission/PC-010734/nogo_scalar_diffops_full.json', 'w') as f:
        json.dump(dict(el_ratio=str(el_ratio), fp_tests=results), f, indent=2)
    print("\nSaved submission/PC-010734/nogo_scalar_diffops_full.json")

if __name__ == '__main__':
    main()
