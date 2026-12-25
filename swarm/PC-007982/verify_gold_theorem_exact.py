import sympy as sp

b1, b2, x, Psym, Esym = sp.symbols('b1 b2 x Psym Esym')
b3 = -b1 - b2
bs = [b1, b2, b3]
bch = [b2 - b3, b3 - b1, b1 - b2]
Db = sp.expand(sum(b**2 for b in bs))
l1, l2, l3, Lam = sp.symbols('l1 l2 l3 Lam')

def Nb(e):
    return sp.expand(sp.Rational(1,3)*(bch[0]*b1*sp.diff(e, b1) + bch[1]*b2*sp.diff(e, b2)))

Mo_s = sp.expand(sp.Rational(1,3)*(bch[0]*l1 + bch[1]*l2 + bch[2]*(Lam - l1 - l2)))
qs = [sp.Integer(1)]
for n in range(1, 9):
    t1 = sp.expand(-sp.Rational(1,2)*Nb(qs[n-1]) + Mo_s*qs[n-1])
    t2 = sp.expand(-(Db/36)*(n-1)*(Lam - n + 2)*qs[n-2]) if n >= 2 else sp.Integer(0)
    qs.append(sp.expand(t1 + t2))

gc = [sp.Integer(1)]
cs = [sp.Integer(0)]
print("=== 1. EXACT closed form G = prod_a (1 - bch_a x/6)^{Lam - 2 l_a} vs Metsaev recurrence q^{Lam,n} ===")
for n in range(1, 9):
    cn = sp.expand(-sp.factorial(n-1)*sum((Lam - 2*ll)*(bch[a]/6)**n for a, ll in enumerate([l1,l2,Lam-l1-l2])))
    cs.append(cn)
    gn = sp.expand(sum(sp.binomial(n-1, j)*gc[j]*cs[n-j] for j in range(0, n)))
    gc.append(gn)
    if n <= 5:
        print(f"  n={n} (FULLY SYMBOLIC b1,b2,l1,l2,Lam): diff = {sp.expand(gn - qs[n])}")
    else:
        sub_t = {b1: sp.Rational(2), b2: sp.Rational(3), l1: 3, l2: 4, Lam: 9}
        print(f"  n={n} (b=(2,3,-5), l=(3,4,2)):         diff = {sp.expand((gn - qs[n]).subs(sub_t))}")

print("\n=== 2. EXACT 3-pt Witten integral W_3/Gamma(Lam) vs Polar_E([12]^{l1+l2-l3}[23]^{l2+l3-l1}[31]^{l3+l1-l2}/E^Lam) ===")
for tup in [(1,1,-1), (2,2,-2), (2,2,0), (3,2,-1), (4,1,-1), (2,2,2), (3,3,-1), (4,2,-2), (5,3,-3)]:
    lv = list(tup); Lm = sum(lv)
    G_rat = (Psym - bch[0]*Esym/(3*sp.sqrt(2)))**(Lm - 2*lv[0]) \
          * (Psym - bch[1]*Esym/(3*sp.sqrt(2)))**(Lm - 2*lv[1]) \
          * (Psym - bch[2]*Esym/(3*sp.sqrt(2)))**(Lm - 2*lv[2])
    sub_n = {b1: sp.Rational(2), b2: sp.Rational(3)}
    f_e = sp.series(G_rat.subs(sub_n), Esym, 0, Lm).removeO() / Esym**Lm
    # Also compute exact bulk operator [prod_a (PL - bch_a/(3*sqrt(2))*d_z)^{Lam-2l_a}] z^{Lam-1} and Laplace transform!
    ql = [sp.Integer(1)]
    Mo_v = sp.Rational(1,3)*sum(bch[a]*lv[a] for a in range(3))
    for n in range(1, Lm):
        t1 = sp.expand(-sp.Rational(1,2)*Nb(ql[n-1]) + Mo_v*ql[n-1])
        t2 = sp.expand(-(Db/36)*(n-1)*(Lm - n + 2)*ql[n-2]) if n >= 2 else sp.Integer(0)
        ql.append(sp.expand(t1 + t2))
    W_e = sum((sp.sqrt(2)**n / sp.factorial(n))*ql[n].subs(sub_n)*(Psym/Esym)**(Lm - n) for n in range(Lm))
    print(f"  {str(tup):14s} (Lam={Lm}): diff = {sp.simplify(W_e - f_e)}")
