import sympy as sp

b1, b2, x = sp.symbols('b1 b2 x')
b3 = -b1 - b2
bs = [b1, b2, b3]
bch = [b2 - b3, b3 - b1, b1 - b2]
Db = sp.expand(sum(b**2 for b in bs))
l1, l2, l3, Lam = sp.symbols('l1 l2 l3 Lam')
ls = [l1, l2, l3]
Mo = sp.Rational(1,3)*sum(bch[a]*ls[a] for a in range(3))

def Nb(e):
    return sp.expand(sp.Rational(1,3)*(bch[0]*b1*sp.diff(e, b1) + bch[1]*b2*sp.diff(e, b2)))

# Compute q^{Lam, n} up to n=5 with numerical check on the PDE!
qs = [sp.Integer(1)]
for n in range(1, 6):
    t1 = sp.expand(-sp.Rational(1,2)*Nb(qs[n-1]) + Mo*qs[n-1])
    t2 = sp.expand(-(Db/36)*(n-1)*(Lam - n + 2)*qs[n-2]) if n >= 2 else sp.Integer(0)
    qn = sp.expand((t1 + t2).subs(l3, Lam - l1 - l2))
    qs.append(qn)

# Check PDE: (1 + s*Db*x^2/36) d_x G + (1/2) N_b G - (Mo - Db*Lam*x/36) G = O(x^5)
# Just check coefficient of x^k directly without expanding full product!
Mo_s = sp.expand(Mo.subs(l3, Lam - l1 - l2))
for s in [+1, -1]:
    errs = []
    for k in range(5):
        # coeff of x^k:
        # d_x G -> q_{k+1}/k!
        # s*Db/36 * x^2 d_x G -> (s*Db/36) * q_{k-1}/(k-2)! if k>=2
        # (1/2) Nb(G) -> (1/2) Nb(q_k)/k!
        # -Mo*G -> -Mo*q_k/k!
        # +Db*Lam/36 * x*G -> (Db*Lam/36)*q_{k-1}/(k-1)! if k>=1
        ck = sp.expand(qs[k+1]/sp.factorial(k) + sp.Rational(1,2)*Nb(qs[k])/sp.factorial(k) - Mo_s*qs[k]/sp.factorial(k))
        if k >= 1:
            ck = sp.expand(ck + (Db*Lam/36)*qs[k-1]/sp.factorial(k-1))
        if k >= 2:
            ck = sp.expand(ck + (s*Db/36)*qs[k-1]/sp.factorial(k-2))
        errs.append(sp.simplify(ck))
    print(f"s={s:+d} PDE residuals k=0..4:", errs)

# Check exact factorization G_{l1,l2,l3}(x, b) = g_1(x,b)^l1 g_2(x,b)^l2 g_3(x,b)^l3!
# Compute g_a(x, b) = sum_{k=0}^5 x^k/k! q_k(l=e_a, Lam=1)!
ga = []
for a in range(3):
    sub_e = {l1: int(a==0), l2: int(a==1), Lam: 1}
    ga.append([sp.expand(qs[k].subs(sub_e)) for k in range(6)])
print("\nUnit helicity generator g_1(x, b1, b2) coefficients q_k^{e_1} (k=0..5):")
for k in range(6):
    print(f"  k={k}: {sp.factor(ga[0][k])}")

# Check exact multiplication rule: G_{a+b}(x) == G_a(x) * G_b(x) mod x^6!
def check_mult(va, vb):
    La, Lb = sum(va), sum(vb)
    vc = tuple(va[i]+vb[i] for i in range(3))
    Lc = La + Lb
    qa = [sp.expand(qs[k].subs({l1:va[0], l2:va[1], Lam:La})) for k in range(6)]
    qb = [sp.expand(qs[k].subs({l1:vb[0], l2:vb[1], Lam:Lb})) for k in range(6)]
    qc = [sp.expand(qs[k].subs({l1:vc[0], l2:vc[1], Lam:Lc})) for k in range(6)]
    diffs = []
    for k in range(6):
        conv = sum(sp.binomial(k, j)*qa[j]*qb[k-j] for j in range(k+1))
        diffs.append(sp.simplify(conv - qc[k]))
    print(f"  G_{va} * G_{vb} - G_{vc} (k=0..5): {diffs}")

print("\nCheck EXACT factorization G_{l+m}(x) = G_l(x) * G_m(x):")
check_mult((1,0,0), (0,1,0))
check_mult((1,1,-1), (1,1,-1))   # SDYM x SDYM == SDGR!!
check_mult((2,1,-1), (-1,2,0))
check_mult((1,1,0), (1,0,-1))

# WAIT: ALSO CHECK THE SCALAR-PRODUCT/LOG FORM FOR g_1(x, b1, b2, b3)!
# Compute ln g_1(x, b) up to x^5:
print("\nln g_1(x, b) coefficients (times k!):")
g1 = ga[0]
# Use recursive formula: ln(g) = sum_{k>=1} c_k x^k/k!, with g' = g * (ln g)' -> q_n = sum_{j=0}^{n-1} C(n-1,j) q_j c_{n-j}!
cs = [sp.Integer(0)]
for n in range(1, 6):
    cn = sp.expand(g1[n] - sum(sp.binomial(n-1, j)*g1[j]*cs[n-j] for j in range(1, n)))
    cs.append(cn)
    print(f"  c_{n} (coeff of x^{n}/{n}! in ln g_1) = {sp.factor(cn)}")
    # Test if c_n matches exact formula in (b1, b2, b3)!
print("\nCheck if c_k for g_1+g_2+g_3 = 3*c_0 (i.e. Lam=3, Mo=0 -> purely Db-dependent!):")
c_sum = []
for n in range(1, 6):
    # sum over a=0,1,2 of cs_a[n] = c_n for (1,1,1) (where l1=l2=1, Lam=3)!
    g111 = [sp.expand(qs[k].subs({l1:1, l2:1, Lam:3})) for k in range(6)]
    if n == 1: cs111 = [sp.Integer(0)]
    cn111 = sp.expand(g111[n] - sum(sp.binomial(n-1, j)*g111[j]*cs111[n-j] for j in range(1, n)))
    cs111.append(cn111)
    print(f"  (1,1,1) c_{n} = {sp.factor(cn111)}")
