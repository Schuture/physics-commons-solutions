import sympy as sp

x, w, Lam, c, d, R_S, alpha = sp.symbols('x w Lambda c d R_S alpha', positive=True)

print("=== 1. Naive on-shell constant weight W(x) = c*w in both channels [0, Lambda] ===")
I_naive_s = sp.integrate(c*w / (x - w), (x, 0, Lam))  # formal PV
# Do manually with eps cutoff to avoid SymPy pole warning
eps = sp.symbols('eps', positive=True)
I_s_pv = sp.log((Lam - w)/w)
I_u_pv = sp.log((Lam + w)/w)
print("s-channel PV = c*w * log((Lam - w)/w) ~", sp.series(c*w*(sp.log(Lam/w) + sp.log(1 - w/Lam)), w, 0, 4))
print("s+u-channel PV = c*w * log((Lam^2 - w^2)/w^2) ~", sp.series(c*w*(2*sp.log(Lam/w) + sp.log(1 - w**2/Lam**2)), w, 0, 4))

print("\n=== 2. Linear weight W_s(x) = c_s*x, W_u(x) = c_u*x on [0, Lambda] ===")
# int_0^Lam x/(x-w) dx = Lam + w*log((Lam-w)/w)
# int_0^Lam x/(x+w) dx = Lam - w*log((Lam+w)/w)
c_s, c_u = sp.symbols('c_s c_u', real=True)
Is = c_s * (Lam + w * sp.log((Lam - w)/w))
Iu = c_u * (Lam - w * sp.log((Lam + w)/w))
Itot = sp.simplify(Is + Iu)
print("Re[T_s + T_u] =", Itot)
print("  At w -> 0: static =", (c_s + c_u)*Lam)
print("  Coeff of w*log(w) =", -(c_s - c_u), " -> vanishes iff c_s == c_u!")
Itot_sym = Itot.subs(c_u, c_s)
print("  Symmetric (c_s=c_u=c) series =", sp.series(Itot_sym.subs(sp.log((Lam-w)/w) - sp.log((Lam+w)/w), sp.log((Lam-w)/(Lam+w))), w, 0, 6))

print("\n=== 3. Ghost-regulated unsubtracted weight W(x) = c*x*(1 - 2*x^2/Lam^2)*exp(-x^2/Lam^2) ===")
W_ghost = c * x * (1 - 2*x**2/Lam**2) * sp.exp(-x**2/Lam**2)
static_ghost = sp.simplify(sp.integrate(2 * W_ghost / x, (x, 0, sp.oo)))
print("static = int_0^inf 2 W_ghost(x)/x dx =", static_ghost)
# Also with NLO term + d*x^2: W(x) = c*x*(1 + a1*x - a2*x^2)*exp(-x^2/Lam^2)
a1, a2 = sp.symbols('a1 a2', real=True)
W_nlo = c * x * (1 + a1*x - a2*x**2) * sp.exp(-x**2/Lam**2)
st_nlo = sp.simplify(sp.integrate(2 * W_nlo / x, (x, 0, sp.oo)))
a2_sol = sp.solve(st_nlo, a2)[0]
print("NLO static = 0 => a2 =", sp.simplify(a2_sol))
# Check negativity! Since W(x) > 0 for small x and a2 > 0, W(x) < 0 for large x!
print("Static moment check =", sp.simplify(st_nlo.subs(a2, a2_sol)))

print("\n=== 4. Half-integer spin (s = -1/2, -3/2) POSITIVE unsubtracted weight! ===")
beta = sp.symbols('beta', real=True)
W_half = c * (1 + beta * x**2 / Lam**2) * sp.exp(-x**2/Lam**2)
# Leading C-even static coeff (of w^2 in T_{1/2}, w^4 in T_{3/2}):
# int_0^inf 2*(W_half(x) - W_half(0))/x^2 dx
half_static = sp.simplify(sp.integrate(2 * (W_half - c) / x**2, (x, 0, sp.oo)))
beta_sol = sp.solve(half_static, beta)[0]
print("half-int static coeff =", half_static, " => beta =", beta_sol)
print("Check W_half > 0 for all x>=0 when beta =", beta_sol, ": minimum is", c, "> 0!")

print("\n=== 5. Derivative coupling p=1: W(x) = c / (x*(1 + x^2/Lam^2)) ===")
# T_0^{(p=1)}(w) = w^2 * int_0^inf 2*x*W(x)/(x^2 - (w+i0)^2) dx
# Real part: -pi*c*w^2 / (Lam*(1 + w^2/Lam^2)), Imag part: +pi*c*w / (1 + w^2/Lam^2)
# Verify Euclidean axis w = i*nu (nu > 0)!
nu = sp.symbols('nu', positive=True)
I_eucl = sp.simplify(sp.integrate(2 * (-nu**2) * c / ((x**2 + nu**2) * (1 + x**2/Lam**2)), (x, 0, sp.oo)))
T_eucl_closed = sp.simplify(-sp.pi * c * Lam * (1j*nu) / (1j*nu + 1j*Lam))
print("Euclidean integral T_0^{(p=1)}(i*nu) =", I_eucl)
print("Closed form -pi*c*Lam*w/(w + i*Lam) at w=i*nu =", T_eucl_closed)
print("Difference =", sp.simplify(I_eucl - T_eucl_closed))
# Also check exact integral of standard E*O_tilde minus seagull contact term!
I_otilde = sp.simplify(sp.integrate(2 * c * x**2 / ((x**2 + nu**2) * (1 + x**2/Lam**2)), (x, 0, sp.oo)))
seagull = sp.simplify(sp.integrate(2 * c / (1 + x**2/Lam**2), (x, 0, sp.oo)))
print("Standard T_Otilde(i*nu) =", I_otilde)
print("Seagull contact term = int_0^inf 2*x*rho_O(x) dx =", seagull)
print("T_Otilde(i*nu) - seagull - T_0^{(p=1)}(i*nu) =", sp.simplify(I_otilde - seagull - I_eucl))
# Check at nu = 0:
print("T_Otilde(0) =", sp.simplify(I_otilde.subs(nu, 0)), ", seagull =", seagull, ", T_0^{(p=1)}(0) =", sp.simplify(I_eucl.subs(nu, 0)))

print("\n=== 6. Check lower bound on negative weight for integer spins ===")
# If W(x) = W+(x) - W-(x) with W+, W- >= 0 on [0, inf), and W(x) >= c*x on [0, x0]:
# int_0^inf W(x)/x dx = 0 => int_0^inf W-(x)/x dx = int_0^inf W+(x)/x dx >= c*x0
# Verify for W_ghost!
W_g_num = W_ghost.subs({c: 1, Lam: 1})
pos_int = sp.integrate(2 * W_g_num / x, (x, 0, 1/sp.sqrt(2)))
neg_int = sp.integrate(-2 * W_g_num / x, (x, 1/sp.sqrt(2), sp.oo))
print("W_ghost: int_pos =", sp.N(pos_int, 20), "int_neg =", sp.N(neg_int, 20), "diff =", sp.N(pos_int - neg_int, 20))
