import sympy as sp

eta, x, y, z = sp.symbols('eta x y z', real=True)
coords = [eta, x, y, z]
a = sp.Function('a')(eta)
H = sp.diff(a, eta)/a
Phi = sp.Function('Phi')(eta, x, y, z)
Psi = sp.Function('Psi')(eta, x, y, z)
T = sp.Function('T')(eta, x, y, z)
L = sp.Function('L')(eta, x, y, z)
xi1 = [T, sp.diff(L, x), sp.diff(L, y), sp.diff(L, z)]

def lie_deriv_g(g, xi, coords):
    n = len(coords)
    out = [[sp.Integer(0)]*n for _ in range(n)]
    for mu in range(n):
        for nu in range(n):
            s = sum(xi[rho]*sp.diff(g[mu][nu], coords[rho]) for rho in range(n))
            s += sum(g[rho][nu]*sp.diff(xi[rho], coords[mu]) for rho in range(n))
            s += sum(g[mu][rho]*sp.diff(xi[rho], coords[nu]) for rho in range(n))
            out[mu][nu] = sp.expand(s)
    return out

g0 = [[sp.Integer(0)]*4 for _ in range(4)]
g0[0][0] = -a**2
for i in range(1,4): g0[i][i] = a**2
g1 = [[sp.Integer(0)]*4 for _ in range(4)]
g1[0][0] = -2*a**2*Phi
for i in range(1,4): g1[i][i] = -2*a**2*Psi
g2 = [[sp.Integer(0)]*4 for _ in range(4)]
g2[0][0] = -2*a**2*Phi**2
for i in range(1,4): g2[i][i] = 2*a**2*Psi**2

L1_g0 = lie_deriv_g(g0, xi1, coords)
g1_hat = [[sp.expand(g1[m][n] + L1_g0[m][n]) for n in range(4)] for m in range(4)]
phi1_hat = sp.simplify(-g1_hat[0][0]/(2*a**2))
beta1_hat = [sp.simplify(g1_hat[0][i]/a**2) for i in range(1,4)]
E1_hat = L
sigma1_hat = [sp.simplify(beta1_hat[i-1] - sp.diff(E1_hat, eta, coords[i])) for i in range(1,4)]
psi1_hat = sp.simplify(-Psi + H*T)

L1_g1 = lie_deriv_g(g1, xi1, coords)
L1_L1_g0 = lie_deriv_g(L1_g0, xi1, coords)
g2_hat = [[sp.expand(g2[m][n] + L1_g1[m][n] + sp.Rational(1,2)*L1_L1_g0[m][n]) for n in range(4)] for m in range(4)]

# Also check the linear-metric parameterization (as in 2111.09163):
# g_{ij}/a^2 = (1 + 2 psi1 + 2 psi2) delta_ij + 2 E1_{,ij} + 2 E2_{,ij} + h2_{ij}
def Y2_exp(i, j):
    return sp.expand(g2_hat[i][j]/a**2 - 4*psi1_hat*sp.diff(E1_hat, coords[i], coords[j])
                     - 2*sum(sp.diff(E1_hat, coords[i], coords[k])*sp.diff(E1_hat, coords[k], coords[j]) for k in range(1,4)))

def Y2_lin(i, j):
    return sp.expand(g2_hat[i][j]/a**2)

c1, c2 = sp.symbols('c1 c2', real=True)
fT1, fT2 = sp.Function('fT1')(eta), sp.Function('fT2')(eta)
fL1, fL2 = sp.Function('fL1')(eta), sp.Function('fL2')(eta)
fPsi1, fPsi2 = sp.Function('fPsi1')(eta), sp.Function('fPsi2')(eta)
fPhi1, fPhi2 = sp.Function('fPhi1')(eta), sp.Function('fPhi2')(eta)

# k1 = (1, 0, 0), k2 = (1, 1, 0) -> k = (2, 1, 0), e1 = (1, -2, 0)/sqrt(5), e2 = (0, 0, 1)
p1 = sp.I*x
p2 = sp.I*(x + y)
subs_modes = {
    T: c1*fT1*sp.exp(p1) + c2*fT2*sp.exp(p2),
    L: c1*fL1*sp.exp(p1) + c2*fL2*sp.exp(p2),
    Psi: c1*fPsi1*sp.exp(p1) + c2*fPsi2*sp.exp(p2),
    Phi: c1*fPhi1*sp.exp(p1) + c2*fPhi2*sp.exp(p2),
}

def get_c1c2(expr):
    e = sp.expand(expr.subs(subs_modes).doit())
    # divide out exp(p1+p2) by setting x=0, y=0 after taking coeff of c1*c2!
    return sp.simplify(sp.diff(e, c1, c2).subs({c1:0, c2:0, x:0, y:0, z:0}))

def TT_plus(M):
    e1 = [1, -2, 0]
    val1 = sum(e1[i]*e1[j]*M[i][j] for i in range(3) for j in range(3))/sp.Integer(5)
    return sp.simplify((val1 - M[2][2])/2)

M_exp = [[get_c1c2(Y2_exp(i+1, j+1)) for j in range(3)] for i in range(3)]
M_lin = [[get_c1c2(Y2_lin(i+1, j+1)) for j in range(3)] for i in range(3)]
M_sig = [[get_c1c2(sigma1_hat[i]*sigma1_hat[j]) for j in range(3)] for i in range(3)]
M_EE  = [[get_c1c2(sum(sp.diff(E1_hat, coords[i+1], coords[k])*sp.diff(E1_hat, coords[k], coords[j+1]) for k in range(1,4))) for j in range(3)] for i in range(3)]
M_pE  = [[get_c1c2(4*psi1_hat*sp.diff(E1_hat, coords[i+1], coords[j+1])) for j in range(3)] for i in range(3)]

h_exp = sp.expand(TT_plus(M_exp))
h_lin = sp.expand(TT_plus(M_lin))
h_sig = sp.expand(TT_plus(M_sig))
h_EE  = sp.expand(TT_plus(M_EE))
h_pE  = sp.expand(TT_plus(M_pE))

print("EXACT h_exp (coeff of c1*c2 in Y2_exp^TT) =", h_exp)
print("h_sig = TT(sigma_i sigma_j) =", h_sig)
print("h_EE  = TT(E_{,ik} E_{,kj}) =", h_EE)
print("h_exp + h_sig + h_EE =", sp.simplify(h_exp + h_sig + h_EE))
print("h_exp + (1/2)h_sig + h_EE =", sp.simplify(h_exp + sp.Rational(1,2)*h_sig + h_EE))
print("h_exp + h_sig + 2*h_EE =", sp.simplify(h_exp + h_sig + 2*h_EE))
print("\nNow check T-only (Phi=Psi=L=0):", sp.simplify(h_exp.subs({fL1:0,fL2:0,fPhi1:0,fPhi2:0,fPsi1:0,fPsi2:0})))
print("Compare h_sig:", h_sig)
print("\nNow check L-only (Phi=Psi=T=0):", sp.simplify(h_exp.subs({fT1:0,fT2:0,fPhi1:0,fPhi2:0,fPsi1:0,fPsi2:0})))
print("Compare h_EE:", h_EE)
print("\nNow check h_lin + h_sig - h_pE - h_EE =", sp.simplify(h_lin + h_sig - h_pE - h_EE))
print("\nNow check 2111.09163 (synchronous gauge: T=0 at linear? No, phi1_hat=0 => T' + HT = -Phi, L' = T):")
print("h_lin (all terms, exp=lin+pE+2EE):", sp.expand(h_lin))
