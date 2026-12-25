import sympy as sp

tau, X, Y, Z = sp.symbols('tau X Y Z', real=True)
eps = sp.Symbol('eps', real=True)
Tfn = sp.Function('Tfn')(X, Y)
# Exact Gaussian normal coords from t = eps*Tfn(X, Y) in Minkowski:
gradT2 = sp.diff(Tfn, X)**2 + sp.diff(Tfn, Y)**2
gamma = 1 + sp.Rational(1,2)*eps**2*gradT2
t_map = eps*Tfn + tau*gamma
x_map = X + eps*tau*sp.diff(Tfn, X)
y_map = Y + eps*tau*sp.diff(Tfn, Y)
z_map = Z
maps = [t_map, x_map, y_map, z_map]
sc = [tau, X, Y, Z]
eta_m = sp.diag(-1, 1, 1, 1)

def coeff2(expr):
    return sp.simplify(sp.expand(expr).coeff(eps, 2))
def coeff1(expr):
    return sp.simplify(sp.expand(expr).coeff(eps, 1))

g1 = [[sp.Integer(0)]*4 for _ in range(4)]
g2 = [[sp.Integer(0)]*4 for _ in range(4)]
J = [[sp.diff(maps[a], sc[b]) for b in range(4)] for a in range(4)]
for b in range(4):
    for c in range(4):
        s = sum(eta_m[a,a]*J[a][b]*J[a][c] for a in range(4))
        g1[b][c] = coeff1(s)
        g2[b][c] = coeff2(s)

print("=== Gaussian normal (synchronous) coords in EXACT FLAT MINKOWSKI ===")
print("O(eps^1):")
for b in range(4):
    for c in range(b, 4):
        if g1[b][c] != 0: print(f"  g1[{b},{c}] = {g1[b][c]}")
print("O(eps^2):")
for b in range(4):
    for c in range(b, 4):
        if g2[b][c] != 0: print(f"  g2[{b},{c}] = {g2[b][c]}")

# Notice: g_00 = -1, g_0i = 0 identically! (Synchronous / geodesic slicing!)
# K2_ij = -(1/2) d_tau g2_ij:
K2 = [[sp.simplify(-sp.Rational(1,2)*sp.diff(g2[i+1][j+1], tau)) for j in range(3)] for i in range(3)]
print("\n=== O(eps^2) extrinsic curvature K2_ij = -(1/2) d_tau g2_ij (EXACT FLAT MINKOWSKI!) ===")
for i in range(3):
    for j in range(i, 3):
        if K2[i][j] != 0: print(f"  K2[{i+1},{j+1}] = {K2[i][j]}")

# Test concrete Tfn = cos(X) + cos(X+Y):
Tsub = sp.cos(X) + sp.cos(X + Y)
def trig_TT(M):
    def mode(f):
        f_s = sp.expand(f.subs(Tfn, Tsub).doit())
        return sp.integrate(sp.integrate(f_s*sp.cos(2*X+Y), (X, 0, 2*sp.pi)), (Y, 0, 2*sp.pi))/(2*sp.pi**2)
    M_m = [[mode(M[i][j]) for j in range(3)] for i in range(3)]
    e1 = [1, -2, 0]
    v1 = sum(e1[i]*e1[j]*M_m[i][j] for i in range(3) for j in range(3))/sp.Integer(5)
    return sp.simplify((v1 - M_m[2][2])/2)

print("\nMode (2,1) TT_+ of K2 (flat A_ij^TT) in EXACT MINKOWSKI =", trig_TT(K2))
print("WAIT: What happens for York's covariant TT K^{ab}_{TT}?")
print("Recall for g_ij = delta_ij + 2 eps tau T_{,ij} + eps^2 (tau^2 T_{,ik}T_{,kj} - T_{,i}T_{,j}):")
print("  K^i_j = g^{ik} K_{kj} = -eps T_{,ij} + eps^2 tau T_{,ik} T_{,kj} !")
print("  Wait: CHECK THE SIGN! K_{ij} = -eps T_{,ij} - eps^2 tau T_{,ik} T_{,kj}")
print("  g^{ik} = delta^{ik} - 2 eps tau T_{,ik} + O(eps^2)")
print("  So K^i_j = (delta - 2 eps tau H)(-eps H - eps^2 tau H^2) = -eps H + eps^2 tau H^2 !!")
print("  AND for pure-gauge Y^i_j: D_i(K^i_j - (1/3) delta^i_j K) -> let's compute the vector V^i from York decomposition!")
# Compute D_i (K^i_j - (1/3) delta^i_j K) directly for this 2D metric!
# At O(eps), V1_i = -(1/2) T_{,i} (since (LV1)_ij = -T_{,ij} + (1/3) lap T delta_ij)!
# At O(eps^2), (LV2)^i_j = 2 D^i V2_j + ... and Gamma^k_{ij} = eps tau T_{,kij}!
# Check exact divergence D_i (K^{ij} - (1/3) g^{ij} K - (LV1)^{ij}) at O(eps^2)!
# First compute K^{ij} = g^{ik} g^{jl} K_{kl}:
g_sp = [[(1 if i==j else 0) + eps*g1[i+1][j+1] + eps**2*g2[i+1][j+1] for j in range(3)] for i in range(3)]
# inverse to O(eps):
ginv1 = [[-g1[i+1][j+1] for j in range(3)] for i in range(3)]
K1 = [[sp.simplify(-sp.Rational(1,2)*sp.diff(g1[i+1][j+1], tau)) for j in range(3)] for i in range(3)]
# K^{ij} to O(eps^2):
Kuu1 = [[K1[i][j] for j in range(3)] for i in range(3)]
Kuu2 = [[sp.expand(K2[i][j] + sum(ginv1[i][k]*K1[k][j] + K1[i][k]*ginv1[k][j] for k in range(3))) for j in range(3)] for i in range(3)]
# Check Kuu2_ij: -tau H^2 + 2 tau H^2 + 2 tau H^2 = +3 tau H^2!
print("Kuu2[0,1] =", sp.simplify(Kuu2[0][1]))
# Compute Christoffel Gamma^a_{bc} at O(eps)
G1 = [[[sp.Rational(1,2)*(sp.diff(g1[a+1][b+1], sc[c+1]) + sp.diff(g1[a+1][c+1], sc[b+1]) - sp.diff(g1[b+1][c+1], sc[a+1]))
        for c in range(3)] for b in range(3)] for a in range(3)]
# Covariant (LV1)^{ij} with V1^i = -1/2 T_{,i} (so D^i V1^j = g^{ik}(d_k V1^j + Gamma^j_{kl} V1^l)):
V1u = [-sp.Rational(1,2)*sp.diff(Tfn, sc[i+1]) for i in range(3)]
def D_u_V(i, j):
    # O(eps^2) part of g^{ik}(d_k V1^j + Gamma^j_{kl} V1^l)
    t1 = sum(ginv1[i][k]*sp.diff(V1u[j], sc[k+1]) for k in range(3))
    t2 = sum(G1[j][i][l]*V1u[l] for l in range(3))
    return sp.expand(t1 + t2)
# Compare Kuu2^{ij} - (D^i V1^j + D^j V1^i) (modulo trace and flat LV2)!
# Note K1_TF = -H + (1/3) lap T delta = (LV1)_1 => at O(eps^2) we also have Kuu2_trace_part!
# For traceless projection in Fourier space, ignore trace!
rem_york = [[sp.simplify(Kuu2[i][j] - (D_u_V(i,j) + D_u_V(j,i))) for j in range(3)] for i in range(3)]
print("Check Kuu2 - (D^i V1^j + D^j V1^i) [0,1] =", rem_york[0][1])
print("WAIT! Check pure-derivative form: -d_i(tau T_{,k} T_{,kj})? Let's compute TT_+ of rem_york!")
print("Mode (2,1) TT_+ of York (K^{ij} - (LV1)^{ij}) =", trig_TT(rem_york))
# Notice: D_k(tau T_{,k} T_{,i}) = tau (lap T) T_{,i} + tau T_{,k} T_{,ki} — NOT H^2!
# Wait: V1^i = -1/2 T_{,i} => D^i V1^j + D^j V1^i has +2 tau H^2 from ginv1, and -tau T_{,ijk} T_{,k} from G1!
# Whereas d_i(-tau T_{,k} T_{,kj}) = -tau H^2 - tau T_{,ijk} T_{,k}! So subtracting V2^j = -(tau/2) T_{,k} T_{,kj} cancels BOTH H^2 AND T_{,k} T_{,kij}!
# WAIT CHECK THAT!
V2u = [-sp.Rational(1,2)*tau*sum(sp.diff(Tfn, sc[k+1])*sp.diff(Tfn, sc[k+1], sc[j+1]) for k in range(3)) for j in range(3)]
rem_york2 = [[sp.simplify(rem_york[i][j] - (sp.diff(V2u[j], sc[i+1]) + sp.diff(V2u[i], sc[j+1]))) for j in range(3)] for i in range(3)]
print("Check rem_york2[0,1] (after V2 = -(tau/2) T_{,k} T_{,kj}) =", rem_york2[0][1])
print("Mode (2,1) TT_+ of rem_york2 =", trig_TT(rem_york2))
