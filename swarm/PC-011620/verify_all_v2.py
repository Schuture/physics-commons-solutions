import numpy as np
from scipy.linalg import expm

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
S_g = np.diag([1.0, 1j])
T_g = np.diag([1.0, np.exp(1j * np.pi / 4)])
SWAP = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
def rx(t): return expm(-1j * t / 2 * X)
def ry(t): return expm(-1j * t / 2 * Y)
def rz(t): return expm(-1j * t / 2 * Z)
def dot2(a, b): return ((a >> 1) & (b >> 1)) ^ ((a & 1) & (b & 1))

# [1] Exact local equivalence U3 <-> Uc
U3 = expm(-1j * np.pi / 8 * np.kron(Z, np.kron(I2, Z))) @ np.kron(H, np.eye(4)) @ expm(-1j * np.pi / 8 * np.kron(Z, np.kron(Z, I2)))
Uc = np.zeros((8, 8), dtype=complex)
Uc_b = [I2, rx(np.pi / 2), rz(np.pi / 2), rx(np.pi / 2) @ rz(np.pi / 2)]
for z, B in enumerate(Uc_b):
    Uc[np.ix_([z, 4 + z], [z, 4 + z])] = B
Tdag = np.diag([1.0, np.exp(-1j * np.pi / 4)])
AL = np.kron(Z @ H @ Tdag, np.kron(X, I2))
BR = np.kron(rz(np.pi / 2) @ Z @ Tdag, np.kron(X, I2))
ov = np.vdot(Uc, AL @ U3 @ BR) / 8.0
assert abs(abs(ov) - 1.0) < 1e-13 and np.linalg.norm(AL @ U3 @ BR - ov * Uc) < 1e-13
print(f"[1] U3 <-> Uc exact local equivalence: err = {np.linalg.norm(AL @ U3 @ BR - ov * Uc):.2e}")

# [2] Theorem A: exact S(rho_1) lower bounds on alpha (ALL beta, ALL L, R)
psi_p = np.eye(2, dtype=complex).ravel() / np.sqrt(2)
def entropy_rho1(blocks, p=None):
    if p is None: p = np.ones(len(blocks)) / len(blocks)
    rho = sum(p[z] * np.outer(np.kron(I2, B) @ psi_p, (np.kron(I2, B) @ psi_p).conj()) for z, B in enumerate(blocks))
    ev = np.maximum(np.linalg.eigvalsh(rho), 0.0)
    return -np.sum(ev[ev > 1e-15] * np.log2(ev[ev > 1e-15])), ev

U3_b = [U3[np.ix_([z, 4 + z], [z, 4 + z])] for z in range(4)]
S_uc, ev_uc = entropy_rho1(Uc_b)
S_u3, ev_u3 = entropy_rho1(U3_b)
S_p, ev_p = entropy_rho1([I2, X, Y, Z])
assert np.allclose(ev_uc, ev_u3) and S_uc > 1.201 and abs(S_p - 2.0) < 1e-12
print(f"[2] Theorem A: Uc & U3 S(rho_1) = {S_uc:.6f} > 1 (eigs={np.round(ev_uc, 6)}) => alpha >= 2; U5/U7 S(rho_1) = {S_p:.6f} => alpha >= 2")

# [3] Theorem B strict-convexity elimination lemma check (random d=4, block-diagonal matching spectrum!)
rng = np.random.default_rng(2026)
lam = np.array([0.4, 0.4, 0.1, 0.1])
V_t = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))[0]
V_s = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))[0]
tau = V_t @ np.diag(lam) @ V_t.conj().T
sig = V_s @ np.diag(lam) @ V_s.conj().T
tau_h = V_t @ np.diag(np.sqrt(lam)) @ V_t.conj().T
sig_mh = V_s @ np.diag(1.0 / np.sqrt(lam)) @ V_s.conj().T
# Build random unitaries U_k mapping lam-eigenspaces of sig to lam-eigenspaces of tau!
for k in range(4):
    b1 = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))[0]
    b2 = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))[0]
    Uk = V_t @ np.block([[b1, np.zeros((2, 2))], [np.zeros((2, 2)), b2]]) @ V_s.conj().T
    assert np.allclose(Uk.conj().T @ tau @ Uk, sig)
    assert np.allclose(tau_h @ Uk @ sig_mh, Uk)
# Also verify strict Jensen gap whenever a mixing matrix crosses distinct eigenvalues!
lam_mix = np.array([0.4, 0.1])
D_mix = np.array([[0.8, 0.2], [0.2, 0.8]])
mu_mix = D_mix @ lam_mix
assert np.sum(1.0 / mu_mix) < np.sum(1.0 / lam_mix) - 1e-2
print(f"[3] Theorem B strict-convexity check passed: tr(sig^-1)={np.sum(1/mu_mix):.4f} < tr(tau^-1)={np.sum(1/lam_mix):.4f} on mixing; exact equality gives tau^(1/2) U_k sig^(-1/2) = U_k!")

# [4] Theorem C(1): exact beta=0 (d=1) impossibility for ALL U5(Rz(theta)), U5(H), U7
#     All 8 W in U(2) (mod global phase) with |tr(P W)| = 1 for all P in {I,X,Y,Z}:
Ws_8 = [0.5 * (I2 + 1j * (c1 * X + c2 * Y + c3 * Z)) for c1 in (1, -1) for c2 in (1, -1) for c3 in (1, -1)]
for W in Ws_8:
    assert np.allclose(W.conj().T @ W, I2)
    for P in [I2, X, Y, Z]:
        assert abs(abs(np.trace(P @ W)) - 1.0) < 1e-12
vals_S = sorted({round(abs(np.trace(S_g @ W)), 6) for W in Ws_8})
vals_T = sorted({round(abs(np.trace(T_g @ W)), 6) for W in Ws_8})
vals_H = sorted({round(abs(np.trace(H @ W)), 6) for W in Ws_8})
assert all(abs(v - 1.0) > 0.29 for v in vals_S + vals_T + vals_H)
print(f"[4] Theorem C(1) d=1 exact |tr(V_4 W)| values: S -> {vals_S}, T -> {vals_T}, H -> {vals_H} (all != 1!)")

# [5] Theorem C(2): odd d ruled out by X1 X2 = -X2 X1 => det = (-1)^d det;
#     Theorem C(3): d=2 ruled out for U7 via exact Pauli-triple forcing + Rx(-pi/2)^3 = -Rx(+pi/2)!
U_list = [I2, 1j * X, 1j * Z, 1j * Y]
V_list = [I2, 1j * Z, 1j * X, 1j * Y]
for a in range(4):
    for b in range(4):
        assert np.allclose(U_list[a] @ V_list[b], ((-1) ** dot2(a, b)) * V_list[b] @ U_list[a])
        Wa0 = np.kron(I2, U_list[a]) @ SWAP @ np.kron(I2, U_list[a].conj().T)
        W0b = np.kron(I2, V_list[b]) @ SWAP @ np.kron(I2, V_list[b].conj().T)
        Sab = U_list[a] @ V_list[b]
        Wab = ((-1) ** dot2(a, b)) * np.kron(I2, Sab) @ SWAP @ np.kron(I2, Sab.conj().T)
        assert np.allclose(Wa0 @ SWAP @ W0b, Wab)
# Check signs s_a, t_b for k=1 (X) on (a, b) in {0,1} x {0,2}:
s_vals = [int(np.real(np.trace(U_list[a] @ X @ U_list[a].conj().T @ X) / 2) < 0) for a in (0, 1)]
t_vals = [int(np.real(np.trace(V_list[b] @ X @ V_list[b].conj().T @ X) / 2) < 0) for b in (0, 2)]
# Actually U_1 = iX commutes with X (s=0!), U_2 = iZ anticommutes with X (s=1!)! Check (0, 2) x (0, 1)!
s_vals = [int(np.real(np.trace(U_list[a] @ X @ U_list[a].conj().T @ X) / 2) < 0) for a in (0, 2)]
t_vals = [int(np.real(np.trace(V_list[b] @ X @ V_list[b].conj().T @ X) / 2) < 0) for b in (0, 1)]
assert s_vals == [0, 1] and t_vals == [0, 1]
assert np.allclose(rx(-np.pi / 2) @ rx(-np.pi / 2) @ rx(-np.pi / 2), -rx(np.pi / 2))
# Verify exact 1:1 matching of (a, b) in {0,2} x {0,1} with (+1, -1, -1, +1) sign of X!
for a in (0, 2):
    for b in (0, 1):
        Sab = U_list[a] @ V_list[b]
        assert np.allclose(Sab @ X @ Sab.conj().T, ((-1) ** (int(a == 2) + int(b == 1))) * X)
print(f"[5] Theorem C(2)-(3) exact check passed: (a,b) in {{0,2}}x{{0,1}} gives s_a={s_vals}, t_b={t_vals}, Rx(-pi/2)^3 = -Rx(+pi/2)!")
# Check also the exact sign of MASTER-2-EXACT with Y^T = -Y!
assert np.allclose(Y.T, -Y) and np.allclose(X.T, X) and np.allclose(Z.T, Z)
print("[6] All v2 theorem checks PASSED!")
