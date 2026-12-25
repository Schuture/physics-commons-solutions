import numpy as np
from scipy.special import sph_harm

# Test the exact sky-map (l >= 3, m = +-2) spin-2 GW filter on a receptor sky!
# Suppose in wavevector frame k = k * z_hat, we have a redshift sky z(theta, phi) =
#   (1) Scalar SW/ISW:      A_s * (1 - exp(-i(c_s - cos t)*kL)) / (i(c_s - cos t))   [c_s = 1/sqrt(3)]
#   (2) Scalar Doppler:     A_d * cos t
#   (3) Scalar shear E':    A_E * cos^2 t
#   (4) Vector mode V^T:    A_v * sin t cos t * cos phi
#   (5) Local quad V_i V_j: A_VV * sin^2 t * cos(2 phi)   (includes synchronous-gauge Y_{ij}!)
#   (6) True GW h'_+:       A_gw * 0.5 * sin^2 t * cos(2 phi) * (1 - exp(-i(1 - cos t)*kL)) / (i(1 - cos t))
#       (note: for h_+ = exp(i(k z - w t)), e_+ = diag(1,-1,0) -> n^i n^j e_+_{ij} = sin^2 t cos(2 phi))
#   Note: also test a standing GW: 0.5*(w=+k) + 0.5*(w=-k)!

# Gauss-Legendre in mu = cos(theta), uniform in phi:
Nmu, Nphi = 64, 32
mus, wmu = np.polynomial.legendre.leggauss(Nmu)
phis = np.linspace(0, 2*np.pi, Nphi, endpoint=False)
dphi = 2*np.pi / Nphi
MU, PHI = np.meshgrid(mus, phis, indexing='ij')
TH = np.arccos(MU)
S2 = 1.0 - MU**2
W = wmu[:, None] * dphi

def ylm_proj(Z, l, m):
    # scipy sph_harm(m, l, phi, theta)
    Y = sph_harm(m, l, PHI, TH)
    return np.sum(W * np.conj(Y) * Z)

kL = 5.0
cs = 1.0 / np.sqrt(3.0)
def z_scalar(A):  return A * (1.0 - np.exp(-1j*(cs - MU)*kL)) / (1j*(cs - MU))
def z_doppler(A): return A * MU
def z_shear(A):   return A * MU**2
def z_vector(A):  return A * np.sqrt(S2) * MU * np.cos(PHI)
def z_locVV(A):   return A * S2 * np.cos(2*PHI)
def z_gw_trav(A, sgn=1):
    # sgn=+1: traveling along +z (omega = +k), sgn=-1: along -z (omega = -k)
    denom = sgn - MU
    # handle removable singularity at MU = sgn:
    fac = np.where(np.abs(denom) < 1e-10, kL, (1.0 - np.exp(-1j*denom*kL)) / (1j*denom))
    return 0.5 * A * S2 * np.cos(2*PHI) * fac

print("=== Leakage test for (l, m=2) projection (all non-GW terms = 1.0, GW = 0.0) ===")
Z_nonGW = z_scalar(1.0) + z_doppler(1.0) + z_shear(1.0) + z_vector(1.0) + z_locVV(1.0)
for l in [2, 3, 4, 5, 6]:
    c = ylm_proj(Z_nonGW, l, 2)
    print(f"  l={l}, m=2 |non-GW leakage| = {abs(c):.3e}")

print("\n=== GW recovery test using l=3,4,5,6 (m=2), kL=5.0, true A_gw = 1.23+0.45j ===")
A_true = 1.23 + 0.45j
Z_tot = Z_nonGW * 100.0 + z_gw_trav(A_true, sgn=1)  # non-GW 100x larger!
# Transfer function for traveling GW (sgn=+1):
T_plus = {l: ylm_proj(z_gw_trav(1.0, sgn=1), l, 2) for l in [3,4,5,6]}
for l in [3,4,5,6]:
    est = ylm_proj(Z_tot, l, 2) / T_plus[l]
    print(f"  l={l}: |T|={abs(T_plus[l]):.4f}, recovered A_gw = {est:.6f} (err = {abs(est - A_true):.3e})")

print("\n=== Standing wave (arbitrary A_+, A_- = coeff of e^{-iwt} and e^{+iwt}) ===")
# Fit (A_+, A_-) simultaneously from l=3,4,5,6 using 2x2 least squares!
A_p_true = 0.8 - 0.3j
A_m_true = 0.8 + 0.3j  # real cos(wt)!
Z_stand = Z_nonGW * 100.0 + z_gw_trav(A_p_true, sgn=1) + z_gw_trav(A_m_true, sgn=-1)
ls = [3, 4, 5, 6]
M = np.array([[ylm_proj(z_gw_trav(1.0, 1), l, 2), ylm_proj(z_gw_trav(1.0, -1), l, 2)] for l in ls])
b = np.array([ylm_proj(Z_stand, l, 2) for l in ls])
sol, _, _, _ = np.linalg.lstsq(M, b, rcond=None)
print(f"  True:      A_+={A_p_true:.6f}, A_-={A_m_true:.6f}")
print(f"  Recovered: A_+={sol[0]:.6f}, A_-={sol[1]:.6f}")
print(f"  Sum (= h'_+(t_r, k)): true={A_p_true+A_m_true:.6f}, rec={sol[0]+sol[1]:.6f}, err={abs(sum(sol)-(A_p_true+A_m_true)):.3e}")
