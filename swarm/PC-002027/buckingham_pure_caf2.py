"""
buckingham_pure_caf2.py — Exact 12-atom triclinic Ewald elastic constants
(C11, C12, K, C44_clamped, C44_relaxed, and Kleinman internal F-sublattice
shift) for pure fluorite CaF2 using the Buckingham parameters of Li et al.
(arXiv:2610.04205 App. D; Dessovic et al. 2014).
"""
import numpy as np
from scipy.special import erfc
from scipy.optimize import minimize_scalar

KE = 14.39964547842567
GPA = 160.2176634


def pair(s1, s2):
    if s1 > s2:
        s1, s2 = s2, s1
    if s1 == 0 and s2 == 1:
        return (3400.0, 0.2664, 0.0)   # Ca-F
    if s1 == 1 and s2 == 1:
        return (911.69, 0.2707, 13.8)  # F-F
    return (0.0, 1.0, 0.0)


SP = [0] * 4 + [1] * 8
Q = np.array([2.0] * 4 + [-1.0] * 8)
FRAC0 = np.array([
    [0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0],
    [0.25, 0.25, 0.25], [0.25, 0.75, 0.75], [0.75, 0.25, 0.75], [0.75, 0.75, 0.25],
    [0.75, 0.75, 0.75], [0.75, 0.25, 0.25], [0.25, 0.75, 0.25], [0.25, 0.25, 0.75],
], float)
F_SIGN = np.array([0] * 4 + [1] * 4 + [-1] * 4, float)


def energy_per_fu(H, uz=0.0):
    V = abs(np.linalg.det(H))
    rcut, alpha = 10.5, 0.45
    nmax = 3
    shifts = np.array([[i, j, k] for i in range(-nmax, nmax + 1)
                       for j in range(-nmax, nmax + 1) for k in range(-nmax, nmax + 1)], float)
    Rsh = shifts @ H.T
    frac = FRAC0.copy()
    frac[:, 2] += F_SIGN * uz
    pos = frac @ H.T
    E_sr = 0.0
    E_rc = 0.0
    for i in range(12):
        for j in range(12):
            A, rho, C6 = pair(SP[i], SP[j])
            dv = (pos[j] - pos[i])[None, :] + Rsh
            r = np.linalg.norm(dv, axis=1)
            rm = r[(r > 1e-8) & (r < rcut)]
            E_rc += 0.5 * KE * Q[i] * Q[j] * np.sum(erfc(alpha * rm) / rm)
            if A > 0:
                E_sr += 0.5 * np.sum(A * np.exp(-rm / rho) - (C6 / rm**6 if C6 > 0 else 0.0))
    B = 2.0 * np.pi * np.linalg.inv(H).T
    kcut = 2.0 * alpha * 4.8
    mmax = 5
    ms = np.array([[i, j, k] for i in range(-mmax, mmax + 1)
                   for j in range(-mmax, mmax + 1) for k in range(-mmax, mmax + 1)
                   if (i, j, k) != (0, 0, 0)], float)
    kvecs = ms @ B.T
    k2 = np.sum(kvecs**2, axis=1)
    km = k2 < kcut**2
    kvecs, k2 = kvecs[km], k2[km]
    phase = kvecs @ pos.T
    Sk_r, Sk_i = np.cos(phase) @ Q, np.sin(phase) @ Q
    E_k = (2.0 * np.pi * KE / V) * np.sum(np.exp(-k2 / (4 * alpha**2)) / k2 * (Sk_r**2 + Sk_i**2))
    E_self = -KE * (alpha / np.sqrt(np.pi)) * np.sum(Q**2)
    return (E_sr + E_rc + E_k + E_self) / 4.0


def main():
    res_a = minimize_scalar(lambda a: energy_per_fu(np.eye(3) * a), bounds=(5.54, 5.56), method="bounded")
    a_eq, E_eq = float(res_a.x), float(res_a.fun)
    V_eq = a_eq**3 / 4.0
    H_eq = np.eye(3) * a_eq
    h = 1e-3
    C11 = (energy_per_fu(H_eq @ np.diag([1 + h, 1, 1])) - 2 * E_eq + energy_per_fu(H_eq @ np.diag([1 - h, 1, 1]))) / (h**2 * V_eq) * GPA
    K = (energy_per_fu(H_eq * (1 + h)) - 2 * E_eq + energy_per_fu(H_eq * (1 - h))) / (9 * h**2 * V_eq) * GPA
    C12 = (3 * K - C11) / 2.0
    Fsh_p = np.array([[1, h, 0], [h, 1, 0], [0, 0, 1]], float)
    Fsh_m = np.array([[1, -h, 0], [-h, 1, 0], [0, 0, 1]], float)
    C44_clamped = (energy_per_fu(Fsh_p @ H_eq, 0.0) - 2 * E_eq + energy_per_fu(Fsh_m @ H_eq, 0.0)) / (4 * h**2 * V_eq) * GPA
    rz = minimize_scalar(lambda uz: energy_per_fu(Fsh_p @ H_eq, uz), bounds=(-0.01, 0.01), method="bounded")
    uz_opt = float(rz.x)
    C44_relaxed = (rz.fun - 2 * E_eq + energy_per_fu(Fsh_m @ H_eq, -uz_opt)) / (4 * h**2 * V_eq) * GPA
    print(f"a_eq={a_eq:.6f} A  E_fu={E_eq:.6f} eV")
    print(f"C11={C11:.3f}  C12={C12:.3f}  K={K:.3f}  C44_clamped={C44_clamped:.3f}  C44_relaxed={C44_relaxed:.3f} GPa")
    print(f"Zener A_rel={2*C44_relaxed/(C11-C12):.4f}  d(u_z/a)/d(e_xy)={uz_opt/h:+.4f}  "
          f"d(u_z/a)/d(gamma_xy)={uz_opt/(2*h):+.4f}  zeta_gamma={4*abs(uz_opt/(2*h)):.4f}  zeta_tensor={4*abs(uz_opt/h):.4f}")


if __name__ == "__main__":
    main()
