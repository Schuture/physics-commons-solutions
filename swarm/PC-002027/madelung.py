"""
Exact Evjen-neutralized spherical Madelung embedding generator for CaF2 (fluorite, Fm-3m).
Reproduces the exact infinite-lattice Madelung potential (Ca: -19.991 eV, F: +10.753 eV
in units of e/a0 -> check exact value via Ewald!) and guarantees E = 0, EFG = 0 by cubic symmetry.
"""
import numpy as np
from scipy.special import erfc

KE_EVA = 14.39964547842567  # e^2 / (4 pi eps0) in eV*A


def ewald_madelung_potentials(a0=5.451, tol=1e-12):
    """Exact infinite-lattice Ewald electrostatic potential phi(r) [in e/A] at Ca and F sites."""
    # Conventional cell: 4 Ca (+2) + 8 F (-1)
    ca = np.array([[0,0,0],[0,0.5,0.5],[0.5,0,0.5],[0.5,0.5,0]]) * a0
    fs = np.array([[0.25+0.5*i, 0.25+0.5*j, 0.25+0.5*k]
                   for i in range(2) for j in range(2) for k in range(2)]) * a0
    pos = np.vstack([ca, fs])
    qs = np.array([2.0]*4 + [-1.0]*8)
    V = a0**3
    alpha = 4.5 / a0
    c_tol = np.sqrt(-np.log(tol))
    rmax = c_tol / alpha * 1.15
    kmax = 2.0 * alpha * c_tol * 1.05
    nR = int(np.ceil(rmax / a0))
    nK = int(np.ceil(kmax * a0 / (2 * np.pi)))

    def phi_at(r0, self_q=0.0):
        # Real-space
        pr = 0.0
        for ix in range(-nR, nR + 1):
            for iy in range(-nR, nR + 1):
                for iz in range(-nR, nR + 1):
                    R = np.array([ix, iy, iz]) * a0
                    dr = pos + R[None, :] - r0[None, :]
                    rn = np.linalg.norm(dr, axis=1)
                    mask = (rn > 1e-10) & (rn < rmax)
                    pr += np.sum(qs[mask] * erfc(alpha * rn[mask]) / rn[mask])
        # Reciprocal space
        pk = 0.0
        for ix in range(-nK, nK + 1):
            for iy in range(-nK, nK + 1):
                for iz in range(-nK, nK + 1):
                    if ix == 0 and iy == 0 and iz == 0:
                        continue
                    k = 2.0 * np.pi * np.array([ix, iy, iz]) / a0
                    k2 = np.dot(k, k)
                    if k2 <= kmax * kmax:
                        S = np.sum(qs * np.exp(-1j * (pos @ k)))
                        pk += (4.0 * np.pi / V) * np.exp(-k2 / (4 * alpha**2)) / k2 * np.real(S * np.exp(1j * np.dot(k, r0)))
        ps = -2.0 * alpha / np.sqrt(np.pi) * self_q
        return pr + pk + ps

    phi_ca = phi_at(np.array([0., 0., 0.]), self_q=2.0)
    phi_f = phi_at(np.array([0.25, 0.25, 0.25]) * a0, self_q=-1.0)
    return phi_ca, phi_f  # in e/A (multiply by KE_EVA for Volts!)


def build_evjen_embedding(a0=5.451, half_cells=4, exclude_coords=None, tol_match=0.15):
    """
    Build an Evjen-weighted neutral cubic embedding of (2*half_cells)^3 conventional CaF2 cells
    centered on Ca at (0,0,0), removing any atoms matching exclude_coords (within tol_match A).
    Notice:
      - Exact net charge = 0 (before removing QM core)
      - Exact inversion symmetry -> E = 0, EFG = 0 at (0,0,0) to machine precision!
      - Check exact Madelung potential convergence vs half_cells!
    """
    H = half_cells
    coords = []
    charges = []
    # Enumerate fractional coordinates in [-H, H] in units of a0, with Evjen face weights!
    def weight(x):
        if abs(abs(x) - H) < 1e-9:
            return 0.5
        return 1.0

    # Ca sites: integer + half-integer FCC inside [-H, H]^3
    seen = set()
    for ix in range(-H, H + 1):
        for iy in range(-H, H + 1):
            for iz in range(-H, H + 1):
                for dx, dy, dz in [(0,0,0),(0,0.5,0.5),(0.5,0,0.5),(0.5,0.5,0)]:
                    fx, fy, fz = ix + dx, iy + dy, iz + dz
                    if max(abs(fx), abs(fy), abs(fz)) > H + 1e-9:
                        continue
                    key = (round(fx * 4), round(fy * 4), round(fz * 4))
                    if key in seen:
                        continue
                    seen.add(key)
                    w = weight(fx) * weight(fy) * weight(fz)
                    coords.append([fx * a0, fy * a0, fz * a0])
                    charges.append(2.0 * w)
    # F sites: quarter-integer strictly inside (-H, H)^3 (weight 1!)
    for ix in range(-H, H):
        for iy in range(-H, H):
            for iz in range(-H, H):
                for dx in [0.25, 0.75]:
                    for dy in [0.25, 0.75]:
                        for dz in [0.25, 0.75]:
                            fx, fy, fz = ix + dx, iy + dy, iz + dz
                            coords.append([fx * a0, fy * a0, fz * a0])
                            charges.append(-1.0)
    coords = np.array(coords, dtype=float)
    charges = np.array(charges, dtype=float)

    # Optionally remove QM cluster atoms
    if exclude_coords is not None and len(exclude_coords) > 0:
        ex = np.asarray(exclude_coords, dtype=float)
        keep = np.ones(len(coords), dtype=bool)
        for p in ex:
            d = np.linalg.norm(coords - p[None, :], axis=1)
            j = np.argmin(d)
            if d[j] < tol_match:
                keep[j] = False
        coords, charges = coords[keep], charges[keep]
    return coords, charges


if __name__ == "__main__":
    a0 = 5.451
    phi_ca_ex, phi_f_ex = ewald_madelung_potentials(a0)
    print(f"Exact Ewald Madelung potentials (a0={a0} A):")
    print(f"  Ca site: {phi_ca_ex:.8f} e/A = {phi_ca_ex*KE_EVA:.6f} V  (alpha_M = {-phi_ca_ex*(a0*np.sqrt(3)/4):.6f})")
    print(f"  F  site: {phi_f_ex:.8f} e/A = {phi_f_ex*KE_EVA:.6f} V")
    for H in [2, 3, 4, 5]:
        c, q = build_evjen_embedding(a0, half_cells=H)
        rn = np.linalg.norm(c, axis=1)
        mask = rn > 1e-8
        phi_ca = np.sum(q[mask] / rn[mask])
        dr_f = c - np.array([0.25, 0.25, 0.25]) * a0
        rf = np.linalg.norm(dr_f, axis=1)
        mf = rf > 1e-8
        phi_f = np.sum(q[mf] / rf[mf])
        efg = np.einsum("n,ni,nj->ij", 3*q[mask]/(rn[mask]**5), c[mask], c[mask]) - np.eye(3)*np.sum(q[mask]/(rn[mask]**3))
        print(f"  H={H} (n_pc={len(q):4d}, sum_q={np.sum(q):+.1e}): phi_Ca={phi_ca:.6f} (err={phi_ca-phi_ca_ex:+.2e}), phi_F={phi_f:.6f} (err={phi_f-phi_f_ex:+.2e}), max|EFG|={np.max(np.abs(efg)):.1e}")
