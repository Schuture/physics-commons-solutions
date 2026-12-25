#!/usr/bin/env python3
"""
Exact spectral-Newton initial data solver for periodic 3+1 BSSN Einstein-scalar cosmology.
Supports NZ=1 (2D-inhomogeneous, full 4D metric) and NZ>1 (full 3D).
Solves the nonlinear Lichnerowicz/Hamiltonian constraint:
  lap(psi) + (kappa/8)*psi*(d_i phi)^2 + psi^5*(kappa*V(phi)/4 - K^2/12) = 0
with <psi> = 1 and K = -sqrt(3*kappa*<0.5*psi*(grad phi)^2 + psi^5 V(phi)> / <psi^5>).
With Pi = 0, gt_ij = delta_ij, At_ij = 0, K = const, the momentum constraint M_i = 0 identically.
"""
import argparse, os
import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

NVAR = 26

def potential_V(phi, pot_type, mass, M_pot, alpha_pot):
    if pot_type == 0:
        u = phi / M_pot
        return (mass**2 * M_pot**2 / (2.0 * alpha_pot)) * ((1.0 + u*u)**alpha_pot - 1.0)
    else:
        return 0.5 * mass**2 * phi**2 + 0.25 * alpha_pot * phi**4

def make_k2(nx, ny, nz, L):
    kx = 2*np.pi*np.fft.fftfreq(nx, d=L/nx)
    ky = 2*np.pi*np.fft.fftfreq(ny, d=L/ny)
    if nz == 1:
        kz = np.array([0.0])
    else:
        kz = 2*np.pi*np.fft.fftfreq(nz, d=L/nz)
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing='ij')
    return KX, KY, KZ, KX**2 + KY**2 + KZ**2

def spectral_grad_sq(phi, KX, KY, KZ):
    pf = np.fft.fftn(phi)
    gx = np.fft.ifftn(1j*KX*pf).real
    gy = np.fft.ifftn(1j*KY*pf).real
    gz = np.fft.ifftn(1j*KZ*pf).real
    return gx*gx + gy*gy + gz*gz

def build_phi(nx, ny, nz, L, mode, amp, phi0_bg, kcut, seed):
    x = np.linspace(0, L, nx, endpoint=False)
    y = np.linspace(0, L, ny, endpoint=False)
    z = np.linspace(0, L, nz, endpoint=False) if nz > 1 else np.array([0.0])
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')
    k0 = 2.0 * np.pi / L
    if mode == "twomode":
        # Non-collinear modes so secondary TT tensor GW is strongly sourced!
        if nz == 1:
            phi = phi0_bg + amp * (np.cos(k0*X) + 0.85*np.cos(k0*(X + Y) + 0.4)
                                 + 0.7*np.cos(k0*(2*X - Y) + 1.1) + 0.5*np.cos(k0*2*Y + 0.7))
        else:
            phi = phi0_bg + amp * (np.cos(k0*X) + 0.85*np.cos(k0*(X + Y) + 0.4)
                                 + 0.75*np.cos(k0*(Y + Z) + 1.1) + 0.6*np.cos(k0*(X - Z) + 0.7))
    elif mode == "oscillon_lumps":
        # Localized Gaussian lumps / colliding oscillon seeds (periodic via sum of cosines/wrapped Gaussians)
        phi = np.full((nx, ny, nz), phi0_bg)
        rng = np.random.default_rng(seed)
        nlumps = 4 if nz == 1 else 6
        w = 0.14 * L
        for il in range(nlumps):
            cx = rng.uniform(0, L)
            cy = rng.uniform(0, L)
            cz = rng.uniform(0, L) if nz > 1 else 0.0
            dx = (X - cx + 0.5*L) % L - 0.5*L
            dy = (Y - cy + 0.5*L) % L - 0.5*L
            dz = ((Z - cz + 0.5*L) % L - 0.5*L) if nz > 1 else 0.0
            r2 = dx*dx + dy*dy + dz*dz
            sgn = 1.0 if (il % 2 == 0) else 0.85
            phi += sgn * amp * np.exp(-0.5 * r2 / (w*w))
    elif mode == "grf":
        # Smooth isotropic Gaussian random field with sharp cutoff k <= kcut * k0
        KX, KY, KZ, K2 = make_k2(nx, ny, nz, L)
        rng = np.random.default_rng(seed)
        white = rng.normal(0, 1, size=(nx, ny, nz))
        wf = np.fft.fftn(white)
        kmax = kcut * k0
        mask = (K2 > 0) & (K2 <= kmax*kmax + 1e-12)
        wf = np.where(mask, wf, 0.0)
        dphi = np.fft.ifftn(wf).real
        dphi /= (np.std(dphi) + 1e-30)
        phi = phi0_bg + amp * dphi
    elif mode == "single_wave":
        phi = phi0_bg + amp * np.cos(k0*X)
    else:
        raise ValueError(f"Unknown mode: {mode}")
    return phi

def solve_hamiltonian(phi, L, kappa, pot_type, mass, M_pot, alpha_pot):
    nx, ny, nz = phi.shape
    KX, KY, KZ, K2 = make_k2(nx, ny, nz, L)
    # Use 4th-order FD Laplacian in the initial constraint solver OR spectral Laplacian?
    # Spectral Laplacian solves continuum H=0 to machine precision, so the 4th-order BSSN
    # diagnostics cleanly measure 4th-order FD truncation error O(dx^4) at t=0 and t>0!
    g2 = spectral_grad_sq(phi, KX, KY, KZ)
    V = potential_V(phi, pot_type, mass, M_pot, alpha_pot)
    A = 0.125 * kappa * g2
    B = 0.25 * kappa * V

    psi = np.ones_like(phi)
    def compute_K(ps):
        p5 = ps**5
        num = 3.0 * kappa * np.mean(0.5 * ps * g2 + p5 * V)
        den = np.mean(p5)
        K2val = num / den
        return -np.sqrt(K2val), K2val / 12.0

    def lap_spec(u):
        return np.fft.ifftn(-K2 * np.fft.fftn(u)).real

    def residual(ps):
        _, cK = compute_K(ps)
        return lap_spec(ps) + A * ps + (B - cK) * ps**5 + (np.mean(ps) - 1.0)

    def precond(v):
        v = v.reshape(phi.shape)
        vf = np.fft.fftn(v)
        # (-K2) with zero mode mapped to +1
        denom = np.where(K2 == 0, 1.0, -K2)
        return np.fft.ifftn(vf / denom).real.ravel()

    ntot = phi.size
    for it in range(30):
        R = residual(psi)
        rnrm = np.sqrt(np.mean(R*R))
        if rnrm < 1e-13:
            break
        Kval, cK = compute_K(psi)
        p4 = psi**4
        p5 = p4 * psi
        # Exact analytical Jacobian action on dp:
        den = np.mean(p5)
        num_cK = np.mean(A * psi + B * p5)
        def jvp(dp):
            dp = dp.reshape(phi.shape)
            d_num = np.mean((A + 5.0*B*p4) * dp)
            d_den = np.mean(5.0*p4 * dp)
            dcK = (d_num * den - num_cK * d_den) / (den * den)
            out = lap_spec(dp) + A * dp + 5.0*(B - cK)*p4*dp - dcK*p5 + np.mean(dp)
            return out.ravel()
        Jop = LinearOperator((ntot, ntot), matvec=jvp, dtype=float)
        Mop = LinearOperator((ntot, ntot), matvec=precond, dtype=float)
        dp, info = gmres(Jop, -R.ravel(), M=Mop, rtol=1e-12, maxiter=80)
        # Backtracking line search
        step = 1.0
        dp_a = dp.reshape(phi.shape)
        while step > 1e-4:
            cand = psi + step * dp_a
            if np.all(cand > 0.05):
                Rc = residual(cand)
                if np.sqrt(np.mean(Rc*Rc)) < rnrm:
                    psi = cand
                    break
            step *= 0.5
        else:
            psi = psi + step * dp_a
    Kval, _ = compute_K(psi)
    Rfin = residual(psi)
    rnrm = np.sqrt(np.mean(Rfin*Rfin))
    return psi, Kval, rnrm

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nx", type=int, default=64)
    ap.add_argument("--ny", type=int, default=64)
    ap.add_argument("--nz", type=int, default=1)
    ap.add_argument("--L", type=float, default=20.0)
    ap.add_argument("--kappa", type=float, default=1.0)
    ap.add_argument("--pot_type", type=int, default=0)
    ap.add_argument("--mass", type=float, default=1.0)
    ap.add_argument("--M_pot", type=float, default=0.1)
    ap.add_argument("--alpha_pot", type=float, default=0.18)
    ap.add_argument("--mode", type=str, default="twomode")
    ap.add_argument("--amp", type=float, default=0.12)
    ap.add_argument("--phi0", type=float, default=0.2)
    ap.add_argument("--kcut", type=int, default=3)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", required=True)
    ap.add_argument("--alpha_init", type=float, default=1.0)
    args = ap.parse_args()

    phi = build_phi(args.nx, args.ny, args.nz, args.L, args.mode, args.amp, args.phi0, args.kcut, args.seed)
    psi, Kval, rnrm = solve_hamiltonian(phi, args.L, args.kappa, args.pot_type, args.mass, args.M_pot, args.alpha_pot)
    chi = psi**(-4.0)
    print(f"Init data: N=({args.nx},{args.ny},{args.nz}) L={args.L} K={Kval:.8e} "
          f"psi=[{psi.min():.6f},{psi.max():.6f}] chi=[{chi.min():.6f},{chi.max():.6f}] H_res={rnrm:.3e}")

    ntot = args.nx * args.ny * args.nz
    U = np.zeros((NVAR, ntot), dtype=np.float64)
    U[0] = chi.ravel()
    U[1] = 1.0  # gt_xx
    U[4] = 1.0  # gt_yy
    U[6] = 1.0  # gt_zz
    U[7] = Kval # K
    U[17] = args.alpha_init # alpha
    U[24] = phi.ravel()
    U[25] = 0.0 # Pi = 0

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "wb") as f:
        U.tofile(f)

if __name__ == "__main__":
    main()
