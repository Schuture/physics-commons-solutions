#!/usr/bin/env python3
"""Independent Test 1C check using adaptive collocation of a boundary-value problem.

Use reflection symmetry on [0, pi] to keep the antipodal seam of the
shortest-distance Gaussian at the boundary. Solve for the background,
a zero mode of the coupled equations, and a fixed-W eigenfunction
simultaneously. No continuation samples or Fourier matrices are used.
"""
from pathlib import Path
import json

import numpy as np
from scipy.integrate import solve_bvp


def equations(x, y, params):
    lam, mu = params
    p, dp, w, dw, u, du, v, dv, e, de = y
    fp2 = (0.4*np.cos(x))**2
    grad_phi = 0.15*np.cos(x)
    Pi = -np.sqrt(0.01 + 2*lam*np.exp(-0.5*((x-np.pi)/0.55)**2))
    S = -Pi * grad_phi
    c1 = -0.5*fp2 - 8*np.pi*grad_phi**2
    c5 = 24 - 16*np.pi*(0.5*Pi**2 + 0.2)
    A2 = (8.0/3)*dw**2 + 2*fp2*w**2 + 2*0.15**2
    q = c1 + 5*p**4*c5 + 7*p**(-8)*A2
    # Background constraints for p=psi and w=W^x.
    ddp = (c1*p + c5*p**5 - p**(-7)*A2)/8
    ddw = 0.75*fp2*w + 6*np.pi*p**6*S
    # Kernel of the full (p,w) Jacobian at fixed lambda: (u,v).
    dA2 = (16.0/3)*dw*dv + 4*fp2*w*v
    ddu = (q*u - p**(-7)*dA2)/8
    ddv = 0.75*fp2*v + 36*np.pi*p**5*S*u
    # L e = mu e, holding w fixed.
    dde = (q-mu)*e/8
    return np.array([dp, ddp, dw, ddw, du, ddu, dv, ddv, de, dde])


def boundary(a, b, params):
    # Neumann conditions on all five fields plus u(pi)=e(pi)=1.
    return np.r_[a[1::2], b[1::2], b[4]-1, b[8]-1]


def solve(tol):
    x = np.linspace(0, np.pi, 65)
    guess = np.zeros((10, x.size))
    guess[0] = 0.8 - 0.06*np.cos(x)
    guess[1] = 0.06*np.sin(x)
    guess[2] = 2 - 0.25*np.cos(x)
    guess[3] = 0.25*np.sin(x)
    guess[4] = 1
    guess[6] = 13
    guess[8] = 1
    sol = solve_bvp(equations, boundary, x, guess, p=[0.15, 50],
                    tol=tol, max_nodes=8193)
    if not sol.success:
        raise RuntimeError(sol.message)
    # Check the sign of the fixed-W eigenfunction and locate the peak of
    # psi on a common fine grid, including the endpoints.
    probe = np.linspace(0, np.pi, 8193)
    psi, _, _, _, e = sol.sol(probe)[::2]
    if psi.min() <= 0 or e.min() <= 0:
        raise RuntimeError("Expected positive psi and a nodeless fixed-W eigenfunction")
    return {
        "tolerance": tol, "mesh_nodes": int(sol.x.size),
        "lam_crit": float(sol.p[0]), "psi_max_at_fold": float(np.max(psi)),
        "x_at_psi_max": float(probe[np.argmax(psi)]), "mu1_L_at_fold": float(sol.p[1]),
        "min_fixed_W_eigenfunction": float(np.min(e)),
        "max_rms_relative_residual": float(np.max(sol.rms_residuals)),
        "max_boundary_residual": float(np.max(np.abs(boundary(sol.y[:, 0], sol.y[:, -1], sol.p)))),
    }


def main():
    results = [solve(tol) for tol in (1e-5, 1e-7, 1e-9)]
    out = Path(__file__).resolve().parent / "data" / "fold_bvp.json"
    out.parent.mkdir(exist_ok=True)
    data = json.dumps(results, indent=2, allow_nan=False)
    out.write_text(data + "\n")
    print(data)


if __name__ == "__main__":
    main()
