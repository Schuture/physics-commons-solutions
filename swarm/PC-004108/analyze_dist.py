#!/usr/bin/env python3
"""Quantify non-Gaussian orientational delocalization of CH4 from P(c) histograms
where c = (9/32) T_{abc}(q) T_{abc}(q_ref) in [-1, 1] (T_d-invariant octupolar overlap)."""
import sys, os
import numpy as np

TET = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]], dtype=float) / np.sqrt(3.0)
MULT = np.array([1,3,3,3,6,3,1,3,3,1], dtype=float)
REF_OCT = np.array([0,0,0,0, 4.0/(3.0*np.sqrt(3.0)), 0,0,0,0,0], dtype=float)

def quat_to_oct_dot_ref(q):
    # q shape (M, 4): w, x, y, z
    w, x, y, z = q[:,0], q[:,1], q[:,2], q[:,3]
    # Rotate all 4 TET vectors, accumulate T_xyz!
    # Wait: oct_dot(q, identity) = (9/32) * 6 * T_xyz(q) * T_xyz(id) = (9/32)*6*(4/(3*sqrt(3))) * T_xyz(q)
    # = (3*sqrt(3)/4) * sum_{m=1..4} u_x u_y u_z
    txyz = np.zeros(len(q))
    for v in TET:
        vx, vy, vz = v
        tx = 2.0*(y*vz - z*vy)
        ty = 2.0*(z*vx - x*vz)
        tz = 2.0*(x*vy - y*vx)
        ux = vx + w*tx + (y*tz - z*ty)
        uy = vy + w*ty + (z*tx - x*tz)
        uz = vz + w*tz + (x*ty - y*tx)
        txyz += ux * uy * uz
    return (3.0 * np.sqrt(3.0) / 4.0) * txyz

def sample_haar(n, rng):
    u1, u2, u3 = rng.random(n), rng.random(n)*2*np.pi, rng.random(n)*2*np.pi
    q = np.stack([np.sqrt(1-u1)*np.sin(u2), np.sqrt(1-u1)*np.cos(u2),
                  np.sqrt(u1)*np.sin(u3),   np.sqrt(u1)*np.cos(u3)], axis=1)
    return q

def sample_gaussian_so3(n, sigma, rng):
    # Isotropic Gaussian on so(3) tangent space: phi ~ N(0, sigma^2 I_3)
    phi = rng.normal(0.0, sigma, size=(n, 3))
    ang = np.linalg.norm(phi, axis=1)
    half = 0.5 * ang
    safe = np.where(ang > 1e-12, np.sin(half) / np.where(ang > 1e-12, ang, 1.0), 0.5)
    q = np.column_stack([np.cos(half), phi[:,0]*safe, phi[:,1]*safe, phi[:,2]*safe])
    return q

def kl_div(p, q):
    eps = 1e-8
    p = np.asarray(p, dtype=float); p = p / p.sum()
    q = np.asarray(q, dtype=float); q = np.maximum(q, eps); q = q / q.sum()
    m = p > 0
    return float(np.sum(p[m] * np.log(p[m] / q[m])))

def load_hist(path):
    arr = np.loadtxt(path)
    return arr[:,1], arr[:,2], arr[:,3], arr[:,4]

def main():
    rng = np.random.default_rng(42)
    nbins = 40
    edges = np.linspace(-1.0, 1.0, nbins + 1)
    q_haar = sample_haar(300000, rng)
    c_haar = quat_to_oct_dot_ref(q_haar)
    p_haar, _ = np.histogram(c_haar, bins=edges, density=False)
    p_haar = p_haar / p_haar.sum()

    # Precompute Gaussian library on SO(3)
    sig_grid = [0.05, 0.08, 0.12, 0.16, 0.20, 0.25, 0.30, 0.35, 0.42, 0.50, 0.60, 0.72, 0.85, 1.0, 1.2, 1.5, 2.0, 3.0]
    p_gauss = {}
    for s in sig_grid:
        cg = quat_to_oct_dot_ref(sample_gaussian_so3(150000, s, rng))
        h, _ = np.histogram(cg, bins=edges, density=False)
        p_gauss[s] = h / h.sum()

    print(f"Haar reference: <c>={c_haar.mean():.4f}, <c^2>={np.mean(c_haar**2):.4f}, P(c<0)={np.mean(c_haar<0):.4f}")
    print(f"\n{'File / Subset':36s} {'<c>':>7s} {'P(c<0)':>7s} {'KL||Haar':>9s} {'KL||Gauss':>10s} {'sig*':>5s} {'KL||G(s<0.5)':>12s}")
    for path in sys.argv[1:]:
        cc, pall, pord, pfree = load_hist(path)
        for tag, p in [("all", pall), ("ord(24d/all)", pord), ("free(8a/plast)", pfree)]:
            if p.sum() < 1e-6:
                continue
            p = p / p.sum()
            mean_c = float(np.sum(cc * p))
            p_neg = float(np.sum(p[cc < 0]))
            kl_h = kl_div(p, p_haar)
            best_s = min(sig_grid, key=lambda s: kl_div(p, p_gauss[s]))
            kl_g = kl_div(p, p_gauss[best_s])
            best_s_loc = min([s for s in sig_grid if s <= 0.5], key=lambda s: kl_div(p, p_gauss[s]))
            kl_g_loc = kl_div(p, p_gauss[best_s_loc])
            name = f"{os.path.basename(path)}:{tag}"
            print(f"{name:36s} {mean_c:7.3f} {p_neg:7.3f} {kl_h:9.4f} {kl_g:10.4f} {best_s:5.2f} {kl_g_loc:12.4f}")

if __name__ == "__main__":
    main()
