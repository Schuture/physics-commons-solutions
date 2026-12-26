"""Independent analyzer & equilibrium checker for hkt3d binary snapshots."""
import sys, struct, glob, re
import numpy as np


def load_bin(path):
    with open(path, "rb") as f:
        nx, ny, nz, full = struct.unpack("4i", f.read(16))
        a, k, delta, L = struct.unpack("4d", f.read(32))
        nn = (nx + 1) * ny * (nz + 1)
        x0 = np.fromfile(f, dtype=np.float64, count=nn).reshape(nx + 1, ny, nz + 1)
        y0 = np.fromfile(f, dtype=np.float64, count=nn).reshape(nx + 1, ny, nz + 1)
        z0 = np.fromfile(f, dtype=np.float64, count=nn).reshape(nx + 1, ny, nz + 1)
        xi = np.fromfile(f, dtype=np.float64, count=nn * 2).reshape(nx + 1, ny, nz + 1, 2)
    return dict(nx=nx, ny=ny, nz=nz, full=full, a=a, k=k, delta=delta, L=L,
                x0=x0, y0=y0, z0=z0, xi=xi)


def axis_matrix(d):
    """Extract SL(2,R) Jacobian M(z) = [[A,B],[C,D]] along (x0=0, y0=0, z0)."""
    i0 = d["nx"] // 2 if d["full"] else 0
    j0 = d["ny"] // 2
    xv = d["x0"][:, 0, 0]
    yv = d["y0"][0, :, 0]
    zv = d["z0"][0, 0, :]
    xi = d["xi"]
    # 2nd-order one-sided in x at i0 (quarter) or centered (full)
    if d["full"]:
        dx = xv[i0 + 1] - xv[i0]
        A = 1.0 + (xi[i0 + 1, j0, :, 0] - xi[i0 - 1, j0, :, 0]) / (2 * dx)
        C = (xi[i0 + 1, j0, :, 1] - xi[i0 - 1, j0, :, 1]) / (2 * dx)
    else:
        h1 = xv[1] - xv[0]
        h2 = xv[2] - xv[0]
        c0, c1, c2 = -(h1 + h2) / (h1 * h2), h2 / (h1 * (h2 - h1)), -h1 / (h2 * (h2 - h1))
        A = 1.0 + c0 * xi[0, j0, :, 0] + c1 * xi[1, j0, :, 0] + c2 * xi[2, j0, :, 0]
        C = c0 * xi[0, j0, :, 1] + c1 * xi[1, j0, :, 1] + c2 * xi[2, j0, :, 1]
    dy = yv[j0 + 1] - yv[j0]
    B = (xi[i0, j0 + 1, :, 0] - xi[i0, j0 - 1, :, 0]) / (2 * dy)
    D = 1.0 + (xi[i0, j0 + 1, :, 1] - xi[i0, j0 - 1, :, 1]) / (2 * dy)
    # z-derivatives
    Ap = np.gradient(A, zv, edge_order=2)
    Bp = np.gradient(B, zv, edge_order=2)
    Cp = np.gradient(C, zv, edge_order=2)
    Dp = np.gradient(D, zv, edge_order=2)
    if not d["full"]:
        Ap[-1] = 0.0
        Dp[-1] = 0.0
    J = A * D - B * C
    jz = (D * (D + Cp) - C * Dp + B * (B + Ap) - A * Bp) / (J ** 2)
    return zv, A, B, C, D, J, jz


def sym_check_full(d):
    """For a full-domain run, measure max violation of S1 and S2 symmetries."""
    assert d["full"] == 1
    xi = d["xi"]
    nx, ny, nz = d["nx"], d["ny"], d["nz"]
    # S1: xi(-x0,-y0,z0) = -xi(x0,y0,z0)
    jo = np.array([(ny - j) % ny for j in range(ny)])
    s1_err = np.max(np.abs(xi[::-1, jo, :, :] + xi))
    # S2: xi_x(x0,-y0,L-z0) = +xi_x, xi_y(x0,-y0,L-z0) = -xi_y
    s2_x = np.max(np.abs(xi[:, jo, ::-1, 0] - xi[:, :, :, 0]))
    s2_y = np.max(np.abs(xi[:, jo, ::-1, 1] + xi[:, :, :, 1]))
    return s1_err, s2_x, s2_y


def profile_midplane(d):
    """Extract x(x0, 0, L/2) and y(0, y0, L/2) near the origin to inspect x ~ x0^2 scaling."""
    i0 = d["nx"] // 2 if d["full"] else 0
    j0 = d["ny"] // 2
    km = d["nz"] // 2 if d["full"] else d["nz"]
    x0 = d["x0"][i0:, j0, km]
    x = x0 + d["xi"][i0:, j0, km, 0]
    y0 = d["y0"][i0, j0:, km]
    y = y0 + d["xi"][i0, j0:, km, 1]
    return x0, x, y0, y


if __name__ == "__main__":
    files = sorted(glob.glob(sys.argv[1]), key=lambda p: float(re.search(r"L([0-9.]+)", p).group(1)))
    print(f"{'L':>6} {'A(L/2)':>9} {'D(L/2)':>9} {'J(L/2)':>8} {'jz_mean':>9} {'jz_std':>8} {'jz(0)':>9} {'jz(L/2)':>9} {'1/jz':>9} {'max|B|':>8} {'max|C|':>8}")
    for p in files:
        d = load_bin(p)
        zv, A, B, C, D, J, jz = axis_matrix(d)
        km = d["nz"] // 2 if d["full"] else -1
        print(f"{d['L']:6.2f} {A[km]:9.5f} {D[km]:9.5f} {J[km]:8.5f} {np.mean(jz):9.5f} {np.std(jz):8.5f} {jz[0]:9.5f} {jz[km]:9.5f} {1/np.mean(jz):9.5f} {np.max(np.abs(B)):8.4f} {np.max(np.abs(C)):8.4f}")
