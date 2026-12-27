#!/usr/bin/env python3
"""Independent Python spectral analyzer for hkt_gen (.bin) and hkt_comp (.bin) solutions.
Computes:
  - exact spectral derivatives (independent of C diagnostics)
  - 4x oversampled min(h) and min(K) to rule out inter-node folding
  - exact Eulerian j_z, B.grad(j_z) residual (incomp) or B.grad(j_z) - j.grad(Bz) (comp)
  - spectral tails in x0, y, z0
  - midplane profiles h(x0, 0, L/2), x(x0, 0, L/2), h(0, y, L/2), j_z(0, 0, z)
  - exact energy V (on 2x-oversampled Gauss-Legendre / uniform grid)
"""
import struct, sys, numpy as np

def load_sol(path):
    with open(path, 'rb') as f:
        nx, ny, nz, tag = struct.unpack('4i', f.read(16))
        if tag == 2:
            a, k, delta, L, sx, ay, sz = struct.unpack('7d', f.read(56))
            p_base, gamma = 0.0, 0.0
            ymap, symx = 0, 0
        elif tag == 4:
            a, k, delta, L, sx, ay, sz = struct.unpack('7d', f.read(56))
            p_base, gamma = 0.0, 0.0
            ymap, symx = 1, 0
        elif tag == 5:
            a, k, delta, L, sx, ay, sz = struct.unpack('7d', f.read(56))
            p_base, gamma = 0.0, 0.0
            ymap, symx = 0, 1
        elif tag == 6:
            a, k, delta, L, sx, ay, sz = struct.unpack('7d', f.read(56))
            p_base, gamma = 0.0, 0.0
            ymap, symx = 1, 1
        elif tag == 3:
            a, k, delta, L, sx, ay, sz = struct.unpack('7d', f.read(56))
            p_base, gamma = 0.1, 5.0 / 3.0
            ymap, symx = 0, 0
        else:
            raise ValueError(f"Unknown tag {tag} in {path}")
        xv = np.fromfile(f, float, nx + 1)
        yv = np.fromfile(f, float, ny)
        zv = np.fromfile(f, float, nz + 1)
        if tag in (2, 4, 5, 6):
            g = np.fromfile(f, float, (nx + 1) * ny * (nz + 1)).reshape(nx + 1, ny, nz + 1)
            phi = np.zeros_like(g)
        else:
            gp = np.fromfile(f, float, 2 * (nx + 1) * ny * (nz + 1)).reshape(nx + 1, ny, nz + 1, 2)
            g, phi = gp[..., 0], gp[..., 1]
    return dict(nx=nx, ny=ny, nz=nz, tag=tag, ymap=ymap, symx=symx, a=a, k=k, delta=delta, L=L,
                sx=sx, ay=ay, sz=sz, p_base=p_base, gamma=gamma,
                xv=xv, yv=yv, zv=zv, g=g, phi=phi)

def cheb_lobatto(N):
    idx = np.arange(N + 1)
    s = 0.5 * (1.0 - np.cos(np.pi * idx / N))
    bw = ((-1.0) ** idx); bw[0] *= 0.5; bw[-1] *= 0.5
    D = np.zeros((N + 1, N + 1))
    c = np.ones(N + 1); c[0] = 2.0; c[-1] = 2.0
    for i in range(N + 1):
        for j in range(N + 1):
            if i != j:
                D[i, j] = (c[i] / c[j]) * ((-1.0) ** (i + j)) / (s[i] - s[j])
        D[i, i] = -np.sum(D[i, :])
    return s, bw, D

def cheb_interp_mat(N, s, bw, t):
    B = np.zeros((len(t), N + 1))
    for q, tq in enumerate(t):
        diff = tq - s
        ex = np.where(np.abs(diff) < 1e-14)[0]
        if len(ex) > 0:
            B[q, ex[0]] = 1.0
        else:
            w = bw / diff
            B[q, :] = w / np.sum(w)
    return B

def cheb_coeffs(f, axis=0):
    f = np.moveaxis(f, axis, 0)
    N = f.shape[0] - 1
    ext = np.concatenate([f, f[-2:0:-1]], axis=0)
    c = np.fft.rfft(ext, axis=0).real / N
    c[0] *= 0.5; c[-1] *= 0.5
    return np.moveaxis(c, 0, axis)

def ymap_derivs(u, ay, ymap=0):
    if ymap == 1:
        b = ay
        cs = np.cos(np.pi * u)
        sn = np.sin(np.pi * u)
        D = cs * cs + b * b * sn * sn
        yp = b / D
        ypp = np.pi * b * (1.0 - b * b) * np.sin(2.0 * np.pi * u) / (D * D)
        return yp, ypp
    yp = 1.0 - ay * np.cos(2.0 * np.pi * u)
    ypp = 2.0 * np.pi * ay * np.sin(2.0 * np.pi * u)
    return yp, ypp

def fourier_mats(ny, ay, uq, ymap=0):
    un = np.arange(ny) / ny
    K = (ny - 1) // 2
    B = np.zeros((len(uq), ny))
    BD = np.zeros((len(uq), ny))
    BD2 = np.zeros((len(uq), ny))
    for q, v in enumerate(uq):
        d = v - un
        val = np.ones(ny); dv = np.zeros(ny); d2v = np.zeros(ny)
        for m in range(1, K + 1):
            ang = 2.0 * np.pi * m * d
            wk = 2.0 * np.pi * m
            val += 2.0 * np.cos(ang)
            dv += -2.0 * wk * np.sin(ang)
            d2v += -2.0 * wk * wk * np.cos(ang)
        u = v - 1.0 if v > 0.5 else v
        yp, ypp = ymap_derivs(u, ay, ymap)
        B[q] = val / ny
        BD[q] = (dv / ny) / yp
        BD2[q] = (d2v / ny) / (yp * yp) - (ypp / (yp ** 3)) * (dv / ny)
    return B, BD, BD2

def analyze(path, oversamp=3, dump_prefix=None):
    d = load_sol(path)
    nx, ny, nz = d['nx'], d['ny'], d['nz']
    a, L, sx, ay, sz, ymap, symx = d['a'], d['L'], d['sx'], d['ay'], d['sz'], d['ymap'], d['symx']
    g, phi = d['g'], d['phi']
    i0 = nx // 2 if symx else 0
    hx = nx // 2 if symx else nx

    # Nodal derivatives
    sxn, bwx, Dxu = cheb_lobatto(nx)
    if symx:
        sxn = 2.0 * sxn - 1.0
        Dxu = 0.5 * Dxu
    szn, bwz, Dzu = cheb_lobatto(nz)
    xp = a * sx * np.cosh(sx * sxn) / np.sinh(sx) if sx > 1e-10 else np.full(nx + 1, a)
    zp = (0.5 * L) * sz * np.cosh(sz * szn) / np.sinh(sz) if sz > 1e-10 else np.full(nz + 1, 0.5 * L)
    Dx = Dxu / xp[:, None]
    Dz = Dzu / zp[:, None]
    un = np.arange(ny) / ny
    _, Dy, Dyy = fourier_mats(ny, ay, un, ymap)

    # Compute g derivatives on nodes
    gx = np.einsum('ia,ajm->ijm', Dx, g)
    gxy = np.einsum('jb,ibm->ijm', Dy, gx)
    gxz = np.einsum('mc,ijc->ijm', Dz, gx)
    gy = np.einsum('jb,ibm->ijm', Dy, g)
    gyy = np.einsum('jb,ibm->ijm', Dyy, g)
    gz = np.einsum('mc,ijc->ijm', Dz, g)
    gyz = np.einsum('jb,ibm->ijm', Dy, gz)
    h = 1.0 + gxy

    if d['tag'] == 3:
        px = np.einsum('ia,ajm->ijm', Dx, phi)
        py = np.einsum('jb,ibm->ijm', Dy, phi)
        pz = np.einsum('mc,ijc->ijm', Dz, phi)
    else:
        px = py = pz = np.zeros_like(g)

    K = h + px
    J = K / h
    q = d['xv'][:, None, None] - gxz
    u = gyz + pz
    v = gyy + py
    Bz = h / K
    By = q / K
    Bx = (h * u + v * q) / K

    # Exact Eulerian curl_z B = dBy/dx - dBx/dy
    # Map (x0, y) -> (x, y): x_x0 = K, x_y = v, y_x0 = 0, y_y = 1
    # => d/dx = (1/K) d/dx0,  d/dy|_x = d/dy|_x0 - (v/K) d/dx0
    Bx_x = np.einsum('ia,ajm->ijm', Dx, Bx)
    By_x = np.einsum('ia,ajm->ijm', Dx, By)
    Bx_y = np.einsum('jb,ibm->ijm', Dy, Bx)
    jz = By_x / K - (Bx_y - (v / K) * Bx_x)

    # Residual: B.grad(jz) - j.grad(Bz) (incomp: Bz=1 => B.grad(jz)=0)
    # B0.grad = x0 d/dy0 + d/dz|_x0,y0 = (q/h) d/dy|_x0,z + d/dz|_x0,y
    # Since B = B0/J => B.grad(f) = (1/J)( (q/h) df/dy + df/dz ) = (1/K)( q df/dy + h df/dz )
    jz_y = np.einsum('jb,ibm->ijm', Dy, jz)
    jz_z = np.einsum('mc,ijc->ijm', Dz, jz)
    res_inc = (q * jz_y + h * jz_z) / K
    if d['tag'] == 3:
        # Also compute j_x, j_y in Eulerian coords for j.grad(Bz)
        # Note d/dz|_x,y = d/dz|_x0,y - (u/K) d/dx0
        Bz_x = np.einsum('ia,ajm->ijm', Dx, Bz)
        Bz_y = np.einsum('jb,ibm->ijm', Dy, Bz) - (v / K) * Bz_x
        Bz_z = np.einsum('mc,ijc->ijm', Dz, Bz) - (u / K) * Bz_x
        By_z = np.einsum('mc,ijc->ijm', Dz, By) - (u / K) * By_x
        Bx_z = np.einsum('mc,ijc->ijm', Dz, Bx) - (u / K) * Bx_x
        jx = Bz_y - By_z
        jy = Bx_z - Bz_x / K
        jgradBz = jx * Bz_x / K + jy * Bz_y + jz * Bz_z
        res = res_inc - jgradBz
    else:
        res = res_inc

    int_res = res[i0 + 1:nx, :, 1:nz]
    jz_ax = jz[i0, 0, :]
    h_ax = h[i0, 0, :]
    J_ax = J[i0, 0, :]

    # Oversampled positivity & energy check
    mx = max(oversamp * hx, 64)
    my = max(oversamp * ny, 49); my = my if my % 2 == 1 else my + 1
    mz = max(oversamp * nz, 48)
    sqx, wqx = np.polynomial.legendre.leggauss(mx)
    sqx = 0.5 * (sqx + 1.0); wqx = 0.5 * wqx
    sqz, wqz = np.polynomial.legendre.leggauss(mz)
    sqz = 0.5 * (sqz + 1.0); wqz = 0.5 * wqz
    uq = np.arange(my) / my
    uqs = np.where(uq > 0.5, uq - 1.0, uq)
    xpq = a * sx * np.cosh(sx * sqx) / np.sinh(sx) if sx > 1e-10 else np.full(mx, a)
    xq = a * np.sinh(sx * sqx) / np.sinh(sx) if sx > 1e-10 else a * sqx
    zpq = (0.5 * L) * sz * np.cosh(sz * sqz) / np.sinh(sz) if sz > 1e-10 else np.full(mz, 0.5 * L)
    ypq, _ = ymap_derivs(uqs, ay, ymap)
    wxq = wqx * xpq; wyq = ypq / my; wzq = wqz * zpq

    BxI = cheb_interp_mat(nx, sxn, bwx, sqx)
    BDxI = (BxI @ Dxu) / xpq[:, None]
    BzI = cheb_interp_mat(nz, szn, bwz, sqz)
    BDzI = (BzI @ Dzu) / zpq[:, None]
    ByI, BDyI, BD2yI = fourier_mats(ny, ay, uq, ymap)

    A0 = np.einsum('mc,ijc->ijm', BzI, g)
    A1 = np.einsum('mc,ijc->ijm', BDzI, g)
    gxy_q = np.einsum('ia,ajm->ijm', BDxI, np.einsum('jb,ibm->ijm', BDyI, A0))
    hq = 1.0 + gxy_q
    gxz_q = np.einsum('ia,ajm->ijm', BDxI, np.einsum('jb,ibm->ijm', ByI, A1))
    gyy_q = np.einsum('ia,ajm->ijm', BxI, np.einsum('jb,ibm->ijm', BD2yI, A0))
    gyz_q = np.einsum('ia,ajm->ijm', BxI, np.einsum('jb,ibm->ijm', BDyI, A1))
    if d['tag'] == 3:
        P0 = np.einsum('mc,ijc->ijm', BzI, phi)
        P1 = np.einsum('mc,ijc->ijm', BDzI, phi)
        px_q = np.einsum('ia,ajm->ijm', BDxI, np.einsum('jb,ibm->ijm', ByI, P0))
        py_q = np.einsum('ia,ajm->ijm', BxI, np.einsum('jb,ibm->ijm', BDyI, P0))
        pz_q = np.einsum('ia,ajm->ijm', BxI, np.einsum('jb,ibm->ijm', ByI, P1))
        Kq = hq + px_q
        Jq = Kq / hq
        uq_v = gyz_q + pz_q; vq_v = gyy_q + py_q
        qq = xq[:, None, None] - gxz_q
        numx = hq * uq_v + vq_v * qq
        p0q = (d['p_base'] - 0.5 * xq ** 2)[:, None, None]
        W = (p0q / (d['gamma'] - 1.0)) * (hq ** d['gamma']) * (Kq ** (1.0 - d['gamma'])) + 0.5 * (numx ** 2 + qq ** 2 + hq ** 2) / Kq
        vol_exact = a * 0.5 * L
        vol_err = max(abs(np.sum(hq * wxq[:, None, None] * wyq[None, :, None] * wzq[None, None, :]) - vol_exact),
                      abs(np.sum(Kq * wxq[:, None, None] * wyq[None, :, None] * wzq[None, None, :]) - vol_exact)) / vol_exact
    else:
        Kq = hq; Jq = np.ones_like(hq)
        qq = xq[:, None, None] - gxz_q
        Byq = qq / hq; Bxq = gyz_q + gyy_q * Byq
        W = 0.5 * (Bxq ** 2 + Byq ** 2) * hq
        vol_exact = a * 0.5 * L
        vol_err = abs(np.sum(hq * wxq[:, None, None] * wyq[None, :, None] * wzq[None, None, :]) - vol_exact) / vol_exact

    V = float(np.sum(W * wxq[:, None, None] * wyq[None, :, None] * wzq[None, None, :]))
    # Note: subtract constant B_z^2/2? No, hkt_gen omits 0.5*B_z^2*vol!
    if d['tag'] == 2:
        V_full = V
    else:
        V_full = V

    cx = np.max(np.abs(cheb_coeffs(g, 0)), axis=(1, 2))
    cy = np.max(np.abs(np.fft.rfft(g, axis=1) / ny), axis=(0, 2))
    cz = np.max(np.abs(cheb_coeffs(g, 2)), axis=(0, 1))

    print(f"FILE {path} tag={d['tag']} ({nx},{ny},{nz})->({mx},{my},{mz}) L={L} d={d['delta']} sx={sx} ay={ay} sz={sz}")
    print(f"  V={V_full:.12e} volErr={vol_err:.2e} min_h_ov={hq.min():.6f} min_K_ov={Kq.min():.6f} J_ov=[{Jq.min():.6f},{Jq.max():.6f}]")
    print(f"  h_mid={h[i0,0,-1]:.8f} K_mid={K[i0,0,-1]:.8f} j_ax={jz_ax.mean():.6f}+-{jz_ax.std():.3e} (z0={jz_ax[0]:.6f} zm={jz_ax[-1]:.6f})")
    if d['tag'] == 3:
        jzJ = jz_ax * J_ax
        print(f"  j*J_ax={jzJ.mean():.6f}+-{jzJ.std():.3e} (z0={jzJ[0]:.6f} zm={jzJ[-1]:.6f})")
    print(f"  max|jz|={np.max(np.abs(jz)):.4f} res_rms={np.sqrt(np.mean(int_res**2)):.3e} res_max={np.max(np.abs(int_res)):.3e}")
    print(f"  tail_ratio=(x:{cx[-1]/cx.max():.2e}, y:{cy[-1]/cy.max():.2e}, z:{cz[-1]/cz.max():.2e})")
    if dump_prefix:
        np.savetxt(f"{dump_prefix}_xmid.csv",
                   np.column_stack([d['xv'][i0:], d['xv'][i0:] + gy[i0:, 0, -1] + phi[i0:, 0, -1], h[i0:, 0, -1], jz[i0:, 0, -1]]),
                   delimiter=',', header='x0,x,h,jz', comments='')
        np.savetxt(f"{dump_prefix}_ymid.csv",
                   np.column_stack([d['yv'], h[i0, :, -1], jz[i0, :, -1]]),
                   delimiter=',', header='y,h,jz', comments='')
        np.savetxt(f"{dump_prefix}_axis.csv",
                   np.column_stack([d['zv'], h_ax, K[i0, 0, :], J_ax, jz_ax]),
                   delimiter=',', header='z,h,K,J,jz', comments='')

if __name__ == '__main__':
    ov = 3
    args = sys.argv[1:]
    if '--ov' in args:
        idx = args.index('--ov'); ov = int(args[idx + 1]); args = args[:idx] + args[idx + 2:]
    dump = None
    if '--dump' in args:
        idx = args.index('--dump'); dump = args[idx + 1]; args = args[:idx] + args[idx + 2:]
    for p in args:
        analyze(p, oversamp=ov, dump_prefix=dump)
