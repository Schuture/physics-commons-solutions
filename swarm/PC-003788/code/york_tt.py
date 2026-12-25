#!/usr/bin/env python3
"""
Exact nonperturbative York covariant TT projection (Ota-Macpherson-Coulton 2111.09163)
and standard coordinate TT diagnostics (metric-TT Eqs. (29)-(31) & At-TT Eq. (42) of 2612.13345; Eq. (47) of 2611.24581)
on saved BSSN snapshots (out.bin).
"""
import struct
import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

def load_snapshot(path, idx=-1):
    with open(path, "rb") as f:
        nx, ny, nz, nf, nt = struct.unpack("5i", f.read(20))
        L, = struct.unpack("d", f.read(8))
        ntot = nx * ny * nz
        rec = 8 + nf * ntot * 8
        if idx < 0:
            idx = nt + idx
        f.seek(28 + idx * rec)
        t, = struct.unpack("d", f.read(8))
        data = np.fromfile(f, dtype=np.float64, count=nf * ntot).reshape(nf, nx, ny, nz)
    return t, L, nt, data

def d1_fd4(f, dx, axis):
    if f.shape[axis] == 1:
        return np.zeros_like(f)
    return (np.roll(f, 2, axis=axis) - 8*np.roll(f, 1, axis=axis)
            + 8*np.roll(f, -1, axis=axis) - np.roll(f, -2, axis=axis)) / (12.0 * dx)

def sym6_to_3x3(S):
    # S shape: (6, nx, ny, nz) -> (3, 3, nx, ny, nz)
    return np.array([
        [S[0], S[1], S[2]],
        [S[1], S[3], S[4]],
        [S[2], S[4], S[5]],
    ])

def inv3x3_field(g):
    # g shape: (3, 3, nx, ny, nz)
    a, b, c = g[0,0], g[0,1], g[0,2]
    d, e, f = g[1,1], g[1,2], g[2,2]
    c00 = d*f - e*e
    c01 = c*e - b*f
    c02 = b*e - c*d
    c11 = a*f - c*c
    c12 = b*c - a*e
    c22 = a*d - b*b
    det = a*c00 + b*c01 + c*c02
    inv = np.empty_like(g)
    inv[0,0] = c00/det; inv[0,1] = inv[1,0] = c01/det; inv[0,2] = inv[2,0] = c02/det
    inv[1,1] = c11/det; inv[1,2] = inv[2,1] = c12/det; inv[2,2] = c22/det
    return inv, det

def k_vec_fd4(nx, ny, nz, L):
    dx = L / nx
    def kf(n):
        if n == 1:
            return np.array([0.0])
        k = 2*np.pi*np.fft.fftfreq(n, d=dx)
        return (8*np.sin(k*dx) - np.sin(2*k*dx)) / (6.0*dx)
    return np.meshgrid(kf(nx), kf(ny), kf(nz), indexing='ij')

def k_vec_spec(nx, ny, nz, L):
    dx = L / nx
    def kf(n):
        return np.array([0.0]) if n == 1 else 2*np.pi*np.fft.fftfreq(n, d=dx)
    return np.meshgrid(kf(nx), kf(ny), kf(nz), indexing='ij')

def tt_project_field(D, L, use_fd4_k=True):
    # D shape: (3, 3, nx, ny, nz)
    _, _, nx, ny, nz = D.shape
    KX, KY, KZ = k_vec_fd4(nx, ny, nz, L) if use_fd4_k else k_vec_spec(nx, ny, nz, L)
    K2 = KX**2 + KY**2 + KZ**2
    K2s = np.where(K2 == 0, 1.0, K2)
    kh = np.array([KX/np.sqrt(K2s), KY/np.sqrt(K2s), KZ/np.sqrt(K2s)])
    P = np.eye(3)[:,:,None,None,None] - kh[:,None,:,:,:]*kh[None,:,:,:,:]
    Dk = np.fft.fftn(D, axes=(2,3,4))
    PD = np.einsum("ijxyz,jkxyz->ikxyz", P, Dk)
    PDP = np.einsum("ijxyz,jkxyz->ikxyz", PD, P)
    trPD = np.einsum("iixyz->xyz", PD)
    DTTk = PDP - 0.5 * P * trPD[None,None,:,:,:]
    DTTk[:,:,0,0,0] = 0.0
    return np.fft.ifftn(DTTk, axes=(2,3,4)).real, DTTk

def compute_standard_and_york(path, idx=-1, kappa=1.0):
    t, L, nt, data = load_snapshot(path, idx)
    _, nx, ny, nz = data.shape
    dx = L / nx
    chi = data[0]
    gt = sym6_to_3x3(data[1:7])
    K = data[7]
    At = sym6_to_3x3(data[8:14])
    alpha = data[14]
    beta = data[15:18]

    gam = gt / chi[None,None,:,:,:]
    gam_inv, det_gam = inv3x3_field(gam)
    sqrt_gam = np.sqrt(det_gam)
    Vtot = np.sum(sqrt_gam) * (dx**3 if nz > 1 else dx**2)
    Lvol = (L**3 if nz > 1 else L**2)
    a_V = (Vtot / Lvol)**(1.0/3.0)
    alp_V = np.sum(alpha * sqrt_gam) / np.sum(sqrt_gam)
    K_V = np.sum(alpha * K * sqrt_gam) / np.sum(sqrt_gam)
    H_V = -K_V / (3.0 * alp_V)
    Hcal_V = -K_V / 3.0

    # --- 1) Metric-perturbation TT (2612.13345 Eqs. (29)-(31), plus a_V/H_V in Eqs. (32)-(34)) ---
    # K_{ij} = (At_{ij}/chi + (1/3) gam_{ij} K)
    Kij = At / chi[None,None,:,:,:] + (1.0/3.0) * gam * K[None,None,:,:,:]
    # L_beta gam_{ij}
    Lbg = np.zeros_like(gam)
    dgam = [d1_fd4(gam, dx, a+2) for a in range(3)]
    dbet = [d1_fd4(beta, dx, a+1) for a in range(3)] # dbet[a][b] = d_a beta^b
    for i in range(3):
        for j in range(3):
            s = sum(beta[k]*dgam[k][i,j] + gam[k,j]*dbet[i][k] + gam[i,k]*dbet[j][k] for k in range(3))
            Lbg[i,j] = s
    dq_dt = (-2.0*alpha[None,None,:,:,:]*Kij + Lbg - 2.0*Hcal_V*gam) / (a_V*a_V)
    D_met = dq_dt / alp_V
    D_met_TT, D_met_TTk = tt_project_field(D_met, L, use_fd4_k=True)
    rho_met = np.mean(np.sum(D_met_TT**2, axis=(0,1))) / (4.0 * kappa) # 1/(32 pi G) = 1/(4 kappa)
    Om_met = rho_met / (3.0 * H_V**2 / kappa) # = mean(D^2)/(12 H_V^2)

    # --- 2) Conformal At-TT (2612.13345 Eq. (42) / 2611.24581 Eq. (47)) ---
    D_At = -2.0 * At
    D_At_TT, D_At_TTk = tt_project_field(D_At, L, use_fd4_k=True)
    Om_At = np.mean(np.sum(D_At_TT**2, axis=(0,1))) / (12.0 * H_V**2)

    # --- 3) Nonperturbative York covariant TT of K^{ab} (2111.09163 Eqs. (12)-(14)) ---
    KX, KY, KZ = k_vec_spec(nx, ny, nz, L)
    Kv_s = [KX, KY, KZ]
    def d1_sp(f, axis):
        if f.shape[axis] == 1:
            return np.zeros_like(f)
        k1 = Kv_s[axis] if f.ndim == 3 else (Kv_s[axis-1] if f.ndim == 4 else Kv_s[axis-2])
        # Use exact single-axis rfft/fft along axis:
        k_ax = 2*np.pi*np.fft.fftfreq(f.shape[axis], d=dx)
        if f.shape[axis] % 2 == 0:
            k_ax[f.shape[axis]//2] = 0.0
        sh = [1]*f.ndim; sh[axis] = f.shape[axis]
        return np.fft.ifft(1j * k_ax.reshape(sh) * np.fft.fft(f, axis=axis), axis=axis).real

    # A^{ij} = gam^{ik} gam^{jl} (At_{kl}/chi)
    A_uu = np.einsum("ikxyz,jlxyz,klxyz->ijxyz", gam_inv, gam_inv, At / chi[None,None,:,:,:])
    dgam_sp = [d1_sp(gam, a+2) for a in range(3)]
    Gam = np.zeros((3,3,3,nx,ny,nz)) # Gam[c,a,b] = Gamma^c_{ab}
    for c in range(3):
        for a in range(3):
            for b in range(3):
                s = 0.0
                for d in range(3):
                    s += 0.5 * gam_inv[c,d] * (dgam_sp[a][d,b] + dgam_sp[b][a,d] - dgam_sp[d][a,b])
                Gam[c,a,b] = s

    def cov_div_sym(T):
        out = np.zeros((3, nx, ny, nz))
        Gam_tr = np.array([Gam[0,0,k] + Gam[1,1,k] + Gam[2,2,k] for k in range(3)])
        for i in range(3):
            s = sum(d1_sp(T[i,j], j) for j in range(3))
            s += np.einsum("jkxyz,jkxyz->xyz", Gam[i], T)
            s += sum(Gam_tr[k] * T[i,k] for k in range(3))
            out[i] = s
        return out

    def LV_of(V):
        DV = np.zeros((3,3,nx,ny,nz))
        for a in range(3):
            dVa = d1_sp(V, a+1)
            for b in range(3):
                DV[a,b] = dVa[b] + sum(Gam[b,a,c]*V[c] for c in range(3))
        divV = DV[0,0] + DV[1,1] + DV[2,2]
        DuV = np.einsum("iaxyz,abxyz->ibxyz", gam_inv, DV)
        return DuV + DuV.transpose(1,0,2,3,4) - (2.0/3.0) * gam_inv * divV[None,None,:,:,:]

    rhs = cov_div_sym(A_uu)
    # Remove exact nullspace compatibility constant (int sqrt(gam) rhs ~ 0)
    # Also fix precond sign: D_j (LV)^{ij} ~ a_V^{-2} (-k^2 V^i - (1/3) k^i k.V)
    if nx % 2 == 0: KX[nx//2,:,:] = 0.0
    if ny % 2 == 0: KY[:,ny//2,:] = 0.0
    if nz > 1 and nz % 2 == 0: KZ[:,:,nz//2] = 0.0
    K2 = KX**2 + KY**2 + KZ**2
    K2s = np.where(K2 == 0, 1.0, K2)
    # Flat operator in Fourier space: M_{ib}(k) = -a_V^{-2} (k^2 delta_{ib} + (1/3) k_i k_b)
    # Exact inverse: M^{-1}_{bi} = -a_V^2 / k^2 * (delta_{bi} - (1/4) k_b k_i / k^2)
    Kv = np.array([KX, KY, KZ])
    def precond(v):
        V = v.reshape(3, nx, ny, nz)
        Vk = np.fft.fftn(V, axes=(1,2,3))
        kdotV = Kv[0]*Vk[0] + Kv[1]*Vk[1] + Kv[2]*Vk[2]
        Uk = -(a_V**2 / K2s)[None,:,:,:] * (Vk - 0.25 * Kv * (kdotV / K2s)[None,:,:,:])
        Uk[:,0,0,0] = 0.0
        return np.fft.ifftn(Uk, axes=(1,2,3)).real.ravel()

    def matvec(v):
        V = v.reshape(3, nx, ny, nz)
        V = V - np.mean(V, axis=(1,2,3), keepdims=True)
        out = cov_div_sym(LV_of(V))
        # For periodic domain with Killing-free metric, pin zero mode cleanly:
        out = out - np.mean(out, axis=(1,2,3), keepdims=True)
        return (out + np.mean(v.reshape(3, nx, ny, nz), axis=(1,2,3), keepdims=True)).ravel()

    sz = 3 * nx * ny * nz
    Aop = LinearOperator((sz, sz), matvec=matvec, dtype=float)
    Mop = LinearOperator((sz, sz), matvec=precond, dtype=float)
    rhs0 = rhs - np.mean(rhs, axis=(1,2,3), keepdims=True)
    Vsol, info = gmres(Aop, rhs0.ravel(), M=Mop, rtol=1e-11, maxiter=200)
    Vsol = Vsol.reshape(3, nx, ny, nz)
    Vsol -= np.mean(Vsol, axis=(1,2,3), keepdims=True)
    KTT_uu = A_uu - LV_of(Vsol)
    div_res = cov_div_sym(KTT_uu)
    div_rel = np.sqrt(np.mean(np.sum(div_res**2, axis=0))) / (np.sqrt(np.mean(np.sum(rhs**2, axis=0))) + 1e-30)
    tr_res = np.max(np.abs(np.einsum("ijxyz,ijxyz->xyz", gam, KTT_uu)))
    # rho_K = (1/(2*kappa)) K_{ij}^{TT} K^{ij}_{TT}  (2111.09163 Eq. (14); note rho_K = rho_GW/2 for free GWs!)
    KTT_sq = np.einsum("ikxyz,jlxyz,ijxyz,klxyz->xyz", gam, gam, KTT_uu, KTT_uu)
    rho_K = np.sum(KTT_sq * sqrt_gam) / np.sum(sqrt_gam) / (2.0 * kappa)
    # Report 2*rho_K / rho_c so it directly matches Omega_GW = (rho_K + rho_R)/rho_c in linear limit!
    Om_York = (2.0 * rho_K) / (3.0 * H_V**2 / kappa)

    # Also compute shell-averaged power spectra for met and At!
    KX_s, KY_s, KZ_s = k_vec_spec(nx, ny, nz, L)
    kmag = np.sqrt(KX_s**2 + KY_s**2 + KZ_s**2)
    k0 = 2.0 * np.pi / L
    # In 2D (nz=1), shell norm: rho_GW = sum_k |D_k|^2 / (4 kappa L^4) [if D_k = fft*dx^2]
    # Note: np.fft.fftn has no dx^2 factor, so D_k_cont = fft * (dx^d) = fft * L^d / N^d -> mean(D^2) = sum |fft|^2 / N^{2d}
    Nd = nx * ny * nz
    p_met = np.sum(np.abs(D_met_TTk)**2, axis=(0,1)) / (12.0 * H_V**2 * Nd**2)
    p_At  = np.sum(np.abs(D_At_TTk)**2,  axis=(0,1)) / (12.0 * H_V**2 * Nd**2)
    # Bin by integer m = round(kmag / k0)
    bins = {}
    for m in range(1, min(nx//2, 8) + 1):
        mask = (kmag >= (m - 0.5)*k0) & (kmag < (m + 0.5)*k0)
        if np.any(mask):
            bins[m] = (float(np.sum(p_met[mask])), float(np.sum(p_At[mask])), int(np.sum(mask)))

    return {
        "t": t, "a_V": float(a_V), "H_V": float(H_V), "alp_V": float(alp_V),
        "Om_met": float(Om_met), "Om_At": float(Om_At), "Om_York": float(Om_York),
        "york_div_rel": float(div_rel), "york_tr_res": float(tr_res), "york_info": int(info),
        "bins": bins,
    }

if __name__ == "__main__":
    import sys, json
    idx = int(sys.argv[2]) if len(sys.argv) > 2 else -1
    res = compute_standard_and_york(sys.argv[1], idx=idx)
    print(json.dumps(res, indent=2))
