#!/usr/bin/env python3
"""Harmonic / quantum-harmonic rigid-body normal-mode diagnostic for solid CH4.
Demonstrates explicitly why a Gaussian/harmonic trial distribution (SSCHA) fails on
plastic Phase I (Fm-3m) and on the orientationally frustrated 8a sites of Phase II (Fm-3c)."""
import numpy as np

KCAL_TO_K = 4184.0 / 8.31446261815324
KE_COUL_K = 167100.9558738398
HBAR2_2K = 24.253350089
M_H = 1.007825032
M_CH4 = 12.0 + 4.0 * M_H
R_CH = 1.09
I_CH4 = (8.0 / 3.0) * M_H * R_CH * R_CH
TET = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]], dtype=float) * (R_CH / np.sqrt(3.0))

def rot_vec(q, v):
    # q=(w,x,y,z), v=(4,3)
    w, x, y, z = q
    u = np.array([x, y, z])
    t = 2.0 * np.cross(u, v)
    return v + w * t + np.cross(u, t)

def qmul(a, b):
    aw, ax, ay, az = a; bw, bx, by, bz = b
    return np.array([
        aw*bw - ax*bx - ay*by - az*bz,
        aw*bx + ax*bw + ay*bz - az*by,
        aw*by - ax*bz + ay*bw + az*bx,
        aw*bz + ax*by - ay*bx + az*bw
    ])

def rot_delta(q, dphi):
    ang = np.linalg.norm(dphi)
    if ang < 1e-14:
        return q
    half = 0.5 * ang
    dq = np.concatenate([[np.cos(half)], np.sin(half) * dphi / ang])
    qr = qmul(dq, q)
    return qr / np.linalg.norm(qr)

def make_model(qH, rc=10.5):
    sig = np.array([[3.50, np.sqrt(3.5*2.5)], [np.sqrt(3.5*2.5), 2.50]])
    eps = np.array([[0.066, np.sqrt(0.066*0.030)], [np.sqrt(0.066*0.030), 0.030]]) * KCAL_TO_K
    q = np.array([-4*qH, qH])
    return sig, eps, q, rc

def total_energy(pos, quats, L, mod):
    sig, eps, qchg, rc = mod
    N = len(pos)
    sites = np.zeros((N, 5, 3))
    for i in range(N):
        sites[i, 1:] = rot_vec(quats[i], TET)
    s6 = sig**6; s12 = s6**2
    rc2 = rc * rc
    E = 0.0
    # Min image only for L > 2*rc (use N=32 with shifts up to +/-1)
    shs = [np.array([ix,iy,iz])*L for ix in (-1,0,1) for iy in (-1,0,1) for iz in (-1,0,1)]
    for i in range(N):
        for j in range(i, N):
            base = pos[j] - pos[i]
            base -= L * np.round(base / L)
            w = 0.5 if i == j else 1.0
            for sh in shs:
                rij = base + sh
                d2 = float(rij @ rij)
                if (i == j and d2 < 1e-12) or d2 >= rc2:
                    continue
                d = (rij[None, None, :] + sites[j][None, :, :]) - sites[i][:, None, :]
                r2 = np.sum(d*d, axis=2)
                ir2 = 1.0 / r2
                ir6 = ir2**3
                # site types
                t = np.array([0,1,1,1,1])
                em = eps[t[:,None], t[None,:]]
                s6m = s6[t[:,None], t[None,:]]
                s12m = s12[t[:,None], t[None,:]]
                eij = np.sum(4.0 * em * (s12m*ir6*ir6 - s6m*ir6))
                if qchg[1] != 0.0:
                    qm = qchg[t[:,None]] * qchg[t[None,:]]
                    eij += np.sum(KE_COUL_K * qm * np.sqrt(ir2))
                E += w * eij
    return E

def build_fm3c(a, rng):
    L = 2.0 * a
    b = np.array([[0,0,0],[0.5,0.5,0],[0.5,0,0.5],[0,0.5,0.5]])
    c45, s45 = np.cos(np.pi/8), np.sin(np.pi/8)
    pos, quats, is_8a = [], [], []
    for x in range(2):
        for y in range(2):
            for z in range(2):
                for k in range(4):
                    p = (np.array([x,y,z]) + b[k]) * a
                    pos.append(p)
                    ix, iy, iz = int(round(2*p[0]/a)), int(round(2*p[1]/a)), int(round(2*p[2]/a))
                    if ix%2==0 and iy%2==0 and iz%2==0:
                        u1,u2,u3 = rng.random(), rng.random()*2*np.pi, rng.random()*2*np.pi
                        quats.append(np.array([np.sqrt(1-u1)*np.sin(u2), np.sqrt(1-u1)*np.cos(u2),
                                               np.sqrt(u1)*np.sin(u3),   np.sqrt(u1)*np.cos(u3)]))
                        is_8a.append(True)
                    else:
                        s = 1.0 if (((ix+iy+iz)//2)%2 == 0) else -1.0
                        if iz%2==0: quats.append(np.array([c45, 0, 0, s*s45]))
                        elif iy%2==0: quats.append(np.array([c45, 0, s*s45, 0]))
                        else: quats.append(np.array([c45, s*s45, 0, 0]))
                        is_8a.append(False)
    return np.array(pos), np.array(quats), np.array(is_8a), L

def single_mol_rot_hessian(i, pos, quats, L, mod, h=1e-3):
    # Fast 3x3 rotational Hessian of molecule i keeping neighbors fixed
    # (exact local curvature of the crystal field seen by molecule i!)
    sig, eps, qchg, rc = mod
    N = len(pos); s6 = sig**6; s12 = s6**2; rc2 = rc*rc
    t = np.array([0,1,1,1,1])
    em = eps[t[:,None], t[None,:]]; s6m = s6[t[:,None], t[None,:]]; s12m = s12[t[:,None], t[None,:]]
    qm = qchg[t[:,None]] * qchg[t[None,:]]
    shs = [np.array([ix,iy,iz])*L for ix in (-1,0,1) for iy in (-1,0,1) for iz in (-1,0,1)]
    nbrs = []
    for j in range(N):
        if j == i: continue
        sj = rot_vec(quats[j], TET)
        sj5 = np.vstack([[0,0,0], sj])
        base = pos[j] - pos[i]; base -= L*np.round(base/L)
        for sh in shs:
            rij = base + sh
            if float(rij@rij) < rc2:
                nbrs.append(rij[None,:] + sj5)
    def u_of(qi):
        si = np.vstack([[0,0,0], rot_vec(qi, TET)])
        e = 0.0
        for nb in nbrs:
            d = nb[None,:,:] - si[:,None,:]
            r2 = np.sum(d*d, axis=2)
            ir2 = 1.0/r2; ir6 = ir2**3
            e += np.sum(4.0*em*(s12m*ir6*ir6 - s6m*ir6))
            if qchg[1] != 0.0:
                e += np.sum(KE_COUL_K * qm * np.sqrt(ir2))
        return e
    e0 = u_of(quats[i])
    H = np.zeros((3, 3))
    for a in range(3):
        da = np.zeros(3); da[a] = h
        ep = u_of(rot_delta(quats[i], da))
        em_ = u_of(rot_delta(quats[i], -da))
        H[a,a] = (ep - 2*e0 + em_) / (h*h)
        for b in range(a+1, 3):
            db = np.zeros(3); db[b] = h
            epp = u_of(rot_delta(quats[i], da+db))
            epm = u_of(rot_delta(quats[i], da-db))
            emp = u_of(rot_delta(quats[i], -da+db))
            emm = u_of(rot_delta(quats[i], -da-db))
            H[a,b] = H[b,a] = (epp - epm - emp + emm) / (4*h*h)
    return H, np.linalg.eigvalsh(H)

def main():
    rng = np.random.default_rng(7)
    for qH in [0.06, 0.143]:
        mod = make_model(qH, rc=10.5)
        for a in [5.55, 5.82]:
            pos, quats, is_8a, L = build_fm3c(a, rng)
            # Check local rotational Hessian eigenvalues on 8a (mol 0) vs 24d (mol 1)
            print(f"\n=== Local rotational curvature (qH={qH:.3f}, a={a:.2f} A, Fm-3c) ===")
            # Note: harmonic librational frequency hbar*omega/kB = sqrt(lambda_H * hbar^2/(I*kB))
            fac = 2.0 * HBAR2_2K / I_CH4
            for idx, name in [(0, "8a (disordered)"), (1, "24d (ordered)")]:
                _, ev = single_mol_rot_hessian(idx, pos, quats, L, mod)
                hw = [f"{np.sign(x)*np.sqrt(abs(x)*fac):.1f}" for x in ev]
                print(f"  {name:16s}: eig(K/rad^2) = [{ev[0]:8.1f}, {ev[1]:8.1f}, {ev[2]:8.1f}]   hbar*w(K) = [{', '.join(hw)}]")
            # Check random orientation in plastic Fm-3m (5 random molecules!)
            q_rand = quats.copy()
            for i in range(len(pos)):
                u1,u2,u3 = rng.random(), rng.random()*2*np.pi, rng.random()*2*np.pi
                q_rand[i] = [np.sqrt(1-u1)*np.sin(u2), np.sqrt(1-u1)*np.cos(u2), np.sqrt(u1)*np.sin(u3), np.sqrt(u1)*np.cos(u3)]
            n_neg = 0; min_ev = 1e9; max_ev = -1e9
            for i in range(16):
                _, ev = single_mol_rot_hessian(i, pos, q_rand, L, mod)
                n_neg += int(np.sum(ev < 0))
                min_ev = min(min_ev, float(ev.min()))
                max_ev = max(max_ev, float(ev.max()))
            print(f"  Fm-3m (plastic) : {n_neg}/48 NEGATIVE rotational modes! eig range [{min_ev:.1f}, {max_ev:.1f}] K/rad^2")

if __name__ == "__main__":
    main()
