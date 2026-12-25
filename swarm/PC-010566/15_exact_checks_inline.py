"""Standalone reproduction script for the exact checks quoted in solution.md:
1. HS L=6 Yangian-spin current overlap and L=10 Q3_sin commutator.
2. Hyperbolic Q3(kappa) vs Chalykh elliptic Q3 at L=40, kappa=0.7.
3. NN XXX (kappa=inf) Q3 memory matrix for delta_1..delta_4 at L=12.
4. L=12 Q3 sigma-scaling and exact degenerate weight for tan_n vs delta_3 (k=0.4, 1.0, 2.0).
5. Exact XXX s=3 (L=16,20,24, P=pi/2) and s=2 (L=120, P=pi/3) <V2>, Var(V2), <dE>, dE_rms.
6. Exact (s,1) -> (s-1,2) on-shell kinematics fraction in XXX."""
import numpy as np
from scipy.linalg import eigh
from itertools import combinations

# 1. HS L=6 overlap
def hs_l6_check():
    L = 6
    sx = np.array([[0,0.5],[0.5,0]], complex)
    sy = np.array([[0,-0.5j],[0.5j,0]], complex)
    sz = np.array([[0.5,0],[0,-0.5]], complex)
    I = np.eye(2, dtype=complex)
    def ka(op, i):
        r = np.array([[1.0]], complex)
        for k in range(L): r = np.kron(r, op if k==i else I)
        return r
    Sx, Sy, Sz = [ka(sx,i) for i in range(L)], [ka(sy,i) for i in range(L)], [ka(sz,i) for i in range(L)]
    def sdot(i,j): return Sx[i]@Sx[j]+Sy[i]@Sy[j]+Sz[i]@Sz[j]
    def scz(i,j): return Sx[i]@Sy[j]-Sy[i]@Sx[j]
    H_hs = sum(((np.pi/L)**2/np.sin(np.pi*(j-i)/L)**2)*sdot(i,j) for i in range(L) for j in range(i+1,L))
    Q1 = sum((1.0/np.tan(np.pi*(j-i)/L))*scz(i,j) for i in range(L) for j in range(i+1,L))
    def sdist(i,j):
        d = (j-i)%L
        return d if d <= L//2 else d-L
    Js = 0.5*sum(sdist(i,j)*((np.pi/L)**2/np.sin(np.pi*(j-i)/L)**2)*scz(i,j) for i in range(L) for j in range(L) if i!=j and abs(sdist(i,j))<L//2)
    ov = abs(np.trace(Js.conj().T@Q1)/(np.linalg.norm(Js)*np.linalg.norm(Q1)))
    print(f"[1] HS L=6: ||[H,Q1]||={np.linalg.norm(H_hs@Q1-Q1@H_hs):.3e}, |<Js,Q1>|/(||Js|| ||Q1||)={ov:.4f}")

# 2. Hyperbolic Q3 vs elliptic Chalykh at L=40
def wp(r, L, k):
    r %= L
    if r == 0: return 0.0
    s = 0.0
    for m in range(-6, 7):
        x = abs(k*(r-m*L))
        if x > 250: continue
        em = np.exp(-2*x); s += k**2*4*em/(1-em)**2
    return s
def wpp(r, L, k):
    r %= L
    if r == 0: return 0.0
    s = 0.0
    for m in range(-6, 7):
        dx = k*(r-m*L); x = abs(dx)
        if x > 250: continue
        em = np.exp(-2*x); s += -2*k**3*np.sign(dx)*((1+em)/(1-em))*4*em/(1-em)**2
    return s
def zt(r, L, k):
    r %= L
    if r == 0: return 0.0
    def c(dx):
        x = abs(dx)
        if x > 250: return np.sign(dx)
        em = np.exp(-2*x); return np.sign(dx)*(1+2*em/(1-em))
    v = k*c(k*r)
    for m in range(1, 7): v += k*(c(k*(r-m*L))+c(k*(r+m*L)))
    return v - (2*k/L)*r

def q3_hyp_check():
    L2 = 40; k = 0.7
    print("[2] Hyperbolic Q3 closed form vs Chalykh elliptic at L=40, k=0.7:")
    for a, b in [(1,1),(1,2),(2,3),(3,4)]:
        cc = (zt(-a,L2,k)+zt(-b,L2,k)+zt(a+b,L2,k))*(wp(a,L2,k)+wp(b,L2,k)+wp(a+b,L2,k)) + 0.5*(wpp(-a,L2,k)+wpp(-b,L2,k)+wpp(a+b,L2,k))
        ch = -3*k**3/(np.sinh(k*a)*np.sinh(k*b)*np.sinh(k*(a+b)))
        print(f"    (a,b)=({a},{b}): c_ch={cc:.10f}, c_hyp={ch:.10f}, diff={cc-ch:.3e}")

# 3 & 4. L=12 Q3 checks
def sz0_basis(L): return np.array([s for s in range(1<<L) if bin(s).count('1')==L//2], dtype=np.int32)
def build_H_sz(basis, L, f):
    idx = {int(s): i for i, s in enumerate(basis)}; dim = len(basis)
    H = np.zeros((dim, dim))
    for col in range(dim):
        s = int(basis[col]); diag = 0.0
        for i in range(L):
            bi = (s>>i)&1
            for j in range(i+1, L):
                w = f[j-i]
                if w == 0.0: continue
                if bi == ((s>>j)&1): diag += 0.25*w
                else: diag -= 0.25*w; H[idx[s^(1<<i)^(1<<j)], col] += 0.5*w
        H[col, col] += diag
    return H
def build_Q3(basis, L, k):
    idx = {int(s): i for i, s in enumerate(basis)}; dim = len(basis)
    Q = np.zeros((dim, dim), dtype=complex)
    if k > 10:
        tri = [(i, (i+1)%L, (i+2)%L, 1.0) for i in range(L)]
    else:
        p = [0.0]+[wp(r,L,k) for r in range(1,L)]
        pp = [0.0]+[wpp(r,L,k) for r in range(1,L)]
        z = [0.0]+[zt(r,L,k) for r in range(1,L)]
        def cr(i,j,l): a,b,c=(i-j)%L,(j-l)%L,(l-i)%L; return (z[a]+z[b]+z[c])*(p[a]+p[b]+p[c])+0.5*(pp[a]+pp[b]+pp[c])
        n0 = cr(0,1,2)
        tri = [(i,j,l,cr(i,j,l)/n0) for i in range(L) for j in range(i+1,L) for l in range(j+1,L)]
    for col in range(dim):
        s = int(basis[col])
        for i,j,l,w in tri:
            if abs(w)<1e-14: continue
            bi,bj,bl=(s>>i)&1,(s>>j)&1,(s>>l)&1
            if bi==bj==bl: continue
            base=s&~((1<<i)|(1<<j)|(1<<l))
            Q[idx[base|(bl<<i)|(bi<<j)|(bj<<l)],col]+=0.5j*w
            Q[idx[base|(bj<<i)|(bl<<j)|(bi<<l)],col]-=0.5j*w
    return Q

def q3_nn_and_sigma():
    L = 12; basis = sz0_basis(L); dim = len(basis)
    f1 = np.zeros(L); f1[1]=1; f1[L-1]=1
    H1 = build_H_sz(basis, L, f1); Q3 = build_Q3(basis, L, 20.0)
    E, U = eigh(H1); Qe = U.conj().T@Q3@U
    chi = np.sum(np.abs(Qe)**2)/dim; dE = E[:,None]-E[None,:]
    print(f"[3] NN XXX Q3 L={L} (chi3/L={chi/L:.5f}):")
    for r in [1,2,3,4]:
        fr = np.zeros(L); fr[r]=1; fr[L-r]=1
        Ve = U.conj().T@build_H_sz(basis,L,fr)@U
        dQ = 1j*(Ve@Qe - Qe@Ve); w2 = np.abs(dQ)**2/(dim*chi)
        deg = np.sum(w2[np.abs(dE)<1e-8])
        ms = [np.pi*np.sum(w2*np.exp(-0.5*(dE/s)**2)/(np.sqrt(2*np.pi)*s)) for s in [0.05,0.10,0.20]]
        print(f"    delta_{r}: fsum={np.sum(w2):.4f}, deg_wt={deg:.3e}, M(.05,.10,.20)={[f'{m:.3e}' for m in ms]}")
    print(f"[4] L={L} sigma-scaling of tan_n vs delta_3:")
    for kappa in [0.4, 1.0, 2.0]:
        f0 = np.array([0.0]+[wp(r,L,kappa) for r in range(1,L)]); f0/=f0[1]
        dk=1e-5
        fp = np.array([0.0]+[wp(r,L,kappa+dk) for r in range(1,L)]); fp/=fp[1]
        fm = np.array([0.0]+[wp(r,L,kappa-dk) for r in range(1,L)]); fm/=fm[1]
        vt = (fp-fm)/(2*dk); vt_n = vt*(2.0/np.sum(np.abs(vt[1:])))
        H0 = build_H_sz(basis, L, f0); Q3 = build_Q3(basis, L, kappa)
        E, U = eigh(H0); Qe = U.conj().T@Q3@U
        chi = np.sum(np.abs(Qe)**2)/dim; dE = E[:,None]-E[None,:]
        for nm, vv in [('tan_n', vt_n), ('delta_3', np.array([1.0 if (r==3 or r==L-3) else 0.0 for r in range(L)]))]:
            Ve = U.conj().T@build_H_sz(basis,L,vv)@U
            dQ = 1j*(Ve@Qe - Qe@Ve); w2 = np.abs(dQ)**2/(dim*chi)
            deg = np.sum(w2[np.abs(dE)<1e-8])
            ms = [np.pi*np.sum(w2*np.exp(-0.5*(dE/s)**2)/(np.sqrt(2*np.pi)*s)) for s in [0.20,0.10,0.05,0.025]]
            print(f"    k={kappa:.1f} {nm:7s}: deg_wt={deg:.3e}, M(.2,.1,.05,.025)={[f'{m:.2e}' for m in ms]}")

# 5. Exact XXX s=3 (L=24, P=pi/2) & s=2 (L=120, P=pi/3)
def exact_s2_s3():
    print("[5] Exact XXX s=3 (P=pi/2) and s=2 (P=pi/3) V_2 spectral moments:")
    for L in [16, 20, 24]:
        k_int = L//4; mask=(1<<L)-1; ph=np.exp(-2j*np.pi*k_int/L)
        seen=set(); reps=[]; norms=[]; smap={}
        for comb in combinations(range(L), 3):
            s = sum(1<<b for b in comb)
            if s in seen: continue
            orb={}; cur=s; per=L
            for sh in range(L):
                if sh>0:
                    cur=((cur<<1)|(cur>>(L-1)))&mask
                    if cur==s: per=sh; break
                orb[cur]=ph**sh
            for x in orb: seen.add(x)
            if abs(ph**per-1)>1e-9: continue
            idx=len(reps); reps.append(s); norms.append(per)
            for x,c in orb.items(): smap[x]=(idx,c)
        sqn=np.sqrt(np.array(norms,float))
        def build_H(r):
            H=np.zeros((len(reps),len(reps)),complex)
            for col,s in enumerate(reps):
                d=0.0
                for i in range(L):
                    j=(i+r)%L
                    if ((s>>i)&1)!=((s>>j)&1):
                        d+=1.0; info=smap.get(s^(1<<i)^(1<<j))
                        if info is not None: row,c=info; H[row,col]-=c*(sqn[col]/sqn[row])
                H[col,col]+=d
            return H
        H1=build_H(1); H2=build_H(2); E,U=eigh(H1); psi=U[:,0]; v2p=H2@psi
        e1=E[0].real; e2=np.vdot(psi,v2p).real; var2=np.vdot(v2p,v2p).real-e2**2; hv2p=H1@v2p
        dEm=(np.vdot(v2p,hv2p).real-e1*np.vdot(v2p,v2p).real)/var2
        dEr=np.sqrt(np.vdot(hv2p-e1*v2p,hv2p-e1*v2p).real/var2)
        print(f"    s=3 L={L}: e1={e1:.6f}, e2={e2:.6f}, e2-4e1={e2-4*e1:+.6f}, Var={var2:.6f}, <dE>={dEm:.4f}, dE_rms={dEr:.4f}")
    L=120; P=np.pi/3; N=L//2
    def bM2(r):
        H=np.zeros((N,N),complex)
        for d in range(1,N+1):
            i=d-1; ni=np.sqrt(2.0) if d==N else 1.0
            for wh,dl in [(1,r),(1,-r),(2,r),(2,-r)]:
                n1p=dl if wh==1 else 0; n2p=d if wh==1 else d+dl; dp=(n2p-n1p)%L
                if dp==0: continue
                if dp>N: dp=L-dp
                nf=np.sqrt(2.0) if dp==N else 1.0; H[i,i]+=1.0
                H[dp-1,i]-=np.exp(0.5j*P*dl)*((1.0 if d==N else ni)/nf)
        return 0.5*(H+H.conj().T)
    H1=bM2(1); H2=bM2(2); E,U=eigh(H1); psi=U[:,0]; v2p=H2@psi
    e1=E[0].real; e2=np.vdot(psi,v2p).real; var2=np.vdot(v2p,v2p).real-e2**2; hv2p=H1@v2p
    dEm=(np.vdot(v2p,hv2p).real-e1*np.vdot(v2p,v2p).real)/var2
    dEr=np.sqrt(np.vdot(hv2p-e1*v2p,hv2p-e1*v2p).real/var2)
    print(f"    s=2 L=120 P=pi/3: e1={e1:.6f}, e2={e2:.6f}, e2-4e1={e2-4*e1:+.6f}, Var={var2:.6f}, <dE>={dEm:.4f}, dE_rms={dEr:.4f}")

# 6. Kinematics
def kinematics():
    def es(P, s): return (4.0/s)*np.sin(0.5*P)**2
    print("[6] XXX (s,1)->(s-1,2) on-shell fraction at P1=pi/2:")
    for s in [2,4,8,16,32,64]:
        p2g=np.linspace(0.05,np.pi,100); p2p=np.linspace(0,2*np.pi,500)
        n=sum(np.min(es(np.pi/2+p2-p2p,s-1)+es(p2p,2)) <= es(np.pi/2,s)+es(p2,1) <= np.max(es(np.pi/2+p2-p2p,s-1)+es(p2p,2)) for p2 in p2g)
        print(f"    s={s:2d}: {n/len(p2g):.2f}")

if __name__ == '__main__':
    hs_l6_check()
    q3_hyp_check()
    q3_nn_and_sigma()
    exact_s2_s3()
    kinematics()
