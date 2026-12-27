"""Adversarial dense tests of the analytic core: random binary media (no symmetry), random k in the wedge, RANDOM trial fields.
 (A) counting formula (5) against directly computed finite magnetic eigenvalues; (B) inertia and inverse bound of Q_h;
 (C) inequality (9); (D) inequality (11) incl. the infinite-tail identity, with W a perturbed moment matrix, ||A-W||<=delta."""
import numpy as np, itertools, time
rng=np.random.default_rng(12345); t0=time.time()
low=[(0,0,0),(-2,0,0),(0,-2,0),(-1,-1,-1),(-1,-1,1),(-1,1,-1),(-1,1,1)]
V=np.array([[0,0,0],[1,0,0],[1,.5,0],[1,.25,.25],[.5,.5,.5],[.75,.75,0]])
def labels(M): return np.array([g for g in itertools.product(range(-M,M+1),repeat=3) if (g[0]-g[1])%2==0 and (g[0]-g[2])%2==0])
def crossm(q): return np.array([[0,-q[2],q[1]],[q[2],0,-q[0]],[-q[1],q[0],0]])
rho=8/3; stat=dict(A=0,B=0,C=[],D=[],T=[]); trials=0
R=16
idx=np.arange(R); I,J_,K_=np.meshgrid(idx,idx,idx,indexing="ij")
while time.time()-t0<50:
    trials+=1; N=3; H=2
    y=rng.uniform(1.5,4); lam=rng.uniform(.05,1)*rho/((y+.25)*1.25)*.999; c=4.0
    assert lam*(y+1/c)*(1+1/c)<rho
    b=lam; k=V[rng.integers(6)] if rng.random()<.4 else rng.dirichlet(np.ones(6)*.6)@V
    # random binary medium with fcc period on an R^3 grid (no other symmetry): start from random low-pass or white noise
    m=rng.standard_normal((R,)*3)
    if rng.random()<.7:
        fm=np.fft.fftn(m); fr=np.fft.fftfreq(R,1/R); rr=np.sqrt(fr[:,None,None]**2+fr[None,:,None]**2+fr[None,None,:]**2); m=np.fft.ifftn(fm*np.exp(-rr**2/rng.uniform(1,9))).real
    m=m+np.roll(m,(R//2,R//2,0),(0,1,2)); m=m+np.roll(m,(R//2,0,R//2),(0,1,2))   # fcc translations
    chi=(m>np.quantile(m,rng.uniform(.1,.9))).astype(float)
    mh=np.fft.fftn(chi)/R**3
    G=labels(N); KN=len(G); D=G[:,None,:]-G[None,:,:]
    mom=(y-1)*mh[D[...,0]%R,D[...,1]%R,D[...,2]%R]*np.sinc(D/R).prod(-1)+(np.abs(D).sum(-1)==0)
    A1=(mom+mom.conj().T)/2; A=np.kron(A1,np.eye(3))
    ew=np.linalg.eigvalsh(A1); assert ew[0]>1-1e-9 and ew[-1]<y+1e-9
    C=np.zeros((3*KN,3*KN)); 
    for i,g in enumerate(G): C[3*i:3*i+3,3*i:3*i+3]=crossm(g+k)
    li=[int(np.where((G==np.array(l)).all(1))[0][0]) for l in low]; lm=np.zeros(KN,bool); lm[li]=True
    L3=np.concatenate([[3*i,3*i+1,3*i+2] for i in li]); h3=np.where(~np.repeat(lm,3))[0]
    # finite magnetic eigenvalues
    Mg=C.T@np.linalg.solve(A,C); ev=np.linalg.eigvalsh((Mg+Mg.conj().T)/2); posi=ev[ev>1e-9]; g0=2*(np.abs(k).max()<1e-14)
    assert len(ev)-len(posi)==KN+g0, (len(ev)-len(posi),KN+g0)
    # Schur complement
    Ch=C[np.ix_(h3,h3)]; nh=len(h3); Qh=np.block([[-A[np.ix_(h3,h3)],Ch.T.astype(complex)],[Ch,-lam*np.eye(nh)]])
    B=np.vstack([-A[np.ix_(h3,L3)],np.zeros((nh,21))]); Cl=C[np.ix_(L3,L3)]
    S=Cl.T@Cl/lam-A[np.ix_(L3,L3)]-B.conj().T@np.linalg.solve(Qh,B); S=(S+S.conj().T)/2
    es=np.linalg.eigvalsh(S); cnt=(es<0).sum()-7-g0
    assert cnt==(posi<lam).sum(), ("COUNT FAILS",cnt,(posi<lam).sum()); stat["A"]+=1
    sc=np.concatenate([np.ones(nh),np.ones(nh)/np.sqrt(lam)]); eq=np.linalg.eigvalsh(sc[:,None]*Qh*sc[None,:])
    assert (eq<=-1+1e-9).sum()==4*(KN-7) and (eq>=1/c-1e-9).sum()==2*(KN-7), "INERTIA FAILS"; stat["B"]+=1
    # trial fields supported in X_H (complex random, scaled from tiny to large, or near-optimal + noise)
    inH=np.abs(G).max(1)<=H; hiH=np.where(np.repeat(inH&~lm,3))[0]; pH=np.repeat(inH,3)
    dH=inH.sum(); delta=10**rng.uniform(-6,-1); Pm=rng.standard_normal((dH,dH))+1j*rng.standard_normal((dH,dH)); Pm=Pm+Pm.conj().T; Pm*=delta/np.linalg.norm(Pm,2)
    AH=A[np.ix_(pH,pH)]; Wm=AH+np.kron(Pm,np.eye(3))
    X=np.linalg.solve(Qh,-B); full=np.zeros((3*KN,21),complex); Eo=full.copy(); Eo[h3]=X[:nh]; Jo=full.copy(); Jo[h3]=X[nh:]
    amp=10**rng.uniform(-4,1)
    def noise():
        z=np.zeros((3*KN,21),complex); z[hiH]=amp*(rng.standard_normal((len(hiH),21))+1j*rng.standard_normal((len(hiH),21))); return z
    mask=np.zeros(3*KN); mask[hiH]=1; opt=rng.random()<.6
    E=noise()+(mask[:,None]*Eo if opt else 0); Jt=noise()+(mask[:,None]*Jo if opt else 0)
    U=np.zeros((3*KN,21),complex); U[L3]=np.eye(21)
    H_=lambda Z:(Z+Z.conj().T)/2
    # (9)
    a=lam; dlow=(Cl.T@Cl/lam if opt else 0)+amp*(rng.standard_normal((21,21))+1j*rng.standard_normal((21,21)))
    if opt: dlow=A[np.ix_(L3,np.arange(3*KN))]@(U+Eo)+amp*(rng.standard_normal((21,21))+1j*rng.standard_normal((21,21)))
    Df=C.T@Jt; Df[L3]=Df[L3]+dlow; DH=Df[pH]; q=G+k
    dv=np.stack([(q*Jt[:,j].reshape(-1,3)).sum(1) for j in range(21)],1)
    Ba=-Cl.T@Cl+a*(dlow+dlow.conj().T)-a/y*((1+y+delta)*DH.conj().T@DH-DH.conj().T@Wm@DH)+a*a*(Jt.conj().T@Jt-dv.conj().T@dv/rho)
    e1=np.linalg.eigvalsh(H_(-a*S-Ba)); stat["C"].append(e1.min()/max(1,np.abs(Ba).max())); assert e1.min()>-1e-8*max(1,np.abs(Ba).max()),("(9) FAILS",e1.min())
    # (11), general tail weight tau >= sup b/(|q|^2-y b) outside X_H (needs H^2>y b)
    out=~inH; tau=max(0,(b/((q[out]**2).sum(1)-y*b)).max()); assert (q[out]**2).sum(1).min()>=H**2-1e-9
    Fv=U+E; FH=Fv[pH]; WF=Wm@FH; proj=(~np.repeat(lm,3))[pH]
    Re=(C.T@Jt)[pH]-WF*proj[:,None]; Rj=C@E-b*Jt; eta=delta+33*c*delta**2+tau*delta*(y-1+delta)
    FF=FH.conj().T@FH; FW=FH.conj().T@WF; JC=Jt.conj().T@(C@E)
    Bb=Cl.T@Cl+b*(JC+JC.conj().T-b*Jt.conj().T@Jt-FW)-b*tau*((1+y)*FW-y*FF-WF.conj().T@WF)-b*eta*FF-33/32*b*c*Re.conj().T@Re-c*Rj.conj().T@Rj
    e2=np.linalg.eigvalsh(H_(b*S-Bb)); stat["D"].append(e2.min()/max(1,np.abs(Bb).max())); assert e2.min()>-1e-8*max(1,np.abs(Bb).max()),("(11) FAILS",e2.min())
print("random dense trials:",trials,"| counting (5) ok:",stat["A"],"| inertia/inverse bound ok:",stat["B"],"| (9) ok:",len(stat["C"]),"tightest rel. slack %.2e"%min(stat["C"]),"| (11) ok:",len(stat["D"]),"tightest rel. slack %.2e"%min(stat["D"]))
