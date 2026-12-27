#!/usr/bin/env python3
"""Dense checks of matching across a finite clean piece and shell probability exponents."""
from verify_free import X,Y,Z,Id,free,layer,norm,np,pi,xx,tensor,kick,dual,unitary,configs,onsite
seed=443916
rng=np.random.default_rng(seed)

def opdiag(A,t):
    return np.cos(t)*np.eye(len(A))-1j*np.sin(t)*A
def orbit(U,A,N):
    p=np.linalg.matrix_power(U,N)
    return p.conj().T@A@p
def pieces():
    scores=np.zeros(7)
    for orig in (False,True):
        for rep in range(7):
            # sites i=0,1 arbitrary inner; 2..5 ideal; 6 right exterior
            n=7
            h=rng.uniform(.4,1.15,n)
            J=rng.uniform(.4,1.15,n-1)
            g=rng.uniform(.06,.13,n if orig else n-1)
            eps=.0005
            p=tensor([Id]*n)
            D=tensor(map(kick,g)) if orig else None
            gates=unitary if orig else dual
            h0=h.copy()
            J0=J.copy()
            small=h0[2:6] if orig else J0[1:6]
            small[:]=0
            ideal=gates(h0,J0,g)
            small[:]=eps
            actual=gates(h0,J0,g)
            small[:]=0
            Ui=gates(h[:2],J[:1],g[:2 if orig else 1])
            Uo=gates(h[6:7],J[:0],g[6:7] if orig else g[:0])
            th=J[2:5] if orig else h[2:6]
            gl=g[3:5] if orig else g[2:5]
            F=free(th,gl,orig)
            U0=tensor([Ui,F,Uo])
            if orig:
                k0=g.copy()
                k0[[2,5]]=0
                W=tensor(map(kick,k0))
                def gate(x,loc):
                    return (onsite(n,loc,kick(g[loc]))@W@
                            opdiag(onsite(n,x,Z)@onsite(n,x+1,Z),J[x])@W.conj().T)
                Fi=gate(1,2)
                Fo=gate(5,5)
            else:
                Fi=xx(n,1,g[1])
                Fo=xx(n,5,g[5])
            scores[0]=max(scores[0],norm(Fo@Fi@U0-ideal,2))
            assert norm(Fo@Fi-Fi@Fo,2)<1e-11
            Uin=Fi@U0
            A=onsite(n,1,Y)
            Q=onsite(n,3,Z)
            if orig: Q=Q@onsite(n,4,Z)
            M=layer(gl,True)@layer(th)
            edges=[0]
            center=[0]
            for k in range(1,10):
                P=np.linalg.matrix_power(M,k)
                edges.append(norm(P[:2,-2:],2))
                center.append(norm(P[2:4,:2],2)+norm(P[2:4,-2:],2))
                v=orbit(U0,Fi,k)
                B=orbit(Uin,A,k)
                C=orbit(ideal,A,k)
                E=orbit(actual,A,k)
                S=orbit(U0,Q,k)
                T=orbit(ideal,Q,k)
                numer=[norm(v@Fo-Fo@v,2), norm(B@Fo-Fo@B,2),
                       norm(C-B,2), norm(C-E,2),norm(S-T,2)]
                denom=[32*edges[k],64*k*max(edges),64*k*k*max(edges),
                       2*k*len(small)*eps,16*k*max(center)]
                scores[1:6]=np.maximum(scores[1:6],np.array(numer)/(np.array(denom)+1e-10))
            # Determination of a whole spin configuration by the random bond
            # signs and one anchor, or by the random sites in the pair model.
            c=configs(n)
            signs=np.c_[c[:,1:]*c[:,:-1],c[:,0]] if orig else c
            assert len(np.unique(signs,axis=0))==2**n
            prefix=np.prod(np.cos(g))
            scores[-1]=max(scores[-1],max(abs(abs(np.diag(actual))-prefix)))
    print("factorization error, gate, orbit, comparison, restoration, middle ratios, trace error")
    print(np.array2string(scores,precision=6))
    assert max(scores)<1.0001 and max(scores[0],scores[-1])<1e-10

def scales():
    # For a fixed packet exponent, all physical and free tests can be
    # done on logarithms. Constants in hypothetical estimates are illustrative.
    c=1e-4
    for l in (3e7,1e8,1e11):
        for b in [17.,1.e-4*l/16]:
            a=2*50+8*b if b==17 else 16*b
            assert a>=100+8*b
            assert a<=c*l
            for r in (8,16,60,1e8):
                ldc=(np.log(10000)-l/2)*r/4
                assert ldc+(2.5*a+3*b)*r<0
                assert 2*50*np.log(2)-a+2*b<=-5*b
            if a==16*b: assert 8*a-l< -24*b
    for k in (4,5,9,20,40):
        r=4**k
        middle=2*(int(8*r//3)-int((7*r+2)//3)-1)
        assert middle>=r/2
        assert middle/(24*r+1)>=.02
    print("decay margins and counts pass")

def kick_parameters():
    for m,a,c,d in [(1,1/8,.61,.25),(2,1/16,.31,.25)]:
        assert 3*a*np.log2(3)<c
        assert m*c+a+d<1
        assert 2*(1-a-d)>=1.25
        print("kick order",m,"decay and initial smallness margins",
              np.round([c-3*a*np.log2(3),1-m*c-a-d],6))
    for n in range(1,8):
        conf=configs(n)
        eff=np.column_stack([conf[:,0],conf[:,1:]*conf[:,:-1]])
        for i,x in enumerate(conf):
            for j in range(i):
                change=x!=conf[j]
                assert max(abs(eff[i]-eff[j]))==2
                if not all(change):
                    j0=np.nonzero(change[:-1]!=change[1:])[0][0]
                    assert abs(eff[i,j0+1]-eff[j,j0+1])==2
    print("anchored gaps pass")
    assert (1+48*np.sqrt(3))*4**.25<256
    assert 2*50*4*np.log(256)<3000
    assert 30000>2*50+8*3000

if __name__=='__main__':
    print("seed",seed)
    pieces()
    scales()
    kick_parameters()
