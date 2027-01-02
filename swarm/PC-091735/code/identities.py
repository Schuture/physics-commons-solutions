"""Independent tests of the rotating trial state and the measurement construction."""
from diagonalize import draw, make, np
from functools import reduce
from itertools import product
from scipy.special import rel_entr, entr

I=np.eye(2)
X=np.array([[0.,1],[1,0]])
Y=np.array([[0.,-1j],[1j,0]])
Z=np.diag([1.,-1.])
pauli=(X,Y,Z)

def kron(*mats):
    return reduce(np.kron, mats)

def site(n, replacements):
    return kron(*(replacements.get(i,I) for i in range(n)))

def ev(rho,op):
    return np.einsum('ij,ji->',rho,op).real

def pure(x):
    return np.outer(x,x.conj())

def random_ket(d,rng):
    x=rng.standard_normal(d)+1j*rng.standard_normal(d)
    return x/np.linalg.norm(x)

def to_matrix(n,edges):
    values=np.zeros((n,3,n,3))
    for (i,j),g in edges.items():
        values[i,:,j,:]=g
        values[j,:,i,:]=g.T
    return values.reshape(3*n,3*n)

def rotations():
    rng=np.random.default_rng(38383)
    n=6
    singlet=np.array([0,1,-1,0])/np.sqrt(2)
    paired=kron(singlet,singlet)
    crossed=paired.reshape(2,2,2,2).transpose(0,2,1,3).ravel()
    rev=np.arange(64).reshape([2]*n).T.ravel()
    for kind in ('polarized','paired','crossed','complex'):
        discrepancies=[]
        responses=[]
        for _ in range(12):
            g=draw(n,rng)
            M=to_matrix(n,g)
            dsize=4 if kind=='polarized' else 2
            D={'polarized':np.eye(16)[0], 'paired':paired,
               'crossed':crossed,'complex':random_ket(16,rng)}[kind]
            F=singlet if kind!='complex' else random_ket(4,rng)
            phi=kron(D,F)
            W=rng.normal(size=(dsize,2))
            # The columns of Q are the joint eigenbasis of the generator.
            axes=[Y]*dsize+[Z]*(4-dsize)+[X]*2
            Q=kron(*(np.linalg.eigh(op)[1] for op in axes))
            z=2*np.indices([2]*n).reshape(n,-1).T-1
            if dsize==4:
                f=np.ones((64,dsize))
                d=2*np.ones(dsize)
            else:
                C=M[2:6:3,8:12:3]
                f=np.sin(0.5*z[:,2:4]@C.T)
                # Corresponding expectation in the computational basis.
                f0=np.sin(-0.5*z[:,2:4]@C.T)
                d=2*(np.abs(phi)**2)@(-z[:,:2]*f0)
            k=(((z[:,:dsize]*f)@W)*z[:,4:]).sum(axis=1)
            v=Q.conj().T@phi
            H=Q.conj().T@make(n,g).toarray()[rev][:,rev]@Q
            R=np.einsum('i,ij,ik->jk',abs(v)**2,z[:,4:],z[:,4:])
            mask={e:np.zeros((3,3)) for e in g}
            for i,j in product(range(dsize),(4,5)):
                mask[i,j][0,0]=g[i,j][0,0]
            Hres=Q.conj().T@make(n,mask).toarray()[rev][:,rev]@Q
            def rate(A):
                return -2*np.vdot(k*v,A@v).imag
            r=rate(Hres)
            responses.append(np.linalg.norm(d))
            estimate=d @ np.sum((W@R)*M[:3*dsize:3,12::3],axis=1)
            def energy(u):
                vec=v*np.exp(-1j*u*k)
                return np.vdot(vec,H@vec).real
            h=1e-5
            derivative=(energy(h)-energy(-h))/(2*h)
            diff=np.array([k[np.arange(64)^(1<<i)]-k for i in range(n)])
            q2=np.sum((diff**2)@(abs(v)**2))
            q4=np.sum((diff**4)@(abs(v)**2))
            bound=np.linalg.norm(M,ord=2)*(q2+np.sqrt(1.5*n*q4))
            frac=max(abs(energy(t)-energy(0)-t*rate(H))/(t*t*bound)
                     for t in [-.5,-.1,.1,.5] if bound>1e-15)
            discrepancies.append([abs(r-estimate),abs(derivative-rate(H)),frac])
        worst=np.max(discrepancies,axis=0)
        print(kind, 'max ||d|| %.6g'%max(responses),
              'commutator, derivative errors, Taylor fraction',*(f'{a:.5g}' for a in worst))
        assert worst[0]<1e-11 and worst[1]<2e-6 and worst[2]<1+1e-10
        if kind=='paired':
            assert max(responses)<1e-12
        else:
            assert min(responses)>1e-6


def test_records():
    rng=np.random.default_rng(380333)
    # POVM effects in density matrix arithmetic, independent of eigenbases.
    shots=[((I+s*p)/6,3*s*np.eye(3)[a]) for a,p in enumerate(pauli) for s in [-1,1]]
    F=np.array([kron(v[0],w[0]) for v,w in product(shots,repeat=2)])
    b=np.array([np.concatenate((v[1],w[1])) for v,w in product(shots,repeat=2)])
    B=np.array([site(2,{i:a}) for i in (0,1) for a in pauli])
    assert np.max(abs(np.einsum('ki,kxy->ixy',b,F)-B)) < 1e-12
    errors=[]
    fractions=[]
    mean_errors=[]
    def step(rho,active,M):
        n=len(active)
        cross=M[[3*i+j for i in active for j in range(3)],6:]
        dim=2**n
        t=rho.reshape(dim,4,dim,4)
        tracedA=np.einsum('iaja->ij',t)
        tracedB=np.einsum('iaib->ab',t)
        indep=kron(tracedA,tracedB)
        A=np.array([site(n,{i:a}) for i in range(n) for a in pauli])
        observable=np.einsum('kl,kij,lab->iajb',cross,A,B).reshape(rho.shape)
        gap=ev(rho-indep,observable)
        pB=np.einsum('iab,ba->i',F,tracedB).real
        fields=b@cross.T
        obtained=info=0
        for j,op in enumerate(A):
            joint=np.einsum('sji,tba,iajb->st', np.array([np.eye(dim)-op,np.eye(dim)+op])/2,
                            F,t,optimize=True).real
            prod=joint.sum(axis=1,keepdims=True)*pB
            obtained+=2*(joint[1]-prod[1])@fields[:,j]
            info+=np.sum(rel_entr(joint,prod))/np.log(2)
        errors.append(abs(gap-obtained))
        return info/(3*n),indep,gap

    for _ in range(8):
        psi=random_ket(16,rng)
        M=to_matrix(4,draw(4,rng))
        rho=pure(psi)
        A=psi.reshape(4,4)
        S=entr(np.linalg.eigvalsh(A@A.conj().T)).sum()/np.log(2)
        info,_,_=step(rho,[0,1],M)
        # Also compare the actual separable energy with the expected signed
        # deletion loss and the remaining conditional covariance.
        HAA=sum(M[i,3+j]*site(4,{0:a,1:c}) for i,a in enumerate(pauli) for j,c in enumerate(pauli))
        HAB=sum(M[3*i+a,3*j+c]*site(4,{i:pauli[a],j:pauli[c]})
                for i,j,a,c in product((0,1),(2,3),range(3),range(3)))
        HBB=sum(M[6+i,9+j]*site(4,{2:a,3:c}) for i,a in enumerate(pauli) for j,c in enumerate(pauli))
        mix=np.zeros_like(rho)
        covariance=0
        for i in [0,1]:
            order=[i,1-i,2,3,i+4,5-i,6,7]
            t=rho.reshape([2]*8).transpose(order).reshape(2,8,2,8)
            for effect,_ in shots:
                cond=np.einsum('ba,aibj->ij',effect,t)
                p=np.trace(cond).real
                delta,sep,gap=step(cond/p,[1-i],M)
                info+=p*delta/2
                covariance+=p*gap/2
                mix+=p/2*kron(I/2,sep).reshape([2]*8).transpose(order).reshape(16,16)
        fractions.append(info/S)
        mean_errors.append(abs(ev(rho-mix,HAA+HAB+HBB)-ev(rho,HAA+.5*HAB)-covariance))
    print('records: max error %.4g, max info/S %.8f, signed deletion identity error %.4g'
          %(max(errors),max(fractions),max(mean_errors)))
    assert max(errors)<1e-11 and max(fractions)<1.00000001 and max(mean_errors)<1e-11

if __name__=='__main__':
    rotations()
    test_records()
