"""Numerical and integer sanity checks for the circuit section. Run with ./files/python."""
from identities import np, X, Y, Z, I, site, kron, pauli
from itertools import combinations, product
from mpmath import mp

mp.dps=70
rng = np.random.default_rng(765432093)


def phase_checks():
    x,z,one = mp.matrix([[0,1],[1,0]]),mp.matrix([[1,0],[0,-1]]),mp.eye(2)
    angle = mp.mpf('.7365')
    def query(sign,t):
        return mp.cos(t)*one-1j*mp.sin(t)*(mp.sin(angle)*z+sign*mp.cos(angle)*x)
    def sequence(order,t):
        if order == 2:
            return query(1,t/4)*query(-1,t/2)*query(1,t/4)
        d=1/(2-mp.power(2,1/mp.mpf(order-1)))
        a=sequence(order-2,d*t)
        return a*sequence(order-2,(1-2*d)*t)*a
    for order in (2,4,6,8):
        def diff(t):
            target=mp.expm(-1j*t*mp.sin(angle)*z)
            return mp.norm(sequence(order,t)-target)
        vals=[diff(1/mp.mpf(j)) for j in (32,64,128)]
        rate=mp.log(vals[-2]/vals[-1],2)
        print('symmetric order',order,'errors',*[mp.nstr(y,5) for y in vals],
              'observed exponent',mp.nstr(rate,8))
        assert abs(rate-(order+1))<.05

    # Check implementation using ordinary rotations on the work bit
    # and binary controlled-NOT copies, including coherences of both roots.
    worst=0
    for width in (1,2,4,8):
        index=np.arange(2**width)
        signs=1-2*((index[:,None]>>np.arange(width))&1)
        for _ in range(10):
            angle,coef=rng.normal(size=2)
            basis_signs=rng.choice([-1,1],width)
            for sign in (-1,1):
                ryangle=sign*(np.pi/2-angle)
                R=np.cos(ryangle/2)*I-1j*np.sin(ryangle/2)*Y
                # Isometry on the two input codewords
                V=np.zeros((len(index),2),complex)
                V[[0,1]]=R.conj().T
                code=1
                def step(V,s):
                    mask=index.copy()
                    for i in range(s):
                        mask ^= ((index>>i)&1)<<(i+s)
                    return V[mask]
                while code<width:
                    V=step(V,code)
                    code*=2
                V*=np.exp(-1j*coef*signs@basis_signs)[:,None]
                while code>1:
                    code//=2
                    V=step(V,code)
                target=np.cos(coef*sum(basis_signs))*I-1j*np.sin(coef*sum(basis_signs))*(
                    np.sin(angle)*Z+sign*np.cos(angle)*X)
                worst=max(worst,np.max(abs(V[2:]),initial=0),np.max(abs(R@V[:2]-target)))
    assert worst<1e-12
    print('work-bit phases and exact release, max error %.4g'%worst)


def derivative_check():
    n=7
    rows=range(4)
    cols=range(4,n)
    zero=np.eye(2**n)[0].astype(complex)
    H=np.zeros((2**n,)*2,dtype=complex)
    transverse=np.zeros((len(rows),len(cols)))
    for k in (2,3,4):
        for supp in combinations(range(n),k):
            for labels in product(range(3),repeat=k):
                c=rng.normal()/n**((k-1)/2)
                # Only H|0> is needed. Accumulate the full first column.
                out=0
                phase=1
                axes=dict(zip(supp,labels))
                for i,a in axes.items():
                    if a!=2:
                        out |= 1 << (n-i-1)
                        if a==1:
                            phase*=1j
                H[out,0]+=phase*c
                flip=[i for i,a in axes.items() if a!=2]
                if len(flip)==2 and flip[0] in rows and flip[1] in cols:
                    i,j=flip
                    if axes[i]==axes[j]:
                        transverse[i,j-4] += c*(1 if axes[i]==0 else -1)
    W=-np.sign(transverse)
    K0=sum(W[i,j-4]*site(n,{i:Y,j:X}) for i in rows for j in cols)
    direct=-2*np.vdot(K0@zero,H@zero).imag
    predicted=-2*np.sum(abs(transverse))
    print('pair derivative %.7g, error %.4g'%(direct,abs(predicted-direct)))
    assert abs(predicted-direct)<1e-11
    r,m=4,3
    basis=kron(*(np.linalg.eigh(op)[1] for op in [Y]*4+[X]*3))
    strings=2*np.indices([2]*n).reshape(n,-1).T-1
    values=np.sqrt(r/m)*np.einsum('ij,ij->i',strings[:,r:],np.sin(strings[:,:r]@W/np.sqrt(r)))
    v=basis@(values*(basis.conj().T@zero))
    direct=-2*np.vdot(v,H@zero).imag
    linear=np.sqrt(r/m)*np.sin(1/np.sqrt(r))*np.cos(1/np.sqrt(r))**(r-1)
    expected=predicted*linear
    # Reconstruct the first column through odd Fourier orders.
    corr=np.zeros_like(zero)
    for d in (1,3):
        for picked in combinations(rows,d):
            for j in cols:
                coeff=(-1)**((d-1)//2)*np.sqrt(r/m)*np.sin(1/np.sqrt(r))**d
                coeff*=np.cos(1/np.sqrt(r))**(r-d)*np.prod(W[list(picked),j-4])
                index=sum(1<<(n-1-i) for i in picked+(j,))
                corr[index]+=1j**d*coeff
    correction=-2*np.vdot(corr-linear*(K0@zero),H@zero).imag
    assert np.linalg.norm(corr-v)<1e-12 and abs(direct-expected-correction)<1e-11
    print('sine derivative %.7g, linear %.7g, cubic %.7g, error %.4g'%(
        direct,expected,correction,abs(direct-expected-correction)))


def space_count():
    # Use padded worst-case cohorts. Sum over *ages* of all live groups
    # at one tick of the steady state. Startup and drain use fewer wires.
    reps=3*3**3
    for l in (10,20,50,100):
        n=2**l
        r=4*l//5
        h=(l+4)//5
        cohorts=(1<<r)+(n+(1<<h)-1)//(1<<h)
        steps=2*(cohorts-1).bit_length()+reps*(2*(r+1)+2*h+1)+1
        row_pool=steps*2*cohorts*r
        root_pool=steps*cohorts
        copy_pool=cohorts*reps*(2*sum(2**j for j in range(h+1))+2**h)
        assert copy_pool<=20*reps*n
        print('log2(m)',l,'per m wires, row copies %.6g, roots %.6g, active copy trees %.6g'%(
              row_pool/n,root_pool/n,copy_pool/n))


if __name__=='__main__':
    phase_checks()
    derivative_check()
    space_count()
