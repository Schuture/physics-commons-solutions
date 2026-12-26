"""Twisted transfer matrices and a row increment bound. Numerical only."""
import numpy as np
from spin import T, H, bits, marshall, ground, opnorm

def twist(n,z,a):
    # auxiliary row index e_j points to the left when its value is one
    L = np.array([[1-z,0,0,0],[0,z,1,0],[0,1,z,0],[0,0,0,1-z]])
    L = L.reshape(2,2,2,2).transpose(0,2,1,3)
    M = np.eye(2).reshape(2,2,1,1)
    for i in range(n):
        B = L * np.exp(1j*a[i]*np.array([-.5,.5]))[:,None,None,None]
        M = np.einsum('abij,bckl->acikjl',M,B,optimize=True).reshape(2,2,2**(i+1),2**(i+1))
    return M[0,0]+M[1,1]

def d_twist(n,a):
    # T_a(0)^* T_a'(0) from the spin-flip formula
    x = np.arange(2**n)
    b = bits(n)
    B = np.zeros((2**n,2**n),dtype=complex)
    for i in range(n):
        j=(i+1)%n
        y = x[ b[:,i]!=b[:,j] ]
        B[x,x] -= (b[:,i]==b[:,j])
        B[y^((1<<(n-i-1))+(1<<(n-j-1))),y] += np.exp(1j*a[j]*(b[y,j]-b[y,i]))
    return B

def bound(a, gap):
    return np.sum((a-np.roll(a,1))**2)/(4*gap)+(2/np.pi)*np.sum(a*a)

def main():
    rng = np.random.default_rng(73816)
    print("Twist contraction, crossing, generator, boundary Schwarz, discrete time")
    print(" N | max norm ratio | max derivative error | max Julia ratio | max row ratio | max moment ratio")
    for n in [4,6,8]:
        b=bits(n)-.5
        en,v=ground(n)
        v*=marshall(n)
        gap=np.linalg.eigvalsh(H(n).toarray())[1]-en
        assert gap>0
        t=T(n)
        lam=v@t@v
        trans=T(n,0.)
        x=np.arange(n)/n
        cases=[np.ones(n)/n, (2.3*np.sin(2*np.pi*x)-.3)/n, (2*np.cos(4*np.pi*x)+.7*np.cos(2*np.pi*x))/n]
        for mag in [.13,.4,2,4]:
            cases.append(mag*rng.standard_normal(n))
        ratios=[]
        errs=[]
        julia=[]
        rows=[]
        moments=[]
        for a in cases:
            phase=np.exp(1j*b@a)
            R=trans*phase
            assert np.allclose(R,twist(n,0.,a))
            tw=np.zeros(n)
            tw[0]=np.sum(a)
            signs=np.exp(-1j*b@np.cumsum(a-tw))
            for z in [0.4+1.3j,0+2.9j,1-.8j,.5,-2j,.23+.07j]:
                A=twist(n,z,a)
                assert np.allclose(A,signs[:,None]*twist(n,z,tw)*signs.conj()[None,:])
                assert np.allclose(A.conj().T,twist(n,1-np.conj(z),a))
                ratios.append(opnorm(A)/abs(v@T(n,z)@v))
            h=2e-6
            diff=R.conj().T @ ((twist(n,h,a)-twist(n,-h,a))/(2*h))
            B=d_twist(n,a)
            errs.append(np.max(np.abs(diff-B)))
            expected=np.real(v@(d_twist(n,np.zeros(n))-B)@v)
            assert -1e-10<=expected<=.5*a@a+1e-10
            A=twist(n,.5,a)/lam
            f=np.vdot(R@v,A@v)
            julia.append(abs(1-f)**2/(expected/np.pi*(1-abs(f)**2)))
            # cf. the ground state double commutator estimate
            var=np.linalg.norm((b@a)*v)**2
            assert var<=np.sum((a-np.roll(a,1))**2)/(4*gap)+1e-10
            for k in [1,2,3,4,7,12]:
                val=1-np.real(v@np.linalg.matrix_power(A,k)@v)
                rows.append(val/(k*bound(a,gap)))
                u=0.001/np.linalg.norm(a)
                c=twist(n,.5,u*a)/lam
                moment=2*(1-np.real(v@np.linalg.matrix_power(c,k)@v))/u**2
                moments.append(moment/(2*k*bound(a,gap)))
        print(f"{n:2d} | {max(ratios):14.10f} | {max(errs):20.3g} | {max(julia):15.9f} | {max(rows):13.9f} | {max(moments):16.9f}")
        assert max(ratios)<1+1e-10 and max(errs)<1e-8 and max(julia+rows+moments)<1+1e-6
    print("PASS")
if __name__ == '__main__':
    main()
