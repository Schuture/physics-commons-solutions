"""Checks of modular log vectors and the endpoint construction. Numerical only."""
from spin import *
from itertools import combinations

def fact(a,b):
    return np.kron(a,b)
def ev(p):
    a,b=np.linalg.eigh(p)
    assert a.min()>-2.e-11
    return np.maximum(0,a),b
def power(p,t=None):
    a,b=ev(p)
    good=a>1e-13
    q=np.log(a[good]) if t is None else a[good]**t
    return (b[:,good]*q)@b[:,good].conj().T
def apply(x,z,n,s):
    s=list(s)
    order=s+[i for i in range(n) if i not in s]
    a=z.reshape([2]*n).transpose(order).reshape(1<<len(s),-1)
    return (x@a).reshape([2]*n).transpose(np.argsort(order)).ravel()
def gradient(v,n,s):
    return -apply(power(reduce(v,n,s)),v,n,s)

def moment(v,n,A,B):
    C=A+B
    D=[i for i in range(n) if i not in C]
    p=reduce(v,n,C)
    q=fact(reduce(v,n,A),reduce(v,n,B))
    a,u=ev(p)
    b,z=ev(q)
    w=a[:,None]*abs(u.conj().T@z)**2
    good=(a[:,None]>1.e-12)&(b[None,:]>1.e-12)
    ell=np.log(np.maximum(a,1.e-250))[:,None]-np.log(np.maximum(b,1.e-250))[None,:]
    ell[~good]=0.
    vv=gradient(v,n,A)+gradient(v,n,B)-gradient(v,n,C)
    mi=ent(reduce(v,n,A))+ent(reduce(v,n,B))-ent(p)
    assert abs(np.sum(w*ell)-mi)<1.e-8
    assert abs(np.sum(w*ell**2)-np.linalg.norm(vv)**2)<1.e-8
    assert np.linalg.norm(gradient(v,n,C)-gradient(v,n,D))<1.e-8
    for t in [1.,1.5,2.5,4.,8.,16.]:
        x=np.linalg.eigvalsh(p-t*q)
        upper=2*np.maximum(x,0).sum()+2/t
        assert w[ell>2*np.log(t)].sum()<=upper+1.e-10
        assert w[ell<-np.log(t)].sum()<=1/t+1.e-10
    f4=np.sum(w*ell**4)
    assert np.sum(w*ell**2)<=10*(1+f4)*np.sqrt(mi)+1.e-9
    for y in [.3,.025,-.001]:
        g=v
        for sites,sign in [(A,-1),(B,-1),(D,1)]:
            g=apply(power(reduce(v,n,sites),1j*sign*y),g,n,sites)
        assert np.linalg.norm(g-v-1j*y*vv)<=y*y*np.sqrt(f4)/2+1.e-8
    return mi,np.linalg.norm(vv),f4

def main():
    rng=np.random.default_rng(96552)
    print("points rank kernel-dim")
    for m in [5,6,7,8]:
        edges=list(combinations(range(m),2)); rows=[]
        for a,b,c,d in combinations(range(m),4):
            x=np.zeros(len(edges))
            for p in [(a,b),(c,d)]: x[edges.index(p)]=1
            for p in [(b,c),(a,d)]: x[edges.index(p)]=-1
            rows.append(x)
        rank=np.linalg.matrix_rank(rows)
        print(m,rank,len(edges)-rank)
        assert rank==len(edges)-m
        if m==5:
            assert round(np.linalg.det(np.array(rows)[:,[0,1,2,4,5]])) in [1,-1]
    print("ring / state     I         gradient norm     fourth log moment")
    for n in [6,8,10]:
        b=n//3
        for random in [False,True]:
            psi=ground(n)[1]*marshall(n)
            if random:
                psi=randmat(rng,1<<n,1).ravel()
                psi/=np.linalg.norm(psi)
            a=list(range(b))
            c=list(range(b+1,b*2+1))
            vals=moment(psi,n,a,c)
            print(n,int(random)," ".join(f"{x:.9f}" for x in vals))
            j=b
            y=randmat(rng,4,4)
            y=y+y.conj().T
            y/=opnorm(y)
            yp=apply(y,psi,n,[j-1,j])
            def state(s):
                v=psi-1j*s*yp
                return v/np.linalg.norm(v)
            z=gradient(psi,n,a)
            r=2*np.vdot(-1j*yp,z).real
            h=1e-5
            slope=(ent(reduce(state(h),n,a))-ent(reduce(state(-h),n,a)))/(2*h)
            assert abs(slope-r)<1.e-7
            def gap(s):
                v=state(s)
                c=list(range(j))
                def st(l): return ent(reduce(v,n,range(l)))
                e=.25-np.log(2)
                from diamond import B
                q=sum(w*(np.vdot(v,apply(-B/2-np.eye(4)/4,v,n,[j+i,j+i+1])).real-e)
                      for i,w in enumerate([1,2,1]))
                return 2*st(j+2)-st(j)-st(j+4)+4*q
            assert 1.e-10+min(gap(t) for t in [-1.,-.1,0.,.1,1.])>=0
    print("PASS")
if __name__=="__main__": main()

