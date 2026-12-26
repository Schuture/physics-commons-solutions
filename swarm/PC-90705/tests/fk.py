"""Checks of torus loop counts by enumeration, cuts and thermal row estimates."""
from spin import *
from itertools import product
from functools import lru_cache

def components(vertices,edges):
    p=dict(zip(vertices,vertices))
    def root(a):
        while a!=p[a]:
            p[a]=p[p[a]]
            a=p[a]
        return a
    for a,b in edges:
        p[root(a)]=root(b)
    return len({root(a) for a in vertices})

def torus(n,m):
    # Square-lattice ice vertices. Primal sites are black faces with integer
    # lower-left corners. Primal edges are the diagonals through ice vertices.
    vertices=list(product(range(n),range(m)))
    primal=[(i,j) for i,j in vertices if (i+j)%2==0]
    medial=list(product(range(2*n),range(2*m)))
    medial=[z for z in medial if sum(z)%2]
    edge=[]
    pair=[]
    for i,j in vertices:
        # order of faces NE, NW, SW, SE, directions E, N, W, S
        corners=[((i+x)%n,(j+y)%m) for x,y in [(0,0),(-1,0),(-1,-1),(0,-1)]]
        signs=[k for k,c in enumerate(corners) if c in primal]
        edge.append(tuple(corners[k] for k in signs))
        half=[((2*i+x)%(2*n),(2*j+y)%(2*m)) for x,y in [(1,0),(0,1),(-1,0),(0,-1)]]
        pair.append([[ (half[k],half[(k+1)%4]) for k,c in enumerate(corners)
                       if ((c in primal) != flag)] for flag in [False,True]])
    fk=six=0
    genus_counts=[0,0]
    for choices in product([0,1],repeat=len(edge)):
        k=components(primal,[a for a,i in zip(edge,choices) if i])
        l=components(medial,[e for t,i in zip(pair,choices) for e in t[i]])
        q=sum(choices)+2*k
        genus_twice=q-l-len(primal)
        assert genus_twice in (0,2)
        genus_counts[genus_twice//2]+=1
        fk+=2**q
        six+=2**l
    row=(2**n*T(n)).astype('int64')
    assert np.linalg.matrix_power(row,m).trace()==six
    assert (fk>>len(primal))/4<=six<=fk>>len(primal)
    print("4x4 enumeration, genus 0/1 counts, loop Z, rescaled FK Z")
    print(genus_counts,six,fk>>len(primal))

# Independent FK check of cuts using a 4-state Potts expansion, primal width n=6.
# A horizontal zigzag in the dual deletes all edges between two rows.
def potts(n):
    basis=np.array(list(product(range(4),repeat=n//2)))
    M=np.ones((len(basis),len(basis)))
    for j in range(n//2):
        for j2 in (j-1,j):
            M*=1+2*(basis[:,j][:,None]==basis[:,j2])
    return M

def cuts(n):
    M=potts(n)
    @lru_cache(None)
    def K(w):
        # FK partition sum of w rows with the two outer inter-row bonds deleted
        out=np.ones(len(M))
        for i in range(w-1):
            out=(M if i%2==0 else M.T)@out
        return out.sum()
    print("fixed zigzag cut ratio tests, width",n)
    for m in [12,24,36]:
        T0=np.linalg.matrix_power(M@M.T,m//2).trace()
        T1=np.linalg.matrix_power(M@M.T,m).trace()
        assert T0**2>=T1*(1-1e-10)
        u,U=2,3
        v,V=m-4,m-2
        # on the strip 0..m sandwiched between closed dual cuts
        ratio=K(v-u)*K(V-U)/(K(v-U)*K(V-u))
        def weight(c):
            x=[0]+sorted(c)+[m]
            a=1
            for i,j in zip(x,x[1:]):
                a*=K(j-i)
            return a
        def rho(i,j):
            return weight([i,j])*K(m)/(weight([i])*weight([j]))
        rho_ratio=rho(u,v)*rho(U,V)/(rho(U,v)*rho(u,V))
        assert abs(ratio-rho_ratio)<1e-12
        assert rho(u,v)>=1-1e-12
        mid=m//2
        assert rho(u,v)<=rho(u,mid)+1e-12
        assert abs(weight([u,v,mid])/weight([v,mid])-weight([u,mid])/weight([mid]))<1e-12
        print(f"  M={m:2}   Z(M)^2/Z(2M)={T0**2/T1:.8f}  ratio={ratio:.10f}  rho={rho(u,v):.10f}")

def comparison(n,m):
    def norm(r):
        t=T(r)
        w=np.linalg.eigvalsh(t)
        return t/w[-1],np.log(w[-1])
    un,fn=norm(n); um,fm=norm(m); _,fl=norm(2*n-m)
    d=fm+fl-2*fn
    v=ground(n)[1]*marshall(n)
    for s in [1,2,4]:
        R=np.linalg.matrix_power(um,2*s)
        rng=np.random.default_rng(57003)
        vals=[]
        for _ in range(16):
            a=randmat(rng,1<<(m//2),3)
            a=a@a.conj().T
            a/=opnorm(a)
            q=v@(np.kron(a,np.eye(1<<(n-m//2)))@v)
            z=np.trace(R@np.kron(a,np.eye(1<<(m//2))))
            vals.append(q.real**2/np.exp(2*s*d)/z.real)
        assert max(vals)<1+1e-10
        print(f"  N={n} m={m} s={s}    max thermal comparison ratio={max(vals):.8f}")

if __name__=='__main__':
    torus(4,4)
    for n in [4,6]:
        cuts(n)
    comparison(6,4)
    comparison(8,6)
    print("PASS")
