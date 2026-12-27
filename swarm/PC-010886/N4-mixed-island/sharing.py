"""Share a radial recurrence and its moments between derivative orders.

For each spin, grow the common denominator in stages. For the q^p
coefficient the partial sums through N0 are multiplied by D_N1/D_N0
once per monomial. The new levels N0+1,...,N1 already have D_N1.
All operations in this module are on exact rationals or balls.
"""
from flint import fmpq as Q, fmpq_poly as P, arb_poly as AP, arb_mat as Mat
from radial import numerators, require
from basis import radius,powershift
from certify import Model
import copy


def cut(K,l):
    return max(1,K-2-l) if l else K-1


def stages(ell,base,sizes):
    ends=sorted(set(cut(K,ell) for L,K in sizes))
    factors,data=numerators(ell,base,ends[-1])
    plan=[]
    last=-1
    den=P([1])
    pole=P([-1,4])**2
    for N in ends:
        # For new levels turn D_n B_n into D_N B_n.
        delta=P([1])
        for n in range(N,last,-1):
            for row in data[n].values():
                for p,v in enumerate(row):
                    if v:row[p]=v*delta
                if ell==0:
                    require(not P([v[0] for v in row]) % pole,'free scalar residue')
            delta*=factors[n]
        den=den*delta
        if ell==0:require(den[0]==0 and den[1]>0,'free scalar denominator')
        these=[key for key in sizes if cut(key[1],ell)==N]
        plan.append((last+1,N,AP(delta),den,these))
        last=N
    return data,plan


def shared(ell,sizes):
    """Yield (L,K), (D_N, coefficient tables). Rows: z^i q^p in this order.
    Columns as in basis.moments. Restricted to spins needed by (L,K)."""
    base=ell+1 if ell else Q(1,2)
    require(sizes and all(ell<K-1 for L,K in sizes),'orders for spin',ell)
    data,plan=stages(ell,base,sizes)
    Lmax=max(L for L,K in sizes)
    energy=[AP([base+n,1]) for n in range(len(data))]
    R=radius()
    scale=[R**n for n in range(len(data))]
    cols={key:[[],[]] for key in sizes}
    for n,layer in enumerate(data):
        for j,row in layer.items():
            if n%2:require(not row[0],'identical at odd level',ell,n,j)
            if ell:require(not row[0][0],'spinning endpoint cancellation',ell,n,j)
            layer[j]=[(p,AP(t)) for p,t in enumerate(row) if t]
    for b in range(Lmax//2+1):
        # Sum over spin at each level first.
        levels=[]
        for n,layer in enumerate(data):
            v=[AP() for p in range(n+1)]
            for j,row in layer.items():
                w=(j*(j+1))**b
                if w:
                    for p,term in row:v[p]+=term*w
            levels.append([x*scale[n] for x in v])
        for a in range(Lmax-2*b+1):
            even=[]
            odd=[]
            for first,N,delta,den,group in plan:
                # Maintain the two level-parity sums at denominator D_N.
                even=[x*delta for x in even]+[AP() for i in range(first,N+1)]
                odd=[x*delta for x in odd]+[AP() for i in range(first,N+1)]
                for n in range(first,N+1):
                    acc=odd if n%2 else even
                    row=levels[n]
                    for p,term in enumerate(row):
                        acc[p]+=term
                        if a<Lmax-2*b:row[p]=term*energy[n]
                for L,K in group:
                    if a+2*b>L:continue
                    M=den.degree()+L
                    for sign in range(2):
                        v=[(x-y if sign else x+y) for x,y in zip(even,odd)]
                        require(max(x.degree() for x in v)<=M,'degree',ell,a,b)
                        cols[L,K][sign].append([x[i] for i in range(M+1) for x in v])
    # Serialize the largest tables last, after releasing the others.
    for first,N,delta,den,group in plan:
        for key in sorted(group):
            raw=cols.pop(key)
            out=[Mat(m).transpose() for m in raw]
            del raw
            yield key,(den,out)
            del out
    require(not cols,'incomplete moment output')

class SharedModel(Model):
    """Precompute the functional weights in the parent process."""
    def __init__(self,L,K,tasks):
        super().__init__(L,K,spins=[])
        self.rules={}
        for tag,row in tasks:
            alpha=row['alpha']
            self.rules[tuple(alpha)]=super().rule(alpha)

    def empty_copy(self):
        m=copy.copy(self)
        m.odd={}
        m.even={}
        return m

    def rule(self,alpha):
        return self.rules[tuple(alpha)]

    def add_spin(self,ell,prepared):
        den,tables=prepared
        N=cut(self.K,ell)
        M=den.degree()+self.L
        require(0<=ell<self.K-1 and ell not in self.odd,'duplicate spin')
        require(len(tables)==2 and all(v.ncols()==self.m and v.nrows()==(M+1)*(N+1)
                for v in tables),'moment dimensions')
        self.odd[ell]=(tuple(tables),N,M)
        if ell%2==0:
            # q^0. For nonzero spin cancel the denominator's zero at
            # the unitarity endpoint, already tested in shared().
            X=tables[0]
            self.even[ell]=Mat([[X[i*(N+1),j] for j in range(self.m)]
                                for i in range(int(ell>0),M+1)])
        if ell==0:
            self.sigma=self.odd[0]
            self.epsilon=self.even[0]
            self.den=den
            # Delay the shift x -> z + 5/2 until after contraction with
            # the functional for regular scalar primaries.
            self.scalar_shift=powershift(M,Q(5,2))
