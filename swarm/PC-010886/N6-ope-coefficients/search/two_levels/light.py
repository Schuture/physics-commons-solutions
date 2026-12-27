"""Look for four short rows that tolerate low-lying additional odd scalars.

Numerical search only. The only mixed family used is the known odd scalar,
and the search is allowed to take just its leading term.
"""
from plain import *
from socp import prep,main_solver,soc,triples
from few import Few
from fullleg import fullleg

def active(A,P=None,verb=0,precondition=True,**kw):
    if P is None:return feas(A,None,verb,precondition)
    U,B,T=prep(A,P,1)
    n=A.shape[1]
    # Start with all low constraints, plus a subset of high states.
    J=np.unique(np.r_[0:min(130,len(A)),0:len(A):11])
    C=triples([b[::15] for b in B],'ends')
    added=set()
    for k in range(24):
        x,info=main_solver(U[J],soc(C),tol=1e-11,ratio=.44)
        if x is None:return None,(k,info)
        z=U@x
        w,j=eval_all(B,x)
        g=info[1]
        m=min(min(z),min(w))
        if m>g*.02:
            v=T@x
            return v/max(abs(v)),(k,g,m)
        a=np.argsort(z)[:n*3]
        J=np.unique(np.r_[J,a[z[a]<g*.7]])
        a=np.argsort(w)[:n*3]
        ii=a[w[a]<g*.7]
        rows=[]
        for i,p in zip(ii,matrix_at(B,j,ii)):
            key=(i,*(q[i] for q in j))
            if key not in added:
                rows.append(p)
                added.add(key)
        if rows:C=np.concatenate((C,rows))
    return None,(k,'stalled',m)
hunt.feas=active

def limit(j,ko,gap):
    m=max(j,int(ko)+1)
    m+=(m+j)%2
    return min(gap+j,j+1 if j else 3,.5+m)

@lru_cache(None)
def highs(L,even,H,Jo,d,ko):
    s=inspect.getsource(high)
    s=s.replace('if H>0: lo=max(H,j+.5)','if not even: lo=limit(j,ko,gap)\n        elif H>0: lo=max(H,j+.5)')
    g=vars(hunt).copy()
    g.update(gap=d,ko=ko,limit=limit)
    exec(s,g)
    return g['high'](L,even,H,Jo,dep=4,depth_inf=2)

class Short(Few):
    def state(self,box):
        x0,x1,y0,y1=box
        a,b=(x0+y0)/2,(x1+y1)/2
        s=self.s
        B=[]
        for i,(l,r) in enumerate([(x0,x1),(y0,y1),(a,b),(a,b)]):
            if self.full:
                Z=fullleg(self.L,l,r)[:,:,s.ip[i]]
            else:
                Z=bernleg(s,i,float(l),float(r))
            B.append(Z)
        H=self.H[0]
        V,j=highs(self.L,True,H,self.Jo,self.gap,self.K[1])
        if H:
            V=np.vstack([V]+[even_tab(self.L,self.K[0],ell,F(ell+1 if ell else 3),F(H),3)
                             for ell in range(0,H-1,2)])
        if self.single:return (V@B[0]).reshape(-1,self.n),None
        p=[]
        for i in (0,2,1):
            t=np.zeros((len(V),len(B[i]),self.n))
            t[:,:,s.v[i]]=np.transpose(V@B[i],(1,0,2))
            p.append(t)
        V,j=highs(self.L,False,0,self.Jo,self.gap,self.K[1])
        a=np.zeros((len(B[2]),len(V),self.n))
        a[:,:,s.v[2]]=(V@B[2])*np.where(parity(s.L[2]),1.,-1.)
        a[:,:,s.v[3]]=(V@B[3])*np.where(j%2,-1.,1.)[None,:,None]
        return a.reshape(-1,self.n),p

def run(name,L=9,he=0,ke=2,ko=2,frame=0,bounds=(.963,1.197,.1,3.),gap=.5,modes=('elo','eup'),Jo=12,full=False,grid=2):
    Jo=max(Jo,he)
    box=asbox(frames[frame]) if isinstance(frame,int) else asbox(frame)
    certs={}
    t=time.monotonic()
    print('Trying',name,L,he,ke,ko,gap,frame,bounds,flush=True)
    for mode in modes:
        a=Short(L=L,K=(ke,ko),H=(he,0),Jo=Jo,single=mode[0]=='s',tensor=ke if he else 0)
        a.gap=gap
        a.full=full
        C=a.generate(box,mode,bounds,pre=True,grid=grid,verb=1)
        if C:certs[mode]=C
        print(name,mode,'OK' if C else 'failed',round(time.monotonic()-t,2),flush=True)
    data=dict(box=list(map(str,box)),limits=list(map(str,bounds)),order=L,cuts=[ke,ko],J=Jo,H=[he,0],gap=str(gap),rows=certs)
    Path(name+'.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
if __name__=='__main__':
    for command in sys.argv[1:]:run(*ast.literal_eval(command))
