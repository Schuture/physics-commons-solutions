"""Mixed coefficient trial using only individual odd states above a few low levels."""
from hunt import *
from stronger import even_tab
from explore import frames
from pathlib import Path
import inspect,hunt,json,sys,ast,time

class Plain(Problem):
    def state(self,box):
        A,P=super().state(box)
        s=self.s
        x0,x1,y0,y1=map(float,box)
        h0,h1=(x0+y0)/2,(x1+y1)/2
        B=[bernleg(s,i,a,b) for i,(a,b) in enumerate([(x0,x1),(y0,y1),(h0,h1),(h0,h1)])]
        V=[]
        for ell in range(0,self.H[0]-1,2):
            a=ell+1 if ell else 3
            V.append(even_tab(self.L,self.K[0],ell,F(a),F(self.H[0]),4))
        V=np.vstack(V)
        if self.single:return np.vstack([A,(V@B[0]).reshape(-1,self.n)]),None
        for k,i in enumerate((0,2,1)):
            t=np.zeros((len(V),2,self.n))
            t[:,:,s.v[i]]=np.transpose(V@B[i],(1,0,2))
            P[k]=np.concatenate((t,P[k]))
        return A,P

def main(name,L,he,ke,ko,frame,bounds,modes=('slo','sup','elo','eup'),grid=1,pre=True,Jo=12):
    Jo=max(he,Jo)
    # The first omitted sigma level is ko+1. At higher spin use unitarity
    # for states without the extra half-unit from spinning primaries.
    box=asbox(frames[frame]) if isinstance(frame,int) else asbox(frame)
    s=inspect.getsource(high)
    s=s.replace('elif j==0: lo=3',f'elif not even: lo=max({ko}+1.5,j+.5) if j>={ko}+1 else (min(3,{ko}+1.5) if j==0 else j+1)\n        elif j==0: lo=3')
    g=vars(hunt).copy()
    exec(s,g)
    hunt.high=g['high']
    certs={}
    t=time.monotonic()
    for mode in modes:
        a=Plain(L=L,K=(ke,ko),H=(he,0),Jo=Jo,single=mode[0]=='s')
        C=a.generate(box,mode,bounds,pre=pre,grid=grid,verb=1)
        if C:certs[mode]=C
        print(name,L,he,ke,ko,frame,mode,'OK' if C else 'failed',round(time.monotonic()-t,2),flush=True)
    data=dict(box=list(map(str,box)),limits=list(map(str,bounds)),order=L,cuts=[ke,ko],J=Jo,H=[he,0],rows=certs)
    Path(name+'.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
if __name__=='__main__':
    for command in sys.argv[1:]:main(*ast.literal_eval(command))
