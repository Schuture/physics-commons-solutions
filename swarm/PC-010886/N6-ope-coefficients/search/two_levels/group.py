"""Try retaining two descendants of all primary blocks below modest energy cuts."""
from hunt import *
from explore import frames
from pathlib import Path
import json, sys, ast

class Grouped(Problem):
    def state(self,box):
        A,P=super().state(box)
        s=self.s
        x0,x1,y0,y1=map(float,box)
        h0,h1=(x0+y0)/2,(x1+y1)/2
        B=[bernleg(s,i,a,b) for i,(a,b) in enumerate([(x0,x1),(y0,y1),(h0,h1),(h0,h1)])]
        V=[]
        for ell in range(0,int(self.H[0]),2):
            a=ell+1 if ell else 3
            if a>=self.H[0]:continue
            V.append(block(np.linspace(a,self.H[0],25),ell,self.L,self.K[0]))
        V=np.vstack(V)
        if self.single:return np.vstack([A,(V@B[0]).reshape(-1,self.n)]),None
        for k,i in enumerate((0,2,1)):
            t=np.zeros((len(V),2,self.n))
            t[:,:,s.v[i]]=np.transpose(V@B[i],(1,0,2))
            P[k]=np.concatenate((t,P[k]))
        M=[A]
        for ell in range(int(self.H[1])):
            a=(3 if ell==0 else ell+1)
            if a>=self.H[1]:continue
            D=np.linspace(a,self.H[1],25)
            if ell:D[0]+=1e-7
            for d in [y0-x1,y1-x0]:
                V,Q=block(D,ell,self.L,self.K[1],d,True)
                v=np.zeros((2,len(V),self.n))
                v[:,:,s.v[2]]=(V@B[2])*np.where(parity(s.L[2]),1.,-1.)
                v[:,:,s.v[3]]=Q@B[3]
                M.append(v.reshape(-1,self.n))
        return np.vstack(M),P

def main(name,L,Jo,frame,bounds,modes,grid=1,pre=False,he=5,ho=3.5,k=2):
    box=asbox(frames[frame])
    certs={}
    t=time.monotonic()
    for mode in modes:
        s=Grouped(L=L,K=(k,k),Jo=Jo,H=(he,ho),ward=True,single=mode[0]=='s')
        C=s.generate(box,mode,bounds,pre=pre,grid=grid,verb=1)
        if C:certs[mode]=C
        print(name,L,Jo,frame,mode,'OK' if C else 'failed',round(time.monotonic()-t,2),flush=True)
    q=dict(box=list(map(str,box)),limits=list(map(str,bounds)),order=L,cuts=[k,k],J=Jo,H=[he,ho],rows=certs)
    Path(name+'.json').write_text(json.dumps(q,separators=(',',':'))+'\n')

if __name__=='__main__':
    for command in sys.argv[1:]:
        main(*ast.literal_eval(command))
