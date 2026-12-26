from major import *
for A,k in [(.26,.225),(.275,.23),(.29,.24),(.3,.25),(.32,.26)]:
  for x in [0.,.45,.48,.49,.5,.51,.52]:
    d,M=mat(x,A,k,L=100,h=.02,K=150)
    v1,v2=edges(A,x)
    out=[A,k,x]
    for sgn in [1,-1]:
        u=k+x*x-v1 if sgn==1 else v2-k-x*x
        par=(.35 if x<.05 else .5)
        if u<=0: out.append(1000); continue
        v=np.sqrt(m(sgn*d,A,u,par))
        f=v.copy()
        for _ in range(60):
            g=v*(M@(v*f))
            f=g/np.linalg.norm(g)+f/np.linalg.norm(f)
        g=v*(M@(v*f))
        out += [round(float(g@f/(f@f)),3),round(float(d[np.argmax(f)]),2)]
    print(out,flush=True)
