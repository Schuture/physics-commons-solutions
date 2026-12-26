from ex import *
for A,k in [(.29,.245),(.30,.255),(.31,.265),(.32,.275)]:
    for x in [0,.025,.1,.15,.2,.25,.3,.35,.4,.45,.48,.49,.5]:
        d,M=mat(x,A,k,L=80,h=.02,K=140)
        out=[A,k,x]
        for sig in [1,-1]:
            u=(k-.085 if sig==1 else A-k)
            t=.38 if sig>0 else 1.05
            v=np.sqrt(m(sig*d,A,u,t))
            f=v.copy()
            for _ in range(50):
                g=v*(M@(v*f))
                f=g/np.linalg.norm(g)+f/np.linalg.norm(f)
            g=v*(M@(v*f))
            out+=[round(float(g@f/(f@f)),3),round(float(d[f.argmax()]),2)]
        print(out,flush=True)
