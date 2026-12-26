from ex import *
A=.29;k=.25;x=.5
# s=+ core periodic y=.18, yt=-.18
for L in [50,100,200,500,1000,2000,5000,10000]:
    U,M=matf(x,L)
    d0=np.array([.0,.17,.2,.27])
    D=U[:,None]+d0; Dt=U[:,None]-d0
    a=m(D,A,.166,.36); b=m(Dt,A,.166,.36)
    for C in (0,.35,.50,.75,1.0,1.2):
        t=C*(.05*np.log(L)+.53)/np.sqrt(L)
        f=a.copy(); g=b.copy()
        for _ in range(32):
            ft,gt=a*(A*(M@g)+t*np.max(g,axis=0)),b*(A*(M@f)+t*np.max(f,axis=0))
            sc=np.max(ft,axis=0)/np.max(f,axis=0)
            lam=np.sqrt(sc*(np.max(gt,axis=0)/np.max(g,axis=0)))
            f=f/np.max(f,axis=0)+ft/np.max(ft,axis=0)
            g=g/np.max(g,axis=0)+gt/np.max(gt,axis=0)
        print(f"{L} {C} {np.round(lam,4)} tailmax={np.max(U[U>L*.75,None]*f[U>L*.75,:]/2):.3f}",flush=True)

