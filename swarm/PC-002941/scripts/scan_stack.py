from multipole import *
for d in [2,3]:
 for pol in ['E','scalar']:
    for lam in [7.,40.,100.]:
        print(d,pol,lam)
        rates=[]
        for k in np.linspace(.25,3.,23):
            try:
                rows,P=row(d,.226,k,lam,4,7,2,pol)
                tab,det=windows(rows,P,1)
            except ValueError:continue
            avg=tab.mean(axis=0)
            if abs(avg[0,0])>.96 or avg[0,1]*avg[1,0]>0:continue
            mu=np.sqrt(-avg[1,0]/avg[0,1])
            beta=.5*(tab[:,0,0]-tab[:,1,1]-1j*(mu*tab[:,0,1]+tab[:,1,0]/mu))
            rates.append((np.mean(abs(beta)**2)/2,k,mu,avg[0,0],min(det),max(det)))
        for val in sorted(rates,reverse=True)[:4]:print(' %.4g %.3f mu %.4g D %.3f det %.4g .. %.4g'%val)
