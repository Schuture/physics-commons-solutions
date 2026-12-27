import numpy as np
for u in [.180,.190,.2,.21,.22,.225]:
 a=.259-u
 p=.30+a
 n=.30-a
 R=np.geomspace(1e-6,1e4,100000)
 b2=R*(p+R)*n/p
 def prev(R,t):return b2/(n+t+b2/(p+R))
 print('u',u)
 for name,r1,r2 in [
   ('TM',p+prev(R,.30),a+R),('TE',a+prev(prev(R,.15),0),a+.15+R),('TE weakened',a+prev(R,.15),a+.15+R)]:
    f=r1*r2/b2
    print(name,min(f),'at b',np.sqrt(b2[f.argmin()]))
