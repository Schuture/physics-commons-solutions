import numpy as np
K=401
j,i=np.triu_indices(2*K+1,1)
j-=K;i-=K
ok=(i-j)%2==1
i=i[ok];j=j[ok]
w=2/np.pi/(i-j)
bad=(i*j!=0)
for t in [0,.1,.2,.3,.4,.5]:
    for d in [-.6,0,.6]:
        p=.4-d+2*(t-i)*(t-j)
        ratio=(w/abs(p))[bad].sum()
        square=(w*w/abs(p))[bad].sum()
        sign=(w*w/p)[bad].sum()
        print('t,d',t,d, np.round([ratio,square,sign],4))
