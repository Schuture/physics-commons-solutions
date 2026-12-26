from ex import *
A=.29; k=.25
x=.5;s=1; t=.35; u=.166
U,M=matf(x,500)
D=U+.18;Dt=U-.18
v=m(s*D,A,u,t); vt=m(s*Dt,A,u,t)
f=v.copy()
for _ in range(30):
    g=vt*(M@f)*A
    f=v*(M@g)*A
    f/=f.max()
g=vt*(M@f)*A
print('D,F,F*D,G,G*D,m')
for i in np.where((D>=-4)&(D<120))[0]:
    print('%6.2f'%D[i], *[f'{a:.5f}' for a in (f[i],(D[i])*f[i],g[i],Dt[i]*g[i],v[i])])
print([(d,(f*D)[(D>=d)&(D<d*2)].max(),(f*D)[(D>=d)&(D<d*2)].mean()) for d in (2,4,8,16,32,64,128)])
