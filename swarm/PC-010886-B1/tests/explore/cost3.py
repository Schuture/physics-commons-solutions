from math import *
def cost(a,b,h,c,detail=False):
 d=c-1.41
 U=1.1+1.34*d/sqrt(a)
 V=1.1+1.34*d/sqrt(1.15*h)
 Vf=1.1+1.34*d/sqrt(1.6*h)
 p=1+h;m=1-h
 kap=min(1,.42+d/sqrt(a)*1.001)
 I=sum(w*kap**j*(1/(3+2*j)+1/(1.5+2*j)+a*a*(1/(5+2*j)+(1/sqrt(a)*2-2 if j==0 else 1/(2*j-.5)))) for j,w in enumerate((1,3,3,1)))
 If=I*a**-1.5*U**3 +3
 Il=4.16*b*b+10
 Ip=20
 Wf=6.1*If
 Wl=6.1*Il
 Wp=6.1*Ip
 ef=6*Vf*(h*1.6)**-1.5
 el=12*V*(h*1.15)**-1.5
 E=ef**.25*(sqrt(1.06*Wf)+.11*sqrt(2.5*Wp))**.5+el**.25*(sqrt(1.06*Wl)+.11*sqrt(2.5*Wp))**.5
 gap=(c-(2+a*a*(c-1)+.099*sqrt(b)/(b-1)**2)**2/2+.8*(1+p**-1.5*(1+a*a/(8*p*p)))-.8**2*(1+2.36*h**2))/.8
 if detail: print(c,a,b,h,If,Il,ef,el,E,gap,(E/gap)**4)
 return log10((E/gap)**4) if gap>0 else 1e4
if __name__=='__main__':
 from scipy.optimize import minimize
 for c in [1.41,1.43,1.5,1.6,1.8,2]:
  r=minimize(lambda x:cost(*x,c),[.2,4.5,.07],bounds=[(.1,.4),(3.5,7),(.03,.1)])
  cost(*r.x,c,detail=True)
  cost(.16,5,.07,c,True)
