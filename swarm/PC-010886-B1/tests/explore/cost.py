from math import *
def cost(a,b,h,c,detail=False):
 d=c-1.412
 U=min(1.3334+2.667*d/sqrt(a),1.086+7.2*d/sqrt(a))
 V=min(1.3334+2.667*d/sqrt(h),1.086+7.2*d/sqrt(h))
 p=1+h;m=1-h
 I=sum(w*(1/(3+2*i)+1/(1.5+2*i)) for i,w in enumerate([1,3,3,1]))
 If=2*(U**3*a**-1.5*I+1.4)
 Il=2.4*4.62*b*b
 Ip=48
 Wf=6.1*If
 Wl=6.1*Il
 Wp=6.1*Ip
 ef=6*V*(h*1.6)**-1.5
 el=12*V*(h*1.15)**-1.5
 E=ef**.25*(sqrt(1.08*Wf)+.12*sqrt(2.5*Wp))**.5+el**.25*(sqrt(1.08*Wl)+.12*sqrt(2.5*Wp))**.5
 gap=(c-(2+a*a*(c-1)+.095*sqrt(b)/(b-1)**2)**2/2+.8*(1+p**-1.5)-.8**2*(1+3.5*h**2+.12*h))/.8
 if detail: print(c,a,b,h,If,Il,ef,el,E,gap,(E/gap)**4)
 return log10((E/gap)**4) if gap>0 else 1e4
if __name__=='__main__':
 from scipy.optimize import minimize
 for c in [1.412,1.42,1.43,1.45,1.5,1.6,1.7,1.8,2]:
  r=minimize(lambda x:cost(*x,c),[.25,4,.06],bounds=[(.1,.4),(3.5,7),(.03,.1)])
  cost(*r.x,c,detail=True)
  cost(.23,4,.06,c,True)
