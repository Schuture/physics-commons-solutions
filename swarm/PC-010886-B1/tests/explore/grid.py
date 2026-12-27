import math
from itertools import product
def metrics(a,b,h,c=2,debug=False):
  cmin=math.sqrt(2)-.0002
  alpha=.25
  q=2.2
  K=4*.5**alpha
  P=(1-h)**(-1-q)*(1+(a/(1-h))**2)
  Q=1+((1+h)/b)**2
  e0=(math.sqrt(2-2*h)-math.sqrt(2*h+.00000001)-.00001)/(1+h)**2
  eco=(1-h**alpha-h/cmin)/(1+h)**2
  gap=1-((P+Q)**2/2-eco)/e0
  Jf=6*((16*(K**3*a**(3*(alpha-1))*(1/3+1/(3-3*alpha))+1))**(1/3)+(64/3)**(1/3)/cmin)**3
  Jg=6*((24*b*b)**(1/3)+(64/3)**(1/3)/cmin)**3
  esc=12*K*h**(alpha-2)
  Ef=2/cmin*(esc*(P+1)*Jf)**.25
  Eg=2/cmin*(esc*(Q+1)*Jg)**.25
  D=((Ef+Eg)/2/max(.000000001,gap))**4
  if debug: print('a,b,h =',a,b,h,'P',P,'Q',Q,'e0',e0,'eco',eco,'gap',gap,'Jf Jg',Jf,Jg,'esc',esc,'Ef Eg',Ef,Eg,'D',D,'log10 D',math.log10(D))
  return D
if __name__=='__main__':
 s=min((metrics(1/i,j,k/1e5),i,j,k) for i,j,k in product(range(4,16),range(5,31),range(1,600)))
 _,i,j,k=s
 metrics(1/i,j,k/1e5,debug=True)
 for a,b,h in [(1/8,8,.001),(1/7,13,.001),(1/8,12,.002),(1/6,12,.002),(1/6,10,.003)]: metrics(a,b,h,debug=True)
