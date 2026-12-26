import numpy as np
from math import pi
for r in [.6666667,.68,.7,.75,.8]:
 t=np.cos(pi*(np.arange(200)+.5)/200)
 d=r/2
 def m(j,x):
    y=j+d*t
    return (d*d*(1-t*t)/(np.abs(y-x)*np.sqrt(y*y-d*d))).mean()
 print(r,[[x,m(1,x),m(-1,x),sum(m(j,x)+m(-j,x) for j in range(1,500))] for x in (0,d)])
