"""Replay the top-line example and enumerate the online local step."""
from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
if not __debug__:
    raise RuntimeError("Assertions are required")
package=Path(__file__).resolve().parents[1]/'numerical'
DATA=package/'data'
sys.path.insert(0,str(package/'code'))
from rect import frames,harmonics

def analytic():
    # S contains all the active inputs in the identity interferometer.
    R=np.eye(6,dtype=complex)[:,:3]
    for x,cs in [([1.,0.,0.],F(0)),([1.,2.,3.],F(6,13))]:
        a=np.array(x,dtype=complex)/np.linalg.norm(x)
        parts=frames(R,np.arange(3),a,np.zeros(6))
        assert parts[2].shape[1]==1
        v=harmonics(np.arange(3),parts,4,4)[-1,-1]
        pred=F(9,32)+F(5,8)*cs**6
        print('analytic tie at n=8, direction',x,'D4 gives',v,'expected',pred,float(pred))
        assert abs(v-float(pred))<1.e-12

def check_steps():
    # A uniform discrete grid of midpoints for integer weights exactly
    # enumerates each successive finite interval in the ideal online kernel.
    from chain import step,Local
    class Stream:
        def integers(self,n):
            assert n==2*m
            return i
        def random(self):
            return (j+.5)/size
    rng=Stream()
    count=rows=0
    for m in range(1,6):
        for weights in [np.arange(1,1+(1<<m))%4,np.eye(1,1<<m,dtype=int)[0]]:
            T=np.zeros((1<<m,1<<m))
            for state in range(1<<m):
                for i in range(2*m):
                    t=state^(1<<i) if i<m else state
                    size=max(1,m*weights[t]+sum(weights[t^(1<<b)] for b in range(m)))
                    for j in range(size):
                        actual=step(m,state,lambda u:int(weights[u]),rng)
                        T[state,actual]+=1/(2*m*size)
                        count+=1
                rows+=1
            alg=Local(weights)
            E=np.eye(1<<m)
            assert abs(T-np.array([alg.apply(e) for e in E])).max()<1e-14
    assert (rows,count)==(124,7472)
    print('online versus propagated kernel',rows,'rows',count,'calls')
if __name__=='__main__':
    analytic()
    check_steps()
