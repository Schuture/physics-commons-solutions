from targets import on_interval
from random import Random
from fractions import Fraction as F
from radial import require

def test():
    rng=Random(110493)
    ok=0
    count=10000
    for k in range(count):
        a,b=sorted(rng.sample(range(1,11),2)); c,d=sorted(rng.sample(range(1,11),2))
        i=rng.randrange(-1000,1000)
        x,y,z=[rng.randrange(-100,100) for _ in range(3)]
        q=lambda t,u:i+t*t*x+t*u*y+u*u*z
        pred=all(on_interval(z,t*y,i+t*t*x,c,d) for t in (a,b)) and all(on_interval(x,u*y,i+u*u*z,a,b) for u in (c,d))
        samples=[q(t,u) for t in [a,b] for u in [c,d]]
        for t in (a,b):
            if z:
                u=-F(t*y,2*z)
                if c<=u<=d:samples.append(q(t,u))
        for u in (c,d):
            if x:
                t=-F(u*y,2*x)
                if a<=t<=b:samples.append(q(t,u))
        require(pred==(min(samples)>0),'box vs all stationary edge points')
        for _ in range(9):
            t,u=F(rng.randrange(a*10,b*10+1),10),F(rng.randrange(c*10,d*10+1),10)
            require(q(t,u)>=min(samples),'interior test')
        ok+=pred
    print('PASS low polynomial boxes',count,'positive',ok)
if __name__=='__main__':test()
