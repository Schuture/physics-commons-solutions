from compact import packed,reduced_jets,down
from radial import mul,require,transpose
from random import Random
from positive import lows,highs,UNIT,SQ
def test():
    rr=Random(5308)
    for i in range(450):
        n,m,k=[rr.randrange(1,30) for _ in range(3)]
        def mat(n,m,b):
            return [[rr.randrange(-b,b+1) for j in range(m)] for j in range(n)]
        a=1<<rr.randrange(0,450);b=1<<rr.randrange(0,650)
        A=mat(n,m,0 if i%20==0 else a)
        B=mat(m,k,0 if i%25==0 else b)
        C=mat(m,k,b)
        require(packed(A,B)==mul(A,B),'pack')
        D=rr.randrange(5,200) if i%5 else 202
        R=list(map(abs,mat(1,m,a>>rr.randrange(0,45))[0]))
        V=reduced_jets([B,C],digits=D)
        E=down((A,[R]),V,digits=D)
        for p,row in zip(A,E):
            for z,u,v in zip(row,zip(*B),zip(*C)):
                lo=sum(min(lows((x+r)*b,(x+r)*c),lows((x-r)*b,(x-r)*c)) for x,r,b,c in zip(p,R,u,v))
                require(z<=lo,'lower')
    print('pack and intervals passed')
if __name__=='__main__':test()
