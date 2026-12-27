"""Small rational tests of both substitutions for a deleted interval."""
from windows import maps,Mat,Q,require,Outside
from positive import NotPositive
from flint import ctx

def polynomial(c,z):
    return sum(u*z**i for i,u in enumerate(c))

def covers(x,q):
    return abs(q-x.mid().fmpq())<=x.rad().fmpq()

def run():
    ctx.prec=160
    ctx.threads=1
    count=0
    for n in range(12):
        for a,b in [(Q(0),Q(5,2)),(Q(2,3),Q(11,10)),(Q(12,5),Q(3))]:
            left,right=maps(n,a,b)
            for c in [[Q((j-3)**3,j+1)for j in range(n+1)],[Q(j==n) for j in range(n+1)]]:
                L,H=left*Mat(n+1,1,c),right*Mat(n+1,1,c)
                for i in range(20):
                    y=Q(i*i,21)
                    t=Mat([[y**j for j in range(n+1)]])
                    require(covers((t*L)[0,0],(1+y)**n*polynomial(c,a*y/(1+y))))
                    require(covers((t*H)[0,0],polynomial(c,b+y)))
                    count+=2
                require(covers(L[n,0],polynomial(c,a)) and covers(H[0,0],polynomial(c,b)))
                count+=2
    print('Half-line checks including endpoints',count)
    # z^2 - 4z + 15/4 is negative at 2 but positive on [0,1] and [3,infinity).
    pair=('odd',0)
    p=Mat([[x,0,0]for x in (Q(15,4),-4,1)])
    good=Outside(1,pair,Q(1),Q(3))
    good.check([p],pair)
    for lo,hi in [(1,2),(2,3),(1,Q(5,2)),(Q(3,2),3)]:
        try:Outside(1,pair,Q(lo),Q(hi)).check([p],pair)
        except NotPositive:continue
        raise AssertionError((lo,hi))
    # For [0,2) the value at zero may have either sign. For (0,2)
    # it has to pass, including the left endpoint. The polynomial is z-1.
    q=Mat([[-1,0,0],[1,0,0]])
    Outside(1,pair,Q(0),Q(2),True).check([q],pair)
    try:Outside(1,pair,Q(0),Q(2)).check([q],pair)
    except NotPositive:pass
    else:raise AssertionError('endpoint wrongly removed')
    try:Outside(1,pair,Q(1),Q(2),True)
    except ValueError:pass
    else:raise AssertionError('nonzero regular origin')
    print('WINDOW TEST PASSED including six expected rejections')
if __name__=='__main__':run()
