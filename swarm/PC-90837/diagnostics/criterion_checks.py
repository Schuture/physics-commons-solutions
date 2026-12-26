"""Scalar margins in the one-length criterion. For huge powers use logarithms."""
import math
for n,v in [(10**12,1),(10**12,10**12),(10**20,4),(10**40,400),(10**45,10**10)]:
    x=math.log(n);y=math.log(v)
    loga=math.log(4000)-6*x
    err20=math.log(4000)+2*x+20*loga
    first=math.log(4000)+2*x+loga
    assert err20<=-100*x and first<=-3*x
    total=sum((k+1)*2.**(k-1)*math.exp(math.log(1000)+2*x+(k-1)*loga) for k in range(2,21))
    assert total*math.sqrt(n)<1
    lr=math.log(10**3)+3*x-n/120
    gT=10**15*x/240000
    assert max(lr,math.log(10**3)+3*x-gT/2)<-151*x
    assert -95*x/4+11*x+math.log(7)<-12*x
    print("n B",n,v,"powers log_n(remainder, first correction, exp suppression)",err20/x,first/x,-gT/(2*x),"per-site bound",total)
    if n>=10**20 and 10**15*v*x/n<=2:
        gap=10**15*v*x/n
        time=n**2
        assert n*y/2-time*gap/2<=-200*x
        print("  threshold",gap,"log_n thermal tail upper",(n*y/2-time*gap/2)/x)
