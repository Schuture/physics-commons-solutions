#!/usr/bin/env python3
"""Rational identities and selected source-level expression checks.

This reads the actual right hand sides of assignments, not compiler output.
It evaluates only a small grammar of scalar arithmetic. No source is executed.
All arithmetical identities in the mathematical part are exact. This is an
additional comparison, not a formalization of C++ control flow or enclosures.
"""
from pathlib import Path
from collections import Counter
import argparse
import ast
import hashlib
import re
import sympy as s

checks = Counter()
def same(tag, a, b=0):
    if s.cancel(a-b) != 0:
        raise ArithmeticError((tag, a, b))
    checks[tag]+=1

def mathematics():
    a,q,v,y,c,h,t,e,z,u,P,w,x,alpha=s.symbols("a q v y c h t e z u P w x alpha")
    E,I,T,r,b,j,N,D,Yc=s.symbols("E I T r b j N D Yc")
    K,H,M,M2,chi=s.symbols("K H M M2 chi")
    B,X,Z,F,H0,H1,La,B0,W=s.symbols("B X Z F H0 H1 La B0 W")
    # eq:alternatives with independent formal logarithms
    l0,l1,l2=s.symbols("lr lp lw")
    def bf(weight,log):
        return (1+y)*l0-y-((1+weight*y)*log-weight*y)/weight
    f=bf(P,l1)-bf(w,l2)/2-(1+y)*((l0+l2)/2-l1)
    same("entropy",x*f.subs({P:x/(1+x), w:x/(alpha+x)}), -l1+alpha*l2/2)
    same("entropy",(P-w/2-s.Rational(1,2)), -(1-P)+(1-w)/2)
    # w3:scalars
    make={a:H*chi,q:K*chi,t:1-H*chi,e:1-K*chi,M:chi+(1-H*chi)*M2}
    Hbase=M*(H+t*K)/(1+H*t*e**2*M)
    same("scalar", ((Hbase-1)/t-(M2-(e+a*e**2)*M)/(chi*(1+H*t*e**2*M))).xreplace(make))
    same("scalar", (H*(t+a*X)-a*(H*X+t*(H+t*K))-H*t**2*e).xreplace(make))
    same("scalar", ((1-a*z)**2-(1-z)**2),2*(1-a)*z*(1-(1+a)*z/2))
    same("scalar", (1-t*e-a*X*e-q-a*e*z).subs({t:1-a,X:1-z,e:1-q}))
    # 1-w=2tzF/[(1-x/rho)B^2]. Cancel q explicitly.
    same("scalar",2*t*(t*e*K*M)*F*(H+t*K)*chi/(K*chi+H*chi*e*t*e*K*M)/B**2,
         t**2*e*2*Hbase*F/B**2)
    P0,R,Gt,Gm,cp,cm=s.symbols("P0 R Gt Gm cp cm")
    rp,rm=R+v*cp,R-v*cm
    subs={R:W/2-Z/B,P:a*X/B,X:1-t*e*Z,B:1-a*t*e*Z,t:1-a,w:1-t**2*e*W}
    def true_vars(y):
        for k in (w,R,P,X,B,t):
            y=y.subs(k,subs[k])
        return y
    # The arithmetic mean minus half the square of a difference of roots.
    r1,r2=s.symbols("r1 r2")
    same("roots",(r1**2+r2**2)/2-(r1**2-r2**2)**2/(2*(r1+r2)**2),r1*r2)
    for sign,cc,rr in [(1,cp,rp),(-1,cm,rm)]:
        num=1+sign*(1+w)*v/2-t**2*e*v**2*cc
        den=1+sign*P*v
        same("roots",true_vars(a*(num-den)/t-sign*a*v*(1/B-t*e*(W/2+sign*v*cc))))
        same("roots",true_vars(den-a*(num-den)/t-1-sign*a*t*e*v*rr))
    same("roots",true_vars(X/B-t*e*R-1/B+t*e*W/2))
    hp,lm=1+a*t*e*v*rp,1-a*t*e*v*rm
    U=cp+cm-a*t*e*rp*rm
    C0=((1-P*v)*cp+(1+P*v)*cm)/2
    same("roots",hp*lm,1+a*t*e*v**2*U)
    same("roots",((1-P*v)*hp+(1+P*v)*lm)/2,1+a*t*e*v**2*(C0-P*R))
    # eq:clicktrace. Gaussian likelihood ratios after completing squares.
    same("atoms",1+r-r/h,1-r*(1-h)/h)
    l=s.Symbol('l')
    same("atoms",(1/h+1/l)/2, (h+l)/(2*h*l))
    j0=2*h*l/(h+l)
    same("atoms",h*l-1+2*(1-j0),(h-l)**2/(h+l)+(1-h)*(1-l))
    m,ep,g,J,zeta=s.symbols("m Ep g J zeta")
    Ld,t1=s.symbols("Ld t1")
    gp=a*v*Gt/(1+P*v)
    gm=-a*v*Gm/(1-P*v)
    same("row",(1-P**2*v**2)*(gp-gm),a*v*((1-P*v)*Gt+(1+P*v)*Gm))
    same("row",(1-P**2*v**2)*gp*gm,-a**2*v**2*Gt*Gm)
    # Keep j, N, h independent in the linear contribution.
    R0=s.Symbol('R0')
    b1=R0*a*v*ep/I
    linear= -2*D*R0*j**2*T*b*(2-b)+2*N*R0**2*T*(a*v*g+h*b*(2-b))+2*D*T*R0**2*a*v*ep
    bracket=-D*j**2*(2-b)+N*h*I+N*h*R0*(2-b)+D*I
    same("row",linear.subs({g:h*ep,b:b1}),2*T*R0**2*a*v*ep/I*bracket.subs(b,b1))
    same("row",bracket.subs(I,1-R0),-2*D*(j**2-1)+(1+R0)*(N*h-D)+b*(D*j**2-R0*N*h))
    Zh,Xj=s.symbols("Zh Xj")
    tmp=2*a*v*Xj+(1+R0)*a*v*Zh+R0*m*v*ep*(D-a*v*Xj-R0*(D+a*v*Zh))
    V=2*Xj+(1+R0)*Zh+ep*R0*(D-m*v*(Xj+R0*Zh))
    same("row",(tmp-a*v*V).subs(m,a/(1-R0)))
    same("row",((N*h-D)-a*v*(v*(a*P0**2+t*e*U)-N*g)).subs({
        N:1+a*t*e*v**2*U,D:1-a**2*P0**2*v**2,h:1-a*v*g}))
    # L, K' normalized. Only the term of degree one in b needs m v.
    same("row",T*(a*t*e*v**2*J+j*R0*m*v*ep*(2-b)),
         (a*v*t*(T*e*v*J+j*zeta*E*ep*(2-b))).subs({zeta:T*m/a,E:R0/t}))
    same("row",2*T*(a*v*h*ep+h*R0*m*v*ep*(2-b)),
         (a*v*2*g*(T+zeta*R0*(2-b))).subs({zeta:T*m/a,g:h*ep}))
    # Normalize the two phi_2 residues and the logarithmic loss.
    norm=D/(I*a*t**2*E*v**2)
    same("row",norm*(-2*t*E*j)*(a*v*t)**2,-2*a*t*j*D/I)
    same("row",norm*(t*E)**2*N/D*(a*v)**2,a*E*N/I)
    A,C=s.symbols("A C")
    S=2*T*(t*E/I)**2*a*v*ep
    same("row",A*a*t**2*E*v**2/(D*I)-S, a/I*v*t**2*E*(v*A/D-2*T/I*E*ep))
    same("row",D*I/(a*t**2*E*v**2)*(a/I*v*t**2*E*C)**2,a/I*D*t**2*E*C**2)
    # eq:smallt, eq:certtangent and eq:certscaled
    same("logs",true_vars(w-P-t*(1/B-t*e*W)))
    same("logs",a*(1-z)-(1-(1+a)*z/2),(1-a)*(-1+z/2))
    same("logs",1-(1+t*H1)*(1-t**2*e*W),t*(t*e*W-H1*(1-t**2*e*W)))
    k,lp,r=s.symbols("k lp r")
    same("logs",((1+r)*(1+w*r)-(1+P*r)*(1+k*r)
         -t*r*((1/B+lp-t*e*W)+(k/B+lp-t*e*W)*r)).subs({w:1-t**2*e*W,k:1-t*lp,P:1-t/B}))
    same("logs", (H*X/B0-a*X/B-t**2*e*H*X/(B*B0)).subs(B,(a*B0+H*t**2*e)/H))
    same("logs", ((1+t*H1)*F-H*X*B/B0-t*(1-z/2+F*H1-H*X*t*e/B0)).subs({
        B:(a*B0+H*t**2*e)/H,F:X+t*z/2}).subs({X:1-z,a:1-t}))
    phi1,phi2=s.symbols("phi1 phi2")
    same("scaled",(1-(1-a*t*e*v**2*J)*T/I-a/I+T/I*(T*phi2+a*phi1-a*t*e*v**2*J))
         .subs({I:a+t*T*phi1,phi2:(1-phi1)/T}).subs(t,1-a))
    # w3:corner at K=v=0
    f=1+t
    a0=1-t
    C0=t**2/(2*f**2)
    U=t*(2*t-1)/f**2
    J=C0-a0/f-U
    A=2*J+1/f**2
    same("corner",1-1/f-t/f)
    same("corner",-a0*(2*t-1)/f**2-1+2*t/f+(1-2*t**2/f)/f+A)
    # w3:negative. Work with two root differences linked by a quadratic.
    n,d=s.symbols("n d")
    g=b/v
    gt=g
    gm=d/v
    U=(d-b)/v**2
    Xj=-v*U
    Zh=v*U-g
    tj=-U
    poly=s.expand((tj+(gt+gm)**2/2-gt*gm)*v**2)
    same("reference",s.rem(poly,d**2-2*d+2*b+b**2,d))
    V=2*Xj+2*Zh+gt*(1-n*v*(Xj+Zh))
    same("reference",V,g*(n*b-1))
    Lb=(1-n)*g*(2-n*b)
    S=2*(1-n)*g*V-Lb**2+(2*Lb)**2/2
    om=2+2*b*n*(2*n-1)*(1-b*n)-b**3*n**3*(1-n)
    Fstar=n**2+2*n*(1+b)*(1-n)*(1-b*n)**2+(1-n)**2*(1-b*n)**4
    same("reference",n**2*v**2*S-2*n*(1-n)*b,Fstar-1)
    same("reference",Fstar-1,-b*n*(1-n)*om)
    same("reference",om-2*(1-b*n),4*b*n**2*(1-b*n)+2*b**2*n**2-b**3*n**3*(1-n))
    same("reference",2-om-2*b*n*(1-n)*(1-b*n)**2,
          -b*n**2*(2*(1-b*n)*(1-b*(1-n))-b**2*n*(1-n)))

def translate(tree,env):
    """Restricted AST for scalar formulas. Numbers and decimals are exact."""
    go=lambda t:translate(t,env)
    if isinstance(tree,ast.Name):
        return env.get(tree.id,s.Symbol(tree.id))
    if isinstance(tree,ast.Constant) and type(tree.value) in (float,int):
        return s.Rational(str(tree.value))
    if isinstance(tree,ast.UnaryOp) and isinstance(tree.op,ast.USub):
        return -go(tree.operand)
    if isinstance(tree,ast.BinOp):
        x,y=go(tree.left),go(tree.right)
        if isinstance(tree.op,ast.Add):return x+y
        if isinstance(tree.op,ast.Sub):return x-y
        if isinstance(tree.op,ast.Mult):return x*y
        if isinstance(tree.op,ast.Div):return x/y
        if isinstance(tree.op,ast.Pow) and y.is_Integer:return x**int(y)
    if isinstance(tree,ast.Call) and isinstance(tree.func,ast.Name):
        f=tree.func.id
        args=list(map(go,tree.args))
        if f=='H1' and not args:return s.Symbol(f)
        a=args[0]
        if f=='sq':return a*a
        if f=='inv':return 1/a
        if f=='scale':return a*args[1]
        if f in ('Model','T','I'):return a
        if f in ('logL','phi'):return s.Function(('L' if f=='logL' else 'Phi')+str(args[1]))(a)
        if f in ('L1','L2','Phi1','Phi2','root','hf','expm'):return s.Function(f)(a)
        if f in ('L','Log2','expc','expc2'):
            return s.Function(dict(L='L1',Log2='L2',expc='Phi1',expc2='Phi2')[f])(a)
        if f in ('lc','logcval'):return (1-a)*s.Function('L1')(a)
        if f=='oldhf':return s.Function('hf')(s.Symbol('v')*a)
    raise ValueError(ast.dump(tree))

def parse(text,env=None):
    text=text.replace('cell.T','cellT').replace('cell.E','cellE')
    text=re.sub(r'\b(?:d|o|c)\.', '', text)
    text=' '.join(text.split())
    return translate(ast.parse(text,mode="eval").body,env or {})

def rhs(code, marker):
    # Stop at the next unparenthesized comma/semicolon. Every marker is
    # unique in the supplied slice. Never fall back to an expected RHS.
    # A tuple additionally specifies how a particular RHS starts.
    prefix,start=marker if isinstance(marker,tuple) else (marker,'')
    token=prefix+start
    if code.count(token)!=1:
        raise ValueError((token,code.count(token)))
    rest=start+code.split(token)[1]
    level=0
    for i,c in enumerate(rest):
        if c in ',;' and not level:return rest[:i]
        if c=='(':level+=1
        if c==')':level-=1
    raise ValueError(marker)

def source_row(code, legacy=False, corner=False):
    name='old corner' if corner else 'old ordinary' if legacy else 'W3 row'
    prefix='V ' if corner else 'T ' if legacy else 'A '
    def load(key,env):
        return parse(rhs(code,prefix+key+'='),env)
    env={k:parse(v) for k,v in {
        'Z0':'zeta','m':'m0','av':'a*v','vd':'v/D','I2':'1/D',
        'R0':'t*E','gt':'Gt','mt':'Gm'}.items()}
    def put(k,expect,marker=None):
        val=parse(rhs(code,marker),env) if marker else load(k,env)
        same(name,val,parse(expect,env))
        env[k]=val
    if legacy:
        put('sr','2*Xj+Zh')
        put('gr','2*g',',gr=')
        put('rE','t*E*m0*v*Ep',', rE=')
    else:
        put('mv','m0*v',', mv=')
        put('b','t*E*m0*v*Ep',', b=')
        put('Ze','zeta*E')
        put('TevJ','e*v*J')
        put('jEp','j*Ep',', jEp=')
        put('mjD','-2*t*j*D',', mjD=')
        put('gg','2*g',', gg=')
        put('avt','a*v*t')
        put('base','2*Xj+Zh',', base=')
        put('rz','t*E*Zh')
        put('V','2*Xj+(1+t*E)*Zh+Ep*t*E*(D-m0*v*(Xj+t*E*Zh))')
    put('Lb','T0*e*v*J+j*zeta*E*Ep*(2-t*E*m0*v*Ep)' if legacy else
             'T*e*v*J+j*zeta*E*Ep*(2-t*E*m0*v*Ep)')
    put('Kb','2*g*(T0+zeta*t*E*(2-t*E*m0*v*Ep))' if legacy else
             '2*g*(T+zeta*t*E*(2-t*E*m0*v*Ep))')
    vexp='2*Xj+(1+t*E)*Zh+Ep*t*E*(D-m0*v*(Xj+t*E*Zh))'
    linear=parse('E*(t1+2*zeta*Ep*('+vexp+'))',env)
    rem=parse('-2*t*j*D*Lb**2*Phi2(a*v*t*Lb)+E*N*Kb**2*Phi2(a*v*Kb)',env)
    if corner:
        a1=load('A',env)
        whole=parse(rhs(code,'A=A+'),env)+a1
    else:
        a1=load('A1',env)
        if legacy:a1+=parse(rhs(code,'A1=A1+'),env)
        same(name,a1,linear+rem)
        env['A1']=a1
        whole=load('A' if legacy else 'full',env)
    target=parse('tj*(1-j*zeta)')+s.Symbol('m0')*(linear+rem)
    same(name,whole,target)
    if corner:return
    # At this stage use independent symbols for the full row and loss argument.
    env['A']=env['full']=s.Symbol('Af')
    put('C','v*Af/D-2*zeta*E*Ep')
    if legacy:
        put('R2','m0*t**2*E')
        put('b','m0*t**2*E*v*C')
        text=rhs(code,'T u0=')
        choice='(scaled?t*R0:R2)'
        if text.count(choice)!=1:raise ValueError(text)
        for which,fac in [('t*R0','1'),('R2','m0')]:
            same(name,parse(text.replace(choice,'('+which+')'),env),
                 parse('D*'+fac+'*t**2*E*C**2*L2(-b)',env))
    else:
        put('fac','t**2*E')
        put('b0','m0*t**2*E*v*C')
        put('term','D*t**2*E*C**2*L2(-b0)')
        same(name,parse(rhs(code,'if(!scaled)term='),env),s.Symbol("m0")*env['term'])

def current():
    root=Path(__file__).parent
    code=(root/'optics.hpp').read_text().replace('F*H1()','F*H1')
    bd=(root/'bounds.hpp').read_text()
    source_row(code[code.index('A measure('):])
    def check(text,tag,mapping,env=None):
        for marker,formula in mapping.items():
            try:same(tag,parse(rhs(text,marker),env),parse(formula,env))
            except Exception as err:raise ArithmeticError((marker,formula)) from err
    check(code,'W3 geometry',{
        '        t=':'1-a',' e=':'1-q',' p=':'1-t*e','v=1-':'s**2','A weight=':'expm(-Y)*len','cell.T=':'q*Y','cell.E=':'expm(-cellT)',
        'A ph=':'t*Phi1(-cellT)',('A den=','H+'):'H+KY*ph',
        'A iy=':'1/Yc','        ib=':'1/B','        Z=':'K*M',' z=':'t*e*Z',' X=':'1-z',' B=':'1-a*z',' F=':'1-(1+a)*z/2',
        'H0=':'M*(H+t*K)/(1+H*t*e**2*M)',
        'P0=':'X*ib',' P=':'a*P0',' W=':'2*H0*F*ib**2','        R=':'W/2-Z*ib',
        'A te=':'t*e',', tte=':'t*te',', gap=':'tte*W','        w=':'1-gap',
        ' D=':'1-(P*v)**2','av=':'a*v',
        'A coef=':'e*W**2/2','A sum=':'root(1+v)+root(1+w*v)',
        'A cpbar=':'coef/sum**2','        cp=':'t**2*cpbar','A wm=':'s**2+gap*v',
        ('A den=','sq(c.s'):'(s+root(wm))**2',
        'A rp=':'R+v*cp',',rm=':'R-v*cm',
        '        Gt=':'ib-te*(W/2+v*cp)','Gm=':'ib-te*(W/2-v*cm)',
        '        g=':'Gt/(1+P*v)',';Ep=':'Gt/(1+a*v*te*rp)',
        'A C0=':'((1-P*v)*cp+(1+P*v)*cm)/2',
        'A corr=':'a*e*rp*rm','U1=':'cp+cm-t*corr',
        'A scale0=':'a*v**2*te','        N=':'1+scale0*U1','Yc=':'1+scale0*(C0-P*R)',
        '        j=':'N*iy',' J=':'(C0-P*R-U1)*iy',
        'A Ld=':'((1-P*v)*Gt+(1+P*v)*Gm)/2','        tj=':'2*D*e*J',
        't1=':'2*Ld**2*iy-Gt*Gm',
        '        Xj=':'D*(1+j)*te*v*J',' Zh=':'v*(a*P0**2+te*U1)-N*g',
    },{'pv':parse("P*v"),'av':parse("a*v")})
    check(code,'W3 outside',{
        'if constexpr(corner<A>) DU=':'D*(t*(cpbar+cmbar)-corr)',
        'else {DU=':'-D*corr',
        ('return ','DU*'):'DU*L1(1-N)',
        ('return ','X*sq(ib)'):'X*ib**2*(-1+z/2+F*(t*e*W-H1*w))',
        'A B0=':'H*X+t*(H+t*K)',',lp=':'(H+t*K)/B0',',k=':'H*X/B0',
        'A La=':'k*ib',' Cc=':'(1-z/2+F*H1-k*t*e)*ib**2',
        'A c1=':'ib+lp-t*e*W',',c2=':'k*ib+lp-t*e*W',
        ('return ','D*X*(Cc/2-7*'): 'D*X*(Cc/2-7*La*v*c1/(48*(1+v/2)**4))',
        ('return ','D*X*(Cc/2-scale'): 'D*X*(Cc/2-La*v*low/(6*den))',
    })
    check(bd,'W3 bounds',{
        ',r0=':'(w+P)*(ib-t*e*W)','Model r=':'t*r0*v**2/D',
        ('return ','-o.X*'):'-X*W*w*r0*v**2*h*f/2',
        'Model k=':'H*X/(H*X+t*(H+t*K))',
        ('return ','o.D*'):'D*X*(P*hf(P*v)-k*hf(k*v)+(hf(v)-w*hf(w*v))/2)/(t**3*e)',
        'Model Cq=':'-(H+t)*head+H*P0**2*dc/t-tj*(1/2+q/6+2*H*(1-J))',
        '\n        base=':'-p*head',
        ('base.add','(('):'((a*P0**2*dc-D*X*W*w*last/2)/t)',
    })

def archived(path):
    raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!='92fa91106fcfae1c7ae26221e29175020ff1e62a3710b7437c928db70ab8c2de':
        raise ValueError('unexpected version of the archived verifier')
    text=raw.decode()
    ordinary=text[text.index('Stats calc('):text.index('// Differential enclosures')]
    critical=text[text.index('V critical('):text.index('// Recursive verification')]
    source_row(ordinary[ordinary.index('T sr='):],legacy=True)
    source_row(critical[critical.index('V sr='):],legacy=True,corner=True)
    for frag in (ordinary,critical):
        prefix='T ' if frag is ordinary else 'V '
        for marker,wanted in {
            'U1=':'cp+cm-a*t*e*(R+v*cp)*(R-v*cm)',
            'N=':'1+a*t*e*v2*U1',
            'Hp=':'1+a*t*e*v*(R+v*cp)',
            'C0=':'((1-P*v)*cp+(1+P*v)*cm)/2',
            'Yc=':'1+a*t*e*v2*(C0-P*R)',
            'j=':'N/Yc','g=':'gt/(1+P*v)','Ep=':'gt/Hp',
            'Ld=':'((1-P*v)*gt+(1+P*v)*mt)/2','L0=':'a*P0**2+t*e*U1',
            'Zh=':'v*L0-N*g','Xj=':'D*(1+j)*t*e*v*J',
            'main=':'-p*UDs*L1(-a*t*e*v2*U1)','tj=':'2*D*e*J',
        }.items():
            same('old geometry',parse(rhs(frag,prefix+marker)),parse(wanted))
        same('old geometry',parse(rhs(frag,',t1=')),parse('2*Ld**2/Yc-gt*mt'))
        same('old geometry',parse(rhs(frag,', J=')),parse('(C0-P*R-U1)/Yc'))
    for marker,wanted in {
            'T wm=':'y**2+t**2*e*W*v','T gt=':'1/B-t*e*(W/2+v*cp)',
            'T mt=':'1/B-t*e*(W/2-v*cm)',
            'T Cc=':'(1-z/2+F*H1-H*X*t*e/B0)/B**2',
            'else UDs=':'-D*a*e*(R+v*cp)*(R-v*cm)',
            'T c1=':'1/B+pin-t*e*W',',c2=':'k/B+pin-t*e*W',
            'if(cmin.lo()>0)extra=':'D*X*(q0/2-La*cmin*v/(6*(1+v0)*(1+w*v0)*(1+P*v0)*(1+k*v0)))',
            'T Cq=':'-(H+t)*UDs*L1(-a*t*e*v2*U1)+H*P0**2*(1-A0)*L1(A0)/t-tj*(1/2+q/6+2*H*(1-J))',
            'T add=':'D*X*(P*hf(v*P)-k*hf(v*k)+(hf(v)-w*hf(v*w))/2)/(t**3*e)',
            ('main2=','X/'):'X/B**2*(-1+z/2+F*(t*e*W-H1*w))*(1-A0)*L1(A0)'
    }.items():
        value=rhs(ordinary,marker).replace('T::box','T')
        if marker=='T add=':value=value.replace('hf(','oldhf(')
        same('old outside',parse(value),parse(wanted))
    same('old outside',parse(rhs(critical,'V extra=')),parse('D*X*(Cc/2-7*La*c1*v/(48*(1+v/2)**4))'))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--legacy',type=Path)
    args=parser.parse_args()
    mathematics()
    current()
    if args.legacy is not None:archived(args.legacy)
    for group,number in checks.items():print(f"{group}  {number}")
    print("PASS",sum(checks.values()),"identities or local assignments")

if __name__=='__main__':
    main()
