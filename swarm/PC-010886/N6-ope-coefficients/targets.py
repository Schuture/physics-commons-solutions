"""Turn the signs of low terms into statements about the two OPE coefficients."""
from fractions import Fraction as F
from math import lcm
from radial import require
from positive import Reject, psd,pd,make_legs,state_check
from known import low_values


FAST_LOW=True


def on_interval(a,b,c,width1,width2):
    """Strict positivity of a t^2 + b t + c on [width1,width2], integer inputs."""
    if c+width1*(b+a*width1)<=0 or c+width2*(b+a*width2)<=0:
        return False
    if a>0 and 2*a*width1 < -b < 2*a*width2:
        return 4*a*c>b*b
    return True


def low_signs(mode,box_bounds,identity,E):
    """E holds intervals for coefficients of t^2,t*u,u^2, in this order.
    All controls in one list carry the same positive scale.
    """
    if mode=='exclude':
        n=len(identity)
        require(len(E)==3 and n>0 and all(len(v)==n for v in E),'missing exclusion controls')
        for i,(x,X),(y,Y),(z,Z) in zip(identity,*E):
            if i<=0 or not psd(x,max(abs(y),abs(Y)),z):
                raise Reject('mixed low exclude')
        return
    D=lcm(*(p.denominator for p in box_bounds))
    a,b,c,d=[int(p*D) for p in box_bounds]
    require(0<a<b and 0<c<d,'OPE ranges')
    d2=D*D
    n=len(identity)
    require(n>0 and all(len(v)==n for v in E),'missing controls')
    if len(E)==1:
        for i,(x,X) in zip(identity,E[0]):
            if mode=='slo':
                ok=i>0 and i*d2+x*a*a>0
            elif mode=='sup':
                ok=x>=0 and i*d2+x*b*b>0
            else:
                raise ValueError(mode)
            if not ok:
                raise Reject('single low '+mode)
        return
    require(len(E)==3,'low dimension')
    for i,(x,X),(y,Y),(z,Z) in zip(identity,*E):
        if mode=='box':
            # t,u>0 so lower controls suffice. On a ray the expression
            # is affine in squared radius and is minimized on the boundary.
            ok=(all(on_interval(z,w*y,d2*i+w*w*x,c,d) for w in (a,b)) and
                all(on_interval(x,w*y,d2*i+w*w*z,a,b) for w in (c,d)))
        elif mode=='elo' or mode=='eup':
            k=c if mode=='elo' else d
            # At the excluded endpoint u=k/D, for t in [a/D,b/D].
            ok=on_interval(x,k*y,d2*i+k*k*z,a,b) and z>=0
            # Outward slope in the excluded direction is nonnegative.
            if mode=='elo':
                ok=ok and max(a*Y,b*Y)+2*k*Z<=0
            else:
                ok=ok and min(a*y,b*y)+2*k*z>=0
        elif mode=='slo':
            ok=i>0 and pd(x*a*a+i*d2,max(abs(y),abs(Y))*a*a,z*a*a)
        elif mode=='sup':
            v=max(abs(y),abs(Y))
            ok=psd(x,v,z) and pd(x*b*b+i*d2,v*b*b,z*b*b)
        elif mode=='ratio':
            # Here [c/D,d/D] bounds v=u/t.  Evaluate at t=w/D and
            # v=p/D after clearing D^4. Each control is affine in t^2.
            ok=all(on_interval(w*w*z,w*w*D*y,d2*d2*i+d2*w*w*x,c,d)
                   for w in (a,b))
        elif mode=='discard':
            ok=all(pd(x*w*w+i*d2,max(abs(y),abs(Y))*w*w,z*w*w) for w in (a,b))
        else:
            raise ValueError(mode)
        if not ok:
            raise Reject('mixed low '+mode)


def verify_alpha(box,mode,box_bounds,params,cols,spin2=F(11,2)):
    L,ke,ko,He,Ho,J=params
    require(spin2 in (3,F(11,2)), 'unknown spin two threshold')
    require(He>0 or spin2==F(11,2), 'coarse state test uses the spin two gap')
    require(all(type(q)==int and q>=0 for q in params),'bad parameters')
    require(L>=1 and ke>=2 and J>=max(He,Ho,4),'order/cut')
    require(len(cols)==4 and all(type(a)==int for v in cols for a in v),'integer functional required')
    require(any(a for v in cols for a in v),'zero functional')
    single=not any(a for v in cols[1:] for a in v)
    if not single and not Ho:
        require(ko>=J-1,'sigma omitted levels not covered')
    if He:
        require(ke>=He-1,'even omitted levels not covered')
    else:
        # A scalar with y<1 can have E<J+1 at maximal spin. Only the
        # continuous spin tail relaxes this to J+1/2 in the coarse test.
        require(ke>=4 and (box[2]>=1 or ke>=J-1),
                'coarse epsilon levels not covered')
    if not single and Ho:
        require(ko>=Ho-1,'odd omitted levels not covered')
    ev,od=make_legs(L,cols)
    stats=[0,0,0,0]
    if L>=17:
        from smalllegs import high
        try:
            high(L,box,ev,od,(He,Ho),J,stats,single)
        except Reject:
            stats[:2]=[0,0]
            state_check(L,box,ev,od,(He,Ho),J,stats,single)
    else:
        state_check(L,box,ev,od,(He,Ho),J,stats,single)
    if He or Ho:
        from continuum import continuum_check
        continuum_check(box,L,ev,od,He,Ho,ke,ko,single,stats,spin2)
    if mode=="exclude" and single:
        from continuum import single_exclusion
        single_exclusion(box,L,ke,ev,stats)
    elif mode in ('clo','cup','cbox'):
        from stress import test
        require(spin2==F(11,2) and He>0 and not single, 'Ward use')
        for degree in (9,16):
            try:
                data=low_values(L,box,ev,od,ke,ko,False,stats,degree=degree,ward=True)
                test(mode,box_bounds,*data)
                return stats
            except Reject:
                stats[2]=0
        raise Reject('Ward sign')
    elif mode=='affine':
        from affine import support
        require(len(box_bounds)==13 and not single, 'affine format')
        sub=box_bounds[:4]
        require(box[0]<=sub[0]<=sub[1]<=box[1] and box[2]<=sub[2]<=sub[3]<=box[3],
                'affine coverage')
        for degree in (9,16):
            try:
                I,E=low_values(L,sub,ev,od,ke,ko,single,stats,degree=degree)
                support(degree,sub,box_bounds[4:],I,E)
                return stats
            except Reject:
                stats[2]=0
        raise Reject('affine sign')
    else:
        if FAST_LOW and not single and L>=11:
            for degree in (9,16):
                try:
                    I,E=low_values(L,box,ev,od,ke,ko,single,stats,degree=degree)
                    low_signs(mode,box_bounds,I,E)
                    return stats
                except Reject:
                    stats[2]=0  # Retry at higher degree.
        I,E=low_values(L,box,ev,od,ke,ko,single,stats)
        low_signs(mode,box_bounds,I,E)
    return stats
