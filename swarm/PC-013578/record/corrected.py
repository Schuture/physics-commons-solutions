import sympy as sp
s,t,u,z1,z2,z3 = sp.symbols('s t u z1 z2 z3')
e1,f1,d1,e2,f2,d2 = (sp.eye(6).col(i) for i in range(6))
D=d1+d2
ve=d1+e2
we=e1-ve
vf=f2
wf=f1+d2-vf
U=f1+e2
def br(a,b):
    return sp.expand(sum((a[k]+a[k+1])*b[k+2]-a[k+2]*(b[k]+b[k+1]) for k in (0,3)))
def prod(*args):
    return sum(args,sp.zeros(6,1)).applyfunc(sp.expand),sp.expand(sum(br(x,y) for i,x in enumerate(args) for y in args[i+1:]))
A,ph=prod(t*D/2,(s-t)*ve,(s-z1)*we,(z3-t)*wf,(u-t)*vf,t*D/2)
print('First two transforms:',list(A))
print('Total first phase:',sp.expand(ph+(z1-s)*(t-s)+(t-z3)*(t-u)))
print('[u23,A]:',br(U,A))
k=z1+z3-z2-t
A2,ph2=prod(-k*U,A)
print('Third transform:',list(A2))
print('Total last phase:',sp.expand(ph2+k*(z1+z3)))
delta,x1,x2,x3,t0,S0,U0,q1,q2,l1,l2=sp.symbols('delta X1 X2 X3 t0 s u q1 q2 l1 l2',real=True)
sub={s:S0,u:U0,t:t0-3*sp.I*delta,z1:x1-sp.I*delta,z3:x3-sp.I*delta,z2:x2+2*sp.I*delta}
phase= A.dot(sp.Matrix([q1-z1/2-l1,q1-z1/2,0,q2-z3/2-l2,q2-z3/2,0]))
print('log modulus per pi*delta:',sp.expand(-2*sp.im(phase.subs(sub).expand())/delta))
print('third transform exponent per pi*delta:',sp.expand(-sp.im((k*(z1+z3)).subs(sub).expand())/delta))
