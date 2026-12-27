"""Try tighter sigma-only OPE bounds on intermediate rectangles."""
from scalar_extra import *
from targets import verify_alpha
from paving import inflate
def trial(name,box):
    data=read(name+'.json')
    for i,m in enumerate(('slo','sup')):
        params,col=data[m][4:]
        require(not params[2],'single')
        c=inflate(params[0],col)
        for t in (['1.0518','1.0517','1.0516','1.0515','1.0514','1.051','1.05'] if not i else
                  ['1.0525','1.053','1.0535','1.054','1.0545','1.055','1.056','1.057','1.06','1.07']):
            b=[F(1),F(2),F(1),F(2)]
            b[i]=F(t)
            try:res=verify_alpha(box,m,tuple(b),params,c)
            except Reject:continue
            else:print('PASS',name,m,t,*map(str,box),res,flush=True);break
        else:print('failed',name,m,*map(str,box),flush=True)
if __name__=='__main__':
    for a,c in [('.5178','1.4061'),('.5179','1.4079'),('.5177','1.4045'),('.5174','1.3987')]:
        for k in ['op4','r3opes','op4b']:
            trial(k,rectangle([a,'.518225',c,'1.415' if a=='.5174' else '1.4139']))
