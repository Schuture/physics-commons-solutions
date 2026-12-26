"""Translate the normal test away from the axis, and test almost antipodal pencils."""
from cap_secants import run
from sector_curved import test
if __name__=='__main__':
    print('Slow interactions, displaced transverse coordinates')
    for mode in (1,2):
        for d,p in [(1.e-6,5.e-5),(1.e-8,1.e-6)]:
            run(d,p,mode,[0.,.0008,-.0015])
    print('Almost opposite velocities')
    for h in [.1,.025,.007]:
        for k in (1,2):
            test(h,k,True)
    print('PASS')
