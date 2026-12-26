"""Optional boost::multiprecision integer implementation of verify.py.
The ordinary interpreter code suffices to independently check the files.
"""
import ctypes as ct
import random
from pathlib import Path
from time import perf_counter
root=Path(__file__).resolve().parents[2]
library=root/'.tmp'/'transfer.so'
class Accelerate:
    def __init__(self,q):
        self.n=len(q)
        self.data=(ct.c_int*self.n)(*q)
        self.fun=ct.CDLL(str(library)).endpoint_int
        self.fun.argtypes=[ct.c_int,ct.POINTER(ct.c_int),ct.c_int,ct.c_char_p,ct.c_int]
        self.fun.restype=ct.c_int
    def __call__(self,E):
        txt=ct.create_string_buffer(10000)
        result=self.fun(self.n,self.data,E,txt,len(txt))
        if result!=0:raise ValueError(f'certificate check failed, code {result}')
        return tuple(map(int,txt.value.split()))

def test():
    from verify import check_energy,Q
    import json
    rng=random.Random(5907632)
    for n in [1,2,3,4,9,15,35,64,97,128,511,1025]:
        data=[rng.randrange(-Q//2,Q//2+1) for _ in range(n)]
        a=Accelerate(data)
        succeed=0
        for j in range(15):
            E=rng.randrange(-Q//2,3*Q//2+1)
            if j==0:E=-Q//2
            try:expected=check_energy(data,E)
            except ValueError:expected=None
            try:actual=a(E)
            except ValueError:actual=None
            assert actual==expected
            if actual is not None:succeed+=1
        print('layers',n,'exact agreement, successful enclosures',succeed)
        assert succeed>0
    path=Path(__file__).resolve().parent
    for n in [80,704,1152]:
        data=json.loads((path/f'layers{n}.json').read_text())
        q=data['values']
        a=Accelerate(q)
        for E in [data['b'][0],data['a'][-1]]:
            t=perf_counter()
            actual=a(E)
            t1=perf_counter()
            expected=check_energy(q,E)
            t2=perf_counter()
            print('n',n,'energy',E,'exact agreement',actual==expected,'times',round(t1-t,3),round(t2-t1,3),flush=True)
            assert actual==expected

if __name__=='__main__':test()
