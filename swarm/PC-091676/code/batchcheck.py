"""Prove measured quantities for a large suite of dyadic inputs. Mode draw
generates dyadic trials from the simulation seeds and writes verified outputs
to a temporary directory. Mode collect archives them. Mode verify proves each
archived output independently, from the archived dyadic trials, with no RNG.
"""
from bigcheck import (np,arb,acb,ctx,check,Input,DEG,OUT,NEAR,TESTS,
                      trial,verify,types,ac,time,argparse,json)
from ensemble import TMP,Path,mp
import bigcheck as big
from functools import lru_cache,partial
import ctypes as ct
from zipfile import ZipFile,ZIP_STORED
import fcntl,io,os,traceback
TMP=TMP.parent/'batch'
SIZES=(4096,2048,512,128)
class Fast(Input):
    def real_shifts(self):
        ctx.prec=128
        n=self.n
        check(n<=65536 and len(TESTS)==12 and NEAR>=2**29)
        def binary(a):
            return np.array([int((v*(2**29)).floor().unique_fmpz()) for v in a],np.int64)
        x=binary([z.real for z in self.z])
        y=binary([z.imag for z in self.z])
        v=np.ascontiguousarray(self.s.T,np.int8)
        t=table()
        out=np.empty((n,12,2),np.int64)
        check(self.lib.shifts(n,x,y,v,t,out)==0)
        ctx.prec=DEG
        active=[[] for _ in TESTS]
        self.d=[[] for _ in TESTS]
        for i,z in enumerate(self.z):
            norm=abs(self.zeta[i]).log()
            x=z.real;h=z.imag
            for u,(j,t,r) in enumerate(TESTS):
                a,b=map(int,out[i,u])
                check(b>=a)
                H=arb(a).union(arb(b))/(1<<25)
                d=(2*h*((r+2*t*x)*self.L-self.y[j][i])-norm-H)*int(v[i,u])
                check(d.is_finite() and d>-1)
                self.d[u].append(d)
                if not d>big.THRESH:active[u].append(i)
        self.active=active
Fast.lib=ct.CDLL(str(Path(__file__).with_name('liblogbounds.so').resolve()))
ints=np.ctypeslib.ndpointer(np.int64,flags='C_CONTIGUOUS')
Fast.lib.shifts.argtypes=[ct.c_int,ints,ints,np.ctypeslib.ndpointer(np.int8,flags='C_CONTIGUOUS'),ints,ints]
Fast.lib.shifts.restype=ct.c_int

@lru_cache(maxsize=1)
def table():
    h=1<<13
    return np.array([int(((arb(h+k)/h).log()*(1<<24)).floor().unique_fmpz())
                     for k in range(h+1)],dtype=np.int64)

def compute(n,i,d,mode=0):
    types(n,d)
    check(mode in (0,1))
    big.THRESH=170 if mode==0 else 200
    a=verify(d,backend=Fast if mode==0 else Input)
    a.update(mode=mode,i=i)
    return a

def name(n,i,suffix):
    return TMP/f'{n}_{i}.{suffix}'
def archive(n):
    return OUT/f'certified_{n}.zip'
def output(n):
    return OUT/f'certified_{n}.json'
def emit(f,value):
    tmp=f.with_suffix('.tmp'+f.suffix)
    with open(tmp,'w') as stream:json.dump(value,stream,separators=(',',':'),allow_nan=False)
    tmp.replace(f)
def draw(item,redo=False,mode=0):
    n,i=item
    done=name(n,i,'json')
    fail=name(n,i,'failed')
    if done.exists() or (not redo and fail.exists()):return 'skip'
    with open(name(n,i,'lock'),'a') as f:
        try:fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return 'busy'
        if done.exists():return 'skip'
        start=time.time()
        try:
            stored=name(n,i,'npz')
            if not stored.exists():
                v=trial(n,i)
                path=name(n,i,'tmp.npz')
                np.savez_compressed(path,**v)
                path.replace(stored)
            with np.load(stored) as d:
                ans=compute(n,i,dict(d),mode)
            emit(done,ans)
            fail.unlink(missing_ok=True)
        except Exception:
            with open(fail,'w') as stream:traceback.print_exc(file=stream)
            print('failed',n,i,time.strftime('%T'),flush=True)
            return 'fail'
    print('ok',n,i,ans['hard_numerator'],round(time.time()-start,2),time.strftime('%T'),flush=True)
    return 'ok'
def collect(n,count=256):
    result=[]
    failures=[]
    missing=[]
    doc=archive(n)
    temp=doc.with_suffix('.tmp.zip')
    with ZipFile(temp,'w',compression=ZIP_STORED) as arch:
        for i in range(count):
            ans=name(n,i,'json')
            if not ans.exists():
                (failures if name(n,i,'failed').exists() else missing).append(i)
                continue
            with open(ans) as stream:d=json.load(stream)
            check(d['n']==n and d['i']==i)
            arch.write(name(n,i,'npz'),f'{i}.npz')
            result.append(d)
    print(n,'done',len(result),'fail',failures,'missing',missing,flush=True)
    check(len(result)>0)
    temp.replace(doc)
    emit(output(n),result)
def read(n):
    with open(output(n)) as f:data=json.load(f)
    out={k['i']:k for k in data}
    check(len(out)==len(data) and all(w['n']==n for w in data))
    return out

@lru_cache(maxsize=4)
def records(n):return read(n)

def recheck(item,replay=False):
    n,i=item
    old=records(n)[i]
    with ZipFile(archive(n)) as arch:
        with np.load(io.BytesIO(arch.read(f'{i}.npz'))) as f:d=dict(f)
    if replay:
        q=trial(n,i)
        for k,v in d.items():
            # Optional numerical identity diagnostic for RNG and arithmetic.
            # The signs are freely chosen proof witnesses and may differ.
            if k!='signs':check(np.array_equal(v,q[k]))
    a=compute(n,i,d,old['mode'])
    for key in ('n','i','counts','hard_numerator'):check(a[key]==old[key])
    for key in ('charges','q0'):
        check(np.shape(old[key])==np.shape(a[key]))
        for x,y in zip(np.ravel(old[key]),np.ravel(a[key])):
            check(abs(arb(float(x))-arb(float(y)))<arb('4e-11'))
    print('PASS',n,i,flush=True)
    return True

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('task',choices=['draw','collect','verify'])
    p.add_argument('--n',type=int,nargs='+',default=list(SIZES))
    p.add_argument('--count',type=int,default=256)
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--redo',action='store_true')
    p.add_argument('--mode',type=int,default=0)
    p.add_argument('--replay',action='store_true')
    p.add_argument('--verbose',action='store_true')
    p.add_argument('--reverse',action='store_true')
    a=p.parse_args()
    check(1<=a.workers<=8 and 0<=a.start<a.count<=256)
    if not a.verbose:big.msg=lambda *args:None
    if a.task=='collect':
        for n in a.n:collect(n,a.count)
    else:
        if a.task=='draw':
            TMP.mkdir(exist_ok=True,parents=True)
            job=partial(draw,redo=a.redo,mode=a.mode)
            items=[(n,i) for n in a.n for i in range(a.start,a.count)]
        else:
            job=partial(recheck,replay=a.replay)
            items=[(n,i) for n in a.n for i in sorted(read(n)) if a.start<=i<a.count]
            check(len(items)>0)
        if a.reverse:items=items[::-1]
        with mp.Pool(a.workers) as pool:
            vals=list(pool.imap_unordered(job,items))
        print('complete',len(vals),'failed',vals.count('fail'),'busy',vals.count('busy'),flush=True)

