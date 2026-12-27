"""Stream 2**30 independent dimer labels per realization, with overlapping
blocks for (1.2) and periodic-block and high-order audits of the projection.
The transfers themselves are physical, not truncated scattering series.
The script builds stream.cpp in a temporary subdirectory and removes it.
Requires g++, libfftw3.so.3, and the packages used by line_samples.py.
"""
from pathlib import Path
import tempfile, subprocess, argparse
import csv, os, io
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from stealth import lattice,cutoff,cells
from line_samples import runs,inc,spectrum

root=Path(__file__).resolve().parent
np.set_printoptions(precision=6)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--pow2',type=int,default=30)
    ap.add_argument('--seeds',type=int,default=72)
    ap.add_argument('--jobs',type=int,default=3)
    ap.add_argument('--resume',action='store_true',help='Reuse completed seeds in --save prefix_raw.csv')
    ap.add_argument('--save')
    args=ap.parse_args()
    assert 20<=args.pow2<=32 and args.seeds>=2 and 1<=args.jobs<=4
    tempdir=Path(os.environ.get('TMPDIR','./.tmp')).resolve()
    tempdir.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=tempdir) as scratch:
        s=Path(scratch)
        exe=s/'stream'; testfile=s/'test.bin'
        subprocess.run(['g++','-O3','-std=c++17','-ffp-contract=off','-march=native',
                        '-fno-math-errno','-o',str(exe),str(root/'stream.cpp'),
                        '-l:libfftw3.so.3'],check=True,env=dict(os.environ,TMPDIR=str(s)))
        block=1<<14; pad=1024; size=block+2*pad
        cut=s/'cut.bin'
        cutoff(np.fft.rfftfreq(size)*2*np.pi).tofile(cut)
        def run(seed,pow2=args.pow2,mode=0,test=False):
            data=subprocess.check_output([str(exe),str(seed),'14',str(pow2),str(pad),str(mode),
                                          str(cut),str(testfile) if test else '-'])
            return np.loadtxt(io.BytesIO(data),delimiter=',').reshape((-1,3,14))
        base=29415501
        print('Testing overlap against single DFT, direct transfers and higher Picard order')
        sample=run(base-1,18,test=True)
        higher=run(base-1,18,1)
        arr=np.fromfile(testfile)
        body=arr[pad:-pad].reshape(-1,2,block)
        a=body[:,0].ravel()
        c=body[:,1].ravel()
        reference=lattice(np.r_[arr[:pad],a,arr[-pad:]])[pad:-pad]
        err=abs(c-reference)
        print('c: size, max error, RMS error',len(c),max(err),np.linalg.norm(err)/np.sqrt(len(err)))
        diff=abs(higher-sample)
        print('change in log losses, complex amplitude components',diff[:,:,7:11].max(axis=(0,1)))
        assert max(err)<1.e-12 and diff[:,:,7:11].max()<1.e-7
        print('S(q), for the cut block with its two pads as one period')
        A=np.r_[arr[:pad],a,arr[-pad:]]
        C=lattice(A)
        # Replace the common part by streaming c and compare both periodizations.
        withpads=C.copy(); withpads[pad:-pad]=c
        for q0 in (.03,.83,.97,1.5,2.1,2.9):
            j=round(q0*len(A)/(2*np.pi)); q=2*np.pi*j/len(A)
            phase=2*np.pi*((np.arange(len(A))*j)%len(A))/len(A)
            def power(u):
                return 2*abs(np.sum(np.exp(-1j*(phase+q*u))*np.cos(q*A)))**2/len(A)
            print('q, streamed, reference',q,power(withpads),power(C))
            if q<1: assert power(withpads)<1.e-18
        pred=[]
        for case,row in enumerate(sample[-1]):
            k,W,b,mu=row[3:7]
            M0=cells(.015,0.,b,k*k,W).real
            pp=np.sqrt(k*k-2*W)
            expected=runs(a,reference,b,k,inc(k,b,W),mu,18-7)[-1]*len(a)
            err=abs(expected-row[7:9])
            sp=spectrum(a,c,b,pp,True)
            pred.append(W**4/(2*pp**2)*sp[1])
            print('case, k,W,b,p,Bloch angle',case,k,W,b,pp,np.arccos(np.trace(M0)/2))
            print('independent log loss errors',err,'leading order diagnostic',pred[-1])
            assert max(err)<1.e-8
        print('base, seeds, power',base,args.seeds,args.pow2,flush=True)
        fields='seed case cells k W b mu loss_matched loss_host Re_t Im_t renorm log_error max_c'.split()
        results=[]
        if args.resume:
            path=Path(args.save+'_raw.csv')
            if path.is_file() and path.stat().st_size>0:
                rows=np.loadtxt(path,delimiter=',',skiprows=1,ndmin=2)
                blockrows=3*(args.pow2-14+1)
                for i in range(min(len(rows)//blockrows,args.seeds)):
                    batch=rows[blockrows*i:blockrows*(i+1)].reshape((-1,3,len(fields)))
                    assert np.all(batch[:,:,0]==base+i)
                    assert np.all(batch[:,:,1]==np.arange(3))
                    assert np.all(batch[:,:,2]==(2**np.arange(14,args.pow2+1))[:,None])
                    assert np.array_equal(batch[0,:,3:7],sample[0,:,3:7])
                    results.append(batch)
        initial=len(results)
        if args.save:
            f=open(args.save+'_raw.csv','w',newline='')
            w=csv.writer(f);w.writerow(fields)
        def record(i,batch):
            assert np.all(np.isfinite(batch))
            assert np.max(abs(batch[:,:,11:13]))<1e-5
            if args.save:
                for row in batch.reshape(-1,len(fields)):
                    w.writerow(list(map(int,row[:3]))+list(row[3:]))
                f.flush()
            if (i+1)%4==0:
                print('completed',i+1,'last losses',batch[-1,:,7],flush=True)
        for i,batch in enumerate(results):record(i,batch)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for i,batch in enumerate(pool.map(run,range(base+initial,base+args.seeds)),initial):
                record(i,batch)
                results.append(batch)
        if args.save:f.close()
        data=np.array(results)
        print('max abs normalization change, log error, |c|',abs(data[:,:,:,11:]).max(axis=(0,1,2)))
        table=[]
        for case in range(3):
            print('case',case)
            print('N, matched per cell, se, host per cell, se, mean power, se, |mean t|, complex se')
            for level in range(data.shape[1]):
                n=int(data[0,level,case,2])
                Lm,Lh,re,im=data[:,level,case,7:11].T
                T=np.exp(-2*Lh)
                x=np.stack((Lm/n,Lh/n,T,re+1j*im))
                mean=x.mean(axis=1)
                se=x.std(axis=1,ddof=1)/np.sqrt(args.seeds)
                assert abs(mean[3])**2<=mean[2].real+1e-11
                fields0=[float(v) for pair in zip(abs(mean),se) for v in pair]
                table.append([case,n,*fields0,mean[3].real,mean[3].imag,pred[case]])
                if n>=2**19:print('%10d  %.7g %.4g  %.7g %.4g  %.7g %.4g  %.7g %.4g'%(n,*fields0))
        if args.save:
            with open(args.save+'_summary.csv','w',newline='') as fp:
                writer=csv.writer(fp)
                writer.writerow('case cells matched se host se_host power se_power amp se_complex re im leading'.split())
                writer.writerows(table)
        print('All streaming checks passed.')
if __name__=='__main__':main()
