"""Recompute the logged MPFR bounds with the two clamps in Appendix O.
Pass the directory containing replay.cpp from the accompanying code.
Builds only in a local temporary directory, no network or code-archive changes.
"""
from pathlib import Path
import tempfile, os, shutil, subprocess, sys, gzip, argparse

def main():
    root=Path(__file__).resolve().parent
    a=argparse.ArgumentParser()
    a.add_argument("src",type=Path)
    a.add_argument("--prefix",type=Path,default=Path(sys.prefix))
    a.add_argument("--jobs",type=int,choices=range(1,5),default=2)
    a.add_argument('--part',choices=('0','1','2a','2b','2c','2d','3'),help='Only check this group or successive part of group 2')
    args=a.parse_args()
    temp=Path.cwd()/".tmp"
    temp.mkdir(exist_ok=True)
    def change(path,old,new):
        s=path.read_text()
        if s.count(old)!=1:
            raise ValueError('Expected a unique match in '+path.name+' for '+old)
        path.write_text(s.replace(old,new))
    with tempfile.TemporaryDirectory(prefix='mpfr-',dir=temp) as name:
        d=Path(name)
        for f in ('replay.cpp','bounds.hpp','optics.hpp','dual.hpp','models.hpp','mpfr_intervals.hpp'):
            shutil.copyfile(args.src/f,d/f)
        src=d/'replay.cpp'
        h=d/'bounds.hpp'
        change(h,'#include "optics.hpp"','#include "optics.hpp"\n#include <atomic>\ninline std::atomic<int> nh{0},nf{0},nhf{0};')
        change(h,'Model h;','Model h; bool usedH=false;')
        change(h,'h=Model(ldpoint(lo).lower());','''Ball hl=ldpoint(lo).lower();
        need(hl>Ball::dy(0.49),"H replacement sign");
        h=Model(maxpoint(0,hl)); ++nh; usedH=true;''')
        change(h,'f=Model(Lval(rl,1).lower());','''Ball fl=Lval(rl,1).lower();
            need(fl>Ball::dy(0.99),"L replacement sign");
            f=Model(maxpoint(0,fl)); ++nf; if (usedH) ++nhf;''')
        change(src,'if(failures)return 1;','''if(failures)return 1;
    std::cout<<"Replacements "<<nh<<" "<<nf<<" "<<nhf<<std::endl;''')
        env=dict(os.environ,TMPDIR=str(d),OMP_NUM_THREADS=str(args.jobs),OMP_DYNAMIC='FALSE',LC_ALL='C')
        cxx=os.getenv('CXX','g++')
        flags='-std=c++17 -O3 -Wall -Wextra -fopenmp -fno-fast-math -ffp-contract=off -fno-strict-aliasing -DW3_MPFR'.split()
        prefix=args.prefix.resolve()
        print(subprocess.check_output([cxx,'--version'],text=True).splitlines()[0],flush=True)
        print(' '.join(flags),'threads',args.jobs,flush=True)
        binary=d/'check'
        lib=str(prefix/'lib')
        subprocess.run([cxx,*flags,'-I'+str(prefix/'include'),str(src),'-o',str(binary),
                        '-Wl,-rpath,'+lib,'-L'+lib,'-lmpfr','-lgmp'],env=env,check=True)
        totals=[0]*3
        checked_leaves=checked_panels=0
        segments=[('0',9596,937089,(216,106,106)), ('1',6213,591809,(14,12,12)),
                  ('2a',4466,582067,(0,0,0)), ('2b',4466,878228,(0,0,0)),
                  ('2c',4466,1185132,(0,0,0)), ('2d',4464,1498147,(0,0,0)),
                  ('3',132,14487,(0,0,0))]
        for part,n,panels,expected in segments:
            if args.part and part!=args.part:
                continue
            group=int(part[0])
            file='group%d.tsv'%group
            with gzip.open(root/'w8'/'mpfr'/(file+'.gz'),'rb') as f:
                records=f.readlines()
            if group==2:
                if len(records)!=17862: raise ValueError('Incomplete group 2')
                first='abcd'.index(part[1])*4466
                print('Group 2 consecutive rows',first+1,'to',first+n,flush=True)
                records=records[first:first+n]
            if len(records)!=n or sum(int(row.split()[3]) for row in records)!=panels:
                raise ValueError('Wrong table size or panel count')
            (d/file).write_bytes(b''.join(records))
            proc=subprocess.Popen([str(binary),str(group),str(d/file)],env=env,text=True,stdout=subprocess.PIPE)
            checked=replacements=False
            for line in proc.stdout:
                print(line,end='',flush=True)
                if line.startswith('Replacements '):
                    counts=list(map(int,line.split()[1:]))
                    if tuple(counts)!=expected: raise ValueError(counts)
                    totals=[a+b for a,b in zip(totals,counts)]
                    replacements=True
                checked=checked or line.strip()==f'PASS {n} bounds, {panels} panels'
            if proc.wait() or not (checked and replacements):
                raise RuntimeError('Verification failed for group '+str(group))
            checked_leaves+=n
            checked_panels+=panels
        print('Verified',checked_leaves,'leaves and',checked_panels,'panels.')
        if args.part:
            return
        if (checked_leaves,checked_panels)!=(33803,5686959):
            raise ValueError('Unexpected certificate size')
        print('Totals for H, L and both',*totals)
        if totals!=[230,118,118]: raise ValueError('Unexpected number of replacements')
        print('All stored MPFR ceilings, modes, panel counts and lower sign tests passed.')

if __name__=='__main__':
    main()
