#!/usr/bin/env python3
"""Optional instrumented replay for the legacy expression-map audit.

The new proof does not import this script or use the old binary64 signs.
The historical C++ program is read only after a SHA256 check. A temporary
copy emits a line for each accepted leaf and counts the optional operations.
"""
import os
from pathlib import Path
import subprocess as sub
from collections import Counter
import re
from hashlib import sha256
from audit import audit, require

EXPECTED='92fa91106fcfae1c7ae26221e29175020ff1e62a3710b7437c928db70ab8c2de'

def instrument(raw):
    require(sha256(raw).hexdigest()==EXPECTED, 'wrong version')
    source=raw.decode()
    def edit(a,b):
        nonlocal source
        require(source.count(a)==1, f"marker {a!r}")
        source=source.replace(a,b)
    edit("struct Row{", """
static FILE *sink;
struct Trace{
    int kept=0, nder=0, irregular=0, shortened=0, cancelled=0, lowered=0,
        zero_ratio=0, weak=0, scaled=0, tangent=0, direct=0, used=0;
};
static thread_local Trace rec;
struct Row{""")
    edit("if(r.hi()>=.98)return T(max(0.,H.lo()));",
         "if(r.hi()>=.98){rec.weak=1;return T(max(0.,H.lo()));}")
    edit("Stats calc(const Domain& c,T y){","Stats calc(const Domain& c,T y){ rec=Trace{};")
    edit("else cm=T::hull(0,(W*.5/v).hi());",
         "else {rec.irregular=1;cm=T::hull(0,(W*.5/v).hi());}")
    edit("else if(!irregular&&wm.lo()>1.e-10)\n   UDs=",
         "else if(!irregular&&wm.lo()>1.e-10){rec.cancelled=1;\n   UDs=")
    edit("else UDs=-D*a*e*(R+v*cp)*(R-v*cm);",
         "}else{rec.shortened=1;UDs=-D*a*e*(R+v*cp)*(R-v*cm);}")
    edit("if(t.lo()>.04){","if(t.lo()>.04){rec.direct=1;")
    edit("double l=clamp((w*v).lo(),0.,.9999);","rec.lowered=1;double l=clamp((w*v).lo(),0.,.9999);")
    edit("T r=(D.lo()>0)?r0*t*v2/D:T(0);",
         "T r=(D.lo()>0)?r0*t*v2/D:(rec.zero_ratio=1,T(0));")
    edit("if(cmin.lo()>0)extra=", "if(cmin.lo()>0)rec.tangent=1,extra=")
    edit("if(add.hi()<extra.hi())extra=add;","if(add.hi()<extra.hi())rec.tangent=2,extra=add;")
    edit("if(scaled){","if(scaled){rec.scaled=1;")
    edit("if(u0.lo()>0||u0.r<.002)V0=V0-u0;","if(u0.lo()>0||u0.r<.002){++rec.kept;V0=V0-u0;}")
    edit("if((t+s.extra).hi()<t.hi())t=t+s.extra;",
         "if((t+s.extra).hi()<t.hi()){rec.used=rec.tangent;t=t+s.extra;}")
    edit("counts.worst=max(counts.worst,x);",r"""
       fprintf(sink,"%d %d %c%s%s%s %d %a %a %a %a %a %a %a %a %a %d %d %d %d %d\n",
          side?(c<1./64?2:1):0,j-12,rec.scaled?'S':rec.direct?'F':'D',rec.irregular?"R":"",
          rec.shortened?"U":"",rec.used==1?"J":rec.used==2?"T":"",s.n,double(n*rep),a,b,c,d,e,f,x,x,
          rec.kept,rec.cancelled,rec.lowered,rec.zero_ratio,rec.weak);
       counts.worst=max(counts.worst,x);""")
    edit("return main+main2+extra+meas+", "rec.nder=rows.size();return main+main2+extra+meas+")
    edit("max0=max(max0,u);",r"""
   fprintf(sink,"3 0 C %d %a %a %a %a %a %a %a %a %a 0 0 0 0 0\n",
       2*rec.nder,40.,double(i)/N,double(i+1)/N,double(j)/(64*B),double(j+1)/(64*B),
       double(k)/(32*C),double(k+1)/(32*C),u,w);
   max0=max(max0,u);""")
    edit("int main(){",'int main(){sink=fopen("archive-leaves.txt","w");if(!sink)abort();')
    edit("return fail?1:0;", "if(fclose(sink))abort();return fail?1:0;")
    return source

def comparable(text):
    return re.sub(r' elapsed [0-9.]+s','',text).strip()

def main():
    old=Path('files/repair/code').resolve()
    work=Path('.tmp/w3/legacy').resolve()
    work.mkdir(parents=True,exist_ok=True)
    src=instrument((old/'certify.cpp').read_bytes())
    (work/'instrumented.cpp').write_text(src)
    env=dict(os.environ,TMPDIR=str(work),OMP_DYNAMIC='false')
    env.setdefault('OMP_NUM_THREADS','8')
    sub.run(['g++','-O3','-std=c++17','-fopenmp','-ffp-contract=off',
             '-fno-fast-math','-fno-math-errno','-march=native','instrumented.cpp',
             '-o','instrumented'],cwd=work,check=True,env=env)
    proc=sub.run(['./instrumented'],cwd=work,check=True,text=True,env=env,stdout=sub.PIPE)
    (work/'replay.log').write_text(proc.stdout)
    require(comparable(proc.stdout)==comparable((old/'certify.txt').read_text()),'archived counts or signs differ')
    print('All counters and hexadecimal bounds match the archived run.')
    print(comparable(proc.stdout))
    totals=Counter()
    accepted=0
    samples=[[] for i in range(4)]
    with (work/'archive-leaves.txt').open() as lines:
        for line in lines:
            row=line.split()
            require(len(row)==18,'trace field count')
            g=int(row[0])
            samples[g].append(" ".join(row[:13])+"\n")
            for key,number in zip(('loss panels','prefactor t cancelled','lowered argument','D unresolved','weak divided difference'),row[13:]):
                totals[(g,key)]+=int(number)
    for g,rows in enumerate(samples):
        path=work/f"old{g}.tsv"
        # Dynamic scheduling produces arbitrary order, sort before reporting.
        path.write_text("".join(sorted(rows)))
        _,panels,_,_=audit(g,path,legacy=True)
        if g<3:
            accepted+=panels
            print("  optional operations", {k:v for (j,k),v in sorted(totals.items()) if j==g})
    print("accepted ordinary panels",accepted)
    print("PASS archived coverage and thresholds")
if __name__=='__main__':
    main()
