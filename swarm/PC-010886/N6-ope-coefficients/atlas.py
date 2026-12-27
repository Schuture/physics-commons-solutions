"""Exact covers and lists of proof obligations. No solver or sample grid."""
from collections import defaultdict
from fractions import Fraction as F
import multiprocessing as mp
import time
import json
from radial import require, block_jets, levels
from paired import table,tables,build_table
from paving import read, rectangle, inflate, cover, within
from targets import verify_alpha
from continuum import odd_levels

GAP=F(11,2)
FREE=F(3)


def batch_row(task):
    row,mode,bounds,*parameters=task
    box=rectangle(row[:4])
    params,cols=row[4:]
    if params[2]==0:
        cols=inflate(params[0],cols)
    return verify_alpha(box,mode,bounds,params,cols,*parameters)


def run_one(item):
    label,job=item
    try:
        return batch_row(job)
    except Exception as ex:
        raise ArithmeticError((label,job[0][:5],str(ex))) from ex


def make_table(key):
    v=build_table(key)
    block_jets.cache_clear()
    levels.cache_clear()
    return key,v


def warm(params,workers=1,same=False):
    """Prepare block data on this run only. Read no external block cache."""
    L,ke,ko,He,Ho=params
    def main_inputs():
        for ell in sorted({0,2}|set(range(0,He-1,2))):
            block_jets(L,ell,ke,False)
            if L>=17:
                from smalllegs import compressed
                compressed(L,ell,ke)
        if ko:
            block_jets(L,0,ko,True)
            block_jets(L,0,ko,True,True)
            if Ho>3:table(L,ko,0)
    if L>=17:
        from smalllegs import compressed
        compressed(L,None,None)
    from radial import angular
    angular(L)
    keys=[(L,odd_levels(Ho,ko,ell),ell) for ell in range(1,Ho-1)] if ko and not same else []
    if keys and workers>=3:
        # There is useful work for the parent as well. Leave it one core.
        with mp.get_context('fork').Pool(workers-1) as pool:
            work=pool.imap_unordered(make_table,keys)
            main_inputs()
            for key,value in work:
                tables[key]=value
    else:
        main_inputs()
        for key in keys:
            table(*key)


def replay(jobs,workers,plans=()):
    require(1<=workers<=8,'worker count out of range')
    groups=defaultdict(list)
    seen=set()
    for item in jobs:
        row,mode,bounds,spin2=item[1]
        # Covering a narrower frame can reuse a rectangle exactly.
        # Keep the full rational conditions and the continuum hypothesis
        # in the key, so only identical tests are omitted.
        key=(json.dumps(row),mode,bounds,spin2)
        if key in seen:
            continue
        seen.add(key)
        groups[tuple(row[4][:5])].append(item)
    # Selected rows will also contribute to combinations of their low
    # polynomials on a common subrectangle. Keep all the separate sign tests.
    from envelope import work
    extras=defaultdict(list)
    results={}
    for plan in plans:
        for task in plan.tasks:
            extras[tuple(task[1][4][:5])].append(task)
    t0=time.monotonic()
    totals=[0]*4
    # Process neighbors together, with the highest order warmed first.
    def cluster(key):
        L,ke,ko,He,Ho=key
        if ko and L>=25:
            if 43<=L<=51:
                # The three largest orders are four units apart.
                return 1,3
            return 1,(L-25)//6
        return 0,key
    last=None
    for key,rows in sorted(groups.items(),key=lambda x:(cluster(x[0]),-x[0][0])):
        same=last==cluster(key)
        if not same:
            tables.clear()
            last=cluster(key)
        start=time.monotonic()
        requests=extras.pop(key,[])
        if workers==1 or (len(rows)==1 and key[2]==0):
            counts=list(map(run_one,rows))
            results.update(map(work,requests))
        else:
            warm(key,workers,same=same)
            if len(rows)==1 and not requests:
                counts=[run_one(rows[0])]
            else:
                with mp.get_context('fork').Pool(min(workers,len(rows)+len(requests))) as pool:
                    pending=pool.map_async(run_one,rows,chunksize=1)
                    if requests:results.update(pool.map(work,requests,chunksize=1))
                    counts=pending.get()
        totals=[a+sum(col) for a,col in zip(totals,zip(*counts))]
        from separable import both
        from smalllegs import compressed
        compressed.cache_clear()
        both.cache_clear()
        for L,k,j in list(tables):
            if j==0:del tables[L,k,j]
        block_jets.cache_clear()
        levels.cache_clear()
        print('PASS orders',key,'rows',len(rows),'seconds',round(time.monotonic()-start,1),flush=True)
    tables.clear()
    require(not extras,'missing orders')
    for plan in plans:plan.check(results)
    print('PASS',len(jobs),'obligations',len(seen),'distinct rows','counts',totals,
          'seconds',round(time.monotonic()-t0,1),flush=True)


class Proof:
    """Certificates are added in logical order. All obligations must pass.

    Exclusions may use only previously established OPE bounds. A new pair
    of epsilon bounds may use sigma bounds established on the same domain.
    """
    def __init__(self,jobs,box,threshold):
        self.jobs=jobs
        self.start=len(jobs)
        self.x_window=box[:2]
        self.box=box
        self.threshold=threshold
        self.bounds=None
        self.stress_limits=None

    def schedule(self,label,row,mode,bounds):
        self.jobs.append((label,(row,mode,bounds,self.threshold)))

    def need_scalar(self):
        """Cover the starting x interval using single-correlator tests only.
        If no relevant scalar appears, its contribution is simply omitted.
        """
        a,b=self.x_window
        strips=sorted(rectangle(row[:4])[:2] for _,(row,m,_,_) in self.jobs[self.start:]
                      if m=='exclude' and row[4][2]==0 and F(row[3])==3)
        edge=a
        for x,y in strips:
            if x>edge:
                break
            edge=max(edge,y)
        require(edge>=b,'missing one-correlator test for absence of epsilon')
        print('COVER no epsilon',len(strips),'single-correlator tiles',flush=True)

    def shrink(self,name,smaller,use_t=False):
        if use_t:
            require(self.bounds is not None,'no preceding sigma bounds')
        require(within(smaller,self.box),'frame nesting')
        rects=[smaller]
        for i,row in enumerate(read(name)):
            rects.append(rectangle(row[:4]))
            m='exclude'
            if use_t and row[4][2]:
                m='box' if use_t=='box' else 'discard'
            self.schedule((name,i),row,m,None if m=='exclude' else self.bounds)
        n=cover(self.box,rects)
        print('COVER',name,len(rects)-1,'tiles',n,'strips',flush=True)
        self.box=smaller

    def ope(self,name,limits,rows=None):
        rows=read(name) if rows is None else rows
        require(limits[0]>0 and limits[2]>0 and limits[0]<limits[1] and limits[2]<limits[3],
                'invalid OPE claim')
        for mode in ('slo','sup','elo','eup'):
            row=rows[mode]
            require(within(self.box,rectangle(row[:4])),'missing OPE coverage')
            self.schedule((name,mode),row,mode,limits)
        self.bounds=limits

    def charge(self,name,limits):
        """Bound c_T / c_B from the preceding OPE rectangle, for the gap proof."""
        require(self.threshold==GAP and self.bounds is not None,'missing hypotheses')
        require(len(limits)==2 and 0<limits[0]<limits[1],'invalid Ward limits')
        rows=read(name)
        for mode in ('clo','cup'):
            row=rows[mode]
            require(within(self.box,rectangle(row[:4])),'missing Ward coverage')
            self.schedule((name,mode),row,mode,self.bounds+limits)
        self.stress_limits=limits

    def refine(self,name,limits,charge=False):
        """Use the previous positive OPE box to prove one or more tighter limits."""
        require(self.bounds is not None and within(limits,self.bounds),'OPE nesting')
        require(0<limits[0]<limits[1] and 0<limits[2]<limits[3],'OPE range')
        if charge:
            require(self.stress_limits is not None,'no preceding Ward bounds')
        rows=read(name)
        for i,(old,new) in enumerate(zip(self.bounds,limits)):
            if old==new:continue
            row=rows[str(i)]
            require(within(self.box,rectangle(row[:4])),'missing OPE coverage')
            unwanted=list(self.bounds)
            unwanted[i^1]=new
            if charge:
                self.schedule((name,i),row,'cbox',tuple(unwanted)+self.stress_limits)
            else:
                self.schedule((name,i),row,'box',tuple(unwanted))
        self.bounds=limits

    def planes(self,name,claims):
        """Prove direction dot (x,y,t,u) < bound for each row independently."""
        rows=read(name)
        require(self.bounds is not None and len(rows)==len(claims),'affine count')
        for i,(row,claim) in enumerate(zip(rows,claims)):
            require(within(self.box,rectangle(row[:4])),'missing plane coverage')
            self.schedule((name,i),row,'affine',self.box+self.bounds+tuple(claim))

    def dimensions(self,name,smaller):
        """Obtain dimension endpoints by supporting planes of the joint region."""
        require(within(smaller,self.box),'dimension nesting')
        claims=[]
        for k,(old,new) in enumerate(zip(self.box,smaller)):
            if old==new:continue
            sign=1 if k%2 else -1
            w=[F(0)]*4
            w[k//2]=F(sign)
            claims.append((*w,sign*new))
        self.planes(name,claims)
        self.box=smaller
