"""Connect the fresh-path stopping records, exact input arrays and top tables.
The original observations were recorded separately. This is a consistency
check on these data, not evidence of a simulation's prior history.
"""
from pathlib import Path
import csv
import hashlib
import json
import numpy as np
from fractions import Fraction

def digest(x):
    a=np.ascontiguousarray(x)
    return hashlib.sha256(a.dtype.str.encode()+str(a.shape).encode()+a.tobytes()).hexdigest()

def tie(row,U,rows):
    m=int(row['m'])
    if rows.shape!=(2**m,int(row['N'])+1) or U.shape!=(m,m):
        raise ValueError("Inconsistent sizes")
    if rows.dtype!=np.dtype('<f8') or U.dtype!=np.dtype('<c16') or not np.isfinite(rows).all() or np.any(rows<0):
        raise ValueError("Array type or range")
    sums=np.array([max(2.**(-m*m),float(x.sum())) for x in rows])
    return dict(frame=digest(U),rows=digest(rows),sums=digest(sums))

def key(row):
    return "m%d_a%d_r%d"%(int(row["m"]),int(float(row["alpha"])*1000),int(row["rep"]))

def records(folder,check_audit=False):
    out={}
    with (folder/"fresh.csv").open() as f, np.load(folder/"frames.npz",allow_pickle=False) as frames, np.load(folder/"top.npz",allow_pickle=False) as top:
        for row in csv.DictReader(f):
            k=key(row)
            if k in out:
                raise ValueError("Non-unique case")
            u=frames["m%d_rep%d"%(int(row['m']),int(row['rep']))]
            hashes=tie(row,u,top[k])
            if 'frame' in row and any(row[t]!=h for t,h in hashes.items()):
                raise ValueError("Top inputs differ from the simulation: "+k)
            out[k]={**row,**hashes}
        if set(out)!=set(top.files) or len(out)!=42:
            raise ValueError("Unexpected grid")
    if check_audit:
        with (folder/'top_audit.csv').open() as f:
            other=list(csv.DictReader(f))
        if len(other)!=len(out) or {key(x) for x in other}!=set(out):
            raise ValueError("Unexpected endpoint records")
        for audit in other:
            orig=out[key(audit)]
            if any(orig[t]!=audit[t] for t in ['m','rep','alpha','nu','k','attempts','hits']):
                raise ValueError("Counts/parameters mismatch")
            for t in ['click','joint']:
                lo,hi=t+'_lo',t+'_hi'
                if not (Fraction(orig[lo]) <= Fraction(audit[lo]) <= Fraction(audit[hi]) <= Fraction(orig[hi])):
                    raise ValueError("Interval containment")
    return out

def verify(folder,check_audit=True):
    actual=records(folder,check_audit)
    if json.loads((folder/'bindings.json').read_text())!=actual:
        raise ValueError("Fresh path input or stopping record mismatch")
    print("42 frame, top table, scalar weight and stopping record bindings checked")
    if check_audit: print("84 endpoint intervals nested")
    return actual

if __name__=="__main__":
    verify(Path(__file__).resolve().parents[1]/'data')
