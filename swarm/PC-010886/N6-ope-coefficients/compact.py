"""Exact packed multiplication and integer enclosures for long jet dot products."""
from radial import require, transpose, mul
from positive import UNIT,SQ

def encode(B,a):
    """Represent a fixed matrix by radix encodings of the rows.
    a is an upper bound on each multiplier-row 1-norm.
    """
    require(a>=0,'norm bound')
    n=len(B[0])
    b=max(max(map(abs,row)) for row in B)
    k=max(1,(max(a*b,b).bit_length()+8)//8)
    offset=1<<(8*k-1)
    place=int.from_bytes((1).to_bytes(k,'little')*n,'little')
    V=[int.from_bytes(b''.join((x+b).to_bytes(k,'little') for x in row),'little') for row in B]
    return V,n,k,a,b,place


def matmul(A,data):
    """Exact product of A with the encoded matrix."""
    V,n,k,a,b,place=data
    offset=1<<(8*k-1)
    out=[]
    for p in A:
        require(len(p)==len(V) and sum(map(abs,p))<=a,'encoding width')
        w=(offset-sum(p)*b)*place+sum(u*v for u,v in zip(p,V) if u)
        row=w.to_bytes(k*n,'little')
        out.append([int.from_bytes(row[i:i+k],'little')-offset for i in range(0,k*n,k)])
    return out


def packed(A,B):
    a=max(sum(map(abs,row)) for row in A)
    return matmul(A,encode(B,a))


def mixed_digits(L,ell):
    """Work harder on one block prone to cancellation. All digits have error bounds."""
    return 202 if (L,ell)==(47,36) else 126


def reduced_jets(W,digits=126):
    """Jets in columns, multiplied by UNIT, each column with a scale 2^k.
    For every column of A+B*sqrt(2), store Z,k,e such that
    |UNIT*(A+B*sqrt(2))-2^k*Z| <= e entrywise.
    """
    cols=[]
    for v,w in zip(*map(zip_columns,W)):
        p=[a*UNIT+b*SQ for a,b in zip(v,w)]
        k=max(0,max(map(abs,p)).bit_length()-digits)
        e=max(map(abs,w))+((1<<k)-1)
        cols.append(([x>>k for x in p],k,e))
    z,k,e=zip(*cols)
    V=transpose(z)
    a=len(V)<<(digits+32)
    return encode(V,a),encode([list(map(abs,r)) for r in V],a),k,e

def zip_columns(A):
    return zip(*A)

def down(odx,table,digits=126):
    """Outward lower controls of a dot product, at the original scale."""
    return both_bounds(odx,table,digits,lower_only=True)


def both_bounds(odx,table,digits=126,lower_only=False):
    """Bounds for each control, restored to their original common scale."""
    V,(E,)=odx
    Z,W,k,e=table
    largest=max(max(max(map(abs,v)) for v in V),max(E))
    q=max(0,largest.bit_length()-digits)
    B=[[x>>q for x in v] for v in V]
    r=(1<<q)-1
    # D bounds leg rounding and model error in units of 2^q.
    D=[(x+2*r)>>q for x in E]
    c=(max(sum(map(abs,v)) for v in B)+sum(D))<<q
    A=matmul(B,Z)
    R=matmul([D],W)[0]
    shift=[q+h for h in k]
    width=[(y<<s)+c*w for y,s,w in zip(R,shift,e)]
    out=[]
    for row in A:
        V=[x<<s for x,s in zip(row,shift)]
        out.append([v-u for v,u in zip(V,width)])
        if not lower_only:
            out.append([v+u for v,u in zip(V,width)])
    return out
