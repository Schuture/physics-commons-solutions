"""Stress the non-padded compiler deterministic output and common-grid bounds.
Separate tests of all signs, rational zeros, small gaps, changing aspect ratios.
No exact diagonalization of full outputs.
"""
from fractions import Fraction as Q
from itertools import product
from hashlib import sha256
import networkx as nx
from compile_grid import compile_instance

if not __debug__:
    raise RuntimeError("Enable assertions")


def run(w,h,weights,a,b,digest):
    (N,marks,cross,sep),k,qbits,bonds,l,r=compile_instance(w,h,weights,a,b)
    assert N%2==0 and sep>=14
    assert 0<l<r<1<<(36*k-1)
    graph=nx.Graph()
    for ((x,y),(i,j)),num in sorted(bonds.items()):
        assert abs(x-i)+abs(y-j)==1 and num>0
        graph.add_edge((x,y),(i,j),weight=int(num))
        digest.update(f"{x},{y},{i},{j} {num:x}\n".encode("ascii"))
    digest.update(f"{N} {k} {l:x} {r:x}\n".encode("ascii"))
    assert nx.is_connected(graph) and graph.number_of_nodes()==N
    assert graph.number_of_edges()==len(bonds)
    assert max(dict(graph.degree(weight='weight')).values())*6<=1<<(36*k)
    predicted=(b-a-min(b-a,1)/8)*Q(1,2**(2*sum(qbits)-len(qbits)))
    assert abs(Q(r-l,1<<(16*k))-predicted/2)<=Q(1,1<<(16*k))
    print(f"{w}x{h} N={N} marks={marks} cross={cross} k={k} gap_bits={(r-l).bit_length()}",
          flush=True)


if __name__=="__main__":
    digest=sha256()
    for s in product((-1,1),repeat=4):
        run(2,2,[Q(z,d) for z,d in zip(s,[2,3,4,5])],Q(-1,3),Q(-1,8),digest)
    run(2,2,[Q(0)]*4,Q(-1,2**30),Q(1,2**30),digest)
    for w,h in ((2,3),(3,2)):
        den=3**13
        run(w,h,[Q(u,den) for u in [3,0,-41912,11,-25,233,0]],
            Q(-73,den),Q(-72,den),digest)
    run(2,2,[Q(1,2),Q(1,7),Q(0),-Q(1,2**128)],Q(-5),Q(2),digest)
    print("batch output digest",digest.hexdigest())

