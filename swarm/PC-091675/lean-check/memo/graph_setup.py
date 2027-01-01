"""Load the same DAG with the two halves of ClockProfileIdentity in parallel."""
import graph as g
import graphlib
from pathlib import Path
def split():
    for m in ('FastIdentity','LinearIdentity','QS.Proofs.ClockProfileIdentity'):
        p=g.here/'split'/Path(m.replace('.','/')).with_suffix('.lean')
        g.source[m]=p
        d=p.read_bytes()
        g.deps[m]={k.decode() for k in g.pat.findall(d)}
        g.sizes[m]=len(d)
        g.dec[m]=d.count(b'decide +kernel')
    g.topo=list(graphlib.TopologicalSorter(g.deps).static_order())
    g.upstream.cache_clear()
    return set((g.here/'memo/plan.txt').read_text().split())
