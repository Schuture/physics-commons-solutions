"""Extract only the two central cells of the stored launch-pair example."""
from pathlib import Path
import numpy as np

out=Path(__file__).resolve().parents[1]/'results'
with np.load(out/'launch_pair.npz') as f:
    m=len(f['q0_A'])//8
    q=np.array([[f['q'+t+'_'+s][3*m:5*m+1] for t in ('0','T')] for s in ('A','B')])
    np.savez_compressed(out/'receiver_windows.npz',q=q,dx=f['dx'])

