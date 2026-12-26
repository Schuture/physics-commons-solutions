"""Run the larger search and candidate conversion with the approximate
Newton step, with the same arguments as wide_search and generate_wide.
"""
import sys
from pathlib import Path
from neighbor_orbit import Orbit
import wide_search
wide_search.Orbit=Orbit
if __name__=='__main__':
    if sys.argv[1]=='generate':
        sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'example'))
        from generate_wide import run
        run(sys.argv[2],sys.argv[3],float(sys.argv[4]),int(sys.argv[5]))
    else:
        wide_search.run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),float(sys.argv[6]))
