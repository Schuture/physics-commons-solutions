"""Optional exact-file comparison of the submitted data and a reproduction.
Use after reproduce.sh all, or point at the output of a single stage with
--subset. Differences across machines, compilers and libraries are possible.
A match verifies reproduction of those files, never the analytic results.
"""
import argparse
import csv
from pathlib import Path

base=Path(__file__).resolve().parent.parent

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("path",type=Path,help="reproduction directory")
    ap.add_argument("--subset",action="store_true",help="compare only the regenerated files")
    ap.add_argument("--prefix",type=Path,help="optional independently regenerated prefix of long_line_raw.csv")
    args=ap.parse_args()
    bad=[]
    checked=0
    for ref,sub in (("data",""),("figures","figures")):
        files=sorted(x for x in (base/ref).iterdir() if x.suffix in {".csv",".png",".txt"})
        count=0
        for ref_file in files:
            repro=args.path/sub/ref_file.name
            if not repro.is_file():
                if not args.subset:bad.append("missing "+ref_file.name)
                continue
            count+=1
            if ref_file.read_bytes()!=repro.read_bytes():
                bad.append("different "+ref_file.name)
        checked+=count
        print(ref,"files compared",count,"of",len(files))
    if not checked:bad.append("nothing to compare")
    if args.prefix:
        tab=base/"data"/"long_line_raw.csv"
        prefix=args.prefix.read_bytes()
        if not prefix.endswith(b"\n") or not tab.read_bytes().startswith(prefix):
            bad.append("different long_line_raw.csv prefix")
        rows=list(csv.DictReader(prefix.decode("ascii").splitlines()))
        seeds=sorted(set(row['seed'] for row in rows))
        counts=[max(int(row["cells"]) for row in rows if row["seed"]==seed) for seed in seeds]
        print("prefix data rows",len(rows),"seeds",len(seeds),"shortest stream",min(counts,default=0))
        if not seeds:bad.append("empty prefix")
    if bad:
        raise SystemExit("\n".join(bad))
    print("All compared bytes match.")
if __name__=="__main__":
    main()
