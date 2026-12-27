"""Create the supplementary search archive from the working directories.
The delivered ZIP is already built. This is independent of verification.
No virtual environments, caches, bytecode or downloads of others' work.
"""
from pathlib import Path
import zipfile
import argparse
from collections import Counter

HERE=Path(__file__).resolve().parent
SUB=HERE.parent

def entries(root):
    tmp=root/'.tmp'
    for folder in sorted(tmp.iterdir()):
        name=folder.name
        if folder.is_file():
            if folder.suffix=='.py' or folder.name in ('guide.txt','projection.md','audit_note.md','spot.md'):
                yield folder
            continue
        if name=='refs':
            yield from sorted(folder.glob('*.sh'))
            continue
        if name=='package':
            yield folder/'provenance.py'
            yield folder/'source6.log'
            continue
        if name.startswith('stage'):
            parent=folder/'submission'
            # Retain source snapshots and outputs of trial replays, including
            # the superseded claims. Verification uses none of these files.
            for p in sorted(parent.glob('*')):
                if p.is_file() and (p.suffix=='.py' or p.name.startswith(('replay','timer')) or p.name=='result.json'):
                    yield p
            for p in sorted((parent/'certificates').glob('*.json')):
                q=SUB/'certificates'/p.name
                if not q.exists() or q.read_bytes()!=p.read_bytes():
                    yield p
            continue
        if name=='work':
            yield from sorted((folder/'cache'/'T1').glob('*.json'))
        for p in sorted(folder.iterdir()):
            if p.is_symlink() or not p.is_file():continue
            if p.suffix in ('.py','.sh','.log','.json','.patch') or p.name in ('pf11.txt','previousverify.txt'):
                yield p

def package(root,archive):
    counts=Counter()
    with zipfile.ZipFile(archive,'w') as z:
        for p in sorted(entries(root)):
            rel=p.relative_to(root).as_posix()
            meta=zipfile.ZipInfo(rel,date_time=(2026,12,26,0,0,0))
            meta.external_attr=0o100644<<16
            z.writestr(meta,p.read_bytes(),compress_type=zipfile.ZIP_DEFLATED,compresslevel=6)
            counts[p.suffix]+=1
    with zipfile.ZipFile(archive) as z:
        bad=z.testzip()
        if bad is not None:raise RuntimeError(bad)
        print('Search data and historical scripts',sum(counts.values()),dict(counts))
        print('Checked ZIP',archive.stat().st_size,'bytes')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',nargs='?',type=Path,default=SUB.parent)
    parser.add_argument('archive',nargs='?',type=Path,default=HERE/'search.zip')
    args=parser.parse_args()
    package(args.root,args.archive)
