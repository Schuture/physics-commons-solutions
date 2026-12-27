"""Prepare a fresh sandbox for reproducing numerical searches.
Creates a working copy. No solver output is trusted by the proof.
"""
import argparse
from pathlib import Path
from shutil import copyfile,copytree
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent
SUB=HERE.parent

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path,help='fresh destination')
    args=p.parse_args()
    root=args.directory.resolve()
    root.mkdir(parents=True)
    with ZipFile(HERE/'search.zip') as archive:
        for name in archive.namelist():
            if not name.startswith('.tmp/') or '..' in Path(name).parts:
                raise ValueError(name)
            archive.extract(name,root)
    sub=root/'submission'
    sub.mkdir()
    for pat in ('*.py','*.json','NOTES.md'):
        for path in SUB.glob(pat):
            copyfile(path,sub/path.name)
    for d in ('certificates','diagnostics'):
        copytree(SUB/d,sub/d)
    n=0
    # Several script snapshots address data next to the script. Supply
    # complete data from the delivery, prioritizing any historical files.
    for p in sorted((root/'.tmp').glob('*/paving.py'))+sorted((root/'.tmp').glob('stage*/submission/paving.py')):
        base=p.parent
        for d in ('certificates','diagnostics'):
            if not (base/d).exists():
                (base/d).symlink_to(sub/d,target_is_directory=True)
            else:
                for a in (sub/d).glob('*.json'):
                    b=base/d/a.name
                    if not b.exists():b.symlink_to(a)
        for f in ('coarse.json','level2.json','chart12.json','ngchart12.json'):
            if not (base/f).exists():(base/f).symlink_to(sub/f)
        n+=1
    print('Ready,',n,'script directories linked to certificate data')
    print('Search directory is .tmp/work in the new destination')
if __name__=='__main__':main()
