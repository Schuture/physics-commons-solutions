#!/usr/bin/env python3
"""Negative tests for the independent tiling audit using equal-volume boxes."""
from pathlib import Path
from tempfile import TemporaryDirectory
from audit import audit, require

def main():
    root=Path(__file__).parent/'outputs'
    lines=(root/'group3.tsv').read_text().splitlines(keepends=True)
    def altered(i,value):
        items=lines[0].split()
        items[i]=value
        return [' '.join(items)+'\n']+lines[1:]
    require(lines[0].split()[1]==lines[1].split()[1]=='0','expected two full roots')
    scratch=Path('.tmp')
    scratch.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=scratch) as work:
        path=Path(work)/'mutation.txt'
        for title,data in [
            ('delete one',lines[:-1]),('duplicate one',lines+[lines[0]]),
            ('equal-volume gap and excess', [lines[1]]+lines[1:]),
            ('first partial zero',altered(11,'0x0p+0')),
            ('second partial positive',altered(12,'0x1p-30')),
            ('wrong depth',altered(1,'1'))]:
            path.write_text(''.join(data))
            try:
                audit(3,path,report=False)
            except ValueError as exc:
                if title=='equal-volume gap and excess':
                    require('unmatched signed corner' in str(exc),'corner check not reached')
                print("REJECTED",title)
            else:
                raise ValueError(f"undetected mutation {title}")
    print("PASS")
if __name__=='__main__':
    main()
