"""Index only. Reads the saved outcomes, makes no assertion about their validity."""
import json
from pathlib import Path
base=Path(__file__).resolve().parent
cover={p.read_bytes() for p in (base.parent/'rows').glob('*.json')}
print('path\ta\tb\torder\tM\tL\tin final cover\tlog (for review only)')
for f in sorted(base.glob('**/*.json')):
    b=f.read_bytes()
    r=json.loads(b)
    M=r['M']
    log=f.with_suffix('.test')
    if not log.is_file():
        log=f.with_name('test'+f.stem.removeprefix('solve')+'.txt')
    if not log.is_file():
        status='untested'
    else:
        lines=log.read_text().splitlines()
        status='complete' if lines[-1].startswith('PASS') else next((t for t in lines if t.startswith('Box ')),lines[-1])
    print(f.relative_to(base),r['a'],r['b'],r['k'],M,r.get('L',4*M+8),b in cover,status,sep='\t')
