"""Replay all seven sample cases and check the bindings against controlled changes."""
from pathlib import Path
import sys, shutil, tempfile, os, json

package=Path(__file__).resolve().parents[1]/'numerical'
data=package/'data'
sys.path.insert(0,str(package/'code'))
os.environ["W7_FRAMES"]=str(data/'frames.npz')
from examples import examples
import bindings

if not __debug__:
    raise RuntimeError('Assertions are required')
recorded=json.loads((data/'examples.json').read_text())
results=examples()
assert results==recorded
print('All 21 end-to-end examples, including attempt counts, agree.')
pairs=bindings.verify(data)
with tempfile.TemporaryDirectory() as name:
    d=Path(name)
    for f in ('fresh.csv','top_audit.csv','frames.npz','top.npz'):
        shutil.copyfile(data/f,d/f)
    proxy=d/'bindings.json'
    row=next(iter(pairs.values()))
    for field in ('rows','frame','sums','attempts','hits'):
        before=row[field]
        row[field]=('0' if before[0]!='0' else '1')+before[1:]
        proxy.write_text(json.dumps(pairs))
        try:
            bindings.verify(d)
        except ValueError as err:
            assert str(err)=='Fresh path input or stopping record mismatch'
            print('Detected change to',field)
        else:
            raise AssertionError(field)
        finally:
            row[field]=before
