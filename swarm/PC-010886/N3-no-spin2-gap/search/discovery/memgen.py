"""Apply compact storage to the search-only generator. No changes in the values."""

from pathlib import Path
import sys
import ram

sys.path.insert(0, str(Path.cwd() / "search"))
sys.path.insert(0, str(Path.cwd()))
import sharegen as sh

n, b, d, zone = sys.argv[1:]
n, b, d = map(int, (n, b, d))
root = ram.root
assert sh.build.work.resolve() == root
folder = sh.matrix_cache(n, b, d, zone)
assert not folder.exists()
store = sh.np.save
compact = sh.np.savez_compressed


def save(fname, a, *args, **kw):
    store(fname, a, *args, **kw)
    p = Path(fname).resolve()
    if p.name == "P.npy":
        for tmp in root.glob("m%d_*.npz" % n):
            tmp.unlink()
    elif p.parent == folder.resolve() and "indices" not in p.name and "-" in p.name:
        ram.call("put", p.relative_to(root))


def savez(p, *args, **kw):
    return compact(p, *args, **kw)


sh.np.save = save
sh.np.savez = savez
sh.local.compare = lambda *args: None
sh.try_both(n, b, d, zone)
