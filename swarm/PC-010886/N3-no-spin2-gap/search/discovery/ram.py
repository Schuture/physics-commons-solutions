"""In-memory storage only for local numerical work. Run from the workspace root."""

from pathlib import Path
from multiprocessing import reduction
import os, sys, mmap, ctypes, socket, shutil, json

root = Path(__file__).resolve().parent / "cache"
sock = str(root.parent / "arrays.sock")


def call(op, path=""):
    with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as s:
        s.connect(sock)
        s.sendall((op + " " + str(path) + "\n").encode())
        text = s.recv(2048)
        if not text.startswith(b"OK"):
            raise ValueError(text)
        if op == "get":
            s.sendall(b"!")
            fd = reduction.recv_handle(s)
            try:
                return mmap.mmap(fd, 0, access=mmap.ACCESS_READ)
            finally:
                os.close(fd)
        return text[2:].decode()


def main():
    os.umask(0o077)
    mem = ctypes.CDLL(None, use_errno=True).memfd_create
    mem.argtypes = ctypes.c_char_p, ctypes.c_uint
    mem.restype = ctypes.c_int
    bank = {}
    with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as s:
        s.bind(sock)
        s.listen(20)
        print("ready", flush=True)
        while True:
            c, _ = s.accept()
            with c:
                try:
                    line = c.recv(1280).decode().rstrip("\n")
                    op, name = line.split(" ", 1)
                    assert ".." not in name and not name.startswith("/")
                    if op == "stop":
                        c.sendall(b"OK")
                        break
                    if op == "ls":
                        info = {}
                        for k, h in bank.items():
                            i = k.split("/")[0]
                            info[i] = info.get(i, 0) + os.fstat(h.fileno()).st_size
                        c.sendall(b"OK" + json.dumps(info).encode())
                    elif op == "put":
                        path = root / name
                        assert path.resolve().is_relative_to(root) and path.suffix in [".npy", ".pkl"]
                        assert name not in bank
                        fd = mem(b"array", 1)
                        assert fd >= 0
                        h = os.fdopen(fd, "w+b")
                        with path.open("rb") as src:
                            shutil.copyfileobj(src, h, 1 << 20)
                        h.flush()
                        assert h.tell() == path.stat().st_size
                        bank[name] = h
                        path.unlink()
                        c.sendall(b"OK")
                    elif op == "get":
                        h = bank[name]
                        c.sendall(b"OK")
                        if c.recv(1) == b"!":
                            reduction.send_handle(c, h.fileno(), 0)
                    elif op == "drop":
                        for k in list(bank):
                            if k.startswith(name):
                                bank.pop(k).close()
                        c.sendall(b"OK")
                    else:
                        raise ValueError(op)
                except Exception as e:
                    print("error", e, flush=True)
                    try:
                        c.sendall(repr(e).encode())
                    except OSError:
                        pass
    os.unlink(sock)


def ramload(file):
    import numpy as np
    from numpy.lib import format as fmt

    path = Path(file)
    name = path.resolve().relative_to(root)
    data = call("get", name)
    version = fmt.read_magic(data)
    shape, fortran, dtype = fmt._read_array_header(data, version)
    assert not dtype.hasobject
    return np.ndarray(shape, dtype, buffer=data, offset=data.tell(), order="F" if fortran else "C")


def install():
    import numpy as np

    default = np.load

    def new(path, *a, **kw):
        if isinstance(path, (str, Path)) and str(path).endswith(".npy") and not Path(path).is_file():
            return ramload(path)
        return default(path, *a, **kw)

    np.load = new


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "serve":
        main()
    elif cmd == "put":
        for tag in sys.argv[2:]:
            path = root / tag
            for f in sorted(path.glob("*.npy")) if path.is_dir() else [path]:
                if (
                    f.is_file()
                    and f.name not in ("P.npy", "Z_s.npy", "Z_e.npy")
                    and "indices" not in f.name
                ):
                    call("put", f.relative_to(root))
        print(call("ls"))
    elif cmd == "run":
        import runpy

        sys.path.insert(0, str(Path.cwd() / "search"))
        sys.path.insert(0, str(Path.cwd()))
        install()
        sys.argv = sys.argv[2:]
        runpy.run_path(sys.argv[0], run_name="__main__")
    else:
        print(call(cmd, *sys.argv[2:]))
