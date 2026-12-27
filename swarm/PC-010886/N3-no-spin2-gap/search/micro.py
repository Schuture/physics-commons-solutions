"""Refine remaining strips with the stabilized solver."""

from precision import *


def tasks(R, n):
    tg = ints(0.5, 0.56, 0.51805, 0.5185, 1.4112, 1.416)
    for B in gaps(tg, R):
        s, t, e, f = B
        if s >= 51850000:
            for b in subboxes(B, 3000, 32000):
                yield b, n
        else:
            for b in subboxes(B, 12500, 89000):
                yield b, n


def smaller(B, n, tag, meta):
    if max(B[1] - B[0], (B[3] - B[2]) / 7) < 2600:
        return []
    return [(b, n) for b in D.splitbox(B)]


if __name__ == "__main__":
    folder, cores, n, *files = sys.argv[1:]
    jobs = list(tasks(read(files), int(n)))
    print("initial", jobs, flush=True)
    D.run(folder, int(cores), jobs, smaller, ns=[int(n)], func=hard)
