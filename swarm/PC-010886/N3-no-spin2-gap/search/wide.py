from deep import *


def tasks(R):
    tg = ints(0.5, 0.56, 0.5177, 0.5202, 1.406, 1.428)
    for B in gaps(tg, R):
        for b in subboxes(B, 75000, 410000):
            yield b, 19


def child_wide(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 5) / UNIT
    if w < 0.00028:
        return []
    return [(b, n) for b in D.splitbox(B)]


if __name__ == "__main__":
    folder, cores, *files = sys.argv[1:]
    jobs = list(tasks(read(files)))
    print("initial", jobs, flush=True)
    D.run(folder, int(cores), jobs, child_wide, ns=[19], func=high)
