from affine import *

# Compute smallest directional widths relative to s,e, then choose simple slopes.
D = V.load_data("ope.jsonl")
path = Path("../.tmp/inf34")
ids = json.loads(Path("polish.json").read_text())["supports"]
tables = [np.array(json.loads((path / f"row{i}.json").read_text()), object) for i in ids]
ms = list(models(REF, tables, V.TARGET[2:], list(V.OPE.values())))


def fit(axis, basis):
    mi = np.min(np.hstack([m[-1] for m in ms]), 1)[1:]
    h = np.max(np.hstack([m[-1] for m in ms]), 1)[1:] - mi
    b = len(basis)
    n = len(ms)
    l = len(ids)
    # minimize two heights over normalized directions
    # H_a+ sum u_j M_j(x) >= sign * (y(x)+ c.z(x))
    U = np.zeros((2 + n * l * 2 + b, 2 * n * 441))
    r = []
    for j, sign in enumerate([-1, 1]):
        for i, (_, _, _, M, Y) in enumerate(ms):
            z = j * n + i
            idx = slice(441 * z, 441 * z + 441)
            U[j, idx] = 1
            U[2 + z * l : 2 + (z + 1) * l, idx] = M
            P = (Y[1:] - mi[:, None]) / h[:, None]
            U[-b:, idx] = -sign * P[basis]
            r.append(sign * P[axis])
    goal = np.zeros(U.shape[0])
    goal[:2] = 1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t = linprog(
            goal,
            -U.T,
            -np.hstack(r),
            bounds=[(None, None)] * 2 + [(0, None)] * (2 * l * n) + [(None, None)] * b,
            options={"threads": 1},
        )
    print(axis, basis, (t.fun * h[axis]), t.x[-b:] * h[axis] / h[basis])


for i in range(2, 5):
    fit(i, [0, 1])
    fit(i, [0, 1, 3 if i == 2 else 2])
fit(1, [0])
fit(0, [1, 2, 3])
