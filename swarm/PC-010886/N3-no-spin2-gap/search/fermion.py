"""Independent small-case checks of the free Majorana example in the notes.
The proof in the notes does not depend on this floating-point script.
"""

import numpy as np
from scipy.special import eval_gegenbauer
from collections import Counter

eye = np.eye(2, dtype=complex)
G = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
C = 1j * G[1]


def sl(y):
    return np.tensordot(y, G, axes=(-1, 0))


def S(x):
    return sl(x) @ C / np.linalg.norm(x) ** 3


def refl(y):
    return C.conj().T @ sl(y) / np.linalg.norm(y) ** 3


def I(y):
    return y / np.dot(y, y)


def kernel():
    rng = np.random.default_rng(357)
    err = []

    def check(A, B):
        err.append(np.max(abs(A - B)))

    for t in range(60):
        x, y = rng.normal(size=(2, 3)) * 0.17
        while np.linalg.norm(x - y) < 0.1:
            x *= 1.7
        check(-np.linalg.det(S(x - y)) * np.linalg.norm(x - y) ** 4, 1)
        check(S(x - y).T, S(x - y))
        check(refl(y).conj() @ refl(I(y)), eye)
        check(S(I(y) - I(x)), np.linalg.norm(y) * np.linalg.norm(x) * sl(y) @ S(y - x) @ sl(x).T)
        check(
            refl(y) @ S(I(y) - x),
            C.conj().T @ (eye - sl(y) @ sl(x)) @ C / (1 - 2 * x @ y + (x @ x) * (y @ y)) ** 1.5,
        )
        check(-np.linalg.det(refl(y)) * np.linalg.norm(y) ** 4, 1)
    print("largest Clifford and inversion residual", max(err))
    assert max(err) < 1e-10
    n = 64
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    eta = v @ v.T
    m = sl(v)[:, None] @ sl(v)[None, :]
    for j in range(9):
        A = eval_gegenbauer(j, 1.5, eta)[..., None, None] * eye
        if j:
            A -= eval_gegenbauer(j - 1, 1.5, eta)[..., None, None] * m
        Z = A.transpose(0, 2, 1, 3).reshape(2 * n, 2 * n)
        w = np.linalg.eigvalsh(Z)
        rank = (w > 1e-9).sum()
        print("level", j, "smallest %.3g" % w[0], "positive", rank)
        assert w[0] > -1.0e-9 and rank == 2 * j + 2


def flux():
    # Average Wick contractions against a linear solution of the Dirac equation.
    rng = np.random.default_rng(67)
    a = rng.normal(size=(3, 2)) + 1j * rng.normal(size=(3, 2))
    a -= G @ sum(G[i] @ a[i] for i in range(3)) / 3
    err = []
    A = C.conj().T @ G
    for nu in range(3):
        res = np.zeros((2, 2), complex)
        # Exact averages for degree <=2 on the unit sphere.
        for x in np.vstack([np.eye(3), -np.eye(3)]):
            dS = (G - 3 * x[:, None, None] * sl(x)) @ C
            for mu in range(3):
                for k, (i, j) in enumerate(((mu, nu), (nu, mu))):
                    res[k] += x[mu] * ((x @ a) @ A[i] @ dS[j] - a[j] @ A[i] @ S(x)) / 6
        err.append(np.max(abs(res + 2 * a[nu])))
    print("largest normalized stress flux error", max(err))
    assert max(err) < 1e-13


def count():
    # Enumerate the exterior powers of the level representations in one copy.
    N = 5
    states = Counter({(0, 0, 0): 1})
    for j in range(N):
        for m in range(-2 * j - 1, 2 * j + 2, 2):
            states.update(
                Counter(
                    {
                        (d + 1 + j, w + m, k + 1): v
                        for (d, w, k), v in states.items()
                        if d + 1 + j <= N
                    }
                )
            )
    for d in range(1, N + 1):
        spin = Counter()
        for j in range(d + 1):
            for k in range(2, d + 1, 2):
                spin[j] += states[d, 2 * j, k] - states[d, 2 * j + 2, k]
        print("energy", d, "integer spin multiplicities", list(spin.values()))
        assert spin[2] == [0, 0, 1, 2, 1][d - 1]
        if d <= 2:
            assert sum(spin.values()) == d - 1


if __name__ == "__main__":
    kernel()
    flux()
    count()


def cross_mass():
    # Spin-two terms in the product of the scalar mass modules.  Use a null
    # polarization with z.bar(z)=1.  Test norms by derivatives of the scalar
    # two-point kernel (1-2t u)^-2 and the contracted K operator.
    from math import factorial
    import numpy as np

    norm = [2**j * (j + 1) * factorial(j) ** 2 for j in (0, 1, 2)]
    gram = np.diag([norm[2], norm[2], norm[1] ** 2])
    K = np.array([[12, 0, 4], [0, 12, 4]])
    total = np.array([[1, 0], [0, 1], [1, 1]])
    v = np.array([1, 1, -3])
    assert np.array_equal(total.T @ gram, norm[1] * K)
    assert np.array_equal(K @ v, [0, 0])
    n = int(v @ gram @ v)
    g = -int(v @ gram @ np.array([1, 1, 0])) // 4
    print("mass product spin two at six, norm", n, "overlap", g, "weight", 2 * g * g / (3 * n))
    assert (n, g) == (240, -24)


if __name__ == "__main__":
    cross_mass()
