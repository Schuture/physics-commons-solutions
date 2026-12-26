"""Count factor entries for the reduced 2D pattern without optimizing."""

import numpy as np
import scipy.sparse as sp

from study import DATA, save
from spchol_z import SparseHermitianLDL
from verify import field_order


def symbolic(N):
    # Union of the grid stencil with all pairs on the design perimeter.
    # Products give an upper pattern independent of accidental cancellations.
    identity = sp.eye(N, format="csr")
    z = np.ones(N - 1)
    E = sp.diags([z, z], [-1, 1])
    per = np.array([i for i in range(N * N) if i // N in (0, N - 1) or i % N in (0, N - 1)])
    r, c = np.meshgrid(per, per)
    R = sp.csr_matrix((np.ones(r.size), (r.ravel(), c.ravel())), shape=(N * N,) * 2)
    A = R + sp.eye(N * N) + sp.kron(E, identity) + sp.kron(identity, E)
    H = (A.T @ A).tocsc()
    L = SparseHermitianLDL(H, field_order(N))
    return dict(
        N=N,
        n=(N + 6) ** 2,
        m=N * N,
        nnzH=L.nnz_orig,
        nnzL=L.nnzL,
        max_col=L.max_col,
        factor_arrays_mib=L.nnzL * 36 / 2**20,
    )


if __name__ == "__main__":
    results = [symbolic(N) for N in (2, 3, 4, 5, 6, 8, 12, 16, 24, 32, 48, 64)]
    for result in results:
        print(result)
    save(DATA / "fill.json", results)
