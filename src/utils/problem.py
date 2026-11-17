"""Five-point Poisson operator with symmetric Dirichlet elimination."""
from dataclasses import dataclass

import numpy as np
from scipy import sparse


@dataclass(frozen=True)
class PoissonSystem:
    N: int
    A: sparse.csr_matrix
    rhs: np.ndarray
    exact: np.ndarray

    @property
    def h(self) -> float:
        return 1.0 / self.N

    @property
    def n(self) -> int:
        return self.rhs.size

def assemble(N: int) -> PoissonSystem:
    if N < 2:
        raise ValueError("N must be at least 2")
    m = N + 1
    coordinates = np.linspace(0, 1, m)
    x, y = np.meshgrid(coordinates, coordinates, indexing="xy")
    exact = np.sin(x * y).ravel()
    rhs = ((x*x + y*y) * np.sin(x*y)).ravel()
    one = sparse.diags([-np.ones(m-1), 2*np.ones(m), -np.ones(m-1)], [-1, 0, 1], format="csr")
    identity = sparse.eye(m, format="csr")
    raw = (sparse.kron(identity, one) + sparse.kron(one, identity)).tocsr() * N**2
    boundary = ((x == 0) | (x == 1) | (y == 0) | (y == 1)).ravel()
    prescribed = np.where(boundary, exact, 0.0)
    rhs -= raw @ prescribed
    rhs[boundary] = exact[boundary]
    interior = sparse.diags((~boundary).astype(float))
    A = (interior @ raw @ interior + sparse.diags(boundary.astype(float))).tocsr()
    A.eliminate_zeros()
    return PoissonSystem(N, A, rhs, exact)
