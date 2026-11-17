"""SSOR and PCG implemented here; sparse triangular/local solves use SciPy."""
from dataclasses import dataclass
from typing import Callable
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu, spsolve_triangular

@dataclass
class SolverResult:
    solution: np.ndarray
    residuals: np.ndarray
    converged: bool

    @property
    def iterations(self) -> int:
        return len(self.residuals) - 1

class SSOR:
    def __init__(self, A, omega: float = 1.5):
        if not 0 < omega < 2:
            raise ValueError("omega must lie in (0, 2)")
        self.diagonal = A.diagonal()
        self.lower = (sparse.diags(self.diagonal) + omega*sparse.tril(A, -1)).tocsr()
        self.upper = self.lower.T.tocsr()
        self.scale = omega*(2-omega)

    def __call__(self, residual):
        forward = spsolve_triangular(self.lower, residual, lower=True)
        return self.scale*spsolve_triangular(self.upper, self.diagonal*forward, lower=False)

class AdditiveSchwarz:
    """Interface column j*N/p belongs to the strip on its right (except x=1).

    Every strip owns all y nodes in its columns, including physical boundaries.
    Extend each owned range by ell columns on either side, clipping to [0,N].
    """
    def __init__(self, A, N: int, p: int, ell: int):
        if p < 1 or N % p or ell < 0:
            raise ValueError("p must divide N and ell must be nonnegative")
        m = N+1
        self.n = A.shape[0]
        self.indices = []
        self.factors = []
        width = N//p
        for i in range(p):
            first = max(0, i*width-ell)
            last_owned = (i+1)*width-1 if i < p-1 else N
            last = min(N, last_owned+ell)
            indices = (np.arange(m)[:, None]*m + np.arange(first, last+1)).ravel()
            self.indices.append(indices)
            self.factors.append(splu(A[indices][:, indices].tocsc()))

    def __call__(self, residual):
        correction = np.zeros(self.n)
        for indices, factor in zip(self.indices, self.factors):
            correction[indices] += factor.solve(residual[indices])
        return correction

def ssor(A, rhs, preconditioner: SSOR, tolerance=1e-10, max_iterations=100000):
    x = np.zeros_like(rhs)
    scale = np.linalg.norm(rhs)
    if scale == 0:
        return SolverResult(x, np.array([0.0]), True)
    residual = rhs.copy()
    history = [1.0]
    for _ in range(max_iterations):
        # This correction is exactly one forward/backward SSOR sweep.
        x += preconditioner(residual)
        residual = rhs - A @ x
        history.append(np.linalg.norm(residual)/scale)
        if history[-1] <= tolerance:
            break
    return SolverResult(x, np.asarray(history), history[-1] <= tolerance)

def pcg(A, rhs, preconditioner: Callable | None = None, tolerance=1e-10, max_iterations=100000):
    x = np.zeros_like(rhs)
    scale = np.linalg.norm(rhs)
    if scale == 0:
        return SolverResult(x, np.array([0.0]), True)
    r = rhs.copy()
    apply = preconditioner if preconditioner is not None else lambda v: v.copy()
    z = apply(r)
    direction = z.copy()
    rho = float(r @ z)
    history = [1.0]
    for _ in range(max_iterations):
        Ad = A @ direction
        curvature = float(direction @ Ad)
        if curvature <= 0 or rho <= 0:
            raise RuntimeError("PCG encountered a non-positive inner product")
        alpha = rho/curvature
        x += alpha*direction
        r -= alpha*Ad
        # Always record and test the true, unpreconditioned residual.
        true_r = rhs - A @ x
        history.append(np.linalg.norm(true_r)/scale)
        if history[-1] <= tolerance:
            break
        # Restart if recursive residual drift would cause a false termination.
        restart = np.linalg.norm(r)/scale <= tolerance
        if restart:
            r = true_r
        z = apply(r)
        next_rho = float(r @ z)
        direction = z.copy() if restart else z + (next_rho/rho)*direction
        rho = next_rho
    return SolverResult(x, np.asarray(history), history[-1] <= tolerance)
