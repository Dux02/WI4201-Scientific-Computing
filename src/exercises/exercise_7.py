"""Exercise 7: verify AS-PCG against the sparse direct solution."""
import numpy as np
from scipy.sparse.linalg import spsolve
from ..utils.solvers import AdditiveSchwarz, pcg
from ..utils.timing import timed
from ..utils.output import table

def run(system, p, ell, output, max_iterations):
    setup = timed(AdditiveSchwarz, system.A, system.N, p, ell)
    measured = timed(pcg, system.A, system.rhs, setup.value, max_iterations=max_iterations)
    reference = spsolve(system.A, system.rhs)
    error = np.linalg.norm(measured.value.solution-reference, ord=np.inf)
    agrees = bool(np.allclose(measured.value.solution, reference, rtol=1e-8, atol=1e-8))
    row = dict(N=system.N, n=system.n, p=p, ell=ell, delta=ell*system.h, setup_cpu_seconds=setup.seconds, cpu_seconds=measured.seconds, iterations=measured.value.iterations, converged=measured.value.converged, difference_inf=error, agrees_with_direct=agrees)
    table(output/"exercise_7.csv", [row])
    if not agrees or not measured.value.converged:
        raise RuntimeError("AS-PCG verification failed; inspect exercise_7.csv")
    return row
