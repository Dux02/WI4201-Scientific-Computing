"""Exercise 3: SSOR histories (runs reused for exercises 4 and 5)."""
from ..utils.solvers import SSOR, ssor
from ..utils.timing import timed
from ..utils.output import histories

def run(systems, output, max_iterations):
    results = {}
    for system in systems:
        preconditioner = SSOR(system.A)
        results[system.N] = timed(ssor, system.A, system.rhs, preconditioner, max_iterations=max_iterations)
    histories(output/"exercise_3.png", {f"N={N}": result.value.residuals for N, result in results.items()})
    return results
