"""Exercise 5: SSOR CPU time and iteration counts."""
from ..utils.output import table

def run(results, output):
    rows = [dict(N=N, n=(N+1)**2, iterations=r.value.iterations, cpu_seconds=r.seconds, converged=r.value.converged) for N, r in results.items()]
    table(output/"exercise_5.csv", rows)
    return rows
