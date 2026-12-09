"""Exercise 6: CG and SSOR-PCG compared with SSOR."""
from ..utils.solvers import SSOR, pcg
from ..utils.timing import timed
from ..utils.output import table, histories

def run(systems, ssor_results, output, max_iterations):
    rows = []
    for system in systems:
        curves = {"SSOR": ssor_results[system.N].value.residuals}
        for name, preconditioner in [("CG", None), ("SSOR-PCG", SSOR(system.A))]:
            measured = timed(pcg, system.A, system.rhs, preconditioner, max_iterations=max_iterations)
            result = measured.value
            curves[name] = result.residuals
            rows.append(dict(N=system.N, n=system.n, method=name, iterations=result.iterations, cpu_seconds=measured.seconds, converged=result.converged))
        histories(output/f"exercise_6_N{system.N}.pdf", curves)
    table(output/"exercise_6.csv", rows)
    return rows
