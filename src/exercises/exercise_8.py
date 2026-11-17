"""Exercise 8: fixed-mesh overlap study and method comparison."""
from ..utils.solvers import AdditiveSchwarz, SSOR, pcg
from ..utils.timing import timed
from ..utils.output import table, histories

def run(system, strips, overlaps, output, max_iterations):
    rows, curves = [], {}
    for name, preconditioner in [("CG", None), ("SSOR-PCG", SSOR(system.A))]:
        measured = timed(pcg, system.A, system.rhs, preconditioner, max_iterations=max_iterations)
        rows.append(dict(N=system.N, n=system.n, method=name, p="", ell="", delta="", setup_cpu_seconds="", iterations=measured.value.iterations, cpu_seconds=measured.seconds, converged=measured.value.converged))
        curves[name] = measured.value.residuals
    for p in strips:
        for ell in overlaps:
            setup = timed(AdditiveSchwarz, system.A, system.N, p, ell)
            measured = timed(pcg, system.A, system.rhs, setup.value, max_iterations=max_iterations)
            rows.append(dict(N=system.N, n=system.n, method="AS-PCG", p=p, ell=ell, delta=ell*system.h, setup_cpu_seconds=setup.seconds, iterations=measured.value.iterations, cpu_seconds=measured.seconds, converged=measured.value.converged))
            curves[f"AS p={p}, ell={ell}"] = measured.value.residuals
    table(output/"exercise_8.csv", rows)
    histories(output/"exercise_8.png", curves)
    return rows
