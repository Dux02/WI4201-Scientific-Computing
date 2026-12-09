"""Exercise 2: direct solutions and measured discretisation order."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.sparse.linalg import spsolve
from ..utils.problem import assemble
from ..utils.output import table

def run(levels, output):
    rows = []
    for q in levels:
        system = assemble(2**q)
        error = np.linalg.norm(spsolve(system.A, system.rhs)-system.exact, ord=np.inf)
        order = np.log(rows[-1]["error_inf"]/error)/np.log(rows[-1]["h"]/system.h) if rows else float("nan")
        rows.append(dict(q=q, N=system.N, n=system.n, h=system.h, error_inf=error, order=order))
    table(output/"exercise_2.csv", rows)
    fig, ax = plt.subplots()
    ax.loglog([r["h"] for r in rows], [r["error_inf"] for r in rows], "o-", label="Measured error")
    hs = np.array([r["h"] for r in rows])
    ax.loglog(hs, rows[0]["error_inf"]*(hs/hs[0])**2, "--", label="Second order reference")
    ax.set(xlabel="h", ylabel="Maximum nodal error")
    ax.legend()
    fig.tight_layout()
    fig.savefig(output/"exercise_2.pdf", dpi=160)
    plt.close(fig)
    return rows
