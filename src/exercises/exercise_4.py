"""Exercise 4: last five residual ratios and their mean."""
import numpy as np
from ..utils.output import table

def run(results, output):
    rows = []
    for N, measured in results.items():
        residuals = measured.value.residuals
        ratios = (residuals[1:]/residuals[:-1])[-5:]
        row = dict(N=N, n=(N+1)**2, converged=measured.value.converged)
        # Keep a fixed CSV schema even if a small system needs fewer than five
        # iterations. Blank cells indicate unavailable ratios.
        row.update({f"ratio_{i+1}": ratios[i] if i < len(ratios) else "" for i in range(5)})
        row["mean_factor"] = np.mean(ratios) if len(ratios) else ""
        rows.append(row)
    table(output/"exercise_4.csv", rows)
    return rows
