"""Exercise 4: last five residual ratios and their mean."""
import numpy as np
from ..utils.output import table

def run(results, output):
    rows = []
    for N, measured in results.items():
        residuals = measured.value.residuals
        ratios = (residuals[1:]/residuals[:-1])[-5:]
        row = dict(N=N, n=(N+1)**2, converged=measured.value.converged)
        row.update({f"ratio_{i+1}": ratio for i, ratio in enumerate(ratios)})
        row["mean_factor"] = np.mean(ratios)
        rows.append(row)
    table(output/"exercise_4.csv", rows)
    return rows
