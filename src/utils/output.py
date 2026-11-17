"""CSV tables and reproducible, noninteractive plots."""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

def table(path: Path, rows: list[dict]):
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def histories(path: Path, curves: dict):
    fig, ax = plt.subplots()
    for label, values in curves.items():
        ax.semilogy(range(len(values)), values, label=label)
    ax.set(xlabel="Iteration k", ylabel="True relative residual")
    ax.grid(True)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)
