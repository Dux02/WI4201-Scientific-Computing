"""Regenerate slide figures from saved CSVs and deterministic solver histories.

Run from the repository root: python -m docs.presentation.prepare_figures
This leaves results/ unchanged. Re-export slides after regenerating figures.
"""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from src.utils.problem import assemble
from src.utils.solvers import SSOR, ssor, pcg

ROOT = Path(__file__).resolve().parents[2]
DESTINATION = Path(__file__).resolve().parent / 'figures'
COLORS = {'SSOR': '#d77b27', 'CG': '#60728a', 'SSOR-PCG': '#007f85'}


def read(name):
    with (ROOT / 'results' / name).open(newline='', encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def save(fig, name):
    fig.tight_layout(pad=1.5)
    fig.savefig(DESTINATION / f'{name}.svg', facecolor='white')
    fig.savefig(DESTINATION / f'{name}.png', facecolor='white', dpi=150)
    plt.close(fig)


def main():
    DESTINATION.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.family': 'Arial', 'font.size': 15,
                         'axes.spines.top': False, 'axes.spines.right': False,
                         'svg.fonttype': 'none'})
    errors = read('exercise_2.csv')
    h = np.array([float(row['h']) for row in errors])
    error = np.array([float(row['error_inf']) for row in errors])
    fig, ax = plt.subplots(figsize=(10.5, 4.5))
    ax.loglog(h, error, 'o-', color='#007f85', lw=2.5, ms=9, label='Maximum nodal error')
    ax.loglog(h, error[0]*(h/h[0])**2, '--', color='#60728a', label='Second-order reference')
    ax.set(xlabel='Mesh width h', ylabel='Maximum nodal error')
    ax.grid(True, which='both', alpha=.2)
    ax.legend()
    save(fig, 'discretisation')

    fig, ax = plt.subplots(figsize=(10.5, 4.5))
    history_records = {}
    for N, color in zip((8, 16, 32), ('#60728a', '#007f85', '#d77b27')):
        system = assemble(N)
        result = ssor(system.A, system.rhs, SSOR(system.A))
        if not result.converged:
            raise RuntimeError(f'SSOR did not converge for N={N}')
        history_records[f'SSOR_N{N}'] = result.residuals.tolist()
        ax.semilogy(result.residuals, color=color, lw=2.5, label=f'N={N}, n={system.n}')
    ax.axhline(1e-10, color='#7c8691', ls=':', label='Stopping tolerance')
    ax.set(xlabel='Complete SSOR iterations', ylabel='True relative residual')
    ax.grid(True, alpha=.2)
    ax.legend()
    save(fig, 'ssor_histories')

    system = assemble(32)
    fig, ax = plt.subplots(figsize=(10.5, 4.5))
    for name, result in [('SSOR', ssor(system.A, system.rhs, SSOR(system.A))),
                         ('CG', pcg(system.A, system.rhs)),
                         ('SSOR-PCG', pcg(system.A, system.rhs, SSOR(system.A)))]:
        if not result.converged:
            raise RuntimeError(f'{name} did not converge')
        history_records[f'{name}_N32'] = result.residuals.tolist()
        ax.semilogy(result.residuals, color=COLORS[name], lw=2.5,
                    label=f'{name}: {result.iterations} iterations')
    ax.axhline(1e-10, color='#7c8691', ls=':')
    ax.set(xlabel='Iterations', ylabel='True relative residual')
    ax.grid(True, alpha=.2)
    ax.legend()
    save(fig, 'solver_histories')
    (DESTINATION/'histories.json').write_text(json.dumps(history_records, indent=2)+'\n')

    rows = [r for r in read('exercise_8.csv') if r['method']=='AS-PCG']
    fig, ax = plt.subplots(figsize=(10.5, 4.5))
    for p, color in zip(sorted({int(r['p']) for r in rows}), ('#60728a', '#007f85', '#d77b27')):
        subset = sorted([r for r in rows if int(r['p'])==p], key=lambda r:int(r['ell']))
        ax.plot([int(r['ell']) for r in subset], [int(r['iterations']) for r in subset],
                'o-', color=color, lw=2.5, ms=8, label=f'p={p}')
    ax.set(xlabel='Overlap layers ell', ylabel='AS-PCG iterations', xticks=[0,1,2,4])
    ax.grid(True, alpha=.2)
    ax.legend()
    save(fig, 'overlap')

    # Draw directly from the actual ownership and extension rule.
    fig, ax = plt.subplots(figsize=(10.5, 4.5))
    N, p, ell = 16, 4, 1
    for i, color in enumerate(('#60728a', '#007f85', '#d77b27', '#8063a1')):
        first = i*(N//p)
        last = (i+1)*(N//p)-1 if i < p-1 else N
        extended_first = max(0, first-ell)
        extended_last = min(N, last+ell)
        ax.plot([extended_first, extended_last], [p-i]*2, color=color, lw=16, alpha=.25, solid_capstyle='butt')
        ax.plot([first,last], [p-i]*2, color=color, lw=5, solid_capstyle='butt')
        ax.scatter(range(first,last+1), [p-i]*(last-first+1), color=color, s=35, zorder=3)
    ax.set(xlabel='Grid column i (all y nodes belong to the same strip)',
           yticks=[1,2,3,4], yticklabels=['Strip 4','Strip 3','Strip 2','Strip 1'],
           xticks=range(0,N+1,2), ylim=(.4,4.6))
    ax.grid(axis='x', alpha=.15)
    save(fig, 'strips')
    print(f'Created five slide figures in {DESTINATION}')


if __name__ == '__main__':
    main()
