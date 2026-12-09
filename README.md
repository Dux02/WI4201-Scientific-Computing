# WI4201 Computer Project

Group 38. Python implementation of numerical exercises 1-8.

## Analysis and validation

- [Marp presentation and presenting instructions](docs/presentation/README.md)
- [Question 5: estimates versus measured results](docs/question_5_comparison.md)
- [Final project check and report corrections](docs/final_project_check.md)

## Setup and running

Use Python 3.10 or later. In PowerShell, from this folder:

```powershell
.\setup.ps1
.\.venv\Scripts\python.exe -m src.main
```

The Windows script creates `.venv` if needed and installs the requirements.
To select a specific interpreter, use `.\setup.ps1 -Python 'C:\path\to\python.exe'`.
If PowerShell blocks the script, run `powershell -ExecutionPolicy Bypass -File .\setup.ps1`
to allow it for that process. Activation is not required.

On Linux/macOS, run `bash setup.sh`, then `.venv/bin/python -m src.main`.
All commands run without interactive input. Tables (CSV) and plots (PDF) go to
`results/`. Override with `--output PATH`.

A small check:

```powershell
.\.venv\Scripts\python.exe -m src.main --levels 2 3 --schwarz-level 3 --strips 2 4 --overlaps 0 1 2 4
.\.venv\Scripts\python.exe -m unittest discover -s tests
```

Default refinement levels are q=3,4,5 (N=8,16,32); the Schwarz study fixes
q=6 (N=64), p=2,4,8 and ell=0,1,2,4. Use `--help` for parameters.
Large SSOR runs can be slow. Nonconvergence is recorded and fails the run.

## Code organisation

- `src/main.py`: orchestrates all eight numerical exercises.
- `src/exercises/exercise_1.py` through `exercise_8.py`: individual experiments.
- `src/utils/problem.py`: dataclass and sparse Poisson assembly.
- `src/utils/solvers.py`: SSOR, CG/PCG and additive Schwarz.
- `src/utils/timing.py`: reusable `timed(function, *args, **kwargs)` returning
  a `TimedResult` dataclass with the value and elapsed CPU seconds.
- `src/utils/output.py`: CSV and plotting helpers.

## Numerical conventions

There are (N+1)^2 unknowns, including boundaries. Ordering is x-fast:
index j*(N+1)+i corresponds to (i/N,j/N). The source is
f=(x^2+y^2)sin(xy), and boundary values are sin(xy).
Assembly uses a 1D tridiagonal operator and Kronecker products. Boundary
column contributions move to the RHS; boundary rows AND columns are cleared
and boundary diagonals set to one. Thus the full matrix remains SPD.

All iterative solutions start at zero and stop at the true Euclidean residual
norm divided by the RHS norm <= 1e-10. Histories include iteration zero.
One SSOR iteration is a full forward/backward sweep with omega=1.5.
The SSOR inverse action is omega*(2-omega) times
(D+omega*U)^(-1) D (D+omega*L)^(-1).

Strip interface columns belong to the strip on the right; the final strip
also owns x=1. All y nodes belong to their column's strip. Extend these owned
column sets by ell columns on each available side. Corrections are summed
without overlap weighting, as required for classical additive Schwarz.
Local principal matrices are factored once and reused; inverses are never formed.

CPU times use Python `time.process_time` through the same wrapper for every
solver. They include iterations, true residual checks and history recording,
but exclude assembly and preconditioner setup. Schwarz setup is separately
measured, including index construction, extraction and factorisation.
CPU times are hardware dependent; repeat runs for reliable comparisons.

Implemented here: assembly, SSOR, PCG recurrence, subdomain ownership and
Schwarz accumulation. Libraries: NumPy vector operations; SciPy sparse
matrices, Kronecker products, triangular solves, sparse LU (`splu`) and sparse
direct reference solves (`spsolve`); Matplotlib plots. The direct solver uses
SciPy's available sparse backend. No parallel execution is implemented.

Exercise 2 reports observed order; exercise 4 reports the final five residual
ratios and their arithmetic mean. Exercises 5, 6 and 8 export timings and
iteration counts. Exercise 7 checks agreement with the direct discrete
solution. Interpret the resulting plots/tables in the report; numerical code
does not replace the separate pen-and-paper questions.
