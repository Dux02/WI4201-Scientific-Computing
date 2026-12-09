# Final project check

Review date: 9 December 2026. Scope: numerical exercises 1-8, their shared
utilities, setup scripts, documentation, and consistency with the uploaded
written report. This is a finite numerical check, not a proof for every input.

## Outcome

The core numerical implementation matches the assignment requirements inspected.
All eight exercises completed with the default parameters, and all iterative
runs reported convergence. The written report needs the corrections below;
single-run timings are too coarse for precise performance claims.

The comparison with Question 5 is in [question_5_comparison.md](question_5_comparison.md).
Its table preserves the main results CSV snapshot. Review runs were saved
separately so that those measurements were not overwritten.

## Requirements checked

| Exercise | Implementation and evidence |
| --- | --- |
| 1 | Sparse 1D operator and Kronecker assembly; boundary unknowns retained; symmetric row/column elimination; small dense matrix is symmetric positive definite. |
| 2 | Sparse direct solution, maximum nodal error and log-log plot; measured orders 1.9313 and 1.9826 for N=8,16,32 support second-order accuracy. |
| 3 | Omega=1.5; zero initial guess; one iteration is a complete forward/backward sweep; true relative residual history. Independent scalar sweeps agree with the implemented correction for several omega values and a nonzero starting vector. |
| 4 | Final five residual ratios and their arithmetic mean; missing ratios are blank for very short runs. |
| 5 | Iteration counts and process CPU times; assembly and preconditioner construction excluded. |
| 6 | CG and SSOR-PCG on the same grids as SSOR; histories and timing tables; true residual checked explicitly. |
| 7 | Strip ownership covers all unknowns, including boundaries; overlap extends owned columns; local principal matrices are factored once and reused; corrections are summed without weighting. AS-PCG agrees with the direct discrete solution. |
| 8 | Fixed N=64, p=2,4,8 and ell=0,1,2,4; setup includes index construction, local extraction and factorisation; solver time excludes setup. All study cases converged. |

At N=64, the maximum difference between the exercise 7 AS-PCG solution
(p=2, ell=0) and the direct solution was about 6.26e-11. In exercise 8, CG
needed 259 iterations and SSOR-PCG needed 48. AS-PCG counts were:

| p | ell=0 | ell=1 | ell=2 | ell=4 |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 38 | 23 | 18 | 13 |
| 4 | 55 | 32 | 25 | 18 |
| 8 | 67 | 40 | 31 | 29 |

These measurements show fewer iterations with increasing overlap in these
cases, and more iterations with increasing p at fixed overlap. They do not
prove either trend for every possible decomposition or establish which overlap
minimises total setup-plus-solve time.

## Corrections needed in the written report

1. **Question 5(b), Equation (26): factor order.** For the forward-then-backward
   sweep in the code and Question 3, use
   `M = (D-omega E) D^{-1} (D-omega F) / [omega(2-omega)]`.
   Its inverse applies the lower triangular solve first, then diagonal scaling,
   then the upper triangular solve. This matches Equation (20). The reversed
   factors define a different SPD operator and cannot simply be interchanged.
2. **Question 2, Equation (10): boundary scaling.** The text currently gives
   boundary diagonal `1/h^2` and replaces the boundary RHS by `b`. That equation
   would enforce `u=h^2 b`, not `u=b`. The code correctly uses diagonal `1`
   and RHS `b`. Update Equation (10) to the identity stencil without `1/h^2`
   to match the code. Alternatively scale both the boundary diagonal and RHS
   by `1/h^2`, but that changes the full system's scaling and can change
   residuals and iterative histories. Interior boundary contributions remain
   scaled by `1/h^2` in either formulation.
3. **Question 3: SPD versus omega.** A is SPD independently of omega. For
   SPD A, SSOR converges for `0 < omega < 2`; the parameter does not make A SPD.

The report's remaining theoretical derivations were inspected for consistency
with the numerical implementation, but this check does not certify every
sentence, reference or presentation detail as submission-ready.

## Code and documentation fixes made during this check

- Select the noninteractive Matplotlib backend before importing pyplot in
  exercise 2, using the existing output utility.
- Give the exercise 4 CSV a fixed five-ratio schema so that a short first
  history cannot break a later row with more ratios.
- Update the README to describe the current PDF plot outputs and explicitly
  use the virtual-environment interpreter in its PowerShell check commands.

## Validation and reproduction

The repository virtual environment was used: Python 3.14.2, NumPy 2.5.5,
SciPy 1.18.1 and Matplotlib 3.11.2. These versions describe this check;
requirements.txt specifies compatible minimum versions rather than a lockfile.

```powershell
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
.\.venv\Scripts\python.exe -m src.main --output results/final_check
.\.venv\Scripts\python.exe -m src.main --levels 1 2 --schwarz-level 2 --strips 1 2 4 --overlaps 0 1 2 4 --output results/final_check_small
```

Tests cover symmetry/positive definiteness, boundary values, second-order
accuracy, iterative/direct agreement, true residual termination, explicit SSOR
sweeps, Schwarz action against independently assembled dense local inverses,
Schwarz positive definiteness, zero RHS, iteration limits and short-history CSV
output. Explicit inverses are used only for tiny independent test references,
never in production solvers.

## Remaining measurement and delivery limitations

- Process CPU timings are quantised on this system (observed increments of
  0.015625 s); some short runs and setup phases report zero. Repeat batches
  and larger grids are required for defensible timing comparisons. Numerical
  correctness is separate from the accuracy of these timing measurements.
- The tests and full run exercised the already-installed virtual environment.
  A clean dependency installation and Linux shell setup were not executed as
  part of this check. PowerShell syntax was checked.
- The report must interpret the plots and tables, including the setup/iteration
  trade-off for Schwarz. The code exports evidence but does not automatically
  write those discussions.
- Previously generated PNGs may remain in results alongside the current PDF
  outputs. The separate review directories avoid treating stale files as new.
