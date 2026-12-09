# Question 5: theoretical estimates compared with numerical results

This note compares pen-and-paper Question 5 in
`Scientific_computing_TAKE_HOME_EXAM.pdf` (report dated 9 December 2026)
with numerical exercises 5 and 6. The uploaded report is separate from the
assignment instructions in `docs/WI4201_ComputerProject.pdf`.

## Theoretical estimates and implementation

For the five-point discretisation, every matrix row has at most five nonzero
entries, independently of n=(N+1)^2. Sparse matrix-vector products, triangular
solves and vector operations therefore require O(n) work.

| Method | Work per iteration | Total iteration work |
| --- | --- | --- |
| SSOR | O(n): one forward/backward sweep and residual check | O(K_SSOR n) |
| CG | O(n): sparse matrix-vector products and vector operations | O(K_CG n) |
| SSOR-PCG | O(n): CG operations plus two triangular solves and diagonal scaling | O(K_PCG n) |

These estimates exclude assembly and preconditioner construction. Different
methods have different constant factors. In particular, O(n) does not imply
equal time per iteration. The implementation records and tests the true
unpreconditioned relative residual, including an extra matrix-vector product
in PCG to compute that residual explicitly.

## Saved measurements

Snapshot of `results/exercise_5.csv` and `results/exercise_6.csv` when this
note was written. These are the current saved measurements, rather than the
older timings quoted earlier in the chat. Re-running experiments can change
times; this table does not update automatically.

All runs use the zero initial guess, tolerance 1e-10, and omega=1.5 for SSOR.
Times are process CPU seconds, measured with `time.process_time` through the
shared `timed` wrapper. Setup is excluded.

| N | n | SSOR iterations | CG iterations | SSOR-PCG iterations | SSOR CPU (s) | CG CPU (s) | SSOR-PCG CPU (s) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 81 | 40 | 26 | 13 | 0.046875 | 0.000000 | 0.015625 |
| 16 | 289 | 103 | 63 | 18 | 0.125000 | 0.000000 | 0.031250 |
| 32 | 1089 | 351 | 130 | 27 | 0.609375 | 0.015625 | 0.046875 |

At n=1089, SSOR needs 351 iterations, CG needs 130 and SSOR-PCG needs 27.
SSOR-PCG therefore uses 13 times fewer iterations than SSOR. Its saved CPU
time is 0.046875 s versus 0.609375 s for SSOR (a measured factor of 13).
This illustrates how a reduction in iteration count can outweigh the additional
operations per PCG iteration. The precise timing factor is not robust evidence
on its own: both values come from single runs and are quantised.

The SSOR time per iteration is approximately 1.17, 1.21 and 1.74 ms for
n=81, 289 and 1089. It grows much less than n over these small grids.
Fixed Python/SciPy overhead appears significant, so the timings do not establish
asymptotic linear cost per iteration. The zero CG timings are below the timer's
usable resolution; they do not mean that CG performs no work. Repeated batches
and larger grids are needed for defensible timing comparisons. Switching to a
wall-clock timer would change the measured quantity and should not be silently
described as CPU time.

## Correction to the factored SSOR preconditioner

With A=D-E-F, the implemented forward-then-backward sweep corresponds to

\[
M_{\mathrm{SSOR}}=\frac{1}{\omega(2-\omega)}
(D-\omega E)D^{-1}(D-\omega F).
\]

Its inverse action is

\[
M_{\mathrm{SSOR}}^{-1}r=\omega(2-\omega)
(D-\omega F)^{-1}D(D-\omega E)^{-1}r.
\]

Question 5(b), Equation (26), in the uploaded report puts the factors in the
opposite order. Reverse them to match the code and Equation (20) in Question 3.
The reverse sweep order also defines an SPD preconditioner, but is a different
operator. The order cannot be interchanged algebraically.

## Suggested report paragraph

The measurements illustrate the distinction between work per iteration and total
computational cost. SSOR, CG and SSOR-preconditioned CG all require O(n) work per
iteration, but their iteration counts differ substantially. For n=1089, SSOR
required 351 iterations, compared with 130 for CG and 27 for SSOR-PCG. The saved
SSOR and SSOR-PCG CPU times were 0.609375 s and 0.046875 s. Thus, in this run,
the reduction in iteration count outweighed the additional operations in PCG.
However, the small problem sizes and limited timing resolution prevent a reliable
verification of asymptotic runtime scaling or precise speedup factors.
