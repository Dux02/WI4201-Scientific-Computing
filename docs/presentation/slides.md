---
marp: true
theme: default
size: 16:9
paginate: true
math: mathjax
title: Iterative solvers for the Poisson equation
author: Duke Bouwer, Dhania Hotwani, Daniel Moens
description: WI4201 Scientific Computing, Group 38
style: |
  section {
    background: #ffffff;
    color: #233447;
    font-family: Arial, sans-serif;
    font-size: 27px;
    padding: 46px 62px 52px;
    justify-content: flex-start;
  }
  h1 { font-size: 42px; color: #18384b; margin: 0 0 24px; }
  h2 { font-size: 29px; color: #007f85; margin: 16px 0; }
  strong { color: #007f85; }
  table { font-size: 25px; margin: 20px auto; }
  th { background: #edf5f5; }
  td, th { padding: 11px 22px; }
  section.lead { background: #18384b; color: #ffffff; justify-content: center; }
  section.lead h1 { color: #ffffff; font-size: 54px; }
  section.lead strong { color: #91ddd8; }
  section.figure img { display: block; margin: 0 auto; max-height: 430px; }
  section.compact { font-size: 25px; }
  section.compact table { font-size: 23px; }
  section::after { color: #78909c; font-size: 17px; }
  footer { font-size: 15px; color: #6b7b88; }
footer: WI4201 Scientific Computing / Group 38
---

<!-- _class: lead -->
<!-- _paginate: false -->
<!-- _footer: "" -->

# Iterative solvers for the Poisson equation

**SSOR, Conjugate Gradient and Additive Schwarz**

Duke Bouwer, Dhania Hotwani, Daniel Moens

TU Delft / WI4201 / Group 38

<!--
The Poisson equation is used for many different applications across engineering and physics. Therefore, it is very important to have an idea on how to approximate the solution of these types of equations. Solving this equation numerically can become computationally expensive as we increase the resolution of our grid.
Therefore we ask ourselves, which numerical methods solve the discretized Poisson equation most efficiently as the mesh becomes finer? We first verify the discretisation, then compare iterative solvers and investigate overlap in a domain-decomposition preconditioner.
-->

---

# Which method handles refinement best?

We solve the same sparse system with:

- SSOR as a stationary iteration
- Conjugate gradient (CG)
- CG with SSOR or additive Schwarz preconditioning

**Compare iteration counts and CPU time at the same tolerance.**

For Schwarz, vary the number of strips and their overlap.

<!--
Separate discretisation error from iterative error. The direct solve checks the numerical PDE approximation. Iterative methods solve that same discrete system. A faster solver cannot remove the underlying finite-difference truncation error.

To solve the Poisson equation numerically, we first discretize it into a system of linear equations.

We then compare SSOR, Conjugate Gradient, and CG with either SSOR or additive Schwarz preconditioning.

Our main objective is to investigate how these methods perform as we refine the computational grid, comparing the number of iterations and CPU time required to reach the same stopping tolerance.
-->

---

# A known solution provides a reference

$$
-\Delta u=f\quad\text{in }(0,1)^2,\qquad u=b\quad\text{on }\partial\Omega
$$

Choose

$$
u_{\mathrm{ex}}(x,y)=\sin(xy),\qquad
f(x,y)=(x^2+y^2)\sin(xy).
$$

The boundary data follow from $b=u_{\mathrm{ex}}|_{\partial\Omega}$.

**We can measure the error at every grid node.**

<!--
We consider the Poisson equation on the unit square, with Dirichlet boundary conditions.

For our experiments, we choose the exact solution (u_{\mathrm{ex}}(x,y)=\sin(xy)).

By substituting this into the Poisson equation, we obtain the source function (f(x,y)=(x^2+y^2)\sin(xy)). The boundary conditions follow from evaluating the exact solution along the edges.

Knowing the exact solution allows us to evaluate the accuracy of our numerical approximation.
-->

---

# The five-point stencil gives a sparse SPD system

$$
\frac{4u_{i,j}-u_{i-1,j}-u_{i+1,j}-u_{i,j-1}-u_{i,j+1}}{h^2}=f_{i,j}
$$

- $N$ subintervals per direction, $h=1/N$
- Retain all $n=(N+1)^2$ unknowns, including boundaries
- Move interior-to-boundary contributions to the right-hand side
- Set boundary rows and columns to identity equations

**Symmetry and positive definiteness allow CG.**

<!--
We divide each coordinate direction into (N) equal intervals, giving a mesh width of (h=1/N).

We then approximate the Laplacian using second-order central finite differences, resulting in the standard five-point stencil.

Each interior grid point interacts with only its four direct neighbours, producing a sparse matrix.

We retain all boundary points as unknowns, giving a total of ((N+1)^2) unknowns.

To incorporate the Dirichlet boundary conditions, we move the known boundary contributions to the right-hand side and impose identity equations at the boundary, modifying both rows and columns.

This preserves symmetry and positive definiteness, which are essential properties for applying the Conjugate Gradient method.
-->

---

<!-- _class: figure -->

# The discretisation approaches second order

![w:1000](figures/discretisation.svg)

Observed orders: **1.93** and **1.98** for $N=8,16,32$.

<!--
Before comparing the iterative solvers, we first verify that our discretization behaves as expected.

We solve the discrete system using a sparse direct solver and calculate the maximum difference between the numerical solution and our known exact solution.

Because we use second-order central differences, we expect the discretization error to decrease approximately by a factor of four whenever we halve the mesh width.

Our results show observed convergence orders of 1.93 and 1.98 for the successive grid refinements.

Both are close to the theoretical order of two, confirming that our implementation exhibits the expected second-order accuracy.

Due to the fact that A^h is SPD we could have used Cholesky decomposition, we did not since SciPy library does not have a sparse Cholesky direct solver command. 
-->

---

# Every method uses the same stopping test

$$
r_k=f^h-A^h u^{h,k},\qquad
\frac{\|r_k\|_2}{\|f^h\|_2}\leq 10^{-10}.
$$

- Initial guess $u^{h,0}=0$
- True, unpreconditioned residual for every history
- One forward/backward SSOR sweep counts as one iteration
- Solver CPU time excludes assembly and preconditioner setup

Schwarz setup time includes the local sparse factorisations.

<!--
Finally, to ensure a fair comparison, all iterative methods start from the zero vector and use the same stopping criterion.

We calculate the true residual as the difference between the right-hand side and the matrix applied to our current approximation.

We stop once the relative residual falls below (10^{-10}).

We also count one forward and backward SSOR sweep as one iteration, and exclude assembly and preconditioner setup from solver CPU time.

With these conventions established, we can now compare the convergence and computational efficiency of the different methods.
-->

---

<!-- _class: figure -->

# SSOR slows as the mesh becomes finer

![w:1000](figures/ssor_histories.svg)

Fixed relaxation parameter: $\omega=1.5$.

<!--
Counts are 40, 103 and 351 for N=8,16,32. The tail becomes flatter with refinement. We generated these histories using the existing solver without overwriting the saved CPU timings. All plotted methods satisfy the same true-residual tolerance.
Source: src/utils/solvers.py; results/exercise_5.csv; figures/histories.json.
-->

---

# The residual reduction factor approaches one

Estimate the asymptotic factor from the final five ratios:

$$
\rho_k=\frac{\|r_k\|_2}{\|r_{k-1}\|_2}.
$$

| $N$ | $n$ | Mean final ratio | SSOR iterations |
| ---: | ---: | ---: | ---: |
| 8 | 81 | 0.578 | 40 |
| 16 | 289 | 0.819 | 103 |
| 32 | 1089 | 0.946 | 351 |

A factor closer to one means less reduction per iteration.

<!--
These are arithmetic means of the final five measured ratios, not analytically computed spectral radii. They provide a practical estimate of the asymptotic convergence factor for this initial residual. Do not equate every ratio at finite k with the spectral radius.
Source: results/exercise_4.csv; results/exercise_5.csv.
-->

---

<!-- _class: figure -->

# SSOR preconditioning reduces CG iterations

![w:1000](figures/solver_histories.svg)

Fixed problem: $N=32$, $n=1089$, $\omega=1.5$.

<!--
IF ASKED about the CG bump (about iterations 46-67): CG minimises the A-norm of the error, not the residual, so ||r||_2 can rise for a while. The A-norm error decreased at every one of the 130 iterations. The bump is large here because of our boundary rows: each boundary node has the identity equation 1*u=b, but interior rows are scaled by 1/h^2. That gives A an eigenvalue of 1 far below the interior spectrum (about 19.7 to 8172). CG removes this outlier around iterations 56-71, and the interior residual grows meanwhile. After that, convergence speeds up (ratio about 0.93 -> 0.7). Check: scaling the boundary rows by N^2 gives the same solution, removes most of the bump, and cuts CG from 130 to 111 iterations.
IF ASKED why SSOR-PCG has no bump: SSOR scales every row by its diagonal D. Boundary rows are decoupled identity rows (E=F=0, D=1), so they map to the single eigenvalue omega(2-omega)=0.75 of M^-1 A. The interior part maps into [0.054, 1]. The boundary eigenvalue now lies inside the spectrum instead of being an outlier. The condition number also drops from about 8200 to about 18.5. Its residual decreases at every iteration (largest ratio 0.75).

SSOR needs 351 iterations, CG 130 and SSOR-PCG 27. PCG modifies the search directions using an SPD inverse preconditioner. It does not change the required solution or replace the true residual stopping test. SSOR-PCG uses two triangular solves per preconditioner application.
Source: results/exercise_6.csv; results/exercise_5.csv; deterministic regenerated histories in figures/histories.json.
-->

---

# All three methods have linear work per iteration

| Method | Main operations per iteration | Work |
| --- | --- | --- |
| SSOR | Two sparse triangular solves, residual | $O(n)$ |
| CG | Sparse matrix-vector products, vector updates | $O(n)$ |
| SSOR-PCG | CG operations plus SSOR preconditioning | $O(n)$ |

$$
W_{\mathrm{total}}=O(Kn)
$$

**The constants and the number of iterations $K$ both matter.**

<!--
Every row has a bounded number of nonzero entries, so sparse matrix operations and triangular substitutions scale linearly in n. Dot products and vector updates do too. Big-O notation does not say the three methods cost the same. In the actual implementation, both SSOR and SSOR-PCG call the same preconditioner action, while PCG adds its recurrence operations.
Source: written report Questions 4 and 5(c); src/utils/solvers.py; docs/question_5_comparison.md.
-->

---

# Short CPU timings limit precise comparisons

Saved results for $N=32$, $n=1089$:

| Method | Iterations | CPU time (s) |
| --- | ---: | ---: |
| SSOR | 351 | 0.609375 |
| CG | 130 | 0.015625 |
| SSOR-PCG | 27 | 0.046875 |

Observed CPU-time increments: **0.015625 s**.

Larger problems and repeated batches would support stronger timing claims.

<!--
The saved run gives a factor of 13 in CPU time for SSOR versus SSOR-PCG, but we should not sell this as a precise reproducible speedup. Some smaller CG runs give zero, and one Schwarz solve also gives zero. Those values reflect timer granularity. These small cases do not establish asymptotic runtime scaling. Fewer iterations can still cost more CPU time when preconditioning is relatively expensive.
Source: results/exercise_5.csv; results/exercise_6.csv; results/exercise_8.csv. Values are a snapshot of the saved main results, not timings from figure regeneration.
-->

---

<!-- _class: figure -->

# Schwarz extends each owned strip by overlap

![w:1000](figures/strips.svg)

Illustration: $N=16$, $p=4$, $\ell=1$. Dots mark owned columns.

<!--
SAY (my part starts here):
- We split the grid into p vertical strips. Each strip covers whole columns, top to bottom, including the boundary rows.
- Strip i owns columns i*w up to (i+1)*w-1, with w=N/p. Each interface column belongs to the strip on its right, and the last strip also owns x=1. So with ell=0 every node has exactly one owner.
- Overlap: widen every strip by ell columns on each side and stop at the domain edge.
- This picture is N=16, p=4, ell=1 for readability. The results that follow all use N=64.
IF ASKED: delta=ell*h is the one-sided extension. Two neighbouring strips share 2*ell columns.

The pale bands show the extended subdomains. Each column includes all y nodes. Internal interface columns belong to the strip on their right, and the final strip also owns x=1. We extend each owned index range by ell columns and clip at the physical boundary. This discrete ownership rule avoids duplicate ownership when ell=0. The figure illustrates the rule; the numerical study on the following slides fixes N=64.
Source: AdditiveSchwarz in src/utils/solvers.py. Diagram generated directly from the same stated ownership rule.
-->

---

# Local solves form the Schwarz preconditioner

$$
A_i=R_i A^h R_i^T,\qquad
M_{\mathrm{AS}}^{-1}=\sum_{i=1}^{p}R_i^T A_i^{-1}R_i.
$$

**Setup once:** select indices, extract $A_i$, factorise locally.

**Each application:** restrict the residual, solve locally, sum corrections.

For $N=64$, $p=2$, $\ell=0$, AS-PCG agrees with the direct
solution to about **$6.3\times10^{-11}$** in maximum norm.

<!--
SAY:
- R_i restricts: it picks out the unknowns of strip i. R_i^T puts a local vector back into the global one.
- A_i = R_i A R_i^T is the block of A belonging to that strip.
- Applying M^-1 to a residual: cut the residual into strips, solve each strip exactly, add the corrections. Overlapping parts are simply added.
- Setup: factorise each A_i once with sparse LU (splu). Each PCG iteration: p pairs of triangular solves.
- Check: at N=64, p=2, ell=0, AS-PCG matches the direct solve to about 6.3e-11, consistent with the 1e-10 tolerance.
IF ASKED "why is PCG allowed?": principal submatrices of an SPD matrix are SPD. The strips cover every node, so for any v != 0 some R_i v != 0, and the sum is SPD.
DON'T CLAIM a parallel speedup: the local solves are independent, but we run them one after another.

We never construct a local inverse in the production solver. SciPy sparse LU objects perform each solve and are reused throughout PCG. The sum is classical additive Schwarz without overlap weighting. Every local principal matrix is SPD, and coverage makes the global sum positive definite. The corrections can be computed independently from the same global residual. Our implementation executes them serially, so this is potential parallelism rather than measured parallel speedup.
Source: src/utils/solvers.py; results/exercise_7.csv.
-->

---

<!-- _class: figure -->

# Increasing overlap reduces iterations in this study

![w:1000](figures/overlap.svg)

Fixed $N=64$, $n=4225$, one-sided extension $\delta=\ell h$.

<!--
SAY:
- Two trends. First, more overlap means fewer iterations: neighbouring strips share more information, so the local solutions agree better at the interfaces.
- Second, more strips means more iterations: in one application, information only moves to the neighbouring strips. Smooth, domain-wide error therefore needs many iterations to spread across the whole domain.
- This is the known weakness of one-level Schwarz without a coarse-grid correction. We did not implement a coarse space.
IF ASKED about theory: the standard one-level bound gives a condition number of roughly (1 + H/delta)/H^2, with H the strip width. Both trends fit it. Say "consistent with", not "proven", because this is one mesh.

For each strip count, increasing ell from 0 to 4 reduces the measured number of iterations. At fixed ell, increasing p raises the iteration count in these cases. Larger overlap increases each local matrix and the work per local solve. Fewer iterations alone do not identify the fastest total configuration.
Source: results/exercise_8.csv. This figure reads the saved CSV and does not infer a general monotonicity theorem.
-->

---

# Overlap trades local work for convergence

At $N=64$, the baseline counts are **259 for CG** and **48 for SSOR-PCG**.

| Strips $p$ | $\ell=0$ | $\ell=1$ | $\ell=2$ | $\ell=4$ |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 38 | 23 | 18 | 13 |
| 4 | 55 | 32 | 25 | 18 |
| 8 | 67 | 40 | 31 | 29 |

Entries show AS-PCG iterations. Compare **setup + solve** for a new system.

<!--
SAY:
- Every AS-PCG run beats plain CG (259 iterations).
- Best case: p=2, ell=4 with 13 iterations.
- Caveat: p=8, ell=0 needs 67 iterations, which is worse than SSOR-PCG (48). Domain decomposition does not always win.
- Diminishing returns: at p=8, ell=2 to ell=4 only goes from 31 to 29.
- Overlap costs local work: with p=2, ell=4 each local system has about 65 x 37 unknowns instead of 65 x 33.
- Setup is paid once, so with many right-hand sides its cost is shared.

The p=2, ell=4 case achieves the lowest iteration count in this study, but we cannot claim it is the fastest with the current timing precision. For repeated right-hand sides, local setup can be amortised. For p=8 and ell=0, AS-PCG even needs more iterations than SSOR-PCG, which is a useful reminder that domain decomposition is not uniformly better. See the backup timing table for the measured setup and solve values.
Source: results/exercise_8.csv.
-->

---

# Preconditioning improves convergence here

- Direct-solve errors support second-order accuracy
- SSOR convergence deteriorates under refinement at fixed $\omega$
- SSOR-PCG reduces iterations substantially in the tested cases
- Schwarz overlap improves iteration counts while enlarging local solves


<!--
SAY:
- Back to slide 2: which method handles refinement best?
- The discretisation is second-order accurate.
- SSOR gets worse as the mesh is refined (factor 0.58 -> 0.95; 40 -> 351 iterations).
- Preconditioning clearly reduces iterations (N=32: CG 130, SSOR-PCG 27).
- Schwarz overlap reduces iterations but makes the local solves bigger.
- Limitation: the timings are too short to rank the methods by CPU time.

Close by returning to the question: which method handles refinement best? The current iteration evidence favours preconditioning. A firm wall-clock or CPU ranking needs better timing measurements. No parallel performance was measured, and the Schwarz study uses one fixed mesh rather than establishing mesh-independent convergence.
Sources: results/exercise_2.csv through exercise_8.csv; docs/final_project_check.md.
-->

---

<!-- _class: compact -->

# Backup: factored SSOR preconditioner

For $A=D-E-F$, forward then backward substitution gives

$$
M_{\mathrm{SSOR}}=\frac{(D-\omega E)D^{-1}(D-\omega F)}{\omega(2-\omega)}.
$$

Apply the inverse to the residual:

$$
z=\omega(2-\omega)(D-\omega F)^{-1}D(D-\omega E)^{-1}r.
$$

For SPD $A$ and $0<\omega<2$, this preconditioner is SPD.

<!--
Read products from right to left when applying them. Solve with D-omega E first, multiply by D, then solve with D-omega F and scale. The matrix A is SPD independently of omega. The omega interval guarantees the appropriate SSOR properties.
Source: src/utils/solvers.py; docs/question_5_comparison.md; written report Question 3 Equation (20).
-->

---

<!-- _class: compact -->

# Backup: Schwarz setup and solve timings

Fixed $N=64$. All values are process CPU seconds.

| $p$ | $\ell$ | Setup | Solve | Setup + solve |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 0 | 0.015625 | 0.046875 | 0.062500 |
| 2 | 4 | 0.015625 | 0.000000 | 0.015625 |
| 4 | 0 | 0.015625 | 0.031250 | 0.046875 |
| 4 | 4 | 0.015625 | 0.015625 | 0.031250 |
| 8 | 0 | 0.015625 | 0.031250 | 0.046875 |
| 8 | 4 | 0.015625 | 0.046875 | 0.062500 |

A recorded zero is below usable timing resolution. Repeat before ranking.

<!--
IF ASKED why every value is a multiple of 0.015625: time.process_time() on Windows uses GetProcessTimes(). Windows adds CPU time one scheduler tick at a time, and the timer runs at 64 Hz, so one tick is 1/64 s = 0.015625 s. A solve that finishes between two ticks records 0. The fix: larger N, or repeat each solve many times and average. perf_counter has high resolution but measures wall-clock time, not the CPU time the assignment asks for.

This is a subset of the full ell=0,1,2,4 study. We include the endpoints for each p to illustrate the trade-off and the limitations of these short measurements. All setup-plus-solve values are arithmetic sums of the two saved CSV fields. Do not interpret the zero solve time as no work or report a speedup obtained by dividing by zero.
Source: results/exercise_8.csv, main saved snapshot. Setup contains index construction, local matrix extraction and factorisation.
-->

---

# Backup: correctness checks and reproducibility

**Eight tests pass**, including:

- Symmetry, positive definiteness and boundary values
- Second-order accuracy and iterative/direct agreement
- Explicit forward/backward sweeps and Schwarz inverse actions
- True residual termination and iteration-limit handling

Run the project with `python -m src.main` in its virtual environment.

<!--
Further detail: the independent dense local inverse references are used only for tiny test matrices, never in the production Schwarz implementation. Checks establish evidence for the tested cases, not a proof over all possible inputs. Requirements use minimum versions, so bitwise identical timings or histories across machines are not guaranteed. Review outputs live separately under results/final_check. Source code is in src/, tests in tests/test_numerics.py, and the review in docs/final_project_check.md.
-->
