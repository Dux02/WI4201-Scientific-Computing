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

**SSOR, conjugate gradient and additive Schwarz**

Duke Bouwer, Dhania Hotwani, Daniel Moens

TU Delft / WI4201 / Group 38

<!--
Opening: How can we reduce the work required to solve a sparse Poisson system as the mesh becomes finer? We first verify the discretisation, then compare iterative solvers and investigate overlap in a domain-decomposition preconditioner.
Suggested main talk: about 12-15 minutes. The final three slides are backup material for questions.
Source: docs/WI4201_ComputerProject.pdf; source code under src/; saved results CSVs.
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
Source: assignment, numerical exercises 1-8.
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
Differentiate twice in x and y. The second derivatives are -y^2 sin(xy) and -x^2 sin(xy). On the bottom and left edges, b=0. On the top edge b=sin(x), and on the right edge b=sin(y).
Source: src/utils/problem.py; written report Question 1.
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
The ordering is x-fast, with index j*(N+1)+i in zero-based notation. Assembly starts from a one-dimensional tridiagonal matrix and uses Kronecker products. Clearing only boundary rows would destroy symmetry. The code clears rows and columns consistently and assigns boundary diagonal 1 and RHS b. An alternative diagonal 1/h^2 requires boundary RHS b/h^2 as well.
Source: src/utils/problem.py; docs/final_project_check.md.
-->

---

<!-- _class: figure -->

# The discretisation approaches second order

![w:1000](figures/discretisation.svg)

Observed orders: **1.93** and **1.98** for $N=8,16,32$.

<!--
The sparse direct solution isolates discretisation error. We plot the infinity norm of the difference from the exact nodal solution. The observed order is log(error_coarse/error_fine)/log(h_coarse/h_fine). As h halves, error approaches a reduction by four. The finest saved error is about 8.71e-7.
Source: results/exercise_2.csv. Figure produced by prepare_figures.py from the saved CSV.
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
The implementation uses time.process_time through the shared timed wrapper. This measures process CPU time rather than elapsed wall-clock time. Explicit true-residual checks add a sparse matrix-vector product to PCG. The same numerical stopping criterion is essential to a fair comparison.
Source: src/utils/timing.py; src/utils/solvers.py; assignment timing instructions.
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
We never construct a local inverse in the production solver. SciPy sparse LU objects perform each solve and are reused throughout PCG. The sum is classical additive Schwarz without overlap weighting. Every local principal matrix is SPD, and coverage makes the global sum positive definite. The corrections can be computed independently from the same global residual. Our implementation executes them serially, so this is potential parallelism rather than measured parallel speedup.
Source: src/utils/solvers.py; results/exercise_7.csv.
-->

---

<!-- _class: figure -->

# Increasing overlap reduces iterations in this study

![w:1000](figures/overlap.svg)

Fixed $N=64$, $n=4225$, one-sided extension $\delta=\ell h$.

<!--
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
The p=2, ell=4 case achieves the lowest iteration count in this study, but we cannot claim it is the fastest with the current timing precision. For repeated right-hand sides, local setup can be amortised. For p=8 and ell=0, AS-PCG even needs more iterations than SSOR-PCG, which is a useful reminder that domain decomposition is not uniformly better. See the backup timing table for the measured setup and solve values.
Source: results/exercise_8.csv.
-->

---

# Preconditioning improves convergence here

- Direct-solve errors support second-order accuracy
- SSOR convergence deteriorates under refinement at fixed $\omega$
- SSOR-PCG reduces iterations substantially in the tested cases
- Schwarz overlap improves iteration counts while enlarging local solves

**Next measurement:** repeat longer CPU runs to compare total cost reliably.

<!--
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
Read products from right to left when applying them. Solve with D-omega E first, multiply by D, then solve with D-omega F and scale. The matrix A is SPD independently of omega. The omega interval guarantees the appropriate SSOR properties. The initial uploaded report Equation (26) reverses the factors relative to the code and Equation (20); these slides use the code-consistent order.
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
