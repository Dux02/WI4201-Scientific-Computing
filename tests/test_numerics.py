"""Mathematical checks independent of the experiment output."""
import unittest
import csv
import tempfile
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import spsolve
from src.utils.problem import assemble
from src.utils.solvers import SSOR, AdditiveSchwarz, SolverResult, pcg, ssor
from src.utils.timing import timed
from src.utils.timing import TimedResult
from src.exercises import exercise_4

class NumericalChecks(unittest.TestCase):
    def test_symmetry_and_positive_definiteness(self):
        system = assemble(4)
        dense = system.A.toarray()
        np.testing.assert_allclose(dense, dense.T)
        self.assertGreater(np.linalg.eigvalsh(dense).min(), 0)

    def test_second_order_error(self):
        errors = []
        for N in (8, 16, 32):
            system = assemble(N)
            solution = spsolve(system.A, system.rhs)
            errors.append(np.max(np.abs(solution-system.exact)))
            grid = solution.reshape(N+1, N+1)
            exact = system.exact.reshape(N+1, N+1)
            np.testing.assert_allclose(grid[[0, -1]], exact[[0, -1]], atol=1e-12)
            np.testing.assert_allclose(grid[:, [0, -1]], exact[:, [0, -1]], atol=1e-12)
        for ratio in np.array(errors[:-1])/errors[1:]:
            self.assertTrue(3.7 < ratio < 4.3)

    def test_solvers_and_true_residual(self):
        system = assemble(8)
        reference = spsolve(system.A, system.rhs)
        pre = SSOR(system.A)
        results = [ssor(system.A, system.rhs, pre), pcg(system.A, system.rhs), pcg(system.A, system.rhs, pre)]
        for ell in (0, 1, 2, 4):
            schwarz = AdditiveSchwarz(system.A, 8, 4, ell)
            self.assertEqual(len(set(np.concatenate(schwarz.indices))), system.n)
            if ell == 0:
                self.assertEqual(sum(map(len, schwarz.indices)), system.n)
            results.append(pcg(system.A, system.rhs, schwarz))
        for result in results:
            self.assertTrue(result.converged)
            np.testing.assert_allclose(result.solution, reference, atol=1e-8)
            residual = np.linalg.norm(system.rhs-system.A@result.solution)/np.linalg.norm(system.rhs)
            self.assertLessEqual(residual, 1e-10)
            self.assertAlmostEqual(residual, result.residuals[-1])

    def test_timing_preserves_result(self):
        measured = timed(lambda x: x+1, 2)
        self.assertEqual(measured.value, 3)
        self.assertGreaterEqual(measured.seconds, 0)

    def test_ssor_matches_explicit_forward_backward_sweep(self):
        system = assemble(4)
        A = system.A.toarray()
        initial = np.linspace(-0.2, 0.3, system.n)
        for omega in (0.7, 1.0, 1.5, 1.9):
            expected = initial.copy()
            for indices in (range(system.n), range(system.n-1, -1, -1)):
                for i in indices:
                    off_diagonal = A[i] @ expected - A[i, i]*expected[i]
                    expected[i] = (1-omega)*expected[i] + omega*(system.rhs[i]-off_diagonal)/A[i, i]
            actual = initial + SSOR(system.A, omega)(system.rhs-system.A@initial)
            np.testing.assert_allclose(actual, expected, atol=1e-13)

    def test_schwarz_action_and_positive_definiteness(self):
        system = assemble(4)
        for p in (1, 2, 4):
            for ell in (0, 1, 2, 4):
                pre = AdditiveSchwarz(system.A, system.N, p, ell)
                explicit = np.zeros((system.n, system.n))
                for indices in pre.indices:
                    local = system.A[indices][:, indices].toarray()
                    explicit[np.ix_(indices, indices)] += np.linalg.inv(local)
                vector = np.linspace(-1, 1, system.n)
                np.testing.assert_allclose(pre(vector), explicit@vector, atol=1e-12)
                np.testing.assert_allclose(explicit, explicit.T, atol=1e-12)
                self.assertGreater(np.linalg.eigvalsh(explicit).min(), 0)

    def test_zero_rhs_and_iteration_limit(self):
        system = assemble(4)
        pre = SSOR(system.A)
        for solve in (lambda b, limit: ssor(system.A, b, pre, max_iterations=limit),
                      lambda b, limit: pcg(system.A, b, max_iterations=limit)):
            zero = solve(np.zeros_like(system.rhs), 10)
            self.assertTrue(zero.converged)
            self.assertEqual(zero.iterations, 0)
            limited = solve(system.rhs, 1)
            self.assertFalse(limited.converged)
            self.assertEqual(limited.iterations, 1)

    def test_ratio_table_handles_short_histories(self):
        results = {
            2: TimedResult(SolverResult(np.zeros(9), np.array([1.0, 0.1]), True), 0.0),
            4: TimedResult(SolverResult(np.zeros(25), 0.5**np.arange(8), False), 0.0),
        }
        with tempfile.TemporaryDirectory() as directory:
            exercise_4.run(results, Path(directory))
            with (Path(directory)/"exercise_4.csv").open(newline="") as stream:
                rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["ratio_2"], "")
        self.assertEqual(float(rows[1]["ratio_5"]), 0.5)

if __name__ == '__main__':
    unittest.main()
