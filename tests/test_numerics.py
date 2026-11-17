"""Mathematical checks independent of the experiment output."""
import unittest
import numpy as np
from scipy.sparse.linalg import spsolve
from src.utils.problem import assemble
from src.utils.solvers import SSOR, AdditiveSchwarz, pcg, ssor
from src.utils.timing import timed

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

if __name__ == '__main__':
    unittest.main()
