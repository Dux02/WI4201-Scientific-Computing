"""Run with python -m src.main from the repository root."""
import argparse
from pathlib import Path
from .exercises import exercise_1, exercise_2, exercise_3, exercise_4, exercise_5, exercise_6, exercise_7, exercise_8

def main():
    parser = argparse.ArgumentParser(description="WI4201 exercises 1-8")
    parser.add_argument("--levels", nargs="+", type=int, default=[3, 4, 5])
    parser.add_argument("--schwarz-level", type=int, default=6)
    parser.add_argument("--strips", nargs="+", type=int, default=[2, 4, 8])
    parser.add_argument("--overlaps", nargs="+", type=int, default=[0, 1, 2, 4])
    parser.add_argument("--max-iterations", type=int, default=100000)
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    if min(args.levels) < 1 or args.schwarz_level < 1 or args.max_iterations < 1:
        parser.error("levels and max-iterations must be positive")
    N = 2**args.schwarz_level
    if any(p < 1 or N % p for p in args.strips) or min(args.overlaps) < 0:
        parser.error("strips must divide the fixed N and overlaps must be nonnegative")
    args.output.mkdir(parents=True, exist_ok=True)
    systems = [exercise_1.run(2**q) for q in sorted(set(args.levels))]
    exercise_2.run(sorted(set(args.levels)), args.output)
    results = exercise_3.run(systems, args.output, args.max_iterations)
    exercise_4.run(results, args.output)
    exercise_5.run(results, args.output)
    cg_rows = exercise_6.run(systems, results, args.output, args.max_iterations)
    fixed = exercise_1.run(N)
    exercise_7.run(fixed, args.strips[0], args.overlaps[0], args.output, args.max_iterations)
    as_rows = exercise_8.run(fixed, args.strips, args.overlaps, args.output, args.max_iterations)
    if any(not r.value.converged for r in results.values()) or any(not row["converged"] for row in cg_rows+as_rows):
        raise RuntimeError("Some solvers reached the iteration limit; inspect CSV files")
    print(f"Exercises 1-8 complete. Tables and plots: {args.output.resolve()}")

if __name__ == "__main__":
    main()
