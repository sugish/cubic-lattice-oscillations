"""Replay the cubic lattice checks and, with --extended, the number-field examples."""

from argparse import ArgumentParser
from pathlib import Path
from runpy import run_path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent


def check_constants():
    from flint import arb
    from factorial_first_negative import CENTER_TICKS, SCALE
    from index_constant import certified_constant

    epstein_constants = run_path(str(ROOT / "index-independent.py"))["constants"]
    for q, center in CENTER_TICKS.items():
        centered, correction, base = certified_constant(q)
        epstein = epstein_constants(q)
        for left, right in zip((base, correction, centered), epstein):
            assert left.overlaps(right), (q, left, right)
        for computed in (centered, epstein[2]):
            assert abs(computed * SCALE - center) < 1, (q, computed)
        print(f"q={q}: c by Mellin {centered}, by Epstein {epstein[2]}", flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true",
                        help="also run the Arb enclosures, finite zero sum and both number-field tables")
    args = parser.parse_args()
    if not __debug__:
        parser.error("verification requires Python assertions (disable optimization)")
    if args.extended:
        try:
            import flint
        except ModuleNotFoundError as error:
            if error.name != "flint":
                raise
            parser.error("the extended run requires python-flint==0.9.0 (see REPRODUCE.md)")

    from factorial_first_negative import main as first_negatives
    from weight_replay import run
    first_negatives()
    for q in (23, 31):
        run(q, [4096, 8192], through=256)
    print("Passed 8,772 exact comparisons (2 fields x 17 weights x 258 cutoffs).", flush=True)

    if args.extended:
        check_constants()
        for script in ("index_excursions.py", "weight_shift.py", "weight_31_zero.py",
                       "factorial_zero_moment.py",
                       "paper/number-fields/audit/check_finite.py",
                       "paper/number-fields/audit/check_four_fields.py",
                       "paper/number-fields/audit/check_gaussian.py"):
            print(f"Running {script}", flush=True)
            subprocess.run([sys.executable, "-B", script], cwd=ROOT, check=True)
        print("Passed the extended finite checks.")


if __name__ == "__main__":
    main()
