"""Replay both scaled embeddings, the weight-two form checks, and the rank-four witnesses."""

import json
import subprocess
from itertools import combinations
from math import factorial, gcd, prod
from pathlib import Path

from cm.check_cm import determinant, jet, norm_matrix, primes, vp
from hermitian_flags import NORMS, norm
from scaled_first import binary_theta, convolve_at, first_matrix, line_norm_counts


def apply(matrix, vector):
    return [sum(entry * value for entry, value in zip(row, vector)) for row in matrix]


def run():
    root = Path(__file__).resolve().parent
    counts = [[line_norm_counts(i, j, 59) for j in range(len(NORMS))] for i in range(len(NORMS))]
    fresh = json.loads(subprocess.check_output(["node", root / "scaled_second.js", "13", "59"]))
    recorded = json.loads((root / "scaled_second.json").read_text(encoding="utf-8-sig"))
    for p, witness, target in [(13, (2, 1), [1584, 1296, 1296]), (59, (1, 3), [21024, 16224, 16224])]:
        assert 1 + norm(*witness) == p
        second = next(r for r in fresh["results"] if r["scale"] == p)
        assert second == next(r for r in recorded["results"] if r["scale"] == p)
        first_image = apply(first_matrix(counts, p), [2, -1, -1])
        second_image = apply(second["counts"], first_image)
        assert second_image == target
        print(f"p={p}: one step {first_image}; two steps {second_image}; gap {target[0]-target[1]}")
    a = binary_theta(1, 1, 6, 36)
    b = binary_theta(2, 1, 3, 36)
    f = [(x-y)//2 for x,y in zip(a,b)]
    e = [2*x+y for x,y in zip(a,b)]
    coeff = [convolve_at(e,f,n) for n in range(37)]
    square = [convolve_at(f,f,n) for n in range(37)]
    assert coeff[1:5] == [3, 1, -5, -4] and square[1:5] == [0, 1, -2, -1]
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
    assert all(coeff[p] % p for p in small_primes)
    print("Verified the finite part of the all-primes obstruction and both rank-four witnesses.")
    for n in (13, 59, 118, 240):
        m = factorial(n)
        m //= 23**vp(m, 23)
        columns = list(zip(*norm_matrix(jet(n))))
        columns += [tuple(m if i == j else 0 for i in range(3)) for j in range(3)]
        index = gcd(*(determinant(minor) for minor in combinations(columns, 3)))
        predicted = prod(p**(sum((i**3-i-1) % p == 0 for i in range(p))*vp(m,p))
                         for p in primes(n) if p != 23)
        assert index == predicted
        if n == 118:
            print(f"n={n}: full lattice index from integer minors, v13={vp(index,13)}, v59={vp(index,59)}")


if __name__ == "__main__":
    run()
