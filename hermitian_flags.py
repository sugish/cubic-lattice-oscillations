"""Unitary isometric embeddings of small decomposable lattices over Q(sqrt(-23)).

Counts actual sublattices (parametrizations differing by source automorphisms
give the same sublattice). This tests the representation-count part of a theta
kernel, not a composition of global automorphic theta integrals.
"""

from itertools import permutations, product
from math import factorial, isqrt, prod


# Lattice bases in O = Z[w], w^2 = w - 6.  Each pair encodes a+b*w.
IDEALS = (((1, 0), (0, 1)), ((2, 0), (0, 1)), ((2, 0), (-1, 1)))
NORMS = (1, 2, 2)


def norm(a, b):
    return a * a + a * b + 6 * b * b


def multiple_of_ideal_member(x, y, denominator, ideal):
    (a, b), (c, d) = ideal
    determinant = (a * d - b * c) * denominator
    return (d * x - c * y) % determinant == 0 and (a * y - b * x) % determinant == 0


def unit_maps(source, target):
    # c*I_source in I_target implies c in I_target*conj(I_source)/N(I_source).
    # N(c)*N(I_source)/N(I_target)=1.  For c=(u+vw)/den, this forces
    # (2u+v)^2 + 23v^2 = 4*N(I_source)*N(I_target).
    den = NORMS[source]
    required = den * NORMS[target]
    maps = []
    for v in range(-isqrt(4 * required // 23), isqrt(4 * required // 23) + 1):
        for u in range(-4, 5):  # required <= 4 forces |u| <= 2 when v=0
            if norm(u, v) != required:
                continue
            for a, b in IDEALS[source]:
                x, y = u * a - 6 * v * b, u * b + v * a + v * b
                if not multiple_of_ideal_member(x, y, den, IDEALS[target]):
                    break
            else:
                maps.append((u, v, den))
    return maps


def summands(rank, ideal):
    return [0] * (rank - 1) + [ideal]


def embedding_count(source, target, unit_counts):
    # Norm ratios of nonzero line maps are positive integers. Each source
    # summand therefore uses exactly one (distinct) target coordinate.
    return sum(
        prod(unit_counts[source[k]][i] for k, i in enumerate(target[j] for j in indices))
        for indices in permutations(range(len(target)), len(source))
    )


def incidence(rank, unit_counts):
    matrix = [[0] * 3 for _ in range(3)]
    for i, j in product(range(3), repeat=2):
        source = summands(rank, j)
        target = summands(rank + 1, i)
        embeddings = embedding_count(source, target, unit_counts)
        automorphisms = embedding_count(source, source, unit_counts)
        quotient, remainder = divmod(embeddings, automorphisms)
        assert remainder == 0
        matrix[i][j] = quotient
    return matrix


def compose(left, right):
    return [[sum(a * b for a, b in zip(row, col)) for col in zip(*right)] for row in left]


def run():
    unit_counts = [[len(unit_maps(i, j)) for j in range(3)] for i in range(3)]
    assert unit_counts == [[2, 0, 0], [0, 2, 0], [0, 0, 2]]
    chain = [[int(i == j) for j in range(3)] for i in range(3)]
    for rank in range(1, 7):
        step = incidence(rank, unit_counts)
        assert step == [[rank * int(i == j) + int(j == 0) for j in range(3)] for i in range(3)]
        chain = compose(step, chain)
        assert chain == [
            [factorial(rank) * (int(i == j) + rank * int(j == 0)) for j in range(3)]
            for i in range(3)
        ]
        if rank <= 3:
            print(f"rank {rank} to {rank+1}: {step}; composite: {chain}")
    print("Exact isometry and embedding enumeration agrees with the formula for steps 1..6.")


if __name__ == "__main__":
    run()
