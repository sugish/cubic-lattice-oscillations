"""Similitude-p line embeddings into binary Hermitian lattices at discriminant -23."""

from math import isqrt

from hermitian_flags import IDEALS, NORMS, multiple_of_ideal_member, norm


def line_norm_counts(source, target, limit):
    den = NORMS[source]
    scale = den * NORMS[target]
    maximum = limit * scale
    counts = [0] * (limit + 1)
    v_bound = isqrt(4 * maximum // 23)
    for v in range(-v_bound, v_bound + 1):
        # (2u+v)^2 <= 4*maximum-23v^2.
        width = isqrt(4 * maximum - 23 * v * v)
        for u in range(-((width + v) // 2), (width - v) // 2 + 1):
            n, remainder = divmod(norm(u, v), scale)
            if remainder:
                continue
            if all(multiple_of_ideal_member(u*a - 6*v*b, u*b + v*a + v*b, den, IDEALS[target])
                   for a, b in IDEALS[source]):
                counts[n] += 1
    return counts


def convolve_at(a, b, n):
    return sum(a[k] * b[n-k] for k in range(n + 1))


def first_matrix(counts, n):
    # Divide by the two isometries of the source line. n>0 gives a free action.
    rows = []
    for i in range(3):
        row = []
        for j in range(3):
            count = convolve_at(counts[j][0], counts[j][i], n)
            assert count % 2 == 0
            row.append(count // 2)
        rows.append(row)
    return rows


def binary_theta(a, b, c, bound):
    counts = [0] * (bound + 1)
    # 4*a*Q = (2*a*x+b*y)^2 + 23*y^2, b=1 in the two forms used.
    y_bound = isqrt(4*a*bound // 23)
    for y in range(-y_bound, y_bound + 1):
        x_bound = isqrt(4*a*bound) + abs(y)
        for x in range(-x_bound, x_bound + 1):
            n = a*x*x + b*x*y + c*y*y
            if n <= bound:
                counts[n] += 1
    return counts


def run(limit=1000):
    counts = [[line_norm_counts(i, j, limit) for j in range(3)] for i in range(3)]
    principal = binary_theta(1, 1, 6, limit)
    other = binary_theta(2, 1, 3, limit)
    for i in range(3):
        for j in range(3):
            assert counts[i][j] == (principal if i == j else other)
    primes = [p for p in range(2, limit+1) if all(p % d for d in range(2, isqrt(p)+1))]
    divisible, zero = [], []
    for p in primes:
        h = first_matrix(counts, p)
        contrast = [2*row[0] - row[1] - row[2] for row in h]
        gap = contrast[0] - contrast[1]
        assert 2*gap == 2*convolve_at(principal,principal,p) - convolve_at(principal,other,p) - convolve_at(other,other,p)
        if gap and gap % p == 0:
            divisible.append(p)
        if not gap:
            zero.append(p)
        if p in (5, 13, 59):
            print(f"p={p}: matrix={h}, image={contrast}, contrast={gap}")
    print(f"p <= {limit}: nonzero contrast divisible by p: {divisible}; zero contrast: {zero}")


if __name__ == "__main__":
    run()
