"""Check the theta-weighted lcm lattice sums without a table of prime roots."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from math import fsum, isqrt, log, prod

from cm.check_cm import eta_product, primes
from index_lcm import lattice_values, mobius_table


def theta_coefficients(limit):
    # 4*a*Q = (2*a*x+y)^2 + 23*y^2 for both forms.
    counts = [0] * (limit + 1)
    for leading, sign in ((1, 1), (2, -1)):
        ymax = isqrt(4 * leading * limit // 23)
        for y in range(-ymax, ymax + 1):
            radius = isqrt(4 * leading * limit - 23 * y * y)
            first = -((radius + y) // (2 * leading))
            last = (radius - y) // (2 * leading)
            for x in range(first, last + 1):
                n = leading * x * x + x * y + (6 // leading) * y * y
                counts[n] += sign
    assert all(count % 2 == 0 for count in counts)
    return [count // 2 if n % 23 else 0 for n, count in enumerate(counts)]


def check_second_moment(a):
    # Multiply zeta_K^* = zeta^* L_tau^* by L_chi and 1/zeta^*(2s).
    limit = len(a) - 1
    ideals = [0] * (limit + 1)
    for d in range(1, limit + 1):
        if a[d]:
            for k in range(1, limit // d + 1):
                if k % 23:
                    ideals[d * k] += a[d]
    twisted = [0] * (limit + 1)
    residues = {k * k % 23 for k in range(1, 23)}
    for d in range(1, limit + 1):
        if d % 23:
            chi = 1 if d % 23 in residues else -1
            for k in range(1, limit // d + 1):
                twisted[d * k] += chi * ideals[k]
    moments = [0] * (limit + 1)
    mu = mobius_table(isqrt(limit))
    for d in range(1, isqrt(limit) + 1):
        if mu[d] and d % 23:
            square = d * d
            for k in range(1, limit // square + 1):
                moments[square * k] += mu[d] * twisted[k]
    assert moments == [value * value for value in a]


@cache
def cutoff_ratios(n):
    repeated, corrected, _ = lattice_values(n)
    return repeated, corrected


def check_weighted(n, a, prime_list, partial):
    # Group cutoffs with identical floor(n/d) for the exact product.
    weights = {}
    mass = {}
    for d in range(1, n + 1):
        if a[d]:
            cutoff = n // d
            weights[cutoff] = weights.get(cutoff, 0) + a[d]
            mass[cutoff] = mass.get(cutoff, 0) + abs(a[d])
    repeated = Fraction(1)
    corrected = Fraction(1)
    absolute = []
    for cutoff, weight in weights.items():
        first, second = cutoff_ratios(cutoff)
        repeated *= first ** weight
        corrected *= second ** weight
        absolute.append(mass[cutoff] * abs(log(first.numerator) - log(first.denominator)))
    target = prod(Fraction(d) ** a[d] for d in range(2, n + 1) if a[d])
    assert corrected == target
    # Independently regroup the repeated trace using only rational primes
    # and their eta coefficients. The cubic congruence is never solved.
    expected = Fraction(1)
    for p in prime_list:
        if p > n:
            break
        power = p
        exponent = 0
        while power <= n:
            exponent += a[p] * partial[n // power]
            power *= p
        expected *= Fraction(p) ** exponent
    assert repeated == expected
    return log(repeated.numerator) - log(repeated.denominator), fsum(absolute)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int, nargs="*", default=[118, 512, 1000, 2048])
    args = parser.parse_args()
    if any(n < 1 for n in args.N):
        parser.error("all cutoffs must be positive")
    limit = max(args.N)
    a = theta_coefficients(limit)
    eta = eta_product(limit)
    assert a == [value if n % 23 else 0 for n, value in enumerate(eta)]
    check_second_moment(a)
    partial = [0]
    for value in a[1:]:
        partial.append(partial[-1] + value)
    prime_list = list(primes(limit))
    for n in args.N:
        signed, absolute = check_weighted(n, a, prime_list, partial)
        print(f"{n}: signed={signed:.9f}  absolute={absolute:.9f}  "
              f"sum_a_squared={sum(k*k for k in a[:n+1])}")
    print(f"Exact theta and second-moment coefficients checked through {limit}.")


if __name__ == "__main__":
    main()
