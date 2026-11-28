"""Exact lattice evaluations of the prime and prime-power sums for t^3-t-1."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import gcd, isqrt, lcm, log, prod

from cm.check_cm import ONE, eta_product, lattice_index, primes


def iroot(n, k):
    """Floor of the positive integer kth root."""
    if k == 1:
        return n
    if k == 2:
        return isqrt(n)
    low, high = 1, 1 << ((n.bit_length() + k - 1) // k)
    while high - low > 1:
        mid = (high + low) // 2
        if mid ** k <= n:
            low = mid
        else:
            high = mid
    return high if high ** k <= n else low


@cache
def good_lcm(n, excluded_prime=23):
    modulus = 1
    for value in range(2, n + 1):
        modulus = lcm(modulus, value)
    while modulus % excluded_prime == 0:
        modulus //= excluded_prime
    return modulus


def mobius_table(n):
    mu = [0] * (n + 1)
    mu[1] = 1
    for d in range(1, n + 1):
        if mu[d]:
            for m in range(2*d, n + 1, d):
                mu[m] -= mu[d]
    return mu


def good_primorial(n, excluded_prime=23):
    # The exponent of p in this product is sum_{j<=log_p(n)} mu(j) floor(log_p(n)/j).
    last = n.bit_length() - 1
    if last == 0:
        return 1
    mu = mobius_table(last)
    answer = prod(Fraction(good_lcm(iroot(n, j), excluded_prime)) ** mu[j]
                  for j in range(1, last + 1) if mu[j])
    assert answer.denominator == 1
    return answer.numerator


@cache
def cubic_index(n, modulus):
    a, b, c = ONE
    for j in range(n):
        a, b, c = (c-j*a) % modulus, (a+c-j*b) % modulus, (b-j*c) % modulus
    return lattice_index((a, b, c), modulus)


@cache
def quadratic_index(n):
    modulus = good_lcm(n)
    a, b = 1, 0
    for j in range(n):
        a, b = (-6*b-j*a) % modulus, (a+b-j*b) % modulus
    cols = ((modulus, 0), (0, modulus), (a, b), (-6*b, a+b))
    return gcd(*(x*v-y*u for (x,y), (u,v) in combinations(cols, 2)))


def lattice_values(n):
    """Three exponentiated sums: repeated trace, Frobenius powers, only primes."""
    square, cube = isqrt(n), iroot(n, 3)
    modulus = good_lcm(n)
    first = Fraction(cubic_index(n, modulus), modulus)
    correction2 = Fraction(good_lcm(square) ** 2, quadratic_index(square))
    correction3 = Fraction(good_lcm(cube) * quadratic_index(cube),
                           cubic_index(cube, good_lcm(cube)))
    radical = good_primorial(n)
    return first, first * correction2 * correction3, Fraction(cubic_index(n, radical), radical)


def eta_psi(limit, wanted):
    # Coefficients of L_tau^* and 1/L_tau^*. Exponentiate the log derivative
    # termwise in Q_{>0}; this checks exact rational values without rounding.
    eta = eta_product(limit)
    a = eta.copy()
    for n in range(23, limit + 1, 23):
        a[n] -= eta[n // 23]
    return dirichlet_psi(a, wanted), eta


def dirichlet_psi(a, wanted):
    """Exponentiated summatory coefficients of -L'(s)/L(s), from coefficients of L."""
    limit = len(a) - 1
    inverse = [0] * (limit + 1)
    inverse[1] = 1
    for k in range(1, limit + 1):
        if inverse[k]:
            for d in range(2, limit // k + 1):
                inverse[k*d] -= inverse[k] * a[d]
    increments = [Fraction(1)] * (limit + 1)
    for d in range(2, limit + 1):
        if a[d]:
            for k in range(1, limit // d + 1):
                if inverse[k]:
                    increments[k*d] *= Fraction(d) ** (a[d] * inverse[k])
    result = {}
    current = Fraction(1)
    for n in range(1, limit + 1):
        current *= increments[n]
        if n in wanted:
            result[n] = current
    return result


def check_factorial_inversion(limit):
    if limit < 1:
        return
    mu = mobius_table(limit)
    ratios = [Fraction(1)]
    modulus = 1
    for n in range(1, limit + 1):
        modulus *= n
        while modulus % 23 == 0:
            modulus //= 23
        ratios.append(Fraction(cubic_index(n, modulus), modulus))
        original = prod(ratios[n // d] ** mu[d] for d in range(1, n + 1) if mu[d])
        assert original == Fraction(cubic_index(n, good_lcm(n)), good_lcm(n)), n


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int, nargs="*", default=[118, 1000, 4096])
    parser.add_argument("--through", type=int, default=128,
                        help="also compare the exact ratios for every 1 <= n <= this bound")
    args = parser.parse_args()
    if args.through < 0 or any(n < 1 for n in args.N):
        parser.error("N must be positive and --through must be nonnegative")
    wanted = set(range(1, args.through + 1)) | set(args.N)
    check_factorial_inversion(min(128, args.through))
    checked, eta = eta_psi(max(wanted), wanted)
    # Only this separate verification of the primes-only version uses a rational prime sieve.
    primes_set = set(primes(max(wanted))) - {23}
    prime_only = Fraction(1)
    for n in range(1, max(wanted) + 1):
        if n in primes_set:
            prime_only *= Fraction(n) ** eta[n]
        if n in wanted:
            first, corrected, radical = lattice_values(n)
            assert corrected == checked[n] and radical == prime_only, n
            if n in args.N:
                def log_ratio(r):
                    return log(r.numerator) - log(r.denominator)
                print(f"{n}: repeated={log_ratio(first):.9f}  "
                      f"psi={log_ratio(corrected):.9f}  theta={log_ratio(radical):.9f}")
    print(f"Exact rational comparisons passed at {len(wanted)} cutoffs.")


if __name__ == "__main__":
    main()
