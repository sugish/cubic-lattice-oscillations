"""Discriminant -31: compare cubic jet lattices to independent binary norm forms."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import gcd, isqrt, log, sqrt

from cm.check_cm import determinant, primes
from index_lcm import dirichlet_psi, good_lcm, good_primorial, iroot, mobius_table


def theta_coefficients(limit):
    """Use 4a Q(x,y) = (2ax+y)^2 + 31y^2 to visit both ellipses exactly."""
    result = [0] * (limit + 1)
    for a, c, sign in ((1, 8, 1), (2, 4, -1)):
        max_y = isqrt(4*a*limit // 31)
        for y in range(-max_y, max_y + 1):
            bound = isqrt(4*a*limit - 31*y*y)
            for x in range(-((bound+y) // (2*a)), (bound-y) // (2*a) + 1):
                result[a*x*x + x*y + c*y*y] += sign
    assert all(v % 2 == 0 for v in result)
    return [v // 2 for v in result]


@cache
def cubic_index(n, modulus):
    # alpha*(a,b,c)=(-c,a-c,b) for alpha^3+alpha+1=0.
    a, b, c = 1, 0, 0
    for j in range(n):
        a, b, c = (-c-j*a) % modulus, (a-c-j*b) % modulus, (b-j*c) % modulus
    cols = ((modulus,0,0), (0,modulus,0), (0,0,modulus),
            (a,b,c), (-c,a-c,b), (-b,-c-b,a-c))
    return gcd(*(determinant(minor) for minor in combinations(cols, 3)))


@cache
def quadratic_index(n):
    modulus = good_lcm(n, 31)
    a, b = 1, 0
    for j in range(n):
        a, b = (-8*b-j*a) % modulus, (a+b-j*b) % modulus
    cols = ((modulus,0), (0,modulus), (a,b), (-8*b,a+b))
    return gcd(*(x*v-y*u for (x,y), (u,v) in combinations(cols, 2)))


@cache
def repeated(n):
    modulus = good_lcm(n, 31)
    return Fraction(cubic_index(n, modulus), modulus)


def log_ratio(r):
    return log(r.numerator) - log(r.denominator)


def run(targets, through):
    wanted = set(range(1, through + 1)) | set(targets)
    limit = max(wanted)
    full = theta_coefficients(limit)
    good = full.copy()
    for n in range(31, limit + 1, 31):
        good[n] -= full[n // 31]
    assert good[1] == 1 and full[2] == -1
    reference = dirichlet_psi(good, wanted)
    rational_primes = set(primes(limit)) - {31}
    prime_only = Fraction(1)
    factorial_ratios = [Fraction(1)]
    modulus = 1
    mu = mobius_table(128)
    for n in range(1, limit + 1):
        if n in rational_primes:
            prime_only *= Fraction(n) ** full[n]
        if n not in wanted:
            continue
        r, t = isqrt(n), iroot(n, 3)
        c2 = Fraction(good_lcm(r, 31)**2, quadratic_index(r))
        c3 = Fraction(good_lcm(t, 31)*quadratic_index(t), cubic_index(t, good_lcm(t, 31)))
        first = repeated(n)
        corrected = first * c2 * c3
        radical = good_primorial(n, 31)
        assert corrected == reference[n] and Fraction(cubic_index(n, radical), radical) == prime_only, n
        if n <= min(through, 128):
            modulus *= n
            while modulus % 31 == 0:
                modulus //= 31
            factorial_ratios.append(Fraction(cubic_index(n, modulus), modulus))
            recovered = Fraction(1)
            for d in range(1, n + 1):
                if mu[d]:
                    recovered *= factorial_ratios[n // d] ** mu[d]
            assert recovered == first, n
        if n in targets:
            # Signed theta-weighted convolution for the geometry comparison.
            weighted = Fraction(1)
            absolute = Fraction(1)
            for d in range(1, n + 1):
                if good[d]:
                    factor = repeated(n // d)
                    weighted *= factor ** good[d]
                    absolute *= max(factor, 1 / factor) ** abs(good[d])
            print(f"{n:6d} {log_ratio(first): .9f} {log_ratio(corrected): .9f}"
                  f" {log_ratio(prime_only): .9f} {log_ratio(c2*c3)/sqrt(n): .9f}"
                  f" {log_ratio(weighted): .9f} {log_ratio(absolute): .9f}")
    print(f"Exact theta/lattice comparisons passed at {len(wanted)} cutoffs;"
          f" factorial inversion through {min(through, 128)}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int, nargs="*", default=[118, 1000, 4096, 8192])
    parser.add_argument("--through", type=int, default=1024)
    args = parser.parse_args()
    if args.through < 0 or any(n < 1 for n in args.N):
        parser.error("positive N and nonnegative --through required")
    run(args.N, args.through)
