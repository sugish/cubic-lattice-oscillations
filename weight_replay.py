"""Compare filtered lattice sums by exact prime exponents in the -23 and -31 fields."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from itertools import accumulate
from math import fsum, log, prod

from cm.check_cm import primes
from index_cancellation import theta_coefficients as good_theta23
from index_lcm import cubic_index, good_lcm
from index_second_field import repeated as repeated31, theta_coefficients as full_theta31


def convolve(a, b):
    limit = len(a) - 1
    result = [0] * (limit + 1)
    for d in range(1, limit + 1):
        if a[d]:
            for m in range(1, limit // d + 1):
                if b[m]:
                    result[d*m] += a[d] * b[m]
    return result


def factor_table(limit, prime_list):
    factors = [[] for _ in range(limit + 1)]
    for p in prime_list:
        for m in range(p, limit + 1, p):
            reduced, exponent = m, 0
            while reduced % p == 0:
                reduced //= p
                exponent += 1
            factors[m].append((p, exponent))
    return factors


def build_weights(a, q, prime_list, factors):
    limit = len(a) - 1
    squares = {j*j % q for j in range(1, q)}
    half_local, inv_local = {}, {}
    for p in prime_list:
        power, half = p, [1]
        while power <= limit:
            e = len(half)
            half.append(Fraction(a[power] - sum(half[j]*half[e-j] for j in range(1, e)), 2))
            power *= p
        half_local[p] = half
        chi = 0 if p == q else (1 if p % q in squares else -1)
        inv_local[p] = (1, -a[p], chi)

    names = ("full", "squarefree", "cube-free", "fourth-free", "coprime30", "type-filter",
             "Omega<=1", "Omega<=2", "Omega<=3", "prime-powers", "omega<=2",
             "half-Omega", "L^1/2", "L^-1", "unit", "shift-h=1", "shift-h=2")
    table = {name: [0] * (limit + 1) for name in names}
    for n in range(1, limit + 1):
        fac = factors[n]
        omega = sum(e for p, e in fac)
        highest = max((e for p, e in fac), default=0)
        for k, name in ((2, "squarefree"), (3, "cube-free"), (4, "fourth-free")):
            table[name][n] = a[n] if highest < k else 0
        table["full"][n] = a[n]
        table["shift-h=1"][n] = Fraction(a[n], n)
        table["shift-h=2"][n] = Fraction(a[n], n*n)
        table["coprime30"][n] = a[n] if all(p not in (2, 3, 5) for p, e in fac) else 0
        # At complete splitting keep e<=2, at 3-cycles e<=1, at transpositions e=0.
        table["type-filter"][n] = a[n] if all(e <= {2: 2, -1: 1, 0: 0}[a[p]] for p, e in fac) else 0
        for k in (1, 2, 3):
            table[f"Omega<={k}"][n] = a[n] if omega <= k else 0
        table["prime-powers"][n] = a[n] if len(fac) <= 1 else 0
        table["omega<=2"][n] = a[n] if len(fac) <= 2 else 0
        table["half-Omega"][n] = Fraction(a[n], 2 ** omega)
        table["L^1/2"][n] = prod(half_local[p][e] for p, e in fac)
        table["L^-1"][n] = prod(inv_local[p][e] if e <= 2 else 0 for p, e in fac)
        table["unit"][n] = int(n == 1)
    assert convolve(table["L^1/2"], table["L^1/2"]) == a
    assert convolve(table["L^-1"], a) == table["unit"]
    for k, name in ((2, "squarefree"), (3, "cube-free"), (4, "fourth-free")):
        # (1 - a_p T + chi_p T^2)*sum_{j<k}a(p^j)T^j.
        quotient = [0] * (limit + 1)
        for n in range(1, limit + 1):
            local = []
            for p, e in factors[n]:
                if e == k:
                    local.append(-a[p ** e])
                elif e == k + 1:
                    local.append(inv_local[p][2] * a[p ** (k-1)])
                else:
                    local.append(0)
            quotient[n] = prod(local)
        assert quotient == convolve(table[name], table["L^-1"])
    # Coefficients of z*d(log L(s,z))/dz are supported on p^j, with Frobenius-power traces.
    trace_layers = [[0] * (limit + 1) for _ in range(4)]
    for p in prime_list:
        if p != q:
            prev, trace = 2, a[p]
            chi = inv_local[p][2]
            for j in range(1, 4):
                if p ** j <= limit:
                    trace_layers[j][p ** j] = trace
                prev, trace = trace, a[p]*trace - chi*prev
    layers = [table["unit"]]
    for j in range(1, 4):
        rhs = [0] * (limit + 1)
        for i in range(1, j + 1):
            term = convolve(trace_layers[i], layers[j-i])
            rhs = [u + v for u, v in zip(rhs, term)]
        layer = [v if sum(e for p, e in fac) == j else 0 for v, fac in zip(a, factors)]
        assert [j*v for v in layer] == rhs
        layers.append(layer)
    return table


def log_value(exponents):
    return fsum(float(e)*log(p) for p, e in exponents.items())


def run(q, targets, through):
    wanted = set(targets) | set(range(1, through + 1))
    limit = max(wanted)
    if q == 23:
        a = good_theta23(limit)
    else:
        a = [v if n % 31 else 0 for n, v in enumerate(full_theta31(limit))]
    prime_list = list(primes(limit))
    factors = factor_table(limit, prime_list)
    weights = build_weights(a, q, prime_list, factors)

    @cache
    def lattice_exponents(m):
        if q == 23:
            modulus = good_lcm(m)
            ratio = Fraction(cubic_index(m, modulus), modulus)
        else:
            ratio = repeated31(m)
        top, bottom = ratio.numerator, ratio.denominator
        result = {}
        for p in prime_list:
            if p > m or top == bottom == 1:
                break
            e = 0
            while top % p == 0:
                top //= p
                e += 1
            while bottom % p == 0:
                bottom //= p
                e -= 1
            if e:
                result[p] = e
        assert top == bottom == 1
        return result

    for name, w in weights.items():
        prefix = list(accumulate(w))
        for n in sorted(wanted):
            actual = {}
            d = 1
            while d <= n:
                cutoff = n // d
                end = n // cutoff
                weight = prefix[end] - prefix[d-1]
                if weight:
                    for p, e in lattice_exponents(cutoff).items():
                        actual[p] = actual.get(p, 0) + e*weight
                d = end + 1
            expected = {}
            for p in prime_list:
                if p > n:
                    break
                if a[p]:
                    power, exponent = p, 0
                    while power <= n:
                        exponent += a[p] * prefix[n // power]
                        power *= p
                    if exponent:
                        expected[p] = exponent
            assert {p: e for p, e in actual.items() if e} == expected, (q, name, n)
            if n in targets:
                print(f"{q:2d} {n:5d} {name:12s} {log_value(expected): .8f}")
    print(f"q={q}: {len(weights)} weights, {len(wanted)} cutoffs, coefficient identities through {limit}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int, nargs="*", default=[118, 4096])
    parser.add_argument("--through", type=int, default=96)
    options = parser.parse_args()
    if options.through < 0 or any(n < 1 for n in options.N):
        parser.error("positive N and nonnegative --through required")
    for discriminant in (23, 31):
        run(discriminant, options.N, options.through)
