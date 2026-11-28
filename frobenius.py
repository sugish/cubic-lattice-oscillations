"""Local factors of the trace-zero surface for E: y²=x³−35x−98 and t³−t−1.

Python 3 standard library. Coefficient lists are in increasing degree.
"""

from math import isqrt


def primes_through(limit):
    for n in range(2, limit + 1):
        if all(n % d for d in range(2, isqrt(n) + 1)):
            yield n


def splitting_degrees(p):
    roots = sum((t**3 - t - 1) % p == 0 for t in range(p))
    return {0: (3,), 1: (1, 2), 3: (1, 1, 1)}[roots]


def elliptic_trace(p):
    squares = {i * i % p for i in range(1, p)}
    trace = 0
    for x in range(p):
        rhs = (x**3 - 35 * x - 98) % p
        if rhs:
            trace += -1 if rhs in squares else 1
    return trace


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            result[i + j] += ai * bj
    return result


def divide_unit_constant(poly, factor):
    remainder = poly.copy()
    quotient = []
    for i in range(len(poly) - len(factor) + 1):
        coeff = remainder[i]
        quotient.append(coeff)
        for j, fj in enumerate(factor):
            remainder[i + j] -= coeff * fj
    assert not any(remainder)
    return quotient


def elliptic_power_trace(p, u, n):
    previous, current = 2, u
    for _ in range(2, n + 1):
        previous, current = current, u * current - p * previous
    return current


def surface_polynomial(p, u, degrees):
    restriction = [1]
    for d in degrees:
        factor = [0] * (2 * d + 1)
        factor[0] = 1
        factor[d] = -elliptic_power_trace(p, u, d)
        factor[2 * d] = p**d
        restriction = multiply(restriction, factor)
    return divide_unit_constant(restriction, [1, -u, p])


def power_traces(poly, max_power):
    # Newton sums for poly = det(1 - T Frob).
    rank = len(poly) - 1
    values = [rank]
    for n in range(1, max_power + 1):
        trace = -sum(poly[j] * values[n - j] for j in range(1, min(n, rank + 1)))
        if n <= rank:
            trace -= n * poly[n]
        values.append(trace)
    return values


def standard_trace(degrees, n):
    return sum(d for d in degrees if n % d == 0) - 1


def run(limit=1000, max_m=16):
    good = inert = 0
    selected = {}
    for p in primes_through(limit):
        if p in (2, 3, 7, 23):
            continue
        good += 1
        degrees = splitting_degrees(p)
        u = elliptic_trace(p)
        assert (u == 0) == (p % 7 in (3, 5, 6))
        poly = surface_polynomial(p, u, degrees)
        traces = power_traces(poly, 2 * max_m)
        for n in range(1, 2 * max_m + 1):
            assert traces[n] == elliptic_power_trace(p, u, n) * standard_trace(degrees, n)
        if u:
            continue
        inert += 1
        for m in range(1, max_m + 1):
            trace = traces[2 * m]
            assert trace == 2 * (-p)**m * standard_trace(degrees, 2 * m)
            assert trace % p**m == 0 and trace % p**(m + 1) != 0
        if p in (13, 59):
            selected[p] = (degrees, poly, [traces[n] for n in (2, 4, 6)])
    print(f"p <= {limit}, tested {good} primes, {inert} with elliptic trace zero")
    print(f"Newton sums n = 1..{2 * max_m}, exact valuation for m = 1..{max_m}")
    for p, (degrees, poly, traces) in selected.items():
        print(f"p={p}: degrees={degrees}, P(T)={poly}, traces n=2,4,6: {traces}")


if __name__ == "__main__":
    run()
