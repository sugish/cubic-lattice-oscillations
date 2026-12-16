"""Exact finite checks for the two cubic fields in the coefficient formula.

Run with python -B paper/equivalence/check_coefficients.py from the repo root.
We exponentiate logarithms and clear height denominators. No zeros, contour
integrals or analytic error estimates are certified by this calculation.
"""
from fractions import Fraction
from math import factorial, isqrt, prod

LIMIT = 1024
PRIMES = [p for p in range(2, LIMIT + 1)
          if all(p % d for d in range(2, isqrt(p) + 1))]


def norms(h):
    """Route 1. Factor x^3+h(x+1) by counting roots, then use ideal floors."""
    # Both discriminants are squarefree, so the power basis is integral.
    # Two distinct roots mean one repeated factor, counted only once.
    factors, norm = {}, [1] * (LIMIT + 1)
    for p in PRIMES:
        roots = sum((x**3 + h*(x+1)) % p == 0 for x in range(p))
        degrees = [(3,), (1, 2), (1, 1), (1, 1, 1)][roots]
        assert (roots == 2) == (p == 27 + 4*h)
        factors[p] = degrees
        for f in degrees:
            q = power = p**f
            while power <= LIMIT:
                for n in range(power, LIMIT + 1):
                    norm[n] *= q**(n // power)
                power *= q
    return factors, norm


def frobenius(h, p, j):
    """Degree of gcd(x^(p^j)-x, x^3+h(x+1)) over F_p, including ramification."""
    # Binary powering modulo the cubic, in ascending coefficient order.
    a, b, c = 1, 0, 0
    for bit in bin(p**j)[2:]:
        a, b, c = ((a*a - 2*h*b*c) % p,
                   (2*a*b - h*(2*b*c+c*c)) % p,
                   (b*b + 2*a*c - h*c*c) % p)
        if bit == "1":
            a, b, c = -h*c % p, (a-h*c) % p, b
    u, v = [h % p, h % p, 0, 1], [a, (b-1) % p, c]
    while True:
        while v and not v[-1]:
            v.pop()
        if not v:
            return len(u) - 1
        while len(u) >= len(v):
            scale = u[-1] * pow(v[-1], -1, p)
            for i, value in enumerate(reversed(v), 1):
                u[-i] = (u[-i] - scale*value) % p
            u.pop()
        u, v = v, u


def coefficients(h):
    """Route 2. Sieve exp(B_K(n)) using Lambda_K(p^j)/log p from gcds."""
    values = dict.fromkeys(range(1, LIMIT + 1), 1)
    for p in PRIMES:
        j, power = 1, p
        while j <= 3 or power <= LIMIT:
            weight = frobenius(h, p, j)
            # Retain three prime powers for recovery even beyond the sieve.
            if power > LIMIT:
                values[power] = values[power//p] * p**weight
            for n in range(power, LIMIT + 1, power):
                values[n] *= p**weight
            j, power = j+1, power*p
    return values


def recover(values, p):
    """Invert the increments at p^j to recover each local Euler factor."""
    degrees = []
    for j in (1, 2, 3):
        # Read the successive p-powers of the exponentiated B sequence.
        weight = 0
        value, remainder = divmod(values[p**j], values[p**(j-1)])
        assert not remainder and value > 0
        while value % p == 0:
            value //= p
            weight += 1
        extra, remainder = divmod(weight - sum(f for f in degrees if j % f == 0), j)
        assert value == 1 and extra >= 0 and not remainder
        degrees.extend([j] * extra)
    return tuple(degrees)


def check_twist(delta, norm, values, k):
    # X = H/(2*pi) = a/2. Test both sides of an endpoint and the endpoint.
    for offset in (-1, 0, 1):
        a = 2*k*(LIMIT // k) + offset
        n, r = divmod(a, 2*k)
        # Untwisted left sum at H/k from ideal norms. Twisted left sum at H
        # from the sparse multiples of k, independently of the floor n.
        left1 = Fraction(factorial(n)**3 * delta**n, norm[n])
        leftk = prod(Fraction(m**3 * delta, values[m//k])
                     for m in range(k, a//2 + 1, k))
        # exp(2*(k M_1(H/k) - M_k(H))) for the finite terms only.
        actual = (left1 / leftk)**(2*k) * values[k]**a
        target = Fraction(norm[k], norm[k-1]*k**3)**a * k**(3*r)
        assert actual == target, (delta, k, a, n, r)


def check(h):
    delta = 27 + 4*h
    factors, norm = norms(h)
    values = coefficients(h)
    for k in range(1, LIMIT + 1):
        assert norm[k] == norm[k-1] * values[k], (delta, k)
        check_twist(delta, norm, values, k)
    for p in PRIMES:
        assert recover(values, p) == factors[p], (delta, p)
    print(f"D=-{delta}: {len(PRIMES)} Euler factors, {LIMIT} increments, "
          f"{3*LIMIT} two-height checks, "
          f"exp(B(3))={values[3]}")
    return values


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    first, second = check(-1), check(1)
    assert (first[3], second[3]) == (1, 3)
    print("B_{-23}(3) - B_{-31}(3) = -log 3")
