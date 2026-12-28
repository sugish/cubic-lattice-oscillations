"""Exact checks for local-window-v01.md. No zeros or analytic estimates are tested."""
from fractions import Fraction as F
from math import factorial, prod

from check_coefficients import LIMIT, PRIMES, coefficients, norms


def valuation(n, p):
    j = 0
    while n % p == 0:
        j += 1
        n //= p
    return j


def test_cubic(h):
    delta, d = 27 + 4*h, 3
    factors, norm = norms(h)  # Direct floors from roots of the cubic.
    b = coefficients(h)      # Independent finite-field polynomial gcds.
    c = [F(1)] + [F(norm[i], norm[i-1] * i**d) for i in range(1, LIMIT+1)]
    assert all(c[i] * i**d == b[i] for i in range(1, LIMIT+1))

    def sparse(k, s):
        # Height in units of 2*pi. Exponentiate only the finite sum in (3),
        # divided by k, from an independent loop over the multiples of k.
        return prod(F(delta * m**d, b[m//k]) for m in range(k, s+1, k))

    def endpoint_ratio(k, l, u, v):
        assert u < v and k <= l
        def side(a, z):
            value = sparse(a, int(a*z))
            cut = int(z)
            assert value == F(delta**cut * a**(d*cut) * factorial(cut)**d, norm[cut])
            return value
        lhs = (side(k, u) / side(k, v)) / (side(l, u) / side(l, v))
        assert lhs == F(l, k)**(d*(int(v)-int(u)))
        # The right edge gives b[k]/b[l] after normalizing the interval.
        assert F(b[k], b[l]) * F(l, k)**d == c[k] / c[l]
        assert abs((int(v)-int(u)) - (v-u)) < 1

    four = endpoints = blocks = 0
    misses = []
    for p in PRIMES:
        for n in range(p, LIMIT//p, p):
            j = 1 + valuation(n, p)
            got = c[p*n]*c[n+1] / (c[p*(n+1)]*c[n])
            expected = p**sum(f for f in factors[p] if f > 1 and j % f == 0)
            assert got == expected, (delta, p, n)
            four += 1
            for k, l in ((n, n+1), (p*n, p*(n+1))):
                for e in (-1, 0, 1):
                    endpoint_ratio(k, l, F(16+e, 4), F(24-e, 4))
                    endpoints += 1
        for N in (4, 8, 16, 32):
            if 2*p*N > LIMIT:
                continue
            # Clear the normalization in (11) and compare exact products.
            lhs = prod(c[p*n]/c[p*n+r] for n in range(N, 2*N) for r in range(p))
            base = prod(c[N:2*N])**p / prod(c[p*N:2*p*N])
            exponent = sum(sum(f for f in factors[p] if (1+valuation(n, p)) % f == 0)
                           - d for n in range(N, 2*N))
            assert lhs == base * F(p)**(p*exponent)
            # Exact finite counterpart of 1 + A_p when Q is replaced by
            # its main term. Each nonzero defect comes from a four-term ratio.
            correction = prod(c[p*n]*c[n+1] / (c[p*(n+1)]*c[n])
                              for n in range(N, 2*N) if n % p == 0)
            ratio = lhs / correction**p
            g = factors[p].count(1)
            assert ratio == base * F(p)**(N*p*(g-d))
            # Test rounding by exponentiation. A short finite block can fail.
            if not F(p)**(N*p*(2*g-3)) < ratio**2 < F(p)**(N*p*(2*g-1)):
                misses.append((N, p))
            blocks += 1
    assert misses == [(4, 2)]
    at_three = c[9]*c[4] / (c[12]*c[3])
    assert at_three == (1 if h == -1 else 9)
    print(f"D=-{delta}: four-term={four}, endpoints={endpoints}, blocks={blocks}, "
          f"p=n=3 ratio={at_three}, finite rounding misses (N,p)={misses}")


def patterns(budget, start=1):
    for f in range(start, budget+1):
        yield (f,)
        for more in patterns(budget-f, f):
            yield (f,) + more


def test_inversion():
    # All multisets with sum <= 7. No realizability as a field is assumed.
    count = 0
    for degrees in patterns(7):
        def lam(j):
            return sum(f for f in degrees if j % f == 0)
        for p in (2, 3, 5, 11, 29, 101):
            recovered = {}
            for j in range(2, 8):
                w = lam(j) - lam(1) - sum(f*g for f, g in recovered.items() if j % f == 0)
                assert w == j * degrees.count(j)
                recovered[j] = w // j
            for n in range(1, 2*p+1):
                j = 1 + valuation(n, p)
                correction = sum(f*g for f, g in recovered.items() if j % f == 0)
                assert lam(j) - correction == degrees.count(1)
            count += 1
    print(f"local pattern/prime tests={count}")


def test_geometry():
    count = 0
    for t in (2, 3, 5, 8, 10):
        T, W, X, P, N = t**8, t**6, t**5, t**3, 4*t**2
        assert P == X*W//T and N == 4*T//W
        def pair(k, l):
            assert 1 <= k <= l <= 40*X and 2*T*(l-k) <= W*k
            u, v = F(T, k), F(T+W, l)
            assert v-u >= F(W, 2*l)
            assert T <= k*u < k*v <= T+W and T <= l*u < l*v <= T+W
        assert P <= LIMIT
        for p in PRIMES:
            if p > P:
                break
            for n in (N, 2*N-1):
                for r in (0, p-1):
                    pair(p*n, p*n+r)
                    count += 1
            j = 2
            while p**j <= 10*X:
                a = p**(j-1)
                m = (N+a-1)//a
                n = (m + int(m % p == 0))*a
                assert N <= n < N+2*a and valuation(n, p) == j-1
                pair(n, n+1)
                pair(p*n, p*(n+1))
                count += 2
                j += 1
    print(f"interval containment tests={count}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    test_cubic(-1)
    test_cubic(1)
    test_inversion()
    test_geometry()
