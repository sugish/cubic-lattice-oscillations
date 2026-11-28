"""Bound the variance beyond two heights using a truncated Poisson kernel."""
from math import isqrt

from flint import arb, arb_series, ctx


ctx.prec = 120
PI = arb.pi()
KAPPA = 1 / (2 * arb(2).atan())
HEIGHTS = (10000, 80000)
LIMIT = 65536


def eta_coefficients(limit):
    pentagonal = [(0, 1)]
    for j in range(1, isqrt(2 * limit) + 1):
        for sign in (-1, 1):
            k = j * (3 * j + sign) // 2
            if k <= limit:
                pentagonal.append((k, (-1) ** j))
    coeff = [0] * (limit + 1)
    for j, aj in pentagonal:
        for k, ak in pentagonal:
            n = 1 + j + 23 * k
            if n <= limit:
                coeff[n] += aj * ak
    return coeff


def log_derivative_constant(a, coeff):
    sigma = a + arb(1) / 2
    zeta = arb_series([sigma, 1], prec=2).zeta()
    cap = -2 * zeta[1] / zeta[0]
    limit = len(coeff) - 1
    prime = bytearray([1]) * (limit + 1)
    for p in range(2, limit + 1):
        if not prime[p]:
            continue
        for k in range(p * p, limit + 1, p):
            prime[k] = 0
        x = arb(p) ** (-sigma)
        if p == 23:
            deficiency = x / (1 - x)
        elif coeff[p] == -1:
            deficiency = (x + x*x) / (1 - x**3)
        elif coeff[p] == 0:
            deficiency = 2*x / (1 - x*x)
        else:
            assert coeff[p] == 2
            deficiency = 0
        cap -= arb(p).log() * deficiency
    return cap + (arb(23).sqrt() / (2*PI)).log()


def bound_block(a, cap, lo, hi, harmonic, hilbert):
    length = hi - lo + 4*a
    local_sum = (hi + 2*a + 2).log() + cap
    multiplicity = (a * local_sum).upper().floor()
    moments = [length*x + 3*PI*y for x, y in zip(harmonic, hilbert)]
    norm, first, second = moments
    derivative = second - first*first / norm
    sample = KAPPA * norm + a*(norm*derivative).sqrt()
    rem = arb("1.48") / lo**(arb(1)/4) + arb("0.127") / lo**(arb(3)/4)
    total = 2*sample.sqrt() + rem*(KAPPA*length).sqrt()
    return 2*multiplicity*local_sum*(total/lo)**2


def large_n_tail():
    x = arb(LIMIT - 1)
    l = x.log()
    return 400*(l**4/2 + l**3 + 3*l*l/2 + 3*l/2 + arb(3)/4) / x**2


def main():
    a = arb(13)/20
    cap = log_derivative_constant(a, eta_coefficients(10000))
    assert cap < 8 and a < 1
    harmonic = [arb(0) for _ in range(3)]
    hilbert = [arb(0) for _ in range(3)]
    sums = {height: arb(0) for height in HEIGHTS}
    for n in range(1, LIMIT):
        weight = 1 / arb(n)
        logn = arb(n).log()
        for j in range(3):
            harmonic[j] += weight
            hilbert[j] += (n+1)*weight
            weight *= logn
        left = 2*PI*n**2
        right = 2*PI*(n+1)**2
        if right < HEIGHTS[0]:
            continue
        full = None
        for height in HEIGHTS:
            if right < height:
                continue
            if left < height:
                sums[height] += bound_block(a, cap, arb(height), right, harmonic, hilbert)
            else:
                if full is None:
                    full = bound_block(a, cap, left, right, harmonic, hilbert)
                sums[height] += full
    tail = large_n_tail()
    print("Poisson additive constant", cap)
    print("beyond n=65536", tail)
    for height, finite in sums.items():
        print("T", height, "finite upper bound", finite, "total upper bound", finite + tail)
    assert sums[10000] + tail < arb("1.085045")
    assert sums[80000] + tail < arb("0.225689")


if __name__ == "__main__":
    main()
