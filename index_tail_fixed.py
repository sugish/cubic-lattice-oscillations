"""Explicit critical-line variance tail using each Riemann–Siegel length separately."""

from math import isqrt

from flint import arb, arb_series, ctx

from cm.check_cm import eta_product


def euler_bound(sigma):
    """Upper bound for |L'/L(sigma+it)|, saving only certified first powers."""
    zeta = arb_series([sigma, 1], prec=2).zeta()
    bound = -2 * zeta[1] / zeta[0]
    limit = 4096
    coefficients = eta_product(limit)
    for p in range(2, limit + 1):
        if p != 23 and all(p % d for d in range(2, isqrt(p) + 1)):
            bound -= (2 - abs(coefficients[p])) * arb(p).log() / arb(p)**sigma
    return bound


def bound_tail():
    ctx.prec = 128
    sigma = arb(5) / 4
    a = sigma - arb(1) / 2
    local = a + 1 / (4*a)
    cutoff = 8192
    pi = arb.pi()
    euler = euler_bound(sigma)
    assert euler < 7
    moments = [[arb(0) for _ in range(3)] for _ in range(3)]
    total = arb(0)
    for n in range(1, cutoff):
        x = arb(n)
        t = x.log()
        for row, scale in zip(moments, (1/x, arb(1), x)):
            row[0] += scale
            row[1] += scale*t
            row[2] += scale*t*t
        if n < 112:
            continue
        lo, hi = 2*pi*x*x, 2*pi*(x+1)**2
        length = hi-lo
        bound = (hi+2).log() + euler
        harmonic = moments[0][0]
        center = moments[0][1] / harmonic
        energy = [row[0] for row in moments]
        spread = [row[2]-2*center*row[1]+center**2*row[0] for row in moments]
        # Smooth an interval expanded by q at each end using a uniform density.
        q = x/2

        def mean_square(sums):
            row_sum = pi**2/3*sums[2] + 2*harmonic*sums[1] + x*sums[0]
            return (length+1+2*q)*sums[0] + 2*row_sum/q

        first, second = mean_square(energy), mean_square(spread)
        sampled = first + (first*second).sqrt()
        rs_error = arb("1.5")/lo**(arb(1)/4)
        total += (2*a*local*(bound/lo)**2
                  * (2*sampled.sqrt() + rs_error*(length+2).sqrt())**2)

    # Sum the explicit majorant 60 (log n)^4 / n^3 by a decreasing integral.
    k = arb(cutoff-1)
    u = k.log()
    far = 30/k**2 * (u**4+2*u**3+3*u**2+3*u+arb(3)/2)
    return euler, total, far


if __name__ == "__main__":
    euler, body, far = bound_tail()
    assert body + far < arb("0.394941603")
    assert arb("0.81345233") + body + far < arb("1.208394")
    print("Euler upper bound:", euler)
    print("Finite bins upper bound:", body)
    print("Remaining integral upper bound:", far)
    print("Doubled tail upper bound:", body+far)
