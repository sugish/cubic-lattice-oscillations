"""Certify a lower bound on the negative-part mean using eight low zeros."""

from fractions import Fraction
from math import comb

import numpy as np
from flint import acb, arb, ctx

from cm.check_cm import eta_product


INDICES = (0, 1, 2, 3, 4, 7, 8, 9)
SCALE = 10**12
COEFFICIENTS = (19482778, -10365017, 24542990, 10343673, 824136, 22234291,
                -4299945, 11927277, 6420945, -3497819, 12768739, -7788450,
                8820173, -3983294, 2910910, -753893, 374664)
DEGREE = len(COEFFICIENTS) - 1


def refine(box, center):
    # The completed eta Mellin transform and this truncation bound are derived
    # in index_zero.py. The two tested endpoints are inside the input box.
    unit = 2 * arb.pi() / arb(23).sqrt()
    q = (-unit).exp()
    terms = 160
    truncation = 2 * q**(terms + 1) / (unit * (1-q))
    coeff = eta_product(terms)
    values = []
    for endpoint in (center - 2, center + 2):
        t = arb(endpoint) / SCALE
        assert box.contains(t)
        s = acb(arb(1)/2, t)
        value = sum(a * acb(unit*n)**(-s) * acb(unit*n).gamma_upper(s)
                    for n, a in enumerate(coeff) if a)
        values.append(2*value.real + arb(0, truncation.upper()))
    assert values[0]*values[1] < 0


def coefficient_sums(centers):
    groups = [[] for _ in range(DEGREE + 1)]

    def extend(i, weight, total):
        if i == len(centers):
            groups[weight].append(total)
            return
        for m in range(weight - DEGREE, DEGREE - weight + 1):
            extend(i+1, weight+abs(m), total + m*centers[i])

    extend(0, 0, 0)
    return [np.sort(np.array(group, dtype=np.int64)) for group in groups]


def check_frequencies(boxes):
    ticks = []
    for box in boxes:
        center = box.mid().fmpq() * SCALE
        tick = int((2*center.p + center.q) // (2*center.q))
        assert abs(box*SCALE - tick) < 4102
        ticks.append(tick)
    selected = [ticks[i] for i in INDICES]
    for i in INDICES:
        refine(boxes[i], ticks[i])
    left = coefficient_sums(selected[:4])
    right = coefficient_sums(selected[4:])
    right_prefix = [np.sort(np.concatenate(right[:k+1])) for k in range(DEGREE+1)]
    vectors = sum(len(group)*len(right_prefix[DEGREE-k]) for k, group in enumerate(left))
    assert vectors == 39490049
    bound = DEGREE*max(selected) + 2*DEGREE + 4102
    assert bound < 400*SCALE and 3*bound < 2**63
    expected = {0, *selected}
    targets = [0, *(t for t in ticks if t <= bound)]
    for t in targets:
        radius = 2*DEGREE + 4102
        for attempt in range(2):
            count = 0
            for k, lhs in enumerate(left):
                rhs = right_prefix[DEGREE-k]
                x = t - lhs
                count += int(np.sum(np.searchsorted(rhs, x+radius, side="right")
                                    - np.searchsorted(rhs, x-radius)))
            if count == int(t in expected):
                break
            assert attempt == 0 and t != 0
            refine(boxes[ticks.index(t)], t)
            radius = 2*(DEGREE+1)
    print(f"degree {DEGREE}, {vectors} frequency vectors, {len(targets)-1} positive targets")


def power_coefficients():
    # Convert the printed Chebyshev coefficients to ordinary integer coefficients.
    last, current = [1], [0, 1]
    answer = [COEFFICIENTS[0]] + [0]*DEGREE
    for ck in COEFFICIENTS[1:]:
        for k, value in enumerate(current):
            answer[k] += ck*value
        following = [0] + [2*a for a in current]
        for k, value in enumerate(last):
            following[k] -= value
        last, current = current, following
    return answer


def bounded_polynomial():
    # Construct Q=(sum c_k T_k + 200)/100003000. Prove 0 <= Q <= 1.
    power = power_coefficients()
    power[0] += 200
    normalizer = 100003000
    n = 2**15
    scaled = [c*n**(DEGREE-k) for k, c in enumerate(power)]
    # Grid x=j/n, spacing 1/n. The linear interpolation error is <= |Q''|/(8n²).
    curvature = sum(abs(c)*(k**4-k**2)//3 for k, c in enumerate(COEFFICIENTS))
    grid_denominator = n**DEGREE
    lo, hi = normalizer*grid_denominator, 0
    for j in range(-n, n+1):
        value = 0
        for c in reversed(scaled):
            value = value*j + c
        lo, hi = min(lo, value), max(hi, value)
    margin = curvature*grid_denominator
    assert lo*(8*n*n) > margin
    assert (normalizer*grid_denominator-hi)*(8*n*n) > margin
    return power, normalizer


def certified_polynomial_weights(boxes):
    if not __debug__:
        raise ValueError("assertions must be enabled")
    ctx.prec = 320
    check_frequencies(boxes)
    power, denominator = bounded_polynomial()
    moments = [Fraction(1)] + [Fraction(0)]*(DEGREE+1)
    n = len(INDICES)
    for _ in INDICES:
        moments = [sum(comb(k,j)*moments[k-j]*Fraction(comb(j,j//2), (2*n)**j)
                       for j in range(0, k+1, 2)) for k in range(len(moments))]
    q_mean = sum(c*m for c, m in zip(power, moments)) / denominator
    xq_mean = sum(c*m for c, m in zip(power, moments[1:])) / denominator
    def as_ball(x):
        return arb(x.numerator) / x.denominator
    return as_ball(q_mean), as_ball(xq_mean)


def certified_polynomial_mass(boxes):
    q_mean, xq_mean = certified_polynomial_weights(boxes)
    half = arb(1)/2
    drift = -half.zeta()
    amplitudes = []
    for i in INDICES:
        rho = acb(half, boxes[i])
        amplitudes.append(abs(rho.zeta()/rho))
    mass = -drift*q_mean - 2*sum(amplitudes)*xq_mean
    print("negative logarithmic mean from eight zeros", mass)
    assert mass > arb("0.00015103")
    return mass


if __name__ == "__main__":
    from index_ingham import certified_ordinates
    certified_polynomial_mass(certified_ordinates()[0])
