"""Certify one simple critical-line zero of the Artin L-function for x^3-x-1.

Write u = 2*pi/sqrt(23), g(y) = eta(iy/sqrt(23))*eta(i*sqrt(23)*y).
Eta inversion gives g(1/y) = y*g(y). Folding the Mellin integral shows
that H(t) = u^(-s) Gamma(s) L_tau(s), s=1/2+it, equals the real function
2 Re integral_1^infinity g(y)*y^(s-1) dy.

Euler's pentagonal theorem gives |a_n| <= n for the coefficients of g:
each pair of nonnegative pentagonal exponents i+23*j=n-1 contributes
at most one in absolute value, and there are at most n such pairs.
For y>=1, y^(-1/2)<=1, so the error after N terms is at most
2 sum_{n>N} n exp(-u*n)/(u*n) = 2 exp(-u*(N+1))/(u*(1-exp(-u))).

Differentiating the integral twice inserts -(log y)^2. Using log y<=y-1
and integrating (y-1)^2 exp(-u*n*y) bounds |H''| by
4/u^3 sum_{n>=1} exp(-u*n)/n^2 <= 4 exp(-u)/(u^3*(1-exp(-u))).
"""

from flint import acb, arb, ctx

from cm.check_cm import eta_product


def certify():
    ctx.prec = 192
    lo = arb("5.115683328815117598553356")
    hi = arb("5.115683328815117598553357")
    terms = 64
    u = 2 * arb.pi() / arb(23).sqrt()
    q = (-u).exp()
    tail = 2 * q**(terms + 1) / (u * (1 - q))
    coefficients = eta_product(terms)

    def hardy(t):
        s = acb(arb(1) / 2, t)
        total = acb(0)
        for n, a_n in enumerate(coefficients):
            if a_n:
                z = acb(u * n)
                total += a_n * z**(-s) * z.gamma_upper(s)
        return 2 * total.real + arb(0, tail.upper())

    left, right = hardy(lo), hardy(hi)
    assert left > 0 and right < 0
    width = hi - lo
    curvature = 4 * q / (u**3 * (1 - q))
    # Some derivative equals the secant slope; H'' controls the entire interval.
    slope = (right - left) / width + arb(0, (curvature * width).upper())
    assert slope < 0
    s = acb(arb(1) / 2, lo.union(hi))
    ratio = abs(s.zeta()) / abs(s)
    assert ratio > arb("0.1470986973473288006644")
    return left, right, tail, slope, ratio


if __name__ == "__main__":
    for label, value in zip(("H(lo)", "H(hi)", "Fourier tail bound",
                             "H'(interval)", "|zeta(s)|/|s|"), certify()):
        print(label, value)
