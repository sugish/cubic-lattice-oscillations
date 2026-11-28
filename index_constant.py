"""Certify the linear coefficient of the centered index, without a table of prime types.

Requires python-flint. The two error bounds are proved in INDEX.md.
"""

from argparse import ArgumentParser
from functools import lru_cache

from flint import acb, acb_poly, arb, arb_series, ctx

from cm.check_cm import eta_product


@lru_cache
def quadratic_log_derivative(s, conductor=23):
    series = arb_series([s, 1], prec=2)
    residues = {j*j % conductor for j in range(1, conductor)}
    value = sum((1 if j in residues else -1) * series.zeta(arb(j) / conductor)
                for j in range(1, conductor))
    return arb(conductor).log() - value[1] / value[0]


def omitted_factor(s, conductor=23):
    return arb(conductor).log() / (conductor**s - 1)


def trivial_log_derivative(s, conductor=23):
    value = arb_series([s, 1], prec=2).zeta()
    return -value[1] / value[0] - omitted_factor(s, conductor)


def standard_log_derivative(s, conductor=23):
    # Fricke symmetry of the class-character form folds the Mellin integral at t=1.
    terms, endpoint = 96, 144
    if conductor == 23:
        coefficients = eta_product(terms)
    else:
        from index_second_field import theta_coefficients
        coefficients = theta_coefficients(terms)
    fourier = acb_poly(coefficients)
    u = 2 * arb.pi() / arb(conductor).sqrt()
    q = (-u).exp()
    n0 = terms + 1
    tail_q = q**n0 * (n0 - terms*q) / (1-q)**2
    h = u*n0 - (s-1)
    tail = 2*tail_q * (1/h + 1/h**2)
    t = arb(endpoint)
    h = u - (s-1)/t
    q_end = (-u*t).exp()
    tail += 2*q_end*t**(s-1)/(1-q_end)**2 * ((1+t.log())/h + 1/(t*h**2))
    error = arb(0, tail.upper())

    def integrate(derivative):
        def integrand(t, analytic):
            pos = t**(s-1)
            neg = 1 / t**s
            weight = (pos-neg)*t.log(analytic=analytic) if derivative else pos+neg
            return fourier((-u*t).exp()) * weight

        val = acb.integral(integrand, 1, endpoint, abs_tol=arb("1e-21"),
                           rel_tol=arb("1e-23")).real + error
        assert val.is_finite()
        return val

    value, deriv = integrate(False), integrate(True)
    assert value > 0
    return arb(s).digamma() - u.log() - deriv/value - omitted_factor(s, conductor)


def certified_constant(conductor=23):
    if conductor not in (23, 31):
        raise ValueError("expected conductor 23 or 31")
    ctx.prec = 144
    cutoff = 64
    base = standard_log_derivative(1, conductor)
    correction = arb(0)
    n = 2
    while n < cutoff:
        correction += quadratic_log_derivative(n, conductor) - trivial_log_derivative(n, conductor)
        n *= 2
    n = 3
    while n < cutoff:
        correction += (standard_log_derivative(n, conductor) - trivial_log_derivative(n, conductor)
                       - quadratic_log_derivative(n, conductor))
        n *= 3
    # For either virtual character, |G(s)| <= 24*2^(-s) at integer s>=3.
    tail = arb(48) / 2**cutoff
    c = base + correction + arb(0, tail)
    delta = -correction + arb(0, tail)
    return c, delta, base


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--q", type=int, choices=(23, 31), default=23)
    conductor = parser.parse_args().q
    c, delta, base = certified_constant(conductor)
    print(f"G_standard(1), removing p={conductor}:", base)
    print("higher residue degrees linear coefficient:", delta)
    print("centered lattice index linear coefficient:", c)
