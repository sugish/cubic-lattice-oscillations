"""Epstein-zeta evaluation for discriminant -q, q=23 or 31. Requires python-flint.

For a=1,2 put E_a(s)=sum' [a*x^2+x*y+(q+1)/(4*a)*y^2]^-s. The three
classes of the imaginary quadratic field give L_tau=(E_1-E_2)/2
and zeta_{Q(sqrt(-q))}=(E_1+2*E_2)/2.
Set d=sqrt(q)/2. Poisson summation in x gives the two elementary terms
2*a^-s*zeta(2s) and
2*sqrt(pi)*Gamma(s-1/2)/Gamma(s)*d^(1-2s)*a^(s-1)*zeta(2s-1),
plus a K_{s-1/2} Fourier series. Its order derivative at integer s
follows from the Bessel recurrence and https://dlmf.nist.gov/10.32.E8 .
The inputs are the two quadratic forms and the S3 character table.
"""

from argparse import ArgumentParser
from functools import cache
from math import factorial

from flint import arb, arb_series, ctx


@cache
def zeta_pair(s):
    pair = arb_series([s, 1], prec=2).zeta()
    return pair[0], pair[1]


@cache
def fourier_terms(a, s, q=23):
    d = arb(q).sqrt() / 2
    t = arb.pi() / d
    order = s - 1
    scale = 4 * t * t**order / factorial(order)
    log_scale = t.log() - arb(s).digamma()
    value, derivative = arb(0), arb(0)
    for r in range(1, 65):
        # cos(pi*r/a) for a=1 or 2.
        if a == 2 and r % 2:
            continue
        cosine = (-1)**(r // a)
        z = 2 * arb.pi() * d * r / a
        ratio, ratio_derivative = bessel_ratios(a, r, order, q)
        for n in range(1, r + 1):
            if r % n:
                continue
            k_over_n = arb(r // n) / n
            weight = cosine * scale * (-z).exp() * k_over_n**order / n
            value += weight * ratio
            derivative += weight * ((log_scale + k_over_n.log()) * ratio + ratio_derivative)

    # K_{m+1/2}(z)/K_{1/2}(z) <= exp(m*(m+1)/(2*z)) by its terminating
    # polynomial. Also |d_nu K_nu| <= K_{nu+1} for nu>=0, by the cosh
    # integral and t<=sinh(t). For r>=65, z>7*r and m<=32, both ratios
    # are <4. The scale is <24, |log_scale|<5, and there are <=r
    # divisors. Thus each omitted r costs <=300*r^33*exp(-7*r); the
    # ratio of successive majorants is <1/2.
    assert 1 <= s <= 32
    tail = 600 * arb(65)**33 * arb(-455).exp()
    error = arb(0, tail.upper())
    return value + error, derivative + error


@cache
def bessel_ratios(a, r, order, q=23):
    """K_(m+1/2) and its order derivative, both divided by K_(1/2)."""
    z = arb.pi() * arb(q).sqrt() * r / a
    if order == 0:
        # Differentiating DLMF 10.32.8 at nu=1/2 gives this E1 ratio.
        return arb(1), (2*z).exp() * (2*z).expint(1)
    p, dp = bessel_ratios(a, r, order - 1, q)
    if order == 1:
        prev, dprev = p, -dp  # K_{-nu}=K_nu
    else:
        prev, dprev = bessel_ratios(a, r, order - 2, q)
    mult = (2*order - 1) / z
    return prev + mult*p, dprev + 2*p/z + mult*dp


def boundary_difference(q=23):
    """Value and derivative of E_1-E_2 at s=1; the two poles cancel."""
    d = arb(q).sqrt() / 2
    ell = arb(2).log()
    z2, dz2 = zeta_pair(2)
    # The second Poisson term has the factor
    # (1-2^(s-1))*zeta(2s-1), with expansion -ell/2
    # -(gamma*ell+ell^2/4)*(s-1)+O((s-1)^2).
    regular = -ell / 2
    dregular = -arb.const_euler()*ell - ell**2/4
    mult = 2 * arb.pi() / d
    u, du = fourier_terms(1, 1, q)
    v, dv = fourier_terms(2, 1, q)
    return (z2 + mult*regular + u-v,
            2*dz2 + z2*ell + mult*(dregular-arb(q).log()*regular) + du-dv)


@cache
def epstein(a, s, q=23):
    """E_a and its derivative for integer s>=2."""
    d = arb(q).sqrt() / 2
    log_a = arb(a).log()
    z, dz = zeta_pair(2*s)
    first = arb(2) / a**s
    w, dw = zeta_pair(2*s-1)
    half = arb(s) - arb(1)/2
    second = (2 * arb.pi().sqrt() * half.gamma() * d**(1-2*s)
              * a**(s-1) / factorial(s-1))
    log_second = half.digamma() - arb(s).digamma() - 2*d.log() + log_a
    u, du = fourier_terms(a, s, q)
    return (first*z + second*w + u,
            first*(2*dz-log_a*z) + second*(2*dw+log_second*w) + du)


def virtual_characters(cutoff):
    # Classes are identity, transposition, three-cycle. For all k we want
    # tau(g)=sum_{d|k} h_d(g^(k/d)). Solve for the class functions h_k
    # recursively so the exponents in the correction are found independently.
    standard = (2, 0, -1)
    characters = {}
    for n in range(1, cutoff):
        row = list(standard)
        for j, old in characters.items():
            if n % j == 0:
                power = n // j
                for i, group_order in enumerate((1, 2, 3)):
                    row[i] -= old[0 if power % group_order == 0 else i]
        if any(row):
            characters[n] = tuple(row)
    return characters


def constants(q=23):
    if q not in (23, 31):
        raise ValueError("the two-class theta difference requires q=23 or 31")
    ctx.prec = 150
    cutoff = 64
    x, dx = boundary_difference(q)
    base = -dx/x - arb(q).log()/(q-1)
    correction = arb(0)
    for n, (e, trans, cycle) in virtual_characters(cutoff).items():
        if n == 1:
            continue
        ea, da = epstein(1, n, q)
        eb, db = epstein(2, n, q)
        z, dz = zeta_pair(n)
        remove = arb(q).log() / (q**n - 1)
        trivial = -dz/z - remove
        sign = -(da+2*db)/(ea+2*eb) + dz/z
        standard = -(da-db)/(ea-eb) - remove
        # S3 character inner products, including class cardinalities.
        numerators = e+3*trans+2*cycle, e-3*trans+2*cycle, 2*e-2*cycle
        assert all(k % 6 == 0 for k in numerators)
        correction += sum((k//6)*g for k, g in zip(numerators, (trivial, sign, standard)))
    # Mobius inversion gives h_n(g)=sum_{d|n} mu(d)*tau(g^d).
    # For n>1 this is -2 on transpositions for pure powers of 2, -3
    # on three-cycles for pure powers of 3, zero otherwise. Therefore
    # |G_{h_n}(n)| <= 3*sum_{m>=2} log(m)/m^n < 24/2^n for n>=3.
    correction += arb(0, arb(48)/2**cutoff)
    return base, -correction, base + correction


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--q", type=int, choices=(23, 31), default=23)
    q = parser.parse_args().q
    base, higher, centered = constants(q)
    print(f"G_standard(1), removing p={q}:", base)
    print("higher residue degrees linear coefficient:", higher)
    print("centered lattice index linear coefficient:", centered)
