"""Enclose the first negative centered factorial index in each field (stdlib)."""

from decimal import Decimal, ROUND_HALF_EVEN, localcontext
from math import factorial, prod

from cm.check_cm import eta_product, primes
from index_lcm import cubic_index as index23
from index_second_field import cubic_index as index31, theta_coefficients


# Each published interval in factorial-oscillation-rate.md lies within one
# tick of its midpoint here. verify.py --extended recomputes both enclosures.
DECIMALS = 17
SCALE = 10**DECIMALS
CENTER_TICKS = {23: -191042113365394271, 31: -178302610561450235}
FIRST_NEGATIVE = {23: 585, 31: 8995}


def factorial_valuation(n, p):
    valuation = 0
    while n:
        n //= p
        valuation += n
    return valuation


def check_minors(q, n, coefficients):
    """Compute the original ideal index and compare the degree-one product."""
    valuation = factorial_valuation(n, q)
    remaining, digit_sum = n, 0
    while remaining:
        remaining, digit = divmod(remaining, q)
        digit_sum += digit
    assert (q - 1) * valuation == n - digit_sum
    modulus = factorial(n) // q**valuation
    index = index23 if q == 23 else index31
    expected = prod(p**((a + 1) * factorial_valuation(n, p))
                    for p, a in coefficients.items() if p <= n)
    assert index(n, modulus) == expected, (q, n)


def check_field(q):
    stop = FIRST_NEGATIVE[q]
    fourier = eta_product(stop) if q == 23 else theta_coefficients(stop)
    sign = -1 if q == 23 else 1  # X^3 + sign*(X+1)
    coefficients = {}
    lower_steps = [0] * (stop + 1)
    upper_steps = [0] * (stop + 1)
    with localcontext() as context:
        context.prec = 50
        context.rounding = ROUND_HALF_EVEN
        for p in primes(stop):
            if p == q:
                continue
            roots = sum((x**3 + sign*(x+1)) % p == 0 for x in range(p))
            a = fourier[p]
            assert a == roots - 1, (q, p, a, roots)
            coefficients[p] = a
            # Decimal.ln is correctly rounded. Here ln(p)<10, so rounding at
            # precision 50 and then to the nearest tick costs less than one tick.
            tick = int((Decimal(p).ln() * SCALE).to_integral_value())
            lower, upper = sorted((a * (tick - 1), a * (tick + 1)))
            power = p
            while power <= stop:
                for n in range(power, stop + 1, power):
                    lower_steps[n] += lower
                    upper_steps[n] += upper
                power *= p

    center = CENTER_TICKS[q]
    lower = upper = 0
    for n in range(1, stop + 1):
        lower += lower_steps[n] - (center + 1)
        upper += upper_steps[n] - (center - 1)
        if n < stop:
            assert lower > 0, (q, n, lower)
        else:
            assert upper < 0, (q, n, upper)
        if n >= stop - 1:
            print(f"q={q}, n={n}: centered factorial error in "
                  f"[{Decimal(lower).scaleb(-DECIMALS)}, {Decimal(upper).scaleb(-DECIMALS)}]")

    for n in (q-1, q, q+1, q*q-1, q*q, q*q+1, stop-1, stop):
        check_minors(q, n, coefficients)
    print(f"q={q}: positive through {stop-1}, first negative at {stop}; "
          f"{len(coefficients)} unramified prime traces and 8 exact lattice indices checked.")


def main():
    if not __debug__:
        raise SystemExit("verification requires Python assertions (disable optimization)")
    for q in FIRST_NEGATIVE:
        check_field(q)


if __name__ == "__main__":
    main()
