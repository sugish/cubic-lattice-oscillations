"""Finite excursions of A(N) = (log(I_N/M_N) - c*N)/sqrt(N).

Default: certify the first negative A(N) and A(N) + zeta(1/2), and
two later witnesses. Add --scan 10000000 to search for extreme values
with eta coefficients and certify the resulting candidates on the lattice.
Requires python-flint.
"""

from argparse import ArgumentParser
from array import array
from math import isqrt, log, sqrt

from flint import arb

from cm.check_cm import eta_product
from index_constant import certified_constant
from index_lattice import lattice_index


def scan(limit, c):
    """Find approximate extreme values; the floating-point search is exploratory."""
    fourier = eta_product(limit)
    composite = bytearray(limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if not composite[p]:
            composite[p*p::p] = bytes([1]) * ((limit - p*p)//p + 1)
    increments = array("d", [0]) * (limit + 1)
    for p in range(2, limit + 1):
        if composite[p] or p == 23 or fourier[p] == 0:
            continue
        # Every p^k dividing n contributes a_p log(p) to D_n - D_{n-1}.
        weight = fourier[p] * log(p)
        power = p
        while power <= limit:
            for n in range(power, limit + 1, power):
                increments[n] += weight
            power *= p

    low, high = float("inf"), -float("inf")
    total = 0.0
    for n in range(1, limit + 1):
        total += increments[n] - c
        value = total / sqrt(n)
        if value < low:
            low, low_n = value, n
        if value > high:
            high, high_n = value, n
    return low_n, high_n


def run(limit):
    c, _, _ = certified_constant()
    drift = -(arb(1)/2).zeta()

    def lattice_value(n):
        index, modulus = lattice_index(n)
        return (arb(index).log() - arb(modulus).log() - c*n) / arb(n).sqrt()

    witnesses = {}
    for n in range(1, 586):
        value = lattice_value(n)
        if n <= 96:
            assert (value > drift) if n < 96 else (value < drift)
        assert (value > 0) if n < 585 else (value < 0)
        if n in (95, 96, 584, 585):
            witnesses[n] = value

    candidates = {1919, 6564}
    if limit is not None:
        if limit < 1:
            raise ValueError("scan limit must be positive")
        low, high = scan(limit, float(c.mid()))
        print(f"Floating-point minimum/maximum candidates for N <= {limit}: {low}, {high}")
        candidates.update((low, high))
    for n in candidates.difference(witnesses):
        witnesses[n] = lattice_value(n)
    print("First negatives certified for A(N)-d at N=96 and A(N) at N=585.")
    print("N       A(N)                        A(N)-d")
    for n, value in sorted(witnesses.items()):
        print(n, value.str(16), (value-drift).str(16), sep="  ")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scan", type=int, metavar="LIMIT")
    run(parser.parse_args().scan)
