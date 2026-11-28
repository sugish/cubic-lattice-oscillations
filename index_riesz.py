"""Check the finite zero relations and the residue bounds in index-riesz.md.

Regenerate the zero boxes and winding count using index_ingham.certified_ordinates.
"""

from bisect import bisect_left, bisect_right
from argparse import ArgumentParser
from decimal import Decimal

from flint import acb, arb, ctx

from index_ingham import certified_ordinates

INDICES = (0, 1, 2, 3, 4, 7, 8, 9, 10, 17, 18, 25, 26, 36, 37)
SCALE = 10**12
RADIUS = 4102  # Units of 1/SCALE, including rounding of the certified center.


def signed_sums(entries):
    sums = [0]
    for n in entries:
        sums = [s + step for s in sums for step in (-n, 0, n)]
    return sorted(sums)


def verify(variance_bound=None):
    if not __debug__:
        raise ValueError("assertions must be enabled")
    boxes, cutoff = certified_ordinates()
    ticks = []
    for box in boxes:
        center = box.mid().fmpq() * SCALE
        tick = int((2 * center.p + center.q) // (2 * center.q))
        assert abs(box * SCALE - tick) < RADIUS
        ticks.append(tick)
    assert ticks[0] > RADIUS and ticks[-1] + RADIUS < cutoff * SCALE
    assert all(b - a > 2 * RADIUS for a, b in zip(ticks, ticks[1:]))

    selected = [ticks[i] for i in INDICES]
    split = len(selected) // 2
    left, right = signed_sums(selected[:split]), signed_sums(selected[split:])
    tolerance = (len(selected) + 1) * RADIUS
    limit = sum(selected) + tolerance
    assert limit < cutoff * SCALE
    targets = [0] + ticks[:bisect_right(ticks, limit)]
    expected = {0, *selected}
    for target in targets:
        hits = sum(bisect_right(right, target - a + tolerance)
                   - bisect_left(right, target - a - tolerance) for a in left)
        assert hits == int(target in expected), (target, hits)
    print(f"{len(selected)} factors, {3**len(selected)} signed vectors, "
          f"{len(targets) - 1} positive zero intervals checked")
    print("maximum target height bound", Decimal(limit) / SCALE)

    ctx.prec = 128
    amplitudes = []
    half = arb(1) / 2
    for tick in selected:
        ordinate = arb(tick, RADIUS) / SCALE
        rho = acb(half, ordinate)
        amplitudes.append(abs(rho.zeta() / rho))
    total = sum(amplitudes, arb(0))
    bias = -half.zeta()
    print("sum of residue moduli", total)
    print("lower bound for limsup", bias + total)
    print("upper bound for liminf", bias - total)
    negative_mean = (total - bias) / 2**len(selected)
    print("lower bound for limsup negative logarithmic mean", negative_mean)
    assert bias + total > arb("3.18512")
    assert bias - total < arb("-0.26441")
    assert negative_mean > arb("0.00000806")

    # The normalized products for distinct choices of signs add to at most 1.
    gap = total - bias
    contributions = [gap]
    for amplitude in amplitudes:
        flipped = gap - 2 * amplitude
        assert not flipped.contains(0)
        if flipped > 0:
            contributions.append(flipped)
    assert all(2 * (a + b) > gap for i, a in enumerate(amplitudes)
               for b in amplitudes[i + 1:])
    assert len(contributions) == 12
    combined_mean = sum(contributions, arb(0)) / 2**len(selected)
    print("negative logarithmic mean using 12 sign choices", combined_mean)
    assert combined_mean > arb("0.00002923")

    if variance_bound is None:
        return
    from index_frequency import certified_polynomial_mass

    low = []
    for box in boxes:
        rho = acb(half, box)
        low.append(abs(rho.zeta() / rho))
    known_variance = arb("0.7373837")
    lower_head_bound = arb("14.681")
    assert 2 * sum(a*a for a in low) > known_variance
    assert 2 * sum(low) - bias < lower_head_bound
    variance = arb(variance_bound)
    if not variance >= known_variance:
        raise ValueError("the supplied upper bound must cover the certified partial variance")
    mass = arb("0.00015103")
    assert certified_polynomial_mass(boxes) > mass
    residual = variance - known_variance
    pos = (bias + mass)**2 / (bias**2 + variance)
    neg = (2 * mass / (residual.sqrt() + (residual + 4*lower_head_bound*mass).sqrt()))**2
    print(f"with V <= {variance_bound}, positive/negative lower log density bounds", pos, neg)
    if variance_bound == "2.13":
        assert pos > arb("0.5004126") and neg > arb("1.6327e-8")
    if variance_bound == "1.208394":
        assert pos > arb("0.6384488") and neg > arb("4.7977e-8")
    if variance_bound == "1.039142":
        assert pos > arb("0.6725177") and neg > arb("7.4499e-8")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--variance-bound",
                        help="also certify the sign densities using this upper bound for V")
    verify(parser.parse_args().variance_bound)
