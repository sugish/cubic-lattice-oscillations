"""Certified finite sums of zeta(1/2+i*gamma) over zeros of the primitive L_tau.

The 80,000-height zero boxes and their winding count are documented in
index-partial-variance.md. No conjecture on zeros above that height is used.
Run with uv run --no-project --offline --with python-flint==0.9.0 python -B factorial_zero_moment.py.
"""

from flint import acb, arb, ctx

from index_constant import standard_log_derivative
from index_partial_variance import read_certified_ordinates


def verify():
    if not __debug__:
        raise ValueError("assertions must be enabled")
    ctx.prec = 128
    # L_tau^*(s) = (1-23^(-s)) L_tau(s), and G = -L'/L.
    primitive = standard_log_derivative(1) + arb(23).log()/22
    assert primitive < 0
    ordinates, radius = read_certified_ordinates()
    half = arb(1)/2
    moment = acb(0)
    count = 0
    previous = arb(0)
    print("G_primitive(1) =", primitive.str(24))
    # Published finite sums, rounded outwards to include the full Arb balls.
    checkpoints = (
        (400, 602, ("658.4715", "658.4719"), ("1.1746", "1.1750")),
        (1000, 1794, ("1962.3182", "1962.3191"), ("0.2982", "0.2991")),
        (2000, 4030, ("4340.2274", "4340.2305"), ("-3.4436", "-3.4405")),
    )
    for height, expected_count, real_bounds, imag_bounds in checkpoints:
        while count < len(ordinates):
            box = arb(ordinates[count], radius)
            assert box > previous
            if box > height:
                break
            assert box < height, "could not decide on which side of the cutoff the zero lies"
            moment += acb(half, box).zeta()
            previous = box
            count += 1
        assert count < len(ordinates) and previous < height < arb(ordinates[count], radius)
        assert count == expected_count
        assert arb(real_bounds[0]) < moment.real < arb(real_bounds[1])
        assert arb(imag_bounds[0]) < moment.imag < arb(imag_bounds[1])
        expected = count - height*primitive/(2*arb.pi())
        print(f"T={height}, N={count}")
        for label, value in (("Re sum", moment.real), ("Im sum", moment.imag),
                             ("Re sum / N", moment.real/count),
                             ("N - T G_primitive(1)/(2 pi)", expected),
                             ("Re sum minus comparison", moment.real-expected)):
            print(f"  {label} = {value.str(18, more=True)}")


if __name__ == "__main__":
    verify()
