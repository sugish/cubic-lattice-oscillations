"""Certify the first positive critical-line zero for the discriminant -31 form."""

from functools import cache

from flint import acb, arb, ctx

from index_second_field import theta_coefficients


def certify():
    ctx.prec = 192
    u = 2 * arb.pi() / arb(31).sqrt()
    b = (-u).exp()
    terms = 80
    tail = 2 * b**(terms + 1) / (u * (1-b))
    curvature = 4 * b / (u**3 * (1-b))
    series = [(acb(u*n), a) for n, a in enumerate(theta_coefficients(terms)) if a]

    def hardy(t):
        s = acb(arb(1)/2, t)
        finite = sum(a * z**(-s) * z.gamma_upper(s) for z, a in series)
        return 2 * finite.real + arb(0, tail.upper())

    @cache
    def grid(i):
        return hardy(arb(i)/256)

    # Linear interpolation at mesh endpoints costs at most M*width^2/8.
    # The first grid has spacing 1/16, the second 1/256.
    grid_end = 1066
    for start, stop, step in ((0, 1024, 16), (1024, grid_end, 1)):
        threshold = curvature * (arb(step)/256)**2 / 8
        assert all(grid(i) > threshold for i in range(start, stop+1, step))
    # On the next mesh interval a secant and the curvature prove monotonicity.
    slope_grid = 256 * (grid(grid_end+1) - grid(grid_end))
    assert slope_grid + curvature/256 < 0

    lo = arb("4.16621475268391289462455833")
    hi = arb("4.16621475268391289462455834")
    assert arb(grid_end)/256 < lo and hi < arb(grid_end+1)/256
    left, right = hardy(lo), hardy(hi)
    assert left > 0 and right < 0
    width = hi-lo
    slope = (right-left)/width + arb(0, (curvature * width).upper())
    assert slope < 0

    # At a zero only the derivative of L survives in d/dt of u^-s Gamma(s)L(s).
    rho = acb(arb(1)/2, lo.union(hi))
    residue_derivative = abs(1-acb(31)**(-rho)) * u.sqrt() * abs(slope)
    residue_derivative /= abs(rho * rho.gamma())
    variance_term = 2*residue_derivative**2
    assert variance_term > arb("1.4076882124")
    return left, right, slope, variance_term


if __name__ == "__main__":
    for label, result in zip(("H(lo)", "H(hi)", "H'(interval)",
                              "2|L*'(rho)/rho|^2"), certify()):
        print(label, result.str(17))
