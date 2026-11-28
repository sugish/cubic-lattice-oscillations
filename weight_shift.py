"""Certify the real drift and a nonzero oscillation for power-damped weights."""

from flint import acb, arb, ctx

from cm.check_cm import eta_product
from index_second_field import theta_coefficients as theta31
from index_zero import certify


def central_value(q, coefficients):
    """Fold the weight-one Mellin integral at its center, including its tail."""
    scale = 2 * arb.pi() / arb(q).sqrt()
    total = sum(2 * coefficient * (scale*n).sqrt().erfc() / arb(n).sqrt()
                for n, coefficient in enumerate(coefficients) if n and coefficient)
    first_omitted = len(coefficients)
    tail = 2 * (-scale*first_omitted).exp() / (
        (arb.pi()*scale).sqrt() * (1-(-scale).exp()))
    return (1-1/arb(q).sqrt()) * (total + arb(0, tail.upper()))


def imprimitive_l(s, coefficients):
    if not (s.real >= arb(1)/2 and s.real <= 2):
        raise ValueError("the Mellin tail below assumes 1/2 <= Re(s) <= 2")
    u = 2*arb.pi()/arb(23).sqrt()
    q = (-u).exp()
    first_omitted = len(coefficients)
    tail = 2 * q**first_omitted / (1-q) * (1/u + 1/(u*u*first_omitted))
    total = acb(0)
    for n, coefficient in enumerate(coefficients):
        if coefficient:
            x = acb(u*n)
            total += coefficient * (x**(-s)*x.gamma_upper(s)
                                    + x**(s-1)*x.gamma_upper(1-s))
    ball = arb(0, tail.upper())
    completed = total + acb(ball, ball)
    return (1-acb(23)**(-s)) * u**s * completed / s.gamma()


def run():
    ctx.prec = 192
    for q, coefficients, center, error in (
        (23, eta_product(90), "0.137747244241399620096323757497100359", "2.8e-37"),
        (31, theta31(90), "0.1786405137010836369879664142109", "3.4e-32"),
    ):
        value = central_value(q, coefficients)
        assert abs(value-arb(center)) < arb(error)
        print(f"L*_{q}(1/2) = {value.str(46)}")
    slope = certify()[3]
    gamma = arb("5.115683328815117598553356").union(arb("5.115683328815117598553357"))
    half = arb(1)/2
    rho = acb(half, gamma)
    u = 2*arb.pi()/arb(23).sqrt()
    derivative_amplitude = abs(1-acb(23)**(-rho)) * u.sqrt() * abs(slope) / abs(rho*rho.gamma())
    variance_term = 2 * derivative_amplitude**2
    assert arb("1.1037713778") < variance_term < arb("1.1037713787")
    print("First conjugate pair in the small-h variance:", variance_term)
    coefficients = eta_product(72)
    for h in (arb(0), arb(1)/100, arb(1)/4, half, arb(1)):
        drift = -imprimitive_l(acb(half+h), coefficients).real
        amplitude = abs(imprimitive_l(rho+h, coefficients)/rho)
        assert drift < 0
        if h > 0:
            assert amplitude > 0
        else:
            assert amplitude.contains(0)
        print(f"h={h.str(4)}   drift={drift.str(16)}   residue modulus={amplitude.str(16)}")


if __name__ == "__main__":
    run()
