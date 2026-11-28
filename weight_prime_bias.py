"""Variance and strict-sign frequencies for the lcm and prime-only lattice sums."""

from hashlib import sha256
import json

from flint import arb, ctx

from index_constant import standard_log_derivative
from index_frequency import INDICES, certified_polynomial_weights
from index_ingham import certified_ordinates
from index_partial_variance import CERTIFICATE, COUNTS, SHA256
from index_tail_poisson import eta_coefficients, log_derivative_constant


def partial_sums():
    data_bytes = CERTIFICATE.read_bytes()
    assert sha256(data_bytes).hexdigest() == SHA256
    data = json.loads(data_bytes, parse_float=str)
    centers = data["positive_zeros"]
    assert data["discriminant"] == -23 and data["family"] == "f"
    assert data["height"] == 80000 and data["radius"] == "4.1e-09"
    assert len(centers) == data["winding"] == COUNTS[80000]
    radius = arb(data["radius"])
    head = arb(0)
    upper_amplitude = arb(0)
    previous = arb(0)
    for i, center in enumerate(centers):
        g = arb(center, radius)
        assert previous < g < 80000
        previous = g
        energy = 1/(g*g + arb(1)/4)
        head += 2*energy
        if i < COUNTS[10000]:
            assert g < 10000
            upper_amplitude += 2*energy.sqrt()
        if i + 1 == COUNTS[10000]:
            assert arb(centers[i+1], radius) > 10000
            assert head > arb("0.3388054") and upper_amplitude - 1 < arb("24.081")
    return head


def verify():
    if not __debug__:
        raise ValueError("assertions must be enabled")
    ctx.prec = 144
    head = partial_sums()
    one = arb(1)
    linear = 2*((arb(23).sqrt()/(2*arb.pi())).log() + one.digamma()
                - standard_log_derivative(1) - arb(23).log()/22)
    a, cap, u, ratio = arb(13)/20, arb("6.021414"), arb(250000), arb(9)/2
    assert log_derivative_constant(a, eta_coefficients(10000)) < cap
    assert a*((u+2).log()+cap) < 12 and a*ratio.log() < 1
    kappa = 1/(2*arb(2).atan())
    z = (2*u+4).log()+cap
    high = 4*kappa*(1+4*a/u)/u*((z+arb(2).log())/(1-1/ratio)
                                + ratio.log()/ratio/(1-1/ratio)**2)
    tail = 11*(linear-head) + high
    variance = head + tail
    print("80k simple-zero contribution", head.str(16))
    print("all zeros counted linearly (under GRH)", linear)
    print("tail upper bound, then full upper bound", tail.str(16), variance.str(16))
    assert linear > arb("0.3394382046") and variance < arb("0.340584")

    boxes, _ = certified_ordinates()
    q, yq = certified_polynomial_weights(boxes)
    s = sum((arb(1)/4 + boxes[i]**2).rsqrt() for i in INDICES)
    positive = -q-2*s*yq
    assert positive > arb("0.00021215")
    print("lower bound for mean positive part", positive.str(16))
    m, b = arb("0.00021215"), arb("0.340584")
    neg = (1+m)**2/(1+b)
    v, k = arb("0.3388054"), arb("24.081")
    pos = (2*m/((b-v).sqrt()+(b-v+4*k*m).sqrt()))**2
    mixed = neg + arb("0.6725177") - 1
    print("negative, positive, factorial-opposite lower densities", neg, pos, mixed)
    assert neg > arb("0.74626") and pos > arb("0.0000049237") and mixed > arb("0.4187777")


if __name__ == "__main__":
    verify()
