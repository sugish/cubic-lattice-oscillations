"""Certify two Fejer sums and a partial variance from zeros up to height 400."""

import importlib.util
from math import ceil
from pathlib import Path

from flint import acb, arb

from cm.check_cm import eta_product


def certified_ordinates():
    # Use a private module instance to configure the existing general verifier.
    root = Path(__file__).resolve().parent
    path = root / "data/zeros23/generator/race-three-high/height.py"
    spec = importlib.util.spec_from_file_location("theta23_ingham_height", path)
    height = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(height)
    height.T, height.H, height.WIDTH = 400, 512, 10
    height.STRIP, height.SIZE = 24, 2**16
    height.PHI = arb.pi()/2 - arb(1)/12
    height.ROT = acb(0, height.PHI).exp()
    assert 0 < height.PHI - arb(1)/height.STRIP
    assert height.PHI + arb(1)/height.STRIP < arb.pi()/2
    assert 2*height.WIDTH*height.H < height.SIZE
    # setup uses a difference of two theta series. Match every Fourier term
    # evaluated by its generator with the independently expanded eta product.
    w0 = (2*arb.pi()/arb(23).sqrt())*height.ROT.real
    limit = ceil(230/float(w0)) + 2
    assert height.theta_coefficients(23, limit) == eta_product(limit)
    samples, k, real_error, horizontal_error = height.setup(23, "f")
    centers = height.boxes(samples, k, real_error)
    count = height.horizontal_count(23, "f", samples, k, horizontal_error)
    assert len(centers) == count == 602
    # The generator checks signs at the decimal center plus and minus 4e-9.
    boxes = [arb(str(t), arb("4.1e-9")) for t in centers]
    assert 0 < boxes[0] and boxes[-1] < height.T
    assert all(left < right for left, right in zip(boxes, boxes[1:]))
    return boxes, height.T


def certified_bounds():
    boxes, cutoff = certified_ordinates()
    half = arb(1)/2
    phases = [arb("2699.8302"), arb("2302.4416")]
    totals = [arb(0), arb(0)]
    partial_variance = arb(0)
    for gamma in boxes:
        rho = acb(half, gamma)
        residue = -rho.zeta()/rho
        partial_variance += 2*(residue.real**2 + residue.imag**2)
        weighted_residue = (1-gamma/cutoff)*residue
        for j, phase in enumerate(phases):
            totals[j] += 2*(weighted_residue*acb(0, gamma*phase).exp()).real
    drift = -half.zeta()
    assert totals[0] < arb("-3.2838")
    assert totals[1] > arb("3.0856")
    assert totals[0] + drift < arb("-1.823")
    assert totals[1] + drift > arb("4.546")
    assert arb("0.7373837") < partial_variance < arb("0.7373841")
    print(f"T={cutoff}, sign changes and argument-principle count={len(boxes)}")
    print(f"Twice the sum of squared residues through T: {partial_variance}")
    for phase, value in zip(phases, totals):
        print(f"y={phase.str(10)}, full-factorial sum {value}, index sum {value+drift}")


if __name__ == "__main__":
    certified_bounds()
