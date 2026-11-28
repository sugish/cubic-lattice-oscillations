"""Enclose the partial sum of squared residues on all certified 23-f zero boxes.

Run with python-flint 0.9.0. The input and its certificates are described in
index-partial-variance.md; zero ordinates and their radius are read as decimals.
"""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, arb, ctx


CERTIFICATE = (Path(__file__).resolve().parent / "data" / "zeros23"
               / "certified23-f-80000.json")
SHA256 = "cc96ef80d543c04e1ead57433436943b120458ad4377ec5949fa57f2561f0a67"
COUNTS = {400: 602, 10000: 25275, 40000: 118748, 80000: 255148}


def read_certified_ordinates():
    raw = CERTIFICATE.read_bytes()
    assert sha256(raw).hexdigest() == SHA256
    data = json.loads(raw, parse_float=str)
    assert (data["discriminant"], data["family"], data["height"]) == (-23, "f", 80000)
    ordinates = data["positive_zeros"]
    assert len(ordinates) == data["winding"] == COUNTS[80000]
    assert data["radius"] == "4.1e-09"
    return ordinates, arb(data["radius"])


def partial_variances(cutoff=80000):
    ctx.prec = 80
    ordinates, radius = read_certified_ordinates()
    half = arb(1)/2
    first = 0
    previous = arb(0)
    cumulative = arb(0)
    for height, stop in COUNTS.items():
        if height > cutoff:
            break
        contribution = arb(0)
        for center in ordinates[first:stop]:
            gamma = arb(center, radius)
            assert previous < gamma < height
            previous = gamma
            rho = acb(half, gamma)
            contribution += 2*abs(rho.zeta())**2 / (half**2 + gamma**2)
        assert contribution.is_finite()
        if stop < len(ordinates):
            assert arb(ordinates[stop], radius) > height
        cumulative += contribution
        if height == 80000:
            assert arb("0.81345209") < cumulative < arb("0.81345233")
        yield height, stop, contribution, cumulative
        first = stop


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, choices=COUNTS, default=80000)
    args = parser.parse_args()
    for h, n, band, total in partial_variances(args.height):
        print(f"T={h}: {n} zeros; band sum {band.str(14, more=True)};"
              f" total {total.str(14, more=True)}", flush=True)
