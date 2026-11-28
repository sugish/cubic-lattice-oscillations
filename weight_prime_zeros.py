"""Enclose Fejer sums for the Artin prime-power sum at two opposite phases."""

from flint import arb, ctx

from index_partial_variance import COUNTS, read_certified_ordinates


def fejer_pair(centers, radius, height, scale):
    # The residues are -1/(1/2+i gamma) in this complete simple-zero table.
    half = arb(1)/2
    previous = arb(0)
    even, odd = arb(0), arb(0)
    count = COUNTS[height]
    for center in centers[:count]:
        gamma = arb(center, radius)
        assert previous < gamma < height
        previous = gamma
        weight = 2*(1-gamma/height)/(half**2 + gamma**2)
        sine, cosine = (gamma*scale/height).sin_cos()
        even -= half*weight*cosine
        odd += gamma*weight*sine
    if count < len(centers):
        assert arb(centers[count], radius) > height
    return even + odd, even - odd


if __name__ == "__main__":
    ctx.prec = 96
    centers, radius = read_certified_ordinates()
    for height, scale in ((400, 4), (80000, 5)):
        positive, negative = fejer_pair(centers, radius, height, scale)
        for phase, value in ((-scale, positive), (scale, negative)):
            print(f"T={height}, y={phase}/{height}: Psi {value.str(15, more=True)},"
                  f" P and theta {(value-1).str(15, more=True)}")
        if height == 80000:
            assert positive - 1 > arb("6.7938") and negative - 1 < arb("-9.1323")
