"""Certify the four original L-functions to height 20000 with a split DFT."""
import argparse
import hashlib
import inspect
import json
from math import ceil
from pathlib import Path
import sys
from time import monotonic

from flint import acb, arb, ctx


def real_samples(values, size, start, stop, pieces=16):
    """Sum v[j] e^(+2 pi i j k/N) and its conjugate at positive/negative k."""
    block = size // pieces
    assert size == block * pieces and stop - start <= size
    samples = [None] * (stop - start)
    for r in range(pieces):
        folded = [acb(0) for _ in range(block)]
        folded[0] = values[0].real
        step = acb(0, 2 * arb.pi() * r / size).exp()
        rotation = acb(1)
        for j in range(1, len(values)):
            rotation *= step
            term = rotation * values[j]
            folded[j % block] += term.conjugate()
            folded[-j % block] += term
        transformed = acb.dft(folded)
        for index in range(start + (r - start) % pieces, stop, pieces):
            samples[index - start] = transformed[((index - r) // pieces) % block].real
        del transformed, folded
    return samples


def check_dft():
    values = [acb(k % 7, 3 - k % 5) for k in range(42)]
    full = [acb(0) for _ in range(128)]
    full[0] = values[0].real
    for j in range(1, len(values)):
        full[j], full[-j] = values[j].conjugate(), values[j]
    reference = acb.dft(full)
    assert all(x.overlaps(reference[j % 128].real)
               for j, x in zip(range(-20, 106), real_samples(values, 128, -20, 106)))


def run(work, d, family, outdir, top):
    sys.path.insert(0, str(work / "race-three-high"))
    import height

    ctx.prec = 300
    check_dft()
    height.T = top
    height.H = 13000 * (top // 20000)
    height.SIZE = (1 << 21) * (top // 20000)
    # At 40000 the doubled strip parameter and closer rotation preserve the
    # damping at the terminal ordinate. setup() rechecks its error bounds.
    if top == 40000:
        height.STRIP = 640
        height.PHI = arb.pi()/2-arb(1)/320
        height.ROT = acb(0,height.PHI).exp()
    src = inspect.getsource(height.boxes)
    lo = src.index("    grid=")
    hi = src.index("    dt=", lo)
    src = src[:lo] + src[hi:]
    a = "    fs=np.array([float(fft[j%SIZE].real) for j in range(-mid,stop+ORDER)])"
    b = "        exact=[fft[(base+j)%SIZE].real for j in range(ORDER)]"
    assert src.count(a) == 1 and src.count(b) == 1
    src = src.replace(a, "    table=real_samples(vals,SIZE,-mid,stop+ORDER)\n"
                         "    fs=np.array([float(x) for x in table])")
    src = src.replace(b, "        exact=table[base+mid:base+mid+ORDER]\n"
                         "        assert len(exact)==ORDER")
    scope = dict(vars(height), real_samples=real_samples)
    exec(compile(src, "height.boxes at 20000", "exec"), scope)
    started = monotonic()
    print("quadrature", d, family, flush=True)
    vs, k, err, herr = height.setup(d, family)
    print("quadrature ready", round(monotonic()-started, 1), str(err), flush=True)
    roots = scope["boxes"](vs, k, err)
    print("sign boxes", len(roots), round(monotonic()-started, 1), flush=True)
    winding = height.horizontal_count(d, family, vs, k, herr)
    assert winding == len(roots), (winding, len(roots))
    previous = top // 2
    old_dir = work / "race-three-high" if previous == 10000 else outdir
    old_file = old_dir / f"certified{d}-{family}-{previous}.json"
    old = json.loads(old_file.read_bytes())
    old_roots = [x for x in old["positive_zeros"] if x < previous]
    assert len(old_roots) == sum(x < previous for x in roots)
    assert all(abs(arb(str(a))-arb(str(b))) < arb("1e-10") for a,b in zip(old_roots, roots))
    record = dict(discriminant=-d, family=family, height=height.T,
                  H=height.H, size=height.SIZE, bits=ctx.prec,
                  radius=4.1e-9, winding=winding, positive_zeros=roots,
                  old_file_sha256=hashlib.sha256(old_file.read_bytes()).hexdigest(),
                  upstream_sha256=hashlib.sha256(Path(height.__file__).read_bytes()).hexdigest())
    output = outdir / f"certified{d}-{family}-{top}.json"
    output.write_text(json.dumps(record, separators=(",", ":"))+"\n", encoding="ascii")
    print("PASS", d, family, winding, "reconfirmed prefix",len(old_roots),
          "seconds", round(monotonic()-started,1), "sha256",hashlib.sha256(output.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("d", type=int, choices=(23,83))
    parser.add_argument("family", choices=("chi","f"))
    parser.add_argument("--height",type=int,choices=(20000,40000),default=20000)
    args = parser.parse_args()
    assert __debug__
    run(args.work, args.d, args.family, Path(__file__).resolve().parent, args.height)
