"""Run the archived -23 generator at 80000 with a fixed, auditable parameter change."""
import argparse
import hashlib
import inspect
import json
import math
import sys
from pathlib import Path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
PINS = {
    "generator40.py": "a5dca7e50465ed1f3f90a0c557032b4410412667f7f00f6444ba36e41f9f7914",
    "race-three-high/height.py": "04b06bf25c1faa557c2a507d79226bca9d5ab25ed6bd27ade2b58d0c5d834d9a",
    "certified23-chi-40000.json": "76018edc39675f9cf9a6a77e1240e492dcbd66a2b238d02bb8ebe5d86557af47",
    "certified23-f-40000.json": "1d3a51daebf01a91f1b50e68d2edf65f9066db99a5ba1489fcbcd886d486f35b",
}


def preflight(tag, height):
    ctx.prec = 300
    h, size, strip, top, width, order = 52000, 2**23, 1280, 80000, 15, 176
    phi = arb.pi() / 2 - arb(1) / 640
    b = 2 * arb.pi() / arb(23).sqrt() if tag == "f" else arb.pi() / 23
    a = arb(1) / 2 if tag == "f" else arb(3) / 4
    k = arb(1) if tag == "f" else arb(1) / 2
    beta = b * (phi + arb(1) / strip).cos()
    assert beta > 0 and phi + arb(1) / strip < arb.pi() / 2
    w = b * phi.cos()
    edge = w * arb(width).exp()
    assert edge > a + arb(3) / 2 and edge > 1
    nmax = math.ceil(230 / float(w)) + 2
    cutoff_error = (nmax + 2) * arb(-230).exp() / (1 - (-w).exp())**2
    outside = 2 * w**(-3) * (-edge).exp() * (edge**2 + 2*edge + 2) / (1-(-edge).exp())**2
    norm = 2 / (beta*(beta.exp()-1))
    geometric = (-beta).exp() / (1-(-beta).exp())**2
    hnorm = 2*geometric*(1/beta+2/beta**2+2/beta**3)
    strip_gap = 2*arb.pi()*h-k*(top+2)
    assert strip_gap > 0
    def bound(delta, maximum):
        truncation = 2*(width+1)*((a+delta)*width).exp()*cutoff_error+outside
        alias = 2*maximum*(-strip_gap/strip).exp()/(1-(-2*arb.pi()*h/strip).exp())
        return (truncation+alias).upper()
    critical_quadrature = bound(0, norm)
    horizontal_quadrature = bound(arb(3)/2, hnorm)
    step = 2*arb.pi()*h/(size*k)
    interpolation = arb(10)**6*(width*k*step)**order*math.factorial(order//2)**2/math.factorial(order)
    sign_error = ((order//2+1)**2*(critical_quadrature+interpolation)).upper()
    horizontal_error = (horizontal_quadrature+arb(10)**18*(arb(3)*width/4)**141/math.factorial(141)).upper()
    # Recover the archived setup's own cutoff and aliasing calculation through
    # its return point before the expensive coefficient and sample generation.
    source = inspect.getsource(height.setup)
    stop = "    if name=='f':\n        co=theta_coefficients(q,nmax)"
    assert source.count(stop) == 1
    prefix = source[:source.index(stop)] + "    return err,herr\n"
    scope = dict(vars(height), H=h, T=top, SIZE=size, STRIP=strip, PHI=phi, ROT=acb(0,phi).exp())
    exec(compile(prefix, "archived error prefix", "exec"), scope)
    other_critical, other_horizontal = scope["setup"](23, tag)
    assert abs(other_critical-critical_quadrature) < critical_quadrature*arb("1e-70")
    assert abs(other_horizontal-horizontal_quadrature) < horizontal_quadrature*arb("1e-70")
    return {
        "D": -23, "family": tag, "T": top, "H": h, "DFT_size": size, "DFT_pieces": 16, "precision_bits": 300,
        "width": width, "strip": strip, "rotation_deficit": "1/640", "interpolation_order": order,
        "horizontal_taylor_order": 140, "series_cutoff_n_max": nmax,
        "quadrature_beta": beta.str(25), "horizontal_strip_margin": strip_gap.str(25),
        "sampling_step": step.str(25), "critical_quadrature_error_upper": critical_quadrature.str(35),
        "horizontal_quadrature_error_upper": horizontal_quadrature.str(35),
        "signed_endpoint_error_upper": sign_error.str(35), "horizontal_taylor_error_upper": horizontal_error.str(35),
        "upstream_inputs_sha256": PINS,
    }


def main(tag, dry):
    for name, expected in PINS.items():
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest() == expected, name
    sys.path.insert(0, str(HERE / "race-three-high"))
    import height
    payload = json.dumps(preflight(tag, height), indent=2) + "\n"
    path = HERE / f"parameters23-{tag}-80000.json"
    if path.exists():
        assert path.read_text(encoding="ascii") == payload
    else:
        with path.open("x", encoding="ascii") as out:
            out.write(payload)
    if dry:
        print(payload, end="")
        return
    result_file = HERE/f"certified23-{tag}-80000.json"
    assert not result_file.exists(), result_file
    baseline = HERE / "generator40.py"
    source = baseline.read_text(encoding="utf-8-sig")
    for old, new in [
        ("if top == 40000:", "if top == 80000:"),
        ("height.STRIP = 640", "height.STRIP = 1280"),
        ("height.PHI = arb.pi()/2-arb(1)/320", "height.PHI = arb.pi()/2-arb(1)/640"),
    ]:
        assert source.count(old) == 1
        source = source.replace(old, new)
    scope = {"__name__": "fixed_generator80", "__file__": str(baseline)}
    exec(compile(source, str(baseline), "exec"), scope)
    scope["run"](HERE, 23, tag, HERE, 80000)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("family", choices=("chi", "f"))
    parser.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    assert __debug__
    main(args.family, args.preflight)
