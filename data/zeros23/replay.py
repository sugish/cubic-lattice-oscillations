"""Check the stored 80,000-height zero table or repeat the interval computation."""

from argparse import ArgumentParser
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
from shutil import copyfile
import subprocess
import sys


HERE = Path(__file__).resolve().parent
GENERATOR = HERE / "generator"
TABLE = "certified23-f-80000.json"
TABLE_HASH = "cc96ef80d543c04e1ead57433436943b120458ad4377ec5949fa57f2561f0a67"


def load(path):
    return json.loads(path.read_bytes(), parse_float=Decimal)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inspect_table(record):
    roots = record["positive_zeros"]
    radius = record["radius"]
    assert record["discriminant"] == -23 and record["family"] == "f"
    assert record["height"] == 80000 and radius == Decimal("4.1e-9")
    assert len(roots) == record["winding"] == 255148
    assert roots[0] > radius and roots[-1] + radius < 80000
    assert all(b - a > 2*radius for a, b in zip(roots, roots[1:]))
    return roots


def check_source():
    assert digest(HERE / TABLE) == TABLE_HASH
    data = load(HERE / TABLE)
    roots = inspect_table(data)
    parameters = load(GENERATOR / "parameters23-f-80000.json")
    for name, expected in parameters["upstream_inputs_sha256"].items():
        assert digest(GENERATOR / name) == expected, name
    previous = GENERATOR / "certified23-f-40000.json"
    assert data["old_file_sha256"] == digest(previous)
    assert data["upstream_sha256"] == digest(GENERATOR / "race-three-high" / "height.py")
    prefix = load(previous)["positive_zeros"]
    assert len(prefix) == 118748
    assert roots[len(prefix)-1] + data["radius"] < 40000 < roots[len(prefix)] - data["radius"]
    assert all(abs(x-y) < Decimal("1e-10") for x, y in zip(roots, prefix))
    extra = load(HERE / "modular-signs23-f-40000-80000.json")
    assert extra["source_sha256"] == TABLE_HASH and extra["boxes"] == len(roots)-len(prefix)
    print(f"Matched input hashes, {len(roots)} disjoint boxes and the {len(prefix)}-zero prefix.")
    return parameters, roots


def regenerate(destination, parameters, stored):
    # Stage only the pinned inputs. The archived driver writes new output beside itself.
    destination.mkdir(parents=True, exist_ok=False)
    for name in [*parameters["upstream_inputs_sha256"], "extend80.py", "parameters23-f-80000.json"]:
        target = destination / name
        target.parent.mkdir(parents=True, exist_ok=True)
        copyfile(GENERATOR / name, target)
    subprocess.run([sys.executable, "-B", "-u", str(destination / "extend80.py"), "f"], check=True)
    fresh = inspect_table(load(destination / TABLE))
    # The generator proves a sign change at each new center +/- 4.0e-9.
    # Containment places that root inside the published box of radius 4.1e-9.
    assert all(abs(x-y) < Decimal("1e-10") for x, y in zip(fresh, stored))
    print(f"Regenerated and enclosed all {len(fresh)} roots in the distributed boxes.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", type=Path, metavar="NEW_DIRECTORY",
                        help="repeat sign checks and winding count in a fresh directory")
    args = parser.parse_args()
    parameters, roots = check_source()
    if args.full is not None:
        regenerate(args.full.resolve(), parameters, roots)
