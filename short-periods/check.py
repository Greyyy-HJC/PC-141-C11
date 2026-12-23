"""Reproduce the pinned certificate before checking the short-period extension."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
V2 = ROOT / "v2"
MANIFEST = "fd8958fa2a0e4143f341fb8273e0dd1c993cd6b644e3f36f1fa8a3c73a4b15e3"


def baseline():
    manifest = (V2 / "SHA256SUMS").read_bytes()
    if sha256(manifest).hexdigest() != MANIFEST:
        raise ValueError("Unexpected v2 manifest")
    for row in manifest.decode().splitlines():
        digest, name = row.split("  ")
        if sha256((V2 / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"v2 checksum mismatch for {name}")
    replay = subprocess.check_output([sys.executable, "-I", "check.py"], cwd=V2)
    if replay.replace(b"\r\n", b"\n") != (V2 / "check_output.txt").read_bytes():
        raise ValueError("Unexpected v2 output")
    print("Pinned v2 at 1c241e41 verified, including the v1 replay.")


def all_neighbours(upper):
    # Optional cross-check of the reduction to two symmetry representatives.
    p = upper["P"]
    for length in [*range(4, 16), None]:
        grid = upper["Lattice"](length)
        _, _, detours = grid.inspect(p, frozenset())
        seen = {}
        assert len(detours) == 20
        for kind, path, _ in detours.values():
            counts, costs, _ = grid.inspect(path, upper["edges"](p))
            assert seen.setdefault(kind, (counts, costs)) == (counts, costs)
        assert set(seen) == {"D", "T"}
    print("All 20 neighbours agree within their families on all 13 geometries.")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that all assertions are checked.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all-neighbours", action="store_true",
                        help="check all attachments in addition to the orbit test")
    args = parser.parse_args()
    baseline()
    run_path(str(ROOT / "corners.py"))["verify"]()
    lower = run_path(str(ROOT / "lower.py"))["verify"]()
    upper = run_path(str(ROOT / "torus.py"))
    short, long = upper["verify"]()
    if args.all_neighbours:
        all_neighbours(upper)
    assert lower == Q(".4541")
    assert (short, long) == (Q(".6770"), Q(".6765"))
    assert long - lower == Q(".2224") and short - lower == Q(".2229")
    print("PASS. Arithmetic and incidence checks for the written argument.")
    print("L = 3: lower bound 0.4541 only.")
    print("L = 4: 0.4541 < u < 0.6770.")
    print("L >= 5: 0.4541 < u < 0.6765. Limit width 0.2224.")


if __name__ == "__main__":
    main()
