"""Reproduce #4871 and verify the follow-up bounds without network access."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from subprocess import check_output
import sys

ROOT = Path(__file__).resolve().parent
BASE = ROOT / "baseline"


def run():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    for row in (BASE/"SHA256SUMS").read_text().splitlines():
        digest, name = row.split("  ")
        assert sha256((BASE/name).read_bytes()).hexdigest() == digest
    replay = check_output([sys.executable,"-I",str(BASE/"check.py")])
    assert replay.replace(b"\r\n",b"\n") == (BASE/"check_output.txt").read_bytes().replace(b"\r\n",b"\n")
    print("Pinned #4871 files and baseline replay verified.")
    lower = run_path(str(ROOT/"lower_next.py"))["verify"]()
    upper = run_path(str(ROOT/"upper_next.py"))["verify"]()
    assert lower == F(".4519") and upper == F(".6770")
    assert upper-lower == F(".2251")
    print("PASS. Periodic limit interval [0.4519, 0.6770], width 0.2251.")
    print("Improvement relative to #4871: 0.0046. Target 0.001 remains open.")


if __name__ == "__main__":
    run()
