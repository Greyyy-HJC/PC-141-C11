"""Run all finite checks together with no external dependencies or network."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def module(filename):
    return run_path(str(Path(__file__).resolve().with_name(filename)))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print("1. Polynomial score tests and local geometry")
    eta, face, connector = module("upper.py")["verify"]()
    assert (eta, face, connector) == (Q(".7957"), Q(".7531"), Q(".9017"))

    print("\n2. Transfer estimates and cubic character certificate")
    lower = module("lower.py")["verify"](face, connector)

    print("\n3. Folded eigenangle comparison")
    integration = module("integral.py")
    certify, scale = integration["certify"], integration["SCALE"]
    upper = Q(".6797")
    lo, hi = certify(eta, upper)
    assert lo <= hi < 0
    outward = (lo*scale//1, -(-hi*scale//1))
    assert outward == (-10999395347193740, -10999392978717951)
    print("Signed integral times 10^24 enclosed in", outward)
    lo, hi = certify(eta, upper-Q(".0001"))
    assert 0 < lo <= hi
    print("Negative control at 0.6796 gives a positive integral as expected.")

    assert lower == Q(".4500") and upper - lower == Q(".2297")
    print("\nPASS. Finite checks for the written argument agree.")
    print("Interval for periodic limits: [0.4500, 0.6797]. Width 0.2297.")
    print("The requested width 0.001 remains open.")


if __name__ == "__main__":
    main()
