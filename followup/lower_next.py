"""Exact certificate for lower_next.md. Python 3.10+ standard library."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

old = run_path(str(Path(__file__).resolve().parent / "baseline" / "lower.py"))
d, g, g8, M = map(Q, (".42253", ".1359", ".1622", "1.743"))
a, b, e, c = map(Q, (".3713", ".545", ".70", ".792"))
t, r, heavy = map(Q, (".1745", ".40", "2.12"))
xi, zeta = 1/b - 1/c, 1/e - 1/c
theta = (1/a - 1/c)*M + c - a - 4*t
slope, ell, target, margin = map(Q, ("7.112", ".177", ".4519", ".00005"))
arrows = ("+", "-")
labels = ("0", "+", "-", "6", "6bar", "8", "other")


def fusion(x, arrow):
    """All possible output labels on a trivial or fundamental input."""
    if x == "0":
        return (arrow,)
    if x != arrow:
        return ("0", "8")
    return ("6", "-") if arrow == "+" else ("6bar", "+")


def route_counts(k):
    paths = Counter()
    for source in product(("0", "+", "-"), repeat=4):
        if source.count("0") != 4-k:
            continue
        for arrow in arrows:
            for dest in product(*(fusion(x, arrow) for x in source)):
                paths[dest] += 1
    return paths


def label_bounds(kernel):
    top = kernel[0, 0] + old["tail"]()
    for lab, floor in (((1, 0), d), ((0, 1), d), ((2, 0), g),
                       ((0, 2), g), ((1, 1), g8)):
        assert kernel[lab] >= top * old["dimension"](lab) * floor
    assert 1/(18*d**4) <= M and g8 >= g
    assert (max(1, 1/(heavy*g8)) + max(1/d, 1/(heavy*g)))/(36*d*d) <= 1
    assert 0 < a < b < e < c and theta > 0 and min(xi, zeta, t, r) > 0
    one, two = route_counts(1), route_counts(2)
    assert max(one.values()) == 1 and max(two.values()) == 2
    assert all(set(z) <= set(labels[:-1]) for z in one.keys() | two.keys())
    tested = 0
    for z in product(labels, repeat=4):
        n = 4-z.count("0")
        f = z.count("+")+z.count("-")
        h = n-f
        j = sum(all(z[(i+k) % 4] == arrow for k in (-1, 0, 1))
                for i in range(4) for arrow in arrows)
        assert j in (0, 1, 4)
        if one[z]:
            assert j == 1
        if two[z]:
            assert f >= 2 and "other" not in z
        # The exceptional vacuum image Pi is handled separately. At j=4 the
        # calculation here is only for the orthogonal complement of Pi.
        weight = a if n == 0 else b if n == f == 1 else e if n == f == 2 else c
        m2 = Q(two[z], 18)/(d**(f-2)*g**h) if two[z] else Q(0)
        # At j=1, Q is the two-singlet projection within that label block.
        for q in ((0, 1) if j == 1 else (0,)):
            m1 = (heavy if h else Q(1)) * q
            residual = (weight-a-n*t-h*r + theta*(j-9*q)/32
                        + xi*m1 + zeta*m2)
            assert residual <= 0, (z, q, residual)
            tested += 1
    print(f"Checked {len(labels)**4} ordered label patterns and {tested} scalar cases.")
    print("Largest number of routes for one and two fundamental inputs:",
          max(one.values()), max(two.values()))
    return 4*t+theta/4, 4*r-theta/4


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    old["trace_checks"]()
    kernel = old["truncated_kernel"]()
    alpha, beta = label_bounds(kernel)
    # These two conditional bounds are established by the pinned baseline.
    kappa = Q(8, 3) + Q(5, 2)*Q(".7531") + Q(".9017")/2
    poly = old["polynomial"](ell, kappa)
    poly[1] -= (slope+2)*c
    const = [c*(a+slope*target+charge)+margin
             for charge in (0, alpha, alpha+beta)]
    tail = old["tail"]()*(sum(map(abs, poly))+max(map(abs, const)))
    shift = old["shift"]
    x = shift(kernel)
    xx = shift(x)
    yy = shift(shift(kernel, -1), -1)
    terms = (kernel, x, xx, shift(xx), yy, shift(yy))
    den = (1, 6, 36, 216, -36, -216)

    def positive(delta):
        mass = Q(0)
        for R in set().union(*terms):
            w = const[min(sum(R), 2)] + slope*c*delta
            value = w*kernel.get(R, 0) + sum(
                h*v.get(R, 0)/z for h, v, z in zip(poly, terms, den))
            mass += old["dimension"](R)*max(0, value)
        return mass

    pos = positive(Q(0))
    assert pos + tail < margin
    assert positive(Q(".0001")) > margin
    print("Finite positive part:", pos)
    print("Absolute tail bound:", tail)
    print("Negative control at 0.4520 fails as expected.")
    print("Lower bound from the written argument: u > 0.4519 for L >= 16.")
    return target


if __name__ == "__main__":
    verify()
