"""Exact arithmetic for lower.md. Run with Python 3.9+ and no packages."""

from collections import defaultdict
from fractions import Fraction as Q
from math import factorial

D0 = Q("0.42253")
LAMBDA_MIN = Q("0.1359")
VACUUM_COST = Q("1.743")
HEAVY_COST = Q("2.3")
A, B, C = map(Q, ("0.332", "0.523", "0.714"))
N = 32
MARGIN = Q("0.00005")


def dimension(label):
    p, q = label
    return (p + 1) * (q + 1) * (p + q + 2) // 2


def shift(series, dual_sign=1):
    """Multiply by chi_3 + dual_sign * chi_3bar."""
    out = defaultdict(int)
    for (p, q), value in series.items():
        for dp, dq in ((1, 0), (-1, 1), (0, -1)):
            if p + dp >= 0 and q + dq >= 0:
                out[p + dp, q + dq] += value
            if p - dp >= 0 and q - dq >= 0:
                out[p - dp, q - dq] += dual_sign * value
    return out


def truncated_kernel():
    counts = {(0, 0): 1}
    kernel = defaultdict(int)
    for j in range(N + 1):
        assert sum(dimension(r) * m for r, m in counts.items()) == 6**j
        for r, m in counts.items():
            kernel[r] += Q(m, factorial(j))
        counts = shift(counts)
    return kernel


def tail():
    return Q(6**(N + 1), factorial(N + 1)) / (1 - Q(6, N + 2))


def sector_checks(kernel):
    upper_a0 = kernel[0, 0] + tail()
    for label in ((1, 0), (0, 1), (2, 0), (0, 2), (1, 1)):
        bound = D0 if sum(label) == 1 else LAMBDA_MIN
        assert kernel[label] >= dimension(label) * bound * upper_a0
    assert 1 / (18 * D0**4) < VACUUM_COST
    assert 1 / (18 * D0**2 * min(D0, HEAVY_COST * LAMBDA_MIN)) < 1
    t = B - A
    assert t == C - B > 0
    xi = 1 / B - 1 / C
    theta = (1 / A - 1 / C) * VACUUM_COST - 2 * t
    assert theta > 0 and xi > 0
    # Extremes of the three projected probabilities, in table order.
    assert max(-t + theta / 32, -t - theta / 4 + xi) <= 0
    assert max(-2*t + theta/8, -2*t - 5*theta/32 + xi) <= 0
    assert max(-2*t + theta/32, -2*t - theta/4 + HEAVY_COST*xi) <= t
    print("Convolution ratios, column norms and sector allocation verified.")
    return 4*t + theta/4, 4*t - theta/4


def trace_checks():
    # Exact interpolation on a 7 by 7 unit-circle grid, Laurent degrees <= 3.
    circle = [(Q(16-j*j, 16+j*j), Q(8*j, 16+j*j)) for j in range(-3, 4)]
    assert len(set(circle)) == 7
    for c1, s1 in circle:
        for c2, s2 in circle:
            cos = (c1, c2, c1*c2 - s1*s2)
            sin = (s1, s2, -c1*s2 - s1*c2)
            x, y = sum(cos) / 3, sum(sin) / 3
            g = sum((s-y)**2 for s in sin) / 9
            gy = sum((c-x)**2 for c in cos) / 9
            hess = sum(c*(s-y)**2 for c, s in zip(cos, sin)) / 9
            assert g == Q(1, 6) + x/3 - x*x/2 + y*y/6
            assert gy == Q(1, 6) - x/3 + x*x/6 - y*y/2
            assert 12*hess == -1 + x + 9*x*x - 9*x**3 + (7*x+1)*y*y
            lap_g = -8*x/9 + 8*x*x/3 - g - 8*y*y/9 + gy/3
            assert 9*lap_g == -1 - 12*x + 29*x*x - 11*y*y
    print("Gradient, Laplacian and central Hessian polynomials verified.")


def polynomial(ell, kappa):
    """Coefficients of 1, x, x^2, x^3, y^2, xy^2 in the bound for C."""
    g = (Q(1, 6), Q(1, 3), -Q(1, 2), 0, Q(1, 6), 0)
    lap = tuple(Q(k, 9) for k in (-1, -12, 29, 0, -11, 0))
    psi = tuple(Q(k, 12) for k in (-1, 1, 9, -9, 1, 7))
    gamma = 2*ell - kappa*ell**2
    return [int(i == 2) - gamma*g[i] + ell**2*(lap[i]/2 + 2*psi[i])
            for i in range(6)]


def certify(kernel, alpha, beta, face, connector, ell, target):
    kappa = Q(8, 3) + Q(5, 2)*face + connector/2
    poly = polynomial(ell, kappa)
    poly[1] -= 10*C
    const = [C*(A + 8*target + charge) + MARGIN
             for charge in (0, alpha, alpha + beta)]
    # Each monomial has dimension-weighted absolute coefficient sum <= 1.
    remainder = (sum(map(abs, poly)) + max(map(abs, const))) * tail()

    first = shift(kernel)
    second = shift(first)
    third = shift(second)
    diff2 = shift(shift(kernel, -1), -1)
    mixed = shift(diff2)
    terms = (kernel, first, second, third, diff2, mixed)
    divisors = (1, 6, 36, 216, -36, -216)
    labels = set().union(*terms)

    def positive_mass(offset):
        total = Q(0)
        for label in labels:
            weight = const[min(sum(label), 2)] + 8*C*offset
            value = weight * kernel.get(label, 0)
            value += sum(p * table.get(label, 0) / den
                         for p, table, den in zip(poly, terms, divisors))
            if value > 0:
                total += dimension(label) * value
        return total

    positive = positive_mass(Q(0))
    assert positive < Q(2, 10**21)
    assert remainder < Q(1, 10**10)
    assert positive + remainder < MARGIN
    assert positive_mass(Q("0.0001")) > MARGIN
    print(f"Bound u > {target}, with kappa = {kappa}, ell = {ell}")
    print("  Finite positive mass =", positive)
    print("  Tail bound =", remainder)
    print("  Negative control at target + 0.0001 fails as expected.")


def verify(face, connector):
    """Use the two uniform conditional bounds from upper.py for L >= 16."""
    trace_checks()
    k = truncated_kernel()
    a, b = sector_checks(k)
    certify(k, a, b, Q(1), Q(1), Q("0.16"), Q("0.4493"))
    target = Q("0.450")
    certify(k, a, b, face, connector, Q("0.18"), target)
    return target


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    verify(Q("0.7531"), Q("0.9017"))
