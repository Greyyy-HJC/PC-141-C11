"""Certify a strict upper comparison by rational product quadrature. See quadrature.md."""

import argparse
from fractions import Fraction as Q
from math import factorial


# Approximate Gauss-Legendre nodes and probability weights on [-1,1].
# They are used as rationals, normalized and checked from scratch in rule().
SEEDS = (
    ("0.095012509837637440185319335", "0.094725305227534248142698362"),
    ("0.281603550779258913230460501", "0.091301707522461794433381834"),
    ("0.458016777657227386342419443", "0.084578259697501269094656040"),
    ("0.617876244402643748446671764", "0.074797994408288366040750865"),
    ("0.755404408355003033895101195", "0.062314485627766936026238141"),
    ("0.865631202387831743880467898", "0.047579255841246392404962554"),
    ("0.944575023073232576077988416", "0.031126761969323946431421918"),
    ("0.989400934991649932596154173", "0.013576229705877047425890286"),
)
SCALE = 10**24
ONE = (SCALE, SCALE)
T_PANELS, H_PANELS = 10, 6
MAX_MODULUS = 4096


def require(test, description):
    if not test:
        raise ArithmeticError(description)


def rule():
    half = [(Q(x), int(w.replace(".", ""))) for x, w in SEEDS]
    raw = [(sign*x, w) for x, w in half for sign in (-1, 1)]
    mass = sum(w for x, w in raw)
    require(all(-1 < x < 1 and w > 0 for x, w in raw), "invalid rule")
    defects = []
    for j in range(32):
        moment = sum(w*x**j for x, w in raw) / mass
        exact = Q(1, j+1) if j % 2 == 0 else Q(0)
        defects.append(abs(moment-exact))
    require(max(defects) < Q(1, 10**25), "moment error")

    def error(panels, radius):
        z = 1 / (2*panels*radius)
        require(0 < z < 1, "Taylor disk too small")
        return MAX_MODULUS * (sum(d*z**j for j, d in enumerate(defects))
                              + 2*z**32/(1-z))

    return raw, mass, error(T_PANELS, Q(1, 5)) + error(H_PANELS, Q(1, 3))


# Each pair of integers encloses a real number after division by SCALE.
def point(x):
    return (x*SCALE)//1, -((-x*SCALE)//1)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def sub(a, b):
    return a[0]-b[1], a[1]-b[0]


def times(a, n):
    return a[0]*n, a[1]*n  # n is a nonnegative integer


def divide(a, n):
    return a[0]//n, -(-a[1]//n)  # n is a positive integer


def mul(a, b):
    lo, hi = a
    left, right = b
    corners = (lo*left, lo*right, hi*left, hi*right)
    return min(corners)//SCALE, -(-max(corners)//SCALE)


def pi_interval():
    # pi/4 = atan(1/2) + atan(1/3), by the tangent addition formula.
    lo = hi = Q(0)
    for d in (2, 3):
        lower = sum(Q((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(48))
        lo += lower
        hi += lower + Q(1, 97*d**97)
    return point(4*lo)[0], point(4*hi)[1]


def cosine(a):
    require(0 <= a[0] <= a[1] <= 4*SCALE, "cosine domain")
    z = mul(a, a)
    p = ONE
    for n in range(44, 0, -2):
        p = sub(ONE, divide(mul(z, p), n*(n-1)))
    return p[0]-1, p[1]+1


def exp_minus(a):
    x = divide(a, 32)
    require(0 <= x[0] <= x[1] <= 2*SCALE, "exponential domain")
    p = ONE
    for n in range(32, 0, -1):
        p = sub(ONE, divide(mul(x, p), n))
    p = p[0]-1, p[1]+1
    for _ in range(5):
        p = mul(p, p)
    return p


def grid(raw, panels):
    return [(point((2*i+1+x)/(2*panels)), w)
            for i in range(panels) for x, w in raw]


def certify(eta, upper):
    eta, upper = Q(eta), Q(upper)
    require(Q("0.74") <= eta <= Q("0.81"), "eta outside [0.74,0.81]")
    require(Q("0.67") <= upper <= Q("0.685"), "endpoint outside [0.67,0.685]")
    require(4**46*SCALE < factorial(46), "cosine Taylor remainder")
    require(2**33*SCALE < factorial(33), "exponential Taylor remainder")
    raw, mass, remainder = rule()
    eta_i, upper_i = point(eta), point(upper)
    pi = pi_interval()
    hs = grid(raw, H_PANELS)
    lo = hi = 0
    for t, wt in grid(raw, T_PANELS):
        r = mul(pi, t)
        cr = cosine(r)
        first = mul(t, sub(ONE, mul(cr, cr)))
        rr = times(mul(r, r), 2)
        for h, wh in hs:
            s = divide(mul(r, h), 3)
            cs = cosine(s)
            cs2 = mul(cs, cs)
            c2 = sub(times(cs2, 2), ONE)
            c3 = mul(cs, sub(times(cs2, 4), times(ONE, 3)))
            gap = sub(c3, cr)
            jac = mul(first, mul(gap, gap))
            trace = add(times(mul(cr, cs), 2), c2)
            distance = add(rr, times(mul(s, s), 6))
            z = add(sub(times(ONE, 6), times(trace, 2)), mul(eta_i, distance))
            signed = sub(divide(trace, 3), upper_i)
            lower, higher = mul(mul(jac, signed), exp_minus(z))
            lo += wt*wh*lower
            hi += wt*wh*higher
    denominator = SCALE * T_PANELS * H_PANELS * mass**2
    return Q(lo, denominator)-remainder, Q(hi, denominator)+remainder


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("eta", type=Q, help="quadratic coefficient, decimal or fraction")
    parser.add_argument("upper", type=Q, help="proposed endpoint, decimal or fraction")
    args = parser.parse_args()
    lo, hi = certify(args.eta, args.upper)
    print(f"eta = {args.eta}, endpoint = {args.upper}")
    print(f"Signed integral in [{(lo*SCALE)//1}, {-((-hi*SCALE)//1)}] * 10^-24")
    if hi >= 0:
        raise SystemExit("No strict upper certificate at this endpoint.")
    print("PASS: strict negative sign including quadrature and rounding errors.")


if __name__ == "__main__":
    main()
