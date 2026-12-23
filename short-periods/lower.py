"""Short-period conditional and transfer checks. Python 3.10+."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod, isqrt
from pathlib import Path
from runpy import run_path

base = Path(__file__).resolve().parent / "v2"
v = run_path(str(base / "lower_next.py"))
old = v["old"]
upper = run_path(str(base / "baseline" / "upper.py"))
M = upper["BASE"]


def small_geometry(L):
    # A positive link is identified by its tail and positive direction.
    zero = (0, 0, 0, 0)

    def step(x, d, sign=1):
        return tuple((n+sign*(i == d)) % L for i, n in enumerate(x))

    def face(x, d, h):
        return frozenset(((x, d), (step(x, h), d), (x, h), (step(x, d), h)))

    def through(link, dim=4):
        x, d = link
        faces = {face(y, d, h) for h in range(dim) if h != d
                 for y in (x, step(x, h, -1))}
        assert len(faces) == 2*(dim-1)
        assert all(len(f) == 4 for f in faces)
        assert all(f & g == {link} for f, g in combinations(faces, 2))
        return faces

    p = face(zero, 0, 1)
    r = face(step(zero, 3), 0, 1)
    assert not p & r
    around = {f for e in p for f in through(e)} - {p}
    assert len(around) == 20
    assert len([f for f in around if f & r]) == 4
    for e in p:
        through(e, 3)
    costs = Counter()
    for f in around:
        known = f | p
        counts = Counter(len(h-known) for e in f-p for h in through(e)-{f})
        assert sum(counts.values()) == 15
        cost = sum(n*M[k] for k, n in counts.items())/9
        costs[cost] += 1
    return costs


def certify(kernel, alpha, beta, a, c, slope, ell, target, margin):
    kappa = Q(8,3) + Q(5,2)*Q(".777") + M[1]/2
    poly = old["polynomial"](ell, kappa)
    poly[1] -= (slope+2)*c
    const = [c*(a+slope*target+charge)+margin
             for charge in (0,alpha,alpha+beta)]
    tail = old["tail"]()*(sum(map(abs,poly))+max(map(abs,const)))
    shift = old["shift"]
    x = shift(kernel)
    xx = shift(x)
    yy = shift(shift(kernel,-1),-1)
    terms = (kernel,x,xx,shift(xx),yy,shift(yy))
    den = (1,6,36,216,-36,-216)

    def positive(delta):
        mass = Q(0)
        for R in set().union(*terms):
            w = const[min(sum(R),2)] + slope*c*delta
            value = w * kernel.get(R,0) + sum(
                h*v.get(R,0)/z for h,v,z in zip(poly,terms,den))
            mass += old["dimension"](R) * max(Q(0),value)
        return mass

    pos = positive(Q(0))
    assert pos + tail < margin
    assert positive(Q(".0001")) > margin
    print("Finite positive mass:",pos)
    print("Tail bound:",tail)
    print("Certified lower threshold",target,"for L >= 3. Control +0.0001 failed as expected.")
    return target


def simple():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    upper["score_checks"]()
    for L in range(3,7):
        costs = small_geometry(L)
        assert max(costs) == Q(6713,5000)
        assert min(Q(m)+2*(max(costs)-Q(d))/Q(b)
                   for d,m,b,_ in upper["ROWS"]) < Q(".777")
        print("Side", L, "neighbour costs:", sorted(costs.items()))
    old["trace_checks"]()
    kernel = old["truncated_kernel"]()
    alpha, beta = v["label_bounds"](kernel)
    return certify(kernel, alpha, beta, v["a"], v["c"],
                   Q("7.1138"), Q(".175"), Q(".4519"), Q(".00001"))


def strengthened(kernel):
    # We retain the three-fundamental input and the aligned part of the fourth.
    a, b, e, l, u4, c = map(Q, (".33972", ".51086", ".66735",
                               ".76720", ".628", ".83551"))
    t, r = Q(".17221"), Q(".49255")
    d, g, g8, M0 = (v[name] for name in ("d","g","g8","M"))
    dh = Q(".42254")
    assert kernel[1,0]+old["tail"]() <= 3*dh*kernel[0,0]
    assert kernel[0,1]+old["tail"]() <= 3*dh*kernel[0,0]
    theta = (1/a-1/c)*M0+c-a-4*t
    assert 0 < a < b < u4 < e < l < c and theta > 0
    excess = [1/w-1/c for w in (a,b,e,l,u4)]
    one,two,three = [v["route_counts"](i) for i in (1,2,3)]
    assert max(three.values()) == 2
    allowed = v["labels"]
    floors = {"0": Q(1), "+": d, "-": d, "6": g, "6bar": g, "8": g8}
    dims = {"0": 1, "+": 3, "-": 3, "6": 6, "6bar": 6, "8": 8}
    one_budget, four_budget = {}, {}
    for z in product(allowed, repeat=4):
        n = 4-z.count("0")
        f = z.count("+")+z.count("-")
        h = n-f
        j = sum(all(z[(i+k) % 4] == arrow for k in (-1,0,1))
                for i in range(4) for arrow in v["arrows"])
        if n==f and n<4:
            weight = (a,b,e,l)[n]
        else:
            weight = u4 if j==4 else c
        rem = a+n*t+h*r-weight-theta*j/32
        for k, routes in ((2,two),(3,three)):
            if routes[z]:
                assert "other" not in z
                ratio = dh**k / prod(floors[i] for i in z)
                rem -= excess[k]*routes[z]*ratio/18
        assert rem >= 0, (z,rem)
        if one[z]:
            assert j==1
            one_budget[z] = rem + 9*theta/32
        if z != ("0",)*4 and any(set(z) <= out for out in
                                  ({"0","8"},{"+","6bar"},{"-","6"})):
            assert not (one[z] or two[z] or three[z]) and rem > 0
            four_budget[z] = rem

    # One input arrow. The Haar-orthogonal output fractions are dim(T)/9.
    maximum = Q(0)
    for site in range(4):
        for source in ("+","-"):
            total = Q(0)
            for arrow in ("+","-"):
                for T in v["fusion"](source,arrow):
                    z = tuple(T if i==site else arrow for i in range(4))
                    total += excess[1]*dims[T]/(324*d*d*floors[T]*one_budget[z])
            maximum = max(maximum,total)
    assert maximum < 1
    print("One-input weighted squared norm below 1:",maximum)

    # The product of four normalized squared corner factors is rational.
    # Compute its square without any rounded roots, then take an exact root.
    maximum = Q(0)
    for charges in product((1,8),repeat=4):
        total = Q(0)
        for pair in (("-","6"), ("0","8")):
            if pair[0]=="0" and charges==(1,)*4:
                continue  # odd character combination cancels this branch
            for z in product(pair,repeat=4):
                norm4 = Q(1)
                for i,charge in enumerate(charges):
                    p,q = dims[z[i-1]], dims[z[i]]
                    if charge==1:
                        norm4 *= int(p==q)
                    else:
                        norm4 *= Q((p-1)**2 if p==q else p*q,64)
                if not norm4:
                    continue
                factor = Q(isqrt(norm4.numerator),isqrt(norm4.denominator))
                assert factor**2 == norm4
                mult = 2 if pair[0]=="0" else 1
                assert four_budget[z] == four_budget[tuple(
                    {"-":"+","6":"6bar"}.get(i,i) for i in z)]
                ratio = dh**4/prod(floors[i] for i in z)
                total += excess[4]*mult*ratio*factor/(36*four_budget[z])
        maximum = max(maximum,total)
    assert maximum < Q(".8")
    print("Aligned four-input weighted squared norm below 0.8:",maximum)
    return certify(kernel,4*t+theta/4,4*r-theta/4,a,c,
                   Q("8.038"),Q(".17434"),Q(".4541"),Q(".00001"))


def verify():
    simple()
    return strengthened(old["truncated_kernel"]())


if __name__ == "__main__":
    verify()
