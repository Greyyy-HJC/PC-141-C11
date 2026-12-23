"""Exact local geometry and polynomial checks for upper.md. Python 3.10+."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import comb

DIRECTIONS = (-4, -3, -2, -1, 1, 2, 3, 4)


def step(x, d):
    y = tuple(v + (i == abs(d)) * (1 if d > 0 else -1)
              for i, v in enumerate(x, 1))
    assert all(abs(v) <= 7 for v in y)
    return y


def walk(x, steps):
    path = []
    for d in steps:
        y = step(x, d)
        path.append((x, y))
        x = y
    return tuple(path)


def key(e):
    return tuple(sorted(e))


def edges(path):
    return frozenset(map(key, path))


@lru_cache(None)
def incident(e):
    x, y = e
    out = set()
    for d in DIRECTIONS:
        a, b = step(x, d), step(y, d)
        if a != y and b != x:
            out.add(edges((e, (x, a), (a, b), (b, y))))
    assert len(out) == 6
    return out


def direction(e):
    x, y = e
    return next(d for d in DIRECTIONS if step(x, d) == y)


def selected(path, pinned):
    # Mark all differentiated edges. A frame uses the original path prefix.
    tags, frames, children = {}, {}, {}
    focus = edges(path)
    plane = set(abs(direction(e)) for e in path)

    def add(e, tag, prefix):
        j = key(e)
        assert j not in tags and j not in pinned
        tags[j], frames[j] = tag, edges(prefix)

    for i, e in enumerate(path):
        if key(e) not in pinned:
            add(e, "F", path[:i])
    for i, e in enumerate(path):
        if key(e) in pinned:
            continue
        x, y = e
        d = direction(e)
        for z in DIRECTIONS:
            if abs(z) == abs(d):
                continue
            detour = walk(x, (z, d, -z))
            child = detour + ((y, x),)
            face = edges(child)
            if face == focus:
                continue
            assert face not in children
            tag = "D" if abs(z) in plane else "T"
            children[face] = tag, child
            for j, side in enumerate(detour):
                if tag == "D" or j == 1:
                    add(side, tag, path[:i] + detour[:j])

    earlier = set()
    for e in tags:
        assert (frames[e] & tags.keys()) <= earlier
        earlier.add(e)
    assert (tags.keys() & focus) == focus - pinned
    for face, (tag, _) in children.items():
        hits = Counter(tags[e] for e in face if e in tags)
        assert hits == {"F": 1, tag: 3 if tag == "D" else 1}
    touched = set().union(*(incident(e) for e in tags))
    assert (set(children) | {focus}) <= touched
    return tags, frames, children, touched - children.keys() - {focus}


BASE = (F(1), F(".9017"), F(".8417"), F(".8000"), F(".7688"))


def basic_cost(face, pinned):
    free = face - pinned
    k = len(free)
    assert k > 0
    total = F(0)
    for e in free:
        for g in incident(e) - {face}:
            assert g & face == {e}
            total += BASE[len(g - (pinned | face))]
    return total / (k*k)


def inspect(path, pinned):
    focus = edges(path)
    known = focus | pinned
    tags, frames, children, others = selected(path, pinned)
    stats, costs = Counter(), {}
    def record(kind, tag, f, fixed):
        k = len(f - fixed)
        cost = basic_cost(f, fixed)
        stats[kind, tag, k] += 1
        costs[kind, k] = max(costs.get((kind, k), 0), cost)
    for f, (tag, _) in children.items():
        record("near", tag, f, known)
    for f in others:
        hits = f & tags.keys()
        assert not (focus & f)
        assert all(not (frames[e] & f) for e in hits)
        assert len({tags[e] for e in hits}) == 1
        for e in hits:
            record("diag", tags[e], f, known | frames[e])
        for e, g in permutations(hits, 2):
            k = len(f - known)
            stats["mixed", tags[e], k] += 1
    return stats, costs, children


P = walk((0,)*4, (1, 2, -1, -2))


# Decimal strings encode rational numbers. Each row gives
# (cost ceiling, bound, positive slope, coefficients in ascending order).
ROWS = [
    ("5", ".9017", "135.799052", "15.781667 -3.102763"),
    ("2.5", ".8417", "51.026530", "10.162286 -3.850597 1.552989 -.323339"),
    ("5/3", ".8000", "31.168308", "7.728332 -2.856784 1.162992 -.249044"),
    ("1.25", ".7688", "22.775704", "6.479490 -2.344752 .960394 -.210256"),
    ("2.021", ".8204", "39.108522", "8.771952 -3.286422 1.334731 -.282663"),
    ("1.380", ".7796", "25.285307", "6.872832 -2.507460 1.026107 -.223231"),
    ("1.026", ".7471", "18.680241", "5.792648 -2.060892 .845562 -.187471"),
    ("1.083", ".7531", "19.695085", "5.968917 -2.134443 .875940 -.193671"),
]


def prove_positive(p):
    # Convert powers of x on [-1,1] to Bernstein coefficients in u=(x+1)/2.
    n = len(p) - 1
    power = [sum(p[i]*comb(i, j)*2**j*(-1)**(i-j) for i in range(j, n+1))
             for j in range(n+1)]
    bern = [sum(power[j]*F(comb(i, j), comb(n, j)) for j in range(i+1))
            for i in range(n+1)]

    def split(c, remaining):
        if min(c) > 0:
            return
        assert remaining > 0 and c[0] > 0 and c[-1] > 0
        # Exact de Casteljau subdivision at the midpoint.
        left, right = [c[0]], [c[-1]]
        while len(c) > 1:
            c = [(x+y)/2 for x, y in zip(c, c[1:])]
            left.append(c[0])
            right.append(c[-1])
        split(left, remaining-1)
        split(right[::-1], remaining-1)

    split(bern, 14)


def score_checks():
    results = []
    for cost, bound, slope, coeff in ROWS:
        C, m, b = map(F, (cost, bound, slope))
        assert b > 0
        t = list(map(F, coeff.split()))
        dt = [i*t[i] for i in range(1, len(t))]
        prove_positive([-v for v in dt])
        h = [F(0)]*(2*len(t)-1)
        for i, x in enumerate(t):
            for j, y in enumerate(t):
                h[i+j] += x*y
        for i, v in enumerate(dt):
            h[i] += v
        p = [b*m - 2*C, -2-b] + [F(0)]*len(h)
        for i, v in enumerate(t):
            p[i+1] += 2*v
        for i, v in enumerate(h):
            p[i] -= F(3, 8)*v
            p[i+2] += F(3, 8)*v
        prove_positive(p)
        results.append((C, m))
    assert results[:4] == [(F(5, k), BASE[k]) for k in range(1, 5)]
    print("All eight score bounds and derivative signs verified.")
    return results


def verify():
    result = score_checks()
    limits = dict(zip((2, 3, 4), result[4:7]))
    n2, n3, n4 = (row[1] for row in result[4:7])
    cq, mq = result[7]
    m1, m2 = BASE[1:3]
    assert n2 >= n3 >= n4 and m1 >= m2
    stats, costs, children = inspect(P, frozenset())
    assert stats == {
        ("near", "D", 3): 4, ("near", "T", 3): 16,
        ("diag", "D", 4): 60, ("diag", "T", 4): 80,
        ("mixed", "D", 4): 8, ("mixed", "T", 4): 48,
    }
    maxima = {4: costs["diag", 4]}
    for tag, q in children.values():
        s, cs, _ = inspect(q, edges(P))
        transverse = int(tag == "T")
        assert s == Counter({
            ("near", "D", 3): 3,
            ("near", "T", 3): 12 - 2*transverse,
            ("near", "T", 2): 2*transverse,
            ("diag", "D", 4): 43, ("diag", "D", 3): 2,
            ("diag", "T", 4): 60 - 3*transverse,
            ("diag", "T", 3): 3*transverse,
            ("mixed", "D", 4): 4,
            ("mixed", "T", 4): 24 - 6*transverse,
            ("mixed", "T", 3): 6*transverse,
        })
        for (_, k), value in cs.items():
            maxima[k] = max(maxima.get(k, 0), value)
    assert set(maxima) == set(limits)
    for k in sorted(maxima):
        assert maxima[k] <= limits[k][0]
        print("Largest local cost for", k, "free links:", maxima[k], "<=", limits[k][0])
    print("Focus, 20 neighbours, all frames and face counts verified.")
    a, b = F(".04025"), F(".04199")
    cost = (3*n3*(F(1, 3)-3*a)**2 + (10*n3+2*n2)*(F(1, 3)-b)**2
            + (43*n4+2*n3+4*m2)*a*a + (57*n4+3*n3+18*m2+6*m1)*b*b)
    assert cost <= cq
    print("Neighbour cost:", cost, "<=", cq, "giving contraction", mq)
    a, b = F(".02872"), F(".02684")
    curvature = (mq*(4*(F(1, 4)-3*a)**2+16*(F(1, 4)-b)**2)
                 + (60*n4+8*m2)*a*a + (80*n4+48*m2)*b*b)
    eta = F(".7957")
    assert curvature <= eta
    print("Marginal cost:", curvature, "<=", eta)
    return eta, mq, m1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    verify()
