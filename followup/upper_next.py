"""Two-ended transported variations and exact arithmetic for upper_next.md."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parent / "baseline"
U = run_path(str(BASE / "upper.py"))
Q = run_path(str(BASE / "integral.py"))
edges, key, incident = U["edges"], U["key"], U["incident"]
P = U["P"]
M1, M2 = U["BASE"][1:3]
A = F(".8021")
LIMIT = {2: F("1.641"), 3: F("1.181"), 4: F(".884")}


def add_action(path, pinned):
    # An atom records its weight family, vertex and optional connector.
    # C = terminal links of coplanar detours. D and T = middle links.
    tags, _, children, outer = U["selected"](path, pinned)
    atoms = {}
    for group, child in children.values():
        l, m, r = child[:3]
        if group == "D":
            atoms[key(l)] = (("C", l[0], None),)
            atoms[key(r)] = (("C", r[1], None),)
        atoms[key(m)] = ((group, m[0], key(l)), (group, m[1], key(r)))
    assert set(atoms) == {e for e in tags if tags[e] != "F"}
    # Only C actions and stationary links are used as extra frame edges.
    for pair in atoms.values():
        for _, _, connector in pair:
            if connector in atoms:
                assert len(atoms[connector]) == 1
    return atoms, children, outer


@lru_cache(None)
def independent(e, g):
    return not (incident(e) & incident(g))


def contraction(f, known, a, b, maxima):
    group, x, v = a
    group2, y, w = b
    assert group == group2
    frames = {v, w} - {None}
    assert not f & frames
    free = f - known
    k = len(free)
    assert k in (3, 4)
    if x == y:
        cost = extension(f, known | frames)
        maxima[k] = max(maxima[k], cost)
        assert cost <= LIMIT[k]
        return "N"+str(k), score(cost)
    assert group != "C" and v != w and v and w
    if key((x, y)) not in f:
        if not (known & frames):
            assert independent(v, w)
            return "AA", A*A
    else:
        for z, e in ((x, v), (y, w)):
            if e in known:
                continue
            keep = [g for g in f if z not in g]
            assert len(keep) == 2 and all(independent(e, g) for g in keep)
            j = len(free.intersection(keep))
            assert j >= 1
            if j == 2:
                return "AM2", A*M2
    return ("M2", M2) if k == 4 else ("M1", M1)


def inspect(path, pinned):
    known = edges(path) | pinned
    atoms, children, outer = add_action(path, pinned)
    table, maxima, values = Counter(), defaultdict(int), Counter()
    for f in outer:
        assert not (f & edges(path))
        hits = [(a, F(1, len(atoms[e]))) for e in f if e in atoms
                for a in atoms[e]]
        for (a, ha), (b, hb) in product(hits, repeat=2):
            name, factor = contraction(f, known, a, b, maxima)
            table[a[0], name] += ha*hb
            values[a[0]] += ha*hb*factor
    for f, (group, _) in children.items():
        k = len(f - known)
        cost = extension(f, known)
        maxima[k] = max(maxima[k], cost)
        assert cost <= LIMIT[k]
        table[group+"near", k] += 1
        values[group+"near"] += score(cost)
    return table, maxima, values, children


LINES = [(F(c), F(m), F(b)) for c, m, b, _ in U["ROWS"]]


def score(cost):
    return min(m + 2*(cost-c)/b for c, m, b in LINES)


def path_of(f):
    # One circuit suffices. The auxiliary cost is invariant under base change.
    e = min(f)
    p = [e]
    used = {e}
    while len(p) < 4:
        x = p[-1][1]
        g = next(g for g in f if g not in used and x in g)
        p.append((x, g[0] if g[1] == x else g[1]))
        used.add(g)
    assert edges(p) == f and p[-1][1] == p[0][0]
    return tuple(p)


@lru_cache(None)
def extension(f, pins):
    path = path_of(f)
    k = len(f - pins)
    known = f | pins
    M = U["BASE"]
    _, frames, near, outer = U["selected"](path, f & pins)
    # Discard a whole detour if a moving edge would have been pinned.
    params = {2: ".054 .064 .064", 3: ".038 .045 .044", 4: ".027 .033 .029"}
    x, y, z = map(F, params[k].split())
    weights = {}
    r = F(1, k)
    total = F()
    for h, (tag, child) in near.items():
        det = child[:3]
        selected = edges(det) if tag == "D" else edges(det[1:2])
        if pins & selected:
            coeff = r
        elif tag == "D":
            coeff = r - 2*x - y
            for e, t in zip(det, (x, y, x)):
                weights[key(e)] = t
        else:
            coeff = r - z
            weights[key(det[1])] = z
        total += M[len(h - known)] * coeff**2
    assert not weights.keys() & pins
    for h in outer:
        m = len(h - known)
        hits = h & weights.keys()
        assert all(not frames[e] & h for e in hits) and not (h & f)
        assert m >= len(hits)
        total += sum(weights[e]**2 * M[m] for e in hits)
        arc_bound = M[2 if m == 4 else 1]
        total += sum(weights[e]*weights[g]*arc_bound
                     for e, g in product(hits, repeat=2) if e != g)
    return total


def cost(v, r, weights):
    c, d, t = map(F, weights.split())
    return (v["Dnear"]*(r-2*c-d)**2 + v["Tnear"]*(r-t)**2
            + v["C"]*c*c + v["D"]*d*d + v["T"]*t*t)


def show_up(value, scale=10**9):
    return F(-(-value*scale//1), scale)


def verify():
    if not __debug__:
        raise RuntimeError("Use Python without optimization.")
    U["score_checks"]()
    assert A > 0 and A*A*(12*M1+6) >= 12*M1
    counts, maxima, values, children = inspect(P, frozenset())
    assert counts == {("C", "N4"): 48, ("D", "N4"): 10, ("D", "AM2"): 10,
                      ("T", "N4"): 48, ("T", "AM2"): 64, ("T", "AA"): 16,
                      ("Dnear", 3): 4, ("Tnear", 3): 16}
    limits = {"D": F(".74799"), "T": F(".74886")}
    chosen = {"D": ".03850 .04550 .04500", "T": ".03843 .04541 .04420"}
    checked = Counter()
    max_cost = Counter()
    for kind, q in children.values():
        table, local, v, _ = inspect(q, edges(P))
        for k, x in local.items():
            maxima[k] = max(maxima[k], x)
        fixed = {("C", "N3"): 2, ("C", "N4"): 32, ("D", "N4"): F(15, 2),
                 ("D", "AM2"): F(15, 2), ("Dnear", 3): 3}
        if kind == "D":
            fixed.update({("T", "AA"): 8, ("T", "AM2"): 42, ("T", "N4"): 34,
                          ("Tnear", 3): 12})
        else:
            fixed.update({("T", "AA"): 6, ("T", "AM2"): F(75, 2),
                          ("T", "M1"): F(13, 2), ("T", "N3"): F(5, 2),
                          ("T", "N4"): F(63, 2), ("Tnear", 2): 2, ("Tnear", 3): 10})
        assert table == fixed
        c = cost(v, F(1, 3), chosen[kind])
        assert score(c) <= limits[kind]
        checked[kind] += 1
        max_cost[kind] = max(c, max_cost[kind])
    assert checked == {"D": 4, "T": 16}
    assert maxima == {2: F(2050812197, 1250000000), 3: F(2655992609, 2250000000),
                      4: F(2208746057, 2500000000)}
    for k in sorted(maxima):
        print("Largest auxiliary cost for", k, "free links =", maxima[k])
    reported = {"D": F("1.034237574"), "T": F("1.042382355")}
    for kind in ("D", "T"):
        assert max_cost[kind] <= reported[kind] and score(reported[kind]) <= limits[kind]
        print(kind, "cost <=", show_up(max_cost[kind]), "contraction <=", limits[kind])
        values[kind+"near"] = checked[kind] * limits[kind]

    marginal = cost(values, F(1, 4), ".02745 .03427 .02980")
    eta = F(".7799")
    assert marginal <= F(".779877541") < eta
    print("Marginal cost <=", show_up(marginal), "<", eta)
    target = F(".6770")
    lo, hi = Q["certify"](eta, target)
    assert lo <= hi < 0
    enclosure = (lo*10**24//1, -(-hi*10**24//1))
    assert enclosure == (-7687830539907405, -7687828171431616)
    print("Signed integral times 10^24 in", enclosure)
    lo, hi = Q["certify"](eta, target - F(".0001"))
    assert 0 < lo <= hi
    print("At 0.6769 the integral is positive as expected.")
    print("Upper certificate passed at 0.6770.")
    return target


if __name__ == "__main__":
    verify()
