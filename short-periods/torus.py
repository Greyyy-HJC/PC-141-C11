"""Modular verification of the upper endpoint. See torus.md."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

V2 = run_path(str(Path(__file__).resolve().parent / "v2" / "upper_next.py"))
U = V2["U"]
M = U["BASE"]
A = V2["A"]
score = V2["score"]
key = U["key"]
edges = U["edges"]
P = U["P"]
DIRECTIONS = U["DIRECTIONS"]


class Lattice:
    def __init__(self, length):
        self.length = length
        self.step = lru_cache(None)(self.step)
        self.faces = lru_cache(None)(self.faces)
        self.star = lru_cache(None)(self.star)
        self.aux = lru_cache(None)(self.aux)

    def step(self, x, d):
        y = tuple(v + (i == abs(d)) * (1 if d > 0 else -1)
                  for i, v in enumerate(x, 1))
        if self.length:
            return tuple(v % self.length for v in y)
        assert all(abs(v) <= 7 for v in y)
        return y

    def direction(self, e):
        d, = (i for i in DIRECTIONS if self.step(e[0], i) == e[1])
        return d

    def turns(self, e):
        x, y = e
        d = self.direction(e)
        for z in DIRECTIONS:
            if abs(z) == abs(d):
                continue
            a, b = self.step(x, z), self.step(y, z)
            circ = ((x, a), (a, b), (b, y), (y, x))
            assert len({x, y, a, b}) == 4
            yield z, circ

    def faces(self, e):
        faces = frozenset(edges(p) for _, p in self.turns(e))
        assert len(faces) == 6
        assert all(f & g == {e} for f in faces for g in faces if f != g)
        return faces

    def star(self, e):
        return frozenset().union(*self.faces(e))

    def layers(self, path, pins):
        focus = edges(path)
        plane = {abs(self.direction(e)) for e in path}
        assert len(plane) == 2 and len(focus) == 4
        assert all(focus in self.faces(e) for e in focus)
        direct = focus - pins
        detours = {}
        motion = set(direct)
        for side in path:
            if key(side) not in direct:
                continue
            for z, child in self.turns(side):
                h = edges(child)
                if h == focus:
                    continue
                assert h not in detours
                kind = "D" if abs(z) in plane else "T"
                if kind == "D":
                    which = (0, 1, 2)
                else:
                    which = (1,)
                chosen = edges(child[i] for i in which)
                if pins & chosen:
                    chosen = frozenset()
                assert not motion & chosen
                motion.update(chosen)
                detours[h] = kind, child, chosen
        assert len(detours) == len(direct)*5
        assert motion & focus == direct
        assert not (pins & motion)
        for h, (_, child, chosen) in detours.items():
            assert h & motion == chosen | {key(child[-1])}
        touched = set().union(*(self.faces(e) for e in motion))
        assert set(detours) | {focus} <= touched
        outer = touched - detours.keys() - {focus}
        assert not any(h & focus for h in outer)
        return detours, outer

    def aux(self, f, pins):
        path = V2["path_of"](f)
        k = len(f - pins)
        known = f | pins
        assert k in (2, 3, 4)
        detours, outer = self.layers(path, pins)
        params = {2: ".054 .064 .064", 3: ".038 .045 .044", 4: ".027 .033 .029"}
        x, y, z = map(F, params[k].split())
        weights, frames = {}, {}
        total = F()
        for h, (kind, child, chosen) in detours.items():
            w = (x, y, x) if kind == "D" else (0, z, 0)
            coeff = F(1, k)
            for j, e in enumerate(child[:3]):
                if key(e) in chosen:
                    coeff -= w[j]
                    weights[key(e)] = w[j]
                    frames[key(e)] = edges(child[:j])
            total += M[len(h-known)] * coeff**2
        earlier = set()
        for e in weights:
            assert frames[e] & weights.keys() <= earlier
            earlier.add(e)
        for h in outer:
            m = len(h - known)
            hits = h & weights.keys()
            assert all(not frames[e] & h for e in hits)
            assert m >= len(hits)
            total += sum(weights[e]**2 * M[m] for e in hits)
            total += sum(weights[e]*weights[g]*M[2 if m == 4 else 1]
                         for e, g in product(hits, repeat=2) if e != g)
        return score(total)

    def pair(self, f, known, a, b):
        group, x, v = a
        group2, y, w = b
        assert group == group2
        frames = {v, w} - {None}
        assert not f & frames
        free = f - known
        k = len(free)
        assert k in (3, 4)
        if x == y:
            return "N", self.aux(f, known | frames)
        assert group != "C" and v != w and v and w
        answer = M[2 if k == 4 else 1]
        category = "arc"
        if key((x, y)) not in f:
            if not (known & frames):
                assert w not in self.star(v)
                for e, g in ((v, w), (w, v)):
                    # Isolate e. The other connector remains in the exterior.
                    pins = known | self.star(e) | f
                    assert g not in pins
                    q = 2*sum(M[len(h - pins)] for h in self.faces(g))
                    t = F(1 + isqrt((q*10**14)//(q+6)), 10**7)
                    assert t*t*(q+6) >= q
                    answer = min(answer, A*t)
                    category = "opposite"
        else:
            for z, e in ((x, v), (y, w)):
                if e in known:
                    continue
                arc = frozenset(g for g in f if z not in g)
                assert len(arc) == 2
                # Keep the arc plus the unpinned exterior available to aux().
                pins = known | self.star(e) | (f - arc) | frames
                if not pins & arc:
                    rho = self.aux(f, pins)
                    answer = min(answer, A*rho)
                    category = "adjacent"
        return category, answer

    def inspect(self, path, pins):
        known = edges(path) | pins
        detours, outer = self.layers(path, pins)
        atoms = {}
        table, v = Counter(), Counter()
        for h, (kind, child, chosen) in detours.items():
            l, m, r = child[:3]
            if key(l) in chosen:
                atoms[key(l)] = (("C", l[0], None),)
                atoms[key(r)] = (("C", r[1], None),)
            if key(m) in chosen:
                atoms[key(m)] = ((kind, m[0], key(l)), (kind, m[1], key(r)))
            assert chosen
            if pins:
                count = len(h - known)
                assert count in (2, 3)
                v[kind+"near"] += self.aux(h, known)
        for entries in atoms.values():
            for _, _, connector in entries:
                if connector in atoms:
                    assert len(atoms[connector]) == 1
        for f in outer:
            hits = [(a, F(1, len(atoms[e]))) for e in f if e in atoms
                    for a in atoms[e]]
            for (a, ha), (b, hb) in product(hits, repeat=2):
                name, factor = self.pair(f, known, a, b)
                table[a[0], name] += ha*hb
                v[a[0]] += ha*hb*factor
        return table, v, detours


# A signed permutation fixing the centre and plane of P acts transitively on
# each of the two kinds of attachments. Check the orbits in the actual torus.
def orbit(g, circuit):
    images = set()

    def transform(x):
        y = [x[j] for j in order]
        out = tuple(y[i] if signs[i] == 1 else int(i < 2) - y[i]
                    for i in range(4))
        return tuple(v % g.length for v in out) if g.length else out

    for plane, normal in product(((0, 1), (1, 0)), ((2, 3), (3, 2))):
        order = plane + normal
        for signs in product((1, -1), repeat=4):
            def image(path):
                return edges((transform(x), transform(y)) for x, y in path)
            assert image(P) == edges(P)
            images.add(image(circuit))
    return images


def one_side(length):
    g = Lattice(length)
    short = length == 4
    limits = ({"D": F(".74793"), "T": F(".74883")} if short else
              {"D": F(".74760"), "T": F(".74852")})
    params = ({"D": ".03907 .04158 .04600", "T": ".03890 .04192 .04507",
               "P": ".02797 .03018 .03049"} if short else
              {"D": ".03837 .04649 .04601", "T": ".03830 .04641 .04506",
               "P": ".02735 .03501 .03048"})
    table, v, detours = g.inspect(P, frozenset())
    assert table == Counter({
        ("C", "N"): 48, ("D", "N"): 10, ("D", "adjacent"): 10+2*short,
        ("D", "opposite"): 2*short, ("T", "N"): 48, ("T", "adjacent"): 64,
        ("T", "opposite"): 16})
    result = []
    for tag, n in (("D", 4), ("T", 16)):
        family = {h: q for h, (kind, q, _) in detours.items() if tag == kind}
        rep = next(iter(family.values()))
        assert len(family) == n and orbit(g, rep) == set(family)
        counts, w, _ = g.inspect(rep, edges(P))
        extra = int(tag == "T")
        assert counts == Counter({
            ("C", "N"): 34, ("D", "N"): F(15, 2),
            ("D", "adjacent"): F(15+short*(1+extra), 2),
            ("D", "opposite"): short, ("D", "arc"): F(short*(1-extra), 2),
            ("T", "N"): 34, ("T", "adjacent"): 42-F(9*extra, 2),
            ("T", "opposite"): 8-2*extra, ("T", "arc"): F(13*extra, 2)})
        cost = V2["cost"](w, F(1, 3), params[tag])
        result.append(cost)
        assert score(cost) <= limits[tag]
        v[tag+"near"] = n*limits[tag]
    marginal = V2["cost"](v, F(1, 4), params["P"])
    result.append(marginal)
    assert marginal <= F(".78014" if short else ".77710")
    print(length or ">=16", *(str(-(-x*10**9//1)) for x in result))
    return limits


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    U["score_checks"]()
    assert A > 0 and A*A*(12*M[1]+6) >= 12*M[1]
    print("L, D cost, T cost, marginal cost (ceilings in units of 10^-9)")
    for length in [*range(4, 16), None]:
        one_side(length)
    check = V2["Q"]["certify"]
    for eta, target in ((".78014", ".6770"), (".7771", ".6765")):
        lo, hi = check(F(eta), F(target))
        assert lo <= hi < 0
        print(eta, target, "signed integral times 10^24 in",
              (lo*10**24//1, -(-hi*10**24//1)))
        control = F(target) - F(".0001")
        lo, hi = check(F(eta), control)
        assert 0 < lo <= hi
        print("Control at", control, "has positive sign as expected.")
    return F(".6770"), F(".6765")


if __name__ == "__main__":
    verify()
