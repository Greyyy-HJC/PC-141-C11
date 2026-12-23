"""Compute the corner Gram matrices directly on matrix units over Q."""

from fractions import Fraction as F
from itertools import product


PAIRS = tuple(product(range(3), repeat=2))


def projector(rank, a, b, c, d):
    # Rows (a,b), columns (c,d) in the tensor-product basis.
    ident = int(a == c and b == d)
    if rank in (1, 8):
        scalar = F(int(a == b and c == d), 3)
        return scalar if rank == 1 else ident - scalar
    swap = int(a == d and b == c)
    return F(ident + (1 if rank == 6 else -1)*swap, 2)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    for family in ((1, 8), (3, 6)):
        for p, q in product(family, repeat=2):
            # Gram entry of X -> P_p (X tensor I) P_q for E_ij, E_kl.
            # Contract both projectors before any dimension simplification.
            for (i, j), (k, l) in product(PAIRS, repeat=2):
                actual = sum(projector(p, i, a, k, b)*projector(q, l, b, j, a)
                             for a, b in PAIRS)
                scalar = F(p if p == q else 0, 3)
                octet = F(p*q - (p if p == q else 0), 24)
                expected = (scalar*projector(1, i, j, k, l)
                            + octet*projector(8, i, j, k, l))
                assert actual == expected
            # Each edge contributes 3/dim in squared norm. Share it equally
            # between its two corners, then square to stay rational.
            assert scalar**2 * F(9, p*q) == int(p == q)
            assert octet**2 * F(9, p*q) == F((p-1)**2 if p == q else p*q, 64)
    print("Checked all 648 entries of the eight corner Gram matrices.")


if __name__ == "__main__":
    verify()
