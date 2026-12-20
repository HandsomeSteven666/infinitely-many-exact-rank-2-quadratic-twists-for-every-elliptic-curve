"""Finite checks for the manuscript. Run with Python 3.10 or newer.

These checks do not verify the asymptotic arguments or the number-field inputs.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd, prod


def apply(g, x):
    """Matrix g is encoded by its two columns in the basis w_0,w_1."""
    return (g[0] if x & 1 else 0) ^ (g[1] if x & 2 else 0)


def vector(bits):
    assert bits[0] ^ bits[1] ^ bits[2] == 0
    return bits[1] + 2 * bits[0]


def local_graphs():
    matrices = list(product(range(4), repeat=2))
    rot = (2, 3)
    tested = 0
    for neg, d01, d02, d12 in product(range(2), repeat=4):
        d = [[0, d01, d02], [neg ^ d01, 0, d12], [neg ^ d02, neg ^ d12, 0]]
        b = [sum(row) % 2 for row in d]
        assert b[0] ^ b[1] ^ b[2] == neg
        kappa = vector([neg ^ bit for bit in b])
        previous = None
        for unit in (0, 1):
            images = [
                vector([b[i] if i == j else unit ^ d[i][j] for j in range(3)])
                for i in range(3)
            ]
            A = tuple(images[:2])
            assert images[2] == apply(A, 3)
            if unit:
                assert all(apply(A, x) ^ apply(previous, x) == x for x in range(4))
            previous = A
            if kappa:
                answers = [apply(A, apply(rot, x)) ^ apply(rot, apply(A, x))
                           for x in range(4)]
                assert sorted(answers) == list(range(4))
                assert answers.index(kappa) != 0
                if unit:
                    assert answers == old_answers
                old_answers = answers
            if neg:
                ys = [y for y in (1, 2, 3) if apply(A, y) not in (0, y)]
                assert ys
                for y in ys:
                    assert {apply(g, apply(A, y)) ^ apply(A, apply(g, y))
                            for g in matrices} == set(range(4))
            tested += 1
    print("Local graph configurations checked", tested)


def constants():
    # exp(t) <= 1/(1-t) for 0 <= t < 1.
    mass = F(4) / prod(1 + F(1, 2**j) for j in range(15))
    lower = mass * (1 - F(1, 2**14))
    assert lower > F(838, 1000)
    excess = 1 / (1 - F(4, 10000)) - 1
    ratio = 1 / (1 - F(2, 10000))
    assert excess < F(401, 10**6) and ratio < F(1000201, 10**6)
    ceiling = 6 * F(1000201, 10**6) * F(162401, 10**6) / F(99, 100)
    assert ceiling < F(985, 1000)
    for p in (11, 17, 23, 101, 10007, 10009):
        for rho in (0, 1, 3):
            s0 = F(p - rho, p - 1)
            s = F(p + 1 - rho, p)
            assert s0 / s == 1 + F(1 - rho, (p - 1) * (p + 1 - rho))
            assert s0 / s <= 1 + F(2, p*p)
    print("Conditional mass at one exceeds", float(lower))
    print("Upper bound for discarded fraction", ceiling, float(ceiling))


def transitions():
    for r in range(9):
        count = [0, 0, 0]
        for cols in product(range(4), repeat=r):
            t = len(set(cols) - {0})
            count[min(t, 2)] += 1
        x = F(1, 2**r)
        assert [F(n, 4**r) for n in count] == [
            x*x, 3*x*(1-x), (1-x)*(1-2*x)]
        assert F(count[0], 2 * 4**r) == x * (x / 2)
        assert F(count[2], 4**r) == (1 - x) * (1 - 2*x)
    print("Two-step transitions checked through dimension 8")


def phases():
    for d, L, a, z, root, w0 in product(
            (5, 7, 11), (8, 24), (-2, 0, 3), (1, 3, 5), (0, 2, 3), (1, 5)):
        if gcd(d, L*z) != 1:
            continue
        cache = {}
        for n in range(3, 255, 2):
            if gcd(n, L*d) != 1:
                continue
            u = n*z
            w = w0 + L * (((root-a)*u-w0) * pow(L, -1, d) % d)
            phase = w * pow(n, -1, L*d) % (L*d)
            assert phase % d == (root-a)*z % d
            assert phase % L == w0 * pow(n, -1, L) % L
            assert cache.setdefault(n % L, phase) == phase
    print("Poisson phase cancellation checked on a finite grid")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are active.")
    constants()
    transitions()
    local_graphs()
    phases()
