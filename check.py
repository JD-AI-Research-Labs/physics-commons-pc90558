"""Finite commutator checks for proof.md. Python standard library only."""

from itertools import product
from random import Random


def require(condition):
    if not condition:
        raise ArithmeticError("identity failed")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def check_symbols():
    # Test on exp(i k.x) with multiplier exp(i g.x).
    # All symbols are doubled or quadrupled to stay integral.
    modes = list(product(range(-1, 2), repeat=3))
    count = 0
    for k, g in product(modes, repeat=2):
        ell = add(k, g)
        gap = dot(ell, ell) - dot(k, k)
        q = -2 * dot(g, k) - dot(g, g)
        require(gap == -q)
        stress = -4 * dot(ell, g)*dot(k, g) - dot(g, g)**2
        require(gap * q == stress)
        for v in modes:
            q_shifted = -2 * dot(g, add(k, v)) - dot(g, g)
            require(q - q_shifted == 2*dot(g, v))
            count += 1
    print(count, "Fourier-mode triples passed")


def check_energy():
    # Integer real and imaginary parts and a common factor four for s'.
    # The small integers below are exactly representable in binary64.
    rng = Random(90558)

    def number():
        return complex(rng.randrange(-3, 4), rng.randrange(-3, 4))

    def inner(x, y):
        return dot([a.conjugate() for a in x], y)

    for _ in range(100):
        a = [[number() for _ in range(4)] for _ in range(4)]
        h = [[a[i][j] + a[j][i].conjugate() for j in range(4)] for i in range(4)]
        w = [rng.randrange(-3, 4) for _ in range(4)]
        d, s = [[number() for _ in range(4)] for _ in range(2)]

        def ham(x):
            return [dot(row, x) for row in h]

        def potential(x):
            return [u*v for u, v in zip(w, x)]

        dd = [-1j*z for z in add(ham(d), potential(s))]
        ds4 = [-1j*(4*u + v) for u, v in zip(ham(s), potential(d))]
        constraint4 = (4*inner(dd, potential(s)) + inner(d, potential(ds4))).real
        derivative = 2*inner(dd, ham(d)).real
        moved = 2*inner(d, potential(ham(s))).imag
        require(2*(derivative - moved) == -constraint4)
    print("100 symmetrized energy identities passed")


if __name__ == "__main__":
    check_symbols()
    check_energy()
