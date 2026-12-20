"""Verify signed affine decompositions of the two-wire target over Q(t)."""
from itertools import combinations
import numpy as np
import sympy as sp

t = sp.Symbol("t")
# (binary row masks of L, input shift c, sign mask w)
D3 = [([1, 2, 4], 0, 0), ([3, 5, 7], 0, 1), ([1, 2, 4], 6, 0)]
D5 = [([1, 2, 4, 8, 16], 0, 7), ([7, 23, 27, 29, 30], 0, 0),
      ([7, 23, 27, 29, 30], 16, 0), ([7, 11, 13, 14, 16], 16, 7),
      ([8, 16, 25, 26, 28], 0, 7)]


def lin(rows, x):
    return sum(((x & r).bit_count() % 2) << i for i, r in enumerate(rows))


def sign(x, w):
    return (-1)**((x & w).bit_count() % 2)


def atom(desc, v):
    rows, c, w = desc
    return sign(v, w) * t**lin(rows, v ^ c).bit_count()


def verify(descs, weights, rhs):
    n = len(descs[0][0])
    labels = range(1 << n)
    for rows, c, w in descs:
        assert sorted(lin(rows, x) for x in labels) == list(labels)
    assert len(weights) == len(descs)
    for v in labels:
        assert sp.expand(sum(a * atom(d, v) for a, d in zip(weights, descs)) - rhs) == 0
    # Check the full local relabelling at t=1/2, pulling x,y back to input labels.
    for x in labels:
        for y in labels:
            value = 0
            for a, (rows, c, w) in zip(weights, descs):
                u = lin(rows, x ^ c)
                v = lin(rows, y)
                value += a * sign(x, w) * sign(y, w) * sp.Rational(1, 2)**((u ^ v).bit_count())
            assert sp.sympify(value-rhs).subs(t, sp.Rational(1, 2)) == 0
    print(n, "copies: exact polynomial identity, normalized weights at t=1/2:",
          [(a/rhs).subs(t, sp.Rational(1, 2)) for a in weights])


def check_lift(descs, weights, i, j):
    # f(v)+t*f(v+c) becomes two (n+1)-bit atoms by exchanging on selector 1.
    rows, a, w = descs[i]
    rows2, b, w2 = descs[j]
    assert rows == rows2 and w == w2 and weights[j] == t*weights[i]
    N = 1 << len(rows)
    lifted = [r | (N if sign(a ^ b, r) == -1 else 0) for r in rows] + [N]
    assert len({lin(lifted, x) for x in range(2*N)}) == 2*N
    for x in range(2*N):
        original = atom(descs[i], x % N) + t*atom(descs[j], x % N)
        extended = atom((lifted, a, w), x) + atom((lifted, a ^ N, w), x)
        assert sp.expand(original - extended) == 0
    print(len(rows), "to", len(rows)+1, "lift verified", lifted)


def dictionary(n):
    d = 1 << n
    x = np.arange(d, dtype=np.int64)
    bit = np.array([i.bit_count() % 2 for i in x])[x[:, None] & x]
    bases = []
    for rows in combinations(range(1, d), n):
        image = bit[list(rows)].T @ (1 << np.arange(n))
        if len(set(image)) == d:
            bases.append(image)
    weights = np.array([1 << (n-int(i).bit_count()) for i in x])
    unsigned = weights[np.array(bases)[:, None, :] ^ x[None, :, None]]
    return (unsigned.reshape(-1, 1, d)*(1-2*bit)[None, :, :]).reshape(-1, d)


def exclude_short(n):
    # Quotient by span(1,f). All entries are integral. No numerical ranks.
    A = dictionary(n)
    print(n, "copies: dictionary size", len(A))
    for k in range(n+1):
        f = A[(1 << k)-1]
        assert f[0] != f[1]
        C = (f[1]-f[0])*A - A[:, :1]*(f[1]-f) - A[:, 1:2]*(f-f[0])
        assert np.all(C[:, :2] == 0)
        g = np.gcd.reduce(C, axis=1)
        b = A[:, 0]*f[1]-A[:, 1]*f[0]
        assert not np.any((g == 0) & (b != 0)), "two terms suffice"
        if n < 4:
            continue
        # Normalize nonzero residuals to primitive oriented integer vectors.
        g[g == 0] = 1
        C //= g[:, None]
        flip = C[np.arange(len(C)), (C != 0).argmax(axis=1)] < 0
        C[flip] *= -1
        g[flip] *= -1
        seen = {}
        for i, row in enumerate(C):
            key = row.tobytes()
            j = seen.setdefault(key, i)
            assert b[i]*g[j] == b[j]*g[i], "three terms suffice"
    print("No decomposition with <=", 3 if n == 4 else 2, "signed affine terms.")


if __name__ == "__main__":
    verify([([1, 2], 0, 0), ([1, 2], 3, 0), ([1, 2], 0, 3)],
           [1+t**2, 2*t, -(t-1)**2], 2*t*(1+t**2))
    a3 = [1, t-1, t]
    a5 = [t-1, t, 1, t-1, 1-t]
    verify(D3, a3, t*(1+t**2))
    verify(D5, a5, t**2*(1+t**2))
    check_lift(D3, a3, 0, 2)
    check_lift(D5, a5, 2, 1)
    for n in [2, 3, 4]:
        exclude_short(n)
    U = [1, 2, 3, 3, 4, 5]
    for n in range(6, 101):
        U.append(min([2*U[n-4]+U[n-3], 2*U[n-6]+3*U[n-5]] +
                     [U[n-i]*U[i] for i in range(1, n)]))
    print("upper bounds n=0..20", U[:21])
    print("upper bound n=100", U[100])
    p = lambda r: r**4-r-2
    assert p(sp.Rational(13532099, 10**7)) < 0 < p(sp.Rational(13532100, 10**7))
    print("recurrence exponent base in (1.3532099,1.3532100)")
    # q=2^(sqrt(2)-1) < 2^(29/70) < 4/3.
    assert 99**2 > 2*70**2 and 2**29*3**70 < 4**70
    print("copywise four-letter exponent strictly exceeds the price threshold")
