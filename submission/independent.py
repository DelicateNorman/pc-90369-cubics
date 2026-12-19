"""Exact spot checks at signed rational parameters and full rational-root tests.
Uses Taylor matching by a linear system, without symbolic algebra packages.
"""

from fractions import Fraction as Q
from math import isqrt

# Descending powers of v after stripping harmless factors from the discriminant
polys = {
    (-1, 4): [27, 0, -38, 0, 3, 0, -24],
    (-1, 5): [5, 0, 255, 0, 33525, 0, -165785, 0, -113913, 0, -101451, 0, 1791, 0, -27],
    (1, 4): [24, 0, 3, 0, 38, 0, 27],
    (1, 5): [27, 0, 1791, 0, 101451, 0, -113913, 0, 165785, 0, 33525, 0, -255, 0, 5],
    (-1, 3): [
        7,
        -20,
        44,
        -112,
        100,
        -536,
        1380,
        3072,
        -7662,
        -784,
        3380,
        9040,
        5140,
        4280,
        5948,
        3360,
        879,
        132,
    ],
}


def horner(poly, t):
    value = 0
    for a in poly:
        value = value * t + a
    return value


def divisors(m):
    m = abs(m)
    return {v for i in range(1, isqrt(m) + 1) if m % i == 0 for v in [i, m // i]}


def solve(rows):
    for j in range(len(rows)):
        pivot = next(i for i in range(j, len(rows)) if rows[i][j])
        rows[pivot], rows[j] = rows[j], rows[pivot]
        rows[j] = [Q(v, rows[j][j]) for v in rows[j]]
        for i in range(len(rows)):
            if i != j:
                rows[i] = [x - rows[i][j] * y for x, y in zip(rows[i], rows[j])]
    return [r[-1] for r in rows]


def test(e, m, v):
    p = 2 * v / (1 - e * v * v)
    r = (1 + e * v * v) / (1 - e * v * v)
    # w^2 = 2*r - e - x^2. Explicit derivatives in powers of (x-p).
    h = [r, e * p / r, e / (2 * r**3), -p / (2 * r**5), (4 * e * p * p - 1) / (8 * r**7)]
    assert all(
        sum(h[i] * h[j - i] for i in range(j + 1))
        == {0: r * r, 1: 2 * e * p, 2: e}.get(j, 0)
        for j in range(5)
    )
    if m == 3:
        # Solve for c,d,f in (x+c)r-x^2+dx+f.
        c, d, f = solve(
            [
                [r, p, 1, p * p - p * r],
                [h[1], 1, 0, 2 * p - r - p * h[1]],
                [h[2], 0, 0, -h[1] - p * h[2] + 1],
            ]
        )
        a, b, c0, d0 = -1, 2 - c, 1 - 2 * d, c - 2 * f
        factor = -16 * (v - 1) ** 3 * (v + 1) ** 2 / (v * v + 1) ** 11
    else:
        # (1+k(x-p)) w^2 = N(x); solve for k and N's Taylor coefficients.
        w = [2 * h[i] - [e + p * p, 2 * p, 1, 0, 0][i] for i in range(5)]
        # In circular case, cubic coefficient of N must be -k.
        rows = [
            [-(w[j - 1] if j else 0) + (-1 if j == 3 and m == 4 else 0)]
            + [int(i == j) for i in range(m - 1)]
            + [w[j]]
            for j in range(m)
        ]
        k, d0, c0, b, *rest = solve(rows)
        a = rest[0] if rest else -k
        if e == -1:
            factor = -((v * v + 1) ** 4) / (v * v - 1) ** 8
        else:
            factor = -((v * v - 1) ** 4) / (v * v + 1) ** 8
        factor *= (
            (4 if e == -1 else 4 * v * v)
            if m == 4
            else 1 / (512 * v ** (4 if e == -1 else 2))
        )
    disc = (
        b * b * c0 * c0
        - 4 * a * c0**3
        - 4 * b**3 * d0
        - 27 * a * a * d0 * d0
        + 18 * a * b * c0 * d0
    )
    assert disc == factor * horner(polys[e, m], v) and disc != 0
    return disc


if __name__ == "__main__":
    points = [Q(i, 17) for i in range(-28, 29) if i not in (-17, 0, 17)]
    for (e, m), poly in polys.items():
        rats = {
            Q(i * s, j)
            for i in divisors(poly[-1])
            for j in divisors(poly[0])
            for s in [-1, 1]
        }
        assert not any(horner(poly, v) == 0 for v in rats)
        for v in points:
            test(e, m, v)
        print(e, m, "roots excluded", len(rats), "disc samples", len(points))
    print("PASS")
