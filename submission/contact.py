"""Build the five discriminants by jets; rule out rational parameters by reduction."""

import sympy as s
from math import prod

v, x = s.symbols("v x")


def check(tag, num, leading_expected=None):
    D = s.factor(s.discriminant(s.Poly(num, x).as_expr(), x))
    print(tag, "disc:", D)
    g = s.Poly(s.fraction(D)[0], v, domain=s.QQ)
    assert not g.is_zero
    if tag == "centered":
        assert g.eval(0) != 0
    for bad in (v - 1, v + 1, v**2 + 1) + (() if tag == "centered" else (v,)):
        h = s.Poly(bad, v, domain=s.QQ)
        while g.rem(h).is_zero:
            g = g.exquo(h)
    g = g.clear_denoms(convert=True)[1].primitive()[1]
    if g.LC() < 0:
        g = -g
    assert g.degree() == leading_expected
    for prime in s.primerange(2, 150):
        # leading coefficient tests the point at infinity
        if int(g.LC()) % prime and all(int(g.eval(i)) % prime for i in range(prime)):
            print(
                "deg",
                g.degree(),
                "prime",
                prime,
                "product",
                int(g.LC()) * prod(int(g.eval(i)) for i in range(prime)) % prime,
            )
            return
    raise ArithmeticError("no witness")


def build(e):
    rat = s.cancel
    p = 2 * v / (1 - e * v**2)
    r = (1 + e * v**2) / (1 - e * v**2)
    # Coefficients of sqrt(1 + e*x^2) in powers of x-p
    jet = [r]
    for j in range(1, 5):
        target = {1: 2 * e * p, 2: e}.get(j, 0)
        jet.append(
            rat((target - sum(jet[i] * jet[j - i] for i in range(1, j))) / (2 * r))
        )
    assert rat(jet[2] - e / (2 * r**3)) == 0
    for m, expected in [(4, 6), (5, 14)]:
        k = rat(-jet[m - 1] / jet[m - 2])
        L = 1 + k * (x - p)
        poly = r + sum(
            rat(jet[i] + k * jet[i - 1]) * (x - p) ** i for i in range(1, m - 1)
        )
        n = rat(2 * poly - e * (1 + e * x * x) * L)
        check((e, m), n, expected)
    if e == -1:
        c = rat((1 - jet[1]) / jet[2] - p)
        d = rat(2 * p - r - (p + c) * jet[1])
        f = rat(p * p - d * p - (p + c) * r)
        y = s.Symbol("y")
        near = (
            (p + y + c) * sum(jet[i] * y**i for i in range(3))
            - (p + y) ** 2
            + d * (p + y)
            + f
        )
        assert all(rat(near.expand().coeff(y, i)) == 0 for i in range(3))
        check("centered", rat((1 - x * x) * (x + c) + 2 * (x * x - d * x - f)), 17)


def exceptions(max_d, budget):
    return [
        (d, m)
        for d in range(1, max_d + 1)
        for m in range(1, d + 1)
        if 2 * m + budget <= d < 3 * m
    ]


if __name__ == "__main__":
    for row in [(15, 3), (11, 3), (9, 1)]:
        print(row, exceptions(*row))
    for e in [-1, 1]:
        build(e)
    print("PASS")
