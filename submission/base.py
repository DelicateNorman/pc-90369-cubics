"""Check totality of the finite base point list and the concentrated loss cases."""

import sympy as s

X, Y, v, w, c, d, b, r = s.symbols("X Y v w c d b r")
Q = (X**2 + Y**2 - 1) ** 2 + 4 * (X**2 - 1)
pt = []
for var, other in [(X, Y), (Y, X)]:
    p = Q.subs(other, 0)
    roots = s.roots(p, var)
    assert len(roots) == 4 and sum(roots.values()) == 4
    for z in roots:
        item = {var: z, other: 0}
        assert s.simplify((Y * Q.diff(Y) - X * Q.diff(X)).subs(item)) != 0
        pt.append((item[X], item[Y]))
print("simple base points", pt)
assert len(set(pt)) == 8

x = 2 * v / (1 + v**2)
h = (1 - v**2) / (1 + v**2)
for q in [3, -1]:
    div = v * (v - 1) if q == 3 else v - 1
    basis = [
        s.cancel(z * (1 + v**2) ** 3 / div)
        for z in [x * h * (h + 2), h * (h + 2) - q * (x - 1) ** 2, -x * (x - 1) ** 2]
    ]
    mat = s.Matrix([[f.expand().coeff(v, i) for i in range(5)] for f in basis])
    assert mat.rank() == 3 and all(s.degree(f, v) <= 4 for f in basis)
    g = s.Matrix([4, -3, -4, 1, 0] if q == 3 else [-1, 0, -1, 0, 3])
    assert mat * g == s.zeros(3, 1)
    obstruction = s.factor(
        sum(g[i] * ((v - w) ** 4).expand().coeff(v, i) for i in range(5))
    )
    assert set(s.ground_roots(obstruction, w)) <= {0}
    print(q, "obstruction", obstruction)
    f = -c if q == 3 else c
    N = (1 - X * X) * (X + c) + 2 * (X * X - d * X - f)
    # When the endpoint is double, N(-c) must vanish, which contradicts coprimality.
    for point in [-1, 1]:
        eq = [N.subs(X, point), N.diff(X).subs(X, point)]
        ideal = s.groebner(eq, c, d)
        assert ideal.reduce(N.subs(X, -c).expand())[1] == 0
        print("endpoint", point, list(ideal))
H = (X * X + Y * Y - 1) / 2
D = (X + b * Y) * (H - X) + c * H + d * X + b * Y + c
avg = (D + D.subs(X, -X)) / 2
expr = s.expand(avg).subs(X**2, 2 * r - r**2) - r * (b * Y + c + r - 2)
assert s.rem(expr, Y**2 + 1 - r**2, Y) == 0
print("PASS: both pairs, endpoints and K average.")
