"""Test (12) on rational parameters. Input coefficient lists start at the first variable's highest power."""

import json
import sys
import sympy as sp

m, n, t = sp.symbols("m n t")


def inputs(data):
    if (
        not isinstance(data, list)
        or len(data) != 3
        or not all(isinstance(row, list) and row for row in data)
    ):
        raise ValueError("three nonempty coefficient lists required")
    size = len(data[0])
    if size < 2 or not all(
        len(row) == size and all(type(z) is int for z in row) for row in data
    ):
        raise ValueError("equal lengths >=2 and integer entries required")
    coords = [
        sp.expand(sum(c * m ** (size - 1 - i) * n**i for i, c in enumerate(row)))
        for row in data
    ]
    if coords[2] == 0 or sp.Poly(sp.gcd_list(coords), m, n).total_degree() != 0:
        raise ValueError("need affine shapes, no common binary factor")
    return coords


def order(d, r, k, accessible):
    return 4 * r * k > 3 * d and accessible


def test(data):
    X, Y, Z = inputs(data)
    s, u = 2 * Z, X + Z
    L = s - 2 * u
    F = Y**2 + u**2
    H = F - 2 * s * u
    raw = [s**3 * Y * L, s * (F * H - s**2 * u * L), Y * F * H, F * (u * H - s**2 * L)]
    c = sp.gcd_list([a.expand() for a in raw])
    A, B, R, imag = [sp.cancel(a / c).expand() for a in raw]
    if 0 in [A, B, R, (A - R).expand()]:
        raise ValueError("generically inadmissible")
    d = sp.Poly(A, m, n).total_degree()
    assert all(
        sp.Poly(w, m, n).is_homogeneous and sp.Poly(w, m, n).total_degree() == d
        for w in [A, B, R, imag]
    )
    assert (s * R - u * A - Y * B).expand() == 0 and (
        s * imag - u * B + Y * A
    ).expand() == 0
    rows = []

    def point(a, b, root, r, k, label):
        val = sp.simplify(a.subs(t, root))
        if val == 0:
            return
        coeff = sp.simplify(sp.diff(b, t, k).subs(t, root) * val)
        sign = sp.sign(coeff)
        if sign not in (-1, 1):
            raise ArithmeticError("undetermined leading sign")
        ok = bool(k % 2 or sign == 1)
        rows.append(
            dict(
                root=label,
                r=r,
                m=k,
                positive=ok,
                excess=4 * r * k - 3 * d,
                unbounded=order(d, r, k, ok),
            )
        )

    a, b = [w.subs({m: t, n: 1}) for w in [A, B]]
    for factor, k in sp.factor_list(b, t)[1]:
        f = sp.Poly(factor, t)
        r = f.degree()
        if r == 1:
            roots = [-f.nth(0) / f.nth(1)]
        elif r == 2 and f.discriminant() > 0:
            roots = [
                (-f.nth(1) + q * sp.sqrt(f.discriminant())) / (2 * f.nth(2))
                for q in [-1, 1]
            ]
        else:
            continue
        for root in roots:
            point(a, b, root, r, k, str(root))
    k = d - sp.degree(b, t)
    if k > 0:
        a, b = [w.subs({n: t, m: 1}) for w in [A, B]]
        point(a, b, 0, 1, int(k), "infinity")
    return {"d": d, "tests": rows, "unbounded": any(row["unbounded"] for row in rows)}


if __name__ == "__main__":
    if len(sys.argv) == 2:
        with open(sys.argv[1]) as f:
            res = test(json.load(f))
        print(json.dumps(res, indent=2))
    elif len(sys.argv) == 1:
        for name, data, d, best in [
            ("endpoint line", [[0, -1], [1, 0], [0, 1]], 4, 0),
            ("line swapped", [[-1, 0], [0, 1], [1, 0]], 4, 0),
            ("ellipse", [[1, -2, -2], [-1, -4, 2], [1, 0, 2]], 8, 0),
            ("circle", [[4, -16, 2], [8, 2, -8], [4, 0, 4]], 6, -2),
            ("cuspidal cubic", [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1]], 15, None),
        ]:
            res = test(data)
            print(name, res)
            assert res["d"] == d and not res["unbounded"]
            if best is not None:
                assert max(z["excess"] for z in res["tests"] if z["positive"]) == best
        for data in [
            [[1, 0], [1, 0], [1, 0]],
            [[0, 0], [1, 0], [0, 1]],
            [[1, 0], [0, 1], [0, 0]],
        ]:
            try:
                test(data)
            except ValueError:
                pass
            else:
                raise AssertionError("invalid family accepted")
        assert (
            not order(8, 2, 3, True)
            and order(7, 2, 3, True)
            and not order(7, 2, 3, False)
        )
        print(
            "PASS: equality, strict lower growth, rejected invalid inputs and synthetic threshold controls"
        )
    else:
        raise SystemExit("usage: python family.py [forms.json]")
