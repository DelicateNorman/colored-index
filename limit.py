"""Exact field check and rational upper Darboux bound."""

from fractions import Fraction as Q
import sympy as s

x = s.Symbol("x")
a = (3 + s.sqrt(3)) / 2
b = (3 + 3 * s.sqrt(3)) / 2
w = (1 - a * x) / (1 + b * x)
A = x * x * (1 - x)
assert s.simplify(s.diff(A * s.diff(w, x), x) - w * (w * w - 1)) == 0
assert s.simplify(s.diff(w, x) * (1 + b * x) ** 2 + a + b) == 0
print("PASS limiting profile, node", s.simplify(1 / a))


def test(n, lower, u):
    assert 0 < lower < u and lower * lower < 3 < u * u
    bound = Q(0)
    for j in range(n):
        x, y = Q(j, n), Q(j + 1, n)
        top = max(abs(1 - (3 + u) * y / 2), abs(1 - (3 + lower) * x / 2))
        bottom = 1 + (3 + 3 * lower) * x / 2
        bound += (3 * (top / bottom) ** 2 - 1) / n
    assert bound < Q(-1, 2)
    return bound


if not __debug__:
    raise RuntimeError("enable assertions")
for n in (8, 16, 64, 128):
    try:
        value = test(n, Q(1732, 1000), Q(1733, 1000))
        print(n, "upper bound strictly below -1/2", float(value))
    except AssertionError:
        print(n, "insufficient")
        if n >= 64:
            raise
for args in [(1, Q(1732, 1000), Q(1733, 1000)), (128, Q(7, 4), Q(9, 5))]:
    try:
        test(*args)
    except AssertionError:
        continue
    raise RuntimeError("bad proof accepted")
print("PASS two invalid bounds rejected")
