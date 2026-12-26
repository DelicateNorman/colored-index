"""Symbolic checks with no shooting or numerical eigenvalues."""

import sympy as s

x, M, w, p, e, lam, t, v, z = s.symbols("x M w p e lam t v z")
N = 1 - x * M
A = x**2 * N
f = w * (w * w - 1)
U = x**2 * N * p * p
B = U + (w * w - 1) ** 2 / 2
P = 1 / (1 + lam * x**4 * B)
L = s.log(1 + lam * x**4 * B) / (lam * x**4)
for var, expect in [(M, -(x**3) * P * p**2), (p, 2 * A * P * p), (w, 2 * P * f)]:
    assert s.cancel(s.diff(L, var) - expect) == 0
print("PASS all three first variations")
P = s.symbols("P")
m = -4 * e * A * P * p * v
a, b, c = s.symbols("a b c")
delta = B.subs({M: M + t * a, w: w + t * b, p: p + t * c}, simultaneous=True) - B
# Extract the reciprocal of the unperturbed log argument as one atom.
h = s.diff(s.log(1 + lam * x**4 * P * delta) / (lam * x**4), t, 2).subs(t, 0) / 2
h = h.subs({a: m, b: v, c: z})
D = f + 2 * e * x**5 * N * P * p**3
base = A * z**2 + (3 * w**2 - 1) * v**2
cross = 8 * e * x**5 * N * P * p**2 * v * z
square = -2 * lam * x**4 * P * (A * p * z + D * v) ** 2
Q = P * (base + cross + square)
assert s.cancel(h - Q) == 0
assert s.cancel(s.diff(h, z, 2) / 2 - A * P * (1 - 2 * lam * x**4 * P * U)) == 0
print("PASS mass Hessian and principal coefficient")
for bad in [base - cross + square, base + cross - square, base + square, base + cross]:
    assert s.cancel(h - P * bad) != 0
print("PASS four sign/omission controls rejected")
odd = (
    A * ((p + t * t * a * v) ** 2 + t * t * (z - a * w) ** 2)
    + ((w * w + t * t * v * v - 1) ** 2) / 2
)
assert (
    s.expand(odd).coeff(t, 2).expand()
    == (A * ((z - a * w) ** 2 + 2 * p * a * v) + (w * w - 1) * v * v).expand()
)
print("PASS gauge sector expansion")
