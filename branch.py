"""Numerical diagnostic for the magnetic Hessian, not a global proof."""

import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.linalg import eigh_tridiagonal
from matplotlib import use

use("Agg")
import matplotlib.pyplot as plt

a = (3 + np.sqrt(3)) / 2
d = (3 + 3 * np.sqrt(3)) / 2


def prof(x):
    return np.array(
        [(1 - a * x) / (1 + d * x), -(a + d) / (1 + d * x) ** 2, 0 * x + 1, 0 * x]
    )


def calc(x, w, p, m, e, lam):
    n = 1 - x * m
    u = x**2 * n * p**2
    v = 0.5 * (1 - w * w) ** 2
    q = lam * x**4 * (u + v)
    P = 1 / (1 + q)
    mx = -2 * e * np.log1p(q) / (lam * x**4)
    sx = -2 * e * x**3 * P * p**2
    hr = 1 - 2 * lam * x**4 * u * P
    ht = 1 - lam * x**4 * P * (u + 2 * v)
    return n, P, mx, sx, hr, ht


def shoot(e, lam, h, init=None):
    def ode(x, s):
        w, p, m, L = s
        n, P, mx, sx, hr, _ = calc(x, w, p, m, e, lam)
        nx = -m - x * mx
        f = w * (w * w - 1)
        y0 = (
            (6 * x**5 * n + x**6 * nx) * p**2
            + 2 * x**3 * (1 - w * w) ** 2
            + 2 * x**4 * f * p
        )
        px = (f - (2 * x * n + x * x * nx + x * x * n * (sx - lam * P * y0)) * p) / (
            x * x * n * hr
        )
        return np.array([p, px, mx, sx])

    def bc(s, t):
        w, p, m, L = t
        z = w + h * p
        g = -2 * e * np.log1p(lam * (1 - z * z) ** 2 / 2) / lam
        return np.array(
            [s[0] - h * s[1] - 1, s[3], m + h * g - 1, (1 + g) * p + z * (z * z - 1)]
        )

    x = np.linspace(h, 1 - h, 260)
    sol = solve_bvp(
        ode, bc, x, prof(x) if init is None else init(x), tol=1e-7, max_nodes=32000
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.sol


def coeff(x, sol, e, lam):
    w, p, m, L = sol(x)
    n, P, _, _, hr, ht = calc(x, w, p, m, e, lam)
    A = x * x * n
    B = w * (w * w - 1) + 2 * e * x**5 * n * P * p**3
    c = np.exp(L) * P
    return (
        c * A * hr,
        c * (4 * e * x**5 * n * P * p * p - 2 * lam * x**4 * P * A * p * B),
        c * (3 * w * w - 1 - 2 * lam * x**4 * P * B * B),
        hr,
        ht,
    )


def fem(n, sol, e, lam, h):
    step = (1 - 2 * h) / n
    x = h + (np.arange(n) + 0.5) * step
    D, J, V, hr, ht = coeff(x, sol, e, lam)
    # Linear elements, midpoint evaluation of coefficients and cross term.
    r = D / step + V * step / 3
    diag = (r - J)[1:] + (r + J)[:-1]
    side = (-D / step + V * step / 6)[1:-1]
    ev = eigh_tridiagonal(
        diag / step, side / step, eigvals_only=True, select="i", select_range=(0, 1)
    )
    return ev, min(hr.min(), ht.min())


def compare(sol, e, lam, h):
    def test(x):
        return (x - h) * (1 - h - x), 1 - 2 * x

    def mass(t):
        def ode(x, m):
            w, p = sol(x)[:2]
            v, z = test(x)
            return calc(x, w + t * v, p + t * z, m, e, lam)[2]

        r = solve_ivp(
            ode,
            (1 - h, h),
            [sol(1 - h)[2]],
            method="DOP853",
            rtol=2e-13,
            atol=1e-14,
            max_step=0.005,
        )
        assert r.success
        return r.y[0, -1]

    x = np.linspace(h, 1 - h, 20001)
    v, z = test(x)
    D, J, V = coeff(x, sol, e, lam)[:3]
    quad = np.trapezoid(D * z * z + 2 * J * v * z + V * v * v, x)
    m0 = mass(0.0)

    def fp(t):
        return (mass(t) - 2 * m0 + mass(-t)) / (4 * e * t * t)

    other = (4 * fp(0.01) - fp(0.02)) / 3
    print("quadratic and mass difference", quad, other)
    assert abs(quad - other) < 2e-6


def scan(h):
    # b=1, vary the radius; e=1/R^2, lam=e^2.
    sol = None
    for e in (0.001, 0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1):
        lam = e * e
        sol = shoot(e, lam, h, sol)
        if e in (0.001, 0.1, 0.5, 1):
            x = np.linspace(h, 1 - h, 6000)
            w, p, m, L = sol(x)
            assert np.all(p < 0) and w[-1] < 0 and w[0] > 0
            print("e", e, "h", h, "w_end", round(w[-1], 8), "M_start", round(m[0], 8))
            for n in (256, 1024, 4096):
                ev, minimum = fem(n, sol, e, lam, h)
                print("elements", n, ev, round(minimum, 6))
                assert minimum > 0 and ev[0] < 0 < ev[1]
            if e >= 0.1:
                compare(sol, e, lam, h)
    return sol


def draw(sol):
    navy, green, rust = "#193750", "#006d65", "#b94c28"
    h = 1.0e-4
    x = np.linspace(h, 1 - h, 1401)
    w, p, m, _ = sol(x)
    t = prof(x)[0]
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.9))
    fig.subplots_adjust(top=0.77, bottom=0.18, left=0.075, right=0.974, wspace=0.28)
    fig.text(
        0.043,
        0.88,
        "One magnetic node outside the horizon",
        color=navy,
        weight="bold",
        size=15,
    )
    ax[0].plot(x, t, c=navy, ls="--", label="Large-radius limit")
    ax[0].plot(x, w, c=green, label="R = b = 1, numerical")
    ax[0].axhline(0, color=navy, lw=0.75)
    ax[0].legend(frameon=False, fontsize=9)
    ax[0].set_ylabel("Gauge amplitude w")
    V = 3 * t * t - 1
    ax[1].plot(x, V, c=navy)
    ax[1].fill_between(x, 0, V, where=V >= 0, color=green, alpha=0.24)
    ax[1].fill_between(x, 0, V, where=V <= 0, color=rust, alpha=0.28)
    ax[1].set_ylabel("Limiting constant-test integrand")
    ax[1].axhline(0, color=navy, lw=0.75)
    for a_ in ax:
        a_.set_xlabel("Inverse radius R / r")
        a_.set_xlim(0, 1)
        a_.spines[["right", "top"]].set_visible(False)
        a_.tick_params(colors=navy)
    fig.savefig("profile.png", dpi=190)


if __name__ == "__main__":
    scan(0.001)
    draw(scan(0.0001))
