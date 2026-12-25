#!/usr/bin/env python3
"""
Python verification harness for Calabi-Yau quintic threefold combinatorics,
Picard-Fuchs Picard-Fuchs differential system, and Gromov-Witten invariants.
"""

import math
from fractions import Fraction

def nonnegative_integer(value, label):
    if type(value) is not int or value < 0:
        raise ValueError(f"{label} must be a nonnegative integer")


def factorial(n):
    return math.factorial(n)

def c_n(n):
    nonnegative_integer(n, "degree")
    return factorial(5 * n) // (factorial(n) ** 5)

def harmonic(n):
    nonnegative_integer(n, "degree")
    s = Fraction(0, 1)
    for k in range(1, n + 1):
        s += Fraction(1, k)
    return s

def d_n(n):
    cn = c_n(n)
    h_diff = harmonic(5 * n) - harmonic(n)
    return 5 * cn * h_diff

def require_equal(label, actual, expected):
    if actual != expected:
        raise AssertionError(f"{label}: expected {expected}, got {actual}")

def verify_coefficients():
    print("=======================================================")
    print("  Python Verification: Picard-Fuchs Series Expansion   ")
    print("=======================================================")
    for n in range(0, 5):
        val_c = c_n(n)
        val_d = d_n(n) if n > 0 else 0
        print(f"  n={n}: c_{n} = {val_c:<15} d_{n} = {val_d}")

    # These checks must also run under python -O.
    for label, fn, cases in (
        ("c", c_n, (1, 120, 113400, 168168000)),
        ("d", d_n, (0, 770, 810225)),
    ):
        for degree, expected in enumerate(cases):
            require_equal(f"{label}_{degree}", fn(degree), expected)
    print("\n[OK] Combinatorial coefficients match analytical values identically.")

def multiply_series(a, b, order):
    """Multiply finite coefficient lists, treating missing terms as zero."""
    nonnegative_integer(order, "order")
    c = [0] * (order + 1)
    for i in range(min(order + 1, len(a))):
        for j in range(min(order + 1 - i, len(b))):
            c[i + j] += a[i] * b[j]
    return c

def invert_series(a, order):
    nonnegative_integer(order, "order")
    # Fraction multiplication with a float otherwise falls back to binary
    # floating arithmetic before the next coefficient is converted back.
    # Interpret each supplied coefficient as its exact represented rational.
    a = [Fraction(coefficient) for coefficient in a[:order + 1]]
    if not a or a[0] == 0:
        raise ValueError("series inverse requires a nonzero constant term")
    b = [0] * (order + 1)
    b[0] = Fraction(1, 1) / Fraction(a[0])
    for n in range(1, order + 1):
        s = sum(a[k] * b[n - k] for k in range(1, min(n + 1, len(a))))
        b[n] = Fraction(-s) / Fraction(a[0])
    return b

def substitute_series(f, g, order):
    """Compose finite polynomials with outer coefficients in ascending order."""
    nonnegative_integer(order, "order")
    # Horner evaluation keeps higher outer terms that contribute to lower
    # output degrees when the inner polynomial has a nonzero constant.
    res = [0] * (order + 1)
    for coefficient in reversed(f):
        res = multiply_series(res, g, order)
        res[0] += coefficient
    return res

def compute_instantons(order=4):
    if type(order) is not int or order < 1:
        raise ValueError("order must be a positive integer")
    print("\n=======================================================")
    print("  Python Verification: Mirror Map Series Reversion     ")
    print("=======================================================")

    c = [c_n(i) for i in range(order + 5)]
    d = [d_n(i) if i > 0 else 0 for i in range(order + 5)]

    # R(z) = S_1(z) / varpi_0(z)
    r = [0] * (order + 5)
    for n in range(1, order + 5):
        s = d[n] - sum(r[k] * c[n - k] for k in range(1, n))
        r[n] = Fraction(s, c[0])

    # E(z) = exp(R(z))
    e = [0] * (order + 5)
    e[0] = Fraction(1)
    for n in range(1, order + 5):
        e[n] = sum(k * r[k] * e[n - k] for k in range(1, n + 1)) / n

    q_series = [0] * (order + 5)
    for k in range(1, order + 5):
        q_series[k] = e[k - 1]

    # Lagrange inversion: z(q)
    z_series = [0] * (order + 5)
    z_series[1] = 1

    for n in range(2, order + 5):
        z_pow = [[0] * (order + 5) for _ in range(n + 1)]
        z_pow[0][0] = 1
        for p in range(1, n + 1):
            for i in range(p, order + 5):
                z_pow[p][i] = sum(z_series[j] * z_pow[p - 1][i - j] for j in range(1, i - p + 2))
        s = sum(q_series[k] * z_pow[k][n] for k in range(2, n + 1))
        z_series[n] = -s

    print(f"  Inverse mirror map z(q):")
    for k in range(1, 5):
        print(f"    z_{k} = {z_series[k]}")

    # dz/dq
    dz_dq = [(k + 1) * z_series[k + 1] for k in range(order + 1)]

    # q / z(q)
    z_norm = [z_series[k + 1] for k in range(order + 1)]
    inv_z_norm = invert_series(z_norm, order)

    # G = (q / z) * (dz / dq)
    g = multiply_series(inv_z_norm, dz_dq, order)
    g2 = multiply_series(g, g, order)
    g3 = multiply_series(g2, g, order)

    # 1 / varpi_0(z(q))^2
    varpi0_z = substitute_series(c, z_series, order)
    varpi0_sq = multiply_series(varpi0_z, varpi0_z, order)
    inv_varpi0_sq = invert_series(varpi0_sq, order)

    # 1 / (1 - 3125 * z(q))
    denom = [1] + [-3125 * z_series[k] for k in range(1, order + 1)]
    inv_denom = invert_series(denom, order)

    # C_{ttt} = 5 * inv_denom * inv_varpi0_sq * g3
    pre = multiply_series(inv_denom, inv_varpi0_sq, order)
    cttt = multiply_series(pre, g3, order)
    cttt = [5 * x for x in cttt]

    print(f"\n  Topological Yukawa Coupling C_{{ttt}}(q):")
    print(f"    C_0 = {cttt[0]} (Classical intersection number = 5)")
    for k in range(1, order + 1):
        print(f"    A_{k} = {cttt[k]}")

    # Mobius inversion
    n_counts = [0] * (order + 1)
    for k in range(1, order + 1):
        ak = cttt[k]
        div_sum = sum(n_counts[d] * (d ** 3) for d in range(1, k) if k % d == 0)
        exact = Fraction(ak - div_sum, k ** 3)
        if exact.denominator != 1:
            raise ArithmeticError(f"nonintegral invariant at degree {k}: {exact}")
        nk = round(exact)
        n_counts[k] = nk

    print("\n  Extracted Instanton Numbers n_d:")
    known = (
        ("Lines", 2875),
        ("Conics", 609250),
        ("Twisted Cubics", 317206375),
        ("Quartics", 242467530000),
    )
    for degree, value in enumerate(n_counts[1:], 1):
        if degree <= len(known):
            name, expected = known[degree - 1]
            print(f"    n_{degree} ({name}) = {value} (Expected: {expected})")
            require_equal(f"n_{degree}", value, expected)
        else:
            print(f"    n_{degree} = {value} (not independently checked)")
    print("\n[OK] Computed invariants within the reference range match exactly.")


if __name__ == "__main__":
    verify_coefficients()
    compute_instantons(4)
