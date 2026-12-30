#!/usr/bin/env python3
"""Tests of formulas (not of estimates) in "Energy and momentum of isolated systems in semiclassical gravity".
The numbers refer to version 2.0 of the paper.

 1  energy along a null current as a square, equation (4.1)
 2  the bounded quotients c_0, c_2, c_3 of equation (6.2)
 3  the positivity lemma, Lemma 4.1, for random states of finitely many modes
 4  the slow decrease in equation (7.8): the kernel falls like 4 pi / z^2 across the null direction
 5  the Witten equation of Proposition 13.1 and the equality of (13.1) and (13.2), in exact fractions
 6  the function I(v) of Proposition 13.1 against a numerical average over directions
 7  E - |P| of a wave packet, equation (13.3)

Every test has a control, a wrong formula that has to be rejected.
Requires numpy. Prints one line that begins with RESULT and ends with exit code 1 if a check fails.
"""
import math
import sys
from fractions import Fraction as Fr

import numpy as np

S = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
ONE = np.eye(2)
rng = np.random.default_rng(5)
good = True


def report(name, formula_ok, control_rejected, info=""):
    global good
    good = good and bool(formula_ok) and bool(control_rejected)
    print(f"{name}: formula {'ok' if formula_ok else 'FAILED'}, control {'rejected' if control_rejected else 'FAILED'} {info}")


def null_square():
    err = wrong = 0.0
    eta = np.diag([-1.0, 1, 1, 1])
    for _ in range(300):
        df = rng.normal(size=4)
        lam = rng.normal(size=2) + 1j * rng.normal(size=2)
        b = rng.normal(size=3)
        u = np.r_[math.sqrt(1 + b @ b), b]
        y = np.r_[(lam.conj() @ lam).real, [(lam.conj() @ s @ lam).real for s in S]]
        t = np.outer(df, df) - 0.5 * eta * (df @ eta @ df)
        d = (df[0] * ONE + np.tensordot(df[1:], S, 1)) @ lam
        plus = 0.5 * (d.conj() @ (u[0] * ONE + np.tensordot(b, S, 1)) @ d).real
        minus = 0.5 * (d.conj() @ (u[0] * ONE - np.tensordot(b, S, 1)) @ d).real
        err = max(err, abs(u @ t @ y - plus))
        wrong = max(wrong, abs(u @ t @ y - minus))
    report("1 square", err < 1e-9, wrong > 1e-2)


def quotients():
    err = wrong = largest = 0.0
    lam0 = np.array([1, 1]) / math.sqrt(2)                       # sigma_1 lam0 = lam0, so e = e_1
    for _ in range(2000):
        p = rng.normal(size=3) * np.array([1, 10.0 ** rng.uniform(-4, 0), 10.0 ** rng.uniform(-4, 0)])
        n = np.linalg.norm(p)
        perp = p[1] ** 2 + p[2] ** 2
        d0 = perp / (n + p[0]) if p[0] > 0 else n - p[0]         # |p| - p_1 without cancellation
        d = (-n * ONE + np.tensordot(p, S, 1)) @ lam0
        c0, c2, c3 = math.sqrt(d0 / n), p[1] / math.sqrt(n * d0), p[2] / math.sqrt(n * d0)
        size = (d.conj() @ d).real
        err = max(err, abs(size - 2 * n * d0), abs(c2 ** 2 + c3 ** 2 - 1 - p[0] / n))
        wrong = max(wrong, abs(size - 2 * n * (n + p[0])))
        largest = max(largest, c0, abs(c2), abs(c3))
    report("2 quotients", err < 1e-9 and largest <= math.sqrt(2) + 1e-12, wrong > 1e-2, f"largest {largest:.6f}")


def positivity():
    margin = without = lowest = 1e9
    for _ in range(300):
        x, k = 8, 5
        g = (rng.normal(size=(x, k)) + 1j * rng.normal(size=(x, k))) * rng.choice([1, 0.3])
        a = rng.normal(size=(x, x))
        w, v = np.linalg.eigh(1j * (a - a.T))
        pi = v[:, w > 0] @ v[:, w > 0].conj().T                  # projection whose complex conjugate is 1 - pi
        z = rng.normal(size=(k, k)) + 1j * rng.normal(size=(k, k))
        z = (z + z.T) * rng.uniform(0, 0.6)
        q, sv, _ = np.linalg.svd(z @ z.conj().T)
        r = np.sqrt(sv)
        gam = (q * np.sinh(r) ** 2) @ q.conj().T                 # numbers of quanta of a squeezed state
        pair = (q * (np.sinh(r) * np.cosh(r) / np.maximum(r, 1e-12))) @ q.conj().T @ z
        two = 2 * (g @ gam @ g.conj().T + g @ pair @ g.T).real
        two = (two + two.T) / 2
        lowest = min(lowest, np.linalg.eigvalsh(g @ g.conj().T + two).min())
        margin = min(margin, np.trace(two) + 2 * np.linalg.norm(pi @ g) ** 2)
        without = min(without, np.trace(two))
    report("3 positivity", margin > -1e-8 and lowest > -1e-8, without < -1e-3, f"smallest margin {margin:.4f}, without the error term {without:.3f}")


def bessel2(x):
    t = (np.arange(400) + 0.5) * np.pi / 400
    return np.array([np.mean(np.cos(2 * t - c * np.sin(t))) for c in x])


def tail():
    h1, h2 = 0.01, 0.003
    p1 = (np.arange(-1200, 1200) + 0.5) * h1
    pp = (np.arange(4000) + 0.5) * h2
    n = np.sqrt(p1[:, None] ** 2 + pp[None, :] ** 2)
    weight = np.exp(-n) * pp[None, :]
    rough = (weight * 0.5 * (1 + p1[:, None] / n)).sum(0)        # part of p_2 p_2 - p_3 p_3 over |p| D_0
    smooth = (weight * 0.5 * (pp[None, :] / n) ** 2).sum(0)      # the same over |p|^2: smooth at the null direction
    zs = (10.0, 20.0, 40.0)
    bes = [bessel2(pp * z) for z in zs]
    a = [2 * math.pi * abs((rough * b).sum()) * h1 * h2 * z * z for b, z in zip(bes, zs)]
    c = [2 * math.pi * abs((smooth * b).sum()) * h1 * h2 * z * z for b, z in zip(bes, zs)]
    report("4 slow decrease", abs(a[2] / (4 * math.pi) - 1) < 0.01 and abs(a[1] / (4 * math.pi) - 1) < 0.02, c[2] < 0.6 * c[1] < 0.36 * c[0] * 1.2,
           "z^2 |J| = " + ", ".join(f"{x:.3f}" for x in a) + "; smooth symbol " + ", ".join(f"{x:.3f}" for x in c))


def bracket(v, k1, s, sign=-1):                                  # right side of (13.1), s = k_2^2 + k_3^2
    n = k1 * k1 + (1 - v * v) * s
    k = k1 * k1 + s
    return 3 * k / 2 - 2 * v * k * (k1 * k1 / 2 + (1 - v) * s) / n + sign * v * (k1 * k1 - s) / 2


def squares(v, k1, s):                                           # (13.2)
    n = k1 * k1 + (1 - v * v) * s
    x = ((1 - v / 2) * k1 * k1 + (1 - v) * s) / n
    z = v * (1 - v) * k1 / (2 * n)
    first = k1 / (1 - v) * x + s * z - (2 - v) * k1 / (2 * (1 - v))
    second = x - k1 * z / (1 + v) - 1 / (1 + v)
    value = (1 + v) * (k1 * k1 * (x - v / 2) ** 2 / (1 - v * v) + s * (x * x + Fr(1, 4)))
    value += (1 - v) * (s * (k1 * z + (1 - v) / 2) ** 2 / (1 - v * v) + s * s * z * z - k1 * s * z + k1 * k1 / 2)
    return value, first, second


def moving_body():
    # With k_1 = 1 both sides times (1 - v^2) n^2 are polynomials of degree at most 7 in v and 3 in s.
    # Equality on 10 x 6 points is therefore a proof; for other k_1 use that both sides are homogeneous of degree 2.
    ok, bad = True, False
    for a in range(10):
        for b in range(6):
            v, s = Fr(a, 11), Fr(b + 1, 3)
            value, first, second = squares(v, Fr(1), s)
            ok = ok and value == bracket(v, Fr(1), s) and first == 0 and second == 0
            bad = bad or value != bracket(v, Fr(1), s, sign=1)
    for v, k1, s in ((Fr(1, 2), Fr(3), Fr(5)), (Fr(4, 5), Fr(-2), Fr(7, 3))):
        ok = ok and squares(v, k1, s) == (bracket(v, k1, s), 0, 0)
    report("5 moving body, exact", ok, bad)


def average():
    x, w = np.polynomial.legendre.leggauss(200)
    err = wrong = 0.0

    def closed(v):
        j = (v - 0.5) / v ** 2 + (1 - v - (v - 0.5) * (1 - v * v) / v ** 2) * math.asin(v) / (v * math.sqrt(1 - v * v))
        return 1.5 + v / 6 - 2 * v * j

    for v in (0.05, 0.3, 0.5, 0.7, 0.9, 0.99):
        num = 0.5 * np.sum(w * bracket(v, x, 1 - x * x))
        err = max(err, abs(num - closed(v)))
        wrong = max(wrong, abs(num - closed(v) + v / 6))
    limits = abs(closed(1e-3) - 1.5) < 2e-3 and abs(closed(1 - 1e-7) - 2 / 3) < 2e-3 and abs(closed(0.9) - 0.729) < 5e-4
    report("6 function I(v)", err < 1e-9 and limits, wrong > 1e-2, f"I(0.9) = {closed(0.9):.4f}")


def packet():
    x, w = np.polynomial.legendre.leggauss(120)
    u, wu = 6 * x, 6 * w
    r, wr = 3 * (x + 1), 3 * w
    err, wrong = [], []
    for kw in (20.0, 40.0):                                      # k_0 w, lengths in units of w
        k1 = (kw + u)[:, None]
        weight = np.exp(-u[:, None] ** 2 - r[None, :] ** 2) * r[None, :] * wu[:, None] * wr[None, :]
        excess = r[None, :] ** 2 / (np.sqrt(k1 ** 2 + r[None, :] ** 2) + k1)
        mean = (weight * excess).sum() / weight.sum()
        err.append(abs(mean * 2 * kw - 1) * kw ** 2)
        wrong.append(abs(mean * kw - 1))
    report("7 packet", max(err) < 2 and abs(err[0] - err[1]) < 0.1, min(wrong) > 0.4, f"(k_0 w)^2 times the relative deviation: {err[0]:.3f}, {err[1]:.3f}")


for test in (null_square, quotients, positivity, tail, moving_body, average, packet):
    test()
print("RESULT ALL CHECKS PASSED" if good else "RESULT NOT PASSED")
sys.exit(0 if good else 1)
