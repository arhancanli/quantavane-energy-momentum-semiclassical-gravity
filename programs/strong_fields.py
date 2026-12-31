#!/usr/bin/env python3
"""Tests for the part on strong fields of "Energy and momentum of isolated systems in semiclassical gravity", version 3.0.

 A  the pair kernel: conservation of the stress tensor turns a smooth weight V into its gradient, and a constant weight gives no pairs
    (Section 1.5, "Why Witten's spinor exists in strong gravity", and the energy E_delta in equation (A.7))
 B  the currents: 2 e_0 is the sum of the currents of two orthonormal constant spinors (proof of Lemma 9.6), and
    -g(Y,Y) = 4 delta |lambda|^2 + 4 delta^2 for Y = Y(lambda) + 2 delta e_0 (Appendix A)
 C  the Einstein tensor of -U^-2 dt^2 + U^2 dx^2 in exact fractions, and the mass of the example (Proposition 13.2)
 D  numbers: two simple models of a neutron star in isotropic coordinates, the number Lambda_D of condition (1.10) for them, the factor
    exp(kappa Lambda_D) that would use up the margin in the table of Section 11.4, and the size of ripples of nuclear density

These are tests of formulas and orders of magnitude. No estimate of the paper is tested, and the numbers in D prove nothing about the
constants. Controls have to be rejected. Python 3.9 or newer, numpy; a few seconds. Prints one line that begins with RESULT; exit code 1 if a
check fails."""
import math
import random
import sys
from fractions import Fraction as Fr

import numpy as np

good = True


def report(name, ok, info="", control=False):
    global good
    ok = bool(ok) != control
    good &= ok
    print(f"{'ok     ' if ok else 'FAILED '}{'control rejected: ' if control and ok else ''}{name} {info}", flush=True)


eta = np.diag([-1., 1, 1, 1])


def part_a():
    rng = np.random.default_rng(31)
    err = wrong = size = 0
    for _ in range(20000):
        k3, p3 = (rng.normal(size=3) * 10 ** rng.uniform(-1, 1) for _ in range(2))
        kk, pp = np.linalg.norm(k3), np.linalg.norm(p3)
        k, p, V = np.r_[-kk, k3], np.r_[-pp, p3], rng.normal(size=4)           # lower indices, k_0 = -|k|
        t = .5 * (np.outer(k, p) + np.outer(p, k)) - .5 * eta * (k @ eta @ p)
        s = t + .25 * eta * (k @ eta @ p)                                       # wrong trace term
        scale = (kk + pp) * kk * pp * np.linalg.norm(V)
        err = max(err, abs((kk + pp) * (t[0] @ V) + (k3 + p3) @ t[1:] @ V) / scale)
        wrong = max(wrong, abs((kk + pp) * (s[0] @ V) + (k3 + p3) @ s[1:] @ V) / scale)
        size = max(size, np.abs(t).max() / (kk * pp))
    report("A (|k|+|p|) t_0b V^b = -(k+p)^i t_ib V^b", err < 1e-12, f"largest error {err:.1e}, |t_ab| <= {size:.3f} |k||p|")
    report("A the same with a wrong trace term", wrong < 1e-12, f"{wrong:.2f}", control=True)
    worst = wrong = 0
    for _ in range(2000):                                                       # k + p = 0: the pair part of a constant current
        k3 = rng.normal(size=3)
        k, p = np.r_[-np.linalg.norm(k3), k3], np.r_[-np.linalg.norm(k3), -k3]
        t = .5 * (np.outer(k, p) + np.outer(p, k)) - .5 * eta * (k @ eta @ p)
        worst = max(worst, np.abs(t[0]).max() / (k3 @ k3))
        wrong = max(wrong, np.abs(t[1:, 1:]).max() / (k3 @ k3))
    report("A a constant weight gives no pairs", worst < 1e-12)
    report("A the same for the components t_ij", wrong < 1e-12, control=True)


def part_b():
    sig = [np.array(m, complex) for m in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])]
    rng = np.random.default_rng(5)

    def current(x):
        return np.array([np.vdot(x, x).real] + [np.vdot(x, m @ x).real for m in sig])

    a = b = c = d = 0
    for _ in range(2000):
        q, _r = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
        two = np.array([2, 0, 0, 0])
        a = max(a, np.abs(current(q[:, 0]) + current(q[:, 1]) - two).max())
        z = q[:, 0] + .3 * q[:, 1]                                              # not orthogonal
        c = max(c, np.abs(current(z / np.linalg.norm(z)) + current(q[:, 1]) - two).max())
        x, de = rng.normal(size=2) + 1j * rng.normal(size=2), rng.random()
        Y, n2 = current(x) + de * two, np.vdot(x, x).real
        b = max(b, abs(Y @ eta @ Y + 4 * de * n2 + 4 * de ** 2))
        d = max(d, abs(Y @ eta @ Y + 2 * de * n2 + 4 * de ** 2))
    report("B Y(mu_+) + Y(mu_-) = 2 e_0", a < 1e-12)
    report("B the same for spinors that are not orthogonal", c < 1e-12, control=True)
    report("B -g(Y,Y) = 4 delta |lambda|^2 + 4 delta^2", b < 1e-11)
    report("B the same with 2 delta |lambda|^2", d < 1e-11, control=True)


def einstein(U, dU, ddU):                                                       # exact, at a point, from U and its derivatives (index 0 is time)
    n = range(4)
    g = [-1 / U ** 2, U ** 2, U ** 2, U ** 2]                                   # diagonal
    f1 = [2 / U ** 3, 2 * U, 2 * U, 2 * U]
    f2 = [-6 / U ** 4, Fr(2), Fr(2), Fr(2)]
    d1 = [[f1[a] * dU[c] for c in n] for a in n]                                # d_c g_aa
    d2 = [[[f2[a] * dU[c] * dU[d] + f1[a] * ddU[c][d] for d in n] for c in n] for a in n]

    def dg(a, b, c):
        return d1[a][c] if a == b else Fr(0)

    def ddg(a, b, c, d):
        return d2[a][c][d] if a == b else Fr(0)

    gam = [[[(dg(a, b, c) + dg(a, c, b) - dg(b, c, a)) / 2 / g[a] for c in n] for b in n] for a in n]

    def riemann(a, b, c, d):
        lin = (ddg(a, d, b, c) + ddg(b, c, a, d) - ddg(a, c, b, d) - ddg(b, d, a, c)) / 2
        return lin + sum(g[e] * (gam[e][b][c] * gam[e][a][d] - gam[e][b][d] * gam[e][a][c]) for e in n)

    ric = [[sum(riemann(a, b, a, d) / g[a] for a in n) for d in n] for b in n]
    scal = sum(ric[a][a] / g[a] for a in n)
    return [[ric[a][b] - (g[a] * scal / 2 if a == b else 0) for b in n] for a in n]


def part_c():
    random.seed(7)
    rat = lambda: Fr(random.randint(-9, 9), random.randint(1, 7))
    ok = {"density": True, "momentum": True, "stress": True}
    wrong = True
    for _ in range(20):
        U, dU = Fr(random.randint(4, 30), 7), [Fr(0)] + [rat() for _ in range(3)]
        dd = [[Fr(0)] * 4 for _ in range(4)]
        for i in range(1, 4):
            for j in range(i, 4):
                dd[i][j] = dd[j][i] = rat()
        G, lap, n2 = einstein(U, dU, dd), sum(dd[i][i] for i in range(1, 4)), sum(x * x for x in dU)
        ok["density"] &= G[0][0] * U ** 2 == -2 * lap / U ** 3 + n2 / U ** 4
        wrong &= G[0][0] * U ** 2 == -lap / U ** 3 + n2 / U ** 4
        ok["momentum"] &= all(G[0][i] == 0 for i in range(1, 4))
        ok["stress"] &= all(G[i][j] / U ** 2 == ((n2 if i == j else 0) - 2 * dU[i] * dU[j]) / U ** 4 for i in range(1, 4) for j in range(1, 4))
    report("C 8 pi G rho = -2 U^-3 Lap U + U^-4 |dU|^2, exact", ok["density"])
    report("C momentum density 0, exact", ok["momentum"])
    report("C stress = U^-4 (|dU|^2 delta_ij - 2 d_iU d_jU), exact", ok["stress"])
    report("C density with the coefficient -1", wrong, control=True)
    u = (np.arange(200000) + .5) / 200000 * math.pi / 2                         # r = tan u
    mass = 4 * math.pi * np.mean(np.sin(u) ** 2) * math.pi / 2                  # 4 pi int r^2 (1+r^2)^-2 dr
    report("C int (1+r^2)^-2 d^3x = pi^2", abs(mass - math.pi ** 2) < 1e-8)


G0, c0, hbar, sun = 6.674e-11, 2.998e8, 1.0546e-34, 1.989e30
lP2, km = hbar * G0 / c0 ** 3, G0 * sun / c0 ** 2 / 1e3                         # km: one solar mass as a length in km


def star(rhoc, step, newton=False):
    """Structure of a star with p = 100 rho^2, energy density rho + p, in units G = c = solar mass = 1, in areal and in isotropic radius."""
    K = 100.

    def rhs(r, m, p):
        e = math.sqrt(max(p, 0) / K) + max(p, 0)
        if newton:
            return 4 * math.pi * r * r * e, -e * m / r ** 2, 2 * m / r ** 2, 1 / r
        root = 1 - 2 * m / r
        dnu = 2 * (m + 4 * math.pi * r ** 3 * p) / (r * r * root)
        return 4 * math.pi * r * r * e, -(e + p) * dnu / 2, dnu, 1 / (r * math.sqrt(root))

    r, p0 = step, K * rhoc ** 2
    y = np.array([4 / 3 * math.pi * r ** 3 * (rhoc + p0), p0, 0., math.log(r)])  # mass, pressure, nu = log N^2, log of the isotropic radius
    out = [(r, *y)]
    while y[1] > 1e-10 * p0:
        a = np.array(rhs(r, y[0], y[1]))
        b = np.array(rhs(r + step / 2, *(y + step / 2 * a)[:2]))
        c = np.array(rhs(r + step / 2, *(y + step / 2 * b)[:2]))
        d = np.array(rhs(r + step, *(y + step * c)[:2]))
        y = y + step / 6 * (a + 2 * b + 2 * c + d)
        r += step
        out.append((r, *y))
    r, m, p, nu, lb = np.array(out).T
    R, M = r[-1], m[-1]
    if newton:
        return dict(M=M, R=R)
    rb = np.exp(lb) * (R - M + math.sqrt(R * R - 2 * M * R)) / 2 / math.exp(lb[-1])
    N = np.exp((nu - nu[-1]) / 2) * math.sqrt(1 - 2 * M / R)
    root = np.sqrt(1 - 2 * m / r)
    first = N * (m + 4 * math.pi * r ** 3 * p) / (r * root * rb) + 2 * r * r / rb ** 3 * (1 - root)      # |dN| + |d(psi^4)|, exact
    Rb = rb[-1]
    x = np.geomspace(Rb, 1e5 * Rb, 4001)[1:]                                    # outside: the Schwarzschild field in isotropic form
    w = M / 2 / x
    first = np.r_[0., first, 2 * w / x / (1 + w) ** 2 + 4 * w / x * (1 + w) ** 3]
    grid = np.r_[0., rb, x]
    lam = 0
    for q in np.r_[1e-4, np.linspace(.02, 1.5, 75)] * Rb:                       # int D |x-x'|^-2 d^3x' = 2 pi int D (r/q) log|(r+q)/(r-q)| dr
        mid, half = (grid[1:] + grid[:-1]) / 2, np.diff(grid)
        val = (first[1:] + first[:-1]) / 2
        lam = max(lam, 2 * math.pi * np.sum(val * mid / q * np.log((mid + q) / np.maximum(np.abs(mid - q), half / 2 / math.e)) * half))
    square = 4 * math.pi * np.sum((((first * grid)[1:] + (first * grid)[:-1]) / 2) ** 2 * np.diff(grid))
    return dict(M=M, R=R, Rb=Rb, N=N[0], psi4=(r[0] / rb[0]) ** 2, lam1=first.max() * Rb, square=square / Rb, lamD=lam)


def part_d():
    one = star(1.28e-3, .002)
    report("D model 1 is the known star with mass 1.400 and radius 9.59", abs(one["M"] - 1.400) < 2e-3 and abs(one["R"] - 9.59) < .02,
           f"{one['M']:.4f}, {one['R']:.3f}")
    n = star(1.28e-3, .002, newton=True)
    report("D the same with Newton's equation", abs(n["M"] - 1.400) < 2e-3, f"{n['M']:.3f}", control=True)
    coarse = star(1.28e-3, .004)
    report("D Lambda_D does not depend on the step", abs(coarse["lamD"] / one["lamD"] - 1) < 3e-3, f"{coarse['lamD']:.3f}, {one['lamD']:.3f}")
    L, Th = 1e-15, 1 + abs(math.log(1e-15))
    a = Th * lP2 / L ** 2
    print(f"        n = 1, 1/mu = 1 m, L = 1e-15 m: Theta = {Th:.1f}, Theta lP^2/L^2 = {a:.1e}")
    for name, s in (("model 1", one), ("model 2", star(2.8e-3, .002))):
        quot = a * s["Rb"] / s["M"]
        s["kappa"] = -math.log(quot) / s["lamD"]
        print(f"        {name}: {s['M']:.2f} solar masses, area radius {s['R'] * km:.1f} km, R_b = {s['Rb'] * km:.1f} km, X/R_b = {s['M'] / s['Rb']:.2f}, N(0) = {s['N']:.2f}, "
              f"gamma(0) = {s['psi4']:.2f}")
        print(f"            R_b sup|dq| = {s['lam1']:.2f}, int|dq|^2 / R_b = {s['square']:.1f}, Lambda_D = {s['lamD']:.1f}; condition (b) with all constants 1: {quot:.1e}; "
              f"used up by exp(kappa Lambda_D) for kappa = {s['kappa']:.1f}")
        paper = (18, 4.7) if name == "model 1" else (35, 2.4)
        report(f"D {name}: the numbers in the paper, {paper[0]} and {paper[1]}", abs(s["lamD"] / paper[0] - 1) < .02 and abs(s["kappa"] / paper[1] - 1) < .02)
    rho, Rb = 2.7e17, 1.2e4
    ripple = 8 * math.pi * G0 * rho / c0 ** 2 * L * Rb
    report("D a jump of nuclear density over the length L: R_b L^(j-1) |d^j q| is about 6e-20", abs(ripple / 6e-20 - 1) < .1, f"{ripple:.1e}")


part_a()
part_b()
part_c()
part_d()
print("RESULT ALL CHECKS PASSED" if good else "RESULT NOT PASSED")
sys.exit(0 if good else 1)
