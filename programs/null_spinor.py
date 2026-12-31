#!/usr/bin/env python3
"""Tests for the lemma on the far field in "Energy and momentum of isolated systems in semiclassical gravity", version 3.0.

 A  exact: the identities in the proofs of Lemmas 3.1 and 12.1 to first order in the field, for random derivatives of the metric at a
    point: equations (3.3), (3.5), (3.6), (3.7), the Einstein tensor as curvature of the spinor, and the plane-fronted wave
 B  floating point: the complete chain of Steps 2 to 5 of the proof of Lemma 3.1 for the exact field of a moving Schwarzschild body, an
    arbitrary spinor field and a conical slice. 4 pi X minus the sum of the integrals has to be of second order in the field
 C  the gradient energy of the Witten spinor in Fourier space: the moving ball of Proposition 13.1, and the ball of light of
    Proposition 3.2, where the spinor and the constraint equations have to give the same number 1/(3 sqrt(pi))
 D  the table of Section 11.4

Identities and formulas are tested, not estimates. Every part has a control, a wrong statement that has to be rejected.
Requires numpy, runs for one to four minutes. Prints one line that begins with RESULT; exit code 1 if a check fails.
"""
import itertools
import math
import sys

import numpy as np

good = True


def report(name, ok, info=""):
    global good
    good = good and bool(ok)
    print(f"{'ok     ' if ok else 'FAILED '}{name} {info}", flush=True)


# ---------------------------------------------------------------- the spin connection
S = np.array([[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
SL = S.copy()
SL[0] = -S[0]
ETA = np.diag([-1., 1, 1, 1])
EPS = np.zeros((4, 4, 4))
for i_, j_, k_ in itertools.permutations((1, 2, 3)):
    EPS[i_, j_, k_] = np.sign((j_ - i_) * (k_ - j_) * (k_ - i_))


def spin_matrix(om, c1=.25j, c2=-.5):                                # om[..., a, b, m] -> [..., m, 2, 2]
    return c1 * np.einsum('ijk,...ijm,kpq->...mpq', EPS, om, S) + c2 * np.einsum('...im,ipq->...mpq', om[..., 0, 1:, :], S[1:])


# ---------------------------------------------------------------- A: identities of first order in h, g = eta + h, at one point
def part_a():
    # h, its first and second derivatives at a point are random integers. All numbers that occur are fractions with small denominators
    # 2, 4, 8, which floating point numbers represent without error, so "== 0" is an exact test.
    rng = np.random.default_rng(20261231)
    o, iota = np.array([1, 0], complex), np.array([0, 1], complex)
    dx = np.eye(4)
    du, dv, dz, dzb = dx[0] - dx[3], dx[0] + dx[3], dx[1] + 1j * dx[2], dx[1] - 1j * dx[2]
    e4 = np.diag(ETA)
    br = lambda m, M, n: m.conj() @ M @ n
    w11 = lambda a, b: np.outer(a, b) - np.outer(b, a)
    three = list(itertools.combinations(range(4), 3))
    w12 = lambda a, B: np.array([a[p] * B[q, r] - a[q] * B[p, r] + a[r] * B[p, q] for p, q, r in three])
    zero = lambda *f: all(np.all(np.asarray(g) == 0) for g in f)

    def fields(dh, ddh):                                             # dh[c,a,b] = d_c h_ab, ddh[c,d,a,b] = d_c d_d h_ab
        om = (dh.transpose(1, 0, 2) - dh) / 2                        # omega_{ab m} = (d_b h_am - d_a h_bm)/2
        dom = (ddh.transpose(0, 2, 1, 3) - ddh) / 2                  # its derivative d_c, first index c
        return om, spin_matrix(om), spin_matrix(dom)

    def bb(mu, dn):                                                  # i dx^a ^ <mu, sigma_a nabla nu>
        return sum(1j * w11(dx[a], np.array([br(mu, SL[a], dn[m]) for m in range(4)])) for a in range(4))

    def curvature_form(mu, nu, F):                                   # -i dx^a ^ <mu, sigma_a R nu>
        return sum(-1j * w12(dx[a], np.einsum('p,pq,mnqr,r->mn', mu.conj(), SL[a], F, nu)) for a in range(4))

    tests = {k: True for k in ("torsion vanishes", "spin connection: exactly one choice of signs is compatible with Y", "(3.3) symmetry",
                               "(3.5) phi_iota = -<o,nabla o>", "(3.6) b(iota,iota) and b(o,iota)", "(3.7) du ^ phi_o",
                               "curvature form = Einstein tensor, all components", "d b(iota,iota) = curvature form",
                               "plane-fronted wave: o parallel, du ^ psi = 0, -i dzeta ^ psi = -(1/2) Lap H")}
    wrong = {k: False for k in ("(3.3) with the other sign", "curvature form with the other sign", "plane-fronted wave with iota parallel")}

    def note(key, ok):
        tests[key] = tests[key] and bool(ok)

    for _ in range(20):
        dh = rng.integers(-5, 6, (4, 4, 4)).astype(float)
        dh = dh + dh.transpose(0, 2, 1)
        ddh = rng.integers(-5, 6, (4, 4, 4, 4)).astype(float)
        ddh = ddh + ddh.transpose(0, 1, 3, 2)
        ddh = ddh + ddh.transpose(1, 0, 2, 3)
        om, A, dA = fields(dh, ddh)
        note("torsion vanishes", zero((dh.transpose(1, 2, 0) - dh.transpose(1, 0, 2)) / 2 + om - om.transpose(0, 2, 1)))

        def defect(c1, c2):
            B = spin_matrix(om, c1, c2)
            left = np.einsum('mqp,aqr->mapr', B.conj(), S) + np.einsum('apq,mqr->mapr', S, B)
            return left - np.einsum('a,abm,bpq->mapq', e4, om, S)
        note("spin connection: exactly one choice of signs is compatible with Y",
             zero(defect(.25j, -.5)) and not any(zero(defect(*c)) for c in ((.25j, .5), (-.25j, .5), (-.25j, -.5))))
        Ni, No = A @ iota, A @ o
        fo, fi = Ni[:, 0], Ni[:, 1]
        dyy = sum(e4[a] / 2 * (dh[:, a, :] - dh[:, a, :].T) * br(o, SL[a], iota) for a in range(4))
        lhs = bb(o, Ni) - bb(iota, No).conj()
        note("(3.3) symmetry", zero(lhs + 1j * dyy))
        wrong["(3.3) with the other sign"] |= not zero(lhs - 1j * dyy)
        note("(3.5) phi_iota = -<o,nabla o>", zero(fi + No[:, 0]))
        note("(3.6) b(iota,iota) and b(o,iota)", zero(bb(iota, Ni) - 1j * w11(dz, fo) + 1j * w11(dv, fi), bb(o, Ni) + 1j * w11(du, fo) - 1j * w11(dzb, fi)))
        note("(3.7) du ^ phi_o", zero(w11(du, fo) - 1j * bb(o, Ni) - w11(dzb, fi)))
        F = dA - dA.swapaxes(0, 1)                                   # d_m A_n - d_n A_m
        box = np.einsum('c,ccab->ab', e4, ddh)
        div = np.einsum('c,bcca->ab', e4, ddh)                       # d_b d^c h_ca
        ric = (div + div.T - box - np.einsum('c,abcc->ab', e4, ddh)) / 2
        G = ric - ETA * (e4 @ np.diag(ric)) / 2

        def einstein_form(mu, nu):                                   # G(n,Y) dv / 2
            J = -e4 * (G @ np.array([br(mu, S[a], nu) for a in range(4)]))
            return np.array([(-1) ** (6 - sum(k)) * J[6 - sum(k)] / 2 for k in three])
        note("curvature form = Einstein tensor, all components",
             all(zero(curvature_form(m, n, F) - einstein_form(m, n)) for m in (o, iota) for n in (o, iota)))
        wrong["curvature form with the other sign"] |= not zero(curvature_form(iota, iota, F) + einstein_form(iota, iota))
        dfo, dfi = F[:, :, 0, 1], F[:, :, 1, 1]
        note("d b(iota,iota) = curvature form", zero(curvature_form(iota, iota, F) + 1j * w12(dz, dfo) - 1j * w12(dv, dfi)))

        basis = np.array([du, dx[1], dx[2]])                         # H(u, x1, x2) du^2 with random derivatives
        H1, H2 = rng.integers(-5, 6, 3).astype(float), rng.integers(-5, 6, (3, 3)).astype(float)
        H2 = H2 + H2.T
        ll = np.outer(du, du)
        om, A, dA = fields(np.einsum('c,ab->cab', H1 @ basis, ll), np.einsum('cd,ab->cdab', basis.T @ H2 @ basis, ll))
        F = dA - dA.swapaxes(0, 1)
        psi = F[:, :, 0, 1]
        note("plane-fronted wave: o parallel, du ^ psi = 0, -i dzeta ^ psi = -(1/2) Lap H",
             zero(A @ o, w12(du, psi), (-1j * w12(dz, psi))[three.index((1, 2, 3))] + (H2[1, 1] + H2[2, 2]) / 2))
        wrong["plane-fronted wave with iota parallel"] |= not zero(A @ iota)
    for k, v in tests.items():
        report("A " + k, v)
    for k, v in wrong.items():
        report("A control: " + k + " is rejected", v)


def body(M, v, angle):                                               # moving Schwarzschild body, velocity v (sin angle, 0, cos angle)
    g = 1 / np.sqrt(1 - v * v)
    d = np.array([np.sin(angle), 0, np.cos(angle)])
    B = np.eye(4)
    B[0, 0] = g
    B[0, 1:] = B[1:, 0] = -g * v * d
    B[1:, 1:] += (g - 1) * np.outer(d, d)
    Bi = np.linalg.inv(B)

    def coframe(x):
        y = x @ B.T
        r = np.sqrt((y[..., 1:] ** 2).sum(-1))
        p = 1 + M / (2 * r)
        D = np.zeros(x.shape[:-1] + (4, 4))
        D[..., 0, 0] = (1 - M / (2 * r)) / p
        for i in (1, 2, 3):
            D[..., i, i] = p * p
        return Bi @ D @ B
    return coframe, g * M, g * M * v * d


def rotation_numeric(coframe, x, h=2e-3):
    th = coframe(x)
    d = np.zeros(x.shape[:-1] + (4, 4, 4))
    for m in range(4):
        e = np.zeros(4)
        e[m] = h
        d[..., m, :, :] = (8 * (coframe(x + e) - coframe(x - e)) - (coframe(x + 2 * e) - coframe(x - 2 * e))) / (12 * h)
    F = np.einsum('...man->...amn', d)
    F = np.einsum('aa,...amn->...amn', ETA, F - F.swapaxes(-1, -2))
    E = np.linalg.inv(th)
    T = np.einsum('...amn,...mb,...nc->...abc', F, E, E)
    W = .5 * (T + np.einsum('...bca->...abc', T) - np.einsum('...cab->...abc', T))
    return np.einsum('...abc,...cm->...abm', W, th)


def cut1(x):                                                         # smooth, 1 for |x| <= 1 and 0 for |x| >= 2
    x = abs(x)
    f, g = np.exp(-1 / np.clip(2 - x, 1e-12, 1)), np.exp(-1 / np.clip(x - 1, 1e-12, 1))
    return np.where(x <= 1, 1., np.where(x >= 2, 0., f / (f + g)))


def dcut1(x, h=1e-3):
    return (8 * (cut1(x + h) - cut1(x - h)) - (cut1(x + 2 * h) - cut1(x - 2 * h))) / (12 * h)


def grad(f, q, h=1e-3):
    return np.stack([(8 * (f(q + h * e) - f(q - h * e)) - (f(q + 2 * h * e) - f(q - 2 * h * e))) / (12 * h) for e in np.eye(3)], -1)


SLOPE, RHO1, RHO2 = .1, 1., 2.                                       # the slice tau = SLOPE (1 + |xi|^2)^(1/2) and the cut-offs


def time_of(q):
    return SLOPE * np.sqrt(1 + (q ** 2).sum(-1))


def pull(a, q):                                                      # one-form a[..., 4] restricted to the slice
    return a[..., 1:] + a[..., :1] * (SLOPE * q / np.sqrt(1 + (q ** 2).sum(-1))[..., None])


def wedge(a, b, c):
    return (a * np.cross(b, c)).sum(-1)


def arbitrary(q):                                                    # an arbitrary smooth spinor field
    a = np.exp(-.1 * (q ** 2).sum(-1))
    return np.stack([a * np.exp(1j * (.7 * q[..., 0] - .4 * q[..., 2] + .3)),
                     a * (.6 * np.sin(q[..., 1] + .5 * q[..., 2]) + .8j * np.cos(q[..., 0] * .9))], -1)


def chain(M, v, angle, n, wrong=False):
    """4 pi X, and the sum of the integrals of Steps 2 to 5 that remain when all terms called small and quadratic are left out"""
    coframe, energy, momentum = body(M, v, angle)
    X4 = 4 * np.pi * (energy + momentum[2])
    g1 = (np.arange(2 * n) + .5) / n - 1
    Q = np.stack(np.meshgrid(2 * RHO2 * g1, 2 * RHO2 * g1, 2.9 * RHO1 * g1, indexing='ij'), -1).reshape(-1, 3)
    cell = (2 * RHO2 / n) ** 2 * (2.9 * RHO1 / n)
    uu = lambda q: time_of(q) - q[..., 2]
    k1f = lambda q: cut1(uu(q) / RHO1)
    k2f = lambda q: cut1(np.sqrt(q[..., 0] ** 2 + q[..., 1] ** 2) / RHO2)
    zf = lambda q: q[..., 0] + 1j * q[..., 1]
    ff = lambda q: zf(q) * k2f(q) * dcut1(uu(q) / RHO1) / RHO1
    Q = Q[(k1f(Q) * k2f(Q) > 0) & ~((abs(uu(Q)) <= RHO1) & (np.hypot(Q[:, 0], Q[:, 1]) <= RHO2))]
    total = 0
    for q in np.array_split(Q, 12):
        def conn(q):
            A = spin_matrix(rotation_numeric(coframe, np.concatenate([time_of(q)[..., None], q], -1)))
            return np.stack([pull(A[..., p, r], q) for p in (0, 1) for r in (0, 1)], -1).reshape(q.shape[:-1] + (3, 2, 2))
        k1, dk2 = k1f(q), grad(k2f, q)
        dk, df = grad(k1f, q) * k2f(q)[:, None] + dk2 * k1[:, None], grad(ff, q)
        lam = M * arbitrary(q) + np.array([1, 0])
        dlam = M * np.stack([grad(lambda t, c=c: arbitrary(t)[..., c], q) for c in (0, 1)], -1)
        N = dlam + np.einsum('...mpr,...r->...mp', conn(q), lam)     # nabla lambda
        phi = lambda q: conn(q)[..., 0, 1]
        h = 2e-2
        J = np.stack([(phi(q + h * e) - phi(q - h * e)) * (8 / 12 / h) - (phi(q + 2 * h * e) - phi(q - 2 * h * e)) / (12 * h) for e in np.eye(3)], 1)
        c = J - J.swapaxes(1, 2)
        curl = np.stack([c[:, 1, 2], c[:, 2, 0], c[:, 0, 1]], -1)
        dx = [pull(np.broadcast_to(np.eye(4)[a], (len(q), 4)), q) for a in range(4)]
        dv, dzb = dx[0] + dx[3], dx[1] - 1j * dx[2]
        t = -1j * wedge(dk, dv, N[..., 0]) + 1j * (((zf(q) * k1)[:, None] * dk2) * curl).sum(-1)
        b = sum(wedge(df, dx[a], np.conj(1j * np.einsum('p,kmp->km', SL[a][1], N))) for a in range(4))
        t = t + (-1 if wrong else 1) * 1j * (1j * b - wedge(df, dzb, N[..., 0]))
        total += t.real.sum() * cell
    return X4, total


def part_b():
    lin, quad = {}, {}
    for n in (22, 30):
        r = []
        for M in (.04, .01):
            X4, t = chain(M, .5, 2.2, n)
            r.append((X4 - t) / M)
        quad[n] = (r[0] - r[1]) / .03
        lin[n] = (r[1] - .01 * quad[n]) / (X4 / M)
        print(f"        grid {n}: remainder/(4 pi X) = {lin[n]:+.2e} (first order, has to vanish) + {quad[n]:.3f} M^2/(4 pi X)", flush=True)
    report("B the part of first order vanishes with the grid", abs(lin[30]) < 5e-3 and abs(lin[30]) < .5 * abs(lin[22]))
    report("B the part of second order does not depend on the grid", all(.3 < quad[n] < .6 for n in quad))
    X4, t = chain(.01, .6, 0., 22, wrong=True)
    report("B control: with one wrong sign the chain is rejected", abs(X4 - t) > .3 * X4, f"error {abs(X4 - t) / X4:.0%}")


# ---------------------------------------------------------------- C: gradient energy in Fourier space, Gaussian of width R = 1, G = 1
def gradient(h, dt, k, lam0):                                        # sum_j |i k_j z + varpi_j lam0|^2 with z from the Witten equation
    D = [dt] + [1j * k[i] * h for i in range(3)]
    om = np.zeros((4, 4, 4), complex)
    for a, b, m in itertools.product(range(4), repeat=3):
        om[a, b, m] = (D[b][a, m] - D[a][b, m]) / 2
    A = spin_matrix(om)[1:] @ lam0
    z = 1j * np.einsum('i,ipq->pq', k, S[1:]) @ np.einsum('jpq,jq->p', S[1:], A) / (k @ k)
    return (abs(1j * np.outer(k, z) + A) ** 2).sum()


def part_c():
    x, w = np.polynomial.legendre.leggauss(400)
    up, dn = np.array([1, 0]), np.array([0, 1])
    integral = lambda f: math.sqrt(math.pi) / 2 / (4 * math.pi ** 2) * sum(b * f(np.array([math.sqrt(1 - c * c), 0, c])) for c, b in zip(x, w))
    potential = integral(lambda k: (4 * math.pi) ** 2)               # integral of |d phi|^2
    rows, err, wrong = [], [], []
    for v in (0., .5, .9, .99):
        g = 1 / math.sqrt(1 - v * v)
        ul = np.array([-g, 0, 0, g * v])

        def moving(kr):
            k = np.array([kr[0], kr[1], g * kr[2]])
            h = 8 * math.pi / (kr @ kr) * (ETA + 2 * np.outer(ul, ul))
            return gradient(h, -v * 1j * k[2] * h, k, up) / g
        W = integral(moving)
        closed = 1.5
        if v:
            closed = 1.5 + v / 6 - 2 * v * ((v - .5) / v ** 2 + (1 - v - (v - .5) * (1 - v * v) / v ** 2) * math.asin(v) / (v * math.sqrt(1 - v * v)))
        rhs = math.sqrt((1 - v) / (1 + v)) * closed * potential
        err.append(abs(W / rhs - 1))
        wrong.append(abs(W / (closed * potential) - 1))
        rows.append(f"{W * g ** 3 / (g * (1 + v)) ** 2:.3f}")
    report("C moving ball: Witten equation = Proposition 13.1", max(err) < 1e-5 and max(wrong) > .5, "gamma^3 W/X^2 = " + ", ".join(rows))

    e = np.array([0, 0, 1.])
    rng = np.random.default_rng(1)

    def shear(k, c=.25):                                             # the solution of the momentum constraint, first order
        V = -8 * math.pi / (k @ k) * (e - c * k * (k @ e) / (k @ k))
        return 1j * (np.outer(k, V) + np.outer(V, k) - 2 / 3 * np.eye(3) * (k @ V))
    ks = rng.normal(size=(5, 3))
    defect = lambda c: max(abs(1j * shear(k, c) @ k - 8 * math.pi * e).max() for k in ks)
    report("C ball of light: momentum constraint", defect(.25) < 1e-12 and defect(.5) > .1)

    def light(k, lam0):
        h = np.zeros((4, 4), complex)
        h[1:, 1:] = 8 * math.pi / (k @ k) * np.eye(3)
        d = np.zeros((4, 4), complex)
        d[1:, 1:] = -2 * shear(k)
        return gradient(h, d, k, lam0)
    witten = integral(lambda k: light(k, up)) / (4 * math.pi)
    other = integral(lambda k: light(k, dn)) / (4 * math.pi)
    shear2 = integral(lambda k: (abs(shear(k)) ** 2).sum()) / (16 * math.pi)
    r, wr = np.polynomial.legendre.leggauss(200)
    r, wr = 5 * (r + 1), 5 * wr
    self_energy = sum(b * 4 * math.pi * a * math.exp(-a * a / 2) / (2 * math.pi) ** 1.5 * math.erf(a / math.sqrt(2)) for a, b in zip(r, wr))
    constraint = shear2 - 1.5 * self_energy
    exact = 1 / (3 * math.sqrt(math.pi))
    report("C ball of light: (E-|P|) R/(G E^2) from the spinor and from the constraints",
           max(abs(witten - exact), abs(constraint - exact)) < 1e-5 and abs(other - exact) > 1,
           f"{witten:.6f}, {constraint:.6f}, exact {exact:.6f}; the other spinor {other:.3f}")


# ---------------------------------------------------------------- D: the table
def part_d():
    G, c, hb, sun = 6.6743e-11, 2.99792458e8, 1.054571817e-34, 1.989e30
    lp2 = hb * G / c ** 3
    theta = lambda L: 1 + abs(math.log(L))
    a = lambda L: theta(L) * lp2 / L ** 2
    one = lambda t: float(f"{t:.0e}")
    L = 1e-15
    ok = True
    for name, mass, R, table in (("proton", 1.6726e-27, L, (1e-39, 9e-39, 7)), ("hydrogen atom", 1.6735e-27, 5.3e-11, (2e-44, 3e-29, 4e5)),
                                 ("ball of water", 4.19e3, 1., (3e-24, 9e-9, 3e-15)), ("Sun", sun, 7e8, (2e-6, 5e9, 4e-33)),
                                 ("neutron star", 1.4 * sun, 1.2e4, (.2, 1, 5e-38))):
        X = G * mass / c ** 2
        row = (X / R, a(L) * (R / L) ** 2, a(L) * R / X)             # the quotients of Theorem 1 (a) and (b) for the fields of Corollary 2 (b)
        good_row = all(abs(one(t) / s - 1) < 1e-9 for t, s in zip(row, table))
        ok = ok and good_row
        print(f"        {name}: X/R {row[0]:.2g}, (a) {row[1]:.2g}, (b) {row[2]:.2g}")
    X = 3 * G * sun / c ** 2
    waves = a(L) / (X / 1e8) ** 2
    least = math.sqrt(a(.1)) * c ** 4 / G
    border = math.sqrt(L ** 4 / (theta(L) * lp2)), a(L) * 1e4 * c ** 2 / G
    print(f"        waves of 3 suns: {waves:.2g}; least energy in 1 m for wavelength 0.1 m: {least:.2g} J; border: {border[0]:.3g} m and {border[1]:.2g} kg")
    report("D table", ok and one(waves) == 5e-30 and one(least) == 4e10 and 9e3 < border[0] < 1.1e4 and one(border[1]) == 1e-7)
    report("D control: with L = 1e-10 m the table is rejected", one(a(1e-10) * 1e-10 / 1.24e-54) != 7)


for part in (part_d, part_c, part_a, part_b):
    part()
print("RESULT ALL CHECKS PASSED" if good else "RESULT NOT PASSED")
sys.exit(0 if good else 1)
