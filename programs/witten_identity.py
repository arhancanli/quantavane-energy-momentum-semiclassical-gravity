#!/usr/bin/env python3
"""Witten's identity, equation (2.1) of "Energy and momentum of isolated systems in semiclassical gravity", at a point.

    div v = |nabla lam|^2 - |D lam|^2 + (1/2) G(n, Y),   v^i = Re < lam, nabla_i lam - sigma_i D lam >,   D = sigma_i nabla_i .

The space-time metric is given by a random coframe theta^a = Theta^a_mu dx^mu with random first and second derivatives and with
theta^0 proportional to d tau, so that e_1, e_2, e_3 are tangent to the slice tau = const. The slice has a random extrinsic
curvature. Connection, curvature and all derivatives are computed algebraically from the derivatives of Theta (no difference quotients).

Also tested: the current Y(lam) is differentiated correctly by the spin connection, and the Ricci tensor is symmetric.
Controls that have to be rejected: the opposite sign of the momentum density, and the factor 1/4 in place of 1/2.
Requires numpy. Prints one line that begins with RESULT and ends with exit code 1 if a check fails.
"""
import sys

import numpy as np

SIG = np.array([[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)   # sigma^0 = 1, sigma^i
ETA = np.array([-1.0, 1, 1, 1])
EPS = np.zeros((3, 3, 3))
for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPS[i, j, k], EPS[j, i, k] = 1, -1


def prod(spec, a, b):
    """Product of two functions given by (value, gradient); the gradient has one more index at the end."""
    left, out = spec.split("->")
    x, y = left.split(",")
    return (np.einsum(spec, a[0], b[0]),
            np.einsum(f"{x}Z,{y}->{out}Z", a[1], b[0]) + np.einsum(f"{x},{y}Z->{out}Z", a[0], b[1]))


def linear(op, a):
    return op(a[0]), op(a[1])


def add(a, b, c=1.0):
    return a[0] + c * b[0], a[1] + c * b[1]


def conj(a):
    return a[0].conj(), a[1].conj()


def sample(rng):
    th0 = np.eye(4) + 0.2 * rng.uniform(-1, 1, size=(4, 4))
    th1 = rng.normal(size=(4, 4, 4))                              # th1[a, nu, mu] = d_mu Theta^a_nu
    th2 = rng.normal(size=(4, 4, 4, 4))
    th2 = th2 + th2.transpose(0, 1, 3, 2)
    for t in (th0, th1, th2):
        t[0, 1:] = 0                                              # theta^0 has only a d tau component, everywhere
    frame0 = np.linalg.inv(th0)                                   # frame0[mu, a] = e_a^mu
    frame = (frame0, -np.einsum("ma,anZ,nb->mbZ", frame0, th1, frame0))
    dth = (th1.transpose(0, 2, 1), th2.transpose(0, 2, 1, 3))     # dth[a, mu, nu] = d_mu Theta^a_nu
    dth = add(dth, linear(lambda t: np.swapaxes(t, 1, 2), dth), -1)
    c = prod("anc,nd->acd", prod("amn,mc->anc", dth, frame), frame)   # c[a, b, c] = d theta^a (e_b, e_c)
    low = linear(lambda t: np.einsum("a...,a->a...", t, ETA), c)
    w = add(add(low, linear(lambda t: np.moveaxis(t, 2, 0), low)), linear(lambda t: np.moveaxis(t, 0, 2), low), -1)
    w = (w[0] / 2, w[1] / 2)                                      # w[a, b, c] = g(nabla_{e_c} e_b, e_a)
    assert np.abs(w[0] + w[0].transpose(1, 0, 2)).max() < 1e-10 * np.abs(w[0]).max()

    def spin(t):
        boost = 0.5 * np.einsum("ic...,iAB->cAB...", t[1:, 0], SIG[1:])
        turn = 0.25j * np.einsum("ijk,ijc...,kAB->cAB...", EPS, t[1:, 1:], SIG[1:])
        return boost + turn

    om = linear(spin, w)                                          # nabla_{e_c} lam = e_c(lam) + om[c] lam
    lam0 = rng.normal(size=2) + 1j * rng.normal(size=2)
    lam1 = rng.normal(size=(2, 4)) + 1j * rng.normal(size=(2, 4))
    lam2 = rng.normal(size=(2, 4, 4)) + 1j * rng.normal(size=(2, 4, 4))
    lam2 = lam2 + lam2.transpose(0, 2, 1)
    lam = (lam0, lam1)
    der = add(prod("mc,Am->cA", frame, (lam1, lam2)), prod("cAB,B->cA", om, lam))

    # The current Y^a = < lam, sigma^a lam >
    y = np.einsum("A,aAB,B->a", lam0.conj(), SIG, lam0).real
    dy = 2 * np.einsum("mc,A,aAB,Bm->ca", frame0, lam0.conj(), SIG, lam1).real
    up = w[0] * ETA[:, None, None]                                # up[a, b, c]: first index raised
    current = np.abs(dy + np.einsum("abc,b->ca", up, y) - 2 * np.einsum("A,aAB,cB->ca", lam0.conj(), SIG, der[0]).real).max()

    # Left side
    space = (der[0][1:], der[1][1:])
    dirac = linear(lambda t: np.einsum("iAB,iB...->A...", SIG[1:], t), space)
    flux = add(space, linear(lambda t: np.einsum("iAB,B...->iA...", SIG[1:], t), dirac), -1)
    v = prod("A,iA->i", conj(lam), flux)
    div = np.einsum("mi,im->", frame0[:, 1:], v[1].real) + np.einsum("j,iji->", v[0].real, w[0][1:, 1:, 1:])

    # Curvature: riem[a, b, c, d] = R^a_b(e_c, e_d)
    dup = np.einsum("a,abdm,mc->abcd", ETA, w[1], frame0)         # e_c ( omega^a_b (e_d) )
    riem = dup - dup.transpose(0, 1, 3, 2) + np.einsum("abf,fcd->abcd", up, c[0])
    riem += np.einsum("afc,fbd->abcd", up, up) - np.einsum("afd,fbc->abcd", up, up)
    ric = np.einsum("abad->bd", riem)
    ein = ric - 0.5 * np.diag(ETA) * np.einsum("bb,b->", ric, ETA)
    grad2, dirac2 = np.sum(np.abs(space[0]) ** 2), np.sum(np.abs(dirac[0]) ** 2)
    energy, momentum = ein[0, 0] * y[0], ein[0, 1:] @ y[1:]
    return dict(identity=abs(div - (grad2 - dirac2 + 0.5 * (energy + momentum))), current=current, ricci=np.abs(ric - ric.T).max(),
                sign=abs(div - (grad2 - dirac2 + 0.5 * (energy - momentum))), factor=abs(div - (grad2 - dirac2 + 0.25 * (energy + momentum))),
                size=abs(div) + grad2 + dirac2 + abs(energy) + abs(momentum))


def main():
    rng = np.random.default_rng(11)
    runs = [sample(rng) for _ in range(200)]
    rel = {key: [r[key] / r["size"] for r in runs] for key in ("identity", "current", "ricci", "sign", "factor")}
    worst = {key: max(rel[key]) for key in ("identity", "current", "ricci")}
    controls = {key: float(np.median(rel[key])) for key in ("sign", "factor")}
    print("largest relative errors:", ", ".join(f"{k} {x:.1e}" for k, x in worst.items()))
    print("controls, median relative error:", ", ".join(f"{k} {x:.2f}" for k, x in controls.items()))
    good = all(x < 1e-9 for x in worst.values()) and all(x > 1e-2 for x in controls.values())
    print("RESULT ALL CHECKS PASSED" if good else "RESULT NOT PASSED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
