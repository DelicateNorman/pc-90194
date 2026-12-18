"""Independent matrix diagnostics. Small matrices only; no optimization."""

import numpy as np
from math import comb
from scipy.linalg import eigh

rng = np.random.default_rng(194)


def loss(d, t):
    ks = []
    for h in range(d):
        k = np.zeros((d, d))
        for i in range(h, d):
            k[i - h, i] = np.sqrt(comb(i, h) * (1 - t) ** h * t ** (i - h))
        ks.append(k)
    return ks


def channel(ks, m):
    return sum(k @ m @ k.conj().T for k in ks)


def expect(rho, a):
    return np.trace(rho @ a)


def adj(a):
    return a.conj().T


def energy(rho, a):
    return expect(rho, adj(a) @ a).real - abs(expect(rho, a)) ** 2


def generator(rho, a, x):
    def d(b):
        z = adj(b) @ b
        return b @ rho @ adj(b) - (z @ rho + rho @ z) / 2

    return (x + 1) * d(a) + x * d(adj(a))


def q(rho, a, x):
    b = a - expect(rho, a) * np.eye(len(a))
    return (x + 1) * b @ rho - x * rho @ b


def metrics(rho, a, x):
    p, u = eigh(rho)
    assert p.min() > 0
    h = np.log1p(1 / x)
    b = adj(u) @ a @ u - expect(rho, a) * np.eye(len(a))
    freq = (np.log(p[:, None]) - np.log(p[None, :])) / h
    k = (x + 1) * p[None, :] - x * p[:, None]
    norm = np.sum((1 - freq) * k * abs(b) ** 2)
    positive = np.sum(np.where(freq <= 1, (1 - freq) * k, 0) * abs(b) ** 2)
    log = -(u * np.log(p)) @ adj(u)
    # A truncation boundary term for the top level is essential.
    correction = x * len(a) * rho[-1, -1].real
    signed = energy(rho, a) - x + correction
    production = expect(generator(rho, a, x), log).real / h
    assert signed <= np.sqrt(positive * (x + 1) * (1 + energy(rho, a))) + 1e-10
    return abs(norm - signed - production), abs(norm - energy(rho, a) + x - production)


def sample(d):
    z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    z = z @ adj(z) + np.eye(d)
    return z / np.trace(z)


def trial(d, t, x):
    a = np.diag(np.sqrt(np.arange(1, d)), 1)
    m = sample(d)
    norm, bad = metrics(m, a, x)
    # Empty upper two levels avoid cutoff effects on the covariance identities.
    p = np.zeros_like(m)
    p[:-2, :-2] = sample(d - 2)
    ks = loss(d, t)
    g = channel(ks, p)
    y = t * x
    r = np.diag((y / (1 + y)) ** np.arange(d))
    r = r / r.trace()
    # Use g alone in the exact centered defect identity, because a truncated
    # thermal state still satisfies lowering balance, but not the full CCR.
    raw = q(g, a, y) - np.sqrt(t) * channel(ks, q(p, a, x))
    k = 0.011
    out = (1 - k) * g + k * r
    err = (
        q(out, a, y)
        - (1 - k) * np.sqrt(t) * channel(ks, q(p, a, x))
        - k * (1 - k) * expect(g, a) * (g - r)
    )
    cov = generator(g, a, y) - channel(ks, generator(p, a, x))
    return norm, bad, np.max(abs(raw)), np.max(abs(err)), np.max(abs(cov))


def two_modes():
    # Entangled rank two input on a subspace with exactly two photons.
    u = np.eye(9)[:, [2, 4, 6]]
    v = u @ np.array([[1, 0], [0, 1], [1j, 0]]) @ np.diag([2 ** (-0.5), 1])
    p = (v * np.array([0.7, 0.3])) @ adj(v)

    def S(m):
        w = np.linalg.eigvalsh(m)
        assert w.min() > -1e-10 and abs(w.sum() - 1) < 1e-10
        w = w[w > 1e-13]
        return -w @ np.log(w)

    def g(x):
        return np.log1p(x) + x * np.log1p(1 / x)

    from scipy.optimize import brentq

    x = brentq(lambda z: 2 * g(z) - S(p), 1e-7, 1)
    vals = []
    for t in (0.1, 0.35, 0.5, 0.9):
        ks = loss(3, t)
        out = channel([np.kron(a, b) for a in ks for b in ks], p)
        # Two kept photons: original spectrum; one: I/2; zero: vacuum.
        probs = np.array(
            [0.7 * t * t, 0.3 * t * t, t * (1 - t), t * (1 - t), (1 - t) ** 2]
        )
        assert abs(S(out) + probs @ np.log(probs)) < 1e-11
        vals.append(float(S(out) - 2 * g(t * x)))
    assert min(vals) > 0
    print("rank two, two-mode finite-photon gaps (nats)", vals)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("require assertions")
    e = np.array(
        [
            trial(d, t, x)
            for d in (5, 8, 10)
            for t in (0.05, 0.42, 0.7, 0.96)
            for x in (0.04, 0.5, 3)
        ]
    )
    assert np.max(e[:, [0, 2, 3, 4]]) < 1e-9
    assert np.min(e[:, 1]) > 1e-6
    print(
        len(e),
        "trials: production, raw and replaced defect and covariance maximum errors",
        np.max(e[:, [0, 2, 3, 4]], axis=0),
    )
    print("minimum error when ignoring boundary term", np.min(e[:, 1]))
    two_modes()
