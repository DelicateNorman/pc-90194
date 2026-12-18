"""Stress-test the three-premise implication with independent finite maps."""

import numpy as np

rng = np.random.default_rng(21994)


def logmean(p, q):
    hi, lo = np.maximum(p, q), np.minimum(p, q)
    z = (hi - lo) / lo
    return lo * np.divide(z, np.log1p(z), out=np.ones_like(lo), where=z > 0)


def weights(k, r):
    vals = np.exp(rng.uniform(-6, 2, k))
    vals /= vals.sum()
    p, q = np.broadcast_arrays(vals[:, None], vals[None, :])
    h = np.log1p(1 / r)
    H = h * logmean(p, q)
    F = h * logmean(r * p, (r + 1) * q)
    plus = r * p <= (r + 1) * q
    # Matrices below act on all off-diagonal entries, hence preserve centering.
    return [a[~np.eye(k, dtype=bool)] for a in (p, q, H, F, plus)]


def sqnorm(M, wi, wo):
    s = np.linalg.svd(np.sqrt(wi)[:, None] * M / np.sqrt(wo), compute_uv=False)
    return s[0] ** 2


def trial(x, z, t):
    y = t * x + (1 - t) * z
    h = np.log1p(1 / x)
    delta = (
        min(1, h * (1 - t) * (1 + z) / (4 * t))
        * (1 - np.tanh(h / 2)) ** 2
        / (2 * (1 + x) * h)
    )
    P, Q, A, F, J = weights(4, x)
    p, q, B, G, _ = weights(3, y)
    M = rng.normal(size=(len(A), len(B))) + 1j * rng.normal(size=(len(A), len(B)))
    m = max(sqnorm(M, P, p), sqnorm(M, Q, q), sqnorm(M, A, t * B))
    return sqnorm(M / np.sqrt(m), F * (1 + delta * J), G)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    vals = [
        trial(x, z, t)
        for x in (0.01, 0.1, 1, 10)
        for z in (0, 0.3, 3)
        for t in (0.03, 0.25, 0.8, 0.99)
        for _ in range(20)
    ]
    print(len(vals), "maps, largest squared norm after the improvement", max(vals))
    assert max(vals) < 1 + 1e-11
    # One off-diagonal entry at high positive frequency (x=1, t=1/2, z=0).
    c = 2 * np.log(2) / np.log(3)

    def ratio(R):
        return (
            (1 - np.exp(-R))
            / (1 - np.exp(-c * R))
            * np.log(2)
            / np.log(3)
            * (1 - 2 * np.exp(-c * R))
            / (0.5 - 1.5 * np.exp(-R))
            * (R - np.log(3))
            / (c * R - np.log(2))
        )

    a = [ratio(r) for r in (10, 100, 1000, 100000)]
    assert 0 < a[0] < a[1] < a[2] < a[3] < 1 and a[-1] > 0.99999
    print("obstruction to uniform two-sided improvement:", [float(x) for x in a])
