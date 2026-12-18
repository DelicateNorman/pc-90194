"""Revision checks for (12), (13), and the outer limit of Section 7."""

import numpy as np
from scipy.linalg import expm
from scipy.special import zeta


def adj(a):
    return a.conj().T


def gen(a, r, u):
    def jump(b):
        h = adj(b) @ b
        return b @ u @ adj(b) - (u @ h + h @ u) / 2

    return (1 + r) * jump(a) + r * jump(adj(a))


def defect(a, r, u):
    return (1 + r) * a @ u - r * u @ a - np.trace(a @ u) * u


def ports(t, x, z, rng):
    # Local basis 0..10. Joint input at most 3+4=7 photons,
    # at most 8 after a single raising jump. No boundary is reached.
    d = 11
    a = np.diag(np.sqrt(np.arange(1, d)), 1)
    angle = np.arccos(np.sqrt(t))
    pair = np.kron(adj(a), a)
    rot = expm(angle * (pair - adj(pair)))

    def keep(u, v):
        s = rot @ np.kron(u, v) @ adj(rot)
        return s.reshape((d,) * 4).trace(axis1=1, axis2=3)

    f = rng.normal(size=(4, 3)) + 1j * rng.normal(size=(4, 3))
    s = np.pad(f @ adj(f), ((0, d - 4),) * 2)
    s /= np.trace(s)
    env = np.diag(np.pad((z / (1 + z)) ** np.arange(5), (0, d - 5)))
    env /= np.trace(env)
    g = keep(s, env)
    y = t * x + (1 - t) * z

    def size(u):
        return np.max(abs(u))

    # Keep the second generator even for a truncated thermal law.
    diff = gen(a, y, g) - keep(gen(a, x, s), env)
    boundary_g = keep(s, gen(a, z, env))
    main = np.sqrt(t) * keep(defect(a, x, s), env)
    boundary_q = np.sqrt(1 - t) * keep(s, defect(a, z, env))
    errors = [size(diff - boundary_g), size(defect(a, y, g) - main - boundary_q)]

    # At finite cutoff the last lowering link is missing, not balanced.
    k = 0.12
    ref = np.diag((y / (1 + y)) ** np.arange(d))
    ref /= ref.trace()
    mixture = (1 - k) * g + k * ref
    correction = k * (1 - k) * np.trace(a @ g) * (g - ref)
    centered = defect(a, y, mixture) - (1 - k) * (main + boundary_q)
    errors.append(size(centered - correction))
    assert max(errors) < 2e-12
    assert size(centered) > 1e-6
    if z > 0:
        assert min(size(diff), size(boundary_q)) > 1e-7
    else:
        assert max(size(diff), size(boundary_q)) < 2e-12
    return errors, [size(diff), size(boundary_q), size(centered)]


def selection(m):
    # Test only the cross-entropy limit, not optimality or entropy matching.
    # psi_n = i^n n^(-3/2) / sqrt(zeta(3)) for n>=1.
    x = 20.0
    alpha = 1 / (m + 1)
    c = (2 / 3) / zeta(3, 1)
    tail = c * zeta(3, m + 1)
    energy_tail = c * zeta(2, m + 1)
    t = 1 - tail
    n = np.arange(1, m + 1)
    v = np.r_[0, (1j ** n) * np.sqrt(c / n**3)]
    block = np.outer(v, v.conj())
    block[0, 0] = 1 / 3
    assert abs(block.trace() - t) < 1e-13
    a = np.array([1 / 3, 2 / 3])
    b = (a - [0, tail]) / t
    thermal = (x / (1 + x)) ** np.arange(m + 1) / (1 + x)
    ref = (1 - alpha) * block / t + alpha * np.diag(thermal)
    assert np.linalg.norm(block @ ref - ref @ block) > 1e-9
    p, u = np.linalg.eigh(ref)
    assert p.min() > 0
    inside = -np.diag(adj(u) @ block @ u).real @ np.log(p)
    assert inside <= t * (-b @ np.log(b) - np.log1p(-alpha)) + 1e-12
    outside = np.log1p(1 / x) * energy_tail + tail * np.log((1 + x) / alpha)
    return inside + outside + a @ np.log(a), tail * m**3


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("require assertions")
    rng = np.random.default_rng(2788)
    good, bad = [], []
    for z in (0.0, 0.35, 2.0):
        for t in (0.08, 0.5, 0.93):
            for x in (0.2, 2.0):
                e, b = ports(t, x, z, rng)
                good.append(e)
                if z:
                    bad.append(b)
    print(len(good), "two-port tests; max generator, raw, mixed errors:", np.max(good, 0))
    print(len(bad), "nonvacuum tests; min errors omitting corrections:", np.min(bad, 0))
    grid = [4, 8, 16, 32, 64, 128, 256]
    dist, wrong = np.array([selection(m) for m in grid]).T
    assert np.all(np.diff(dist) < 0) and 0 < dist[-1] < 0.005
    assert np.all(np.diff(wrong) > 0) and wrong[-1] > 50
    print("cutoffs:", grid)
    print("D for reference mixture:", dist)
    print("tail log-cost alone for exp(-m^3):", wrong)
