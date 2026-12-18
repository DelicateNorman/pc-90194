"""Check the strict comparison, not just the minimized value."""

from itertools import product
import mpmath as mp

mp.mp.dps = 105


def mean(u, v):
    if u == v:
        return u
    lo, hi = sorted((u, v))
    return (hi - lo) / mp.log1p((hi - lo) / lo)


def b(t):
    return t / mp.tanh(t) if t else mp.mpf(1)


def f2(t):
    return (t / mp.sinh(t)) ** 2 if t else mp.mpf(1)


def aux(X, Y):
    if abs(X) == abs(Y):
        s = f2(Y)
        return s * (b(Y) - 1) / (b(Y) - s)
    return (f2(Y) - f2(X)) / (2 * (b(X) - b(Y)))


def test():
    n = side = wrong = scale = 0
    residual = mp.mpf(0)
    for r, v in product(
        map(mp.mpf, ["1e-6", ".03", ".5", "1", "3", "1000"]),
        map(
            mp.mpf,
            [
                "-40",
                "-3",
                "-1",
                "-.99999999",
                "-.1",
                "0",
                ".99999999",
                "1",
                "1.00000001",
                "5",
                "40",
            ],
        ),
    ):
        h = mp.log1p(1 / r)
        X = h * v / 2
        Y = -h / 2
        p, q = mp.exp(2 * X), mp.mpf(1)
        m = mean(p, q)
        norm = h * mean(r * p, (r + 1) * q)
        e = aux(X, Y)
        assert e > 0

        def Q(u):
            return (
                p * (1 - u) ** 2
                + q * (1 + u) ** 2
                + h * m * (r * (1 + u) ** 2 + (r + 1) * (1 - u) ** 2)
            ) / 4 + m * e * u * u

        # Recover minimizer from three independent evaluations of the quadratic.
        den = (Q(1) + Q(-1)) / 2 - Q(0)
        chi = (Q(-1) - Q(1)) / (4 * den)
        assert den >= m
        if abs(Q(chi) * h / norm - 1) > mp.mpf("1e-5"):
            scale += 1
        residual = max(
            residual, abs(Q(chi) / norm - 1), abs(chi - (X - Y) / (b(X) + b(Y) + 2 * e))
        )
        assert abs(norm * (1 - v) - ((r + 1) * q - r * p)) < mp.mpf("1e-90") * max(
            1, r * p
        )
        n += 1
        if v > 1:
            continue
        assert 1 - chi >= 1 - mp.tanh(h / 2)
        for lam, z in product(
            map(mp.mpf, ["1e-4", ".25", ".9", ".9999"]), map(mp.mpf, ["0", "1", "50"])
        ):
            gap = h * (1 - lam) * (z + 1) / (4 * lam)
            delta = min(1, gap) * (1 - mp.tanh(h / 2)) ** 2 / (2 * h * (r + 1))
            best = den * gap * m / (den + gap * m) * (1 - chi) ** 2
            assert best > delta * norm
            if den * gap * m / (den + gap * m) * (1 + chi) ** 2 < delta * norm:
                wrong += 1
            side += 1
    assert scale == n and wrong and residual < mp.mpf("1e-78")
    print(scale, "missing normalization controls detected")
    print(
        n,
        "weights;",
        side,
        "strict improvements;",
        wrong,
        "wrong-sign controls detected",
    )
    print("peak relative minimum / absolute slope residual:", mp.nstr(residual, 5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    test()
