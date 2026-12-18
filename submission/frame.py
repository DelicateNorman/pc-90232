"""Count maximal children without enumerating sites of a large tile."""

from functools import cache
from math import isqrt


def root(x):
    return 1 + isqrt(x - 1)


def eligible(n, w, p, dist):
    # Number of allowable coordinate intervals. Distance on integer sites.
    lo = (dist - 1 + p - 1) // p
    hi = n // p - 1 - lo
    all1 = max(0, hi - lo + 1)
    # Exclude squares that meet the closed (dist-1) enlargement of the hole.
    i = max(lo, (w - dist + 1) // p)
    j = min(hi, (n - w - 2 + dist - 1) // p)
    bad = max(0, j - i + 1)
    return all1**2 - bad**2


def frame(n, w, cut, a, K):
    # Passing a test implies passing at every descendant.
    p = n
    parent = 0
    while p >= cut:
        dist = root(a * a * p**K)
        count = eligible(n, w, p, dist)
        assert count >= 4 * parent
        if count > 4 * parent:
            yield p, count - 4 * parent
        parent = count
        p //= 2


def run(k, K):
    a = 1000 * k**3
    cut = k**16

    @cache
    def solve(n):
        w = root(a * a * n)
        side = n - 2 * w - 1
        assert side >= n // 2 and side % 2 == 1
        raw = n * n - side * side
        left = raw
        depth = 1
        for p, m in frame(n, w, cut, a, K):
            assert p < n
            weight, d = solve(p)
            raw -= m * p * p
            left -= m * (p * p - weight)
            depth = max(depth, d + 1)
        assert 0 <= raw <= left <= n * n
        # Equation (6) without floating-point exponents.
        assert (2 * left) ** (2 * (K - 1)) >= n ** (3 * K - 4)
        return left, depth

    area, depth = solve(2**k)
    print("k, K, depth, forced-area bit length:", k, K, depth, area.bit_length())


if __name__ == "__main__":
    for K in (2, 3, 4):
        run(768, K)
