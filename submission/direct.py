"""Compare direct finite layouts with the area counter. Use toy margins."""

from collections import Counter
from itertools import product
from frame import frame


def pieces(n, w, cut, a, K):
    got = Counter()
    missed = 0

    def visit(x, y, p):
        nonlocal missed
        d = min(x + 1, y + 1, n - x - p + 1, n - y - p + 1)
        z = max(0, w - (x + p - 1), w - (y + p - 1), x - (n - w - 2), y - (n - w - 2))
        if min(d, z) ** 2 >= a * a * p**K:
            got[p] += 1
            return
        if p == cut:
            if z > 0:
                missed += 1
            return
        h = p // 2
        for i, j in product((0, h), repeat=2):
            visit(x + i, y + j, h)

    visit(0, 0, n)
    return got, missed


cases = bad = 0
for n in (32, 64, 128, 256):
    for w in (n // 8, n // 4, n // 4 + 1):
        for cut, a, K in product((2, 4, 8), (1, 2), (2, 3, 4)):
            actual, _ = pieces(n, w, cut, a, K)
            assert actual == Counter(dict(frame(n, w, cut, a, K)))
            cases += 1
            # A one-site shift in the margin should be detected by some cases.
            bad += actual != Counter(dict(frame(n, w + 1, cut, a, K)))
assert bad
print("layouts:", cases, "changed margins detected:", bad)
