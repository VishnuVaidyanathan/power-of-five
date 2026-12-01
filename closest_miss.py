"""For each e, find the four positive numbers a <= b <= c <= d < e whose
fifth powers add up closest to e^5.

Method: make every two-number sum x^5 + y^5, sort them, and for each such
sum look up the best partner sum. That is "meet in the middle".

Usage:  python closest_miss.py 80 180
Prints: e, [a, b, c, d], gap, gap/e      (gap = a^5+b^5+c^5+d^5 - e^5)

Limit: e must stay below 6000, so that the sums fit in 64-bit whole numbers.
"""
import sys
import numpy as np


def closest(e):
    n = np.arange(1, e, dtype=np.int64)
    p = n**5
    i, j = np.triu_indices(len(n))
    s = p[i] + p[j]
    order = np.argsort(s, kind="stable")
    ss, ii, jj = s[order], i[order], j[order]
    target = e**5 - ss
    pos = np.searchsorted(ss, target)
    best = None
    for cand in (pos - 1, pos):
        cand = np.clip(cand, 0, len(ss) - 1)
        diff = np.abs(ss[cand] - target)
        m = int(np.argmin(diff))
        if best is None or int(diff[m]) < best[0]:
            best = (int(diff[m]), m, int(cand[m]))
    _, m, q = best
    four = sorted(int(x) for x in (n[ii[m]], n[jj[m]], n[ii[q]], n[jj[q]]))
    gap = sum(x**5 for x in four) - e**5
    return four, gap


if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    assert hi < 6000, "e must stay below 6000"
    for e in range(lo, hi + 1):
        four, gap = closest(e)
        print(e, four, gap, round(abs(gap) / e, 2))
