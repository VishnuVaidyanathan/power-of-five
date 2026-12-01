"""Round-paper search for a^5 + b^5 + c^5 + d^5 = e^5.

The idea
  On "round paper" only the direction of a solution matters, and most of the
  shape is flat face: the biggest number takes almost everything, and the
  rest is small change. The same is true again for what is left over.

  So we peel one number at a time, each time taking a number close to the
  biggest that fits:

    d = e - k                      k = 1 .. k-max          (the face)
    c = top(R) - j                 j = 0 .. c-depth        R = e^5 - d^5
    b = top(T) - i                 i = 0 .. b-depth        T = R - c^5
    a = exact fifth root of what is left, if it has one

  top(x) is the biggest whole number whose fifth power fits in x.
  With --neg, the last number a may be negative (b sits just above top(T)).

  Small depths look only near the "poles" of the shape, and are very fast.
  Large depths look further from the poles, and are slower.
  This is a targeted search. It does not prove that nothing else exists.

How the arithmetic stays exact
  The numbers pass 10^24, too big for 64-bit whole numbers. Every quantity is
  tracked two ways: its last 64 bits (exact), and a long-float estimate of its
  size. The final leftover is small enough to be exact in 64 bits, and it is
  looked up in a table of fifth powers. Every match is then confirmed with
  exact whole numbers before it is printed.

Usage
  python round_search.py --e-max 100000 --k-max 100 --c-depth 8 --b-depth 4
  python round_search.py --e-max 15000 --k-max 80 --c-depth 450 --b-depth 2 --neg
"""
import argparse
import time

import numpy as np

LD = np.longdouble
A_MAX = 7000                      # 7000^5 still fits in 64 bits
TABLE = np.arange(A_MAX + 1, dtype=np.uint64) ** np.uint64(5)
TWO62 = LD(2) ** 62


def pow5(x):
    """Fifth power, keeping only the last 64 bits (wraps around on purpose)."""
    x2 = x * x
    return x2 * x2 * x


def top(est):
    """Biggest whole number whose fifth power fits in est (est is a long float)."""
    r = np.floor(np.power(np.maximum(est, 0), LD(0.2)))
    return r.astype(np.int64)


def lookup(left):
    """Is `left` a fifth power of some a <= A_MAX? Returns (yes/no, a)."""
    a = np.searchsorted(TABLE, left)
    a = np.minimum(a, A_MAX)
    return TABLE[a] == left, a


def search_chunk(e_lo, e_hi, k_max, c_depth, b_depth, neg, found):
    e_grid, k_grid = np.meshgrid(
        np.arange(e_lo, e_hi, dtype=np.int64),
        np.arange(1, k_max + 1, dtype=np.int64),
        indexing="ij",
    )
    keep = k_grid < e_grid
    e = e_grid[keep]
    k = k_grid[keep]
    d = e - k

    R_low = pow5(e.astype(np.uint64)) - pow5(d.astype(np.uint64))
    ef, kf = e.astype(LD), k.astype(LD)
    R_est = kf * (5 * ef**4 - 10 * ef**3 * kf + 10 * ef**2 * kf**2 - 5 * ef * kf**3 + kf**4)
    c_top = top(R_est)

    for j in range(-1, c_depth + 1):
        c = c_top - j
        ok_c = (c >= 1) & (c <= d)
        T_low = R_low - pow5(c.astype(np.uint64))
        T_est = R_est - c.astype(LD) ** 5
        small = T_est < TWO62
        # when T is small its last 64 bits are the whole number, so use that
        T_use = np.where(small, T_low.astype(LD), T_est)
        ok_c &= T_est > -1
        b_top = top(T_use)

        for i in range(-1, b_depth + 1):
            b = b_top - i
            ok_b = ok_c & (b >= 1) & (b <= c)
            b_low = pow5(b.astype(np.uint64))

            # a positive (or zero): leftover = T - b^5
            hit, a = lookup(T_low - b_low)
            hit &= ok_b & (a <= b)
            for idx in np.nonzero(hit)[0]:
                report(int(a[idx]), int(b[idx]), int(c[idx]), int(d[idx]), int(e[idx]), found)

            # a negative: b^5 - T = n^5, only for b just above top(T)
            if neg and i <= 0:
                hit, n = lookup(b_low - T_low)
                hit &= ok_b & (n >= 1) & (n < b)
                for idx in np.nonzero(hit)[0]:
                    report(-int(n[idx]), int(b[idx]), int(c[idx]), int(d[idx]), int(e[idx]), found)


def report(a, b, c, d, e, found):
    if a**5 + b**5 + c**5 + d**5 != e**5:
        return                      # a false match from the 64-bit shortcut
    key = (a, b, c, d, e)
    if key in found:
        return
    found.add(key)
    g = np.gcd.reduce([abs(a), b, c, d, e])
    kind = "primitive" if g == 1 else f"copy x{g}"
    first = f"({a})" if a < 0 else f"{a}"
    print(f"FOUND  {first}^5 + {b}^5 + {c}^5 + {d}^5 = {e}^5   k={e - d}   [{kind}]", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--e-min", type=int, default=2)
    ap.add_argument("--e-max", type=int, required=True)
    ap.add_argument("--k-max", type=int, default=100)
    ap.add_argument("--c-depth", type=int, default=8)
    ap.add_argument("--b-depth", type=int, default=4)
    ap.add_argument("--neg", action="store_true", help="allow a to be negative")
    ap.add_argument("--chunk", type=int, default=2000)
    args = ap.parse_args()

    start = time.time()
    found = set()
    with np.errstate(over="ignore", invalid="ignore"):
        for lo in range(args.e_min, args.e_max + 1, args.chunk):
            hi = min(lo + args.chunk, args.e_max + 1)
            search_chunk(lo, hi, args.k_max, args.c_depth, args.b_depth, args.neg, found)
    shapes = sum(1 for f in found if np.gcd.reduce([abs(f[0]), *f[1:]]) == 1)
    print(f"done: e {args.e_min}..{args.e_max}, k<={args.k_max}, c-depth {args.c_depth}, "
          f"b-depth {args.b_depth}, neg={args.neg}: {len(found)} found, "
          f"{shapes} different shapes, {time.time() - start:.0f} s")
