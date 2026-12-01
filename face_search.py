"""Face search for a^5 + b^5 + c^5 + d^5 = e^5.

The "face lens": in most near-solutions the biggest number d is close to e.
Write d = e - k with k small. Then the problem becomes

    a^5 + b^5 + c^5 = e^5 - (e - k)^5        (call the right side R)

so for each pair (e, k) we look for three numbers, not four.

How one (e, k) is searched
  1. Try each c from the biggest possible downwards.
  2. What is left, T = R - c^5, must be a sum of two fifth powers.
  3. Remainder puzzles (divide by 11, 31, 41) throw out most T at once.
  4. For the T that survive, every b is tested in one batch.

Numbers here are far too big for ordinary 64-bit arithmetic, so the batch
test works on the last 64 bits only, and every match is then confirmed
with exact whole numbers before it is reported.

Usage
  python face_search.py --e 144 --k 11
  python face_search.py --e-min 100 --e-max 200 --k-min 1 --k-max 30
  python face_search.py --e 14132 --k 64 --neg        (allow one negative)
"""
import argparse
import time

import numpy as np

MASK = (1 << 64) - 1
FILTER_PRIMES = (11, 31, 41)


def iroot5(n):
    """Largest whole number r with r^5 <= n (n >= 0)."""
    if n <= 0:
        return 0
    r = int(round(n ** 0.2))
    while r**5 > n:
        r -= 1
    while (r + 1) ** 5 <= n:
        r += 1
    return r


def two_sum_residues(p):
    """All remainders that x^5 + y^5 can leave when divided by p."""
    fifth = {pow(x, 5, p) for x in range(p)}
    return {(u + v) % p for u in fifth for v in fifth}


ALLOWED = {p: two_sum_residues(p) for p in FILTER_PRIMES}


class Table:
    """Fifth powers of 0..size, kept as their last 64 bits, sorted for lookup."""

    def __init__(self, size):
        self.size = size
        low = np.array([(x**5) & MASK for x in range(size + 1)], dtype=np.uint64)
        self.low = low
        self.order = np.argsort(low, kind="stable")
        self.sorted = low[self.order]

    def lookup(self, need):
        pos = np.searchsorted(self.sorted, need)
        pos = np.clip(pos, 0, len(self.sorted) - 1)
        hit = self.sorted[pos] == need
        return hit, self.order[pos]


def find_two(T, c, table, allow_negative):
    """Find a, b with a^5 + b^5 = T and |a| <= b <= c. Returns a list of (a, b)."""
    out = []
    if T < 0:
        return out
    for p in FILTER_PRIMES:
        if T % p not in ALLOWED[p]:
            return out
    t_low = np.uint64(T & MASK)
    top = iroot5(T)
    # both positive: b runs from about (T/2)^(1/5) up to T^(1/5)
    b_lo = max(1, iroot5(T // 2))
    b_hi = min(c, top)
    if b_hi >= b_lo:
        b = np.arange(b_lo, b_hi + 1)
        hit, a = table.lookup(t_low - table.low[b])
        for bi, ai in zip(b[hit].tolist(), a[hit].tolist()):
            if ai <= bi and ai**5 + bi**5 == T:
                out.append((ai, bi))
    if allow_negative and c > top:
        # a negative: T = b^5 - n^5, so b is above T^(1/5)
        b = np.arange(top + 1, c + 1)
        hit, n = table.lookup(table.low[b] - t_low)
        for bi, ni in zip(b[hit].tolist(), n[hit].tolist()):
            if 0 < ni < bi and bi**5 - ni**5 == T:
                out.append((-ni, bi))
    return out


def search_face(e, k, table, allow_negative=False):
    """All solutions with biggest number d = e - k."""
    d = e - k
    R = e**5 - d**5
    found = []
    c_hi = min(d, iroot5(R) if not allow_negative else d)
    c_lo = max(1, iroot5(R // 3))
    for c in range(c_hi, c_lo - 1, -1):
        for a, b in find_two(R - c**5, c, table, allow_negative):
            found.append((a, b, c, d, e))
    return found


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--e", type=int)
    ap.add_argument("--k", type=int)
    ap.add_argument("--e-min", type=int)
    ap.add_argument("--e-max", type=int)
    ap.add_argument("--k-min", type=int, default=1)
    ap.add_argument("--k-max", type=int, default=30)
    ap.add_argument("--neg", action="store_true", help="allow one negative number")
    args = ap.parse_args()

    e_lo, e_hi = (args.e, args.e) if args.e else (args.e_min, args.e_max)
    k_lo, k_hi = (args.k, args.k) if args.k else (args.k_min, args.k_max)

    start = time.time()
    table = Table(e_hi)
    faces = 0
    for e in range(e_lo, e_hi + 1):
        for k in range(k_lo, min(k_hi, e - 1) + 1):
            faces += 1
            for a, b, c, d, ee in search_face(e, k, table, args.neg):
                ok = a**5 + b**5 + c**5 + d**5 == ee**5
                first = f"({a})" if a < 0 else f"{a}"
                print(f"FOUND  {first}^5 + {b}^5 + {c}^5 + {d}^5 = {ee}^5   k={k}   exact={ok}")
    print(f"searched {faces} faces in {time.time() - start:.1f} s")
