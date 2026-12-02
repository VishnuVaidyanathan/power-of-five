"""Line-and-circle lens: a complete search for one e.

A pair (a, b) is kept as a dot:  s = a + b  (a line),  R = a^2 + b^2  (a circle).
Its weight is  a^5 + b^5 = s (5 R^2 - s^4) / 4.
Four fifth powers make e^5 when two dots have weights that add up to e^5:

        s1 (5 R1^2 - s1^4) + s2 (5 R2^2 - s2^4) = 4 e^5

For fixed e, s1, s2 this is an oval   s1 R1^2 + s2 R2^2 = N,   5 N = 4 e^5 + s1^5 + s2^5.

Three tests, in order:
  1. remainder test   s1 + s2 - e is a multiple of 30, and 5 divides 4 e^5 + s1^5 + s2^5
  2. oval test        for every odd prime p that divides s2 (but not s1 or N),
                      N * s1 must be a square mod p; the same with s1 and s2 swapped.
                      If it fails, the oval has no whole points at all.
  3. cut test         walk the true pairs on line s1, solve for R2, and ask that
                      line s2 cuts circle R2 at whole points (2 R2 - s2^2 a square).

Usage:  python dots.py 144        (positive numbers only; complete for that e)
"""
import sys
from math import isqrt


def small_primes(n):
    s = bytearray([1]) * (n + 1)
    out = []
    for p in range(3, n + 1, 2):
        if s[p]:
            out.append(p)
            for q in range(p * p, n + 1, 2 * p):
                s[q] = 0
    return out


def oval_ok(s1, s2, N, primes):
    for u, v in ((s1, s2), (s2, s1)):
        m = v
        while m % 2 == 0:
            m //= 2
        for p in primes:
            if p * p > m:
                break
            if m % p == 0:
                m //= p
                odd = True
                while m % p == 0:
                    m //= p
                    odd = not odd
                if odd and u % p and N % p and pow(N * u % p, (p - 1) // 2, p) != 1:
                    return False
        if m > 2 and u % m and N % m and pow(N * u % m, (m - 1) // 2, m) != 1:
            return False
    return True


def search(e, use_oval_test=True):
    top = int(16 ** 0.2 * e) + 1
    primes = small_primes(isqrt(top) + 1)
    count = {"sum pairs": 0, "pass remainder test": 0, "pass oval test": 0,
             "pairs walked": 0, "whole point on oval": 0}
    found = set()
    for s1 in range(2, top + 1):
        for s2 in range(s1, top + 1):
            count["sum pairs"] += 1
            if (s1 + s2 - e) % 30:
                continue
            N5 = 4 * e ** 5 + s1 ** 5 + s2 ** 5
            if N5 % 5:
                continue
            N = N5 // 5
            count["pass remainder test"] += 1
            if use_oval_test and not oval_ok(s1, s2, N, primes):
                continue
            count["pass oval test"] += 1
            for d in range(s1 % 2, s1, 2):
                R1 = (s1 * s1 + d * d) // 2
                r = N - s1 * R1 * R1
                if r <= 0:
                    break
                count["pairs walked"] += 1
                if r % s2:
                    continue
                R2 = isqrt(r // s2)
                if R2 * R2 != r // s2:
                    continue
                count["whole point on oval"] += 1
                w = 2 * R2 - s2 * s2
                if w >= 0 and isqrt(w) ** 2 == w and isqrt(w) < s2:
                    d2 = isqrt(w)
                    found.add(tuple(sorted(((s1 - d) // 2, (s1 + d) // 2,
                                            (s2 - d2) // 2, (s2 + d2) // 2))))
    return count, found


if __name__ == "__main__":
    for e in map(int, sys.argv[1:]):
        for flag in (False, True):
            count, found = search(e, flag)
            print(f"e = {e}   oval test {'on' if flag else 'off'}")
            for k, v in count.items():
                print(f"   {k:22} {v:,}")
            for f in sorted(found):
                assert sum(x ** 5 for x in f) == e ** 5
                print("   SOLUTION", f)
