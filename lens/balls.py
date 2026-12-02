"""Ball search: complete search for one e, organised by the total S = a+b+c+d.

Every whole point (u, v, w) of every ball with total S is one set of four
numbers with sum S. So this walks all a <= b <= c, sets d = S - a - b - c,
and tests the fifth powers. S - e must be a multiple of 30.
Usage: python balls.py 144
"""
import sys, time

def search(e):
    e5 = e ** 5
    tested = 0
    found = []
    for S in range(e + 30, int(4 ** 0.8 * e) + 1, 30):
        for a in range(1, S // 4 + 1):
            a5 = a ** 5
            for b in range(a, (S - a) // 3 + 1):
                ab5 = a5 + b ** 5
                if ab5 >= e5:
                    break
                for c in range(b, (S - a - b) // 2 + 1):
                    d = S - a - b - c
                    tested += 1
                    if ab5 + c ** 5 + d ** 5 == e5:
                        found.append((a, b, c, d))
    return tested, found

if __name__ == "__main__":
    for e in map(int, sys.argv[1:]):
        t = time.time()
        n, f = search(e)
        print(f"e = {e}: {n:,} points tested, {time.time()-t:.1f} s, found {f}")
