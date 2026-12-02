"""A slow, plain version of the round-paper net, used to check the C program.

It follows the definition word for word, with exact whole numbers and no
shortcuts at all: no remainder puzzles, no rows of 64, no fast roots.
If this and round_search.c print the same solutions, the C program's
shortcuts are doing no harm.

The power P can be changed. With P = 3 (cubes) there are many solutions of
every shape, which makes the comparison a real test. With P = 5 there are
only the known ones.

Usage
  python reference_net.py 3 2 300 1 40 20 20 20 20
  (P, e_min, e_max, k_min, k_max, c_depth, b_depth, n_depth, o_depth)
"""
import sys


def top(x, P):
    """Biggest whole number r with r^P <= x."""
    if x <= 0:
        return 0
    r = int(round(x ** (1.0 / P)))
    while r**P > x:
        r -= 1
    while (r + 1) ** P <= x:
        r += 1
    return r


def try_b(T, c, d, e, sign, b_depth, n_depth, P):
    """b near top(T). sign = +1 after an undershoot, -1 after an overshoot."""
    b_top = top(T, P)
    for i in range(0, b_depth + 1):               # below: L = T - b^P
        b = b_top - i
        if b < 1:
            break
        if b > c:
            continue
        L = T - b**P
        a = top(L, P)
        if a**P == L and a <= b:
            yield (sign * a, sign * b, c, d, e)
    for i in range(1, n_depth + 1):               # above: L = b^P - T
        b = b_top + i
        if b > c:
            break
        L = b**P - T
        a = top(L, P)
        if a**P == L and 1 <= a < b:
            yield (-sign * a, sign * b, c, d, e)


def net(e_min, e_max, k_min, k_max, c_depth, b_depth, n_depth, o_depth, P=5):
    for e in range(max(e_min, 2), e_max + 1):
        for k in range(k_min, min(k_max, e - 1) + 1):
            d = e - k
            R = e**P - d**P
            c_top = top(R, P)
            for j in range(0, c_depth + 1):       # undershoot: T = R - c^P
                c = c_top - j
                if c < 1:
                    break
                if c > d:
                    continue
                yield from try_b(R - c**P, c, d, e, +1, b_depth, n_depth, P)
            for j in range(1, o_depth + 1):       # overshoot: T = c^P - R
                c = c_top + j
                if c > d:
                    break
                yield from try_b(c**P - R, c, d, e, -1, b_depth, n_depth, P)


if __name__ == "__main__":
    P = int(sys.argv[1])
    args = [int(x) for x in sys.argv[2:10]]
    for s in sorted(set(net(*args, P=P))):
        assert s[0] ** P + s[1] ** P + s[2] ** P + s[3] ** P == s[4] ** P
        print(*s)
