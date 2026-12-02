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

  Two more numbers may follow: mult and who.
    who = 1: d must be a multiple of mult
    who = 2: c must be a multiple of mult
    who = 3: a or b must be a multiple of 55, and b is searched completely,
             here by trying every single value, which is very slow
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


def signed_root(v, P):
    """The whole number y with y^P = v, or None."""
    y = top(abs(v), P)
    if y**P != abs(v):
        return None
    return y if v >= 0 else -y


def every_pair_55(T, c, d, e, sign, P):
    """Every x, y up to c in size with x^P + y^P = T, one a multiple of 55.

    Plain copies are left out, as in the C program: if e, d and c are all
    multiples of 5 (or all of 11), the whole solution is a smaller one
    multiplied up.
    """
    if all(v % 5 == 0 for v in (e, d, c)) or all(v % 11 == 0 for v in (e, d, c)):
        return
    for x in range(-c, c + 1):
        y = signed_root(T - x**P, P)
        if y is None or abs(y) > c or (x == 0 and y == 0):
            continue
        if x % 55 and y % 55:
            continue
        lo, hi = sorted((x, y), key=abs)
        if abs(lo) == abs(hi) and lo > hi:
            lo, hi = hi, lo
        yield (sign * lo, sign * hi, c, d, e)


def try_b(T, c, d, e, sign, b_depth, n_depth, P, who=0):
    """b near top(T). sign = +1 after an undershoot, -1 after an overshoot."""
    if who == 3:
        yield from every_pair_55(T, c, d, e, sign, P)
        return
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


def net(e_min, e_max, k_min, k_max, c_depth, b_depth, n_depth, o_depth,
        mult=0, who=0, P=5):
    for e in range(max(e_min, 2), e_max + 1):
        for k in range(k_min, min(k_max, e - 1) + 1):
            d = e - k
            if who == 1 and d % mult:
                continue
            R = e**P - d**P
            c_top = top(R, P)
            for j in range(0, c_depth + 1):       # undershoot: T = R - c^P
                c = c_top - j
                if c < 1:
                    break
                if c > d:
                    continue
                if who == 2 and c % mult:
                    continue
                yield from try_b(R - c**P, c, d, e, +1, b_depth, n_depth, P, who)
            for j in range(1, o_depth + 1):       # overshoot: T = c^P - R
                c = c_top + j
                if c > d:
                    break
                if who == 2 and c % mult:
                    continue
                yield from try_b(c**P - R, c, d, e, -1, b_depth, n_depth, P, who)


if __name__ == "__main__":
    P = int(sys.argv[1])
    args = [int(x) for x in sys.argv[2:12]]
    for s in sorted(set(net(*args, P=P))):
        assert s[0] ** P + s[1] ** P + s[2] ** P + s[3] ** P == s[4] ** P
        print(*s)
