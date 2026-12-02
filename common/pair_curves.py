"""The pair lens, taken one step further in the style of Elkies.

Write the four numbers as two pairs, each by its sum and difference:
    a, b = (s + m)/2, (s - m)/2          c, d = (u + n)/2, (u - n)/2
Then
    s(s^4 + 10 s^2 m^2 + 5 m^4) + u(u^4 + 10 u^2 n^2 + 5 n^4) = 16 e^5.

Hold s, u and e fixed. With N = n^2 this is a quadratic in N, and it has a
fraction answer exactly when
    w^2 = A m^4 + B m^2 + D                         (an elliptic curve in m, w)
Each fraction point (m, w) on that curve gives fractions a, b and a fraction
N. One demand is left: N must be a perfect square, so that c and d exist.

This script starts from a known solution, makes new fraction points on its
curve, and checks that last demand on each.

New points are made with the "parabola trick": a parabola w = p m^2 + q m + r
through three known points meets the curve in exactly one more point, and
that point has fraction coordinates. It is to these curves what the straight
line is to a cubic.
"""
import itertools
import math
import sys
from fractions import Fraction as F

KNOWN = {
    144: (27, 84, 110, 133),
    85359: (55, 3183, 28969, 85282),
    14132: (-220, 5027, 6237, 14068),
    1956878: (719115, 1331622, -1340632, 1956213),
}


def is_square(q):
    """Is the fraction q the square of a fraction?"""
    if q < 0:
        return False
    n, d = q.numerator, q.denominator
    return math.isqrt(n) ** 2 == n and math.isqrt(d) ** 2 == d


class Curve:
    """w^2 = A m^4 + B m^2 + D, from fixed s, u, e."""

    def __init__(self, s, u, e):
        self.s, self.u, self.e = s, u, e
        C = 16 * e**5 - s**5 - u**5
        self.A = F(-100 * u * s)
        self.B = F(-200 * u * s**3)
        self.D = F(100 * u**6 + 20 * u * C)

    def on(self, P):
        m, w = P
        return w * w == self.A * m**4 + self.B * m**2 + self.D

    def N_of(self, P):
        m, w = P
        return (w - 10 * self.u**3) / (10 * self.u)

    def slope(self, P):
        m, w = P
        return (4 * self.A * m**3 + 2 * self.B * m) / (2 * w)

    def fourth(self, P, Q, R):
        """Parabola through P, Q, R (P may equal Q: then it touches there)."""
        (m1, w1), (m2, w2), (m3, w3) = P, Q, R
        if P == Q:
            if w1 == 0 or m1 == m3:
                return None
            # p m^2 + q m + r with value w1 and slope t at m1, value w3 at m3
            t = self.slope(P)
            p = (w3 - w1 - t * (m3 - m1)) / (m3 - m1) ** 2
            q = t - 2 * p * m1
            r = w1 - p * m1 * m1 - q * m1
        else:
            if len({m1, m2, m3}) < 3:
                return None
            p = ((w3 - w1) / (m3 - m1) - (w2 - w1) / (m2 - m1)) / (m3 - m2)
            q = (w2 - w1) / (m2 - m1) - p * (m1 + m2)
            r = w1 - p * m1 * m1 - q * m1
        lead = p * p - self.A
        if lead == 0:
            return None
        m4 = -2 * p * q / lead - (m1 + m2 + m3)
        P4 = (m4, p * m4 * m4 + q * m4 + r)
        assert self.on(P4)
        return P4


def size(P):
    """Roughly how many digits the fraction m takes to write down."""
    bits = P[0].denominator.bit_length() + abs(P[0].numerator).bit_length()
    return int(bits * 0.30103)


def explore(e, pairing, role, max_points=60, max_size=4000):
    a, b, c, d = pairing
    if role == 1:                        # swap which pair keeps its difference
        a, b, c, d = c, d, a, b
    s, m0, u, n0 = a + b, a - b, c + d, c - d
    if s == 0 or u == 0:
        return None
    cur = Curve(s, u, e)
    w0 = F(10 * u * n0 * n0 + 10 * u**3)
    start = (F(m0), w0)
    assert cur.on(start) and cur.N_of(start) == n0 * n0
    pts = {start}
    for sm, sw in ((1, 1), (-1, 1), (1, -1), (-1, -1)):
        pts.add((sm * start[0], sw * start[1]))
    order = sorted(pts)
    frontier = list(order)
    hits = []
    while frontier and len(pts) < max_points:
        new = []
        base = sorted(pts, key=size)[:12]
        for P in frontier:
            for Q, R in itertools.product(base, repeat=2):
                for trio in ((P, Q, R), (P, P, R)):
                    P4 = cur.fourth(*trio)
                    if P4 is None or size(P4) > max_size:
                        continue
                    for sm, sw in ((1, 1), (-1, 1), (1, -1), (-1, -1)):
                        X = (sm * P4[0], sw * P4[1])
                        if X not in pts:
                            pts.add(X)
                            new.append(X)
                if len(pts) >= max_points:
                    break
            if len(pts) >= max_points:
                break
        frontier = new
    fresh = [P for P in pts if abs(P[0]) != abs(m0)]
    for P in fresh:
        N = cur.N_of(P)
        if is_square(N):
            hits.append(P)
    return s, u, len(pts), len({abs(P[0]) for P in fresh}), max((size(P) for P in pts), default=0), hits


if __name__ == "__main__":
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    total_new = total_hits = 0
    for e, four in KNOWN.items():
        x = four
        pairings = [(x[0], x[1], x[2], x[3]), (x[0], x[2], x[1], x[3]), (x[0], x[3], x[1], x[2])]
        for pairing in pairings:
            for role in (0, 1):
                res = explore(e, pairing, role, max_points=limit)
                if res is None:
                    continue
                s, u, n_pts, n_new, biggest, hits = res
                total_new += n_new
                total_hits += len(hits)
                print(f"e={e:>8} pairs ({pairing[0]},{pairing[1]}) ({pairing[2]},{pairing[3]}) "
                      f"role {role}: {n_new:>3} new values of m, "
                      f"largest about {biggest} digits, last demand met: {len(hits)}")
                for P in hits:
                    print("   HIT", P)
    print(f"total: {total_new} new fraction points tested, {total_hits} met the last demand")
