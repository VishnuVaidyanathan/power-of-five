"""Round-paper search for a^5 + b^5 + c^5 + d^5 = e^5.

The idea
  On "round paper" only the direction of a solution matters, and most of the
  shape is flat face: the biggest number takes almost everything, and the
  rest is small change. The same is true again for what is left over.

  So we peel one number at a time, each time taking a number close to the
  biggest that fits:

    d = e - k                      k = k-min .. k-max      (the face)
    c = top(R) - j                 j = 0 .. c-depth        R = e^5 - d^5
    b = top(T) - i                 i = 0 .. b-depth        T = R - c^5
    a = exact fifth root of what is left, if it has one

  top(x) is the biggest whole number whose fifth power fits in x.
  With --neg, the last number a may be negative (b sits just above top(T)).

  Small depths look only near the "poles" of the shape, and are very fast.
  Large depths look further from the poles, and are slower.
  This is a targeted search. It does not prove that nothing else exists.

How the arithmetic stays exact
  The numbers pass 10^33, too big for 64-bit whole numbers. Every quantity is
  tracked two ways: its last 64 bits (exact), and a long-float estimate of its
  size (about 19 good digits).

  The two are then joined: the estimate supplies the upper part of the number
  and the exact last 64 bits supply the lower part. As long as the estimate is
  off by less than 2^63, the joined number is exactly right. That holds up to
  about e = 200 million with k up to a few hundred.

  The leftover L must equal a^5. We take the fifth root of the joined L, and
  a candidate passes when a^5 and L agree in their last 64 bits. Every
  candidate is then confirmed with exact whole numbers before it is printed.

Save and resume
  With --state FILE the range is cut into blocks. Each finished block is
  written to FILE, so a stopped run picks up where it left off.

Usage
  python round_search.py --e-max 100000
  python round_search.py --e-max 15000 --k-max 80 --c-depth 450 --b-depth 2 --neg
  python round_search.py --e-min 2760000 --e-max 4000000 --neg --jobs 2 --state runs/a.json
"""
import argparse
import json
import multiprocessing as mp
import os
import time

import numpy as np

LD = np.longdouble
TWO64 = LD(2) ** 64


def pow5(x):
    """Fifth power, keeping only the last 64 bits (wraps around on purpose)."""
    x2 = x * x
    return x2 * x2 * x


def top(est):
    """Biggest whole number whose fifth power fits in est (may be off by one).

    The root itself is taken in ordinary floats, which is much faster and
    accurate to about 15 digits. That is plenty for a root of 7 digits.
    """
    return np.floor(np.maximum(est, 0).astype(np.float64) ** 0.2).astype(np.int64)


def fifth(x):
    """Fifth power of a long float, by plain multiplying (faster than **)."""
    x2 = x * x
    return x2 * x2 * x


def join(low, est):
    """Join an exact low part with an estimate to get the exact number.

    low is the number's last 64 bits. est is within 2^63 of the true value.
    The result is the true value, rounded only to long-float precision.
    """
    low_f = low.astype(LD)
    high = np.rint((est - low_f) / TWO64)
    return high * TWO64 + low_f


def exact_root(L_low, L_est, ok):
    """Find a >= 0 with a^5 = L. Yields (index, a) for candidates to confirm."""
    L_val = join(L_low, L_est)
    ok = ok & (L_val >= 0)
    a0 = np.rint(np.maximum(L_val, 0).astype(np.float64) ** 0.2).astype(np.int64)
    for da in (0, -1, 1):
        a = a0 + da
        hit = ok & (a >= 0) & (pow5(a.astype(np.uint64)) == L_low)
        for idx in np.nonzero(hit)[0]:
            yield int(idx), int(a[idx])


def search_range(e_lo, e_hi, k_min, k_max, c_depth, b_depth, neg):
    """Search e in [e_lo, e_hi). Returns a list of confirmed (a, b, c, d, e)."""
    out = []
    e_grid, k_grid = np.meshgrid(
        np.arange(e_lo, e_hi, dtype=np.int64),
        np.arange(k_min, k_max + 1, dtype=np.int64),
        indexing="ij",
    )
    keep = k_grid < e_grid
    e = e_grid[keep]
    k = k_grid[keep]
    if len(e) == 0:
        return out
    d = e - k

    R_low = pow5(e.astype(np.uint64)) - pow5(d.astype(np.uint64))
    ef, kf = e.astype(LD), k.astype(LD)
    R_est = kf * (5 * ef**4 - 10 * ef**3 * kf + 10 * ef**2 * kf**2 - 5 * ef * kf**3 + kf**4)
    c_top = top(R_est)

    def confirm(a, idx, b, c):
        four = (a, int(b[idx]), int(c[idx]), int(d[idx]))
        ee = int(e[idx])
        if sum(x**5 for x in four) == ee**5:
            out.append((*four, ee))

    for j in range(-1, c_depth + 1):
        c = c_top - j
        ok_c = (c >= 1) & (c <= d)
        T_low = R_low - pow5(c.astype(np.uint64))
        # join the estimate with the exact last 64 bits to get T exactly
        T_use = join(T_low, R_est - fifth(c.astype(LD)))
        ok_c &= T_use >= 0
        b_top = top(T_use)

        for i in range(-1, b_depth + 1):
            b = b_top - i
            ok_b = ok_c & (b >= 1) & (b <= c)
            b_low = pow5(b.astype(np.uint64))
            b_est = fifth(b.astype(LD))

            # a positive or zero: leftover L = T - b^5
            for idx, a in exact_root(T_low - b_low, T_use - b_est, ok_b):
                if a <= int(b[idx]):
                    confirm(a, idx, b, c)

            # a negative: b^5 - T = n^5, only for b just above top(T)
            if neg and i <= 0:
                for idx, n in exact_root(b_low - T_low, b_est - T_use, ok_b):
                    if 1 <= n < int(b[idx]):
                        confirm(-n, idx, b, c)
    return out


def selftest(e_center, k_max, samples=20000, seed=1):
    """Compare the joined numbers with exact whole-number arithmetic."""
    rng = np.random.default_rng(seed)
    e = rng.integers(e_center - 10**6, e_center + 10**6, samples).astype(np.int64)
    k = rng.integers(1, k_max + 1, samples).astype(np.int64)
    d = e - k
    R_low = pow5(e.astype(np.uint64)) - pow5(d.astype(np.uint64))
    ef, kf = e.astype(LD), k.astype(LD)
    R_est = kf * (5 * ef**4 - 10 * ef**3 * kf + 10 * ef**2 * kf**2 - 5 * ef * kf**3 + kf**4)
    c = top(R_est) - rng.integers(0, 9, samples)
    T_low = R_low - pow5(c.astype(np.uint64))
    T_use = join(T_low, R_est - fifth(c.astype(LD)))
    b = top(T_use) - rng.integers(0, 5, samples)
    L_low = T_low - pow5(b.astype(np.uint64))
    L_val = join(L_low, T_use - fifth(b.astype(LD)))
    worst_r = worst_t = worst_l = 0.0
    for n in range(samples):
        ee, dd, cc, bb = int(e[n]), int(d[n]), int(c[n]), int(b[n])
        R = ee**5 - dd**5
        T = R - cc**5
        L = T - bb**5
        worst_r = max(worst_r, abs(int(R_est[n]) - R))
        worst_t = max(worst_t, abs(int(T_use[n]) - T) / max(abs(T), 1))
        worst_l = max(worst_l, abs(int(L_val[n]) - L) / max(abs(L), 1))
    print(f"self-test near e = {e_center:,}, k up to {k_max}, {samples:,} samples")
    print(f"  size estimate of R is off by at most {worst_r:.3g}  (must stay below 2^63 = 9.2e18)")
    print(f"  joined T: worst relative error {worst_t:.2g}")
    print(f"  joined L: worst relative error {worst_l:.2g}")
    good = worst_r < 2**62 and worst_t < 1e-17 and worst_l < 1e-17
    print("  PASS" if good else "  FAIL")
    return good


def describe(sol):
    a, b, c, d, e = sol
    g = int(np.gcd.reduce([abs(a), b, c, d, e]))
    kind = "primitive" if g == 1 else f"copy x{g}"
    first = f"({a})" if a < 0 else f"{a}"
    return f"{first}^5 + {b}^5 + {c}^5 + {d}^5 = {e}^5   k={e - d}   [{kind}]"


def _work(job):
    lo, hi, k_min, k_max, c_depth, b_depth, neg, chunk = job
    found = []
    with np.errstate(over="ignore", invalid="ignore"):
        for s in range(lo, hi, chunk):
            found += search_range(s, min(s + chunk, hi), k_min, k_max, c_depth, b_depth, neg)
    return lo, hi, found


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--e-min", type=int, default=2)
    ap.add_argument("--e-max", type=int, required=True)
    ap.add_argument("--k-min", type=int, default=1)
    ap.add_argument("--k-max", type=int, default=100)
    ap.add_argument("--c-depth", type=int, default=8)
    ap.add_argument("--b-depth", type=int, default=4)
    ap.add_argument("--neg", action="store_true", help="allow a to be negative")
    ap.add_argument("--chunk", type=int, default=1000, help="e values handled at once")
    ap.add_argument("--block", type=int, default=20000, help="e values per saved block")
    ap.add_argument("--jobs", type=int, default=1, help="how many processor cores to use")
    ap.add_argument("--state", help="file that remembers finished blocks, for resuming")
    ap.add_argument("--seconds", type=float, default=0, help="stop starting new blocks after this long")
    ap.add_argument("--selftest", action="store_true", help="check the arithmetic near e-max and exit")
    args = ap.parse_args()

    if args.selftest:
        with np.errstate(over="ignore", invalid="ignore"):
            raise SystemExit(0 if selftest(args.e_max, args.k_max) else 1)

    settings = {"k_min": args.k_min, "k_max": args.k_max, "c_depth": args.c_depth,
                "b_depth": args.b_depth, "neg": args.neg}
    state = {"settings": settings, "done": [], "found": []}
    if args.state and os.path.exists(args.state):
        state = json.load(open(args.state))
        assert state["settings"] == settings, "state file was made with different settings"
    done = {tuple(x) for x in state["done"]}
    found = {tuple(x) for x in state["found"]}

    blocks = [(lo, min(lo + args.block, args.e_max + 1))
              for lo in range(args.e_min, args.e_max + 1, args.block)]
    todo = [b for b in blocks if b not in done]
    jobs = [(lo, hi, args.k_min, args.k_max, args.c_depth, args.b_depth, args.neg, args.chunk)
            for lo, hi in todo]

    def save():
        if args.state:
            os.makedirs(os.path.dirname(args.state) or ".", exist_ok=True)
            tmp = args.state + ".tmp"
            json.dump({"settings": settings, "done": sorted(done), "found": sorted(found)},
                      open(tmp, "w"))
            os.replace(tmp, args.state)

    start = time.time()
    stopped = False
    with mp.Pool(args.jobs) as pool:
        for lo, hi, new in pool.imap_unordered(_work, jobs):
            done.add((lo, hi))
            for sol in new:
                if tuple(sol) not in found:
                    found.add(tuple(sol))
                    print("FOUND ", describe(sol), flush=True)
            save()
            if args.seconds and time.time() - start > args.seconds:
                stopped = True
                pool.terminate()
                break

    covered = sum(hi - lo for lo, hi in done)
    primitive = sorted(s for s in found if np.gcd.reduce([abs(s[0]), *s[1:]]) == 1)
    print(f"{'stopped early' if stopped else 'done'}: {len(done)} blocks finished "
          f"({covered:,} values of e), {len(found)} found, {len(primitive)} primitive, "
          f"{time.time() - start:.0f} s")
    print(f"settings: k {args.k_min}..{args.k_max}, c-depth {args.c_depth}, "
          f"b-depth {args.b_depth}, neg={args.neg}")
    for s in primitive:
        print("  ", describe(s))
