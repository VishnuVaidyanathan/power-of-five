"""Driver for the fast C searcher (round_search.c).

What it does
  - builds the C program if needed
  - cuts the range of e into blocks and runs them on several processor cores
  - writes every finished block to a progress file, so a stopped run can
    pick up where it left off
  - confirms every reported solution again with exact whole numbers

The search itself is the round-paper search described in round_search.c.

Usage
  python run_search.py --e-max 100000
  python run_search.py --e-max 15000 --k-max 80 --c-depth 450 --b-depth 2 --neg
  python run_search.py --e-min 20000000 --e-max 100000000 --n-depth 4 --o-depth 8 \\
         --state runs/shapes_20M_100M.json --seconds 3000

The four shapes
  plain tower            c below the top, b below the top      (always on)
  one small negative     c below the top, b above the top      (--n-depth)
  two negatives          c above the top, b below the top      (--o-depth)
  cancelling pair        c above the top, b above the top      (--o-depth and --n-depth)
"""
import argparse
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCE = os.path.join(HERE, "round_search.c")
PROGRAM = os.path.join(HERE, "round_search")


WHO = {"d": 1, "c": 2, "ab": 3}


def build():
    if os.path.exists(PROGRAM) and os.path.getmtime(PROGRAM) >= os.path.getmtime(SOURCE):
        return
    subprocess.run(["gcc", "-O3", "-march=native", "-o", PROGRAM, SOURCE, "-lm"], check=True)


def run_block(lo, hi, a):
    """Search e = lo .. hi-1. Returns (lo, hi, list of solutions)."""
    cmd = [PROGRAM, str(lo), str(hi - 1), str(a.k_min), str(a.k_max),
           str(a.c_depth), str(a.b_depth), str(a.n_depth), str(a.o_depth)]
    if a.who:
        cmd += [str(a.mult), str(WHO[a.who])]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode == 3:
        raise SystemExit("These settings are too large for exact 128-bit arithmetic. "
                         "Roughly, 10 x k-max x e-max^4 must stay below 2^124. "
                         "With k-max = 100 that allows e up to about 380 million.")
    assert res.returncode == 0, res.stderr
    out = res.stdout.split("\n")
    lines = [x for x in out if x.strip()]
    assert lines and lines[-1].startswith("DONE"), f"block {lo}..{hi} did not finish"
    sols = []
    for line in lines[:-1]:
        s = tuple(int(x) for x in line.split())
        assert sum(x**5 for x in s[:4]) == s[4] ** 5, f"not a true solution: {s}"
        sols.append(s)
    return lo, hi, sols


def common(s):
    return math.gcd(math.gcd(abs(s[0]), abs(s[1])), math.gcd(math.gcd(s[2], s[3]), s[4]))


def describe(s):
    a, b, c, d, e = s
    g = common(s)
    kind = "primitive" if g == 1 else f"copy x{g}"
    show = lambda x: f"({x})" if x < 0 else f"{x}"
    return f"{show(a)}^5 + {show(b)}^5 + {c}^5 + {d}^5 = {e}^5   k={e - d}   [{kind}]"


def is_primitive(s):
    return common(s) == 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--e-min", type=int, default=2)
    ap.add_argument("--e-max", type=int, required=True)
    ap.add_argument("--k-min", type=int, default=1)
    ap.add_argument("--k-max", type=int, default=100)
    ap.add_argument("--c-depth", type=int, default=8)
    ap.add_argument("--b-depth", type=int, default=4)
    ap.add_argument("--neg", action="store_true", help="same as --n-depth 1")
    ap.add_argument("--n-depth", type=int, default=0,
                    help="how far above the top b may sit (gives a negative number)")
    ap.add_argument("--o-depth", type=int, default=0,
                    help="how far above the top c may sit (overshoot shapes)")
    ap.add_argument("--who", choices=["d", "c", "ab"],
                    help="which number must be a multiple of --mult. "
                         "With ab, b is searched completely and the b depths are not used")
    ap.add_argument("--mult", type=int, default=55, help="used with --who (default 55)")
    ap.add_argument("--block", type=int, default=100000, help="values of e per saved block")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1, help="processor cores to use")
    ap.add_argument("--state", help="progress file, for stopping and resuming")
    ap.add_argument("--seconds", type=float, default=0, help="stop starting new blocks after this long")
    args = ap.parse_args()

    if args.neg and args.n_depth == 0:
        args.n_depth = 1
    build()
    settings = {"k_min": args.k_min, "k_max": args.k_max, "c_depth": args.c_depth,
                "b_depth": args.b_depth, "n_depth": args.n_depth, "o_depth": args.o_depth}
    if args.who:
        settings["who"] = args.who
        settings["mult"] = args.mult
    done, found = set(), set()
    if args.state and os.path.exists(args.state):
        old = json.load(open(args.state))
        assert old["settings"] == settings, "progress file was made with different settings"
        done = {tuple(x) for x in old["done"]}
        found = {tuple(x) for x in old["found"]}

    blocks = [(lo, min(lo + args.block, args.e_max + 1))
              for lo in range(args.e_min, args.e_max + 1, args.block)]
    todo = [b for b in blocks if b not in done]

    def save():
        if not args.state:
            return
        os.makedirs(os.path.dirname(args.state) or ".", exist_ok=True)
        tmp = args.state + ".tmp"
        json.dump({"settings": settings, "engine": "C",
                   "done": sorted(done), "found": sorted(found)}, open(tmp, "w"))
        os.replace(tmp, args.state)

    start = time.time()
    stopped = False
    waiting = iter(todo)
    running = set()
    with ThreadPoolExecutor(args.jobs) as pool:
        while True:
            while len(running) < args.jobs and not stopped:
                nxt = next(waiting, None)
                if nxt is None:
                    break
                running.add(pool.submit(run_block, nxt[0], nxt[1], args))
            if not running:
                break
            finished, running = wait(running, return_when=FIRST_COMPLETED)
            for f in finished:
                lo, hi, sols = f.result()
                done.add((lo, hi))
                for s in sols:
                    if s not in found:
                        found.add(s)
                        print("FOUND ", describe(s), flush=True)
            save()
            if args.seconds and time.time() - start > args.seconds:
                stopped = True

    left = len([b for b in blocks if b not in done])
    covered = sum(hi - lo for lo, hi in done)
    primitive = sorted(s for s in found if is_primitive(s))
    took = time.time() - start
    print(f"{'stopped early' if left else 'done'}: {len(done)} blocks finished "
          f"({covered:,} values of e), {left} blocks left, {len(found)} found, "
          f"{len(primitive)} primitive, {took:.0f} s")
    print(f"settings: k {args.k_min}..{args.k_max}, c-depth {args.c_depth}, "
          f"b-depth {args.b_depth}, n-depth {args.n_depth}, o-depth {args.o_depth}"
          + (f", {args.who} must be a multiple of {args.mult}" if args.who else ""))
    for s in primitive:
        print("  ", describe(s))
    sys.exit(0)
