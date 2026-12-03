"""Driver for face_factor.c: the complete search of the richest faces.

A face is one pair (e, k), with d = e - k. Every face gets a score from
its remainders (see face_factor.c). Faces with a score below --min-score
are skipped; the others are searched completely (a, b, c positive).

Cuts the range of e into blocks, runs them on several cores, and saves
every finished block, so a stopped run carries on where it left off.

  python run_faces.py --e-min 2760001 --e-max 3000000 --k-max 5000 \\
         --min-score 4 --state runs/faces_test.json --seconds 3000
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
SOURCE = os.path.join(HERE, "face_factor.c")
PROGRAM = os.path.join(HERE, "face_factor")


def build():
    if os.path.exists(PROGRAM) and os.path.getmtime(PROGRAM) >= os.path.getmtime(SOURCE):
        return
    subprocess.run(["gcc", "-O3", "-march=native", "-o", PROGRAM, SOURCE, "-lm"], check=True)


def run_block(lo, hi, a):
    cmd = [PROGRAM, str(lo), str(hi - 1), str(a.k_min), str(a.k_max), repr(a.min_score),
           repr(a.reach), str(a.kinds)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    lines = [x for x in res.stdout.split("\n") if x.strip()]
    assert lines and lines[-1].startswith("DONE"), f"block {lo}..{hi} did not finish"
    info = dict(x.split("=") for x in lines[-1].split()[1:])
    sols = []
    for line in lines[:-1]:
        s = tuple(int(x) for x in line.split())
        assert sum(x ** 5 for x in s[:4]) == s[4] ** 5, f"not a true solution: {s}"
        sols.append(s)
    return lo, hi, sols, int(info["searched"]), float(info["chance_searched"])


def common(s):
    g = 0
    for x in s:
        g = math.gcd(g, x)
    return g


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--e-min", type=int, required=True)
    ap.add_argument("--e-max", type=int, required=True)
    ap.add_argument("--k-min", type=int, default=1)
    ap.add_argument("--k-max", type=int, default=100)
    ap.add_argument("--min-score", type=float, default=0.0)
    ap.add_argument("--reach", type=float, default=0.0,
                    help="0: positive numbers only. Above 1: negative numbers too; the walked "
                         "number may go up to reach x G^(1/5)")
    ap.add_argument("--kinds", type=int, default=0,
                    help="1 = + + +, 2 = + + -, 4 = + - -, added up (default: all that reach allows)")
    ap.add_argument("--block", type=int, default=500)
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--state")
    ap.add_argument("--seconds", type=float, default=0)
    args = ap.parse_args()

    build()
    if args.kinds == 0:
        args.kinds = 7 if args.reach > 1 else 1
    settings = {"tool": "face_factor", "k_min": args.k_min, "k_max": args.k_max,
                "min_score": args.min_score}
    if args.reach > 1:
        settings["reach"] = args.reach
        settings["kinds"] = args.kinds
    done, found, searched, chance = set(), set(), 0, 0.0
    if args.state and os.path.exists(args.state):
        old = json.load(open(args.state))
        assert old["settings"] == settings, "progress file was made with different settings"
        done = {tuple(x) for x in old["done"]}
        found = {tuple(x) for x in old["found"]}
        searched, chance = old["faces_searched"], old["chance"]

    blocks = [(lo, min(lo + args.block, args.e_max + 1))
              for lo in range(args.e_min, args.e_max + 1, args.block)]
    todo = [b for b in blocks if b not in done]

    def save():
        if not args.state:
            return
        os.makedirs(os.path.dirname(args.state) or ".", exist_ok=True)
        tmp = args.state + ".tmp"
        json.dump({"settings": settings, "done": sorted(done), "found": sorted(found),
                   "faces_searched": searched, "chance": chance}, open(tmp, "w"))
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
                lo, hi, sols, n, ch = f.result()
                done.add((lo, hi))
                searched += n
                chance += ch
                for s in sols:
                    if s not in found:
                        found.add(s)
                        kind = "primitive" if common(s) == 1 else f"copy x{common(s)}"
                        show = lambda x: f"({x})" if x < 0 else f"{x}"
                        print(f"FOUND  {show(s[0])}^5 + {show(s[1])}^5 + {show(s[2])}^5 + {s[3]}^5 = {s[4]}^5"
                              f"   k={s[4] - s[3]}   [{kind}]", flush=True)
            save()
            if args.seconds and time.time() - start > args.seconds:
                stopped = True

    left = len([b for b in blocks if b not in done])
    print(f"{'stopped early' if left else 'done'}: {len(done)} blocks finished, {left} left, "
          f"{searched:,} faces searched, {len(found)} found, {time.time() - start:.0f} s")
    print(f"settings: k {args.k_min}..{args.k_max}, score at least {args.min_score}, "
          f"reach {args.reach}, kinds {args.kinds}; "
          f"chance covered so far (model): {100 * chance:.5f} %")
    sys.exit(0)
