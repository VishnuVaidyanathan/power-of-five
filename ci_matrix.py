"""Lists the pieces of the search plans that are not finished yet.

Used by .github/workflows/search.yml. Each plan in plans/*.json is a list of
pieces ("shards"); each piece keeps its progress in runs/gh_<name>.json.

  python ci_matrix.py            prints the unfinished pieces as JSON (one line)
  python ci_matrix.py --report   prints a readable progress table
"""
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def pieces():
    for path in sorted(glob.glob(os.path.join(HERE, "plans", "*.json"))):
        for s in json.load(open(path))["shards"]:
            total = len(range(s["e_min"], s["e_max"] + 1, s["block"]))
            state = os.path.join(HERE, "runs", f"gh_{s['name']}.json")
            done, found = 0, []
            if os.path.exists(state):
                old = json.load(open(state))
                done, found = len(old["done"]), old["found"]
            yield s, total, done, found


if __name__ == "__main__":
    if "--report" in sys.argv:
        print("| piece | e from | e to | blocks done | found |")
        print("|---|---|---|---|---|")
        for s, total, done, found in pieces():
            print(f"| {s['name']} | {s['e_min']:,} | {s['e_max']:,} | {done} of {total} | {len(found)} |")
    else:
        todo = []
        for s, total, done, _ in pieces():
            if done >= total:
                continue
            driver = "run_faces.py" if s.get("tool") == "faces" else "run_search.py"
            todo.append({"priority": s.get("priority", 0), "name": s["name"],
                         "run": f"python3 {driver} --e-min {s['e_min']} --e-max {s['e_max']} "
                                f"--block {s['block']} {s['extra']}"})
        todo.sort(key=lambda x: -x["priority"])
        for x in todo:
            del x["priority"]
        print(json.dumps(todo))
