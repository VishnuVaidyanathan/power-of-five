# Power of five

A study of the equation

    a^5 + b^5 + c^5 + d^5 = e^5

Four fifth powers that add up to a fifth power. Euler guessed in 1769 that
this was impossible. It is possible, but very rare: only four solutions are
known after 60 years of searching.

## The four known solutions

| e | a, b, c, d | Found by |
|---|---|---|
| 144 | 27, 84, 110, 133 | Lander and Parkin, 1966 |
| 14132 | -220, 5027, 6237, 14068 | Scher and Seidl, 1996 |
| 85359 | 55, 3183, 28969, 85282 | Frye, 2004 |
| 1956878 | 719115, 1331622, -1340632, 1956213 | Braun, 2026 |

What has been fully searched (Braun, 2026, arXiv 2603.05549):

- all positive: every e up to 2.76 million
- with one negative: every e up to 1.45 million

## What is in this folder

| File | What it does |
|---|---|
| `verify_known.py` | Checks the four known solutions by exact arithmetic. |
| `closest_miss.py` | For each e, finds the four numbers that come closest. |
| `face_search.py` | Searches one face at a time, completely. Slow but thorough. |
| `round_search.c` | The round-paper searcher in C. Exact 128-bit numbers. This is the fast one. |
| `run_search.py` | Runs the C searcher: builds it, splits the work, saves progress, confirms results. |
| `round_search.py` | The plain-tower search in Python. Slower, kept as a second opinion. |
| `reference_net.py` | A slow, plain version of all four shapes, used to test the C program. |
| `data/closest_misses_5_1000.csv` | The closest miss for every e from 5 to 1000. |
| `common/` | Scripts that look for what the four known solutions share. |
| `FINDINGS.md` | What we have learned so far, in plain words. |

## How to run

You need Python 3 and numpy.

    python verify_known.py
    python closest_miss.py 80 180
    python face_search.py --e-min 100 --e-max 300 --k-max 30
    python face_search.py --e 85359 --k 77
    python face_search.py --e 14132 --k 64 --neg
    python run_search.py --e-max 100000
    python run_search.py --e-max 15000 --k-max 80 --c-depth 450 --b-depth 2 --neg
    python run_search.py --e-min 20000000 --e-max 100000000 --neg --state runs/x.json

The fast searcher also needs a C compiler (gcc). `run_search.py` builds it.

## The face lens

In most near-solutions the biggest number d is close to e. Write d = e - k.
Then

    a^5 + b^5 + c^5 = e^5 - (e - k)^5

so each pair (e, k) is a three-number problem. `face_search.py` solves one
such pair at a time, called a "face".

## The round-paper search

On round paper only the direction of a solution matters. Most of the shape
is flat face, where the biggest number takes nearly everything. The same
holds again for what is left. So `round_search.py` peels one number at a
time, each time choosing a number close to the biggest that fits:

    d = e - k           (k small)
    c = top(R) - j      (j small)     R = e^5 - d^5
    b = top(T) - i      (i small)     T = R - c^5
    a = exact fifth root of the rest

Here top(x) is the biggest whole number whose fifth power fits in x.

## Where the work stands

**Blind test passed.** Without being told where to look, the round-paper
searcher found three of the four known solutions:

| Run | Range | Time (Python, first version) | Time (C) | Found |
|---|---|---|---|---|
| All positive | every e up to 100,000 | 83 seconds | 1 second | 144 and 85359 |
| One negative allowed | every e up to 15,000 | 396 seconds | 6 seconds | 144 and 14132 |

The fourth (Braun, e = 1,956,878) is not covered yet. It has a large
negative number that cancels against a positive one, which this peeling
order does not reach.

**Past the frontier.** A search for four thin shapes (plain tower, one
small negative, two negatives, cancelling pair) over every e from 1.45
million to 100 million found nothing new. See `FINDINGS.md`, section 11.

This is a targeted search, not a complete one. It looks only near the
poles of the shape, so it can miss solutions that sit elsewhere.

See `FINDINGS.md` for the plan and the honest odds.
