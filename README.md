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
| `face_search.py` | Searches for exact solutions using the "face lens". |
| `data/closest_misses_5_1000.csv` | The closest miss for every e from 5 to 1000. |
| `FINDINGS.md` | What we have learned so far, in plain words. |

## How to run

You need Python 3 and numpy.

    python verify_known.py
    python closest_miss.py 80 180
    python face_search.py --e-min 100 --e-max 300 --k-max 30
    python face_search.py --e 85359 --k 77
    python face_search.py --e 14132 --k 64 --neg

## The face lens

In most near-solutions the biggest number d is close to e. Write d = e - k.
Then

    a^5 + b^5 + c^5 = e^5 - (e - k)^5

so each pair (e, k) is a three-number problem. `face_search.py` solves one
such pair at a time, called a "face".

## Where the work stands

Step 1 of the plan is done: the tools rebuild three of the four known
solutions (144, 14132, 85359) when pointed at the right face.

See `FINDINGS.md` for the plan and the honest odds.
