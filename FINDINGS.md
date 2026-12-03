# Findings so far

Written in plain words. Every number here was computed, not guessed.

## 1. Near-misses behave like a lottery

For every e from 5 to 1000 we found the four numbers whose fifth powers
come closest to e^5 (`data/closest_misses_5_1000.csv`).

- The only exact hit is 144, plus its copies 288, 432, 576, 720, 864.
- The closest true miss: 512^5 + 543^5 + 612^5 + 634^5 = 770^5 + 31.
- Half the misses land above e^5 and half below (501 against 489).
- The typical gap is about 15 times e, in every stretch of e.
- Odd or even, prime or not, multiple of 3 or 5: no kind of e gets closer.

Control test: we ran the same search on "fake targets", numbers close to
e^5 that are not fifth powers. Real and fake targets gave the same results.
So a perfect fifth power does not attract near-misses.

## 2. Near in value is not near in position

A miss of 31 at e = 770 cannot be nudged into a hit. Changing any one of
the four numbers by 1 moves the total by hundreds of billions. A close
miss is a separate lottery ticket, not "almost a solution".

## 3. Remainder puzzles

Divide a fifth power by 11 and the remainder is only 0, +1 or -1.
So an exact hit must balance: the signs of a, b, c, d add up to the sign
of e. All four known solutions do.

| e | signs of a, b, c, d | sign of e |
|---|---|---|
| 144 | +1, -1, 0, +1 | +1 |
| 85359 | 0, +1, -1, -1 | -1 |
| 14132 | 0, 0, 0, -1 | -1 |
| 1956878 | +1, -1, +1, -1 | 0 |

Other dividers give similar puzzles: 31 leaves only 0, ±1, ±5, ±6.
Also, a + b + c + d - e always divides by 30.

These puzzles tilt the odds a little. If e is a multiple of 11, the
11 puzzle is about 2.7 times easier to pass.

## 4. The face lens

In three of the four known solutions, the biggest number d is within
half a percent of e. Writing d = e - k gives k = 11, 77, 64 and 665.

Among near-misses, no value of k gets closer than the others.

## 5. Honest odds

- Chance of an exact hit at a given e, from size alone: about 1 in 40 x e.
- Expected all-positive solutions below 2.76 million: about 0.4 to 0.6.
  Two are known there (144 and 85359).
- Doubling the searched range costs about 8 times the work, for roughly
  a 3 percent chance of one new solution.

## 6. Speed of the face searcher (on a small cloud machine)

| Size of e | Time for one face |
|---|---|
| 2,000 | about 1 thousandth of a second |
| 20,000 | about 14 thousandths (30 with a negative allowed) |
| 85,000 | about 0.4 seconds |

At these speeds, a blind search of every face up to e = 20,000 and
k = 50 would take about an hour and a half. The frontier is at millions,
so this tool is for learning and testing ideas, not for breaking records.

## 7. The round-paper searcher, and what it shows about 85359

`round_search.py` peels one number at a time, staying near the biggest
that fits. How far from the top each known solution sits:

| e | k (for d) | j (for c) | i (for b) |
|---|---|---|---|
| 144 | 11 | 5 | 0 |
| 85359 | 77 | 0 | 0 |
| 14132 | 64 | 376 | -1 (a is negative) |

85359 is a perfect "tower": at every step the next number is exactly the
biggest that fits. Its numbers are 55, 3183, 28969, 85282: each one dwarfs
the one before.

Under the lottery picture, a solution this lopsided should be rare, by a
rough estimate around one in a thousand. It may simply be luck. But it is
the one thing in this study so far that does not look like plain chance,
and it is why a fast search near the poles is worth having.

Blind test: with no hint, the searcher found 144 and 85359 in 83 seconds
(all positive, e up to 100,000) and 14132 in 396 seconds (one negative,
e up to 15,000).

## 8. Tower search past the frontier: nothing found

After an upgrade (correct at large sizes, about 4 times faster, with save
and resume), the round-paper searcher was run past the frontier.

- Range: every e from 1,450,000 to 20,000,000 (18.55 million values).
- Net: k up to 100, c within 8 of the top, b within 4 of the top,
  a positive or negative.
- Time: about 72 minutes on a 2-core cloud machine.
- Result: **no solution found.**

The progress file is `runs/towers_1.45M_20M.json`. It lists every finished
block, and there are no gaps.

Checks made before trusting this:

- Same results as the old version up to e = 100,000 (144 and 85359) and
  with one negative up to 15,000 (144 and 14132).
- Copies of 85359 placed at e = 8.5, 17 and 25.6 million were all found,
  which shows the arithmetic is right at these sizes.

What the result means: there is no tower-shaped solution like 85359 in
this range. The net is narrow, so this says nothing about solutions of
other shapes. It is mild evidence that 85359 being a perfect tower was
luck, and not a sign that towers are favoured.

## 9. A look around e = 46 to 50 million: nothing found

The arithmetic was first made exact for much larger sizes (up to about
e = 200 million), and a self-test was added to prove it.

| Run | Range | Net | Result |
|---|---|---|---|
| Standard | 46,000,000 to 50,000,000 | k up to 100, c within 8, b within 4 | nothing |
| Wide, focus zone | 47,600,000 to 48,200,000 | k up to 200, c within 16, b within 6 | nothing |

Both runs allow the last number to be negative. Both progress files are in
`runs/` and have no gaps.

Check inside the zone: a copy of 85359 planted at e = 47,801,040 was found,
so the tool does work at this size.

Note on the earlier run (section 8): the self-test shows the old size
estimate would have been unreliable near 48 million, though it was safe
for the range searched then (up to 20 million).

## 10. The C version

`round_search.c` does the same search with exact 128-bit whole numbers,
and `run_search.py` drives it.

Speed on the same 2-core cloud machine:

| Version | Values of e per second |
|---|---|
| Python | about 3,300 |
| C | about 80,000 |

So the C version is about 24 times faster. It is exact up to about
e = 450 million (with k up to 100), and it refuses to run past its limit.

What makes it fast: the remainder puzzles are applied 64 choices at a
time, and they are applied twice. First on T, to skip a choice of c before
any root is taken. Then on the last leftover, so that only about 1 in
8,000 needs the exact root test.

Checks before trusting it:

- A simpler C build with no shortcuts gave exactly the same internal
  counts on three test ranges.
- It finds 144, 85359 and 14132 blind, and the planted copies of 85359
  at 8.5 and 47.8 million.
- It repeated the two earlier searches and agreed: nothing from 1.45 to
  20 million (now 4 minutes, was 72), and nothing from 46 to 50 million.
  The progress files are `runs/check_c_*.json`.

## 11. Four shapes, and a search to 100 million: nothing found

The C searcher now covers four shapes. After d = e - k, the number c may
sit just below the biggest that fits (undershoot) or just above it
(overshoot). The same choice is made again for b.

| c | b | Shape | In whole numbers |
|---|---|---|---|
| below | below | plain tower | e^5 = d^5 + c^5 + b^5 + a^5 |
| below | above | one small negative | e^5 = d^5 + c^5 + b^5 - a^5 |
| above | below | two negatives | e^5 = d^5 + c^5 - b^5 - a^5 |
| above | above | cancelling pair | e^5 = d^5 + c^5 - b^5 + a^5 |

**Braun's solution is not a thin shape.** Its k is 665, its cancelling
pair differs by 9,010, and its numbers sit hundreds of thousands of steps
from the top. A net wide enough to hold it would need about 10^22 checks.
So no affordable net can find it blind, and it could not be used as the
test for the new shapes.

**How the new shapes were tested instead.** No known fifth-power solution
has an overshoot shape, so there was nothing to rediscover. The C program
was built for cubes (power 3), where solutions of every shape are common,
and compared with `reference_net.py`, a slow plain version with no
shortcuts. They agreed on every solution in six test runs, more than
13,000 solutions in the largest, with thousands in each of the four
shapes. For fifth powers they agree as well.

**The search.** All four shapes, with k up to 100, c within 8 of the top
(either side), b within 4 of the top (either side):

| Range | Result |
|---|---|
| 2 to 1,450,000 | only 144 and 85359, as the full searches by others say |
| 1,450,001 to 100,000,000 | nothing |

Time: about 40 minutes for the 98.55 million values of e. Progress files:
`runs/shapes_2_1.45M.json` and `runs/shapes_1.45M_100M.json`, no gaps.

## 12. What the four known solutions have in common

Scripts are in `common/`.

**Three things are forced, for every solution, known or not.**
Among the five numbers a, b, c, d, e:

- at least one is even
- at least one is a multiple of 5
- at least one is a multiple of 11

Reason for 11: a fifth power leaves 0, +1 or -1 when divided by 11. Four
numbers that each leave +1 or -1 add up to an even number, which can never
match +1 or -1. So a 0 is needed somewhere. The case of 5 is the same idea
using division by 25.

Who carries these in the known solutions:

| e | multiple of 5 | multiple of 11 |
|---|---|---|
| 144 | 110 | 110 |
| 85359 | 55 | 55 |
| 14132 | 220 | 220, 5027, 6237 |
| 1956878 | 719115 | 1956878 |

In three of the four, one number carries both (a multiple of 55).
That part is not forced. With four examples it may be chance.

Also forced: a + b + c + d - e divides by 30.

**No curve of the simplest kind connects them.**

- Straight lines. A line through two solutions meets the shape in three
  more points. We drew every such line: 720 between different solutions,
  476 between a solution and a rearranged copy of itself, and 5,480 from a
  solution to a trivial point. Not one landed on a new solution.
- Lines of strongest contact. At each solution there are six special lines
  that hug the shape so closely that they would hand over a new solution
  for free. For all four solutions, these six lines are tied together by
  one equation of degree 6 that does not break up, so none of them is a
  usable line.
- A flat relation. We looked for a rule like "p a + q b + r c + s d = t e"
  with small p, q, r, s, t that all four obey, in every arrangement
  (1,728,000 of them). The simplest one found has coefficients of 11
  digits. So there is no simple flat rule.

**What this means.** The only things all four share are the forced ones.
Beyond those, the four solutions look unrelated: no line, no strong
contact, no simple flat rule joins them.

## 13. The multiple-of-55 search: nothing new

The idea: three of the four known solutions contain a multiple of 55. So
we ask for one, and spend the saving on a wider net.

| Net | Which number is the multiple of 55 | What becomes wider |
|---|---|---|
| d net | d | k up to 5,500 (was 100) |
| c net | c | c within 440 of the top, either side (was 8) |
| a-or-b net | a or b | c within 64, and b completely free |

The a-or-b net is the strong one. If a is a multiple of 55, then a^5
leaves nothing when divided by 5^5 and by 11^5. So b^5 must leave exactly
what T leaves. That pins b down to at most five candidates below 100
million, whatever its size. So b needs no depth limit at all.

Checks:

- Self-test of that method on 266,458 made-up pairs: none missed.
- Agreement with the plain reference, including on cubes for the d and
  c nets.
- Blind on the fully known range (2 to 1.45 million): the a-or-b net
  finds 85359, the c net finds 144, and nothing else turns up.
- The d net found a copy of 85359 (multiplied by 55) at e = 4,694,745,
  which shows it works at large sizes.

Results:

| Range | d net | c net | a-or-b net |
|---|---|---|---|
| 1.45 to 10 million | nothing new | nothing | nothing |
| 46 to 50 million | nothing | nothing | nothing |

Progress files: `runs/m55_*.json`, all complete with no gaps.

## 14. The pair lens, and Elkies's move applied to fifth powers

Write the four numbers as two pairs, each by its sum and difference
(sums s and u, differences m and n). Then

    s(s^4 + 10 s^2 m^2 + 5 m^4) + u(u^4 + 10 u^2 n^2 + 5 n^4) = 16 e^5

For 144: the pairs (27, 84) and (110, 133) have sums 111 and 243 and
differences 57 and 23.

The differences appear only as m^2, m^4, n^2, n^4. This is the same thing
Elkies used for fourth powers, where z appears only as z^4 = (z^2)^2.

- Elkies: one squared unknown. Replace it, get a simple curve, and the
  demand "it must be a square" turns that into an elliptic curve.
- Here: two squared unknowns. Replace one (N = n^2) and, with s, u and e
  held fixed, we get an elliptic curve in m straight away. The demand
  "N must be a square" is then one demand too many.

So in its own lens the fifth-power problem sits exactly one step above
Elkies's problem.

**Experiment** (`common/pair_curves.py`). Each known solution gives six
such elliptic curves (three ways to pair, two choices of which pair keeps
its difference). On each curve we made new fraction points with the
"parabola trick" (a parabola through three known points meets the curve
in one more fraction point), and tested the last demand on every one.

- 144: 80 new points across its six curves. None met the demand.
- 85359: 24 new points on the three curves finished. None met it.

The curves do have endless fraction points, so the machine runs. The
points just never satisfy the extra demand. The simplest new point on
144's first curve already has a 21-digit numerator, and its N is negative.

## The plan

1. Rebuild the known solutions with our own tools. **Done, including a
   blind test.**
2. Search only favoured e (multiples of 11 and similar), for better odds
   per hour of computing.
3. Aim at the partly searched zones, not past the frontier:
   2.76 to 4 million (positive), 1.45 to 2 million (with a negative).
4. Borrow computing: volunteer or shared machines.
5. Alongside: look for a special curve inside the shape, starting from
   the known solutions. This needs thinking, not computing.

## 15. Loaded faces: complete search by factoring, aimed by weights

**The factoring search (`face_factor.c`).** On a face (e, k), with d = e − k,
a⁵ + b⁵ + c⁵ = G = e⁵ − d⁵. Since a + b always divides a⁵ + b⁵, it divides
G − c⁵. So a prime p can divide a + b only if c⁵ ≡ G (mod p), which pins c to
one or five places mod p. A sieve over the primes then gives, for every c, the
possible values of a + b, and each one forces (a, b). This searches a face
completely (a, b, c positive, no thin shapes) in about 0.02 to 0.04 seconds near
e = 3 million. It finds 144 and 85359 blind; the self-test plants 1,790 triples
and misses none.

**Weights.** The remainder rules do more than say yes or no. For each prime p,
count how many remainder patterns of (a, b, c) fit G, against the plain
average. The product over primes is the weight of the face. Formula, checked
against exact counting mod 2¹³, 3⁸, 5⁶, 11⁵:

    density_p(G) = table_p[G mod p] + p² · density_p(G / p⁵)   (second part only if p⁵ | G)

The second part is the case "a, b, c all divisible by p". It is real: in the
solution with e = 14132, the numbers 220, 5027, 6237 are all multiples of 11,
and 11⁵ divides e⁵ − d⁵.

| solution | k | weight of its face (typical face: about 1.2) |
|---|---|---|
| 144 | 11 | 1.7 |
| 85359 | 77 | 6.3 |
| 14132 | 64 | 32.7 |
| 1956878 | 665 | 20.0 |

**Is the model honest?** It predicts 0.16 positive solutions with k ≤ 100 for e
between 200 and 2.76 million (there is one: 85359), 0.49 with k ≤ 1000, and
0.38 for e below 200 (there is one: 144). So it is about right.

**What it says about the future.** All faces with e from 2.76 to 10 million and
k ≤ 5000 together hold only about a 0.3 % chance. The faces with score ≥ 4
(about 80 million faces, 550 core-hours) hold about 0.03 %. Searching by score
is about three times better per hour than searching every small k in order,
but the chance stays very small. `plans/option2_loaded_faces.json` runs it.

## 16. Negative numbers on a face

`face_factor.c` now searches three kinds of triple on a face, all with the same
sieve (the pair sum divides T, so the walked number is pinned mod every prime):

| kind | signs of a, b, c | walked number | the pair has T = |
|---|---|---|---|
| 0 | + + + | c, the largest, up to G^(1/5) | G − c⁵ |
| 1 | + + − | the negative one, v, up to reach × G^(1/5) | G + v⁵ |
| 2 | + − − | the positive one, c, from G^(1/5) to reach × G^(1/5) | c⁵ − G |

With e the largest of the five numbers in size, these are all the ways to have
none, one or two negative numbers. The self-test plants 1,725 + 1,089 + 604
triples of the three kinds and misses none. Run blind, it finds
(−220, 5027, 6237, 14068 → 14132) and Braun's
(719115, 1331622, −1340632, 1956213 → 1956878) in about one second.

By the same counting as before, the negative kinds hold about 4.5 times the
chance of the all-positive kind on the same face (0.39 against 0.087, at reach
2.5), for about 15 to 20 times the work. They are still worth it below
e = 2.76 million, where the all-positive kind is already ruled out but the
negative kinds are open above 1.45 million.

`plans/option3_negatives.json`: e from 1.45 to 2.76 million, k ≤ 5000,
score ≥ 48, kinds 1 and 2, reach 2.5. About 8 million faces, 650 core-hours,
model chance about 0.07 %.
