/*
 * Round-paper search for a^5 + b^5 + c^5 + d^5 = e^5, written in C for speed.
 *
 * We peel one number at a time, each time taking a number close to the
 * biggest that fits. top(x) is the biggest whole number whose fifth power
 * fits in x.
 *
 *   d = e - k                     k = k_min .. k_max        R = e^5 - d^5
 *
 *   Then c is chosen near top(R), in one of two ways:
 *     undershoot:  c = top(R) - j     j = 0 .. c_depth      T = R - c^5
 *     overshoot:   c = top(R) + j     j = 1 .. o_depth      T = c^5 - R
 *
 *   Then b is chosen near top(T), again in one of two ways:
 *     below:  b = top(T) - i          i = 0 .. b_depth      L = T - b^5
 *     above:  b = top(T) + i          i = 1 .. n_depth      L = b^5 - T
 *
 *   Last, L must be an exact fifth power, a^5.
 *
 * That gives four shapes. Writing every number as positive:
 *
 *   undershoot, below:   e^5 = d^5 + c^5 + b^5 + a^5      (the plain tower)
 *   undershoot, above:   e^5 = d^5 + c^5 + b^5 - a^5      (one small negative)
 *   overshoot,  below:   e^5 = d^5 + c^5 - b^5 - a^5      (two negatives)
 *   overshoot,  above:   e^5 = d^5 + c^5 - b^5 + a^5      (a cancelling pair)
 *
 * In an overshoot, c is a little too big, and the excess is cancelled by
 * what comes after it.
 *
 * Exactness: every number is held as an exact 128-bit whole number.
 * There are no estimates in the final answer.
 *
 * Speed: remainder puzzles are used twice.
 *   - On T: if T cannot be a sum of two fifth powers for some divider, that
 *     choice of c is skipped before any root is taken.
 *   - On L: a fifth power can leave only a few remainders, so about 1 in
 *     8,000 survives, and only those get the exact root test.
 * Both tests are done 64 choices at a time: a table gives, for each divider,
 * a row of 64 yes/no marks, and the rows are combined in one step.
 *
 * The power is set by P (5 unless changed). Building with -DP=3 gives the
 * same search for cubes, which have many solutions of every shape. That
 * build is used only to test this program against a slow, plain search.
 *
 * Build:  gcc -O3 -march=native -o round_search round_search.c -lm
 * Run:    ./round_search e_min e_max k_min k_max c_depth b_depth n_depth o_depth
 * Output: one line "a b c d e" per solution (a and b carry their signs),
 *         then a final line starting with "DONE" and four checking counts.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef P
#define P 5
#endif

typedef unsigned __int128 u128;
typedef uint64_t u64;

/* The dividers used for the remainder puzzles: ones where P-th powers
   leave only a few remainders. */
#define NP 6
#define MAXM 71
#if P == 5
static const int MOD[NP] = {25, 31, 11, 41, 61, 71};
#define M0 25
#define M1 31
#define M2 11
#define M3 41
#define M4 61
#define M5 71
#elif P == 3
static const int MOD[NP] = {9, 7, 13, 19, 31, 37};
#define M0 9
#define M1 7
#define M2 13
#define M3 19
#define M4 31
#define M5 37
#else
#error "only P = 5 and P = 3 are set up"
#endif

static uint8_t FP[NP][MAXM];    /* FP[q][x]  = x^P mod divider q            */
static uint8_t ISP[NP][MAXM];   /* ISP[q][r] = 1 if r is a P-th power       */
static uint8_t TWO[NP][MAXM];   /* TWO[q][t] = 1 if t is a sum of two P-th powers */
static uint8_t TM[NP][64];      /* TM[q][n]  = n mod divider q, for n < 64  */

/* Rows of 64 marks. "x" is the remainder of the first number in the row.
   CDOWN[q][r][x]: mark n set when r - c^P is a sum of two powers, c = x - n
   CUP[q][r][x]:   mark n set when c^P - r is a sum of two powers, c = x + n
   BDOWN[q][t][x]: mark n set when t - b^P is a power,             b = x - n
   BUP[q][t][x]:   mark n set when b^P - t is a power,             b = x + n */
static u64 CDOWN[NP][MAXM][MAXM], CUP[NP][MAXM][MAXM];
static u64 BDOWN[NP][MAXM][MAXM], BUP[NP][MAXM][MAXM];

static void build_tables(void) {
    for (int q = 0; q < NP; q++) {
        int m = MOD[q];
        for (int x = 0; x < m; x++) {
            int r = 1;
            for (int t = 0; t < P; t++) r = (r * x) % m;
            FP[q][x] = (uint8_t)r;
            ISP[q][r] = 1;
        }
        for (int n = 0; n < 64; n++) TM[q][n] = (uint8_t)(n % m);
        for (int t = 0; t < m; t++)
            for (int x = 0; x < m; x++)
                if (ISP[q][(t - FP[q][x] + m) % m]) TWO[q][t] = 1;
    }
    for (int q = 0; q < NP; q++) {
        int m = MOD[q];
        for (int t = 0; t < m; t++)
            for (int x = 0; x < m; x++) {
                u64 cd = 0, cu = 0, bd = 0, bu = 0;
                for (int n = 0; n < 64; n++) {
                    int down = ((x - n) % m + m) % m;
                    int up = (x + n) % m;
                    int t_minus_down = (t - FP[q][down] + m) % m;
                    int up_minus_t = (FP[q][up] - t + m) % m;
                    if (TWO[q][t_minus_down]) cd |= (u64)1 << n;
                    if (TWO[q][up_minus_t]) cu |= (u64)1 << n;
                    if (ISP[q][t_minus_down]) bd |= (u64)1 << n;
                    if (ISP[q][up_minus_t]) bu |= (u64)1 << n;
                }
                CDOWN[q][t][x] = cd;
                CUP[q][t][x] = cu;
                BDOWN[q][t][x] = bd;
                BUP[q][t][x] = bu;
            }
    }
}

/* x mod the q-th divider, written out so the compiler can make it fast */
static inline int modq(u64 x, int q) {
    switch (q) {
        case 0: return (int)(x % M0);
        case 1: return (int)(x % M1);
        case 2: return (int)(x % M2);
        case 3: return (int)(x % M3);
        case 4: return (int)(x % M4);
        default: return (int)(x % M5);
    }
}

/* P-th power. For e and d this may wrap past 128 bits; that is fine,
   because only the difference e^P - d^P is used and it does fit. */
static inline u128 powP(u64 x) {
    u128 r = x;
    for (int t = 1; t < P; t++) r *= x;
    return r;
}

static inline double to_double(u128 x) {
    return (double)(u64)(x >> 64) * 18446744073709551616.0 + (double)(u64)x;
}

/* Biggest r with r^P <= x, exactly. Needs x < 2^124. */
static inline u64 top(u128 x) {
    if (x == 0) return 0;
    u64 r = (u64)pow(to_double(x), 1.0 / P);
    while (powP(r) > x) r--;
    while (powP(r + 1) <= x) r++;
    return r;
}

/* Same answer as top, but starts from a quicker single-precision guess.
   The two loops still make the result exact. */
static inline u64 top_fast(u128 x) {
    if (x == 0) return 0;
    u64 r = (u64)powf((float)to_double(x), 1.0f / P);
    while (powP(r) > x) r--;
    while (powP(r + 1) <= x) r++;
    return r;
}

static inline u64 low_bits(long n) {          /* the lowest n marks, n = 1..64 */
    return n >= 64 ? ~(u64)0 : (((u64)1 << n) - 1);
}

static unsigned long long n_under = 0, n_over = 0, n_below = 0, n_above = 0;
static long b_depth, n_depth;

static void report(int64_t a, int64_t b, u64 c, u64 d, u64 e) {
    printf("%lld %lld %llu %llu %llu\n", (long long)a, (long long)b,
           (unsigned long long)c, (unsigned long long)d, (unsigned long long)e);
    fflush(stdout);
}

/* Given T (what c left over) and its remainders, try b near top(T).
   over = 0: T = R - c^P, so b and a add to T.
   over = 1: T = c^P - R, so b and a must take T away: their signs flip. */
static inline void try_b(u128 T, const int *Tp, u64 c, u64 d, u64 e, int over) {
    u64 b_top = top_fast(T);
    int bp0[NP];
    for (int q = 0; q < NP; q++) bp0[q] = modq(b_top, q);
    int64_t sign = over ? -1 : 1;

    /* below: b = top(T) - i, and L = T - b^P must be a^P */
    for (long i0 = 0; i0 <= b_depth && b_top >= (u64)i0 + 1; i0 += 64) {
        u64 mask = low_bits(b_depth - i0 + 1);
        for (int q = 0; q < NP; q++) {
            int m = MOD[q];
            int x = (int)(((long)bp0[q] - (i0 % m) + m) % m);
            mask &= BDOWN[q][Tp[q]][x];
        }
        while (mask) {
            int n = __builtin_ctzll(mask);
            mask &= mask - 1;
            long i = i0 + n;
            if (b_top < (u64)i + 1) break;
            u64 b = b_top - i;
            if (b > c) continue;
            n_below++;
            u128 L = T - powP(b);
            u64 a = top(L);
            if (powP(a) == L && a <= b)
                report(sign * (int64_t)a, sign * (int64_t)b, c, d, e);
        }
    }

    /* above: b = top(T) + i, and L = b^P - T must be a^P, with a < b */
    for (long i0 = 1; i0 <= n_depth; i0 += 64) {
        u64 mask = low_bits(n_depth - i0 + 1);
        for (int q = 0; q < NP; q++) {
            int m = MOD[q];
            int x = (int)(((long)bp0[q] + (i0 % m)) % m);
            mask &= BUP[q][Tp[q]][x];
        }
        while (mask) {
            int n = __builtin_ctzll(mask);
            mask &= mask - 1;
            u64 b = b_top + i0 + n;
            if (b > c) break;
            n_above++;
            u128 L = powP(b) - T;
            u64 a = top(L);
            if (powP(a) == L && a >= 1 && a < b)
                report(-sign * (int64_t)a, sign * (int64_t)b, c, d, e);
        }
    }
}

int main(int argc, char **argv) {
    if (argc != 9) {
        fprintf(stderr,
                "usage: %s e_min e_max k_min k_max c_depth b_depth n_depth o_depth\n", argv[0]);
        return 2;
    }
    u64 e_min = strtoull(argv[1], 0, 10), e_max = strtoull(argv[2], 0, 10);
    u64 k_min = strtoull(argv[3], 0, 10), k_max = strtoull(argv[4], 0, 10);
    long c_depth = atol(argv[5]);
    b_depth = atol(argv[6]);
    n_depth = atol(argv[7]);
    long o_depth = atol(argv[8]);

    /* R is about P k e^(P-1). With an overshoot, c^P can be a little more.
       Both must stay well below 2^124 for the exact arithmetic. */
    long double r_max = (long double)P * (long double)k_max
                        * powl((long double)e_max, P - 1) * 2.0L;
    if (r_max > ldexpl(1.0L, 124)) {
        fprintf(stderr, "range too large for 128-bit arithmetic\n");
        return 3;
    }
    build_tables();

    for (u64 e = (e_min < 2 ? 2 : e_min); e <= e_max; e++) {
        u128 EP = powP(e);
        int ep[NP];
        for (int q = 0; q < NP; q++) ep[q] = FP[q][modq(e, q)];

        u64 k_hi = k_max < e - 1 ? k_max : e - 1;
        if (k_min > k_hi) continue;
        int dp[NP];                       /* remainders of d, counted down */
        for (int q = 0; q < NP; q++) dp[q] = modq(e - k_min, q);

        for (u64 k = k_min; k <= k_hi; k++) {
            u64 d = e - k;
            u128 R = EP - powP(d);
            int Rp[NP];
            for (int q = 0; q < NP; q++) {
                int m = MOD[q];
                int r = ep[q] - FP[q][dp[q]];
                Rp[q] = r < 0 ? r + m : r;
                dp[q] = dp[q] == 0 ? m - 1 : dp[q] - 1;   /* ready for next k */
            }
            u64 c_top = top(R);
            int cp0[NP];
            for (int q = 0; q < NP; q++) cp0[q] = modq(c_top, q);

            /* undershoot: c = c_top - j, 64 choices at a time */
            for (long j0 = 0; j0 <= c_depth && c_top >= (u64)j0 + 1; j0 += 64) {
                int cx[NP];
                u64 mask = low_bits(c_depth - j0 + 1);
                for (int q = 0; q < NP; q++) {
                    int m = MOD[q];
                    cx[q] = (int)(((long)cp0[q] - (j0 % m) + m) % m);
                    mask &= CDOWN[q][Rp[q]][cx[q]];
                }
                while (mask) {
                    int n = __builtin_ctzll(mask);
                    mask &= mask - 1;
                    long j = j0 + n;
                    if (c_top < (u64)j + 1) break;
                    u64 c = c_top - j;
                    if (c > d) continue;
                    n_under++;
                    int Tp[NP];
                    for (int q = 0; q < NP; q++) {
                        int m = MOD[q];
                        int y = cx[q] - TM[q][n];
                        if (y < 0) y += m;                 /* remainder of c */
                        int r = Rp[q] - FP[q][y];
                        Tp[q] = r < 0 ? r + m : r;
                    }
                    try_b(R - powP(c), Tp, c, d, e, 0);
                }
            }

            /* overshoot: c = c_top + j, j from 1, 64 choices at a time */
            for (long j0 = 1; j0 <= o_depth && c_top + j0 <= d; j0 += 64) {
                int cx[NP];
                u64 mask = low_bits(o_depth - j0 + 1);
                for (int q = 0; q < NP; q++) {
                    int m = MOD[q];
                    cx[q] = (int)(((long)cp0[q] + (j0 % m)) % m);
                    mask &= CUP[q][Rp[q]][cx[q]];
                }
                while (mask) {
                    int n = __builtin_ctzll(mask);
                    mask &= mask - 1;
                    u64 c = c_top + j0 + n;
                    if (c > d) break;
                    n_over++;
                    int Tp[NP];
                    for (int q = 0; q < NP; q++) {
                        int m = MOD[q];
                        int y = cx[q] + TM[q][n];
                        if (y >= m) y -= m;                /* remainder of c */
                        int r = FP[q][y] - Rp[q];
                        Tp[q] = r < 0 ? r + m : r;
                    }
                    try_b(powP(c) - R, Tp, c, d, e, 1);
                }
            }
        }
    }
    printf("DONE under=%llu over=%llu below=%llu above=%llu\n",
           n_under, n_over, n_below, n_above);
    return 0;
}
