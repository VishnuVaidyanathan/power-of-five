/*
 * Round-paper search for a^5 + b^5 + c^5 + d^5 = e^5, written in C for speed.
 *
 * Same method as round_search.py. We peel one number at a time, each time
 * taking a number close to the biggest that fits:
 *
 *     d = e - k            k = k_min .. k_max
 *     c = top(R) - j       j = 0 .. c_depth       R = e^5 - d^5
 *     b = top(T) - i       i = 0 .. b_depth       T = R - c^5
 *     a = exact fifth root of what is left, if it has one
 *
 * top(x) is the biggest whole number whose fifth power fits in x.
 * With neg = 1, a may also be negative: then b = top(T) + 1 and
 * b^5 - T must be a fifth power.
 *
 * Exactness: every number is held as an exact 128-bit whole number.
 * There are no estimates in the final answer.
 *
 * Speed: remainder puzzles (divide by 25, 31, 11, 41, 61, 71) are used twice.
 *   - On T: if T cannot be a sum of two fifth powers for some divider, that
 *     choice of c is skipped before any root is taken.
 *   - On the last leftover: a fifth power can leave only a few remainders,
 *     so about 1 leftover in 8,000 survives, and only those get the exact
 *     root test.
 * Both tests are done 64 choices at a time: a table gives, for each divider,
 * a row of 64 yes/no marks, and the rows are combined in one step.
 *
 * Build:  gcc -O3 -march=native -o round_search round_search.c -lm
 * Run:    ./round_search e_min e_max k_min k_max c_depth b_depth neg
 * Output: one line "a b c d e" per solution, then a final line starting
 *         with "DONE" that also gives two counts used for checking.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;

/* The dividers used for the remainder puzzles. 25 is not a prime, but fifth
   powers leave only 0, 1, 7, 18, 24 when divided by 25, so it works too. */
#define NP 6
#define MAXM 71
static const int MOD[NP] = {25, 31, 11, 41, 61, 71};

static uint8_t F5[NP][MAXM];    /* F5[q][x]  = x^5 mod divider q            */
static uint8_t IS5[NP][MAXM];   /* IS5[q][r] = 1 if r is a fifth power      */
static uint8_t TWO[NP][MAXM];   /* TWO[q][t] = 1 if t is a sum of two fifth powers */
static uint8_t NEG[NP][MAXM][MAXM];   /* NEG[q][t][x] = 1 if x^5 - t is a fifth power */
static uint8_t TM[NP][64];      /* TM[q][n] = n mod divider q, for n < 64   */

/* CMASK[q][r][x]: mark n (0..63) is set when R - c^5 can be a sum of two
   fifth powers, where R leaves r and c = (number leaving x) - n.           */
static u64 CMASK[NP][MAXM][MAXM];
/* BMASK[q][t][x]: mark n is set when T - b^5 can be a fifth power, where
   T leaves t and b = (number leaving x) - n.                               */
static u64 BMASK[NP][MAXM][MAXM];

static void build_tables(void) {
    for (int q = 0; q < NP; q++) {
        int m = MOD[q];
        for (int x = 0; x < m; x++) {
            int r = 1;
            for (int t = 0; t < 5; t++) r = (r * x) % m;
            F5[q][x] = (uint8_t)r;
            IS5[q][r] = 1;
        }
        for (int n = 0; n < 64; n++) TM[q][n] = (uint8_t)(n % m);
    }
    for (int q = 0; q < NP; q++) {
        int m = MOD[q];
        for (int t = 0; t < m; t++)
            for (int x = 0; x < m; x++) {
                if (IS5[q][(t - F5[q][x] + m) % m]) TWO[q][t] = 1;
                NEG[q][t][x] = IS5[q][(F5[q][x] - t + m) % m];
            }
    }
    for (int q = 0; q < NP; q++) {
        int m = MOD[q];
        for (int t = 0; t < m; t++)
            for (int x = 0; x < m; x++) {
                u64 cm = 0, bm = 0;
                for (int n = 0; n < 64; n++) {
                    int y = ((x - n) % m + m) % m;           /* the number, n steps down */
                    int left = (t - F5[q][y] + m) % m;
                    if (TWO[q][left]) cm |= (u64)1 << n;
                    if (IS5[q][left]) bm |= (u64)1 << n;
                }
                CMASK[q][t][x] = cm;
                BMASK[q][t][x] = bm;
            }
    }
}

/* x mod the q-th divider, written out so the compiler can make it fast */
static inline int modq(u64 x, int q) {
    switch (q) {
        case 0: return (int)(x % 25);
        case 1: return (int)(x % 31);
        case 2: return (int)(x % 11);
        case 3: return (int)(x % 41);
        case 4: return (int)(x % 61);
        default: return (int)(x % 71);
    }
}

/* Fifth power. For e and d this may wrap past 128 bits; that is fine,
   because only the difference e^5 - d^5 is used and it does fit. */
static inline u128 pow5(u64 x) {
    u128 x2 = (u128)x * x;
    return x2 * x2 * x;
}

static inline double to_double(u128 x) {
    return (double)(u64)(x >> 64) * 18446744073709551616.0 + (double)(u64)x;
}

/* Biggest r with r^5 <= x, exactly. Needs x < 2^125. */
static inline u64 top5(u128 x) {
    if (x == 0) return 0;
    u64 r = (u64)pow(to_double(x), 0.2);
    while (pow5(r) > x) r--;
    while (pow5(r + 1) <= x) r++;
    return r;
}

/* Same answer as top5, but starts from a quicker single-precision guess.
   The two loops still make the result exact. */
static inline u64 top5_fast(u128 x) {
    if (x == 0) return 0;
    u64 r = (u64)powf((float)to_double(x), 0.2f);
    while (pow5(r) > x) r--;
    while (pow5(r + 1) <= x) r++;
    return r;
}

static inline u64 low_bits(long n) {          /* the lowest n marks, n = 1..64 */
    return n >= 64 ? ~(u64)0 : (((u64)1 << n) - 1);
}

static void report(int64_t a, u64 b, u64 c, u64 d, u64 e) {
    printf("%lld %llu %llu %llu %llu\n", (long long)a, (unsigned long long)b,
           (unsigned long long)c, (unsigned long long)d, (unsigned long long)e);
    fflush(stdout);
}

int main(int argc, char **argv) {
    if (argc != 8) {
        fprintf(stderr, "usage: %s e_min e_max k_min k_max c_depth b_depth neg\n", argv[0]);
        return 2;
    }
    u64 e_min = strtoull(argv[1], 0, 10), e_max = strtoull(argv[2], 0, 10);
    u64 k_min = strtoull(argv[3], 0, 10), k_max = strtoull(argv[4], 0, 10);
    long c_depth = atol(argv[5]), b_depth = atol(argv[6]);
    int neg = atoi(argv[7]);

    /* R is about 5 k e^4. It must stay below 2^124 for the exact arithmetic. */
    long double r_max = 5.0L * (long double)k_max * powl((long double)e_max, 4);
    if (r_max > ldexpl(1.0L, 124)) {
        fprintf(stderr, "range too large for 128-bit arithmetic\n");
        return 3;
    }
    build_tables();
    unsigned long long n_j = 0, n_leaf = 0;   /* counts, used only for checking */

    for (u64 e = (e_min < 2 ? 2 : e_min); e <= e_max; e++) {
        u128 E5 = pow5(e);
        int ep[NP];
        for (int q = 0; q < NP; q++) ep[q] = F5[q][modq(e, q)];

        u64 k_hi = k_max < e - 1 ? k_max : e - 1;
        if (k_min > k_hi) continue;
        int dp[NP];                       /* remainders of d, counted down */
        for (int q = 0; q < NP; q++) dp[q] = modq(e - k_min, q);

        for (u64 k = k_min; k <= k_hi; k++) {
            u64 d = e - k;
            u128 R = E5 - pow5(d);
            int Rp[NP];
            for (int q = 0; q < NP; q++) {
                int m = MOD[q];
                int r = ep[q] - F5[q][dp[q]];
                Rp[q] = r < 0 ? r + m : r;
                dp[q] = dp[q] == 0 ? m - 1 : dp[q] - 1;   /* ready for next k */
            }
            u64 c_top = top5(R);
            int cp0[NP];
            for (int q = 0; q < NP; q++) cp0[q] = modq(c_top, q);

            /* choices of c, 64 at a time */
            for (long j0 = 0; j0 <= c_depth && c_top >= (u64)j0 + 1; j0 += 64) {
                int cx[NP];               /* remainders of c_top - j0 */
                u64 cmask = low_bits(c_depth - j0 + 1);
                for (int q = 0; q < NP; q++) {
                    int m = MOD[q];
                    cx[q] = (int)(((long)cp0[q] - (j0 % m) + m) % m);
                    cmask &= CMASK[q][Rp[q]][cx[q]];
                }
                while (cmask) {
                    int n = __builtin_ctzll(cmask);
                    cmask &= cmask - 1;
                    long j = j0 + n;
                    if (c_top < (u64)j + 1) break;
                    u64 c = c_top - j;
                    if (c > d) continue;
                    n_j++;

                    int Tp[NP];
                    for (int q = 0; q < NP; q++) {
                        int m = MOD[q];
                        int y = cx[q] - TM[q][n];
                        if (y < 0) y += m;                 /* remainder of c */
                        int r = Rp[q] - F5[q][y];
                        Tp[q] = r < 0 ? r + m : r;
                    }
                    u128 T = R - pow5(c);
                    u64 b_top = top5_fast(T);
                    int bp0[NP];
                    for (int q = 0; q < NP; q++) bp0[q] = modq(b_top, q);

                    /* a negative: b just above top(T), and b^5 - T = n^5 */
                    if (neg && b_top + 1 <= c) {
                        u64 b = b_top + 1;
                        int pass = 1;
                        for (int q = 0; q < NP; q++) {
                            int x = bp0[q] + 1 == MOD[q] ? 0 : bp0[q] + 1;
                            if (!NEG[q][Tp[q]][x]) { pass = 0; break; }
                        }
                        if (pass) {
                            u128 L = pow5(b) - T;
                            u64 nn = top5(L);
                            if (pow5(nn) == L && nn >= 1 && nn < b)
                                report(-(int64_t)nn, b, c, d, e);
                        }
                    }

                    /* a positive or zero: choices of b, 64 at a time */
                    for (long i0 = 0; i0 <= b_depth && b_top >= (u64)i0 + 1; i0 += 64) {
                        u64 bmask = low_bits(b_depth - i0 + 1);
                        for (int q = 0; q < NP; q++) {
                            int m = MOD[q];
                            int bx = (int)(((long)bp0[q] - (i0 % m) + m) % m);
                            bmask &= BMASK[q][Tp[q]][bx];
                        }
                        while (bmask) {
                            int n2 = __builtin_ctzll(bmask);
                            bmask &= bmask - 1;
                            long i = i0 + n2;
                            if (b_top < (u64)i + 1) break;
                            u64 b = b_top - i;
                            if (b > c) continue;
                            n_leaf++;
                            u128 L = T - pow5(b);
                            u64 a = top5(L);
                            if (pow5(a) == L && a <= b) report((int64_t)a, b, c, d, e);
                        }
                    }
                }
            }
        }
    }
    printf("DONE j_pass=%llu leaf_pass=%llu\n", n_j, n_leaf);
    return 0;
}
