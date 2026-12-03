/* face_factor.c  --  complete search of a face by factoring.

   The face (e, k) is the set of solutions with d = e - k. On it

        a^5 + b^5 + c^5 = G,      G = e^5 - d^5.

   Idea. a^5 + b^5 is always divisible by x = a + b. So x divides
   T = G - c^5. Turn that round: a prime p can divide x only when
   c^5 = G (mod p), and that pins c to one or five places mod p.

   So for one face:
     1. c runs over the largest of the three numbers, (G/3)^(1/5) .. G^(1/5).
     2. For every prime p up to the largest possible x, find the fifth
        roots of G mod p and mark the c they hit (a sieve). After that we
        know, for every c, all the primes below the limit that divide T.
     3. For every c, build the divisors x of T that are the right size
        (T^(1/5) <= x <= (16 T)^(1/5)) and have the right remainder mod 30
        (a + b + c = k mod 30). For each x the pair (a, b) is forced:
              ab = (5 x^2 - sqrt(5 x^4 + 20 T / x)) / 10.
     4. Anything reported is checked again with exact whole numbers.

   Nothing is assumed about the shape of a, b, c, so the face is searched
   completely. With a reach above 1, one or two of a, b, c may be negative
   (see "the search of one value G" below).

   Build:  gcc -O3 -march=native -o face_factor face_factor.c -lm
   Run:    ./face_factor e_min e_max k_min k_max [min_score [reach [kinds]]]
           ./face_factor selftest
   Prints one line "a b c d e" for every solution.
*/
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef uint32_t u32;

#define MAXF 26                 /* most distinct primes kept for one c */

/* ---------- small arithmetic ---------- */

static inline u64 mulmod(u64 a, u64 b, u64 p, double inv) {
    u64 q = (u64)((double)a * (double)b * inv);
    int64_t r = (int64_t)(a * b - q * p);
    if (r < 0) r += p;
    else if ((u64)r >= p) r -= p;
    return (u64)r;
}
static inline u64 powmod(u64 a, u64 n, u64 p, double inv) {
    u64 r = 1 % p;
    while (n) {
        if (n & 1) r = mulmod(r, a, p, inv);
        a = mulmod(a, a, p, inv);
        n >>= 1;
    }
    return r;
}
static inline u128 pow5(u64 x) { u128 y = (u128)x * x; return y * y * x; }

static u64 root5_floor(u128 G) {             /* largest r with r^5 <= G */
    u64 r = (u64)powl((long double)G, 0.2L);
    while (r > 0 && pow5(r) > G) r--;
    while (pow5(r + 1) <= G) r++;
    return r;
}
static u64 isqrt128(u128 D) {                /* floor of the square root */
    u64 s = (u64)sqrtl((long double)D);
    while ((u128)s * s > D) s--;
    while ((u128)(s + 1) * (s + 1) <= D) s++;
    return s;
}

/* ---------- primes and what is needed to take fifth roots ---------- */

static u32 NPR, *PR;            /* the primes */
static double *PINV;            /* 1 / p */
static unsigned char *KIND;     /* 0: one root   1: p = 1 mod 5   2: p = 1 mod 25 */
static u32 *EXPO;               /* exponent that gives a fifth root */
static u32 *ZETA;               /* a number of order 5 mod p (kinds 1, 2) */
static u32 *ETA, *TT, *S5, *MM; /* kind 2 only */

static void build_primes(u32 limit) {
    unsigned char *comp = calloc(limit + 1, 1);
    u32 n = 0;
    for (u32 i = 2; i <= limit; i++) {
        if (!comp[i]) { n++; for (u64 j = (u64)i * i; j <= limit; j += i) comp[j] = 1; }
    }
    PR = malloc(n * sizeof(u32)); PINV = malloc(n * sizeof(double));
    KIND = malloc(n); EXPO = malloc(n * sizeof(u32)); ZETA = calloc(n, sizeof(u32));
    ETA = calloc(n, sizeof(u32)); TT = calloc(n, sizeof(u32));
    S5 = calloc(n, sizeof(u32)); MM = calloc(n, sizeof(u32));
    NPR = 0;
    for (u32 p = 2; p <= limit; p++) {
        if (comp[p]) continue;
        u32 i = NPR++;
        double inv = 1.0 / p;
        PR[i] = p; PINV[i] = inv;
        u32 t = p - 1, s5 = 1;
        while (t % 5 == 0) { t /= 5; s5 *= 5; }
        if (s5 == 1) KIND[i] = 0;
        else if (s5 == 5) KIND[i] = 1;
        else KIND[i] = 2;
        u32 m = 0;                                  /* 5 * alpha = 1 + t * m */
        while ((1 + (u64)t * m) % 5) m++;
        EXPO[i] = (u32)((1 + (u64)t * m) / 5);
        if (KIND[i]) {
            for (u64 h = 2;; h++) {                 /* eta generates the 5-part */
                u64 eta = powmod(h, t, p, inv);
                u64 z = powmod(eta, s5 / 5, p, inv);
                if (z != 1) { ETA[i] = (u32)eta; ZETA[i] = (u32)z; break; }
            }
            TT[i] = t; S5[i] = s5; MM[i] = m % s5;
        }
    }
    free(comp);
}

/* Fifth roots of g mod the i-th prime. Returns how many (0, 1 or 5). */
static inline int roots5(u32 i, u64 g, u64 *out) {
    u64 p = PR[i];
    double inv = PINV[i];
    if (g == 0) { out[0] = 0; return 1; }
    if (KIND[i] == 0) { out[0] = powmod(g, EXPO[i], p, inv); return 1; }
    u64 r = powmod(g, EXPO[i], p, inv);
    if (KIND[i] == 1) {                              /* r^5 = g exactly when g has roots */
        u64 r2 = mulmod(r, r, p, inv);
        if (mulmod(mulmod(r2, r2, p, inv), r, p, inv) != g) return 0;
    } else {
        if (powmod(g, (p - 1) / 5, p, inv) != 1) return 0;
        u64 gt = powmod(g, TT[i], p, inv);          /* = eta^(5 j) for some j */
        u64 eta5 = powmod(ETA[i], 5, p, inv), w = 1;
        u32 j = 0;
        while (w != gt) { w = mulmod(w, eta5, p, inv); j++; }
        u64 back = (S5[i] - ((u64)j * MM[i]) % S5[i]) % S5[i];
        r = mulmod(r, powmod(ETA[i], back, p, inv), p, inv);
    }
    for (int k = 0; k < 5; k++) { out[k] = r; r = mulmod(r, ZETA[i], p, inv); }
    return 5;
}

/* ---------- remainder tests that need no searching ---------- */

#define NM 6
static const int MOD[NM] = {11, 25, 31, 41, 61, 71};
static unsigned char FIFTH[NM][71], TWO[NM][71], THREE[NM][71];

static void build_tables(void) {
    for (int t = 0; t < NM; t++) {
        int m = MOD[t];
        for (int a = 0; a < m; a++) {
            int v = 1; for (int j = 0; j < 5; j++) v = v * a % m;
            FIFTH[t][a] = (unsigned char)v;
        }
        for (int a = 0; a < m; a++) for (int b = 0; b < m; b++)
            TWO[t][(FIFTH[t][a] + FIFTH[t][b]) % m] = 1;
        for (int r = 0; r < m; r++) if (TWO[t][r]) for (int c = 0; c < m; c++)
            THREE[t][(r + FIFTH[t][c]) % m] = 1;
    }
}

/* ---------- how loaded a face is ----------

   For a modulus m, count the triples (a, b, c) mod m with
   a^5 + b^5 + c^5 = G (mod m), and divide by the plain average m^2.
   Above 1: this remainder helps. Below 1: it hurts. 0: impossible.
   Only triples that are not all divisible by p are counted here; these
   lift to every power of p in exactly one way. The triples that are all
   divisible by p add a second part when p^5 divides G:

        density(G) = table[G mod m] + p^2 * density(G / p^5)

   (checked against exact counting mod 2^13, 3^8, 5^6 and 11^5).
   The primes that matter: 5 (taken mod 125), the primes that are 1 mod 5
   (below 600 here), and any small prime that divides k, such as 2 and 3.
   For every other prime the density is 1. The weight is the product.

   One exception. When p divides both e and d, the second part would be
   solutions with all five numbers divisible by p: plain copies of smaller
   solutions. Those are left out, so the weight counts new solutions only.

   The score puts weight, chance and cost together:
        chance of a face   ~  weight * k^-0.4 * e^-1.6
        cost of a face     ~  k^0.2 * e^0.8
        score = weight * (k/100)^-0.6 * (e/3000000)^-2.4               */

#define NW_MAX 40
static int NW, WMOD[NW_MAX];
static unsigned short *WF5[NW_MAX];     /* fifth powers mod m */
static float *WDEN[NW_MAX];             /* the density for each remainder */

static void build_weights(void) {
    NW = 0;
    WMOD[NW++] = 125;
    for (int p = 11; p < 600; p += 10) {
        int prime = 1;
        for (int q = 3; q * q <= p; q += 2) if (p % q == 0) prime = 0;
        if (prime) WMOD[NW++] = p;
    }
    for (int t = 0; t < NW; t++) {
        int m = WMOD[t];
        WF5[t] = malloc(m * sizeof(unsigned short));
        WDEN[t] = malloc(m * sizeof(float));
        long *one = calloc(m, sizeof(long)), *two = calloc(m, sizeof(long)), *three = calloc(m, sizeof(long));
        for (int a = 0; a < m; a++) {
            long v = 1; for (int j = 0; j < 5; j++) v = v * a % m;
            WF5[t][a] = (unsigned short)v; one[v]++;
        }
        for (int x = 0; x < m; x++) if (one[x]) for (int y = 0; y < m; y++) two[(x + y) % m] += one[x] * one[y];
        for (int x = 0; x < m; x++) if (two[x]) for (int y = 0; y < m; y++) if (one[y]) three[(x + y) % m] += two[x] * one[y];
        three[0] -= (m == 125) ? 15625 : 1;       /* drop the triples all divisible by p */
        for (int g = 0; g < m; g++) WDEN[t][g] = (float)((double)three[g] / ((double)m * m));
        free(one); free(two); free(three);
    }
}
static double density_slow(int t, u64 p, u128 G) {   /* t < 0: a prime with no table */
    double b;
    if (t >= 0) b = WDEN[t][(int)(G % (u64)WMOD[t])];
    else b = (G % p) ? 1.0 : 1.0 - 1.0 / ((double)p * p);
    u64 p5 = p * p * p * p * p;
    if (G != 0 && G % p5 == 0) return b + (double)p * p * density_slow(t, p, G / p5);
    return b;
}
static const int PLAIN[] = {2, 3, 7, 13, 17, 19, 23, 29, 37, 43, 47};   /* small primes not 1 mod 5 */
static inline double face_weight(u64 e, u64 d, u128 G) {
    double w = 1.0;
    u64 k = e - d;
    for (int t = 0; t < NW; t++) {
        int m = WMOD[t], p = t ? m : 5;
        int g = (WF5[t][e % m] + m - WF5[t][d % m]) % m;
        if (g % p != 0) w *= WDEN[t][g];
        else if (e % (u64)p == 0) w *= WDEN[t][(int)(G % (u64)m)];
        else w *= density_slow(t, (u64)p, G);
    }
    for (unsigned i = 0; i < sizeof(PLAIN) / sizeof(PLAIN[0]); i++)
        if (k % PLAIN[i] == 0) {
            u64 p = (u64)PLAIN[i];
            if (e % p == 0) w *= 1.0 - 1.0 / ((double)p * p);
            else w *= density_slow(-1, p, G);
        }
    return w;
}

/* ---------- the search of one value G ----------

   Three kinds of triple give  a^5 + b^5 + c^5 = G  (G > 0):

     kind 0   + + +    G = a^5 + b^5 + c^5      c the largest, c <= G^(1/5)
     kind 1   + + -    G = x^5 + y^5 - v^5      v from 1 up to reach * G^(1/5)
     kind 2   + - -    G = c^5 - m^5 - n^5      c from G^(1/5) up to reach * G^(1/5)

   In each kind one number (c or v) is walked by the sieve, and the other
   two are a pair of positive numbers with a known sum of fifth powers T:
     kind 0: T = G - c^5      kind 1: T = G + v^5      kind 2: T = c^5 - G
   The pair sum divides T, which pins c or v mod every prime (see the top).
   With e the largest of the five numbers in size, these three kinds are
   every way to have none, one or two negative numbers on a face.        */

static unsigned char *OKF;       /* per c: passes the remainder test */
static u32 *START, *CUR;         /* per c: where its primes begin in HITS */
static u32 *HITS;                /* the primes, c after c */
static u64 HITCAP;
static u32 *ROOTS;               /* per prime: first places hit (up to 5) */
static unsigned char *NROOT;
static u64 CAP, PRIME_LIMIT;

typedef void (*report_fn)(long long a, long long b, long long c, void *ctx);

static struct {
    u128 T; u64 c, xlo, xhi; int want; int nf; int kind;
    u64 pf[MAXF]; int ex[MAXF];
    report_fn report; void *ctx;
    u64 tried;
} W;

static void try_x(u64 x) {
    if (x < W.xlo) return;
    if (W.want >= 0 && (int)(x % 30) != W.want) return;
    W.tried++;
    u128 x2 = (u128)x * x;
    u128 D = 5 * x2 * x2 + 20 * (W.T / x);
    u64 s = isqrt128(D);
    if ((u128)s * s != D) return;
    if ((u128)s > 5 * x2) return;
    u128 num = 5 * x2 - s;
    if (num % 10) return;
    u128 q = num / 10;
    if (4 * q > x2) return;
    u128 m2 = x2 - 4 * q;
    u64 m = isqrt128(m2);
    if ((u128)m * m != m2 || ((x - m) & 1)) return;
    u64 a = (x - m) / 2, b = (x + m) / 2;
    if (a < 1) return;
    if (W.kind == 0 && b > W.c) return;           /* c is the largest */
    if (pow5(a) + pow5(b) != W.T) return;
    if (W.kind == 0) W.report((long long)a, (long long)b, (long long)W.c, W.ctx);
    else if (W.kind == 1) W.report((long long)a, (long long)b, -(long long)W.c, W.ctx);
    else W.report(-(long long)a, -(long long)b, (long long)W.c, W.ctx);
}
static void divisors(int i, u64 x) {
    if (i == W.nf) { try_x(x); return; }
    divisors(i + 1, x);
    for (int j = 0; j < W.ex[i]; j++) {
        if (x > W.xhi / W.pf[i]) return;
        x *= W.pf[i];
        divisors(i + 1, x);
    }
}

/* want30 = remainder of a + b + c (with signs) mod 30, or -1 for no such demand. */
static void search_kind(u128 G, int want30, int kind, double reach,
                        report_fn report, void *ctx, u64 *n_c, u64 *n_x) {
    u64 top = root5_floor(G), lo, hi;
    u128 Tmax;
    if (kind == 0) {
        lo = root5_floor(G / 3);
        if (3 * pow5(lo) < G) lo++;
        hi = top;
        if (lo > hi) return;
        Tmax = G - pow5(lo);
    } else if (kind == 1) {
        lo = 1; hi = (u64)(reach * (double)top);
        if (lo > hi) return;
        Tmax = G + pow5(hi);
    } else {
        lo = top + 1; hi = (u64)(reach * (double)top);
        if (lo > hi) return;
        Tmax = pow5(hi) - G;
    }
    u64 L = hi - lo + 1;
    u64 xmax = (u64)(pow((double)Tmax, 0.2) * 1.741101127) + 2;   /* largest pair sum */
    if (kind == 0 && xmax > 2 * top) xmax = 2 * top;
    if (L + 1 > CAP || xmax > PRIME_LIMIT) { fprintf(stderr, "face too large for the tables\n"); exit(3); }

    int gm[NM];
    for (int t = 0; t < NM; t++) gm[t] = (int)(G % (u64)MOD[t]);
    for (u64 off = 0; off < L; off++) {
        u64 c = lo + off;
        int ok = 1;
        for (int t = 0; t < NM && ok; t++) {
            int m = MOD[t], f = FIFTH[t][c % m];
            int r = kind == 0 ? gm[t] - f + m : (kind == 1 ? gm[t] + f : f - gm[t] + m);
            ok = TWO[t][r % m];
        }
        OKF[off] = (unsigned char)ok;
    }
    memset(START, 0, (L + 1) * sizeof(u32));

    /* first pass: fifth roots for every prime, and count the hits */
    u64 ghi = (u64)(G >> 64), glo = (u64)G;
    u32 np = 0;
    for (u32 i = 0; i < NPR && PR[i] <= xmax; i++, np++) {
        u64 p = PR[i];
        u64 two64 = (((u64)1 << 63) % p) * 2 % p;
        u64 g = (mulmod(ghi % p, two64, p, PINV[i]) + glo % p) % p;
        u64 r[5];
        int nr = roots5(i, g, r);
        NROOT[i] = (unsigned char)nr;
        u64 lm = lo % p;
        for (int k = 0; k < nr; k++) {
            u64 rr = (kind == 1 && r[k]) ? p - r[k] : r[k];    /* kind 1: v^5 = -G */
            u64 off = rr >= lm ? rr - lm : rr + p - lm;
            ROOTS[5 * (u64)i + k] = (u32)off;
            for (; off < L; off += p) START[off + 1] += OKF[off];
        }
    }
    u64 total = 0;
    for (u64 off = 0; off < L; off++) {
        u32 n = START[off + 1];
        START[off] = (u32)total; CUR[off] = (u32)total;
        total += n;
    }
    START[L] = (u32)total;
    if (total > HITCAP) {
        HITCAP = total + total / 4 + 1024;
        free(HITS); HITS = malloc(HITCAP * sizeof(u32));
    }
    /* second pass: write the primes down, c after c */
    for (u32 i = 0; i < np; i++) {
        u32 p = PR[i];
        for (int k = 0; k < NROOT[i]; k++)
            for (u64 off = ROOTS[5 * (u64)i + k]; off < L; off += p)
                if (OKF[off]) HITS[CUR[off]++] = p;
    }

    W.report = report; W.ctx = ctx; W.kind = kind;
    for (u64 off = 0; off < L; off++) {
        if (!OKF[off]) continue;
        u64 c = lo + off;
        u128 c5 = pow5(c);
        u128 T = kind == 0 ? G - c5 : (kind == 1 ? G + c5 : c5 - G);
        if (T < 2) continue;
        (*n_c)++;
        W.T = T; W.c = c; W.nf = 0;
        double t5 = pow((double)T, 0.2);            /* a little wide on both sides; */
        W.xlo = (u64)(t5 * 0.999999999);            /* every x is tested exactly later */
        W.xhi = (u64)(t5 * 1.741101127) + 1;        /* 16^(1/5) = 1.7411011 */
        if (kind == 0 && W.xhi > 2 * c) W.xhi = 2 * c;
        if (want30 < 0) W.want = -1;
        else {
            int c30 = (int)(c % 30);
            int w = kind == 0 ? want30 - c30 : (kind == 1 ? want30 + c30 : c30 - want30);
            W.want = ((w % 30) + 30) % 30;
        }
        u128 rest = T;
        for (u32 j = START[off]; j < START[off + 1] && W.nf < MAXF; j++) {
            u64 p = HITS[j];
            int e = 1;                               /* the sieve says p divides T */
            if (T % (p * p) == 0) {
                e = 0;
                while (rest % p == 0) { rest /= p; e++; }
            }
            W.pf[W.nf] = p; W.ex[W.nf] = e; W.nf++;
        }
        u64 before = W.tried;
        divisors(0, 1);
        *n_x += W.tried - before;
    }
}

/* ---------- how much chance each kind carries ----------
   chance of a face = weight * COEF * G^-0.4, from counting how many
   triples of each kind have a value near G.                              */
static double coef_kind(int kind, double reach) {
    if (kind == 0) return 0.0866;
    double sum = 0;
    int n = 200000;
    if (kind == 1) {
        if (reach <= 0) return 0;
        double h = reach / n;
        for (int i = 0; i < n; i++) { double t = (i + 0.5) * h; sum += pow(1 + t * t * t * t * t, -0.6) * h; }
    } else {
        if (reach <= 1) return 0;
        double smax = pow(reach - 1, 0.4), h = smax / n;       /* t = 1 + s^2.5 */
        for (int i = 0; i < n; i++) {
            double s = (i + 0.5) * h, t = 1 + pow(s, 2.5);
            sum += pow(t * t * t * t * t - 1, -0.6) * 2.5 * pow(s, 1.5) * h;
        }
    }
    return 0.19 * sum;
}

/* ---------- the ways to run ---------- */

static void print_solution(long long a, long long b, long long c, void *ctx) {
    u64 *ed = ctx;
    printf("%lld %lld %lld %llu %llu\n", a, b, c, (unsigned long long)ed[1], (unsigned long long)ed[0]);
    fflush(stdout);
}

static int NHIT;
static void sort3(long long *v) {
    for (int i = 0; i < 3; i++) for (int j = i + 1; j < 3; j++)
        if (v[j] < v[i]) { long long x = v[i]; v[i] = v[j]; v[j] = x; }
}
static void catch_solution(long long a, long long b, long long c, void *ctx) {
    long long *want = ctx, got[3] = {a, b, c};
    sort3(got);
    if (got[0] == want[0] && got[1] == want[1] && got[2] == want[2]) NHIT++;
}

static u64 rnd_state = 88172645463325252ULL;
static u64 rnd(void) { rnd_state ^= rnd_state << 13; rnd_state ^= rnd_state >> 7; rnd_state ^= rnd_state << 17; return rnd_state; }

static void setup(u64 top_max, double reach) {
    double r = reach > 1 ? reach : 1;
    CAP = (u64)(r * (double)top_max) + 64;
    double span = 1.7412 * pow(1 + r * r * r * r * r, 0.2);
    if (span < 2) span = 2;
    PRIME_LIMIT = (u64)(span * (double)top_max) + 64;
    build_primes((u32)PRIME_LIMIT);
    build_tables();
    OKF = malloc(CAP);
    START = malloc((CAP + 1) * sizeof(u32));
    CUR = malloc((CAP + 1) * sizeof(u32));
    ROOTS = malloc(5 * (u64)NPR * sizeof(u32));
    NROOT = malloc(NPR);
    HITCAP = 0; HITS = NULL;
}

int main(int argc, char **argv) {
    if (argc == 2 && !strcmp(argv[1], "selftest")) {
        double reach = 3.0;
        setup(1300000, reach);
        /* 1. every fifth root is a true fifth root, and none is missed (small primes) */
        u64 bad = 0;
        for (u32 i = 0; i < NPR && PR[i] < 3000; i++) {
            u64 p = PR[i];
            for (u64 g = 0; g < p; g++) {
                u64 r[5]; int nr = roots5(i, g, r);
                int truth = 0;
                for (u64 c = 0; c < p; c++) if (powmod(c, 5, p, PINV[i]) == g) truth++;
                if (truth != nr) bad++;
                for (int k = 0; k < nr; k++) if (powmod(r[k], 5, p, PINV[i]) != g) bad++;
            }
        }
        for (u32 i = 0; i < NPR; i++) {              /* all primes, random g */
            u64 p = PR[i], c = rnd() % p, g = powmod(c, 5, p, PINV[i]);
            u64 r[5]; int nr = roots5(i, g, r), seen = 0;
            for (int k = 0; k < nr; k++) {
                if (powmod(r[k], 5, p, PINV[i]) != g) bad++;
                if (r[k] == c) seen = 1;
            }
            if (!seen) bad++;
        }
        printf("fifth roots: %u primes checked, %llu errors\n", NPR, (unsigned long long)bad);
        /* 2. planted triples of every kind and size must be found again */
        u64 sizes[] = {50, 400, 3000, 20000, 150000, 1000000};
        int all_missed = 0;
        for (int kind = 0; kind < 3; kind++) {
            int tests = 0, missed = 0;
            for (int s = 0; s < 6; s++) {
                int reps = s < 4 ? 400 : (s == 4 ? 100 : 25);
                for (int t = 0; t < reps; t++) {
                    u64 v[3];
                    for (int j = 0; j < 3; j++) v[j] = 1 + rnd() % sizes[s];
                    if (t % 5 == 0) v[1] = v[0];                    /* equal numbers */
                    if (t % 7 == 0) v[0] = 1 + rnd() % 30;          /* one tiny number */
                    if (kind == 1 && t % 4 == 1) v[2] = v[1] + 1 + rnd() % 50;   /* near cancelling */
                    long long w[3];
                    u128 G;
                    if (kind == 0) {
                        G = pow5(v[0]) + pow5(v[1]) + pow5(v[2]);
                        w[0] = (long long)v[0]; w[1] = (long long)v[1]; w[2] = (long long)v[2];
                    } else if (kind == 1) {                         /* v[2] is the negative one */
                        if (pow5(v[0]) + pow5(v[1]) <= pow5(v[2])) continue;
                        G = pow5(v[0]) + pow5(v[1]) - pow5(v[2]);
                        if ((double)v[2] > reach * (double)root5_floor(G) - 1) continue;
                        w[0] = (long long)v[0]; w[1] = (long long)v[1]; w[2] = -(long long)v[2];
                    } else {                                        /* v[2] positive, the others negative */
                        if (pow5(v[0]) + pow5(v[1]) >= pow5(v[2])) continue;
                        G = pow5(v[2]) - pow5(v[0]) - pow5(v[1]);
                        if ((double)v[2] > reach * (double)root5_floor(G) - 1) continue;
                        w[0] = -(long long)v[0]; w[1] = -(long long)v[1]; w[2] = (long long)v[2];
                    }
                    int sum30 = (int)((((w[0] + w[1] + w[2]) % 30) + 30) % 30);
                    int want = (t % 3 == 0) ? -1 : sum30;
                    sort3(w);
                    u64 nc = 0, nx = 0;
                    NHIT = 0;
                    search_kind(G, want, kind, reach, catch_solution, w, &nc, &nx);
                    tests++;
                    if (NHIT != 1) missed++;
                }
            }
            printf("planted triples, kind %d: %d tried, %d missed\n", kind, tests, missed);
            all_missed += missed;
        }
        printf("%s\n", (bad == 0 && all_missed == 0) ? "PASS" : "FAIL");
        return (bad == 0 && all_missed == 0) ? 0 : 1;
    }
    if (argc == 4 && !strcmp(argv[1], "weight")) {
        build_weights();
        u64 e = strtoull(argv[2], 0, 10), k = strtoull(argv[3], 0, 10);
        printf("%.4f\n", face_weight(e, e - k, pow5(e) - pow5(e - k)));
        return 0;
    }
    if (argc == 7 && !strcmp(argv[1], "scan")) {      /* scan e_min e_max k_min k_max e_step */
        build_weights();
        u64 e0 = strtoull(argv[2], 0, 10), e1 = strtoull(argv[3], 0, 10);
        u64 k0 = strtoull(argv[4], 0, 10), k1 = strtoull(argv[5], 0, 10), step = strtoull(argv[6], 0, 10);
        double thr[] = {0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192};
        double nf[16] = {0}, cost[16] = {0}, ch[16] = {0};
        for (u64 e = e0; e <= e1; e += step) {
            double e_ch = pow((double)e, -1.6), e_sc = pow((double)e / 3.0e6, -2.4), e_co = pow((double)e / 3.0e6, 0.8);
            for (u64 k = k0; k <= k1 && k < e; k++) {
                double w = face_weight(e, e - k, pow5(e) - pow5(e - k));
                double sc = w * pow((double)k / 100.0, -0.6) * e_sc;
                double c = w * pow(5.0 * (double)k, -0.4) * e_ch;
                double co = pow((double)k / 50.0, 0.2) * e_co;
                for (int i = 0; i < 16; i++) if (sc >= thr[i] && w > 0) { nf[i] += 1; cost[i] += co; ch[i] += c; }
            }
        }
        printf("One cost unit = one face at e = 3 million, k = 50. Chance must be multiplied by COEF.\n");
        printf("score>=   faces        cost units   chance/COEF\n");
        for (int i = 0; i < 16; i++)
            printf("%6.0f   %.3e   %.3e   %.6f\n", thr[i], nf[i] * step, cost[i] * step, ch[i] * step);
        return 0;
    }
    if (argc < 5 || argc > 8) {
        fprintf(stderr, "usage: face_factor e_min e_max k_min k_max [min_score [reach [kinds]]]\n"
                        "       face_factor selftest | weight e k | scan e_min e_max k_min k_max e_step\n"
                        "  reach: how far the walked number may go, in units of G^(1/5) (0 = positive numbers only)\n"
                        "  kinds: 1 = + + +,  2 = + + -,  4 = + - -,  add them up (default: all that reach allows)\n");
        return 2;
    }
    double min_score = argc >= 6 ? atof(argv[5]) : 0.0;
    double reach = argc >= 7 ? atof(argv[6]) : 0.0;
    int kinds = argc >= 8 ? atoi(argv[7]) : (reach > 1 ? 7 : 1);
    if (reach <= 1) kinds &= 1;
    build_weights();
    u64 e_min = strtoull(argv[1], 0, 10), e_max = strtoull(argv[2], 0, 10);
    u64 k_min = strtoull(argv[3], 0, 10), k_max = strtoull(argv[4], 0, 10);
    if (e_max >= 20000000ULL || reach > 6) { fprintf(stderr, "range too large for 128-bit arithmetic\n"); return 3; }
    u64 kk = k_max < e_max ? k_max : e_max - 1;
    u128 Gmax = pow5(e_max) - pow5(e_max - kk);
    setup(root5_floor(Gmax) + 2, reach);
    double coef = 0;
    for (int kind = 0; kind < 3; kind++) if (kinds >> kind & 1) coef += coef_kind(kind, reach);
    u64 faces = 0, kept = 0, n_c = 0, n_x = 0;
    double chance_all = 0, chance_kept = 0;
    double *KCH = malloc((k_max + 1) * sizeof(double)), *KSC = malloc((k_max + 1) * sizeof(double));
    for (u64 k = 1; k <= k_max; k++) {
        KCH[k] = coef * pow(5.0 * (double)k, -0.4);
        KSC[k] = pow((double)k / 100.0, -0.6);
    }
    for (u64 e = e_min; e <= e_max; e++) {
        double e_ch = pow((double)e, -1.6), e_sc = pow((double)e / 3.0e6, -2.4);
        for (u64 k = k_min; k <= k_max && k < e; k++) {
            u64 ed[2] = {e, e - k};
            u128 G = pow5(e) - pow5(e - k);
            faces++;
            double w = face_weight(e, e - k, G);
            double ch = w * KCH[k] * e_ch;
            chance_all += ch;
            if (w * KSC[k] * e_sc < min_score || w == 0.0) continue;
            chance_kept += ch;
            kept++;
            for (int kind = 0; kind < 3; kind++)
                if (kinds >> kind & 1)
                    search_kind(G, (int)(k % 30), kind, reach, print_solution, ed, &n_c, &n_x);
        }
    }
    printf("DONE faces=%llu searched=%llu c_tested=%llu x_tested=%llu chance_all=%.6e chance_searched=%.6e coef=%.4f\n",
           (unsigned long long)faces, (unsigned long long)kept,
           (unsigned long long)n_c, (unsigned long long)n_x, chance_all, chance_kept, coef);
    return 0;
}
