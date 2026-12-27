/* sph_interval.h
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 MXCSR directed-rounding
 * C99 interval arithmetic, interval Taylor polynomials, interval LDL^T inertia,
 * and interval linear-system enclosure (max dimension 13).
 *
 * Strict C99 compliant under:
 *   gcc -std=c99 -pedantic-errors -Wall -Wextra -Werror -O2 -fno-fast-math \
 *       -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin
 */
#ifndef SPH_INTERVAL_H
#define SPH_INTERVAL_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

/* ==================== MXCSR Directed Rounding (Zero-libm) ==================== */
/* MXCSR control bits:
 *   bit 15 (0x8000): FTZ (Flush-To-Zero)          -- MUST be 0
 *   bits 14:13 (0x6000): RC (Rounding Control)    -- 0x0000 near, 0x2000 -inf, 0x4000 +inf
 *   bit 6  (0x0040): DAZ (Denormals-Are-Zeros)    -- MUST be 0
 */
#define MXCSR_RC_MASK  0x6000u
#define MXCSR_FTZ_DAZ  0x8040u
#define MXCSR_ENV_MASK (MXCSR_RC_MASK | MXCSR_FTZ_DAZ)
#define MXCSR_RC_NEAR  0x0000u
#define MXCSR_RC_DOWN  0x2000u
#define MXCSR_RC_UP    0x4000u

static unsigned int get_mxcsr(void) {
    unsigned int m = 0;
    __asm__ volatile ("stmxcsr %0" : "=m"(m) : : "memory");
    return m;
}

static void set_mxcsr(unsigned int m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m) : "memory");
}

static __attribute__((noinline)) void set_round_up(void) {
    unsigned int m = get_mxcsr();
    m = (m & ~MXCSR_ENV_MASK) | MXCSR_RC_UP; /* RC=+inf, FTZ=0, DAZ=0 */
    set_mxcsr(m);
}

static __attribute__((noinline)) void set_round_down(void) {
    unsigned int m = get_mxcsr();
    m = (m & ~MXCSR_ENV_MASK) | MXCSR_RC_DOWN; /* RC=-inf, FTZ=0, DAZ=0 */
    set_mxcsr(m);
}

static __attribute__((noinline)) void set_round_near(void) {
    unsigned int m = get_mxcsr();
    m = (m & ~MXCSR_ENV_MASK) | MXCSR_RC_NEAR; /* RC=nearest-even, FTZ=0, DAZ=0 */
    set_mxcsr(m);
}

/* Startup verification of active MXCSR rounding control and gradual underflow
 * (FTZ=0, DAZ=0). Aborts if the CPU/compiler environment violates directed rounding. */
static __attribute__((noinline)) int verify_rounding_env(void) {
    volatile double one = 1.0;
    volatile double tiny = 0x1.0p-100;
    volatile double min_norm = 0x1.0p-1022;
    volatile double half = 0.5;
    double up1, up2, dn1, dn2, sub, sub2;

    set_round_up();
    if ((get_mxcsr() & MXCSR_ENV_MASK) != MXCSR_RC_UP) return 0;
    up1 = one + tiny;
    up2 = one - tiny;
    if (!(up1 > one && up2 == one)) return 0;
    if (!((-one) + tiny > -one)) return 0;

    /* Gradual underflow test: proves FTZ=0 (sub > 0) and DAZ=0 (sub + sub == min_norm) */
    sub = min_norm * half;
    if (!(sub > 0.0 && sub < min_norm)) return 0;
    sub2 = sub + sub;
    if (!(sub2 == min_norm)) return 0;

    set_round_down();
    if ((get_mxcsr() & MXCSR_ENV_MASK) != MXCSR_RC_DOWN) return 0;
    dn1 = one - tiny;
    dn2 = one + tiny;
    if (!(dn1 < one && dn2 == one)) return 0;

    set_round_near();
    if ((get_mxcsr() & MXCSR_ENV_MASK) != MXCSR_RC_NEAR) return 0;
    if (!((one + tiny) == one && (one - tiny) == one)) return 0;

    set_round_up();
    if ((get_mxcsr() & MXCSR_ENV_MASK) != MXCSR_RC_UP) return 0;
    return 1;
}

static int g_bad = 0;

/* ==================== Directed-Rounding Interval Type ==================== */
/* Represents [-n, h] under persistent MXCSR rounding mode RC = +inf, FTZ=0, DAZ=0. */
typedef struct { double n, h; } I;

static double dmax(double a, double b) { return a > b ? a : b; }
static double dmin(double a, double b) { return a < b ? a : b; }
static double dabs(double a) { return a < 0.0 ? -a : a; }

static I ipt(double x) {
    I r; r.n = -x; r.h = x;
    if (!(x <= 1e300 && x >= -1e300)) g_bad = 1;
    return r;
}

static I iiv(double a, double b) {
    I r; r.n = -a; r.h = b;
    if (!(a <= b && a >= -1e300 && b <= 1e300)) g_bad = 1;
    return r;
}

static double ilo(I a) { return -a.n; }
static double ihi(I a) { return a.h; }
static double imag(I a) { return dmax(dabs(a.n), dabs(a.h)); }
static double iwid(I a) { return a.h + a.n; }

static __attribute__((noinline)) double imid(I a) {
    double m;
    set_round_near();
    m = 0.5 * (a.h - a.n);
    set_round_up();
    return m;
}

static I iadd(I a, I b) {
    I r; r.n = a.n + b.n; r.h = a.h + b.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I ineg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static I isub(I a, I b) { return iadd(a, ineg(b)); }

static I imul(I a, I b) {
    I r;
    double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = dmax(dmax(an * bn, ah * bh), dmax((-an) * bh, ah * (-bn)));
    r.n = dmax(dmax(an * (-bn), (-ah) * bh), dmax(an * bh, ah * bn));
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I isq(I a) {
    I r;
    double l = -a.n, h = a.h;
    double m = dmax(dabs(l), dabs(h));
    double s = dmin(dabs(l), dabs(h));
    r.h = m * m;
    r.n = (l <= 0.0 && h >= 0.0) ? 0.0 : ((-s) * s);
    if (!(r.h <= 1e300)) g_bad = 1;
    return r;
}

static I iinv(I a) {
    I r;
    if (!(-a.n > 0.0 || a.h < 0.0)) {
        g_bad = 1; r.n = 1e300; r.h = 1e300; return r;
    }
    r.h = 1.0 / (-a.n);
    r.n = (-1.0) / a.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I idiv(I a, I b) { return imul(a, iinv(b)); }
static I irat(int64_t p, int64_t q) { return idiv(ipt((double)p), ipt((double)q)); }
static I iscale(I a, double c) { return imul(a, ipt(c)); }
static I ihull(I a, I b) { I r; r.n = dmax(a.n, b.n); r.h = dmax(a.h, b.h); return r; }
static I isym(double r) { return iiv(-r, r); }
static int ipos(I a) { return (-a.n) > 0.0; }
static int ineg_s(I a) { return a.h < 0.0; }
static int isubset(I a, I b) { return (-a.n >= -b.n) && (a.h <= b.h); }
static int iinter(I a, I b, I *out) {
    double lo = dmax(-a.n, -b.n);
    double hi = dmin(a.h, b.h);
    if (lo > hi) return 0;
    out->n = -lo;
    out->h = hi;
    return 1;
}

/* Software sqrt (zero hardware sqrt, zero libm), rigorously outward-rounded */
static __attribute__((noinline)) double nsqrt_guess(double x) {
    double y;
    int k;
    set_round_near();
    if (!(x > 0.0)) { set_round_up(); return 0.0; }
    y = x > 1.0 ? x : 1.0;
    for (k = 0; k < 80; k++) {
        double z = 0.5 * (y + x / y);
        if (dabs(z - y) <= 1e-15 * z) { y = z; break; }
        y = z;
    }
    set_round_up();
    return y;
}

static I isqrt(I a) {
    I r;
    double xlo = -a.n, xhi = a.h, y, e;
    if (!(xlo >= 0.0 && xhi < 1e300)) { g_bad = 1; return ipt(0.0); }
    if (xhi == 0.0) return ipt(0.0);
    y = nsqrt_guess(xhi);
    if (y <= 0.0) y = 1e-150;
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        double s = -((-y) * y);
        if (s >= xhi) break;
        y = y + e;
        e = e * 2.0;
    }
    r.h = y;
    if (xlo == 0.0) { r.n = 0.0; return r; }
    y = nsqrt_guess(xlo);
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        if (y <= 0.0) { y = 0.0; break; }
        if (y * y <= xlo) break;
        y = -((-y) + e);
        e = e * 2.0;
    }
    r.n = -y;
    return r;
}

static inline I isqrt_int(int n) { return isqrt(ipt((double)n)); }

/* ==================== Exact Hex (%a) & Outward Rational Printing ==================== */
/* Never relies on glibc decimal printf respecting MXCSR: %a is lossless IEEE-754
 * binary64, and outward decimal rationals are certified via irat() inequalities. */

static void print_iv_hex(I a) {
    printf("[%a, %a]", ilo(a), ihi(a));
}

/* Returns tightest int64_t u such that x <= ilo(irat(u, scale)),
 * rigorously certifying x <= u / scale. */
static int64_t cert_ub_rat(double x, int64_t scale) {
    int64_t u;
    if (!(x >= -1e9 && x <= 1e9 && scale > 0 && scale <= 1000000000LL)) {
        g_bad = 1;
        return 0;
    }
    set_round_near();
    u = (int64_t)(x * (double)scale);
    set_round_up();
    while (x > ilo(irat(u, scale))) u++;
    while (x <= ilo(irat(u - 1, scale))) u--;
    return u;
}

/* Returns tightest int64_t l such that x >= ihi(irat(l, scale)),
 * rigorously certifying l / scale <= x. */
static int64_t cert_lb_rat(double x, int64_t scale) {
    int64_t l;
    if (!(x >= -1e9 && x <= 1e9 && scale > 0 && scale <= 1000000000LL)) {
        g_bad = 1;
        return 0;
    }
    set_round_near();
    l = (int64_t)(x * (double)scale);
    set_round_up();
    while (x < ihi(irat(l, scale))) l--;
    while (x >= ihi(irat(l + 1, scale))) l++;
    return l;
}

/* Print exact integer-scaled rational n / 10^digits without floating-point printf. */
static void print_dec_rat(int64_t num, int digits) {
    int64_t scale = 1;
    int d;
    for (d = 0; d < digits; d++) scale *= 10;
    if (num < 0) {
        printf("-");
        num = -num;
    }
    printf("%lld.%0*lld", (long long)(num / scale), digits, (long long)(num % scale));
}

static void print_iv_outward(I a, int digits) {
    int64_t scale = 1;
    int d;
    for (d = 0; d < digits; d++) scale *= 10;
    int64_t lo_n = cert_lb_rat(ilo(a), scale);
    int64_t hi_n = cert_ub_rat(ihi(a), scale);
    printf("[");
    print_dec_rat(lo_n, digits);
    printf(", ");
    print_dec_rat(hi_n, digits);
    printf("]");
}

/* Deterministic dyadic quantization (2^-32) for heuristic guesses so O0 == O2 */
static __attribute__((noinline)) double to_dyadic32(double x) {
    double s = 4294967296.0; /* 2^32 */
    int64_t k;
    set_round_near();
    if (x > 1e6) x = 1e6;
    if (x < -1e6) x = -1e6;
    k = (int64_t)(x * s + (x >= 0.0 ? 0.5 : -0.5));
    x = (double)k / s;
    set_round_up();
    return x;
}

/* ==================== Small Matrix Operations (n <= 13) ==================== */

#define MAXN 13

/* Sequence-point-safe symmetric store (never writes diagonal twice in one expression) */
static inline void imat_set_sym(I M[MAXN][MAXN], int i, int j, I v) {
    M[i][j] = v;
    if (i != j) M[j][i] = v;
}

/* Exact midpoint real Gauss-Jordan inverse (runs under round_near, heuristic only;
 * rigor comes from subsequent interval verification ||I - R*A|| < 1). */
static __attribute__((noinline)) int real_mat_inv(int n, double A[MAXN][MAXN], double R[MAXN][MAXN]) {
    double M[MAXN][2 * MAXN];
    int i, j, k, piv;
    set_round_near();
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            M[i][j] = A[i][j];
            M[i][n + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (i = 0; i < n; i++) {
        double best = dabs(M[i][i]);
        piv = i;
        for (k = i + 1; k < n; k++) {
            if (dabs(M[k][i]) > best) { best = dabs(M[k][i]); piv = k; }
        }
        if (!(best > 1e-30)) { set_round_up(); return 0; }
        if (piv != i) {
            for (j = 0; j < 2 * n; j++) {
                double t = M[i][j]; M[i][j] = M[piv][j]; M[piv][j] = t;
            }
        }
        double d = M[i][i];
        for (j = 0; j < 2 * n; j++) M[i][j] /= d;
        for (k = 0; k < n; k++) {
            if (k != i) {
                double f = M[k][i];
                for (j = 0; j < 2 * n; j++) M[k][j] -= f * M[i][j];
            }
        }
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            /* Quantize to exact dyadic so O0 == O2 bit-identically */
            double s = 4294967296.0;
            double v = M[i][n + j];
            if (v > 1e6) v = 1e6;
            if (v < -1e6) v = -1e6;
            int64_t q = (int64_t)(v * s + (v >= 0.0 ? 0.5 : -0.5));
            R[i][j] = (double)q / s;
        }
    }
    set_round_up();
    return 1;
}

/* Certified interval matrix inverse of A (n x n) via Krawczyk/Neumann bound.
 * If returns 1, then EVERY real matrix in A is invertible and its inverse lies in Ainv.
 * If symmetric=1, intersects Ainv[i][j] and Ainv[j][i] (valid when A is symmetric). */
static inline int imat_inv(int n, I A[MAXN][MAXN], I Ainv[MAXN][MAXN], int symmetric) {
    double Amid[MAXN][MAXN], R[MAXN][MAXN];
    I E[MAXN][MAXN];
    double rho = 0.0;
    int i, j, k;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Amid[i][j] = imid(A[i][j]);
    if (!real_mat_inv(n, Amid, R)) return 0;
    /* E = I - R * A */
    for (i = 0; i < n; i++) {
        double rsum = 0.0;
        for (j = 0; j < n; j++) {
            I s = (i == j) ? ipt(1.0) : ipt(0.0);
            for (k = 0; k < n; k++) s = isub(s, imul(ipt(R[i][k]), A[k][j]));
            E[i][j] = s;
            rsum = rsum + imag(s);
        }
        if (rsum > rho) rho = rsum;
    }
    if (!(rho < 0.9)) return 0;
    double inv_1mr = ihi(iinv(isub(ipt(1.0), ipt(rho))));
    for (j = 0; j < n; j++) {
        I ERj[MAXN];
        double err_er = 0.0;
        for (i = 0; i < n; i++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(E[i][k], ipt(R[k][j])));
            ERj[i] = s;
            if (imag(s) > err_er) err_er = imag(s);
        }
        double rad = rho * inv_1mr * err_er;
        if (!(rad < 1e100)) return 0;
        for (i = 0; i < n; i++) {
            Ainv[i][j] = iadd(iadd(ipt(R[i][j]), ERj[i]), isym(rad));
        }
    }
    if (symmetric) {
        for (i = 0; i < n; i++) {
            for (j = i + 1; j < n; j++) {
                I inter;
                if (!iinter(Ainv[i][j], Ainv[j][i], &inter)) { g_bad = 1; return 0; }
                imat_set_sym(Ainv, i, j, inter);
            }
        }
    }
    return !g_bad;
}

/* Certified interval LDL^T inertia of a symmetric n x n interval matrix A.
 * Returns 1 iff EVERY pivot D[i] strictly avoids 0; sets *n_neg, *n_pos, *min_piv_out.
 * By Sylvester's Law of Inertia, EVERY real symmetric matrix in A has EXACTLY
 * (*n_neg, 0, *n_pos) eigenvalues. */
static int isym_ldlt_inertia(int n, I A[MAXN][MAXN], int *n_neg, int *n_pos, double *min_piv_out) {
    I W[MAXN][MAXN];
    int i, j, k;
    int neg = 0, pos = 0;
    double mpiv = 1e300;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            W[i][j] = A[i][j];

    for (k = 0; k < n; k++) {
        int best = -1;
        double best_lo = 0.0;
        for (i = k; i < n; i++) {
            double lo = 0.0;
            if (ipos(W[i][i])) lo = ilo(W[i][i]);
            else if (ineg_s(W[i][i])) lo = -ihi(W[i][i]);
            if (lo > best_lo) { best_lo = lo; best = i; }
        }
        if (best < 0) return 0;
        if (best != k) {
            for (j = 0; j < n; j++) {
                I t = W[k][j]; W[k][j] = W[best][j]; W[best][j] = t;
            }
            for (i = 0; i < n; i++) {
                I t = W[i][k]; W[i][k] = W[i][best]; W[i][best] = t;
            }
        }
        I d = W[k][k];
        if (ipos(d)) { pos++; if (ilo(d) < mpiv) mpiv = ilo(d); }
        else if (ineg_s(d)) { neg++; if (-ihi(d) < mpiv) mpiv = -ihi(d); }
        else return 0;

        I invd = iinv(d);
        for (i = k + 1; i < n; i++) {
            I lik = imul(W[i][k], invd);
            for (j = i; j < n; j++) {
                I v = isub(W[i][j], imul(lik, W[k][j]));
                imat_set_sym(W, i, j, v);
            }
        }
    }
    if (g_bad) return 0;
    if (n_neg) *n_neg = neg;
    if (n_pos) *n_pos = pos;
    if (min_piv_out) *min_piv_out = mpiv;
    return 1;
}

static inline int isym_posdef(int n, I A[MAXN][MAXN], double *min_piv_out) {
    int neg = 0, pos = 0;
    if (!isym_ldlt_inertia(n, A, &neg, &pos, min_piv_out)) return 0;
    return (neg == 0 && pos == n);
}

/* ==================== Taylor Arithmetic (Order PDEG = 8: degree 7 + O(h^8) rem) ==================== */

#define PDEG 8

typedef struct { I c[PDEG + 1]; } T;

static inline void tmat_set_sym(T M[MAXN][MAXN], int i, int j, T v) {
    M[i][j] = v;
    if (i != j) M[j][i] = v;
}

static inline void tmat_set_sym_c(T M[MAXN][MAXN], int i, int j, int k, I v) {
    M[i][j].c[k] = v;
    if (i != j) M[j][i].c[k] = v;
}

static T tzero(void) {
    T r; int k;
    for (k = 0; k <= PDEG; k++) r.c[k] = ipt(0.0);
    return r;
}

static I tmul_k(const T *a, const T *b, int k) {
    I s = ipt(0.0);
    int j;
    for (j = 0; j <= k; j++) s = iadd(s, imul(a->c[j], b->c[k - j]));
    return s;
}

static I tsq_k(const T *a, int k) {
    I s = ipt(0.0);
    int j;
    for (j = 0; j < k - j; j++) {
        I p = imul(a->c[j], a->c[k - j]);
        s = iadd(s, iadd(p, p));
    }
    if ((k & 1) == 0) s = iadd(s, isq(a->c[k >> 1]));
    return s;
}

static inline I tdiv_k(const T *a, const T *b, const T *q, int k) {
    I s = a->c[k];
    int j;
    for (j = 0; j < k; j++) s = isub(s, imul(q->c[j], b->c[k - j]));
    return idiv(s, b->c[0]);
}

static I teval(const T *a, int deg, I x) {
    I s = a->c[deg];
    int k;
    for (k = deg - 1; k >= 0; k--) s = iadd(imul(s, x), a->c[k]);
    return s;
}

#endif /* SPH_INTERVAL_H */
