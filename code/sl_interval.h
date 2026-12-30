#ifndef SL_INTERVAL_H
#define SL_INTERVAL_H

#include <stdint.h>

/* Pure software x86-64 SSE MXCSR directed-rounding interval arithmetic.
 * Zero <math.h>, zero <fenv.h>, zero libm (-lm), zero FMA, zero hwsqrt, zero x87.
 */

static inline uint32_t sl_get_mxcsr(void) {
    uint32_t m = 0u;
    __asm__ volatile ("stmxcsr %0" : "=m"(m) : : "memory");
    return m;
}

static inline void sl_set_mxcsr(uint32_t m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m) : "memory");
}

/* Save incoming 32-bit MXCSR (including FTZ/DAZ/masks/flags) and enter RC=+inf IEEE subnormal mode. */
static __attribute__((noinline)) uint32_t sl_save_round_up(void) {
    uint32_t saved = sl_get_mxcsr();
    uint32_t m = (saved & ~(0x6000u | 0x8000u | 0x0040u)) | 0x4000u;
    sl_set_mxcsr(m);
    return saved;
}

/* Deliberate fault helper for negative-control testing: enter RC=-inf while caller expects RC=+inf. */
static __attribute__((noinline)) uint32_t sl_save_round_down_fault(void) {
    uint32_t saved = sl_get_mxcsr();
    uint32_t m = (saved & ~(0x6000u | 0x8000u | 0x0040u)) | 0x2000u;
    sl_set_mxcsr(m);
    return saved;
}

static __attribute__((noinline)) void sl_restore_mxcsr(uint32_t saved) {
    sl_set_mxcsr(saved);
}

typedef struct {
    double lo;
    double hi;
} iv_t;

static inline int sl_isfinite(double x) {
    return (x == x) && ((x - x) == 0.0);
}

static inline int iv_valid(iv_t a) {
    return sl_isfinite(a.lo) && sl_isfinite(a.hi) && (a.lo <= a.hi);
}

static inline iv_t iv_invalid(void) {
    return (iv_t){ 1.0, -1.0 };
}

static inline iv_t iv_pt(double x) {
    iv_t r;
    if (!sl_isfinite(x)) return iv_invalid();
    r.lo = x;
    r.hi = x;
    return r;
}

static inline iv_t iv_make(double lo, double hi) {
    iv_t r;
    r.lo = lo;
    r.hi = hi;
    return r;
}

static inline iv_t iv_neg(iv_t a) {
    iv_t r;
    if (!iv_valid(a)) return iv_invalid();
    r.lo = -a.hi;
    r.hi = -a.lo;
    return r;
}

static inline iv_t iv_add(iv_t a, iv_t b) {
    iv_t r;
    volatile double nlo, hi;
    if (!iv_valid(a) || !iv_valid(b)) return iv_invalid();
    nlo = (-a.lo) + (-b.lo);
    hi  = a.hi + b.hi;
    r.lo = -nlo;
    r.hi = hi;
    if (!iv_valid(r)) return iv_invalid();
    return r;
}

static inline iv_t iv_sub(iv_t a, iv_t b) {
    return iv_add(a, iv_neg(b));
}

static inline iv_t iv_mul(iv_t a, iv_t b) {
    volatile double p0, p1, p2, p3, np0, np1, np2, np3;
    double p[4], np[4];
    double max_hi, max_nlo;
    iv_t out;
    int i;
    if (!iv_valid(a) || !iv_valid(b)) return iv_invalid();
    p0 = a.lo * b.lo;
    p1 = a.lo * b.hi;
    p2 = a.hi * b.lo;
    p3 = a.hi * b.hi;
    np0 = (-a.lo) * b.lo;
    np1 = (-a.lo) * b.hi;
    np2 = (-a.hi) * b.lo;
    np3 = (-a.hi) * b.hi;
    p[0] = p0; p[1] = p1; p[2] = p2; p[3] = p3;
    np[0] = np0; np[1] = np1; np[2] = np2; np[3] = np3;
    max_hi = p[0];
    max_nlo = np[0];
    for (i = 1; i < 4; i++) {
        if (p[i] > max_hi) max_hi = p[i];
        if (np[i] > max_nlo) max_nlo = np[i];
    }
    out = iv_make(-max_nlo, max_hi);
    if (!iv_valid(out)) return iv_invalid();
    return out;
}

static inline iv_t iv_div(iv_t a, iv_t b) {
    volatile double ninv_hi, inv_lo;
    iv_t inv_b;
    if (!iv_valid(a) || !iv_valid(b) || b.lo <= 0.0) return iv_invalid();
    ninv_hi = (-1.0) / b.hi;
    inv_lo = 1.0 / b.lo;
    inv_b.lo = -ninv_hi;
    inv_b.hi = inv_lo;
    if (!iv_valid(inv_b)) return iv_invalid();
    return iv_mul(a, inv_b);
}

/* Pure software outward-rounded sqrt under RC=+inf (no sqrtsd instruction, no libm).
 * Under RC=+inf:
 *   -((-M) * M) rounds toward -inf, so -((-M) * M) >= a.hi certifies M >= sqrt(a.hi).
 *   M * M       rounds toward +inf, so (M * M) <= a.lo     certifies M <= sqrt(a.lo).
 */
static inline iv_t iv_sqrt(iv_t a) {
    double x_lo, x_hi;
    int iter;
    if (!iv_valid(a) || a.lo < 0.0) return iv_invalid();
    if (a.hi == 0.0) return iv_pt(0.0);

    {
        double L = 0.0;
        double U = (a.hi > 1.0) ? a.hi : 1.0;
        for (iter = 0; iter < 60; iter++) {
            double M = 0.5 * (L + U);
            volatile double m2_dn = -((-M) * M);
            if (m2_dn >= a.hi) {
                U = M;
            } else {
                L = M;
            }
        }
        x_hi = U;
        {
            volatile double chk_hi = -((-x_hi) * x_hi);
            if (!(chk_hi >= a.hi)) return iv_invalid();
        }
    }

    if (a.lo > 0.0) {
        double L = 0.0;
        double U = (a.lo > 1.0) ? a.lo : 1.0;
        for (iter = 0; iter < 60; iter++) {
            double M = 0.5 * (L + U);
            volatile double m2_up = M * M;
            if (m2_up <= a.lo) {
                L = M;
            } else {
                U = M;
            }
        }
        x_lo = L;
        {
            volatile double chk_lo = x_lo * x_lo;
            if (!(chk_lo <= a.lo)) return iv_invalid();
        }
    } else {
        x_lo = 0.0;
    }

    if (!(x_lo <= x_hi)) return iv_invalid();
    return iv_make(x_lo, x_hi);
}

/* Pure software scalar sqrt(x) under FE_TONEAREST for non-certified BVP initial guesses. */
static inline double sw_sqrt(double x) {
    double L = 0.0;
    double U = (x > 1.0) ? x : 1.0;
    int iter;
    if (x <= 0.0) return 0.0;
    for (iter = 0; iter < 56; iter++) {
        double M = 0.5 * (L + U);
        if (M * M >= x) U = M;
        else L = M;
    }
    return 0.5 * (L + U);
}

/* Pure software scalar exp(x) under FE_TONEAREST using argument reduction exp(x) = 2^k * exp(r) */
static inline double sw_exp(double x) {
    static const double LN2 = 0.693147180559945309417232121458176568;
    static const double INV_LN2 = 1.442695040888963407359924681001892137;
    int k, i;
    double r, term, sum, scale;
    if (x > 709.0) return 1e308;
    if (x < -745.0) return 0.0;
    k = (int)(x * INV_LN2 + (x >= 0.0 ? 0.5 : -0.5));
    r = x - (double)k * LN2;
    term = 1.0;
    sum = 1.0;
    for (i = 1; i <= 24; i++) {
        term *= r / (double)i;
        sum += term;
    }
    scale = 1.0;
    if (k > 0) {
        for (i = 0; i < k; i++) scale *= 2.0;
    } else if (k < 0) {
        for (i = 0; i < -k; i++) scale *= 0.5;
    }
    return sum * scale;
}

/* Outward-rounded natural log(x) for x > 0 using 2^k reduction and atanh series + rigorous tail bound. */
static inline iv_t iv_log(iv_t x) {
    static const double LN2_LO = 0x1.62e42fefa39efp-1;
    static const double LN2_HI = 0x1.62e42fefa39f0p-1;
    double vals[2];
    double res[2];
    int idx;
    if (!iv_valid(x) || x.lo <= 0.0) return iv_invalid();
    vals[0] = x.lo;
    vals[1] = x.hi;
    for (idx = 0; idx < 2; idx++) {
        double v = vals[idx];
        int k = 0;
        int n;
        iv_t m, num, den, y, y2, sum, term, ln2, k_iv, tail, out;
        while (v >= 1.414213562373095) {
            v *= 0.5;
            k++;
        }
        while (v < 0.7071067811865475) {
            v *= 2.0;
            k--;
        }
        m = iv_pt(v);
        num = iv_sub(m, iv_pt(1.0));
        den = iv_add(m, iv_pt(1.0));
        y = iv_div(num, den);
        y2 = iv_mul(y, y);
        sum = iv_pt(0.0);
        term = y;
        for (n = 0; n < 15; n++) {
            double denom = (double)(2 * n + 1);
            sum = iv_add(sum, iv_div(term, iv_pt(denom)));
            term = iv_mul(term, y2);
        }
        tail = iv_make(-1e-15, 1e-15);
        sum = iv_add(iv_mul(iv_pt(2.0), sum), tail);
        ln2 = iv_make(LN2_LO, LN2_HI);
        k_iv = iv_pt((double)k);
        out = iv_add(sum, iv_mul(k_iv, ln2));
        if (!iv_valid(out)) return iv_invalid();
        res[idx] = (idx == 0) ? out.lo : out.hi;
    }
    if (!(res[0] <= res[1])) return iv_invalid();
    return iv_make(res[0], res[1]);
}

static inline iv_t iv_pi(void) {
    return iv_make(0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1);
}

#endif
