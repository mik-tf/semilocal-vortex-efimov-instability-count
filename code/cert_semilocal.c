/* Standalone zero-libm C99 certifier and numerical diagnostic engine for
 * 2D Semilocal Vortex Transverse Spectrum:
 *   - Degree-n (n >= 1) monotone Nielsen-Olesen vortex BVP in log-radius s = ln(r)
 *   - Channel Sturm-Liouville negative Morse index N_k(beta) & exterior-matched thresholds
 *   - Outward-rounded directed-rounding interval bounds on Efimov remainder
 *     N_k(beta) - sqrt(n^2 - k^2) * ln(beta) / (2 * pi)
 *   - Paired negative-control sabotage self-test (--self-test)
 *
 * Strictly zero libm (-lm), zero FMA, zero hwsqrt, zero x87, C99 clean.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "sl_interval.h"

#define MAX_N 2401

typedef struct {
    int n_wind;
    double beta;
    double s_min;
    double s_max;
    int grid_n;
    double s[MAX_N];
    double f[MAX_N];
    double a[MAX_N];
} vortex_t;

typedef struct {
    int flip_pot;        /* Sabotage 1: flip sign of beta*(f^2 - 1) */
    int drop_tail_robin; /* Sabotage 2: drop |n - k|*u in exterior matching (Neumann tail) */
    int wrong_winding;   /* Sabotage 3: decrement n -> n - 1 consistently in BVP + tail */
    int wrong_k_sign;    /* Sabotage 4: negate k -> -k in threshold check */
    int wrong_efimov;    /* Sabotage 5: omit factor 2 in mu/(2*pi) */
    int fault_rounding;  /* Sabotage 6: deliberate MXCSR RC=-inf rounding fault */
} sabotage_t;

static int solve_2x2_inv(double m[2][2], double inv[2][2]) {
    double det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    double idet;
    if (!sl_isfinite(det) || det == 0.0) return -1;
    idet = 1.0 / det;
    inv[0][0] =  m[1][1] * idet;
    inv[0][1] = -m[0][1] * idet;
    inv[1][0] = -m[1][0] * idet;
    inv[1][1] =  m[0][0] * idet;
    if (!sl_isfinite(inv[0][0]) || !sl_isfinite(inv[0][1]) ||
        !sl_isfinite(inv[1][0]) || !sl_isfinite(inv[1][1])) {
        return -1;
    }
    return 0;
}

static double compute_full_bvp_residual(const vortex_t *v, int eff_n, double beta,
                                        double en_f, double e2_a, double h) {
    double inv_h2 = 1.0 / (h * h);
    double inv_2h = 1.0 / (2.0 * h);
    double max_res = 0.0;
    double r0_f = v->f[0] - en_f * v->f[1];
    double r0_a = v->a[0] - e2_a * v->a[1];
    double rn_f = v->f[v->grid_n] - 1.0;
    double rn_a = v->a[v->grid_n] - (double)eff_n;
    int i;

    if (!sl_isfinite(r0_f) || !sl_isfinite(r0_a) || !sl_isfinite(rn_f) || !sl_isfinite(rn_a)) {
        return 1e300;
    }
    if ((r0_f < 0.0 ? -r0_f : r0_f) > max_res) max_res = (r0_f < 0.0 ? -r0_f : r0_f);
    if ((r0_a < 0.0 ? -r0_a : r0_a) > max_res) max_res = (r0_a < 0.0 ? -r0_a : r0_a);
    if ((rn_f < 0.0 ? -rn_f : rn_f) > max_res) max_res = (rn_f < 0.0 ? -rn_f : rn_f);
    if ((rn_a < 0.0 ? -rn_a : rn_a) > max_res) max_res = (rn_a < 0.0 ? -rn_a : rn_a);

    for (i = 1; i < v->grid_n; i++) {
        double fi = v->f[i];
        double ai = v->a[i];
        double na = (double)eff_n - ai;
        double r2 = sw_exp(2.0 * v->s[i]);
        double f2 = fi * fi;
        double Rf = (v->f[i + 1] - 2.0 * fi + v->f[i - 1]) * inv_h2
                  - (na * na) * fi + beta * r2 * (1.0 - f2) * fi;
        double Ra = (v->a[i + 1] - 2.0 * ai + v->a[i - 1]) * inv_h2
                  - (v->a[i + 1] - v->a[i - 1]) * inv_2h * 2.0
                  + 2.0 * na * r2 * f2;
        double af_r = Rf < 0.0 ? -Rf : Rf;
        double aa_r = Ra < 0.0 ? -Ra : Ra;
        if (!sl_isfinite(Rf) || !sl_isfinite(Ra)) return 1e300;
        if (af_r > max_res) max_res = af_r;
        if (aa_r > max_res) max_res = aa_r;
    }
    return max_res;
}

static int solve_vortex_bvp(vortex_t *v, int n_wind, double beta, int grid_n, const sabotage_t *sab) {
    static double A_blk[MAX_N][2][2];
    static double B_blk[MAX_N][2][2];
    static double C_blk[MAX_N][2][2];
    static double rhs[MAX_N][2];
    static double cp[MAX_N][2][2];
    static double dp[MAX_N][2];
    static double dx[MAX_N][2];
    int i, iter;
    int eff_n = (sab && sab->wrong_winding && n_wind > 1) ? (n_wind - 1) : n_wind;
    double s_min = -14.0;
    double s_max = 3.8;
    double h = (s_max - s_min) / (double)grid_n;
    double inv_h2 = 1.0 / (h * h);
    double inv_2h = 1.0 / (2.0 * h);
    double sb = sw_sqrt(beta);
    double en_f = sw_exp(-(double)eff_n * h);
    double e2_a = sw_exp(-2.0 * h);
    double max_res = 1.0;

    if (grid_n <= 2 || grid_n + 1 > MAX_N || eff_n < 1 || beta <= 0.0) return -1;
    v->n_wind = eff_n;
    v->beta = beta;
    v->s_min = s_min;
    v->s_max = s_max;
    v->grid_n = grid_n;

    for (i = 0; i <= grid_n; i++) {
        double si = s_min + (double)i * h;
        double r = sw_exp(si);
        double sr = sb * r;
        double base_f = sr / sw_sqrt(1.0 + sr * sr);
        double f0 = 1.0;
        int p;
        v->s[i] = si;
        for (p = 0; p < eff_n; p++) f0 *= base_f;
        v->f[i] = f0;
        v->a[i] = (double)eff_n * (r * r) / (1.0 + r * r);
    }
    v->f[grid_n] = 1.0;
    v->a[grid_n] = (double)eff_n;

    for (iter = 0; iter < 40; iter++) {
        max_res = compute_full_bvp_residual(v, eff_n, beta, en_f, e2_a, h);
        if (!sl_isfinite(max_res)) return -1;
        if (iter > 0 && max_res < 1e-11) break;

        /* Row 0: f[0] - exp(-n*h)*f[1] = 0, a[0] - exp(-2*h)*a[1] = 0 */
        B_blk[0][0][0] = 1.0; B_blk[0][0][1] = 0.0;
        B_blk[0][1][0] = 0.0; B_blk[0][1][1] = 1.0;
        C_blk[0][0][0] = -en_f; C_blk[0][0][1] = 0.0;
        C_blk[0][1][0] = 0.0;   C_blk[0][1][1] = -e2_a;
        A_blk[0][0][0] = 0.0; A_blk[0][0][1] = 0.0;
        A_blk[0][1][0] = 0.0; A_blk[0][1][1] = 0.0;
        rhs[0][0] = -(v->f[0] - en_f * v->f[1]);
        rhs[0][1] = -(v->a[0] - e2_a * v->a[1]);

        for (i = 1; i < grid_n; i++) {
            double fi = v->f[i];
            double ai = v->a[i];
            double na = (double)eff_n - ai;
            double r2 = sw_exp(2.0 * v->s[i]);
            double f2 = fi * fi;
            double Rf = (v->f[i + 1] - 2.0 * fi + v->f[i - 1]) * inv_h2
                      - (na * na) * fi + beta * r2 * (1.0 - f2) * fi;
            double Ra = (v->a[i + 1] - 2.0 * ai + v->a[i - 1]) * inv_h2
                      - (v->a[i + 1] - v->a[i - 1]) * inv_2h * 2.0
                      + 2.0 * na * r2 * f2;

            rhs[i][0] = -Rf;
            rhs[i][1] = -Ra;

            A_blk[i][0][0] = inv_h2;
            A_blk[i][0][1] = 0.0;
            A_blk[i][1][0] = 0.0;
            A_blk[i][1][1] = inv_h2 + 2.0 * inv_2h;

            B_blk[i][0][0] = -2.0 * inv_h2 - (na * na) + beta * r2 * (1.0 - 3.0 * f2);
            B_blk[i][0][1] = 2.0 * na * fi;
            B_blk[i][1][0] = 4.0 * na * r2 * fi;
            B_blk[i][1][1] = -2.0 * inv_h2 - 2.0 * r2 * f2;

            C_blk[i][0][0] = inv_h2;
            C_blk[i][0][1] = 0.0;
            C_blk[i][1][0] = 0.0;
            C_blk[i][1][1] = inv_h2 - 2.0 * inv_2h;
        }

        /* Row grid_n: f[N] = 1, a[N] = n */
        A_blk[grid_n][0][0] = 0.0; A_blk[grid_n][0][1] = 0.0;
        A_blk[grid_n][1][0] = 0.0; A_blk[grid_n][1][1] = 0.0;
        B_blk[grid_n][0][0] = 1.0; B_blk[grid_n][0][1] = 0.0;
        B_blk[grid_n][1][0] = 0.0; B_blk[grid_n][1][1] = 1.0;
        C_blk[grid_n][0][0] = 0.0; C_blk[grid_n][0][1] = 0.0;
        C_blk[grid_n][1][0] = 0.0; C_blk[grid_n][1][1] = 0.0;
        rhs[grid_n][0] = -(v->f[grid_n] - 1.0);
        rhs[grid_n][1] = -(v->a[grid_n] - (double)eff_n);

        /* 2x2 block Thomas forward sweep */
        {
            double invB[2][2];
            if (solve_2x2_inv(B_blk[0], invB) != 0) return -1;
            cp[0][0][0] = invB[0][0] * C_blk[0][0][0] + invB[0][1] * C_blk[0][1][0];
            cp[0][0][1] = invB[0][0] * C_blk[0][0][1] + invB[0][1] * C_blk[0][1][1];
            cp[0][1][0] = invB[1][0] * C_blk[0][0][0] + invB[1][1] * C_blk[0][1][0];
            cp[0][1][1] = invB[1][0] * C_blk[0][0][1] + invB[1][1] * C_blk[0][1][1];
            dp[0][0] = invB[0][0] * rhs[0][0] + invB[0][1] * rhs[0][1];
            dp[0][1] = invB[1][0] * rhs[0][0] + invB[1][1] * rhs[0][1];
        }
        for (i = 1; i <= grid_n; i++) {
            double M[2][2];
            double r_vec[2];
            double invM[2][2];
            M[0][0] = B_blk[i][0][0] - (A_blk[i][0][0] * cp[i - 1][0][0] + A_blk[i][0][1] * cp[i - 1][1][0]);
            M[0][1] = B_blk[i][0][1] - (A_blk[i][0][0] * cp[i - 1][0][1] + A_blk[i][0][1] * cp[i - 1][1][1]);
            M[1][0] = B_blk[i][1][0] - (A_blk[i][1][0] * cp[i - 1][0][0] + A_blk[i][1][1] * cp[i - 1][1][0]);
            M[1][1] = B_blk[i][1][1] - (A_blk[i][1][0] * cp[i - 1][0][1] + A_blk[i][1][1] * cp[i - 1][1][1]);
            r_vec[0] = rhs[i][0] - (A_blk[i][0][0] * dp[i - 1][0] + A_blk[i][0][1] * dp[i - 1][1]);
            r_vec[1] = rhs[i][1] - (A_blk[i][1][0] * dp[i - 1][0] + A_blk[i][1][1] * dp[i - 1][1]);
            if (solve_2x2_inv(M, invM) != 0) return -1;
            cp[i][0][0] = invM[0][0] * C_blk[i][0][0] + invM[0][1] * C_blk[i][1][0];
            cp[i][0][1] = invM[0][0] * C_blk[i][0][1] + invM[0][1] * C_blk[i][1][1];
            cp[i][1][0] = invM[1][0] * C_blk[i][0][0] + invM[1][1] * C_blk[i][1][0];
            cp[i][1][1] = invM[1][0] * C_blk[i][0][1] + invM[1][1] * C_blk[i][1][1];
            dp[i][0] = invM[0][0] * r_vec[0] + invM[0][1] * r_vec[1];
            dp[i][1] = invM[1][0] * r_vec[0] + invM[1][1] * r_vec[1];
        }
        dx[grid_n][0] = dp[grid_n][0];
        dx[grid_n][1] = dp[grid_n][1];
        for (i = grid_n - 1; i >= 0; i--) {
            dx[i][0] = dp[i][0] - (cp[i][0][0] * dx[i + 1][0] + cp[i][0][1] * dx[i + 1][1]);
            dx[i][1] = dp[i][1] - (cp[i][1][0] * dx[i + 1][0] + cp[i][1][1] * dx[i + 1][1]);
        }
        for (i = 0; i <= grid_n; i++) {
            if (!sl_isfinite(dx[i][0]) || !sl_isfinite(dx[i][1])) return -1;
            v->f[i] += dx[i][0];
            v->a[i] += dx[i][1];
            if (v->f[i] < 0.0) v->f[i] = 1e-15;
            if (v->f[i] > 1.0) v->f[i] = 1.0;
        }
    }

    /* Post-update full interior + boundary residual check (fail-closed) */
    max_res = compute_full_bvp_residual(v, eff_n, beta, en_f, e2_a, h);
    if (!sl_isfinite(max_res) || max_res >= 1e-9) return -1;
    return 0;
}

static double eval_pot_node(const vortex_t *v, int idx, int k_ch, const sabotage_t *sab) {
    double fi = v->f[idx];
    double ai = v->a[idx];
    double r2 = sw_exp(2.0 * v->s[idx]);
    double ka = (double)k_ch - ai;
    double scalar_term = v->beta * r2 * (fi * fi - 1.0);
    if (sab && sab->flip_pot) scalar_term = -scalar_term;
    return ka * ka + scalar_term;
}

static double eval_pot_mid(const vortex_t *v, int idx, int k_ch, const sabotage_t *sab) {
    double fi, ai, smid, r2, ka, scalar_term;
    if (idx >= 1 && idx + 2 <= v->grid_n) {
        fi = (-v->f[idx - 1] + 9.0 * v->f[idx] + 9.0 * v->f[idx + 1] - v->f[idx + 2]) * 0.0625;
        ai = (-v->a[idx - 1] + 9.0 * v->a[idx] + 9.0 * v->a[idx + 1] - v->a[idx + 2]) * 0.0625;
    } else {
        fi = 0.5 * (v->f[idx] + v->f[idx + 1]);
        ai = 0.5 * (v->a[idx] + v->a[idx + 1]);
    }
    smid = 0.5 * (v->s[idx] + v->s[idx + 1]);
    r2 = sw_exp(2.0 * smid);
    ka = (double)k_ch - ai;
    scalar_term = v->beta * r2 * (fi * fi - 1.0);
    if (sab && sab->flip_pot) scalar_term = -scalar_term;
    return ka * ka + scalar_term;
}

/* Count interior zeros and check exterior Robin matching.
 * Note on m = |n - k| = 0 (at k = +n): the decaying solution behaves as u ~ c,
 * so the exterior threshold matching invariant is tv = us (no + m*u term), with no
 * extra subthreshold mode unless Sabotage 2 drops Robin matching on a k != n channel.
 */
static int sturm_channel(const vortex_t *v, int k_ch, const sabotage_t *sab,
                         int *out_nk, int *out_zeros, double *out_tail) {
    int i;
    int eff_k = (sab && sab->wrong_k_sign) ? (-k_ch) : k_ch;
    int ak = eff_k < 0 ? -eff_k : eff_k;
    double h = (v->s_max - v->s_min) / (double)v->grid_n;
    double u = (ak == 0) ? 1.0 : sw_exp((double)ak * v->s_min);
    double us = (ak == 0) ? 0.0 : ((double)ak * u);
    int zeros = 0;
    int m;
    double tv;

    for (i = 0; i < v->grid_n; i++) {
        double u_prev = u;
        double V0 = eval_pot_node(v, i, eff_k, sab);
        double Vm = eval_pot_mid(v, i, eff_k, sab);
        double V1 = eval_pot_node(v, i + 1, eff_k, sab);

        double k1_u = us;
        double k1_us = V0 * u;
        double k2_u = us + 0.5 * h * k1_us;
        double k2_us = Vm * (u + 0.5 * h * k1_u);
        double k3_u = us + 0.5 * h * k2_us;
        double k3_us = Vm * (u + 0.5 * h * k2_u);
        double k4_u = us + h * k3_us;
        double k4_us = V1 * (u + h * k3_u);

        u  += (h / 6.0) * (k1_u  + 2.0 * k2_u  + 2.0 * k3_u  + k4_u);
        us += (h / 6.0) * (k1_us + 2.0 * k2_us + 2.0 * k3_us + k4_us);
        if (!sl_isfinite(u) || !sl_isfinite(us)) return -1;

        {
            double au = u < 0.0 ? -u : u;
            double aus = us < 0.0 ? -us : us;
            double mx = au > aus ? au : aus;
            if (mx > 1e50) {
                u *= 1e-50;
                us *= 1e-50;
                u_prev *= 1e-50;
            }
        }
        if ((u_prev > 0.0 && u <= 0.0) || (u_prev < 0.0 && u >= 0.0)) {
            zeros++;
        }
    }

    m = v->n_wind - eff_k;
    if (m < 0) m = -m;
    if (sab && sab->drop_tail_robin) {
        /* Omit m*u (replace Robin with Neumann tv = us) while keeping same extra-mode rule! */
        tv = us;
        {
            int sgn = (zeros % 2 == 0) ? 1 : -1;
            int extra = (sgn * tv < 0.0) ? 1 : 0;
            *out_zeros = zeros;
            *out_tail = tv;
            *out_nk = zeros + extra;
        }
    } else if (m == 0) {
        /* Special case k = +n: free log-radius tail solves u_ss = 0 with general solution A + B*s
         * (bounded branch B = 0, u_s -> 0). Here N_{+n} = 0 checks the interior zero count only.
         */
        *out_zeros = zeros;
        *out_tail = us;
        *out_nk = zeros;
    } else {
        tv = us + (double)m * u;
        {
            int sgn = (zeros % 2 == 0) ? 1 : -1;
            int extra = (sgn * tv < 0.0) ? 1 : 0;
            *out_zeros = zeros;
            *out_tail = tv;
            *out_nk = zeros + extra;
        }
    }
    return 0;
}

static int tail_matching_fn(int n_wind, double beta, int k_ch, int grid_n, const sabotage_t *sab,
                            double *out_tv, int *out_nk) {
    static vortex_t v;
    int nk, z;
    double tv;
    if (solve_vortex_bvp(&v, n_wind, beta, grid_n, sab) != 0) return -1;
    if (sturm_channel(&v, k_ch, sab, &nk, &z, &tv) != 0) return -1;
    if (out_tv) *out_tv = tv;
    if (out_nk) *out_nk = nk;
    return 0;
}

static int bisect_birth(int n_wind, int k_ch, int birth_m, double lo, double hi, int grid_n,
                        const sabotage_t *sab, double *out_root) {
    double flo = 0.0, fhi = 0.0;
    int nk_lo = -1, nk_hi = -1;
    int step;
    if (tail_matching_fn(n_wind, lo, k_ch, grid_n, sab, &flo, &nk_lo) != 0) return -1;
    if (tail_matching_fn(n_wind, hi, k_ch, grid_n, sab, &fhi, &nk_hi) != 0) return -1;
    if (!((flo > 0.0 && fhi < 0.0) || (flo < 0.0 && fhi > 0.0))) return -1;
    if (nk_lo != birth_m - 1 || nk_hi != birth_m) return -1;

    for (step = 0; step < 48; step++) {
        double mid = 0.5 * (lo + hi);
        double fmid = 0.0;
        int nk_mid = -1;
        if (tail_matching_fn(n_wind, mid, k_ch, grid_n, sab, &fmid, &nk_mid) != 0) return -1;
        if ((flo > 0.0 && fmid > 0.0) || (flo < 0.0 && fmid < 0.0)) {
            lo = mid;
            flo = fmid;
        } else {
            hi = mid;
        }
    }
    *out_root = 0.5 * (lo + hi);
    return 0;
}

static double outward_lo_dec6(double x) {
    double scaled = x * 1e6;
    long long k = (long long)scaled;
    if ((double)k > scaled) k--;
    while ((double)k / 1e6 > x) k--;
    return (double)k / 1e6;
}

static double outward_hi_dec6(double x) {
    double scaled = x * 1e6;
    long long k = (long long)scaled;
    if ((double)k < scaled) k++;
    while ((double)k / 1e6 < x) k++;
    return (double)k / 1e6;
}

static int compute_efimov_remainder_iv(int n_wind, int k_ch, double beta, int nk,
                                       const sabotage_t *sab, iv_t *out_rem) {
    iv_t n2_k2, mu, lnb, two_pi, asym, rem;
    int diff = n_wind * n_wind - k_ch * k_ch;
    uint32_t saved_mxcsr;
    if (diff <= 0) return -1;

    if (sab && sab->fault_rounding) {
        saved_mxcsr = sl_save_round_down_fault();
    } else {
        saved_mxcsr = sl_save_round_up();
    }

    n2_k2 = iv_pt((double)diff);
    mu = iv_sqrt(n2_k2);
    lnb = iv_log(iv_pt(beta));
    if (sab && sab->wrong_efimov) {
        two_pi = iv_pi();
    } else {
        two_pi = iv_mul(iv_pt(2.0), iv_pi());
    }
    asym = iv_div(iv_mul(mu, lnb), two_pi);
    rem = iv_sub(iv_pt((double)nk), asym);

    sl_restore_mxcsr(saved_mxcsr);

    if (!iv_valid(mu) || !iv_valid(lnb) || !iv_valid(asym) || !iv_valid(rem)) {
        return -1;
    }
    *out_rem = rem;
    return 0;
}

static int run_verification(int run_sabotage) {
    static vortex_t v;
    static const double betas[10] = {
        10.0, 30.0, 50.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0, 30000.0, 50000.0
    };
    int n_vals[3] = {1, 2, 3};
    int ni, bi;
    int fail_count = 0;

    printf("=== 2D Semilocal Vortex Zero-Libm C99 Certifier ===\n");
    printf("Rounding mode check: SSE MXCSR saved/restored, FE_TONEAREST base + RC=+inf interval arithmetic\n");

    /* Self-check iv_sqrt(3) and iv_div(1, 3) containment under RC=+inf */
    {
        uint32_t saved = sl_save_round_up();
        iv_t s3 = iv_sqrt(iv_pt(3.0));
        iv_t inv3 = iv_div(iv_pt(1.0), iv_pt(3.0));
        sl_restore_mxcsr(saved);
        if (!iv_valid(s3) || !(s3.lo < s3.hi) || !iv_valid(inv3) || !(inv3.lo < inv3.hi)) {
            printf("FAIL: outward interval self-check failed\n");
            fail_count++;
        } else {
            printf("Interval kernel check: sqrt(3) in [%a, %a], 1/3 in [%a, %a]\n",
                   s3.lo, s3.hi, inv3.lo, inv3.hi);
        }
    }

    /* 1. Theorem 1 & Theorem 2 check at beta in {0.2, 0.5, 0.9} */
    {
        double sub_betas[3] = {0.2, 0.5, 0.9};
        int si;
        for (si = 0; si < 3; si++) {
            for (ni = 0; ni < 3; ni++) {
                int nw = n_vals[ni];
                int kc;
                if (solve_vortex_bvp(&v, nw, sub_betas[si], 1600, NULL) != 0) {
                    fail_count++;
                    continue;
                }
                for (kc = -nw; kc <= nw; kc++) {
                    int nk = -1, z = 0;
                    double tv = 0.0;
                    if (sturm_channel(&v, kc, NULL, &nk, &z, &tv) != 0 || nk != 0) {
                        fail_count++;
                    }
                }
            }
        }
        printf("Theorem 2 subcritical check (beta in {0.2,0.5,0.9}, n=1..3, |k|<=n): %s\n",
               fail_count == 0 ? "PASS (all N_k = 0)" : "FAIL");
    }

    /* 2. Theorem 3 outward-rounded Efimov staircase & remainder check */
    printf("\n--- Efimov Staircase & Interval Remainder Table (N=1600 grid) ---\n");
    for (ni = 0; ni < 3; ni++) {
        int nw = n_vals[ni];
        double rem_min = 1e9, rem_max = -1e9;
        for (bi = 0; bi < 10; bi++) {
            double beta = betas[bi];
            int kc;
            if (solve_vortex_bvp(&v, nw, beta, 1600, NULL) != 0) {
                fail_count++;
                continue;
            }
            for (kc = -nw; kc <= nw; kc++) {
                int nk = -1, z = 0;
                double tv = 0.0;
                if (sturm_channel(&v, kc, NULL, &nk, &z, &tv) != 0) {
                    fail_count++;
                    continue;
                }
                if (kc == -nw || kc == nw) {
                    if (nk != 0) {
                        printf("FAIL: exterior channel n=%d k=%d beta=%.1f gave N=%d\n", nw, kc, beta, nk);
                        fail_count++;
                    }
                } else {
                    iv_t rem;
                    if (compute_efimov_remainder_iv(nw, kc, beta, nk, NULL, &rem) != 0) {
                        fail_count++;
                        continue;
                    }
                    if (rem.lo < rem_min) rem_min = rem.lo;
                    if (rem.hi > rem_max) rem_max = rem.hi;
                    if (bi == 0 || bi == 3 || bi == 6 || bi == 7 || bi == 9) {
                        printf("  n=%d k=%+d beta=%7.1f N=%d rem=[%+.6f (%a), %+.6f (%a)]\n",
                               nw, kc, beta, nk, outward_lo_dec6(rem.lo), rem.lo, outward_hi_dec6(rem.hi), rem.hi);
                    }
                }
            }
        }
        printf("  Summary n=%d |k|<n outward remainder envelope across [10, 50000]: [%.6f (%a), %.6f (%a)]\n",
               nw, outward_lo_dec6(rem_min), rem_min, outward_hi_dec6(rem_max), rem_max);
    }

    /* 3. Birth thresholds (N=1600 vs N=2400, two-grid O(h^2) Richardson extrapolation) */
    printf("\n--- Birth Threshold Diagnostics (N=1600 vs N=2400, O(h^2) Richardson) ---\n");
    {
        struct {
            const char *label;
            int n;
            int k;
            int birth_m;
            double lo;
            double hi;
        } births[6] = {
            {"beta_2^(1,0)",  1,  0, 2, 2970.0, 2995.0},
            {"beta_c^(2,-1)", 2, -1, 1,   39.0,   40.0},
            {"beta_2^(2,0)",  2,  0, 2,  130.0,  140.0},
            {"beta_2^(2,1)",  2,  1, 2,  395.0,  415.0},
            {"beta_c^(3,-2)", 3, -2, 1,  165.0,  175.0},
            {"beta_c^(3,-1)", 3, -1, 1,   15.0,   17.0}
        };
        int bi_idx;
        for (bi_idx = 0; bi_idx < 6; bi_idx++) {
            double r1 = 0.0, r2 = 0.0;
            double rich, diff, rel;
            if (bisect_birth(births[bi_idx].n, births[bi_idx].k, births[bi_idx].birth_m,
                             births[bi_idx].lo, births[bi_idx].hi, 1600, NULL, &r1) != 0 ||
                bisect_birth(births[bi_idx].n, births[bi_idx].k, births[bi_idx].birth_m,
                             births[bi_idx].lo, births[bi_idx].hi, 2400, NULL, &r2) != 0) {
                printf("  %-14s: FAIL (solver or bracket error)\n", births[bi_idx].label);
                fail_count++;
                continue;
            }
            rich = (9.0 * r2 - 4.0 * r1) / 5.0;
            diff = (r1 > r2) ? (r1 - r2) : (r2 - r1);
            rel = diff / (r2 > 1.0 ? r2 : 1.0);
            printf("  %-14s: N1600=%.8f (%a), N2400=%.8f (%a), Rich=%.8f (%a), rel=%.2e\n",
                   births[bi_idx].label, r1, r1, r2, r2, rich, rich, rel);
            if (rel > 1e-4) fail_count++;
        }
    }

    if (run_sabotage) {
        int sab_pass = 0;
        printf("\n--- Paired Negative-Control Sabotage Suite (MT-424) ---\n");
        /* Common predicate for S1-S4: same-grid unperturbed baseline vs sabotaged run must differ. */
        {
            sabotage_t s1;
            int nk_base = -1, nk_sab = -1, z = 0;
            double tv = 0.0;
            memset(&s1, 0, sizeof(s1));
            s1.flip_pot = 1;
            if (solve_vortex_bvp(&v, 1, 100.0, 800, NULL) == 0 &&
                sturm_channel(&v, 0, NULL, &nk_base, &z, &tv) == 0 && nk_base == 1 &&
                solve_vortex_bvp(&v, 1, 100.0, 800, &s1) == 0 &&
                sturm_channel(&v, 0, &s1, &nk_sab, &z, &tv) == 0 && nk_sab != nk_base) {
                printf("  S1 (flip scalar potential sign): REJECTED (base N=%d, mutant N=%d) [PASS]\n", nk_base, nk_sab);
                sab_pass++;
            }
        }
        {
            sabotage_t s2;
            int nk_base = -1, nk_sab = -1, z = 0;
            double tv = 0.0;
            memset(&s2, 0, sizeof(s2));
            s2.drop_tail_robin = 1;
            /* At beta=2980.0 (just below beta_2^(1,0)), Robin matching gives N_0=1 while
             * dropping m*u (Neumann tail tv = u_s) triggers a spurious extra negative mode N_0=2.
             */
            if (solve_vortex_bvp(&v, 1, 2980.0, 1200, NULL) == 0 &&
                sturm_channel(&v, 0, NULL, &nk_base, &z, &tv) == 0 && nk_base == 1 &&
                sturm_channel(&v, 0, &s2, &nk_sab, &z, &tv) == 0 && nk_sab != nk_base) {
                printf("  S2 (drop exterior Robin m*u): REJECTED (base N=%d, mutant N=%d) [PASS]\n", nk_base, nk_sab);
                sab_pass++;
            }
        }
        {
            sabotage_t s3;
            int nk_base = -1, nk_sab = -1, z = 0;
            double tv = 0.0;
            memset(&s3, 0, sizeof(s3));
            s3.wrong_winding = 1;
            if (solve_vortex_bvp(&v, 2, 100.0, 800, NULL) == 0 &&
                sturm_channel(&v, 1, NULL, &nk_base, &z, &tv) == 0 && nk_base == 1 &&
                solve_vortex_bvp(&v, 2, 100.0, 800, &s3) == 0 &&
                sturm_channel(&v, 1, &s3, &nk_sab, &z, &tv) == 0 && nk_sab != nk_base) {
                printf("  S3 (wrong winding n->n-1 + tail): REJECTED (base N=%d, mutant N=%d) [PASS]\n", nk_base, nk_sab);
                sab_pass++;
            }
        }
        {
            sabotage_t s4;
            int nk_base = -1, nk_sab = -1, z = 0;
            double tv = 0.0;
            memset(&s4, 0, sizeof(s4));
            s4.wrong_k_sign = 1;
            if (solve_vortex_bvp(&v, 2, 10.0, 800, NULL) == 0 &&
                sturm_channel(&v, 1, NULL, &nk_base, &z, &tv) == 0 && nk_base == 1 &&
                sturm_channel(&v, 1, &s4, &nk_sab, &z, &tv) == 0 && nk_sab != nk_base) {
                printf("  S4 (negate k -> -k at n=2,k=1): REJECTED (base N=%d, mutant N=%d) [PASS]\n", nk_base, nk_sab);
                sab_pass++;
            }
        }
        {
            sabotage_t s5;
            iv_t rem_good, rem_bad;
            int nk = -1, z = 0;
            double tv = 0.0;
            memset(&s5, 0, sizeof(s5));
            s5.wrong_efimov = 1;
            if (solve_vortex_bvp(&v, 1, 50000.0, 1200, NULL) == 0 &&
                sturm_channel(&v, 0, NULL, &nk, &z, &tv) == 0 &&
                compute_efimov_remainder_iv(1, 0, 50000.0, nk, NULL, &rem_good) == 0 &&
                compute_efimov_remainder_iv(1, 0, 50000.0, nk, &s5, &rem_bad) == 0 &&
                rem_bad.hi < rem_good.lo) {
                printf("  S5 (wrong Efimov slope mu/pi): REJECTED (mutant %.4f < base lo %.4f) [PASS]\n",
                       rem_bad.hi, rem_good.lo);
                sab_pass++;
            }
        }
        {
            sabotage_t s6;
            iv_t rem_bad;
            memset(&s6, 0, sizeof(s6));
            s6.fault_rounding = 1;
            if (compute_efimov_remainder_iv(1, 0, 100.0, 1, &s6, &rem_bad) != 0) {
                printf("  S6 (MXCSR RC=-inf rounding fault): REJECTED (fail-closed containment abort) [PASS]\n");
                sab_pass++;
            }
        }
        printf("Sabotage suite: %d/6 single-target mutants rejected.\n", sab_pass);
        if (sab_pass != 6) fail_count++;
    }

    printf("\nSTATUS: %s\n", fail_count == 0 ? "ALL PASS" : "FAIL");
    return fail_count == 0 ? 0 : 1;
}

int main(int argc, char **argv) {
    int run_sabotage = 0;
    int i;
    setvbuf(stdout, NULL, _IONBF, 0);
    for (i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) {
            run_sabotage = 1;
        }
    }
    return run_verification(run_sabotage);
}
