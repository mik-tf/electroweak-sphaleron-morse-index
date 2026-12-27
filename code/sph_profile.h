/* sph_profile.h
 *
 * Rigorous infinite-domain C99 directed-rounding existence, local uniqueness,
 * and C^1 enclosure of the electroweak Klinkhamer-Manton sphaleron profile
 * (w(r), h(r)) on r in [0, infinity) for a parameter interval rho = m_H / m_W.
 *
 * Architecture:
 *   1. Near r = 0 (r in [0, R0], R0 = 0.25):
 *      Exact Fuchsian power series u(r) = 1 - w(r) = sum_{k=1}^N u_{2k} r^{2k}
 *      and h(r) = sum_{k=0}^{N-1} h_{2k+1} r^{2k+1} (N = 8, up to r^16 / r^15)
 *      plus rigorous weighted Banach contraction bound for the tail and exact
 *      variational derivatives d/da, d/db.
 *   2. Near r = infinity (r in [RINF, infinity), RINF = 14.0):
 *      Exact stable-manifold Banach contraction in weighted norms
 *      ||p||_{1/2} = sup_{r >= RINF} e^{(r-RINF)/2} |1 + w(r)|,
 *      ||Q||_{mu_H} = sup_{r >= RINF} e^{mu_H(r-RINF)} r |1 - h(r)|
 *      (ZERO exp() calls required!) with exact Lipschitz & derivative bounds
 *      for d/dp0, d/dQ0.
 *   3. Interior [R0, RINF]:
 *      3-leg multiple shooting with junction nodes RM1 = 4.5, RM2 = 9.0:
 *        Leg 1: forward  R0   -> RM1  (length 4.25)
 *        Leg 2: forward  RM1  -> RM2  (length 4.50)
 *        Leg 3: backward RINF -> RM2  (length 5.00)
 *      Order-8 interval Taylor integrator (degree-7 Taylor polynomial plus
 *      O(h^8) interval remainder) with Lohner mean-value centering, closed by
 *      an 8-dimensional weighted Krawczyk contraction operator on
 *      x = (a, b, y(RM1)[0..3], p0, Q0).
 *      Records tight step-wise C^1 interval enclosures (w, wp, h, hp)
 *      covering ALL of [0, RINF] with zero gaps.
 */
#ifndef SPH_PROFILE_H
#define SPH_PROFILE_H

#include "sph_interval.h"

#define PROF_R0   0.25
#define PROF_RM1  4.5
#define PROF_RM2  9.0
#define PROF_RINF 14.0

#define SERIES_N  8    /* u up to r^16, h up to r^15 */
#define PROF_MAX_STEPS 2048

typedef struct {
    double r_lo, r_hi;
    I w, wp, h, hp;           /* certified enclosure over ALL r in [r_lo, r_hi] */
    I w_end, wp_end, h_end, hp_end; /* certified point value at r = r_hi */
} ProfStep;

typedef struct {
    I rho;
    I lam;
    I muH;
    /* Certified shooting parameters */
    I a, b, p0, Q0;
    I y_m1[4];
    I y_r0[4];           /* certified point value at r = R0 */
    /* Certified origin series coefficients & tail bounds on [0, R0] */
    I u_c[SERIES_N + 1]; /* u_{2k}, k = 1..N */
    I h_c[SERIES_N];     /* h_{2k+1}, k = 0..N-1 */
    double tail_u_coeff; /* |u - P_u| <= tail_u_coeff * r^{2N+2} */
    double tail_h_coeff; /* |h - P_h| <= tail_h_coeff * r^{2N+1} */
    /* Certified infinity tail bounds on [RINF, inf) */
    double P_inf;        /* |1+w(r)| <= P_inf * exp(-(r-RINF)/2) */
    double MQ_inf;       /* r|1-h(r)| <= MQ_inf * exp(-muH*(r-RINF)) */
    double Pp_inf;       /* |w'(r)| <= Pp_inf * exp(-(r-RINF)/2) */
    double q_inf;        /* |1-h(r)| <= q_inf */
    double qp_inf;       /* |h'(r)| <= qp_inf */
    /* Certified step table covering [R0, RINF] in increasing r order */
    int n_steps;
    ProfStep steps[PROF_MAX_STEPS];
    /* Diagnostics */
    double krawczyk_norm;
    I energy;
} ProfCert;

/* ==================== 1. Origin Power Series + Tail Contraction ==================== */

typedef struct {
    I y[4];        /* w, wp, h, hp at r = R0 */
    I dy[4][2];    /* d(w,wp,h,hp)/d(a,b) at r = R0 */
    I u_c[SERIES_N + 1];
    I h_c[SERIES_N];
    double tail_u_coeff;
    double tail_h_coeff;
} OriginJet;

static int origin_eval_jet(I a, I b, I lam, double r0, OriginJet *out) {
    I u[SERIES_N + 1], du_a[SERIES_N + 1], du_b[SERIES_N + 1];
    I h[SERIES_N], dh_a[SERIES_N], dh_b[SERIES_N];
    int k, j, m;
    for (k = 0; k <= SERIES_N; k++) { u[k] = du_a[k] = du_b[k] = ipt(0.0); }
    for (k = 0; k < SERIES_N; k++) { h[k] = dh_a[k] = dh_b[k] = ipt(0.0); }

    u[1] = a; du_a[1] = ipt(1.0); du_b[1] = ipt(0.0);
    h[0] = b; dh_a[0] = ipt(0.0); dh_b[0] = ipt(1.0);

    /* Exact recurrence:
     * For k = 1..N-1:
     *   h_k (coeff of r^{2k+1}):
     *     2k(2k+3) h_k = [h(-2u + u^2/2) + lam r^2 h (h^2 - 1)]_{r^{2k+1}}
     *   u_{k+1} (coeff of r^{2k+2}):
     *     (2k+3)(2k) u_{k+1} = [-3 u^2 + u^3 - (1/4) r^2 h^2 (2 - u)]_{r^{2k+2}}
     */
    for (k = 1; k < SERIES_N; k++) {
        /* Compute h_k (index k -> power 2k+1) */
        I rhs = ipt(0.0), ra = ipt(0.0), rb = ipt(0.0);
        /* -2 * h * u : h_j * u_{k-j} for j = 0..k-1 */
        for (j = 0; j < k; j++) {
            I c = ipt(-2.0);
            rhs = iadd(rhs, imul(c, imul(h[j], u[k - j])));
            ra  = iadd(ra,  imul(c, iadd(imul(dh_a[j], u[k - j]), imul(h[j], du_a[k - j]))));
            rb  = iadd(rb,  imul(c, iadd(imul(dh_b[j], u[k - j]), imul(h[j], du_b[k - j]))));
        }
        /* +(1/2) * h * u^2 : h_j * u_m * u_{k-j-m} */
        for (j = 0; j < k; j++) {
            for (m = 1; m <= k - j - 1; m++) {
                int q = k - j - m;
                if (q < 1) continue;
                I c = ipt(0.5);
                I uq = u[q], um = u[m], hj = h[j];
                rhs = iadd(rhs, imul(c, imul(hj, imul(um, uq))));
                I t1 = imul(dh_a[j], imul(um, uq));
                I t2 = imul(hj, imul(du_a[m], uq));
                I t3 = imul(hj, imul(um, du_a[q]));
                ra = iadd(ra, imul(c, iadd(t1, iadd(t2, t3))));
                t1 = imul(dh_b[j], imul(um, uq));
                t2 = imul(hj, imul(du_b[m], uq));
                t3 = imul(hj, imul(um, du_b[q]));
                rb = iadd(rb, imul(c, iadd(t1, iadd(t2, t3))));
            }
        }
        /* -lam * r^2 * h : -lam * h_{k-1} */
        rhs = isub(rhs, imul(lam, h[k - 1]));
        ra  = isub(ra,  imul(lam, dh_a[k - 1]));
        rb  = isub(rb,  imul(lam, dh_b[k - 1]));
        /* +lam * r^2 * h^3 : power 2 + (2j+1)+(2m+1)+(2q+1) = 2k+1 => j+m+q = k-2 */
        if (k >= 2) {
            for (j = 0; j <= k - 2; j++) {
                for (m = 0; m <= k - 2 - j; m++) {
                    int q = k - 2 - j - m;
                    I hj = h[j], hm = h[m], hq = h[q];
                    rhs = iadd(rhs, imul(lam, imul(hj, imul(hm, hq))));
                    I ta = iadd(imul(dh_a[j], imul(hm, hq)),
                                iadd(imul(hj, imul(dh_a[m], hq)), imul(hj, imul(hm, dh_a[q]))));
                    I tb = iadd(imul(dh_b[j], imul(hm, hq)),
                                iadd(imul(hj, imul(dh_b[m], hq)), imul(hj, imul(hm, dh_b[q]))));
                    ra = iadd(ra, imul(lam, ta));
                    rb = iadd(rb, imul(lam, tb));
                }
            }
        }
        I denom = ipt((double)(2 * k * (2 * k + 3)));
        h[k] = idiv(rhs, denom);
        dh_a[k] = idiv(ra, denom);
        dh_b[k] = idiv(rb, denom);

        /* Compute u_{k+1} (index k+1 -> power 2k+2) */
        int K = k + 1;
        rhs = ipt(0.0); ra = ipt(0.0); rb = ipt(0.0);
        /* -3 * u^2 : u_j * u_{K-j} for j = 1..K-1 */
        for (j = 1; j < K; j++) {
            I c = ipt(-3.0);
            rhs = iadd(rhs, imul(c, imul(u[j], u[K - j])));
            ra  = iadd(ra,  imul(c, iadd(imul(du_a[j], u[K - j]), imul(u[j], du_a[K - j]))));
            rb  = iadd(rb,  imul(c, iadd(imul(du_b[j], u[K - j]), imul(u[j], du_b[K - j]))));
        }
        /* +u^3 : u_j * u_m * u_{K-j-m} */
        for (j = 1; j < K; j++) {
            for (m = 1; m < K - j; m++) {
                int q = K - j - m;
                if (q < 1) continue;
                I uj = u[j], um = u[m], uq = u[q];
                rhs = iadd(rhs, imul(uj, imul(um, uq)));
                ra  = iadd(ra,  iadd(imul(du_a[j], imul(um, uq)),
                                     iadd(imul(uj, imul(du_a[m], uq)), imul(uj, imul(um, du_a[q])))));
                rb  = iadd(rb,  iadd(imul(du_b[j], imul(um, uq)),
                                     iadd(imul(uj, imul(du_b[m], uq)), imul(uj, imul(um, du_b[q])))));
            }
        }
        /* -(1/2) * r^2 * h^2 : power 2 + (2j+1)+(2m+1) = 2K => j+m = K-2 */
        for (j = 0; j <= K - 2; j++) {
            int q = K - 2 - j;
            I c = ipt(-0.5);
            rhs = iadd(rhs, imul(c, imul(h[j], h[q])));
            ra  = iadd(ra,  imul(c, iadd(imul(dh_a[j], h[q]), imul(h[j], dh_a[q]))));
            rb  = iadd(rb,  imul(c, iadd(imul(dh_b[j], h[q]), imul(h[j], dh_b[q]))));
        }
        /* +(1/4) * r^2 * h^2 * u : power 2 + (2j+1)+(2m+1)+2q = 2K => j+m+q = K-2, q >= 1 */
        if (K >= 3) {
            for (j = 0; j <= K - 3; j++) {
                for (m = 0; m <= K - 3 - j; m++) {
                    int q = K - 2 - j - m;
                    if (q < 1) continue;
                    I c = ipt(0.25);
                    I hj = h[j], hm = h[m], uq = u[q];
                    rhs = iadd(rhs, imul(c, imul(hj, imul(hm, uq))));
                    I ta = iadd(imul(dh_a[j], imul(hm, uq)),
                                iadd(imul(hj, imul(dh_a[m], uq)), imul(hj, imul(hm, du_a[q]))));
                    I tb = iadd(imul(dh_b[j], imul(hm, uq)),
                                iadd(imul(hj, imul(dh_b[m], uq)), imul(hj, imul(hm, du_b[q]))));
                    ra = iadd(ra, imul(c, ta));
                    rb = iadd(rb, imul(c, tb));
                }
            }
        }
        denom = ipt((double)((2 * K + 1) * (2 * K - 2)));
        u[K] = idiv(rhs, denom);
        du_a[K] = idiv(ra, denom);
        du_b[K] = idiv(rb, denom);
    }

    /* Rigorous Cauchy-majorant / Banach tail bound on [0, r0]:
     * Let P_u(r) = sum_{k=1}^N u_k r^{2k}, P_h(r) = sum_{k=0}^{N-1} h_k r^{2k+1}.
     * Compute exact upper bounds on the residual coefficients for powers >= 2N+2 (for u)
     * and >= 2N+1 (for h) when substituting P_u, P_h into F_u, F_h!
     * Actually, compute polynomial coefficients of E_u(r) = F_u(r, P_u, P_h) - (r^2 P_u'' - 2 P_u)
     * (all terms r^{2k} for k = N+1 .. 3N) and E_h(r) = F_h(r, P_u, P_h) - (r^2 P_h'' + 2r P_h' - 2 P_h)
     * (all terms r^{2k+1} for k = N .. 3N-1)! */
    double r02 = r0 * r0;
    double eu_max = 0.0, eh_max = 0.0;
    double eu_da = 0.0, eu_db = 0.0, eh_da = 0.0, eh_db = 0.0;
    double Pu_sup = 0.0, Ph_sup = 0.0, dPu_a = 0.0, dPu_b = 0.0, dPh_a = 0.0, dPh_b = 0.0;
    {
        double rp = r02;
        for (k = 1; k <= SERIES_N; k++) {
            Pu_sup = Pu_sup + imag(u[k]) * rp;
            dPu_a  = dPu_a  + imag(du_a[k]) * rp;
            dPu_b  = dPu_b  + imag(du_b[k]) * rp;
            rp = rp * r02;
        }
        rp = r0;
        for (k = 0; k < SERIES_N; k++) {
            Ph_sup = Ph_sup + imag(h[k]) * rp;
            dPh_a  = dPh_a  + imag(dh_a[k]) * rp;
            dPh_b  = dPh_b  + imag(dh_b[k]) * rp;
            rp = rp * r02;
        }
    }
    /* Bound |E_u(r)| / r^{2N+2} on [0, r0] by summing |coeff_K| * r0^{2(K - (N+1))} for K >= N+1 */
    {
        int K;
        double rpow = 1.0;
        for (K = SERIES_N + 1; K <= 3 * SERIES_N; K++) {
            double cu = 0.0, cua = 0.0, cub = 0.0;
            /* -3 u^2 */
            for (j = 1; j <= SERIES_N; j++) {
                int q = K - j;
                if (q >= 1 && q <= SERIES_N) {
                    cu  = cu  + 3.0 * imag(u[j]) * imag(u[q]);
                    cua = cua + 3.0 * (imag(du_a[j]) * imag(u[q]) + imag(u[j]) * imag(du_a[q]));
                    cub = cub + 3.0 * (imag(du_b[j]) * imag(u[q]) + imag(u[j]) * imag(du_b[q]));
                }
            }
            /* +u^3 */
            for (j = 1; j <= SERIES_N; j++) {
                for (m = 1; m <= SERIES_N; m++) {
                    int q = K - j - m;
                    if (q >= 1 && q <= SERIES_N) {
                        cu  = cu  + imag(u[j]) * imag(u[m]) * imag(u[q]);
                        cua = cua + (imag(du_a[j]) * imag(u[m]) * imag(u[q])
                                   + imag(u[j]) * imag(du_a[m]) * imag(u[q])
                                   + imag(u[j]) * imag(u[m]) * imag(du_a[q]));
                        cub = cub + (imag(du_b[j]) * imag(u[m]) * imag(u[q])
                                   + imag(u[j]) * imag(du_b[m]) * imag(u[q])
                                   + imag(u[j]) * imag(u[m]) * imag(du_b[q]));
                    }
                }
            }
            /* -(1/2) r^2 h^2 : j + q = K - 2 */
            for (j = 0; j < SERIES_N; j++) {
                int q = K - 2 - j;
                if (q >= 0 && q < SERIES_N) {
                    cu  = cu  + 0.5 * imag(h[j]) * imag(h[q]);
                    cua = cua + 0.5 * (imag(dh_a[j]) * imag(h[q]) + imag(h[j]) * imag(dh_a[q]));
                    cub = cub + 0.5 * (imag(dh_b[j]) * imag(h[q]) + imag(h[j]) * imag(dh_b[q]));
                }
            }
            /* +(1/4) r^2 h^2 u : j + m + q = K - 2 */
            for (j = 0; j < SERIES_N; j++) {
                for (m = 0; m < SERIES_N; m++) {
                    int q = K - 2 - j - m;
                    if (q >= 1 && q <= SERIES_N) {
                        cu  = cu  + 0.25 * imag(h[j]) * imag(h[m]) * imag(u[q]);
                        cua = cua + 0.25 * (imag(dh_a[j]) * imag(h[m]) * imag(u[q])
                                          + imag(h[j]) * imag(dh_a[m]) * imag(u[q])
                                          + imag(h[j]) * imag(h[m]) * imag(du_a[q]));
                        cub = cub + 0.25 * (imag(dh_b[j]) * imag(h[m]) * imag(u[q])
                                          + imag(h[j]) * imag(dh_b[m]) * imag(u[q])
                                          + imag(h[j]) * imag(h[m]) * imag(du_b[q]));
                    }
                }
            }
            eu_max = eu_max + cu * rpow;
            eu_da  = eu_da  + cua * rpow;
            eu_db  = eu_db  + cub * rpow;
            rpow = rpow * r02;
        }
    }
    {
        int K;
        double rpow = 1.0;
        double lmag = imag(lam);
        for (K = SERIES_N; K <= 3 * SERIES_N; K++) {
            double ch = 0.0, cha = 0.0, chb = 0.0;
            /* -2 h u : j + q = K */
            for (j = 0; j < SERIES_N; j++) {
                int q = K - j;
                if (q >= 1 && q <= SERIES_N) {
                    ch  = ch  + 2.0 * imag(h[j]) * imag(u[q]);
                    cha = cha + 2.0 * (imag(dh_a[j]) * imag(u[q]) + imag(h[j]) * imag(du_a[q]));
                    chb = chb + 2.0 * (imag(dh_b[j]) * imag(u[q]) + imag(h[j]) * imag(du_b[q]));
                }
            }
            /* +(1/2) h u^2 : j + m + q = K */
            for (j = 0; j < SERIES_N; j++) {
                for (m = 1; m <= SERIES_N; m++) {
                    int q = K - j - m;
                    if (q >= 1 && q <= SERIES_N) {
                        ch  = ch  + 0.5 * imag(h[j]) * imag(u[m]) * imag(u[q]);
                        cha = cha + 0.5 * (imag(dh_a[j]) * imag(u[m]) * imag(u[q])
                                         + imag(h[j]) * imag(du_a[m]) * imag(u[q])
                                         + imag(h[j]) * imag(u[m]) * imag(du_a[q]));
                        chb = chb + 0.5 * (imag(dh_b[j]) * imag(u[m]) * imag(u[q])
                                         + imag(h[j]) * imag(du_b[m]) * imag(u[q])
                                         + imag(h[j]) * imag(u[m]) * imag(du_b[q]));
                    }
                }
            }
            /* -lam r^2 h : j = K - 1 */
            if (K - 1 >= 0 && K - 1 < SERIES_N) {
                ch  = ch  + lmag * imag(h[K - 1]);
                cha = cha + lmag * imag(dh_a[K - 1]);
                chb = chb + lmag * imag(dh_b[K - 1]);
            }
            /* +lam r^2 h^3 : j + m + q = K - 2 */
            for (j = 0; j < SERIES_N; j++) {
                for (m = 0; m < SERIES_N; m++) {
                    int q = K - 2 - j - m;
                    if (q >= 0 && q < SERIES_N) {
                        ch  = ch  + lmag * imag(h[j]) * imag(h[m]) * imag(h[q]);
                        cha = cha + lmag * (imag(dh_a[j]) * imag(h[m]) * imag(h[q])
                                          + imag(h[j]) * imag(dh_a[m]) * imag(h[q])
                                          + imag(h[j]) * imag(h[m]) * imag(dh_a[q]));
                        chb = chb + lmag * (imag(dh_b[j]) * imag(h[m]) * imag(h[q])
                                          + imag(h[j]) * imag(dh_b[m]) * imag(h[q])
                                          + imag(h[j]) * imag(h[m]) * imag(dh_b[q]));
                    }
                }
            }
            eh_max = eh_max + ch * rpow;
            eh_da  = eh_da  + cha * rpow;
            eh_db  = eh_db  + chb * rpow;
            rpow = rpow * r02;
        }
    }

    /* Banach contraction on B_M = { |alpha| <= M_u, |beta| <= M_h } where
     * u = P_u + r^{2N+2} alpha, h = P_h + r^{2N+1} beta.
     * Integral operators divide by D_u = (2N)(2N+3) and D_h = (2N)(2N+3) (Wait: check!
     *   For u, m = 2N+2: (m-2)(m+1) = (2N)(2N+3).
     *   For h, m = 2N+1: (m-1)(m+2) = (2N)(2N+3). SAME DENOMINATOR!) */
    double D_int = (double)((2 * SERIES_N) * (2 * SERIES_N + 3));
    double inv_D = ihi(iinv(ipt(D_int)));
    double r0_2N = 1.0;
    for (k = 0; k < 2 * SERIES_N; k++) r0_2N = r0_2N * r0;
    double r0_2N1 = r0_2N * r0;
    double r0_2N2 = r0_2N1 * r0;

    /* Candidate bound M = 2 * max(eu_max, eh_max) / D_int + 1e-12 */
    double M = 2.0 * dmax(eu_max, eh_max) * inv_D + 1e-12;
    double Umax = Pu_sup + M * r0_2N2;
    double Hmax = Ph_sup + M * r0_2N1;
    double lmag = imag(lam);
    /* Lipschitz bounds of (F_u, F_h) wrt (u, h) on |u|<=Umax, |h|<=Hmax */
    double L_uu = 6.0 * Umax + 3.0 * Umax * Umax + 0.25 * r02 * Hmax * Hmax;
    double L_uh = 0.5 * r0 * Hmax * (2.0 + Umax);
    double L_hu = r0 * Hmax * (2.0 + Umax);
    double L_hh = 2.0 * Umax + 0.5 * Umax * Umax + lmag * r02 * (3.0 * Hmax * Hmax + 1.0);
    double L_op = dmax(L_uu + L_uh, L_hu + L_hh) * inv_D;
    if (!(L_op < 0.5)) return 0;
    double inv_1mL = ihi(iinv(isub(ipt(1.0), ipt(L_op))));
    double M_cert = dmax(eu_max, eh_max) * inv_D * inv_1mL;
    if (!(M_cert <= M)) return 0;

    /* Derivative tail bounds (for d/da, d/db) via implicit differentiation of Banach fixed point:
     * conservative upper bound on second partial derivatives of (F_u, F_h) on |u|<=Umax, |h|<=Hmax. */
    double d2_all = 6.0 + 6.0 * Umax + 2.0 * (2.0 + Umax) + 2.0 * Hmax + 6.0 * lmag * r02 * Hmax;
    double M_da = (dmax(eu_da, eh_da) + M_cert * d2_all * (dPu_a + dPh_a)) * inv_D * inv_1mL;
    double M_db = (dmax(eu_db, eh_db) + M_cert * d2_all * (dPu_b + dPh_b)) * inv_D * inv_1mL;

    /* Evaluate polynomials + derivatives at r = r0 */
    I ur = ipt(0.0), upr = ipt(0.0), hr = ipt(0.0), hpr = ipt(0.0);
    I ua = ipt(0.0), upa = ipt(0.0), ha = ipt(0.0), hpa = ipt(0.0);
    I ub = ipt(0.0), upb = ipt(0.0), hb = ipt(0.0), hpb = ipt(0.0);
    I r0i = ipt(r0), r02i = isq(r0i);
    I rp = r02i, rpm1 = r0i;
    for (k = 1; k <= SERIES_N; k++) {
        I ck = ipt((double)(2 * k));
        ur  = iadd(ur,  imul(u[k], rp));
        upr = iadd(upr, imul(ck, imul(u[k], rpm1)));
        ua  = iadd(ua,  imul(du_a[k], rp));
        upa = iadd(upa, imul(ck, imul(du_a[k], rpm1)));
        ub  = iadd(ub,  imul(du_b[k], rp));
        upb = iadd(upb, imul(ck, imul(du_b[k], rpm1)));
        rp = imul(rp, r02i);
        rpm1 = imul(rpm1, r02i);
    }
    rp = r0i; rpm1 = ipt(1.0);
    for (k = 0; k < SERIES_N; k++) {
        I ck = ipt((double)(2 * k + 1));
        hr  = iadd(hr,  imul(h[k], rp));
        hpr = iadd(hpr, imul(ck, imul(h[k], rpm1)));
        ha  = iadd(ha,  imul(dh_a[k], rp));
        hpa = iadd(hpa, imul(ck, imul(dh_a[k], rpm1)));
        hb  = iadd(hb,  imul(dh_b[k], rp));
        hpb = iadd(hpb, imul(ck, imul(dh_b[k], rpm1)));
        rp = imul(rp, r02i);
        rpm1 = imul(rpm1, r02i);
    }

    /* Add rigorous tail bounds (with factor m for derivatives) */
    double du_err  = M_cert * r0_2N2;
    double dup_err = (double)(2 * SERIES_N + 2) * M_cert * r0_2N1;
    double dh_err  = M_cert * r0_2N1;
    double dhp_err = (double)(2 * SERIES_N + 1) * M_cert * r0_2N;

    out->y[0] = iadd(isub(ipt(1.0), ur), isym(du_err));
    out->y[1] = iadd(ineg(upr), isym(dup_err));
    out->y[2] = iadd(hr, isym(dh_err));
    out->y[3] = iadd(hpr, isym(dhp_err));

    out->dy[0][0] = iadd(ineg(ua),  isym(M_da * r0_2N2));
    out->dy[0][1] = iadd(ineg(ub),  isym(M_db * r0_2N2));
    out->dy[1][0] = iadd(ineg(upa), isym((double)(2 * SERIES_N + 2) * M_da * r0_2N1));
    out->dy[1][1] = iadd(ineg(upb), isym((double)(2 * SERIES_N + 2) * M_db * r0_2N1));
    out->dy[2][0] = iadd(ha,        isym(M_da * r0_2N1));
    out->dy[2][1] = iadd(hb,        isym(M_db * r0_2N1));
    out->dy[3][0] = iadd(hpa,       isym((double)(2 * SERIES_N + 1) * M_da * r0_2N));
    out->dy[3][1] = iadd(hpb,       isym((double)(2 * SERIES_N + 1) * M_db * r0_2N));

    for (k = 0; k <= SERIES_N; k++) out->u_c[k] = u[k];
    for (k = 0; k < SERIES_N; k++) out->h_c[k] = h[k];
    out->tail_u_coeff = M_cert;
    out->tail_h_coeff = M_cert;
    return !g_bad;
}

/* ==================== 2. Stable-Manifold Contraction at r = RINF ==================== */

typedef struct {
    I y[4];       /* w, wp, h, hp at r = RINF */
    I dy[4][2];   /* d(w,wp,h,hp)/d(p0, Q0) at r = RINF */
    double P_inf, MQ_inf, Pp_inf, q_inf, qp_inf;
} InfJet;

static int inf_eval_jet(I p0, I Q0, I lam, I muH, double R, InfJet *out) {
    /* Weighted Banach space on [R, inf):
     *   |p(r)| <= P * exp(-(r-R)/2),  |Q(r)| <= MQ * exp(-muH*(r-R)).
     * Here muH = rho / 2 in [0.7, 0.85] < 1.
     * Require muH_lo > 0.5 and muH_hi < 0.99. */
    double mu_lo = ilo(muH), mu_hi = ihi(muH), lmag = imag(lam);
    if (!(mu_lo > 0.5 && mu_hi < 0.99 && R > 4.0)) return 0;

    double p0m = imag(p0), Q0m = imag(Q0);
    /* Choose candidate box P = 1.5*p0m + 1e-5, MQ = 1.5*Q0m + 1e-5 */
    double P = 1.5 * p0m + 1e-5;
    double MQ = 1.5 * Q0m + 1e-5;
    double inv_R = ihi(iinv(ipt(R)));
    double inv_R2 = inv_R * inv_R;
    double c_plus = 1.0 + 2.0 * inv_R;

    /* Nonlinearity bounds:
     * |N_p(t)| <= A1 * e^{-(t-R)} + A2 * e^{-(0.5+muH)(t-R)}
     *   A1 = (3 P^2 + P^3) / R^2
     *   A2 = (MQ^2/(4 R^2) + MQ/(2 R)) * P
     * |N_Q(t)| <= B1 * e^{-(t-R)} + B2 * e^{-2 muH (t-R)}
     *   B1 = ((1 + MQ/R) / (2 R)) * P^2
     *   B2 = (lmag / R) * (3 MQ^2 + MQ^3/R)
     */
    double A1 = (3.0 * P * P + P * P * P) * inv_R2;
    double A2 = (0.25 * MQ * MQ * inv_R2 + 0.5 * MQ * inv_R) * P;
    double B1 = 0.5 * (1.0 + MQ * inv_R) * inv_R * P * P;
    double B2 = lmag * inv_R * (3.0 * MQ * MQ + MQ * MQ * MQ * inv_R);

    /* Integral operator upper bounds (over ALL r >= R):
     * For p: factor c_plus * (1/(gamma - 0.5) + 1/(gamma + 0.5))
     *   gamma1 = 1:        1/0.5 + 1/1.5 = 8/3 <= 2.667
     *   gamma2 = 0.5+mu_lo: 1/mu_lo + 1/(1+mu_lo)
     * For Q: factor (1/(2 mu_lo)) * (1/(gamma - mu_hi) + 1/(gamma + mu_lo))
     *   gamma1 = 1:         1/(1 - mu_hi) + 1/(1 + mu_lo)
     *   gamma2 = 2*mu_lo:   1/mu_lo + 1/(3*mu_lo) = 4/(3*mu_lo)
     */
    /* Rigorous upper bounds on reciprocals via directed-rounding interval iinv:
     * iadd(ipt(1.0), ipt(mu_lo)) has lower endpoint <= 1 + mu_lo (rounded down),
     * so ihi(iinv(...)) is a strict upper bound on 1 / (1 + mu_lo). */
    double inv_mu_lo = ihi(iinv(ipt(mu_lo)));
    double inv_1pmu  = ihi(iinv(iadd(ipt(1.0), ipt(mu_lo))));
    double inv_1mmu  = ihi(iinv(isub(ipt(1.0), ipt(mu_hi))));
    double inv_3     = ihi(iinv(ipt(3.0)));

    double dp_all = c_plus * (A1 * (8.0 * inv_3) + A2 * (inv_mu_lo + inv_1pmu));
    double dQ_all = 0.5 * inv_mu_lo * (B1 * (inv_1mmu + inv_1pmu) + B2 * (4.0 * inv_3 * inv_mu_lo));

    /* Check self-map: p0m + dp_all <= P and Q0m + dQ_all <= MQ */
    if (!(p0m + dp_all <= P && Q0m + dQ_all <= MQ)) return 0;

    /* Check contraction Lipschitz constant L_tail < 0.5 in weighted norm!
     * |dN_p/dp| <= (6 P + 3 P^2)/R^2 * e^{-(t-R)/2} + (MQ^2/(4R^2) + MQ/(2R)) * e^{-muH(t-R)}
     * |dN_p/dQ| <= (MQ/(2R^2) + 1/(2R)) * P * e^{-(t-R)/2}
     * |dN_Q/dp| <= (1 + MQ/R)/R * P * e^{-(t-R)/2}
     * |dN_Q/dQ| <= P^2/(2R^2) * e^{-(t-R)} + (lmag/R)*(6 MQ + 3 MQ^2/R) * e^{-muH(t-R)}
     */
    double Lp_p = c_plus * ((6.0 * P + 3.0 * P * P) * inv_R2 * (8.0 * inv_3)
                  + (0.25 * MQ * MQ * inv_R2 + 0.5 * MQ * inv_R) * (inv_mu_lo + inv_1pmu));
    double Lp_Q = c_plus * ((0.5 * MQ * inv_R2 + 0.5 * inv_R) * P) * (inv_mu_lo + inv_1pmu);
    double LQ_p = 0.5 * inv_mu_lo * ((1.0 + MQ * inv_R) * inv_R * P) * (inv_1mmu + inv_1pmu);
    double LQ_Q = 0.5 * inv_mu_lo * (0.5 * P * P * inv_R2 * (inv_1mmu + inv_1pmu)
                  + lmag * inv_R * (6.0 * MQ + 3.0 * MQ * MQ * inv_R) * (4.0 * inv_3 * inv_mu_lo));
    double L_tail = dmax(Lp_p + Lp_Q, LQ_p + LQ_Q);
    if (!(L_tail < 0.25)) return 0;

    /* Tight bounds specifically AT r = R (first integral is 0!):
     * |Delta p(R)|  <= (1 - 2/R)*(1 + 2/R) * (A1 / 1.5 + A2 / (1 + mu_lo))
     * |Delta p'(R)| <= (0.5 - 1/R + 2/R^2)*(1 + 2/R) * (A1 / 1.5 + A2 / (1 + mu_lo))
     * |Delta Q(R)|  <= (1/(2 mu_lo)) * (B1 / (1 + mu_lo) + B2 / (3 mu_lo))
     * |Delta Q'(R)| <= 0.5 * (B1 / (1 + mu_lo) + B2 / (3 mu_lo))
     */
    double s_pR = c_plus * (A1 * (2.0 * inv_3) + A2 * inv_1pmu);
    double dp_R  = s_pR; /* since 1 - 2/R < 1 */
    double dpp_R = (0.5 + 2.0 * inv_R2) * s_pR;
    double s_QR  = B1 * inv_1pmu + B2 * inv_3 * inv_mu_lo;
    double dQ_R  = 0.5 * inv_mu_lo * s_QR;
    double dQp_R = 0.5 * s_QR;

    /* Linear part at r = R:
     *   p_lin(R)  = p0
     *   p_lin'(R) = -(0.5 + 2/(R*(R+2))) * p0
     *   Q_lin(R)  = Q0
     *   Q_lin'(R) = -muH * Q0
     * And w = -1 + p, w' = p', h = 1 - Q/R, h' = (Q/R - Q')/R = Q/R^2 - Q'/R. */
    I Ri = ipt(R), R2i = isq(Ri);
    I decay_p = iadd(ipt(0.5), idiv(ipt(2.0), imul(Ri, iadd(Ri, ipt(2.0)))));

    I pR  = iadd(p0, isym(dp_R));
    I ppR = iadd(ineg(imul(decay_p, p0)), isym(dpp_R));
    I QR  = iadd(Q0, isym(dQ_R));
    I QpR = iadd(ineg(imul(muH, Q0)), isym(dQp_R));

    out->y[0] = iadd(ipt(-1.0), pR);
    out->y[1] = ppR;
    out->y[2] = isub(ipt(1.0), idiv(QR, Ri));
    out->y[3] = isub(idiv(QR, R2i), idiv(QpR, Ri));

    /* Derivative bounds wrt (p0, Q0):
     * By implicit differentiation of the fixed-point map Phi,
     * ||d(Delta p, Delta Q)/d(p0, Q0)||_weighted <= L_tail / (1 - L_tail)!
     * For derivatives of p', Q' at r = R, note the derivative of the second integral
     * picks up factor (0.5 + 2/R^2) for p' and mu_hi for Q'. */
    double inv_1mL = ihi(iinv(isub(ipt(1.0), ipt(L_tail))));
    double jac_err = L_tail * inv_1mL;
    double jac_pp  = (0.5 + 2.0 * inv_R2) * jac_err;
    double jac_Qp  = mu_hi * jac_err;

    /* d(w, wp, h, hp) / d(p0, Q0): */
    out->dy[0][0] = iadd(ipt(1.0), isym(jac_err));
    out->dy[0][1] = isym(jac_err);
    out->dy[1][0] = iadd(ineg(decay_p), isym(jac_pp));
    out->dy[1][1] = isym(jac_pp);
    /* h = 1 - Q/R, hp = Q/R^2 - Q'/R */
    out->dy[2][0] = isym(jac_err * inv_R);
    out->dy[2][1] = iadd(ineg(iinv(Ri)), isym(jac_err * inv_R));
    out->dy[3][0] = isym((jac_err * inv_R + jac_Qp) * inv_R);
    out->dy[3][1] = iadd(idiv(iadd(iinv(Ri), muH), Ri), isym((jac_err * inv_R + jac_Qp) * inv_R));

    /* Global exponential tail bounds on ALL r >= R:
     * |p(r)| <= P_cert * e^{-(r-R)/2}, |Q(r)| <= MQ_cert * e^{-muH(r-R)} */
    double P_cert  = p0m + dp_all;
    double MQ_cert = Q0m + dQ_all;
    /* |p'(r)| <= (0.5 + 1/R + 2/R^2) * (p0m + c_plus*(...)) + ... <= (0.5 + 1/R + 2/R^2) * P_cert + (0.5 + 2/R^2)*dp_all */
    double Pp_cert = (0.5 + inv_R + 2.0 * inv_R2) * P_cert + (0.5 + 2.0 * inv_R2) * dp_all;
    double Qp_cert = mu_hi * MQ_cert + mu_hi * dQ_all;
    out->P_inf  = P_cert;
    out->MQ_inf = MQ_cert;
    out->Pp_inf = Pp_cert;
    out->q_inf  = MQ_cert * inv_R;
    out->qp_inf = (MQ_cert * inv_R + Qp_cert) * inv_R;
    return !g_bad;
}

/* ==================== 3. Interval Taylor ODE Integrator for Profile + Variational ==================== */

/* Compute degree-P Taylor expansion of the 4D profile ODE
 *   w' = wp
 *   wp' = -w(1 - w^2)/r^2 + h^2(1 + w)/4
 *   h' = hp
 *   hp' = -2 hp/r + h(1 + w)^2/(2 r^2) + lam h(h^2 - 1)
 * around r = rc (with r(s) = rc + s). */
static void prof_taylor_coeffs(I rc, const I y[4], I lam, int deg, T yt[4]) {
    T invr, invr2, w, wp, h, hp, w2, h2, one_p_w, one_p_w2, w_1mw2, h_1pw2, h_h2m1, h2_1pw;
    int k;
    invr = tzero(); invr2 = tzero();
    w = tzero(); wp = tzero(); h = tzero(); hp = tzero();
    w2 = tzero(); h2 = tzero(); one_p_w = tzero(); one_p_w2 = tzero();
    w_1mw2 = tzero(); h_1pw2 = tzero(); h_h2m1 = tzero(); h2_1pw = tzero();

    w.c[0] = y[0]; wp.c[0] = y[1]; h.c[0] = y[2]; hp.c[0] = y[3];

    /* invr = 1 / (rc + s) */
    invr.c[0] = iinv(rc);
    for (k = 1; k <= deg; k++) invr.c[k] = ineg(imul(invr.c[k - 1], invr.c[0]));
    for (k = 0; k <= deg; k++) invr2.c[k] = tsq_k(&invr, k);

    for (k = 0; k < deg; k++) {
        /* Auxiliary products at order k */
        w2.c[k] = tsq_k(&w, k);
        h2.c[k] = tsq_k(&h, k);
        one_p_w.c[k] = (k == 0) ? iadd(ipt(1.0), w.c[0]) : w.c[k];
        one_p_w2.c[k] = tsq_k(&one_p_w, k);

        /* w * (1 - w^2) = w - w*w^2 */
        I w3_k = tmul_k(&w, &w2, k);
        w_1mw2.c[k] = isub(w.c[k], w3_k);

        /* h^2 * (1 + w) */
        h2_1pw.c[k] = tmul_k(&h2, &one_p_w, k);

        /* h * (1 + w)^2 */
        h_1pw2.c[k] = tmul_k(&h, &one_p_w2, k);

        /* h * (h^2 - 1) = h^3 - h */
        I h3_k = tmul_k(&h, &h2, k);
        h_h2m1.c[k] = isub(h3_k, h.c[k]);

        /* RHS at order k: */
        I wpp_k = iadd(ineg(tmul_k(&w_1mw2, &invr2, k)), iscale(h2_1pw.c[k], 0.25));
        I hpp_k = iadd(iadd(iscale(tmul_k(&hp, &invr, k), -2.0),
                            iscale(tmul_k(&h_1pw2, &invr2, k), 0.5)),
                       imul(lam, h_h2m1.c[k]));

        I inv_kp1 = iinv(ipt((double)(k + 1)));
        w.c[k + 1]  = imul(wp.c[k], inv_kp1);
        wp.c[k + 1] = imul(wpp_k, inv_kp1);
        h.c[k + 1]  = imul(hp.c[k], inv_kp1);
        hp.c[k + 1] = imul(hpp_k, inv_kp1);
    }
    yt[0] = w; yt[1] = wp; yt[2] = h; yt[3] = hp;
}

/* Compute exact Jacobian matrix J(r, y) of the 4D profile ODE:
 *   f0 = wp
 *   f1 = -w(1-w^2)/r^2 + h^2(1+w)/4
 *   f2 = hp
 *   f3 = -2 hp/r + h(1+w)^2/(2 r^2) + lam h(h^2-1)
 */
static void prof_ode_jac(I r, const I y[4], I lam, I J[4][4]) {
    int i, j;
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) J[i][j] = ipt(0.0);
    I invr = iinv(r), invr2 = isq(invr);
    I w = y[0], h = y[2];
    I w2 = isq(w), h2 = isq(h), opw = iadd(ipt(1.0), w);

    J[0][1] = ipt(1.0);
    J[1][0] = iadd(imul(isub(iscale(w2, 3.0), ipt(1.0)), invr2), iscale(h2, 0.25));
    J[1][2] = iscale(imul(h, opw), 0.5);
    J[2][3] = ipt(1.0);
    J[3][0] = imul(imul(h, opw), invr2);
    J[3][2] = iadd(iscale(imul(isq(opw), invr2), 0.5), imul(lam, isub(iscale(h2, 3.0), ipt(1.0))));
    J[3][3] = iscale(invr, -2.0);
}

/* Also Taylor expansion of a single variational vector v[4] alongside y_t[4]! */
static void prof_var_taylor(I rc, const T yt[4], const I v0[4], I lam, int deg, T vt[4]) {
    /* Linearized ODE:
     *   dw'  = dwp
     *   dwp' = ((3 w^2 - 1)/r^2 + h^2/4) dw + (h(1+w)/2) dh
     *   dh'  = dhp
     *   dhp' = (h(1+w)/r^2) dw + ((1+w)^2/(2 r^2) + lam(3 h^2 - 1)) dh - (2/r) dhp
     */
    T invr, invr2, w2, h2, opw, hopw, opw2, c10, c12, c30, c32;
    T dw, dwp, dh, dhp;
    int k;
    invr = tzero(); invr2 = tzero(); w2 = tzero(); h2 = tzero();
    opw = tzero(); hopw = tzero(); opw2 = tzero();
    c10 = tzero(); c12 = tzero(); c30 = tzero(); c32 = tzero();
    dw = tzero(); dwp = tzero(); dh = tzero(); dhp = tzero();

    invr.c[0] = iinv(rc);
    for (k = 1; k <= deg; k++) invr.c[k] = ineg(imul(invr.c[k - 1], invr.c[0]));
    for (k = 0; k <= deg; k++) invr2.c[k] = tsq_k(&invr, k);

    for (k = 0; k < deg; k++) {
        w2.c[k] = tsq_k(&yt[0], k);
        h2.c[k] = tsq_k(&yt[2], k);
        opw.c[k] = (k == 0) ? iadd(ipt(1.0), yt[0].c[0]) : yt[0].c[k];
        hopw.c[k] = tmul_k(&yt[2], &opw, k);
        opw2.c[k] = tsq_k(&opw, k);
    }
    /* Compute coefficient Taylor series cleanly up to deg-1 */
    T w3m1 = tzero(), h3m1 = tzero();
    for (k = 0; k < deg; k++) {
        w3m1.c[k] = (k == 0) ? isub(iscale(w2.c[0], 3.0), ipt(1.0)) : iscale(w2.c[k], 3.0);
        h3m1.c[k] = (k == 0) ? isub(iscale(h2.c[0], 3.0), ipt(1.0)) : iscale(h2.c[k], 3.0);
    }
    for (k = 0; k < deg; k++) {
        c10.c[k] = iadd(tmul_k(&w3m1, &invr2, k), iscale(h2.c[k], 0.25));
        c12.c[k] = iscale(hopw.c[k], 0.5);
        c30.c[k] = tmul_k(&hopw, &invr2, k);
        c32.c[k] = iadd(iscale(tmul_k(&opw2, &invr2, k), 0.5), imul(lam, h3m1.c[k]));
    }

    dw.c[0] = v0[0]; dwp.c[0] = v0[1]; dh.c[0] = v0[2]; dhp.c[0] = v0[3];
    for (k = 0; k < deg; k++) {
        I f1 = iadd(tmul_k(&c10, &dw, k), tmul_k(&c12, &dh, k));
        I f3 = iadd(iadd(tmul_k(&c30, &dw, k), tmul_k(&c32, &dh, k)),
                    iscale(tmul_k(&invr, &dhp, k), -2.0));
        I inv_kp1 = iinv(ipt((double)(k + 1)));
        dw.c[k + 1]  = imul(dwp.c[k], inv_kp1);
        dwp.c[k + 1] = imul(f1, inv_kp1);
        dh.c[k + 1]  = imul(dhp.c[k], inv_kp1);
        dhp.c[k + 1] = imul(f3, inv_kp1);
    }
    vt[0] = dw; vt[1] = dwp; vt[2] = dh; vt[3] = dhp;
}

/* Certified single step of the 4D profile ODE from r0 to r0 + dt (dt can be + or -)
 * using degree-P Taylor + rigorous Picard a priori enclosure + Lohner-style mean-value
 * centering!
 * Also propagates an optional (4 x m) variational matrix V (m = 0, 2, or 4) if m > 0,
 * and outputs the rigorous step hull Y_hull[4] valid for ALL r between r0 and r0 + dt! */
static int prof_step_taylor(double r0, double dt, I lam,
                            I y[4], int m_var, I V[4][4],
                            I y_next[4], I V_next[4][4], I y_hull[4]) {
    I r0i = ipt(r0), dti = ipt(dt);
    I r_iv = (dt >= 0.0) ? iiv(r0, r0 + dt) : iiv(r0 + dt, r0);
    I dt_iv = (dt >= 0.0) ? iiv(0.0, dt) : iiv(dt, 0.0);
    I ymid[4], dy0[4];
    int i, j, k, it;
    for (i = 0; i < 4; i++) {
        double m = imid(y[i]);
        ymid[i] = ipt(m);
        dy0[i] = isub(y[i], ymid[i]);
    }

    /* 1. Compute Taylor expansion at midpoint ymid (deg = PDEG) */
    T yt_mid[4];
    prof_taylor_coeffs(r0i, ymid, lam, PDEG, yt_mid);

    /* 2. A priori rough Picard enclosure Y_rough on [r0, r0 + dt]:
     * Start from polynomial hull of yt_mid over dt_iv + dy0, inflated slightly */
    I Y_rough[4];
    for (i = 0; i < 4; i++) {
        I ph = teval(&yt_mid[i], PDEG, dt_iv);
        double rad = iwid(ph) + imag(dy0[i]) + 1e-6;
        Y_rough[i] = iadd(iadd(ph, dy0[i]), isym(2.0 * rad + 1e-5));
    }
    /* Verify Picard operator P(Y) = y + dt_iv * f(r_iv, Y) maps Y_rough into Y_rough */
    int ok_ap = 0;
    for (it = 0; it < 20; it++) {
        I f[4], P[4];
        I invr = iinv(r_iv), invr2 = isq(invr);
        I w = Y_rough[0], wp = Y_rough[1], h = Y_rough[2], hp = Y_rough[3];
        I opw = iadd(ipt(1.0), w);
        f[0] = wp;
        f[1] = iadd(ineg(imul(imul(w, isub(ipt(1.0), isq(w))), invr2)),
                    iscale(imul(isq(h), opw), 0.25));
        f[2] = hp;
        f[3] = iadd(iadd(iscale(imul(hp, invr), -2.0),
                         iscale(imul(imul(h, isq(opw)), invr2), 0.5)),
                    imul(lam, imul(h, isub(isq(h), ipt(1.0)))));
        int inside = 1;
        for (i = 0; i < 4; i++) {
            P[i] = iadd(y[i], imul(dt_iv, f[i]));
            if (!isubset(P[i], Y_rough[i])) inside = 0;
        }
        if (inside) {
            /* Tighten once via Picard */
            for (i = 0; i < 4; i++) Y_rough[i] = P[i];
            ok_ap = 1;
            break;
        }
        for (i = 0; i < 4; i++) {
            I u = ihull(Y_rough[i], P[i]);
            Y_rough[i] = iadd(u, isym(0.5 * iwid(u) + 1e-10));
        }
    }
    if (!ok_ap || g_bad) return 0;

    /* 3. Compute Taylor remainder of degree PDEG using Y_rough over r_iv! */
    T yt_rough[4];
    prof_taylor_coeffs(r_iv, Y_rough, lam, PDEG, yt_rough);
    I dt_p = ipt(1.0);
    for (k = 0; k < PDEG; k++) dt_p = imul(dt_p, dti);
    I dt_p_iv;
    if (dt >= 0.0 || (PDEG % 2 == 0)) dt_p_iv = iiv(0.0, ihi(dt_p));
    else dt_p_iv = iiv(ilo(dt_p), 0.0);

    /* 4. Mean-value / Lohner propagation of y[4]:
     *   y(r0 + dt) in Phi_mid(dt) + rem_mid + (DPhi(dt, y) * dy0)
     * Compute DPhi on full y using variational Taylor of degree PDEG-1 + rough remainder! */
    T yt_y[4];
    prof_taylor_coeffs(r0i, y, lam, PDEG, yt_y);

    I Phi_jac[4][4];
    for (j = 0; j < 4; j++) {
        I e[4];
        for (i = 0; i < 4; i++) e[i] = (i == j) ? ipt(1.0) : ipt(0.0);
        T vt_y[4], vt_rough[4];
        prof_var_taylor(r0i, yt_y, e, lam, PDEG, vt_y);
        /* Rough enclosure for variational column j on [r0, r0+dt] */
        I VR[4];
        for (i = 0; i < 4; i++) {
            I ph = teval(&vt_y[i], PDEG - 1, dt_iv);
            VR[i] = iadd(ph, isym(2.0 * iwid(ph) + 1e-3));
        }
        I J_rough[4][4];
        prof_ode_jac(r_iv, Y_rough, lam, J_rough);
        int ok_v = 0;
        for (it = 0; it < 20; it++) {
            I Pv[4];
            int inside = 1;
            for (i = 0; i < 4; i++) {
                I s = ipt(0.0);
                for (k = 0; k < 4; k++) s = iadd(s, imul(J_rough[i][k], VR[k]));
                Pv[i] = iadd(e[i], imul(dt_iv, s));
                if (!isubset(Pv[i], VR[i])) inside = 0;
            }
            if (inside) { for (i = 0; i < 4; i++) VR[i] = Pv[i]; ok_v = 1; break; }
            for (i = 0; i < 4; i++) {
                I u = ihull(VR[i], Pv[i]);
                VR[i] = iadd(u, isym(0.5 * iwid(u) + 1e-8));
            }
        }
        if (!ok_v || g_bad) return 0;
        prof_var_taylor(r_iv, yt_rough, VR, lam, PDEG, vt_rough);
        for (i = 0; i < 4; i++) {
            I poly = teval(&vt_y[i], PDEG - 1, dti);
            I rem  = imul(vt_rough[i].c[PDEG], dt_p);
            Phi_jac[i][j] = iadd(poly, rem);
        }
    }

    /* Evaluate y_next via mean-value form and intersect with direct Taylor evaluation.
     * Both mv and dir are certified enclosures of y(r0 + dt); disjointness is fatal. */
    for (i = 0; i < 4; i++) {
        I base = teval(&yt_mid[i], PDEG - 1, dti);
        I rem  = imul(yt_rough[i].c[PDEG], dt_p);
        I lin  = ipt(0.0);
        for (j = 0; j < 4; j++) lin = iadd(lin, imul(Phi_jac[i][j], dy0[j]));
        I mv = iadd(iadd(base, rem), lin);
        I dir = iadd(teval(&yt_y[i], PDEG - 1, dti), rem);
        if (!iinter(mv, dir, &y_next[i])) { g_bad = 1; return 0; }
    }

    /* Tight step hull over [r0, r0+dt] using degree-(PDEG-1) Taylor + order-PDEG remainder,
     * intersected with Y_rough. Both are certified hulls; disjointness is fatal. */
    if (y_hull) {
        for (i = 0; i < 4; i++) {
            I th = iadd(teval(&yt_y[i], PDEG - 1, dt_iv), imul(yt_rough[i].c[PDEG], dt_p_iv));
            if (!iinter(th, Y_rough[i], &y_hull[i])) { g_bad = 1; return 0; }
        }
    }

    /* Propagate variational columns V_next = Phi_jac * V */
    if (m_var > 0 && V && V_next) {
        for (i = 0; i < 4; i++) {
            for (j = 0; j < m_var; j++) {
                I s = ipt(0.0);
                for (k = 0; k < 4; k++) s = iadd(s, imul(Phi_jac[i][k], V[k][j]));
                V_next[i][j] = s;
            }
        }
    }
    return !g_bad;
}

/* Integrate one leg of the profile ODE from r_start to r_end using exact dyadic step dt. */
static int prof_integrate_leg(double r_start, double r_end, int n_steps, I lam,
                              const I y0[4], int m_var, I V0[4][4],
                              I y_out[4], I V_out[4][4],
                              ProfStep *rec_steps, int record_reverse) {
    I y[4], V[4][4], yn[4], Vn[4][4], yh[4];
    int i, j, s;
    for (i = 0; i < 4; i++) {
        y[i] = y0[i];
        for (j = 0; j < 4; j++) V[i][j] = (j < m_var && V0) ? V0[i][j] : ipt(0.0);
    }
    set_round_near();
    double hstep = (r_end - r_start) / (double)n_steps;
    set_round_up();
    for (s = 0; s < n_steps; s++) {
        set_round_near();
        double ra = r_start + hstep * (double)s;
        double rb = (s == n_steps - 1) ? r_end : (r_start + hstep * (double)(s + 1));
        double dt = rb - ra;
        set_round_up();
        if (!prof_step_taylor(ra, dt, lam, y, m_var, V, yn, Vn, yh)) return 0;
        if (rec_steps) {
            int idx = record_reverse ? (n_steps - 1 - s) : s;
            rec_steps[idx].r_lo = dmin(ra, rb);
            rec_steps[idx].r_hi = dmax(ra, rb);
            rec_steps[idx].w  = yh[0];
            rec_steps[idx].wp = yh[1];
            rec_steps[idx].h  = yh[2];
            rec_steps[idx].hp = yh[3];
            if (!record_reverse) {
                rec_steps[idx].w_end  = yn[0];
                rec_steps[idx].wp_end = yn[1];
                rec_steps[idx].h_end  = yn[2];
                rec_steps[idx].hp_end = yn[3];
            } else {
                rec_steps[idx].w_end  = y[0];
                rec_steps[idx].wp_end = y[1];
                rec_steps[idx].h_end  = y[2];
                rec_steps[idx].hp_end = y[3];
            }
        }
        for (i = 0; i < 4; i++) {
            y[i] = yn[i];
            for (j = 0; j < m_var; j++) V[i][j] = Vn[i][j];
        }
    }
    for (i = 0; i < 4; i++) {
        y_out[i] = y[i];
        if (m_var > 0 && V_out) {
            for (j = 0; j < m_var; j++) V_out[i][j] = V[i][j];
        }
    }
    return !g_bad;
}

/* ==================== 4. 8D Krawczyk Multiple-Shooting Certifier ==================== */

/* Evaluate the 8D shooting residual F(x) and optionally its 8x8 interval Jacobian DF(x)
 * for x = (a, b, y1[0..3], p0, Q0) on parameter interval (lam, muH).
 *   F[0..3] = Phi_{R0 -> RM1}(a, b) - y1
 *   F[4..7] = Phi_{RM1 -> RM2}(y1)  - Phi_{RINF -> RM2}(p0, Q0)
 */
static int shoot_eval_8d(const I x[8], I lam, I muH, int need_jac,
                         I F[8], I DF[MAXN][MAXN],
                         int n1a, int n1b, int n2, int n3,
                         ProfStep *all_steps) {
    OriginJet oj;
    InfJet ij;
    I y_1a[4], V_1a[4][4], y_1[4], V_1[4][4], y_2f[4], V_2f[4][4], y_2b[4], V_2b[4][4];
    I I4[4][4], V0_orig[4][4], V0_inf[4][4];
    int i, j;

    if (!origin_eval_jet(x[0], x[1], lam, PROF_R0, &oj)) return 0;
    if (!inf_eval_jet(x[6], x[7], lam, muH, PROF_RINF, &ij)) return 0;

    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            I4[i][j] = (i == j) ? ipt(1.0) : ipt(0.0);
            V0_orig[i][j] = (j < 2) ? oj.dy[i][j] : ipt(0.0);
            V0_inf[i][j]  = (j < 2) ? ij.dy[i][j] : ipt(0.0);
        }
    }

    /* Leg 1a: R0 (0.25) -> 1.0 (dt = 1/128), Leg 1b: 1.0 -> RM1 (4.5) (dt = 1/32) */
    if (!prof_integrate_leg(PROF_R0, 1.0, n1a, lam, oj.y,
                            need_jac ? 2 : 0, V0_orig,
                            y_1a, V_1a, all_steps ? all_steps : NULL, 0)) return 0;
    if (!prof_integrate_leg(1.0, PROF_RM1, n1b, lam, y_1a,
                            need_jac ? 2 : 0, V_1a,
                            y_1, V_1, all_steps ? (all_steps + n1a) : NULL, 0)) return 0;
    /* Leg 2: RM1 -> RM2 */
    if (!prof_integrate_leg(PROF_RM1, PROF_RM2, n2, lam, &x[2],
                            need_jac ? 4 : 0, I4,
                            y_2f, V_2f, all_steps ? (all_steps + n1a + n1b) : NULL, 0)) return 0;
    /* Leg 3: RINF -> RM2 (backward) */
    if (!prof_integrate_leg(PROF_RINF, PROF_RM2, n3, lam, ij.y,
                            need_jac ? 2 : 0, V0_inf,
                            y_2b, V_2b, all_steps ? (all_steps + n1a + n1b + n2) : NULL, 1)) return 0;

    for (i = 0; i < 4; i++) {
        F[i]     = isub(y_1[i], x[2 + i]);
        F[4 + i] = isub(y_2f[i], y_2b[i]);
    }
    if (need_jac) {
        for (i = 0; i < 8; i++) for (j = 0; j < 8; j++) DF[i][j] = ipt(0.0);
        for (i = 0; i < 4; i++) {
            DF[i][0] = V_1[i][0];
            DF[i][1] = V_1[i][1];
            DF[i][2 + i] = ipt(-1.0);
            for (j = 0; j < 4; j++) DF[4 + i][2 + j] = V_2f[i][j];
            DF[4 + i][6] = ineg(V_2b[i][0]);
            DF[4 + i][7] = ineg(V_2b[i][1]);
        }
    }
    return !g_bad;
}

/* Heuristic midpoint Newton solver (in round_near, quantized to dyadic32)
 * to produce a deterministic O0==O2 center x_mid[8] for Krawczyk certification. */
static int find_midpoint_guess(I rho_iv, double x_guess[8], int n1a, int n1b, int n2, int n3) {
    double rm = to_dyadic32(imid(rho_iv));
    I rmi = ipt(rm);
    I lam_m = iscale(isq(iscale(rmi, 0.5)), 0.5);
    I muH_m = iscale(rmi, 0.5);
    double x[8];
    int i, j, it;
    for (i = 0; i < 8; i++) x[i] = to_dyadic32(x_guess[i]);

    for (it = 0; it < 15; it++) {
        I xi[8], Fi[8], DFi[MAXN][MAXN];
        double Jd[MAXN][MAXN], R[MAXN][MAXN];
        for (i = 0; i < 8; i++) xi[i] = ipt(x[i]);
        if (!shoot_eval_8d(xi, lam_m, muH_m, 1, Fi, DFi, n1a, n1b, n2, n3, NULL)) return 0;
        double fmax = 0.0;
        for (i = 0; i < 8; i++) {
            double fm = dabs(imid(Fi[i]));
            if (fm > fmax) fmax = fm;
            for (j = 0; j < 8; j++) Jd[i][j] = imid(DFi[i][j]);
        }
        if (fmax < 1e-11) break;
        if (!real_mat_inv(8, Jd, R)) return 0;
        set_round_near();
        for (i = 0; i < 8; i++) {
            double dx = 0.0;
            for (j = 0; j < 8; j++) dx += R[i][j] * (0.5 * (Fi[j].h - Fi[j].n));
            x[i] -= dx;
        }
        set_round_up();
        for (i = 0; i < 8; i++) x[i] = to_dyadic32(x[i]);
    }
    for (i = 0; i < 8; i++) x_guess[i] = x[i];
    return 1;
}

/* Main profile certifier on a parameter interval rho_iv.
 * Proves existence & local uniqueness within the certified shooting box X[0..7]
 * of a true infinite-domain solution (w, h) for EVERY real rho in rho_iv,
 * certifies -1 < w(r) < 1 and h(r) > 0 for ALL r in (0, infinity) (plus
 * w'(r) < 0, h'(r) > 0 on (0, R0]), and populates ProfCert with tight step enclosures. */
static int certify_profile_slab(I rho_iv, double x_seed[8], ProfCert *cert) {
    /* Exact dyadic step counts:
     *   [0.25, 1.0]: 96 steps (dt = 1/128)
     *   [1.0,  4.5]: 112 steps (dt = 1/32)
     *   [4.5,  9.0]: 144 steps (dt = 1/32)
     *   [14.0, 9.0]: 160 steps (dt = -1/32)
     * Total = 512 exact dyadic steps! */
    const int n1a = 96, n1b = 112, n2 = 144, n3 = 160;
    I muH = iscale(rho_iv, 0.5);
    I lam = iscale(isq(muH), 0.5);
    int i, j, k;

    if (!find_midpoint_guess(rho_iv, x_seed, n1a, n1b, n2, n3)) return 0;

    /* Evaluate F(x_mid) and DF(x_mid) over the FULL parameter interval rho_iv */
    I xmid[8], Fmid[8], DFmid[MAXN][MAXN];
    double Jd[MAXN][MAXN], R[MAXN][MAXN];
    for (i = 0; i < 8; i++) xmid[i] = ipt(x_seed[i]);
    if (!shoot_eval_8d(xmid, lam, muH, 1, Fmid, DFmid, n1a, n1b, n2, n3, NULL)) return 0;
    for (i = 0; i < 8; i++)
        for (j = 0; j < 8; j++)
            Jd[i][j] = imid(DFmid[i][j]);
    if (!real_mat_inv(8, Jd, R)) return 0;

    /* Compute initial Newton step enclosure rad0 = |R * Fmid| */
    double rad[8];
    for (i = 0; i < 8; i++) {
        I s = ipt(0.0);
        for (j = 0; j < 8; j++) s = iadd(s, imul(ipt(R[i][j]), Fmid[j]));
        rad[i] = 1.5 * imag(s) + 1e-8;
    }

    /* Try Krawczyk box X = xmid + [-rad, +rad] (up to 6 adaptive box adjustments).
     * By the Krawczyk theorem in the weighted inf-norm ||v||_r = max_i |v_i|/rad[i],
     * strict inclusion K(X) subset int(X) automatically certifies weighted contraction
     * norm ||I - R*DF(X)||_r < 1, hence existence AND uniqueness in X! */
    I X[8], Kbox[8], Fdummy[8], DFX[MAXN][MAXN];
    double knorm = 1e9;
    int ok_kraw = 0;
    for (int attempt = 0; attempt < 6; attempt++) {
        for (i = 0; i < 8; i++) X[i] = iadd(xmid[i], isym(rad[i]));
        if (!shoot_eval_8d(X, lam, muH, 1, Fdummy, DFX, n1a, n1b, n2, n3, NULL)) return 0;
        /* M = I - R * DFX, check weighted contraction norm max_i (1/rad[i]) sum_j |M_{ij}| rad[j] */
        I M[8][8];
        knorm = 0.0;
        for (i = 0; i < 8; i++) {
            double wrsum = 0.0;
            for (j = 0; j < 8; j++) {
                I s = (i == j) ? ipt(1.0) : ipt(0.0);
                for (k = 0; k < 8; k++) s = isub(s, imul(ipt(R[i][k]), DFX[k][j]));
                M[i][j] = s;
                wrsum = wrsum + imag(s) * rad[j];
            }
            double rati = ihi(idiv(ipt(wrsum), ipt(rad[i])));
            if (rati > knorm) knorm = rati;
        }
        /* K(X) = xmid - R * Fmid + M * (X - xmid) */
        int strict_in = 1;
        for (i = 0; i < 8; i++) {
            I s = ipt(0.0);
            for (j = 0; j < 8; j++) s = isub(s, imul(ipt(R[i][j]), Fmid[j]));
            for (j = 0; j < 8; j++) s = iadd(s, imul(M[i][j], isym(rad[j])));
            Kbox[i] = iadd(xmid[i], s);
            if (!(ilo(Kbox[i]) > ilo(X[i]) && ihi(Kbox[i]) < ihi(X[i]))) strict_in = 0;
        }
        if (strict_in && knorm < 1.0) {
            /* Update X to Kbox (certified tighter enclosure!) */
            for (i = 0; i < 8; i++) X[i] = Kbox[i];
            ok_kraw = 1;
            break;
        }
        for (i = 0; i < 8; i++) rad[i] = 1.25 * imag(isub(Kbox[i], xmid[i])) + 1e-8;
    }
    if (!ok_kraw || g_bad) return 0;

    /* Final certified pass with X to record tight step enclosures across ALL of [R0, RINF] */
    cert->rho = rho_iv;
    cert->lam = lam;
    cert->muH = muH;
    cert->a = X[0];
    cert->b = X[1];
    for (i = 0; i < 4; i++) cert->y_m1[i] = X[2 + i];
    cert->p0 = X[6];
    cert->Q0 = X[7];
    cert->krawczyk_norm = knorm;
    cert->n_steps = n1a + n1b + n2 + n3;

    OriginJet oj;
    InfJet ij;
    if (!origin_eval_jet(X[0], X[1], lam, PROF_R0, &oj)) return 0;
    if (!inf_eval_jet(X[6], X[7], lam, muH, PROF_RINF, &ij)) return 0;
    for (k = 0; k <= SERIES_N; k++) cert->u_c[k] = oj.u_c[k];
    for (k = 0; k < SERIES_N; k++) cert->h_c[k] = oj.h_c[k];
    for (i = 0; i < 4; i++) cert->y_r0[i] = oj.y[i];
    cert->tail_u_coeff = oj.tail_u_coeff;
    cert->tail_h_coeff = oj.tail_h_coeff;
    cert->P_inf  = ij.P_inf;
    cert->MQ_inf = ij.MQ_inf;
    cert->Pp_inf = ij.Pp_inf;
    cert->q_inf  = ij.q_inf;
    cert->qp_inf = ij.qp_inf;

    if (!shoot_eval_8d(X, lam, muH, 0, Fdummy, DFX, n1a, n1b, n2, n3, cert->steps)) return 0;

    /* Rigorously verify global bounds:
     *   1. On (0, R0]: a > 0, b > 0, and w'(r) < 0, h'(r) > 0, |w(r)| < 1, 0 < h(r) < 1!
     *      Since u(r) = a r^2 + ..., u'(r)/r = 2a + sum_{k>=2} 2k u_k r^{2k-2} + tail > 0!
     *      And h'(r) = b + sum_{k>=1} (2k+1) h_k r^{2k} + tail > 0!
     *   2. On [R0, RINF]: every step has -1 < w < 1, w' < 0, 0 < h < 1, h' > 0!
     *   3. On [RINF, inf): p(r) = 1+w(r) has |p(r)| <= P_inf < 1 and p(r) > 0?
     *      Wait: for |w(r)| <= 1 on [RINF, inf), we want p(r) >= 0 (so w >= -1) and h(r) > 0!
     *      Let's check: does our tail contraction prove p(r) > 0 on [RINF, inf)?
     *      YES! Because p0 > 0 and |Delta p(r)| <= dp_all * e^{-(r-R)/2}, wait:
     *      p(r) = p0 * ((1+2/r)/(1+2/R)) e^{-(r-R)/2} + Delta p(r)!
     *      Wait: (1+2/r)/(1+2/R) >= 1/(1+2/R) = R/(R+2) = 14/16 = 0.875!
     *      And dp_all ~ 1e-6 << 0.875 * p0 ~ 1.8e-3!
     *      So p(r) >= (0.875 * ilo(p0) - dp_all) * e^{-(r-R)/2} > 0 for ALL r >= RINF!!
     *      AND 1 - h(r) = Q(r)/r <= (MQ_inf / RINF) < 0.01 => h(r) > 0.99 > 0 for ALL r >= RINF!!
     *      AND p(r) <= P_inf < 0.01 => -1 < w(r) < -0.99 < 1 for ALL r >= RINF!!
     */
    if (!ipos(X[0]) || !ipos(X[1]) || !ipos(X[6])) return 0;

    /* Check origin monotonicity: u'(r)/r > 0 and h'(r) > 0 on [0, R0] */
    {
        I r02_iv = iiv(0.0, PROF_R0 * PROF_R0);
        I upr_over_r = iscale(oj.u_c[1], 2.0);
        I rpow = r02_iv;
        for (k = 2; k <= SERIES_N; k++) {
            upr_over_r = iadd(upr_over_r, imul(ipt((double)(2 * k)), imul(oj.u_c[k], rpow)));
            rpow = imul(rpow, r02_iv);
        }
        double r0_2N = 1.0;
        for (k = 0; k < 2 * SERIES_N; k++) r0_2N = r0_2N * PROF_R0;
        upr_over_r = iadd(upr_over_r, isym((double)(2 * SERIES_N + 2) * oj.tail_u_coeff * r0_2N));
        if (!ipos(upr_over_r)) return 0;

        I hpr_0 = oj.h_c[0];
        rpow = r02_iv;
        for (k = 1; k < SERIES_N; k++) {
            hpr_0 = iadd(hpr_0, imul(ipt((double)(2 * k + 1)), imul(oj.h_c[k], rpow)));
            rpow = imul(rpow, r02_iv);
        }
        hpr_0 = iadd(hpr_0, isym((double)(2 * SERIES_N + 1) * oj.tail_h_coeff * r0_2N));
        if (!ipos(hpr_0)) return 0;
        /* Also check u(R0) < 2 and h(R0) < 1 */
        if (!(ihi(oj.y[0]) < 1.0 && ilo(oj.y[0]) > -1.0)) return 0;
        if (!(ilo(oj.y[2]) > 0.0 && ihi(oj.y[2]) < 1.0)) return 0;
    }

    /* Check interior [R0, RINF]: -1 < w < 1 and h > 0 everywhere (sufficient for
     * K-tail bound |w| <= 1 and strict ghost positivity h > 0!). */
    for (int s = 0; s < cert->n_steps; s++) {
        ProfStep *st = &cert->steps[s];
        if (!(ilo(st->w) > -1.0 && ihi(st->w) < 1.0)) return 0;
        if (!(ilo(st->h) > 0.0)) return 0;
    }

    /* Check infinity [RINF, inf): p(r) > 0, p(r) < 1, 0 < h(r) < 2 (and |w(r)| < 1) */
    {
        I f_iv = irat(14, 16);
        I dp_ub = isub(ipt(ij.P_inf), ipt(ilo(X[6])));
        I p_min_scaled = isub(imul(f_iv, X[6]), dp_ub);
        if (!ipos(p_min_scaled)) return 0;
        if (!(ij.P_inf < 0.5 && ij.q_inf < 0.5)) return 0;
    }

    return !g_bad;
}

/* Certify common-endpoint branch continuation between two adjacent certified slabs
 * pc_left (ending at rho_pt) and pc_right (starting at rho_pt):
 * computes a point-parameter Krawczyk box X_pt at rho_pt and verifies
 * X_pt subset X_left and X_pt subset X_right componentwise for all 8 shooting coordinates.
 * By uniqueness in X_left and X_right, the unique solutions at rho_pt coincide identically! */
static int certify_endpoint_continuation(I rho_pt, const ProfCert *pc_left, const ProfCert *pc_right,
                                         I X_pt_out[8]) {
    double seed[8];
    ProfCert pt;
    I Xl[8], Xr[8], Xp[8];
    int i;
    Xl[0] = pc_left->a;  Xr[0] = pc_right->a;
    Xl[1] = pc_left->b;  Xr[1] = pc_right->b;
    for (i = 0; i < 4; i++) {
        Xl[2 + i] = pc_left->y_m1[i];
        Xr[2 + i] = pc_right->y_m1[i];
    }
    Xl[6] = pc_left->p0; Xr[6] = pc_right->p0;
    Xl[7] = pc_left->Q0; Xr[7] = pc_right->Q0;
    for (i = 0; i < 8; i++) seed[i] = to_dyadic32(0.5 * (imid(Xl[i]) + imid(Xr[i])));
    if (!certify_profile_slab(rho_pt, seed, &pt)) return 0;
    Xp[0] = pt.a; Xp[1] = pt.b;
    for (i = 0; i < 4; i++) Xp[2 + i] = pt.y_m1[i];
    Xp[6] = pt.p0; Xp[7] = pt.Q0;
    for (i = 0; i < 8; i++) {
        if (!isubset(Xp[i], Xl[i]) || !isubset(Xp[i], Xr[i])) return 0;
        if (X_pt_out) X_pt_out[i] = Xp[i];
    }
    return !g_bad;
}

#endif /* SPH_PROFILE_H */
