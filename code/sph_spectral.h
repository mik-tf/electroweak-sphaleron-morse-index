/* sph_spectral.h
 *
 * Rigorous C99 directed-rounding spectral certifiers for the electroweak
 * Klinkhamer-Manton sphaleron Hessian:
 *   1. Tail constant c1 < thresh over all r in (0, infinity) -> proves ALL K >= 5
 *      have strict positivity (index 0, nullity 0).
 *   2. Pointwise interval LDL^T positivity of C_K(w) + (1/4)I + r^2 W_K(r) > 0
 *      over all r in (0, infinity) for K=2(6), K=3(7,6), K=4(7,6).
 *   3. Exact 1st-order-split Volterra shifted-Riccati contraction on (0, R0] in
 *      the exact L-eigenbasis.
 *   4. Order-4 interval Taylor (degree-3 polynomial + O(h^4) interval remainder)
 *      + midpoint-centered symmetric matrix Riccati integrator (S-mode and
 *      T = S^{-1}-mode) using exact Taylor jets of V(r), active substepping
 *      via RiccatiPlan.substeps, Sylvester LDL^T inertia certification across
 *      the single conjugate point, and invariant positive cone closure at RINF.
 *   5. Explicit C^1_c((0, infinity)) negative Rayleigh quotient trial function
 *      for K=0 even (3-block), plus certified two-sided unstable eigenvalue
 *      bracket [mu_lo, mu_hi].
 */
#ifndef SPH_SPECTRAL_H
#define SPH_SPECTRAL_H

#include "sph_interval.h"
#include "sph_blocks.h"
#include "sph_profile.h"

#define RDEG 4 /* Order of Riccati Taylor integrator: degree 3 polynomial + O(h^4) remainder */

typedef enum {
    CERT_OK = 0,
    CERT_ERR_ARITH_BAD = 1,          /* g_bad / NaN / overflow / div0 / disjoint intersection */
    CERT_ERR_TAIL_INF_POT = 2,       /* V(r) - delta*I > 0 on [RINF, infinity) failed */
    CERT_ERR_C1_LDL = 3,             /* r^2 W + thresh*I failed LDL^T positivity */
    CERT_ERR_PT_LDL = 4,             /* C_K + (1/4)I + r^2 W failed LDL^T positivity */
    CERT_ERR_RIC_VOLTERRA = 5,       /* origin Volterra contraction failed */
    CERT_ERR_RIC_STEP_S = 6,         /* S-mode Riccati step failed (blowup / pole) */
    CERT_ERR_RIC_SWITCH_INV = 7,     /* S -> T interval matrix inversion failed */
    CERT_ERR_RIC_SWITCH_INERTIA = 8, /* T(r1) inertia != (1, 0, n-1) or T(r2) != (0, 0, n) */
    CERT_ERR_RIC_STEP_T = 9,         /* T-mode Riccati step failed */
    CERT_ERR_RIC_END_INERTIA = 10,   /* S(RINF) or T(RINF) failed positive definiteness */
    CERT_ERR_RAYLEIGH = 11,          /* K=0 Rayleigh quotient not strictly negative */
    CERT_ERR_PROFILE = 12            /* profile certification failed */
} CertStatus;

static const char *cert_status_name(CertStatus st) {
    switch (st) {
        case CERT_OK:                     return "CERT_OK";
        case CERT_ERR_ARITH_BAD:          return "CERT_ERR_ARITH_BAD";
        case CERT_ERR_TAIL_INF_POT:       return "CERT_ERR_TAIL_INF_POT";
        case CERT_ERR_C1_LDL:             return "CERT_ERR_C1_LDL";
        case CERT_ERR_PT_LDL:             return "CERT_ERR_PT_LDL";
        case CERT_ERR_RIC_VOLTERRA:       return "CERT_ERR_RIC_VOLTERRA";
        case CERT_ERR_RIC_STEP_S:         return "CERT_ERR_RIC_STEP_S";
        case CERT_ERR_RIC_SWITCH_INV:     return "CERT_ERR_RIC_SWITCH_INV";
        case CERT_ERR_RIC_SWITCH_INERTIA: return "CERT_ERR_RIC_SWITCH_INERTIA";
        case CERT_ERR_RIC_STEP_T:         return "CERT_ERR_RIC_STEP_T";
        case CERT_ERR_RIC_END_INERTIA:    return "CERT_ERR_RIC_END_INERTIA";
        case CERT_ERR_RAYLEIGH:           return "CERT_ERR_RAYLEIGH";
        case CERT_ERR_PROFILE:            return "CERT_ERR_PROFILE";
        default:                          return "CERT_ERR_UNKNOWN";
    }
}

/* Evaluate certified origin-series enclosures (w, wp, h, hp) on r_iv subset [0, R0]. */
static void eval_origin_prof_iv(const ProfCert *pc, I r_iv,
                                I *w_out, I *wp_out, I *h_out, I *hp_out) {
    I r2 = isq(r_iv);
    I u = ipt(0.0), up = ipt(0.0), h = ipt(0.0), hp = ipt(0.0);
    I rp_even = r2, rp_odd = r_iv;
    int k;
    for (k = 1; k <= SERIES_N; k++) {
        u  = iadd(u,  imul(pc->u_c[k], rp_even));
        up = iadd(up, imul(ipt((double)(2 * k)), imul(pc->u_c[k], rp_odd)));
        rp_even = imul(rp_even, r2);
        rp_odd  = imul(rp_odd, r2);
    }
    I rp_h = r_iv, rp_hp = ipt(1.0);
    for (k = 0; k < SERIES_N; k++) {
        h  = iadd(h,  imul(pc->h_c[k], rp_h));
        hp = iadd(hp, imul(ipt((double)(2 * k + 1)), imul(pc->h_c[k], rp_hp)));
        rp_h  = imul(rp_h, r2);
        rp_hp = imul(rp_hp, r2);
    }
    double rmax = ihi(r_iv);
    double r_2N = 1.0;
    for (k = 0; k < 2 * SERIES_N; k++) r_2N = r_2N * rmax;
    double r_2N1 = r_2N * rmax;
    double r_2N2 = r_2N1 * rmax;
    u  = iadd(u,  isym(pc->tail_u_coeff * r_2N2));
    up = iadd(up, isym((double)(2 * SERIES_N + 2) * pc->tail_u_coeff * r_2N1));
    h  = iadd(h,  isym(pc->tail_h_coeff * r_2N1));
    hp = iadd(hp, isym((double)(2 * SERIES_N + 1) * pc->tail_h_coeff * r_2N));

    *w_out  = isub(ipt(1.0), u);
    *wp_out = ineg(up);
    *h_out  = h;
    *hp_out = hp;
}

/* ==================== 1. Certified Infinity Potential Lower Bound ==================== */

static CertStatus certify_inf_potential_pos(const ProfCert *pc, I delta, double *margin_out) {
    I hmin = isub(ipt(1.0), ipt(pc->q_inf));
    I hmax = iadd(ipt(1.0), ipt(pc->q_inf));
    if (g_bad) return CERT_ERR_ARITH_BAD;
    if (!ipos(hmin)) return CERT_ERR_TAIL_INF_POT;
    I hmin2 = isq(hmin);
    I one_m_hmin2 = isub(ipt(1.0), hmin2);
    if (ilo(one_m_hmin2) < 0.0) one_m_hmin2 = iiv(0.0, ihi(one_m_hmin2));

    I d1 = iscale(hmin2, 0.25);
    I d2 = isub(d1, imul(ipt(ihi(pc->lam)), one_m_hmin2));
    I d3 = imul(ipt(ilo(pc->lam)), isub(iscale(hmin2, 3.0), ipt(1.0)));
    double diag_min = dmin(ilo(d1), dmin(ilo(d2), ilo(d3)));

    I s2 = isqrt_int(2);
    I Ri = ipt(PROF_RINF);
    I R2i = isq(Ri);
    I Pi = ipt(pc->P_inf);
    I Ppi = ipt(pc->Pp_inf);
    I qpi = ipt(pc->qp_inf);

    I e1 = idiv(iscale(imul(Pi, iadd(ipt(2.0), Pi)), 2.0), R2i);
    I e2 = idiv(imul(iscale(Ppi, 2.0), s2), Ri);
    I e3 = qpi;
    I e4 = idiv(imul(imul(hmax, Pi), s2), iscale(Ri, 2.0));
    I enorm = iadd(iadd(e1, e2), iadd(e3, e4));

    I margin = isub(isub(ipt(diag_min), ipt(ihi(enorm))), delta);
    if (margin_out) *margin_out = ilo(margin);
    if (g_bad) return CERT_ERR_ARITH_BAD;
    return ipos(margin) ? CERT_OK : CERT_ERR_TAIL_INF_POT;
}

/* ==================== 2. Certified c1 < thresh Tail Constant ==================== */
/* Uses lower endpoint ilo(thresh_iv) so certifying r^2 W(r) + ilo(thresh_iv)*I > 0
 * rigorously certifies c1 < ilo(thresh_iv) <= true rational threshold. */
static CertStatus certify_c1_bound(const ProfCert *pc, const BlockOps *b_even2, const BlockOps *b_odd2,
                                   I thresh_iv, double *min_piv_out) {
    double mpiv = 1e300;
    I th = ipt(ilo(thresh_iv));
    I M[MAXN][MAXN];
    int i, s;
    double inf_m = 0.0;
    CertStatus st_inf = certify_inf_potential_pos(pc, ipt(0.0), &inf_m);
    if (st_inf != CERT_OK) return st_inf;

    for (s = 0; s < 16; s++) {
        set_round_near();
        double ra = PROF_R0 * (double)s / 16.0;
        double rb = PROF_R0 * (double)(s + 1) / 16.0;
        set_round_up();
        I riv = iiv(ra, rb), w, wp, h, hp;
        eval_origin_prof_iv(pc, riv, &w, &wp, &h, &hp);
        double pv;
        eval_r2W_block(b_even2, riv, w, wp, h, hp, pc->lam, M);
        for (i = 0; i < b_even2->n; i++) M[i][i] = iadd(M[i][i], th);
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(b_even2->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_C1_LDL;
        if (pv < mpiv) mpiv = pv;

        eval_r2W_block(b_odd2, riv, w, wp, h, hp, pc->lam, M);
        for (i = 0; i < b_odd2->n; i++) M[i][i] = iadd(M[i][i], th);
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(b_odd2->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_C1_LDL;
        if (pv < mpiv) mpiv = pv;
    }

    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep *st = &pc->steps[s];
        I riv = iiv(st->r_lo, st->r_hi);
        double pv;
        eval_r2W_block(b_even2, riv, st->w, st->wp, st->h, st->hp, pc->lam, M);
        for (i = 0; i < b_even2->n; i++) M[i][i] = iadd(M[i][i], th);
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(b_even2->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_C1_LDL;
        if (pv < mpiv) mpiv = pv;

        eval_r2W_block(b_odd2, riv, st->w, st->wp, st->h, st->hp, pc->lam, M);
        for (i = 0; i < b_odd2->n; i++) M[i][i] = iadd(M[i][i], th);
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(b_odd2->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_C1_LDL;
        if (pv < mpiv) mpiv = pv;
    }
    if (min_piv_out) *min_piv_out = mpiv;
    return g_bad ? CERT_ERR_ARITH_BAD : CERT_OK;
}

/* ==================== 3. Pointwise Block Positivity ==================== */

static CertStatus certify_pointwise_block(const ProfCert *pc, const BlockOps *blk, double *min_piv_out) {
    double mpiv = 1e300;
    I M[MAXN][MAXN];
    int i, s;
    double inf_m = 0.0;
    CertStatus st_inf = certify_inf_potential_pos(pc, ipt(0.0), &inf_m);
    if (st_inf != CERT_OK) return st_inf;

    for (s = 0; s < 16; s++) {
        set_round_near();
        double ra = PROF_R0 * (double)s / 16.0;
        double rb = PROF_R0 * (double)(s + 1) / 16.0;
        set_round_up();
        I riv = iiv(ra, rb), w, wp, h, hp;
        eval_origin_prof_iv(pc, riv, &w, &wp, &h, &hp);
        double pv;
        eval_r2V_block(blk, riv, w, wp, h, hp, pc->lam, M);
        for (i = 0; i < blk->n; i++) M[i][i] = iadd(M[i][i], ipt(0.25));
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(blk->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_PT_LDL;
        if (pv < mpiv) mpiv = pv;
    }

    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep *st = &pc->steps[s];
        I riv = iiv(st->r_lo, st->r_hi);
        double pv;
        eval_r2V_block(blk, riv, st->w, st->wp, st->h, st->hp, pc->lam, M);
        for (i = 0; i < blk->n; i++) M[i][i] = iadd(M[i][i], ipt(0.25));
        if (g_bad) return CERT_ERR_ARITH_BAD;
        if (!isym_posdef(blk->n, M, &pv)) return g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_PT_LDL;
        if (pv < mpiv) mpiv = pv;
    }
    if (min_piv_out) *min_piv_out = mpiv;
    return g_bad ? CERT_ERR_ARITH_BAD : CERT_OK;
}

/* ==================== 4. Shifted Riccati Volterra Start on (0, R0] ==================== */

/* Evaluate Delta V(r) = (C_K(w)-C_K(1))/r^2 + W_K(r) - delta*I at r_iv subset [0, R0]
 * with ZERO 0/0 cancellation. When r_iv = [0, 0], gives exact DV(0). */
static void eval_origin_DV(const ProfCert *pc, const BlockOps *blk, I delta, I r_iv, I DV[MAXN][MAXN]) {
    int n = blk->n, i, j, k;
    I r2_iv = isq(r_iv);
    I ut = ipt(0.0), upr = ipt(0.0), ht = ipt(0.0), hp = ipt(0.0);
    I rp = ipt(1.0);
    for (k = 1; k <= SERIES_N; k++) {
        ut  = iadd(ut,  imul(pc->u_c[k], rp));
        upr = iadd(upr, imul(ipt((double)(2 * k)), imul(pc->u_c[k], rp)));
        rp  = imul(rp, r2_iv);
    }
    rp = ipt(1.0);
    for (k = 0; k < SERIES_N; k++) {
        ht = iadd(ht, imul(pc->h_c[k], rp));
        hp = iadd(hp, imul(ipt((double)(2 * k + 1)), imul(pc->h_c[k], rp)));
        rp = imul(rp, r2_iv);
    }
    double rmax = ihi(r_iv);
    if (rmax > 0.0) {
        double r_2N = 1.0;
        for (k = 0; k < 2 * SERIES_N; k++) r_2N = r_2N * rmax;
        ut  = iadd(ut,  isym(pc->tail_u_coeff * r_2N));
        upr = iadd(upr, isym((double)(2 * SERIES_N + 2) * pc->tail_u_coeff * r_2N));
        ht  = iadd(ht,  isym(pc->tail_h_coeff * r_2N));
        hp  = iadd(hp,  isym((double)(2 * SERIES_N + 1) * pc->tail_h_coeff * r_2N));
    }
    I u = imul(r2_iv, ut);
    I h = imul(r_iv, ht);
    I h2 = isq(h);
    I w_m1_r2  = ineg(ut);
    I w2_m1_r2 = iadd(iscale(ut, -2.0), imul(r2_iv, isq(ut)));
    I wp_r     = ineg(upr);
    I h1pw_2r  = iscale(imul(ht, isub(ipt(2.0), u)), 0.5);

    I c_Pa   = iscale(h2, 0.25);
    I c_Ph   = iadd(imul(pc->lam, isub(h2, ipt(1.0))), iscale(h2, 0.25));
    I c_Pr   = imul(isub(iscale(pc->lam, 2.0), ipt(0.25)), h2);
    I c_SzTz = iscale(w2_m1_r2, -2.0);
    I c_Sp   = iscale(wp_r, -2.0);
    I c_Chp  = hp;
    I c_Cpe  = h1pw_2r;

    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I s = iadd(imul(w_m1_r2, blk->A1[i][j]), imul(w2_m1_r2, blk->A2[i][j]));
            s = iadd(s, imul(c_Pa, blk->Pa[i][j]));
            s = iadd(s, imul(c_Ph, blk->Ph[i][j]));
            s = iadd(s, imul(c_Pr, blk->Pr[i][j]));
            s = iadd(s, imul(c_SzTz, blk->SzTz[i][j]));
            s = iadd(s, imul(c_Sp, blk->Sp[i][j]));
            s = iadd(s, imul(c_Chp, blk->Chp[i][j]));
            s = iadd(s, imul(c_Cpe, blk->Cpe[i][j]));
            if (i == j) s = isub(s, delta);
            imat_set_sym(DV, i, j, s);
        }
    }
}

/* Split-off R(r) = R2*r^2 + Rt(r) Volterra contraction on (0, r_s] in the L-eigenbasis. */
static int certify_riccati_volterra_at(const ProfCert *pc, const BlockOps *blk, I delta,
                                       double r_s, I S0[MAXN][MAXN]) {
    int n = blk->n, i, j, k;
    I DV0[MAXN][MAXN], DV_iv[MAXN][MAXN], R2[MAXN][MAXN];
    eval_origin_DV(pc, blk, delta, ipt(0.0), DV0);
    eval_origin_DV(pc, blk, delta, iiv(0.0, r_s), DV_iv);

    double r2_max = 0.0, ddv_max = 0.0;
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            double d3 = (double)(blk->L[i] + blk->L[j] + 3);
            I r2_val = idiv(DV0[i][j], ipt(d3));
            imat_set_sym(R2, i, j, r2_val);
            if (imag(r2_val) > r2_max) r2_max = imag(r2_val);
            I diff = isub(DV_iv[i][j], DV0[i][j]);
            if (imag(diff) > ddv_max) ddv_max = imag(diff);
        }
    }
    double inv3 = ihi(iinv(ipt(3.0)));
    double inv5 = ihi(iinv(ipt(5.0)));
    double rs2 = r_s * r_s;
    double B0 = ddv_max * inv3 + (double)n * r2_max * r2_max * rs2 * inv5;
    double B = 1.5 * B0 + 1e-10;
    double L_vol = 2.0 * (double)n * (r2_max + B) * rs2 * inv5;
    if (!(L_vol < 0.5)) return 0;
    double B_img = ddv_max * inv3 + (double)n * (r2_max + B) * (r2_max + B) * rs2 * inv5;
    if (!(B_img <= B)) return 0;

    I rsi = ipt(r_s), rs2i = isq(rsi), rs4i = isq(rs2i);
    I R2sq[MAXN][MAXN];
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(R2[i][k], R2[k][j]));
            imat_set_sym(R2sq, i, j, s);
        }
    }
    double rem_sq = (double)n * (2.0 * r2_max * B + B * B);
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            double d3 = (double)(blk->L[i] + blk->L[j] + 3);
            double d5 = (double)(blk->L[i] + blk->L[j] + 5);
            I ddv = isub(DV_iv[i][j], DV0[i][j]);
            I t1 = imul(rs2i, R2[i][j]);
            I t2 = idiv(imul(rs2i, ddv), ipt(d3));
            I t3 = ineg(idiv(imul(rs4i, R2sq[i][j]), ipt(d5)));
            I t4 = isym(ihi(idiv(imul(ipt(rem_sq), rs4i), ipt(d5))));
            I Rij = iadd(iadd(t1, t2), iadd(t3, t4));
            if (i == j) Rij = iadd(Rij, ipt((double)(blk->L[i] + 1)));
            imat_set_sym(S0, i, j, idiv(Rij, rsi));
        }
    }
    return !g_bad;
}

/* ==================== 5. Order-4 Taylor Jets for V_K(r) - delta*I ==================== */

/* Compute order-deg Taylor polynomial Vt[i][j] of V_K(rc + s) - delta*I from
 * profile Taylor series yt[0..3] = (w, wp, h, hp) around rc. */
static void eval_V_taylor(const BlockOps *b, I rc, const T yt[4], I lam, I delta,
                          int deg, T Vt[MAXN][MAXN]) {
    int n = b->n, i, j, k;
    T invr = tzero(), invr2 = tzero(), w2 = tzero(), h2 = tzero();
    T opw = tzero(), w2m1 = tzero(), h2m1 = tzero(), hopw = tzero();
    T cA0 = tzero(), cA1 = tzero(), cA2 = tzero();
    T cPa = tzero(), cPh = tzero(), cPr = tzero();
    T cSz = tzero(), cSp = tzero(), cChp = tzero(), cCpe = tzero();

    invr.c[0] = iinv(rc);
    for (k = 1; k <= deg; k++) invr.c[k] = ineg(imul(invr.c[k - 1], invr.c[0]));
    for (k = 0; k <= deg; k++) invr2.c[k] = tsq_k(&invr, k);

    for (k = 0; k <= deg; k++) {
        w2.c[k] = tsq_k(&yt[0], k);
        h2.c[k] = tsq_k(&yt[2], k);
        opw.c[k] = (k == 0) ? iadd(ipt(1.0), yt[0].c[0]) : yt[0].c[k];
        w2m1.c[k] = (k == 0) ? isub(w2.c[0], ipt(1.0)) : w2.c[k];
        h2m1.c[k] = (k == 0) ? isub(h2.c[0], ipt(1.0)) : h2.c[k];
        hopw.c[k] = tmul_k(&yt[2], &opw, k);
    }

    I two_lam_m_q = isub(iscale(lam, 2.0), ipt(0.25));
    for (k = 0; k <= deg; k++) {
        cA0.c[k]  = invr2.c[k];
        cA1.c[k]  = tmul_k(&yt[0], &invr2, k);
        cA2.c[k]  = tmul_k(&w2, &invr2, k);
        cPa.c[k]  = iscale(h2.c[k], 0.25);
        cPh.c[k]  = iadd(imul(lam, h2m1.c[k]), iscale(h2.c[k], 0.25));
        cPr.c[k]  = imul(two_lam_m_q, h2.c[k]);
        cSz.c[k]  = iscale(tmul_k(&w2m1, &invr2, k), -2.0);
        cSp.c[k]  = iscale(tmul_k(&yt[1], &invr, k), -2.0);
        cChp.c[k] = yt[3].c[k];
        cCpe.c[k] = iscale(tmul_k(&hopw, &invr, k), 0.5);
    }

    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            T v = tzero();
            for (k = 0; k <= deg; k++) {
                I s = imul(cA0.c[k], b->A0[i][j]);
                s = iadd(s, imul(cA1.c[k], b->A1[i][j]));
                s = iadd(s, imul(cA2.c[k], b->A2[i][j]));
                s = iadd(s, imul(cPa.c[k], b->Pa[i][j]));
                s = iadd(s, imul(cPh.c[k], b->Ph[i][j]));
                s = iadd(s, imul(cPr.c[k], b->Pr[i][j]));
                s = iadd(s, imul(cSz.c[k], b->SzTz[i][j]));
                s = iadd(s, imul(cSp.c[k], b->Sp[i][j]));
                s = iadd(s, imul(cChp.c[k], b->Chp[i][j]));
                s = iadd(s, imul(cCpe.c[k], b->Cpe[i][j]));
                if (i == j && k == 0) s = isub(s, delta);
                v.c[k] = s;
            }
            tmat_set_sym(Vt, i, j, v);
        }
    }
}

static void isym_mul(int n, I A[MAXN][MAXN], I B[MAXN][MAXN], I C[MAXN][MAXN]) {
    int i, j, k;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(A[i][k], B[k][j]));
            C[i][j] = s;
        }
}

static void isym_sq(int n, I A[MAXN][MAXN], I C[MAXN][MAXN]) {
    int i, j, k;
    for (i = 0; i < n; i++)
        for (j = i; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(A[i][k], A[k][j]));
            imat_set_sym(C, i, j, s);
        }
}

/* Compute Taylor series up to order deg of S' = V - S^2 from Vt and S0. */
static void riccati_S_taylor(int n, T Vt[MAXN][MAXN], I S0[MAXN][MAXN],
                             int deg, T St[MAXN][MAXN]) {
    int i, j, k, m, p;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            St[i][j] = tzero();
            St[i][j].c[0] = S0[i][j];
        }
    for (k = 0; k < deg; k++) {
        I inv_kp1 = iinv(ipt((double)(k + 1)));
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I sq_k = ipt(0.0);
                for (m = 0; m <= k; m++) {
                    for (p = 0; p < n; p++) {
                        sq_k = iadd(sq_k, imul(St[i][p].c[m], St[p][j].c[k - m]));
                    }
                }
                I val = imul(isub(Vt[i][j].c[k], sq_k), inv_kp1);
                tmat_set_sym_c(St, i, j, k + 1, val);
            }
        }
    }
}

/* Compute Taylor series up to order deg of T' = I - T*V*T from Vt and T0. */
static void riccati_T_taylor(int n, T Vt[MAXN][MAXN], I T0[MAXN][MAXN],
                             int deg, T Tt[MAXN][MAXN]) {
    T VTt[MAXN][MAXN];
    int i, j, k, m, p;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            Tt[i][j] = tzero();
            VTt[i][j] = tzero();
            Tt[i][j].c[0] = T0[i][j];
        }
    for (k = 0; k < deg; k++) {
        for (i = 0; i < n; i++) {
            for (j = 0; j < n; j++) {
                I s = ipt(0.0);
                for (m = 0; m <= k; m++)
                    for (p = 0; p < n; p++)
                        s = iadd(s, imul(Vt[i][p].c[m], Tt[p][j].c[k - m]));
                VTt[i][j].c[k] = s;
            }
        }
        I inv_kp1 = iinv(ipt((double)(k + 1)));
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I tvt_k = ipt(0.0);
                for (m = 0; m <= k; m++)
                    for (p = 0; p < n; p++)
                        tvt_k = iadd(tvt_k, imul(Tt[i][p].c[m], VTt[p][j].c[k - m]));
                I id = (k == 0 && i == j) ? ipt(1.0) : ipt(0.0);
                I val = imul(isub(id, tvt_k), inv_kp1);
                tmat_set_sym_c(Tt, i, j, k + 1, val);
            }
        }
    }
}

/* Certified Order-4 Taylor (degree-3 polynomial + O(h^4) remainder) + Midpoint-Centered
 * step of S' = V(r) - S^2 on [ra, ra + h]. */
static int riccati_taylor_step_S(int n, double h,
                                 T Vt_pt[MAXN][MAXN], T Vt_hull[MAXN][MAXN],
                                 I S0[MAXN][MAXN], I S1[MAXN][MAXN]) {
    I hi = ipt(h), h_iv = iiv(0.0, h);
    I hp = ipt(1.0);
    int i, j, k, it;
    for (k = 0; k < RDEG; k++) hp = imul(hp, hi); /* h^4 */

    I Sm[MAXN][MAXN], D0[MAXN][MAXN];
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            double m = imid(S0[i][j]);
            I sm_v = ipt(m);
            imat_set_sym(Sm, i, j, sm_v);
            imat_set_sym(D0, i, j, isub(S0[i][j], sm_v));
        }
    }

    T St_m[MAXN][MAXN], St_0[MAXN][MAXN];
    riccati_S_taylor(n, Vt_pt, Sm, RDEG, St_m);
    riccati_S_taylor(n, Vt_pt, S0, RDEG, St_0);

    I V_iv[MAXN][MAXN], Sr[MAXN][MAXN], Sr2[MAXN][MAXN], P[MAXN][MAXN];
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            imat_set_sym(V_iv, i, j, Vt_hull[i][j].c[0]);
            I ph = teval(&St_0[i][j], RDEG - 1, h_iv);
            imat_set_sym(Sr, i, j, iadd(ph, isym(1.0 * iwid(ph) + 1e-5)));
        }
    }
    int ok = 0;
    for (it = 0; it < 20; it++) {
        double smax = 0.0;
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++)
                if (imag(Sr[i][j]) > smax) smax = imag(Sr[i][j]);
        if (!(smax < 1e6)) return 0; /* pole / conjugate-point blowup (g_bad stays 0) */
        isym_sq(n, Sr, Sr2);
        int inside = 1;
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I pv = iadd(S0[i][j], imul(h_iv, isub(V_iv[i][j], Sr2[i][j])));
                imat_set_sym(P, i, j, pv);
                if (!isubset(pv, Sr[i][j])) inside = 0;
            }
        }
        if (inside) {
            for (i = 0; i < n; i++) for (j = 0; j < n; j++) Sr[i][j] = P[i][j];
            ok = 1;
            break;
        }
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++) {
                I u = ihull(Sr[i][j], P[i][j]);
                imat_set_sym(Sr, i, j, iadd(u, isym(0.5 * iwid(u) + 1e-5)));
            }
    }
    if (!ok || g_bad) return 0;

    T St_r[MAXN][MAXN];
    riccati_S_taylor(n, Vt_hull, Sr, RDEG, St_r);

    /* Optional certified midpoint-centered variational enclosure of Z(t) = S(t) - S_mid(t).
     * If ok_z == 1, BOTH mv and dir are certified enclosures of S(h), so disjointness
     * is a fatal contradiction (g_bad = 1; return 0). If ok_z == 0, no mv bound was
     * established and dir alone is used. */
    I Zr[MAXN][MAXN], Am[MAXN][MAXN], dA[MAXN][MAXN];
    for (i = 0; i < n; i++)
        for (j = i; j < n; j++) {
            I am_v = ipt(imid(Sr[i][j]));
            imat_set_sym(Am, i, j, am_v);
            imat_set_sym(dA, i, j, isub(Sr[i][j], am_v));
            imat_set_sym(Zr, i, j, iadd(D0[i][j], isym(0.5 * imag(D0[i][j]) + 1e-12)));
        }
    int ok_z = 0;
    for (it = 0; it < 12; it++) {
        I AZ[MAXN][MAXN], PZ[MAXN][MAXN];
        isym_mul(n, Sr, Zr, AZ);
        int inside = 1;
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I rhs = ineg(iadd(AZ[i][j], AZ[j][i]));
                I pz = iadd(D0[i][j], imul(h_iv, rhs));
                imat_set_sym(PZ, i, j, pz);
                if (!isubset(pz, Zr[i][j])) inside = 0;
            }
        }
        if (inside) {
            for (i = 0; i < n; i++) for (j = 0; j < n; j++) Zr[i][j] = PZ[i][j];
            ok_z = 1;
            break;
        }
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++) {
                I u = ihull(Zr[i][j], PZ[i][j]);
                imat_set_sym(Zr, i, j, iadd(u, isym(0.5 * iwid(u) + 1e-12)));
            }
    }

    I dAZ[MAXN][MAXN], SrZr[MAXN][MAXN], Fz[MAXN][MAXN], AmFz[MAXN][MAXN];
    if (ok_z) {
        isym_mul(n, dA, Zr, dAZ);
        isym_mul(n, Sr, Zr, SrZr);
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++)
                imat_set_sym(Fz, i, j, ineg(iadd(SrZr[i][j], SrZr[j][i])));
        isym_mul(n, Am, Fz, AmFz);
    }
    I h2_half = iscale(isq(hi), 0.5);
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I rem = imul(St_r[i][j].c[RDEG], hp);
            I dir = iadd(teval(&St_0[i][j], RDEG - 1, hi), rem);
            if (ok_z) {
                I Sm_h = iadd(teval(&St_m[i][j], RDEG - 1, hi), rem);
                I dfac = isub(ipt(1.0), imul(hi, iadd(Am[i][i], Am[j][j])));
                I zh = imul(dfac, D0[i][j]);
                for (k = 0; k < n; k++) {
                    if (k != i) zh = isub(zh, imul(hi, imul(Am[i][k], D0[k][j])));
                    if (k != j) zh = isub(zh, imul(hi, imul(D0[i][k], Am[k][j])));
                }
                zh = isub(zh, imul(h2_half, iadd(AmFz[i][j], AmFz[j][i])));
                zh = isub(zh, imul(hi, iadd(dAZ[i][j], dAZ[j][i])));
                I mv = iadd(Sm_h, zh);
                I inter;
                if (!iinter(mv, dir, &inter)) { g_bad = 1; return 0; }
                imat_set_sym(S1, i, j, inter);
            } else {
                imat_set_sym(S1, i, j, dir);
            }
        }
    }
    return !g_bad;
}

/* Certified Order-4 Taylor (degree-3 polynomial + O(h^4) remainder) + Midpoint-Centered
 * step of T' = I - T*V(r)*T on [ra, ra + h]. */
static int riccati_taylor_step_T(int n, double h,
                                 T Vt_pt[MAXN][MAXN], T Vt_hull[MAXN][MAXN],
                                 I T0[MAXN][MAXN], I T1[MAXN][MAXN]) {
    I hi = ipt(h), h_iv = iiv(0.0, h), h2_half = iscale(isq(hi), 0.5);
    I hp = ipt(1.0);
    int i, j, k, it;
    for (k = 0; k < RDEG; k++) hp = imul(hp, hi); /* h^4 */

    I Tm[MAXN][MAXN], D0[MAXN][MAXN];
    for (i = 0; i < n; i++)
        for (j = i; j < n; j++) {
            double m = imid(T0[i][j]);
            I tm_v = ipt(m);
            imat_set_sym(Tm, i, j, tm_v);
            imat_set_sym(D0, i, j, isub(T0[i][j], tm_v));
        }

    T Tt_m[MAXN][MAXN], Tt_0[MAXN][MAXN];
    riccati_T_taylor(n, Vt_pt, Tm, RDEG, Tt_m);
    riccati_T_taylor(n, Vt_pt, T0, RDEG, Tt_0);

    I V_iv[MAXN][MAXN], Tr[MAXN][MAXN], VT[MAXN][MAXN], TVT[MAXN][MAXN], P[MAXN][MAXN];
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            imat_set_sym(V_iv, i, j, Vt_hull[i][j].c[0]);
            I ph = teval(&Tt_0[i][j], RDEG - 1, h_iv);
            imat_set_sym(Tr, i, j, iadd(ph, isym(1.0 * iwid(ph) + 1e-5)));
        }
    }
    int ok = 0;
    for (it = 0; it < 20; it++) {
        double tmax = 0.0;
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++)
                if (imag(Tr[i][j]) > tmax) tmax = imag(Tr[i][j]);
        if (!(tmax < 1e6)) return 0; /* blowup guard (g_bad stays 0) */
        isym_mul(n, V_iv, Tr, VT);
        isym_mul(n, Tr, VT, TVT);
        int inside = 1;
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I id = (i == j) ? ipt(1.0) : ipt(0.0);
                I pv = iadd(T0[i][j], imul(h_iv, isub(id, TVT[i][j])));
                imat_set_sym(P, i, j, pv);
                if (!isubset(pv, Tr[i][j])) inside = 0;
            }
        }
        if (inside) {
            for (i = 0; i < n; i++) for (j = 0; j < n; j++) Tr[i][j] = P[i][j];
            ok = 1;
            break;
        }
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++) {
                I u = ihull(Tr[i][j], P[i][j]);
                imat_set_sym(Tr, i, j, iadd(u, isym(0.5 * iwid(u) + 1e-5)));
            }
    }
    if (!ok || g_bad) return 0;

    T Tt_r[MAXN][MAXN];
    riccati_T_taylor(n, Vt_hull, Tr, RDEG, Tt_r);

    I A_iv[MAXN][MAXN], Am[MAXN][MAXN], dA[MAXN][MAXN], Zr[MAXN][MAXN];
    isym_mul(n, Tr, V_iv, A_iv);
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            Am[i][j] = ipt(imid(A_iv[i][j]));
            dA[i][j] = isub(A_iv[i][j], Am[i][j]);
        }
    for (i = 0; i < n; i++)
        for (j = i; j < n; j++)
            imat_set_sym(Zr, i, j, iadd(D0[i][j], isym(0.5 * imag(D0[i][j]) + 1e-12)));
    int ok_z = 0;
    for (it = 0; it < 12; it++) {
        I AZ[MAXN][MAXN], PZ[MAXN][MAXN];
        isym_mul(n, A_iv, Zr, AZ);
        int inside = 1;
        for (i = 0; i < n; i++) {
            for (j = i; j < n; j++) {
                I rhs = ineg(iadd(AZ[i][j], AZ[j][i]));
                I pz = iadd(D0[i][j], imul(h_iv, rhs));
                imat_set_sym(PZ, i, j, pz);
                if (!isubset(pz, Zr[i][j])) inside = 0;
            }
        }
        if (inside) {
            for (i = 0; i < n; i++) for (j = 0; j < n; j++) Zr[i][j] = PZ[i][j];
            ok_z = 1;
            break;
        }
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++) {
                I u = ihull(Zr[i][j], PZ[i][j]);
                imat_set_sym(Zr, i, j, iadd(u, isym(0.5 * iwid(u) + 1e-12)));
            }
    }
    I dAZ[MAXN][MAXN], AZr[MAXN][MAXN], Fz[MAXN][MAXN], AmFz[MAXN][MAXN];
    if (ok_z) {
        isym_mul(n, dA, Zr, dAZ);
        isym_mul(n, A_iv, Zr, AZr);
        for (i = 0; i < n; i++)
            for (j = i; j < n; j++)
                imat_set_sym(Fz, i, j, ineg(iadd(AZr[i][j], AZr[j][i])));
        isym_mul(n, Am, Fz, AmFz);
    }

    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I rem = imul(Tt_r[i][j].c[RDEG], hp);
            I dir = iadd(teval(&Tt_0[i][j], RDEG - 1, hi), rem);
            if (ok_z) {
                I Tm_h = iadd(teval(&Tt_m[i][j], RDEG - 1, hi), rem);
                I dfac = isub(ipt(1.0), imul(hi, iadd(Am[i][i], Am[j][j])));
                I zh = imul(dfac, D0[i][j]);
                for (k = 0; k < n; k++) {
                    if (k != i) zh = isub(zh, imul(hi, imul(Am[i][k], D0[k][j])));
                    if (k != j) zh = isub(zh, imul(hi, imul(D0[i][k], Am[j][k])));
                }
                zh = isub(zh, imul(h2_half, iadd(AmFz[i][j], AmFz[j][i])));
                zh = isub(zh, imul(hi, iadd(dAZ[i][j], dAZ[j][i])));
                I mv = iadd(Tm_h, zh);
                I inter;
                if (!iinter(mv, dir, &inter)) { g_bad = 1; return 0; }
                imat_set_sym(T1, i, j, inter);
            } else {
                imat_set_sym(T1, i, j, dir);
            }
        }
    }
    return !g_bad;
}

typedef struct {
    int expected_crossings; /* 0 or 1 */
    double r1_switch;       /* switch S -> T at step >= r1_switch (unused if 0) */
    double r2_switch;       /* switch T -> S at step >= r2_switch (unused if <= 0) */
    int substeps;           /* >= 1: dyadic substeps per profile step (order-4 O((h/sub)^4)) */
} RiccatiPlan;

typedef struct {
    int ok;
    CertStatus status;
    double min_piv_T1;
    double min_piv_T2;
    double min_piv_Send;
    double max_wid_Send;
} RiccatiResult;

static CertStatus certify_riccati_block(const ProfCert *pc, const BlockOps *blk, I delta,
                                        const RiccatiPlan *plan, RiccatiResult *res) {
    I S[MAXN][MAXN], Tmat[MAXN][MAXN], Next[MAXN][MAXN];
    int n = blk->n, s, i, j;
    int mode = 0; /* 0 = S, 1 = T */
    int switched_in = 0, switched_out = 0;
    int n_sub = (plan->substeps >= 1) ? plan->substeps : 1;
    double inf_m = 0.0;
    memset(res, 0, sizeof(*res));

    /* 1. Verify V(r) - delta*I > 0 on [RINF, inf) */
    CertStatus st_inf = certify_inf_potential_pos(pc, delta, &inf_m);
    if (st_inf != CERT_OK) { res->status = st_inf; return st_inf; }

    /* 2. Origin Volterra start directly at R0 = 0.25 */
    if (!certify_riccati_volterra_at(pc, blk, delta, PROF_R0, S)) {
        res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_VOLTERRA;
        return res->status;
    }

    /* 3. March across all certified profile steps [R0, RINF] using order-4 Taylor
     *    (degree-3 polynomial + O(h^4) interval remainder), honoring plan->substeps. */
    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep *st = &pc->steps[s];
        I ypt[4], yh[4];
        if (s == 0) {
            for (i = 0; i < 4; i++) ypt[i] = pc->y_r0[i];
        } else {
            const ProfStep *pr = &pc->steps[s - 1];
            ypt[0] = pr->w_end; ypt[1] = pr->wp_end; ypt[2] = pr->h_end; ypt[3] = pr->hp_end;
        }
        yh[0] = st->w; yh[1] = st->wp; yh[2] = st->h; yh[3] = st->hp;

        /* Switch S -> T at r1 if crossing expected */
        if (plan->expected_crossings == 1 && !switched_in && st->r_lo >= plan->r1_switch) {
            int n_neg = 0, n_pos = 0;
            if (!imat_inv(n, S, Tmat, 1)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INV;
                return res->status;
            }
            if (!isym_ldlt_inertia(n, Tmat, &n_neg, &n_pos, &res->min_piv_T1)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INERTIA;
                return res->status;
            }
            if (!(n_neg == 1 && n_pos == n - 1)) {
                res->status = CERT_ERR_RIC_SWITCH_INERTIA;
                return res->status;
            }
            mode = 1;
            switched_in = 1;
        }

        if (n_sub == 1) {
            I riv = iiv(st->r_lo, st->r_hi);
            set_round_near();
            double hstep = st->r_hi - st->r_lo;
            set_round_up();

            T yt_pt[4], yt_h[4], Vt_pt[MAXN][MAXN], Vt_h[MAXN][MAXN];
            prof_taylor_coeffs(ipt(st->r_lo), ypt, pc->lam, RDEG, yt_pt);
            prof_taylor_coeffs(riv, yh, pc->lam, RDEG, yt_h);
            eval_V_taylor(blk, ipt(st->r_lo), yt_pt, pc->lam, delta, RDEG, Vt_pt);
            eval_V_taylor(blk, riv, yt_h, pc->lam, delta, RDEG, Vt_h);

            if (mode == 0) {
                if (!riccati_taylor_step_S(n, hstep, Vt_pt, Vt_h, S, Next)) {
                    res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_STEP_S;
                    return res->status;
                }
                for (i = 0; i < n; i++) for (j = 0; j < n; j++) S[i][j] = Next[i][j];
            } else {
                if (!riccati_taylor_step_T(n, hstep, Vt_pt, Vt_h, Tmat, Next)) {
                    res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_STEP_T;
                    return res->status;
                }
                for (i = 0; i < n; i++) for (j = 0; j < n; j++) Tmat[i][j] = Next[i][j];
            }
        } else {
            I y_cur[4], y_nxt[4], y_sh[4];
            int sb;
            for (i = 0; i < 4; i++) y_cur[i] = ypt[i];
            set_round_near();
            double hsub_nom = (st->r_hi - st->r_lo) / (double)n_sub;
            set_round_up();
            for (sb = 0; sb < n_sub; sb++) {
                set_round_near();
                double ra = st->r_lo + hsub_nom * (double)sb;
                double rb = (sb == n_sub - 1) ? st->r_hi : (st->r_lo + hsub_nom * (double)(sb + 1));
                double hsub = rb - ra;
                set_round_up();
                if (!prof_step_taylor(ra, hsub, pc->lam, y_cur, 0, NULL, y_nxt, NULL, y_sh)) {
                    res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_PROFILE;
                    return res->status;
                }
                /* Intersect substep hull with certified step hull yh (both valid; disjoint is fatal) */
                for (i = 0; i < 4; i++) {
                    I inter;
                    if (!iinter(y_sh[i], yh[i], &inter)) {
                        g_bad = 1;
                        res->status = CERT_ERR_ARITH_BAD;
                        return res->status;
                    }
                    y_sh[i] = inter;
                }
                I riv = iiv(ra, rb);
                T yt_pt[4], yt_h[4], Vt_pt[MAXN][MAXN], Vt_h[MAXN][MAXN];
                prof_taylor_coeffs(ipt(ra), y_cur, pc->lam, RDEG, yt_pt);
                prof_taylor_coeffs(riv, y_sh, pc->lam, RDEG, yt_h);
                eval_V_taylor(blk, ipt(ra), yt_pt, pc->lam, delta, RDEG, Vt_pt);
                eval_V_taylor(blk, riv, yt_h, pc->lam, delta, RDEG, Vt_h);

                if (mode == 0) {
                    if (!riccati_taylor_step_S(n, hsub, Vt_pt, Vt_h, S, Next)) {
                        res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_STEP_S;
                        return res->status;
                    }
                    for (i = 0; i < n; i++) for (j = 0; j < n; j++) S[i][j] = Next[i][j];
                } else {
                    if (!riccati_taylor_step_T(n, hsub, Vt_pt, Vt_h, Tmat, Next)) {
                        res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_STEP_T;
                        return res->status;
                    }
                    for (i = 0; i < n; i++) for (j = 0; j < n; j++) Tmat[i][j] = Next[i][j];
                }
                for (i = 0; i < 4; i++) y_cur[i] = y_nxt[i];
            }
        }

        /* Optional T -> S switch if r2_switch > 0 */
        if (plan->expected_crossings == 1 && plan->r2_switch > 0.0 &&
            switched_in && !switched_out && st->r_hi >= plan->r2_switch) {
            int n_neg = 0, n_pos = 0;
            if (!isym_ldlt_inertia(n, Tmat, &n_neg, &n_pos, &res->min_piv_T2)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INERTIA;
                return res->status;
            }
            if (!(n_neg == 0 && n_pos == n)) {
                res->status = CERT_ERR_RIC_SWITCH_INERTIA;
                return res->status;
            }
            if (!imat_inv(n, Tmat, S, 1)) {
                res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_SWITCH_INV;
                return res->status;
            }
            mode = 0;
            switched_out = 1;
        }
    }

    if (plan->expected_crossings == 1 && !switched_in) {
        res->status = CERT_ERR_RIC_SWITCH_INERTIA;
        return res->status;
    }

    /* 4. Certify positive definiteness at RINF */
    if (mode == 0) {
        if (!isym_posdef(n, S, &res->min_piv_Send)) {
            res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_END_INERTIA;
            return res->status;
        }
        double mw = 0.0;
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                if (iwid(S[i][j]) > mw) mw = iwid(S[i][j]);
        res->max_wid_Send = mw;
    } else {
        if (!isym_posdef(n, Tmat, &res->min_piv_Send)) {
            res->status = g_bad ? CERT_ERR_ARITH_BAD : CERT_ERR_RIC_END_INERTIA;
            return res->status;
        }
        res->min_piv_T2 = res->min_piv_Send;
        double mw = 0.0;
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                if (iwid(Tmat[i][j]) > mw) mw = iwid(Tmat[i][j]);
        res->max_wid_Send = mw;
    }
    if (g_bad) {
        res->status = CERT_ERR_ARITH_BAD;
        return res->status;
    }
    res->ok = 1;
    res->status = CERT_OK;
    return CERT_OK;
}

/* ==================== 6. Certified Negative Rayleigh Quotient for K=0 EVEN ==================== */
/* Uses C^1_c((0, infinity)) trial vector u(r) = b((r - 0.25) / 8.0) * c supported on [0.25, 8.25],
 * with b(s) = s^2 (1 - s)^8 (so b(0)=b'(0)=0 and b(1)=...=b^(7)(1)=0; zero derivative jump at
 * either endpoint, hence u in C^1_c((0, infinity)) subset H^2 cap H_0^1((0, infinity))).
 * Each profile step is subdivided into 4 exact dyadic quadrature subintervals to keep
 * interval wrapping of the degree-10 polynomial tight. */
static CertStatus certify_K0_negative_rayleigh(const ProfCert *pc, const BlockOps *blk_k0e_univ,
                                               I *rq_over_mW2_out) {
    const double ra_sup = 0.25, rb_sup = 8.25;
    I c[3] = { ipt(1.0), ipt(-1.5), ipt(0.75) };
    I cnorm2 = iadd(iadd(isq(c[0]), isq(c[1])), isq(c[2]));
    I num = ipt(0.0), den = ipt(0.0);
    I invL = ipt(0.125); /* 1 / 8.0 exact dyadic */
    int s, q, i, j;

    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep *st = &pc->steps[s];
        if (st->r_hi <= ra_sup || st->r_lo >= rb_sup) continue;
        set_round_near();
        double dh = 0.25 * (st->r_hi - st->r_lo);
        set_round_up();
        for (q = 0; q < 4; q++) {
            set_round_near();
            double qa = st->r_lo + dh * (double)q;
            double qb = (q == 3) ? st->r_hi : (st->r_lo + dh * (double)(q + 1));
            set_round_up();
            I riv = iiv(qa, qb);
            I dr = isub(ipt(qb), ipt(qa));
            I siv = imul(isub(riv, ipt(ra_sup)), invL);
            I oms = isub(ipt(1.0), siv);
            I oms2 = isq(oms);
            I oms4 = isq(oms2);
            I oms7 = imul(oms4, imul(oms2, oms));
            I oms8 = isq(oms4);
            I s2 = isq(siv);
            /* b(s) = s^2 (1 - s)^8,  b'(r) = (2/L) * s (1 - s)^7 (1 - 5 s) */
            I b  = imul(s2, oms8);
            I bp = iscale(imul(invL, imul(siv, imul(oms7, isub(ipt(1.0), iscale(siv, 5.0))))), 2.0);
            I b2 = isq(b), bp2 = isq(bp);

            I kin = imul(cnorm2, bp2);
            I Vm[MAXN][MAXN];
            eval_V_minus_delta(blk_k0e_univ, riv, st->w, st->wp, st->h, st->hp, pc->lam, ipt(0.0), Vm);
            I cVc = ipt(0.0);
            for (i = 0; i < 3; i++)
                for (j = 0; j < 3; j++)
                    cVc = iadd(cVc, imul(c[i], imul(Vm[i][j], c[j])));
            I pot = imul(cVc, b2);

            num = iadd(num, imul(dr, iadd(kin, pot)));
            den = iadd(den, imul(dr, imul(cnorm2, b2)));
        }
    }
    if (g_bad) return CERT_ERR_ARITH_BAD;
    if (!ipos(den)) return CERT_ERR_RAYLEIGH;
    I rq = iscale(idiv(num, den), 4.0);
    if (rq_over_mW2_out) *rq_over_mW2_out = rq;
    if (g_bad) return CERT_ERR_ARITH_BAD;
    return ineg_s(rq) ? CERT_OK : CERT_ERR_RAYLEIGH;
}

#endif /* SPH_SPECTRAL_H */
