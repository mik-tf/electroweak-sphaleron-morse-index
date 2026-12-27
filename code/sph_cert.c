/* sph_cert.c
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * computer-assisted proof certifier for the Morse index = 1 of the electroweak
 * Klinkhamer-Manton sphaleron across m_H / m_W in [1.4, 1.7] in SU(2)-Higgs theory.
 *
 * Modes:
 *   ./sph_cert --points                 High-precision benchmarks at 1.4, 1.558, 1.7
 *   ./sph_cert --slabs M s0 s1          Continuous zero-gap slab cover [s0, s1) of M slabs
 *                                       with per-slab %a box archival & endpoint continuation
 *   ./sph_cert --sabotage               8 negative-control sabotage tests (reason-specific)
 *   ./sph_cert --all M                  Run points + all M slabs + sabotage
 *
 * Compile (strict C99, zero pedantic diagnostics):
 *   gcc -std=c99 -pedantic-errors -Wall -Wextra -Werror -O2 -fno-fast-math \
 *       -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin \
 *       -o sph_cert sph_cert.c
 */
#include <errno.h>
#include <limits.h>
#include "sph_interval.h"
#include "sph_blocks.h"
#include "sph_profile.h"
#include "sph_spectral.h"

typedef struct {
    BlockOps k0e, k0o, k1e, k1o, k2e; /* L-eigenbasis ODE blocks */
    BlockOps k0e_univ;                /* universal basis for K=0 even Rayleigh check */
    BlockOps k2o, k3e, k3o, k4e, k4o; /* pointwise blocks + K=2 odd for c1 */
    BlockOps k2e_univ;                /* K=2 even universal basis for c1 7x7 W block */
} AllBlocks;

static int parse_int64_strict(const char *s, int64_t min_v, int64_t max_v, int64_t *out) {
    char *end = NULL;
    long long v;
    if (!s || *s == '\0') return 0;
    if (*s == ' ' || *s == '\t' || *s == '+') return 0;
    errno = 0;
    v = strtoll(s, &end, 10);
    if (errno != 0 || end == s || *end != '\0') return 0;
    if ((int64_t)v < min_v || (int64_t)v > max_v) return 0;
    *out = (int64_t)v;
    return 1;
}

static int init_all_blocks(AllBlocks *ab) {
    if (!build_block_ops(0, 1, 1, &ab->k0e)) return 0;
    if (!build_block_ops(0, 0, 1, &ab->k0o)) return 0;
    if (!build_block_ops(1, 1, 1, &ab->k1e)) return 0;
    if (!build_block_ops(1, 0, 1, &ab->k1o)) return 0;
    if (!build_block_ops(2, 1, 1, &ab->k2e)) return 0;
    if (!build_block_ops(0, 1, 0, &ab->k0e_univ)) return 0;
    if (!build_block_ops(2, 1, 0, &ab->k2e_univ)) return 0;
    if (!build_block_ops(2, 0, 0, &ab->k2o)) return 0;
    if (!build_block_ops(3, 1, 0, &ab->k3e)) return 0;
    if (!build_block_ops(3, 0, 0, &ab->k3o)) return 0;
    if (!build_block_ops(4, 1, 0, &ab->k4e)) return 0;
    if (!build_block_ops(4, 0, 0, &ab->k4o)) return 0;
    return !g_bad;
}

typedef struct {
    double c1_piv_4452;
    double c1_piv_419;
    double pt_min_piv;
    double ric_min_piv;
    I k0_rayleigh_mW2;
    RiccatiResult r_k0e, r_k0o, r_k1e, r_k1o, r_k2e;
} SlabSpecResult;

/* Certify ALL spectral claims on a certified ProfCert slab:
 *   1. Tail constant c1 < 419/100 = 4.19 AND c1 < 4452/1000 = 4.452
 *      (proves all K >= 5 strictly positive with certified uniform margin > 0.262).
 *   2. Pointwise positivity of K=2(6), K=3(7,6), K=4(7,6).
 *   3. Riccati counts at delta = 0.5 m_W^2 = 0.125:
 *        K=0 even (3): 1 crossing
 *        K=0 odd  (2): 0 crossings
 *        K=1 even (6): 1 crossing
 *        K=1 odd  (5): 1 crossing
 *        K=2 even (7): 0 crossings
 *   4. C^1_c((0, infinity)) negative Rayleigh quotient on K=0 even (3-block). */
static CertStatus certify_all_spectral(const ProfCert *pc, const AllBlocks *ab, SlabSpecResult *out) {
    I delta = ipt(0.125); /* 0.5 m_W^2 (exact dyadic) */
    double pv = 0.0, pt_min = 1e300;
    CertStatus st;
    memset(out, 0, sizeof(*out));

    /* 1a. Uniform sharp rational gate c1 < 419/100 = 4.19 */
    st = certify_c1_bound(pc, &ab->k2e_univ, &ab->k2o, irat(419, 100), &out->c1_piv_419);
    if (st != CERT_OK) return st;

    /* 1b. Lean K* = 4 tail gate c1 < 4452/1000 = 4.452 */
    st = certify_c1_bound(pc, &ab->k2e_univ, &ab->k2o, irat(4452, 1000), &out->c1_piv_4452);
    if (st != CERT_OK) return st;

    /* 2. Pointwise blocks K=2(6), K=3(7,6), K=4(7,6) */
    const BlockOps *pts[5] = { &ab->k2o, &ab->k3e, &ab->k3o, &ab->k4e, &ab->k4o };
    for (int b = 0; b < 5; b++) {
        st = certify_pointwise_block(pc, pts[b], &pv);
        if (st != CERT_OK) return st;
        if (pv < pt_min) pt_min = pv;
    }
    out->pt_min_piv = pt_min;

    /* 3. Five ODE blocks via Riccati + Sylvester inertia */
    RiccatiPlan p_k0e = { 1, 1.75,   0.0, 1 };
    RiccatiPlan p_k0o = { 0, 0.0,    0.0, 1 };
    RiccatiPlan p_k1e = { 1, 3.375,  0.0, 1 };
    RiccatiPlan p_k1o = { 1, 3.0625, 0.0, 1 };
    RiccatiPlan p_k2e = { 0, 0.0,    0.0, 1 };

    st = certify_riccati_block(pc, &ab->k0e, delta, &p_k0e, &out->r_k0e);
    if (st != CERT_OK) return st;
    st = certify_riccati_block(pc, &ab->k0o, delta, &p_k0o, &out->r_k0o);
    if (st != CERT_OK) return st;
    st = certify_riccati_block(pc, &ab->k1e, delta, &p_k1e, &out->r_k1e);
    if (st != CERT_OK) return st;
    st = certify_riccati_block(pc, &ab->k1o, delta, &p_k1o, &out->r_k1o);
    if (st != CERT_OK) return st;
    st = certify_riccati_block(pc, &ab->k2e, delta, &p_k2e, &out->r_k2e);
    if (st != CERT_OK) return st;

    double rm = out->r_k0e.min_piv_Send;
    rm = dmin(rm, dmin(out->r_k0e.min_piv_T1, out->r_k0e.min_piv_T2));
    rm = dmin(rm, out->r_k0o.min_piv_Send);
    rm = dmin(rm, dmin(out->r_k1e.min_piv_Send, dmin(out->r_k1e.min_piv_T1, out->r_k1e.min_piv_T2)));
    rm = dmin(rm, dmin(out->r_k1o.min_piv_Send, dmin(out->r_k1o.min_piv_T1, out->r_k1o.min_piv_T2)));
    rm = dmin(rm, out->r_k2e.min_piv_Send);
    out->ric_min_piv = rm;

    /* 4. Explicit C^1_c((0, infinity)) negative Rayleigh quotient on K=0 even */
    st = certify_K0_negative_rayleigh(pc, &ab->k0e_univ, &out->k0_rayleigh_mW2);
    if (st != CERT_OK) return st;

    return g_bad ? CERT_ERR_ARITH_BAD : CERT_OK;
}

/* Certify a tight two-sided exact dyadic bracket [mu_lo, mu_hi] (in units of m_W^2)
 * on the unique unstable eigenvalue of K=0 even using Riccati disconjugacy (0 crossings
 * at mu_lo) and Riccati 1-crossing (1 crossing at mu_hi) with active substepping (substeps=2). */
static CertStatus certify_unstable_bracket(const ProfCert *pc, const AllBlocks *ab,
                                           double mu_lo_mW2, double mu_hi_mW2,
                                           double r1_hi, double r2_hi) {
    RiccatiPlan p_lo = { 0, 0.0, 0.0, 2 };
    RiccatiPlan p_hi = { 1, r1_hi, r2_hi, 2 };
    RiccatiResult rlo, rhi;
    CertStatus st;
    st = certify_riccati_block(pc, &ab->k0e, iscale(ipt(mu_lo_mW2), 0.25), &p_lo, &rlo);
    if (st != CERT_OK) return st;
    st = certify_riccati_block(pc, &ab->k0e, iscale(ipt(mu_hi_mW2), 0.25), &p_hi, &rhi);
    if (st != CERT_OK) return st;
    return CERT_OK;
}

/* Measure tight certified dyadic upper bound on c1 by binary search in [4.0, 1073/256] */
static double measure_c1_ub(const ProfCert *pc, const AllBlocks *ab) {
    double lo = 4.0;
    double hi = 1073.0 / 256.0; /* exact dyadic 4.19140625 */
    for (int it = 0; it < 14; it++) {
        double mid = to_dyadic32(0.5 * (lo + hi));
        double pv = 0.0;
        g_bad = 0;
        if (certify_c1_bound(pc, &ab->k2e_univ, &ab->k2o, ipt(mid), &pv) == CERT_OK) hi = mid;
        else lo = mid;
    }
    g_bad = 0;
    return hi;
}

/* Compute certified enclosure of the sphaleron energy E / (4*pi*v) on [0, inf). */
static I certify_energy(const ProfCert *pc) {
    I E = ipt(0.0);
    int s;
    for (s = 0; s < 16; s++) {
        set_round_near();
        double ra = PROF_R0 * (double)s / 16.0;
        double rb = PROF_R0 * (double)(s + 1) / 16.0;
        set_round_up();
        I riv = iiv(ra, rb), dr = isub(ipt(rb), ipt(ra));
        I r2 = isq(riv);
        I w, wp, h, hp;
        eval_origin_prof_iv(pc, riv, &w, &wp, &h, &hp);
        I ut = ipt(0.0), rp = ipt(1.0);
        for (int k = 1; k <= SERIES_N; k++) { ut = iadd(ut, imul(pc->u_c[k], rp)); rp = imul(rp, r2); }
        double r_2N = 1.0; for (int k = 0; k < 2 * SERIES_N; k++) r_2N = r_2N * rb;
        ut = iadd(ut, isym(pc->tail_u_coeff * r_2N));
        I onemw2_over_r = imul(iadd(ipt(1.0), w), imul(riv, ut));
        I t1 = isq(wp);
        I t2 = iscale(isq(onemw2_over_r), 0.5);
        I t3 = iscale(imul(r2, isq(hp)), 0.5);
        I t4 = iscale(imul(isq(h), isq(iadd(ipt(1.0), w))), 0.25);
        I t5 = iscale(imul(pc->lam, imul(r2, isq(isub(isq(h), ipt(1.0))))), 0.25);
        E = iadd(E, imul(dr, iadd(iadd(t1, t2), iadd(t3, iadd(t4, t5)))));
    }
    for (s = 0; s < pc->n_steps; s++) {
        const ProfStep *st = &pc->steps[s];
        I riv = iiv(st->r_lo, st->r_hi), dr = isub(ipt(st->r_hi), ipt(st->r_lo));
        I r2 = isq(riv);
        I t1 = isq(st->wp);
        I t2 = iscale(idiv(isq(isub(ipt(1.0), isq(st->w))), r2), 0.5);
        I t3 = iscale(imul(r2, isq(st->hp)), 0.5);
        I t4 = iscale(imul(isq(st->h), isq(iadd(ipt(1.0), st->w))), 0.25);
        I t5 = iscale(imul(pc->lam, imul(r2, isq(isub(isq(st->h), ipt(1.0))))), 0.25);
        E = iadd(E, imul(dr, iadd(iadd(t1, t2), iadd(t3, iadd(t4, t5)))));
    }
    double P = pc->P_inf, Pp = pc->Pp_inf, MQ = pc->MQ_inf, q = pc->q_inf;
    double mu_lo = ilo(pc->muH), mu_hi = ihi(pc->muH), lhi = ihi(pc->lam);
    double inv_R = ihi(iinv(ipt(PROF_RINF)));
    double inv_mu = ihi(iinv(ipt(mu_lo)));
    double et = Pp * Pp
              + 2.0 * P * P * (1.0 + P) * (1.0 + P) * inv_R * inv_R
              + 0.25 * inv_mu * (MQ * inv_R + mu_hi * MQ) * (MQ * inv_R + mu_hi * MQ)
              + 0.25 * (1.0 + q) * (1.0 + q) * P * P
              + 0.125 * inv_mu * lhi * (2.0 + q) * (2.0 + q) * MQ * MQ;
    E = iadd(E, iiv(0.0, et));
    return E;
}

static int box_subset_8d(const ProfCert *inner, const ProfCert *outer) {
    I Xi[8], Xo[8];
    int i;
    Xi[0] = inner->a; Xo[0] = outer->a;
    Xi[1] = inner->b; Xo[1] = outer->b;
    for (i = 0; i < 4; i++) {
        Xi[2 + i] = inner->y_m1[i];
        Xo[2 + i] = outer->y_m1[i];
    }
    Xi[6] = inner->p0; Xo[6] = outer->p0;
    Xi[7] = inner->Q0; Xo[7] = outer->Q0;
    for (i = 0; i < 8; i++) {
        if (!isubset(Xi[i], Xo[i])) return 0;
    }
    return !g_bad;
}

static void print_box_8d_hex(const char *prefix, const ProfCert *pc) {
    printf("%sX0=", prefix); print_iv_hex(pc->a);
    printf(" X1="); print_iv_hex(pc->b);
    printf(" X2="); print_iv_hex(pc->y_m1[0]);
    printf(" X3="); print_iv_hex(pc->y_m1[1]);
    printf(" X4="); print_iv_hex(pc->y_m1[2]);
    printf(" X5="); print_iv_hex(pc->y_m1[3]);
    printf(" X6="); print_iv_hex(pc->p0);
    printf(" X7="); print_iv_hex(pc->Q0);
}

static int run_points(const AllBlocks *ab) {
    printf("=== BENCHMARK POINT CERTIFICATIONS (EXACT %%a + OUTWARD RATIONALS + 8D SLAB ATTACHMENT) ===\n");
    int64_t pts[3][2] = { {14, 10}, {1558, 1000}, {17, 10} };
    /* Covering slabs in the M=300 uniform partition [4200 + 3s, 4200 + 3(s+1)] / 3000:
     *   14/10     = 4200/3000 in slab 0   ([4200/3000, 4203/3000])
     *   1558/1000 = 4674/3000 in slab 158 ([4674/3000, 4677/3000])
     *   17/10     = 5100/3000 in slab 299 ([5097/3000, 5100/3000]) */
    int64_t cov_slab[3] = { 0, 158, 299 };
    const int64_t M_ref = 300;
    /* Exact dyadic certified two-sided unstable eigenvalue brackets (in m_W^2): */
    double mu_lo[3] = { -2.5625,   -2.671875, -2.765625 };
    double mu_hi[3] = { -2.53125,  -2.640625, -2.71875  };
    double seed[8] = {
        0.3269348078, 0.5038677414,
        -0.68543370, -0.17001382, 0.97257877, 0.02382991,
        0.00221224, 0.00020465
    };
    for (int t = 0; t < 3; t++) {
        I rho = irat(pts[t][0], pts[t][1]);
        int64_t sc = cov_slab[t];
        I slab_lo = irat(14 * M_ref + 3 * sc, 10 * M_ref);
        I slab_hi = irat(14 * M_ref + 3 * (sc + 1), 10 * M_ref);
        I slab_rho = ihull(slab_lo, slab_hi);
        /* Exact integer proof that real rational pts[t][0]/pts[t][1] lies in covering slab sc/M_ref */
        if (!((14 * M_ref + 3 * sc) * pts[t][1] <= pts[t][0] * (10 * M_ref) &&
              pts[t][0] * (10 * M_ref) <= (14 * M_ref + 3 * (sc + 1)) * pts[t][1])) {
            printf("FAIL benchmark rho %lld/%lld not in covering slab %lld/%lld\n",
                   (long long)pts[t][0], (long long)pts[t][1], (long long)sc, (long long)M_ref);
            return 1;
        }
        ProfCert pc, pc_slab;
        SlabSpecResult sr;
        double seed_slab[8];
        for (int i = 0; i < 8; i++) seed_slab[i] = seed[i];
        g_bad = 0;
        if (!certify_profile_slab(slab_rho, seed_slab, &pc_slab)) {
            printf("FAIL covering slab %lld/%lld for %lld/%lld\n",
                   (long long)sc, (long long)M_ref, (long long)pts[t][0], (long long)pts[t][1]);
            return 1;
        }
        g_bad = 0;
        if (!certify_profile_slab(rho, seed, &pc)) {
            printf("FAIL profile at %lld/%lld\n", (long long)pts[t][0], (long long)pts[t][1]);
            return 1;
        }
        if (!box_subset_8d(&pc, &pc_slab)) {
            printf("FAIL 8D point-box containment in covering slab %lld/%lld at %lld/%lld\n",
                   (long long)sc, (long long)M_ref, (long long)pts[t][0], (long long)pts[t][1]);
            return 1;
        }
        CertStatus st = certify_all_spectral(&pc, ab, &sr);
        if (st != CERT_OK) {
            printf("FAIL spectral at %lld/%lld (status=%s g_bad=%d)\n",
                   (long long)pts[t][0], (long long)pts[t][1], cert_status_name(st), g_bad);
            return 1;
        }
        double c1_ub = measure_c1_ub(&pc, ab);
        I E = certify_energy(&pc);
        CertStatus st_br = certify_unstable_bracket(&pc, ab, mu_lo[t], mu_hi[t], 4.0, 0.0);
        if (st_br != CERT_OK) {
            printf("FAIL unstable bracket at %lld/%lld (status=%s)\n",
                   (long long)pts[t][0], (long long)pts[t][1], cert_status_name(st_br));
            return 1;
        }
        printf("rho=%lld/%lld: PASS\n", (long long)pts[t][0], (long long)pts[t][1]);
        printf("  a_hex="); print_iv_hex(pc.a);
        printf(" a_out="); print_iv_outward(pc.a, 9);
        printf("\n");
        printf("  b_hex="); print_iv_hex(pc.b);
        printf(" b_out="); print_iv_outward(pc.b, 9);
        printf("\n");
        print_box_8d_hex("  pt_", &pc);
        printf("\n");
        printf("  cov_slab=%lld/%lld branch_attach=PASS (8/8 coords subset) ",
               (long long)sc, (long long)M_ref);
        print_box_8d_hex("slab_", &pc_slab);
        printf("\n");
        printf("  E_hex="); print_iv_hex(E);
        printf(" E_out="); print_iv_outward(E, 5);
        printf("\n");
        printf("  c1_ub_hex=%a c1_ub_out<=", c1_ub); print_dec_rat(cert_ub_rat(c1_ub, 100000), 5);
        printf(" c1_piv4452_hex=%a c1_piv4452_out>=", sr.c1_piv_4452); print_dec_rat(cert_lb_rat(sr.c1_piv_4452, 10000), 4);
        printf(" pt_min_hex=%a pt_min_out>=", sr.pt_min_piv); print_dec_rat(cert_lb_rat(sr.pt_min_piv, 10000), 4);
        printf(" ric_min_hex=%a ric_min_out>=", sr.ric_min_piv); print_dec_rat(cert_lb_rat(sr.ric_min_piv, 10000), 4);
        printf("\n");
        printf("  RQ_hex="); print_iv_hex(sr.k0_rayleigh_mW2);
        printf(" RQ_out="); print_iv_outward(sr.k0_rayleigh_mW2, 4);
        printf(" mu0_dyadic=[%a, %a] (exact [%.6f, %.6f] mW^2, status=%s)\n",
               mu_lo[t], mu_hi[t], mu_lo[t], mu_hi[t], cert_status_name(st_br));
    }
    return 0;
}

static int run_slabs(const AllBlocks *ab, int64_t M, int64_t s0, int64_t s1) {
    if (M <= 0 || s0 < 0 || s1 <= s0 || s1 > M) {
        printf("FATAL: Invalid slab range M=%lld s0=%lld s1=%lld (require 0 <= s0 < s1 <= M)\n",
               (long long)M, (long long)s0, (long long)s1);
        return 1;
    }
    printf("=== CONTINUOUS ZERO-GAP SLAB COVER: M=%lld, slabs [%lld, %lld) ===\n",
           (long long)M, (long long)s0, (long long)s1);
    double seed[8] = {
        0.3269348078, 0.5038677414,
        -0.68543370, -0.17001382, 0.97257877, 0.02382991,
        0.00221224, 0.00020465
    };
    if (s0 > 0) {
        set_round_near();
        double frac = (double)s0 / (double)M;
        set_round_up();
        double s_end[8] = {
            0.35038095, 0.55493500,
            -0.70, -0.16, 0.98, 0.015,
            0.00210, 0.000027
        };
        for (int i = 0; i < 8; i++) {
            set_round_near();
            double v = seed[i] + frac * (s_end[i] - seed[i]);
            set_round_up();
            seed[i] = to_dyadic32(v);
        }
    }

    double max_kraw = 0.0, min_c1_piv_4452 = 1e300, min_c1_piv_419 = 1e300;
    double min_pt_piv = 1e300, min_ric_piv = 1e300;
    double worst_rq_hi = -1e300, max_c1_ub = 0.0;
    int64_t count = 0, cont_ok = 0;
    ProfCert prev_pc;
    int have_prev = 0;

    for (int64_t s = s0; s < s1; s++) {
        I rlo = irat(14 * M + 3 * s, 10 * M);
        I rhi = irat(14 * M + 3 * (s + 1), 10 * M);
        I rho = ihull(rlo, rhi);
        ProfCert pc;
        SlabSpecResult sr;
        g_bad = 0;
        if (!certify_profile_slab(rho, seed, &pc)) {
            printf("SLAB %lld/%lld FAILED profile (g_bad=%d)\n", (long long)s, (long long)M, g_bad);
            return 1;
        }
        CertStatus st = certify_all_spectral(&pc, ab, &sr);
        if (st != CERT_OK) {
            printf("SLAB %lld/%lld FAILED spectral (status=%s g_bad=%d)\n",
                   (long long)s, (long long)M, cert_status_name(st), g_bad);
            return 1;
        }
        /* Uniform certified unstable lower bound mu0 >= -2.80 mW^2 on EVERY slab */
        RiccatiPlan p_lo = { 0, 0.0, 0.0, 1 };
        RiccatiResult rlo_res;
        st = certify_riccati_block(&pc, &ab->k0e, iscale(irat(-280, 100), 0.25), &p_lo, &rlo_res);
        if (st != CERT_OK) {
            printf("SLAB %lld/%lld FAILED mu0 >= -2.80 mW^2 lower bound (status=%s)!\n",
                   (long long)s, (long long)M, cert_status_name(st));
            return 1;
        }
        /* Common-endpoint branch continuation across adjacent slabs (s-1) -> s */
        int cont = 0;
        if (have_prev) {
            I X_pt[8];
            g_bad = 0;
            if (!certify_endpoint_continuation(rlo, &prev_pc, &pc, X_pt)) {
                printf("SLAB %lld/%lld FAILED common-endpoint branch continuation at %lld/%lld!\n",
                       (long long)s, (long long)M, (long long)(14 * M + 3 * s), (long long)(10 * M));
                return 1;
            }
            cont = 1;
            cont_ok++;
        }
        /* Tight certified c1 upper bound on EVERY single slab */
        double c1_ub = measure_c1_ub(&pc, ab);

        if (pc.krawczyk_norm > max_kraw) max_kraw = pc.krawczyk_norm;
        if (c1_ub > max_c1_ub) max_c1_ub = c1_ub;
        if (sr.c1_piv_4452 < min_c1_piv_4452) min_c1_piv_4452 = sr.c1_piv_4452;
        if (sr.c1_piv_419 < min_c1_piv_419) min_c1_piv_419 = sr.c1_piv_419;
        if (sr.pt_min_piv < min_pt_piv) min_pt_piv = sr.pt_min_piv;
        if (sr.ric_min_piv < min_ric_piv) min_ric_piv = sr.ric_min_piv;
        if (ihi(sr.k0_rayleigh_mW2) > worst_rq_hi) worst_rq_hi = ihi(sr.k0_rayleigh_mW2);

        /* Raw per-slab exact %a certificate line (all 300 slabs archived!) */
        printf("SLAB %lld/%lld rho_rat=[%lld/%lld,%lld/%lld] rho_hex=",
               (long long)s, (long long)M,
               (long long)(14 * M + 3 * s), (long long)(10 * M),
               (long long)(14 * M + 3 * (s + 1)), (long long)(10 * M));
        print_iv_hex(rho);
        printf(" X0="); print_iv_hex(pc.a);
        printf(" X1="); print_iv_hex(pc.b);
        printf(" X2="); print_iv_hex(pc.y_m1[0]);
        printf(" X3="); print_iv_hex(pc.y_m1[1]);
        printf(" X4="); print_iv_hex(pc.y_m1[2]);
        printf(" X5="); print_iv_hex(pc.y_m1[3]);
        printf(" X6="); print_iv_hex(pc.p0);
        printf(" X7="); print_iv_hex(pc.Q0);
        printf(" kraw=%a c1_ub=%a c1p4452=%a pt=%a ric=%a RQ=",
               pc.krawczyk_norm, c1_ub, sr.c1_piv_4452, sr.pt_min_piv, sr.ric_min_piv);
        print_iv_hex(sr.k0_rayleigh_mW2);
        printf(" cont=%d\n", cont);

        /* Direct benchmark-to-continued-branch attachment for M=300 at slabs 0, 158, 299 */
        if (M == 300 && (s == 0 || s == 158 || s == 299)) {
            int64_t bnum = (s == 0) ? 14 : (s == 158 ? 1558 : 17);
            int64_t bden = (s == 158) ? 1000 : 10;
            double bmu_lo = (s == 0) ? -2.5625   : (s == 158 ? -2.671875 : -2.765625);
            double bmu_hi = (s == 0) ? -2.53125  : (s == 158 ? -2.640625 : -2.71875);
            I brho = irat(bnum, bden);
            double bseed[8];
            bseed[0] = to_dyadic32(imid(pc.a));
            bseed[1] = to_dyadic32(imid(pc.b));
            for (int i = 0; i < 4; i++) bseed[2 + i] = to_dyadic32(imid(pc.y_m1[i]));
            bseed[6] = to_dyadic32(imid(pc.p0));
            bseed[7] = to_dyadic32(imid(pc.Q0));
            ProfCert pc_b;
            g_bad = 0;
            int exact_in_slab = ((14 * M + 3 * s) * bden <= bnum * (10 * M) &&
                                 bnum * (10 * M) <= (14 * M + 3 * (s + 1)) * bden);
            if (!exact_in_slab || !certify_profile_slab(brho, bseed, &pc_b) || !box_subset_8d(&pc_b, &pc)) {
                printf("SLAB %lld/%lld FAILED direct continued-branch benchmark attachment for %lld/%lld!\n",
                       (long long)s, (long long)M, (long long)bnum, (long long)bden);
                return 1;
            }
            CertStatus stb = certify_unstable_bracket(&pc_b, ab, bmu_lo, bmu_hi, 4.0, 0.0);
            if (stb != CERT_OK) {
                printf("SLAB %lld/%lld FAILED attached benchmark mu0 bracket at %lld/%lld (status=%s)!\n",
                       (long long)s, (long long)M, (long long)bnum, (long long)bden, cert_status_name(stb));
                return 1;
            }
            printf("BENCH_ATTACH slab=%lld/%lld rho=%lld/%lld 8d_subset=PASS mu0_dyadic=[%a, %a]\n",
                   (long long)s, (long long)M, (long long)bnum, (long long)bden, bmu_lo, bmu_hi);
        }

        prev_pc = pc;
        have_prev = 1;
        count++;
    }
    if (count != (s1 - s0) || count <= 0) {
        printf("FATAL: Slab count mismatch (%lld != %lld)\n", (long long)count, (long long)(s1 - s0));
        return 1;
    }
    printf("SLABS [%lld, %lld) of %lld ALL %lld PASSED (continuations=%lld/%lld)!\n",
           (long long)s0, (long long)s1, (long long)M, (long long)count,
           (long long)cont_ok, (long long)(count - 1));
    printf("  SUMMARY_HEX: max_kraw=%a max_c1_ub=%a min_c1_piv419=%a min_c1_piv4452=%a min_pt_piv=%a min_ric_piv=%a worst_RQ_hi=%a\n",
           max_kraw, max_c1_ub, min_c1_piv_419, min_c1_piv_4452, min_pt_piv, min_ric_piv, worst_rq_hi);
    printf("  SUMMARY_OUT: max_kraw<="); print_dec_rat(cert_ub_rat(max_kraw, 10000), 4);
    printf(" max_c1_ub<="); print_dec_rat(cert_ub_rat(max_c1_ub, 100000), 5);
    printf(" min_c1_piv419>="); print_dec_rat(cert_lb_rat(min_c1_piv_419, 10000), 4);
    printf(" min_c1_piv4452>="); print_dec_rat(cert_lb_rat(min_c1_piv_4452, 10000), 4);
    printf(" min_pt_piv>="); print_dec_rat(cert_lb_rat(min_pt_piv, 10000), 4);
    printf(" min_ric_piv>="); print_dec_rat(cert_lb_rat(min_ric_piv, 10000), 4);
    printf(" worst_RQ<="); print_dec_rat(cert_ub_rat(worst_rq_hi, 10000), 4);
    printf(" mW^2\n");
    return 0;
}

static int run_sabotage(const AllBlocks *ab) {
    printf("=== NEGATIVE-CONTROL SABOTAGE TESTS (ALL 8 MUST REJECT WITH REASON & g_bad=0) ===\n");
    double seed[8] = {
        0.33956953, 0.53086991,
        -0.695, -0.165, 0.978, 0.019,
        0.002154, 0.0000648
    };
    ProfCert pc;
    I rho = irat(1558, 1000);
    g_bad = 0;
    if (!certify_profile_slab(rho, seed, &pc)) {
        printf("SABOTAGE SETUP FAILED!\n");
        return 1;
    }
    int fails_caught = 0;
    double pv = 0.0;
    RiccatiPlan p0 = { 0, 0.0, 0.0, 1 };
    RiccatiResult rr;
    CertStatus st;

    /* S1: Impossible c1 threshold 405/100 = 4.05 (true c1 ~ 4.099) MUST fail CERT_ERR_C1_LDL */
    g_bad = 0;
    st = certify_c1_bound(&pc, &ab->k2e_univ, &ab->k2o, irat(405, 100), &pv);
    int ok1 = (st == CERT_ERR_C1_LDL && g_bad == 0);
    printf("  [S1] c1 < 4.05 (false): status=%s g_bad=%d expected=CERT_ERR_C1_LDL ok=%d\n",
           cert_status_name(st), g_bad, ok1);
    if (ok1) fails_caught++;

    /* S2: Pointwise positivity on K=2 EVEN 7-block (dips negative) MUST fail CERT_ERR_PT_LDL */
    g_bad = 0;
    st = certify_pointwise_block(&pc, &ab->k2e_univ, &pv);
    int ok2 = (st == CERT_ERR_PT_LDL && g_bad == 0);
    printf("  [S2] pointwise K=2 even (false): status=%s g_bad=%d expected=CERT_ERR_PT_LDL ok=%d\n",
           cert_status_name(st), g_bad, ok2);
    if (ok2) fails_caught++;

    /* S3: K=0 even 0-crossing claim at delta = +0.5 mW^2 (true count = 1) MUST hit S-step pole */
    g_bad = 0;
    st = certify_riccati_block(&pc, &ab->k0e, ipt(0.125), &p0, &rr);
    int ok3 = (st == CERT_ERR_RIC_STEP_S && g_bad == 0);
    printf("  [S3] K=0 even 0-crossings at +0.5 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_RIC_STEP_S ok=%d\n",
           cert_status_name(st), g_bad, ok3);
    if (ok3) fails_caught++;

    /* S4: K=0 even 0-crossing lower bound at delta = -2.40 mW^2 (above mu0=-2.6615) MUST hit S-step pole */
    g_bad = 0;
    st = certify_riccati_block(&pc, &ab->k0e, iscale(irat(-240, 100), 0.25), &p0, &rr);
    int ok4 = (st == CERT_ERR_RIC_STEP_S && g_bad == 0);
    printf("  [S4] K=0 even lower bound >= -2.40 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_RIC_STEP_S ok=%d\n",
           cert_status_name(st), g_bad, ok4);
    if (ok4) fails_caught++;

    /* S5: K=0 even 1-crossing claim at delta = -3.00 mW^2 (below mu0=-2.6615) MUST fail inertia */
    g_bad = 0;
    RiccatiPlan p1_k0 = { 1, 1.75, 2.3125, 1 };
    st = certify_riccati_block(&pc, &ab->k0e, iscale(irat(-300, 100), 0.25), &p1_k0, &rr);
    int ok5 = (st == CERT_ERR_RIC_SWITCH_INERTIA && g_bad == 0);
    printf("  [S5] K=0 even 1-crossing at -3.00 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_RIC_SWITCH_INERTIA ok=%d\n",
           cert_status_name(st), g_bad, ok5);
    if (ok5) fails_caught++;

    /* S6: K=1 even 1-crossing claim at delta = -0.10 mW^2 (below zero mode 0) MUST fail inertia */
    g_bad = 0;
    RiccatiPlan p1_k1e = { 1, 3.875, 4.5625, 1 };
    st = certify_riccati_block(&pc, &ab->k1e, iscale(irat(-10, 100), 0.25), &p1_k1e, &rr);
    int ok6 = (st == CERT_ERR_RIC_SWITCH_INERTIA && g_bad == 0);
    printf("  [S6] K=1 even 1-crossing at -0.10 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_RIC_SWITCH_INERTIA ok=%d\n",
           cert_status_name(st), g_bad, ok6);
    if (ok6) fails_caught++;

    /* S7: K=1 odd 0-crossing claim at delta = +0.50 mW^2 (above zero mode 0) MUST hit S-step pole */
    g_bad = 0;
    st = certify_riccati_block(&pc, &ab->k1o, ipt(0.125), &p0, &rr);
    int ok7 = (st == CERT_ERR_RIC_STEP_S && g_bad == 0);
    printf("  [S7] K=1 odd 0-crossings at +0.50 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_RIC_STEP_S ok=%d\n",
           cert_status_name(st), g_bad, ok7);
    if (ok7) fails_caught++;

    /* S8: K=2 even 0-crossing claim at delta = +1.20 mW^2 (above essential spectrum 1.0) MUST fail tail */
    g_bad = 0;
    st = certify_riccati_block(&pc, &ab->k2e, iscale(irat(120, 100), 0.25), &p0, &rr);
    int ok8 = (st == CERT_ERR_TAIL_INF_POT && g_bad == 0);
    printf("  [S8] K=2 even 0-crossings at +1.20 mW^2 (false): status=%s g_bad=%d expected=CERT_ERR_TAIL_INF_POT ok=%d\n",
           cert_status_name(st), g_bad, ok8);
    if (ok8) fails_caught++;

    printf("SABOTAGE SUMMARY: %d / 8 rejected with exact expected reason and g_bad=0 (required: 8 / 8)\n", fails_caught);
    return (fails_caught == 8) ? 0 : 1;
}

int main(int argc, char **argv) {
    if (!verify_rounding_env()) {
        printf("FATAL: MXCSR rounding environment / gradual underflow check FAILED!\n");
        return 1;
    }
    AllBlocks ab;
    if (!init_all_blocks(&ab)) {
        printf("FATAL: Exact block algebra self-check FAILED!\n");
        return 1;
    }
    if (argc < 2 || strcmp(argv[1], "--points") == 0) {
        return run_points(&ab);
    }
    if (strcmp(argv[1], "--sabotage") == 0) {
        return run_sabotage(&ab);
    }
    if (strcmp(argv[1], "--slabs") == 0) {
        int64_t M = 0, s0 = 0, s1 = 0;
        if (argc != 5 ||
            !parse_int64_strict(argv[2], 1, 1000000, &M) ||
            !parse_int64_strict(argv[3], 0, M - 1, &s0) ||
            !parse_int64_strict(argv[4], s0 + 1, M, &s1)) {
            printf("FATAL: Invalid --slabs arguments. Usage: %s --slabs M s0 s1 (0 <= s0 < s1 <= M <= 1000000)\n", argv[0]);
            return 1;
        }
        return run_slabs(&ab, M, s0, s1);
    }
    if (strcmp(argv[1], "--all") == 0) {
        int64_t M = 300;
        if (argc == 3 && !parse_int64_strict(argv[2], 1, 1000000, &M)) {
            printf("FATAL: Invalid M for --all\n");
            return 1;
        }
        if (argc > 3) {
            printf("FATAL: Too many arguments for --all\n");
            return 1;
        }
        if (run_points(&ab) != 0) return 1;
        if (run_slabs(&ab, M, 0, M) != 0) return 1;
        if (run_sabotage(&ab) != 0) return 1;
        printf("=== ALL CERTIFICATIONS PASSED (g_bad=%d) ===\n", g_bad);
        return 0;
    }
    printf("Usage: %s [--points | --sabotage | --slabs M s0 s1 | --all M]\n", argv[0]);
    return 1;
}
