/* sph_blocks.h
 *
 * Exact closed-form real-symmetric angular-parity blocks (K, even/odd) for the
 * SU(2)-Higgs Klinkhamer-Manton sphaleron Hessian, constructed strictly from
 * exact integer rationals and outward-rounded software isqrt.
 *
 * Also applies the exact closed-form orthogonal L-eigenbasis transform Q_{K,+-}
 * for the 5 ODE blocks (K=0 even/odd, K=1 even/odd, K=2 even) so that
 * C_K(1) = A0 + A1 + A2 = diag(L_i (L_i + 1)) is exactly diagonal.
 */
#ifndef SPH_BLOCKS_H
#define SPH_BLOCKS_H

#include "sph_interval.h"

typedef struct {
    int K;
    int is_even; /* 1 = L=K mod 2, 0 = L=K+1 mod 2 */
    int n;       /* block dimension <= 7 */
    int L[MAXN]; /* exact L eigenvalues of C_K(1) when rotated into L-eigenbasis */
    I A0[MAXN][MAXN];
    I A1[MAXN][MAXN];
    I A2[MAXN][MAXN];
    I Pa[MAXN][MAXN];
    I Ph[MAXN][MAXN];
    I Pr[MAXN][MAXN];
    I SzTz[MAXN][MAXN];
    I Sp[MAXN][MAXN];
    I Chp[MAXN][MAXN];
    I Cpe[MAXN][MAXN];
} BlockOps;

static void imat_zero(int n, I M[MAXN][MAXN]) {
    int i, j;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            M[i][j] = ipt(0.0);
}

static void iset_sym(I M[MAXN][MAXN], int i, int j, I v) {
    imat_set_sym(M, i, j, v);
}

static void imat_conj(int n, I Q[MAXN][MAXN], I M[MAXN][MAXN]) {
    /* M <- Q^T * M * Q, symmetrized (exact for symmetric M) */
    I tmp[MAXN][MAXN], res[MAXN][MAXN];
    int i, j, k;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(M[i][k], Q[k][j]));
            tmp[i][j] = s;
        }
    }
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(Q[k][i], tmp[k][j]));
            imat_set_sym(res, i, j, s);
        }
    }
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            M[i][j] = res[i][j];
}

/* Build exact universal parity-adapted real-symmetric matrices for any K >= 0.
 * If use_L_basis=1 (supported for the 5 ODE blocks K=0,1 even/odd and K=2 even),
 * rotates into the exact closed-form L-eigenbasis and self-verifies Q^T Q = I
 * and Q^T (A0+A1+A2) Q = diag(L*(L+1))! */
static int build_block_ops(int K, int is_even, int use_L_basis, BlockOps *b) {
    int n = is_even ? (K == 0 ? 3 : (K == 1 ? 6 : 7))
                    : (K == 0 ? 2 : (K == 1 ? 5 : 6));
    I s2 = isqrt_int(2);
    I k1 = isqrt_int(K * (K + 1));
    I k2 = (K >= 2) ? isqrt_int((K - 1) * (K + 2)) : ipt(0.0);
    I cK = ipt((double)(K * (K + 1)));
    I half = ipt(0.5);

    b->K = K;
    b->is_even = is_even;
    b->n = n;
    imat_zero(n, b->A0); imat_zero(n, b->A1); imat_zero(n, b->A2);
    imat_zero(n, b->Pa); imat_zero(n, b->Ph); imat_zero(n, b->Pr);
    imat_zero(n, b->SzTz); imat_zero(n, b->Sp);
    imat_zero(n, b->Chp); imat_zero(n, b->Cpe);

    if (is_even) {
        /* Diagonal A0 */
        b->A0[0][0] = iadd(cK, ipt(2.0));
        b->A0[1][1] = iadd(cK, ipt(1.0));
        b->A0[2][2] = iadd(cK, half);
        if (K >= 1) {
            b->A0[3][3] = cK;
            b->A0[4][4] = iadd(cK, ipt(1.0));
            b->A0[5][5] = isub(cK, half);
            iset_sym(b->A0, 0, 3, iscale(k1, -2.0));
            iset_sym(b->A0, 1, 4, ineg(imul(s2, k1)));
            iset_sym(b->A0, 2, 5, k1);
        }
        if (K >= 2) {
            b->A0[6][6] = isub(cK, ipt(3.0));
            iset_sym(b->A0, 4, 6, ineg(imul(s2, k2)));
        }
        /* A1 */
        iset_sym(b->A1, 0, 1, iscale(s2, 2.0));
        b->A1[2][2] = ipt(-1.0);
        if (K >= 1) {
            iset_sym(b->A1, 0, 4, iscale(k1, -2.0));
            iset_sym(b->A1, 1, 3, ineg(imul(s2, k1)));
            iset_sym(b->A1, 2, 5, ineg(k1));
            iset_sym(b->A1, 3, 4, ipt(2.0));
        }
        if (K >= 2) {
            iset_sym(b->A1, 3, 6, ineg(imul(s2, k2)));
        }
        /* A2 */
        b->A2[0][0] = ipt(2.0); b->A2[1][1] = ipt(1.0); b->A2[2][2] = half;
        if (K >= 1) { b->A2[3][3] = ipt(2.0); b->A2[4][4] = ipt(1.0); b->A2[5][5] = half; }
        if (K >= 2) { b->A2[6][6] = ipt(1.0); }
        /* W operators */
        b->Pa[0][0] = ipt(1.0); b->Pa[1][1] = ipt(1.0); b->Ph[2][2] = ipt(1.0);
        b->SzTz[1][1] = ipt(-1.0);
        iset_sym(b->Sp, 0, 1, s2);
        iset_sym(b->Chp, 0, 2, ipt(-1.0));
        iset_sym(b->Cpe, 1, 2, s2);
        if (K >= 1) {
            b->Pa[3][3] = ipt(1.0); b->Pa[4][4] = ipt(1.0); b->Ph[5][5] = ipt(1.0);
            iset_sym(b->Sp, 3, 4, ipt(1.0));
            iset_sym(b->Chp, 4, 5, ipt(-1.0));
            iset_sym(b->Cpe, 3, 5, ipt(1.0));
        }
        if (K >= 2) {
            b->Pa[6][6] = ipt(1.0);
            b->SzTz[6][6] = ipt(1.0);
        }
    } else {
        /* ODD block */
        b->A0[0][0] = iadd(cK, ipt(1.0));
        b->A0[1][1] = iadd(cK, half);
        if (K >= 1) {
            b->A0[2][2] = cK;
            b->A0[3][3] = iadd(cK, ipt(1.0));
            b->A0[4][4] = isub(cK, half);
            iset_sym(b->A0, 0, 3, imul(s2, k1));
            iset_sym(b->A0, 1, 4, ineg(k1));
        }
        if (K >= 2) {
            b->A0[5][5] = isub(cK, ipt(3.0));
            iset_sym(b->A0, 3, 5, ineg(imul(s2, k2)));
        }
        /* A1 */
        b->A1[1][1] = ipt(1.0);
        if (K >= 1) {
            iset_sym(b->A1, 0, 2, ineg(imul(s2, k1)));
            iset_sym(b->A1, 1, 4, ineg(k1));
            iset_sym(b->A1, 2, 3, ipt(2.0));
        }
        if (K >= 2) {
            iset_sym(b->A1, 2, 5, ineg(imul(s2, k2)));
        }
        /* A2 */
        b->A2[0][0] = ipt(1.0); b->A2[1][1] = half;
        if (K >= 1) { b->A2[2][2] = ipt(2.0); b->A2[3][3] = ipt(1.0); b->A2[4][4] = half; }
        if (K >= 2) { b->A2[5][5] = ipt(1.0); }
        /* W operators */
        b->Pa[0][0] = ipt(1.0); b->Ph[1][1] = ipt(1.0); b->Pr[1][1] = ipt(1.0);
        b->SzTz[0][0] = ipt(-1.0);
        iset_sym(b->Cpe, 0, 1, ineg(s2));
        if (K >= 1) {
            b->Pa[2][2] = ipt(1.0); b->Pa[3][3] = ipt(1.0); b->Ph[4][4] = ipt(1.0);
            iset_sym(b->Sp, 2, 3, ipt(1.0));
            iset_sym(b->Chp, 3, 4, ipt(1.0));
            iset_sym(b->Cpe, 2, 4, ipt(-1.0));
        }
        if (K >= 2) {
            b->Pa[5][5] = ipt(1.0);
            b->SzTz[5][5] = ipt(1.0);
        }
    }

    if (!use_L_basis) return !g_bad;

    /* Exact closed-form orthogonal L-eigenbasis Q for the 5 ODE blocks */
    I Q[MAXN][MAXN];
    imat_zero(n, Q);
    I s3 = isqrt_int(3), s5 = isqrt_int(5), s6 = isqrt_int(6);
    I s15 = isqrt_int(15), s42 = isqrt_int(42), s45 = isqrt_int(45), s70 = isqrt_int(70);

    if (K == 0 && is_even) {
        b->L[0] = 0; b->L[1] = 0; b->L[2] = 2;
        Q[2][0] = ipt(1.0);
        Q[0][1] = ineg(iinv(s3)); Q[1][1] = idiv(s2, s3);
        Q[0][2] = idiv(s2, s3);   Q[1][2] = iinv(s3);
    } else if (K == 0 && !is_even) {
        b->L[0] = 1; b->L[1] = 1;
        Q[0][0] = ipt(1.0); Q[1][1] = ipt(1.0);
    } else if (K == 1 && is_even) {
        b->L[0] = 1; b->L[1] = 1; b->L[2] = 1; b->L[3] = 1; b->L[4] = 1; b->L[5] = 3;
        Q[2][0] = ipt(1.0);
        Q[5][1] = ipt(1.0);
        Q[3][2] = iinv(s2); Q[4][2] = ineg(iinv(s2));
        Q[1][3] = idiv(ipt(2.0), s6); Q[3][3] = iinv(s6); Q[4][3] = iinv(s6);
        Q[0][4] = idiv(ipt(-3.0), s15); Q[1][4] = idiv(s2, s15); Q[3][4] = ineg(idiv(s2, s15)); Q[4][4] = ineg(idiv(s2, s15));
        Q[0][5] = idiv(s2, s5); Q[1][5] = iinv(s5); Q[3][5] = ineg(iinv(s5)); Q[4][5] = ineg(iinv(s5));
    } else if (K == 1 && !is_even) {
        b->L[0] = 0; b->L[1] = 0; b->L[2] = 2; b->L[3] = 2; b->L[4] = 2;
        Q[0][0] = iinv(s3); Q[2][0] = iinv(s3); Q[3][0] = ineg(iinv(s3));
        Q[1][1] = iinv(s3); Q[4][1] = idiv(s2, s3);
        Q[0][2] = iinv(s2); Q[2][2] = ineg(iinv(s2));
        Q[0][3] = iinv(s6); Q[2][3] = iinv(s6); Q[3][3] = idiv(ipt(2.0), s6);
        Q[1][4] = idiv(s2, s3); Q[4][4] = ineg(iinv(s3));
    } else if (K == 2 && is_even) {
        b->L[0] = 0; b->L[1] = 2; b->L[2] = 2; b->L[3] = 2; b->L[4] = 2; b->L[5] = 2; b->L[6] = 4;
        Q[0][0] = idiv(s6, s45); Q[1][0] = idiv(s3, s45); Q[3][0] = idiv(ipt(3.0), s45); Q[4][0] = idiv(ipt(3.0), s45); Q[6][0] = idiv(iscale(s2, 3.0), s45);
        Q[2][1] = ipt(1.0);
        Q[5][2] = ipt(1.0);
        Q[3][3] = iinv(s2); Q[4][3] = ineg(iinv(s2));
        Q[0][4] = iinv(s3); Q[1][4] = ineg(idiv(s2, s3));
        Q[0][5] = idiv(iscale(s2, 2.0), s42); Q[1][5] = idiv(ipt(2.0), s42); Q[3][5] = idiv(s3, s42); Q[4][5] = idiv(s3, s42); Q[6][5] = ineg(idiv(iscale(s6, 2.0), s42));
        Q[0][6] = idiv(iscale(s6, 2.0), s70); Q[1][6] = idiv(iscale(s3, 2.0), s70); Q[3][6] = idiv(ipt(-4.0), s70); Q[4][6] = idiv(ipt(-4.0), s70); Q[6][6] = idiv(s2, s70);
    } else {
        return 0;
    }

    /* Consistency/tightness self-check of runtime interval enclosures for Q^T Q = I
     * (exact algebraic orthogonality and diagonalization are proved over Z in
     * lean/Sphaleron/Algebra.lean and verified symbolically in derive_blocks.py). */
    int i, j, k;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(Q[k][i], Q[k][j]));
            I target = (i == j) ? ipt(1.0) : ipt(0.0);
            if (!isubset(target, s) || iwid(s) > 1e-12) return 0;
        }
    }

    /* Rotate all 10 matrices */
    imat_conj(n, Q, b->A0); imat_conj(n, Q, b->A1); imat_conj(n, Q, b->A2);
    imat_conj(n, Q, b->Pa); imat_conj(n, Q, b->Ph); imat_conj(n, Q, b->Pr);
    imat_conj(n, Q, b->SzTz); imat_conj(n, Q, b->Sp);
    imat_conj(n, Q, b->Chp); imat_conj(n, Q, b->Cpe);

    /* Consistency/tightness self-check that interval C_K(1) encloses diag(L_i*(L_i+1)) */
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I c1 = iadd(iadd(b->A0[i][j], b->A1[i][j]), b->A2[i][j]);
            I target = (i == j) ? ipt((double)(b->L[i] * (b->L[i] + 1))) : ipt(0.0);
            if (!isubset(target, c1) || iwid(c1) > 1e-11) return 0;
        }
    }
    return !g_bad;
}

/* Evaluate r^2 * V_K(r) = C_K(w) + r^2 * W_K(r) for a given block at (r, w, wp, h, hp, lam). */
static void eval_r2V_block(const BlockOps *b, I r, I w, I wp, I h, I hp, I lam, I out[MAXN][MAXN]) {
    int n = b->n, i, j;
    I r2 = isq(r), w2 = isq(w), h2 = isq(h);
    I c_Pa   = imul(r2, iscale(h2, 0.25));
    I c_Ph   = imul(r2, iadd(imul(lam, isub(h2, ipt(1.0))), iscale(h2, 0.25)));
    I c_Pr   = imul(r2, imul(isub(iscale(lam, 2.0), ipt(0.25)), h2));
    I c_SzTz = iscale(isub(w2, ipt(1.0)), -2.0);
    I c_Sp   = iscale(imul(r, wp), -2.0);
    I c_Chp  = imul(r2, hp);
    I c_Cpe  = iscale(imul(r, imul(h, iadd(ipt(1.0), w))), 0.5);

    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I s = b->A0[i][j];
            s = iadd(s, imul(w, b->A1[i][j]));
            s = iadd(s, imul(w2, b->A2[i][j]));
            s = iadd(s, imul(c_Pa, b->Pa[i][j]));
            s = iadd(s, imul(c_Ph, b->Ph[i][j]));
            s = iadd(s, imul(c_Pr, b->Pr[i][j]));
            s = iadd(s, imul(c_SzTz, b->SzTz[i][j]));
            s = iadd(s, imul(c_Sp, b->Sp[i][j]));
            s = iadd(s, imul(c_Chp, b->Chp[i][j]));
            s = iadd(s, imul(c_Cpe, b->Cpe[i][j]));
            imat_set_sym(out, i, j, s);
        }
    }
}

/* Evaluate r^2 * W_block(r) ONLY (without C_K(w)), used for c1 check. */
static void eval_r2W_block(const BlockOps *b, I r, I w, I wp, I h, I hp, I lam, I out[MAXN][MAXN]) {
    int n = b->n, i, j;
    I r2 = isq(r), w2 = isq(w), h2 = isq(h);
    I c_Pa   = imul(r2, iscale(h2, 0.25));
    I c_Ph   = imul(r2, iadd(imul(lam, isub(h2, ipt(1.0))), iscale(h2, 0.25)));
    I c_Pr   = imul(r2, imul(isub(iscale(lam, 2.0), ipt(0.25)), h2));
    I c_SzTz = iscale(isub(w2, ipt(1.0)), -2.0);
    I c_Sp   = iscale(imul(r, wp), -2.0);
    I c_Chp  = imul(r2, hp);
    I c_Cpe  = iscale(imul(r, imul(h, iadd(ipt(1.0), w))), 0.5);

    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I s = imul(c_Pa, b->Pa[i][j]);
            s = iadd(s, imul(c_Ph, b->Ph[i][j]));
            s = iadd(s, imul(c_Pr, b->Pr[i][j]));
            s = iadd(s, imul(c_SzTz, b->SzTz[i][j]));
            s = iadd(s, imul(c_Sp, b->Sp[i][j]));
            s = iadd(s, imul(c_Chp, b->Chp[i][j]));
            s = iadd(s, imul(c_Cpe, b->Cpe[i][j]));
            imat_set_sym(out, i, j, s);
        }
    }
}

/* Evaluate V_K(r) - delta * I (for Riccati ODE S' = (V - delta I) - S^2). */
static void eval_V_minus_delta(const BlockOps *b, I r, I w, I wp, I h, I hp, I lam, I delta, I out[MAXN][MAXN]) {
    int n = b->n, i, j;
    I invr2 = iinv(isq(r));
    eval_r2V_block(b, r, w, wp, h, hp, lam, out);
    for (i = 0; i < n; i++) {
        for (j = i; j < n; j++) {
            I v = imul(out[i][j], invr2);
            if (i == j) v = isub(v, delta);
            imat_set_sym(out, i, j, v);
        }
    }
}

#endif /* SPH_BLOCKS_H */
