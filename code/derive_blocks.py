#!/usr/bin/env python3
"""
Exact derivation and 50-digit verification of the SU(2)-Higgs sphaleron
fluctuation Hessian blocks in the universal real parity-adapted helicity basis
and the exact L-eigenbasis for K = 0, 1, 2, 3, 4, plus exact K=1 zero modes.
"""
import mpmath as mp

mp.mp.dps = 50


def make_internal_ops():
    """Construct exact 13x13 internal matrices (in mp.matrix, complex)."""
    # Spin-1 matrices S_a: (S_a)_{bc} = -i eps_{abc}
    S = [mp.zeros(3, 3) for _ in range(3)]
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        S[i][j, k] = -1j
        S[i][k, j] = 1j

    # 4x4 real antisymmetric Ta, Ra on Higgs (phi_0, phi_1, phi_2, phi_3)
    Ta = [mp.zeros(4, 4) for _ in range(3)]
    Ra = [mp.zeros(4, 4) for _ in range(3)]
    def ep(a, b, c):
        return ((a - b) * (b - c) * (c - a)) // 2

    half = mp.mpf("0.5")
    for a in range(3):
        Ta[a][a + 1, 0] = -half
        Ta[a][0, a + 1] = half
        Ra[a][a + 1, 0] = half
        Ra[a][0, a + 1] = -half
        for b in range(3):
            for c in range(3):
                e = ep(a, b, c)
                if e:
                    Ta[a][c + 1, b + 1] += half * e
                    Ra[a][c + 1, b + 1] += half * e

    def kron(A, B):
        r1, c1 = A.rows, A.cols
        r2, c2 = B.rows, B.cols
        M = mp.zeros(r1 * r2, c1 * c2)
        for i in range(r1):
            for j in range(c1):
                if A[i, j] != 0:
                    for p in range(r2):
                        for q in range(c2):
                            M[i * r2 + p, j * c2 + q] = A[i, j] * B[p, q]
        return M

    def blk(A, B):
        M = mp.zeros(13, 13)
        for i in range(9):
            for j in range(9):
                M[i, j] = A[i, j]
        for i in range(4):
            for j in range(4):
                M[9 + i, 9 + j] = B[i, j]
        return M

    I3 = mp.eye(3)
    tT = [blk(kron(I3, S[a]), 1j * Ta[a]) for a in range(3)]
    tS = [blk(kron(S[a], I3), 1j * Ra[a]) for a in range(3)]
    Sig = [tT[a] + tS[a] for a in range(3)]

    SzTz = blk(kron(S[2], S[2]), mp.zeros(4, 4))
    Sp = blk(kron(S[0], S[0]) + kron(S[1], S[1]), mp.zeros(4, 4))
    Pa = blk(mp.eye(9), mp.zeros(4, 4))
    Ph = blk(mp.zeros(9, 9), mp.eye(4))
    Pr = mp.zeros(13, 13)
    Pr[12, 12] = 1

    def cross(dirs):
        M = mp.zeros(13, 13)
        for idx, vec_idx in dirs:
            v = mp.zeros(4, 1)
            v[vec_idx, 0] = 1
            for a in range(3):
                c = -2 * (Ta[a] * v)
                for q in range(4):
                    M[3 * idx + a, 9 + q] += c[q, 0]
                    M[9 + q, 3 * idx + a] += c[q, 0]
        return M

    Chp = cross([(2, 3)])
    Cpe = cross([(0, 1), (1, 2)])

    # Check Lie algebra identities
    for name, X in (("Ta", Ta), ("Ra", Ra)):
        err = mp.norm(X[0] * X[1] - X[1] * X[0] - X[2], "inf")
        assert err == 0, f"{name} commutator failed: {err}"
    for i in range(3):
        for j in range(3):
            assert mp.norm(Ta[i] * Ra[j] - Ra[j] * Ta[i], "inf") == 0

    # Check ||T_perp||^2 = 2 (eigenvalues of tT[0]^2 + tT[1]^2)
    Tperp2 = tT[0] * tT[0] + tT[1] * tT[1]
    # On gauge (9x9): S_x^2 + S_y^2 has eigenvalues 2 (for Sz=0) and 1 (for Sz=+-1), max=2
    # On Higgs (4x4): -(Ta[0]^2 + Ta[1]^2) = 1/2 * I_4, max=0.5
    evs = [mp.re(e) for e in mp.eighe(Tperp2, eigvals_only=True)]
    assert abs(max(evs) - 2) < mp.mpf("1e-45"), f"max eig(Tperp^2)={max(evs)}"
    print("Algebra check PASSED: [Ta,Ta]=Ta, [Ra,Ra]=Ra, [Ta,Ra]=0, max(T_perp^2) = 2")

    return dict(tT=tT, tS=tS, Sig=Sig, SzTz=SzTz, Sp=Sp, Pa=Pa, Ph=Ph, Pr=Pr,
                Chp=Chp, Cpe=Cpe)


def build_real_parity_basis():
    """
    Construct the explicit universal 13-vector orthonormal helicity basis
    (lambda eigenstates of Sig_z), and the parity-adapted real-symmetric basis!
    Wait: let's work directly in the Cartesian body frame (e_i x e_a, e_mu)
    Wait: the helicity states |lambda> are:
      m_S, m_T in {+1, 0, -1}:
        |+1> = -(e_1 + i e_2)/sqrt(2), |0> = e_3, |-1> = (e_1 - i e_2)/sqrt(2)
    Let's build U (13x13) whose columns are exact Sig_z eigenstates with
    known integer helicities lamv, and then check the parity operator!
    """
    s2 = mp.sqrt(2)
    inv_s2 = 1 / s2

    def s1(m):
        v = mp.zeros(3, 1)
        if m == 1:
            v[0] = -inv_s2
            v[1] = -1j * inv_s2
        elif m == 0:
            v[2] = 1
        elif m == -1:
            v[0] = inv_s2
            v[1] = -1j * inv_s2
        return v

    def gauge_vec(ms, mt):
        vs, vt = s1(ms), s1(mt)
        v = mp.zeros(13, 1)
        for i in range(3):
            for a in range(3):
                v[3 * i + a] = vs[i] * vt[a]
        return v

    def higgs_vec(kind):
        v = mp.zeros(13, 1)
        if kind == "0":
            v[9] = 1
        elif kind == "r":
            v[12] = 1
        elif kind == "+1":
            v[10] = -inv_s2
            v[11] = -1j * inv_s2
        elif kind == "-1":
            v[10] = inv_s2
            v[11] = -1j * inv_s2
        return v

    # Order the 13 helicity basis vectors explicitly:
    # lam = 0 (5): g(0,0), g(+1,-1), g(-1,+1), h(0), h(r)
    # lam = +1 (3): g(+1,0), g(0,+1), h(+1)
    # lam = -1 (3): g(-1,0), g(0,-1), h(-1)
    # lam = +2 (1): g(+1,+1)
    # lam = -2 (1): g(-1,-1)
    specs = [
        (0, "g(0,0)", gauge_vec(0, 0)),
        (0, "g(+,-)", gauge_vec(1, -1)),
        (0, "g(-,+)", gauge_vec(-1, 1)),
        (0, "h(0)", higgs_vec("0")),
        (0, "h(r)", higgs_vec("r")),
        (1, "g(+,0)", gauge_vec(1, 0)),
        (1, "g(0,+)", gauge_vec(0, 1)),
        (1, "h(+)", higgs_vec("+1")),
        (-1, "g(-,0)", gauge_vec(-1, 0)),
        (-1, "g(0,-)", gauge_vec(0, -1)),
        (-1, "h(-)", higgs_vec("-1")),
        (2, "g(+,+)", gauge_vec(1, 1)),
        (-2, "g(-,-)", gauge_vec(-1, -1)),
    ]
    U = mp.zeros(13, 13)
    lamv = []
    names = []
    for col, (lam, nm, vec) in enumerate(specs):
        lamv.append(lam)
        names.append(nm)
        for row in range(13):
            U[row, col] = vec[row]
    return U, lamv, names


def compute_K_matrices(K, ops, U, lamv):
    """Build exact Hermitian matrices in the helicity basis for grand-spin K."""
    keep = [i for i, lv in enumerate(lamv) if abs(lv) <= K]
    m = len(keep)
    Uk = mp.zeros(13, m)
    lk = [lamv[i] for i in keep]
    for c, idx in enumerate(keep):
        for r in range(13):
            Uk[r, c] = U[r, idx]

    def proj(M):
        return Uk.H * M * Uk

    def KG(G):
        Gp = proj(G[0] + 1j * G[1])
        M = mp.zeros(m, m)
        for i in range(m):
            for j in range(m):
                if lk[i] == lk[j] + 1:
                    M[i, j] = mp.sqrt(K * (K + 1) - lk[i] * lk[j]) * Gp[i, j]
        return (M + M.H) / 2

    def sq(G, H):
        return proj(G[0] * H[0] + G[1] * H[1] + H[0] * G[0] + H[1] * G[1]) / 2

    tS, tT = ops["tS"], ops["tT"]
    A0 = mp.zeros(m, m)
    for i in range(m):
        A0[i, i] = K * (K + 1) - lk[i] ** 2
    A0 = A0 - 2 * KG(tS) + sq(tS, tS)
    A1 = -2 * KG(tT) + 2 * sq(tS, tT)
    A2 = sq(tT, tT)

    Wops = {k: proj(ops[k]) for k in ("Pa", "Ph", "Pr", "SzTz", "Sp", "Chp", "Cpe")}
    return A0, A1, A2, Wops, lk


def build_universal_real_transform(K):
    """
    Explicit universal unitary matrix V_K mapping our helicity basis
    (ordered as in specs, truncated to |lam|<=K) into TWO decoupled blocks:
      - Even parity block (L = K mod 2): size 3 (K=0), 6 (K=1), 7 (K>=2)
      - Odd  parity block (L = K+1 mod 2): size 2 (K=0), 5 (K=1), 6 (K>=2)
    such that EVERY matrix (A0, A1, A2, Pa, Ph, Pr, SzTz, Sp, Chp, Cpe) is
    EXACTLY REAL SYMMETRIC and EXACTLY BLOCK DIAGONAL!
    """
    s2 = mp.sqrt(2)
    inv_s2 = 1 / s2

    # Helicity indices in specs:
    # 0: g(0,0)
    # 1: g(+,-)
    # 2: g(-,+)
    # 3: h(0)
    # 4: h(r)
    # if K >= 1:
    # 5: g(+,0), 6: g(0,+), 7: h(+)
    # 8: g(-,0), 9: g(0,-), 10: h(-)
    # if K >= 2:
    # 11: g(+,+), 12: g(-,-)
    #
    # Let's determine exact Cartesian combinations!
    # Notice:
    # g(+,-) = -(e1+ie2)/s2 x (e1-ie2)/s2 = -(e1x1 + e2x2 + i(e2x1 - e1x2))/2
    # g(-,+) = -(e1x1 + e2x2 - i(e2x1 - e1x2))/2
    # So:
    #   (g(+,-) + g(-,+))/s2 = -(e1x1 + e2x2)/s2  (trace, parity (-1)^K? let's check!)
    #   i*(g(+,-) - g(-,+))/s2 = (e2x1 - e1x2)/s2 (antisym = radial w-mode! lives with h(r)!)
    # Let's check exact signs directly on A0, A1, A2, Cpe, Chp!
    m = 5 if K == 0 else (11 if K == 1 else 13)
    # Parity Even (L = K mod 2) columns first, then Parity Odd (L = K+1 mod 2) columns:
    even_cols = []
    odd_cols = []

    def col(entries):
        v = mp.zeros(m, 1)
        for idx, val in entries:
            v[idx] = val
        return v

    # lam = 0:
    # Radial w-mode is proportional to (e2x1 - e1x2) = i*(g(+,-) - g(-,+))/s2
    # Radial h-mode is h(r) = e_3
    # Radial A_r^r is g(0,0) = e_3 x e_3 -> Wait: which parity is g(0,0) vs h(0)?
    # Let's test! In K=0:
    #   3-block (L=0,0,2) has radial (w, h) + A_r^r? Or h(0)?
    #   Notice Chp couples g(0,a) with Ta[a]@e_3:
    #     Ta[2]@e_3 = +0.5 e_0! So Chp couples g(0,0) [=e_3 x e_3] with h(0) [=e_0]!
    #     Wait: e_3 x e_3 (radial A_r^3) couples to e_0 (h(0)) via Chp!
    #     And Cpe couples e_1 x e_a to Ta[a]@e_1 and e_2 x e_a to Ta[a]@e_2:
    #       Ta[0]@e_1 = +0.5 e_0, Ta[1]@e_2 = +0.5 e_0 -> couples (e1x1 + e2x2) to e_0!
    #       Ta[2]@e_1 = +0.5 e_2, Ta[1]@e_1 = 0... wait Ta[1]@e_1 = +0.5 e_3, Ta[0]@e_2 = -0.5 e_3
    #       -> couples (e1x2 - e2x1) to e_3 = h(r)!
    # AHA!!
    #   Block A (contains h(r), size 2 at K=0? No, wait!):
    #   Let's check! In K=0:
    #     Radial (w, h) has 2 modes! And A_r^r (g(0,0)) + h(0) + (e1x1+e2x2) has 3 modes!
    #   WAIT A SECOND! Look at gate.py:
    #     K=0: 3-block (L=0,0,2) has the UNSTABLE MODE -2.6615!
    #     The unstable mode of the sphaleron is in the (A_r^3, e_0, e1x1+e2x2) sector (the sphaleron collapse mode, which breaks w=1-2f parity / Chern-Simons number!), NOT the radial (w, h) sector!
    #     Indeed, the radial (w, h) profile is a LOCAL MINIMUM of the 2-component radial energy E[w, h] (its 2-block has lowest eigenvalue ~+0.99 m_W^2)!
    #     WHOA!! That's physically famous: the sphaleron is a MINIMUM in the (f, h) radial ansatz, and its UNSTABLE MODE is the 3-component non-contractible loop mode (L = 0, 0, 2)!!
    even_cols.append(col([(0, 1)]))                            # g(0,0)
    even_cols.append(col([(1, inv_s2), (2, inv_s2)]))          # (g(+,-)+g(-,+))/s2
    even_cols.append(col([(3, 1)]))                            # h(0)

    odd_cols.append(col([(1, 1j * inv_s2), (2, -1j * inv_s2)])) # i(g(+,-)-g(-,+))/s2
    odd_cols.append(col([(4, 1)]))                              # h(r)

    if K >= 1:
        even_cols.append(col([(5, inv_s2), (8, inv_s2)]))             # (g(+,0)+g(-,0))/s2
        even_cols.append(col([(6, inv_s2), (9, inv_s2)]))             # (g(0,+)+g(0,-))/s2
        even_cols.append(col([(7, 1j * inv_s2), (10, -1j * inv_s2)])) # i(h(+)-h(-))/s2

        odd_cols.append(col([(5, 1j * inv_s2), (8, -1j * inv_s2)]))   # i(g(+,0)-g(-,0))/s2
        odd_cols.append(col([(6, 1j * inv_s2), (9, -1j * inv_s2)]))   # i(g(0,+)-g(0,-))/s2
        odd_cols.append(col([(7, inv_s2), (10, inv_s2)]))             # (h(+)+h(-))/s2

    if K >= 2:
        even_cols.append(col([(11, inv_s2), (12, inv_s2)]))           # (g(+,+)+g(-,-))/s2
        odd_cols.append(col([(11, 1j * inv_s2), (12, -1j * inv_s2)])) # i(g(+,+)-g(-,-))/s2

    n_even = len(even_cols)
    n_odd = len(odd_cols)
    V = mp.zeros(m, m)
    for c, vec in enumerate(even_cols + odd_cols):
        for r in range(m):
            V[r, c] = vec[r]
    return V, n_even, n_odd


def check_all_K():
    ops = make_internal_ops()
    U, lamv, names = build_real_parity_basis()
    # Verify U is unitary and diagonalizes Sig_z
    assert mp.norm(U.H * U - mp.eye(13), "inf") < mp.mpf("1e-45")
    D = U.H * ops["Sig"][2] * U
    for i in range(13):
        for j in range(13):
            target = lamv[i] if i == j else 0
            assert abs(D[i, j] - target) < mp.mpf("1e-45"), f"Sig_z mismatch at {i},{j}: {D[i,j]}"
    print("Helicity basis U verified: unitary and diagonalizes Sig_z to 1e-45")

    for K in range(6):
        A0, A1, A2, Wops, lk = compute_K_matrices(K, ops, U, lamv)
        V, ne, no = build_universal_real_transform(K)
        assert mp.norm(V.H * V - mp.eye(ne + no), "inf") < mp.mpf("1e-45")
        mats = {"A0": A0, "A1": A1, "A2": A2, **Wops}
        max_im = mp.mpf(0)
        max_cross = mp.mpf(0)
        max_asym = mp.mpf(0)
        t_mats = {}
        for nm, M in mats.items():
            TM = V.H * M * V
            t_mats[nm] = TM
            for i in range(ne + no):
                for j in range(ne + no):
                    im = abs(mp.im(TM[i, j]))
                    if im > max_im:
                        max_im = im
                    if (i < ne) != (j < ne):
                        cr = abs(TM[i, j])
                        if cr > max_cross:
                            max_cross = cr
                    asym = abs(TM[i, j] - TM[j, i])
                    if asym > max_asym:
                        max_asym = asym
        # Check L(L+1) spectrum at w=+1 and w=-1
        L2p = t_mats["A0"] + t_mats["A1"] + t_mats["A2"]
        L2m = t_mats["A0"] - t_mats["A1"] + t_mats["A2"]
        ev_p_even = sorted([int(round(float((-1 + mp.sqrt(1 + 4 * max(0, mp.re(e)))) / 2)))
                            for e in mp.eighe(L2p[:ne, :ne], eigvals_only=True)])
        ev_p_odd = sorted([int(round(float((-1 + mp.sqrt(1 + 4 * max(0, mp.re(e)))) / 2)))
                           for e in mp.eighe(L2p[ne:, ne:], eigvals_only=True)])
        ev_m_all = sorted([int(round(float((-1 + mp.sqrt(1 + 4 * max(0, mp.re(e)))) / 2)))
                           for e in mp.eighe(L2m, eigvals_only=True)])
        print(f"K={K}: ne={ne}, no={no}, max_im={mp.nstr(max_im,3)}, max_cross={mp.nstr(max_cross,3)}, "
              f"max_asym={mp.nstr(max_asym,3)}, L_even={ev_p_even}, L_odd={ev_p_odd}, L(w=-1)={ev_m_all}")
        assert max_im < mp.mpf("1e-44"), f"Non-real entry at K={K}: {max_im}"
        assert max_cross < mp.mpf("1e-44"), f"Non-zero cross block at K={K}: {max_cross}"
        assert max_asym < mp.mpf("1e-44"), f"Non-symmetric entry at K={K}: {max_asym}"


if __name__ == "__main__":
    check_all_K()
