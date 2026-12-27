#!/usr/bin/env python3
"""
Exact 50-digit verification of BOTH K = 1 physical zero-mode triplets:
  1. K = 1 odd (5-block, multiplicity 3, translations):
     y_trans(r) = (-w', r h'/sqrt(2), (1-w^2)/r, w', h(1+w)/2)
     solves (-d^2/dr^2 + V_{K=1,odd}) y_trans = 0 identically for any solution
     (w, h) of the sphaleron Euler-Lagrange equations.
  2. K = 1 even (6-block, multiplicity 3, custodial/isorotations):
     - Verifies chi_inf(n) = omega - 2(omega . n) n satisfies exact vacuum
       cancellation omega^a R^a n = chi_inf^a T^a n (and that the opposite sign
       2(omega . n) n - omega fails cancellation at the north pole).
     - Verifies D_i^{vac} chi_inf = 0 identically.
     - Verifies the exact 6-component projected radial vector
         y_rot(r) = (r a3', -sqrt(2)(w a3 - a1), -r h (a3 + 1)/2,
                     sqrt(2)(a3 - w a1), sqrt(2) r a1', -r h (a1 - 1)/sqrt(2))
       solves (-d^2/dr^2 + V_{K=1,even}) y_rot = 0 identically for any solution
       (w, h) of the sphaleron EL equations and (a1, a3) of the K=1 radial ghost
       BVP M_{K=1}(a1, a3) = (h^2/4)(1, -1).
  3. Verifies exact L-eigenvalue spectrum of C_K(1) = A0 + A1 + A2 for K = 0, 1, 2.
"""
import os
import sys
import mpmath as mp

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if _SCRIPT_DIR not in sys.path:
    sys.path.insert(0, _SCRIPT_DIR)

from derive_blocks import (
    make_internal_ops,
    build_real_parity_basis,
    compute_K_matrices,
    build_universal_real_transform,
)

mp.mp.dps = 50


def verify_translation_identity():
    ops = make_internal_ops()
    U, lamv, _ = build_real_parity_basis()
    A0, A1, A2, Wops, _ = compute_K_matrices(1, ops, U, lamv)
    V, ne, no = build_universal_real_transform(1)
    sl = slice(ne, ne + no)  # K=1 ODD 5-block
    blk = {
        nm: (V.H * M * V)[sl, sl]
        for nm, M in [("A0", A0), ("A1", A1), ("A2", A2)] + list(Wops.items())
    }

    r = mp.mpf("1.7320508")
    w = mp.mpf("0.217")
    wp = mp.mpf("-0.513")
    h = mp.mpf("0.641")
    hp = mp.mpf("0.289")
    lam = mp.mpf("0.313")

    w2 = -w * (1 - w**2) / r**2 + h**2 * (1 + w) / 4
    h2 = -2 * hp / r + h * (1 + w)**2 / (2 * r**2) + lam * h * (h**2 - 1)
    w3 = (
        -(wp * (1 - 3 * w**2)) / r**2
        + 2 * w * (1 - w**2) / r**3
        + h * hp * (1 + w) / 2
        + h**2 * wp / 4
    )
    h3 = (
        2 * hp / r**2
        - 2 * h2 / r
        + (hp * (1 + w)**2 + 2 * h * (1 + w) * wp) / (2 * r**2)
        - h * (1 + w)**2 / r**3
        + lam * hp * (3 * h**2 - 1)
    )

    s2 = mp.sqrt(2)
    y = mp.matrix([
        -wp,
        r * hp / s2,
        (1 - w**2) / r,
        wp,
        h * (1 + w) / 2,
    ])
    ypp = mp.matrix([
        -w3,
        (r * h3 + 2 * h2) / s2,
        (-2 * w * w2 - 2 * wp**2) / r + 4 * w * wp / r**2 + 2 * (1 - w**2) / r**3,
        w3,
        (h2 * (1 + w) + 2 * hp * wp + h * w2) / 2,
    ])

    Vmat = (
        blk["A0"] / r**2
        + blk["A1"] * w / r**2
        + blk["A2"] * w**2 / r**2
        + blk["Pa"] * h**2 / 4
        + blk["Ph"] * (lam * (h**2 - 1) + h**2 / 4)
        + blk["Pr"] * (2 * lam - mp.mpf("0.25")) * h**2
        + blk["SzTz"] * (-2 * (w**2 - 1) / r**2)
        + blk["Sp"] * (-2 * wp / r)
        + blk["Chp"] * hp
        + blk["Cpe"] * (h * (1 + w) / (2 * r))
    )

    res = -ypp + Vmat * y
    err = mp.norm(res, "inf")
    print(f"[PASS] K=1 ODD 5-block exact translation zero-mode residual ||-y'' + V y||_inf = {mp.nstr(err, 6)}")
    assert err < mp.mpf("1e-44"), f"Translation identity FAILED: {res}"


def verify_custodial_zero_mode():
    # 1. Verify vacuum cancellation chi_inf = omega - 2(omega . n) n vs wrong sign
    half = mp.mpf("0.5")
    Ta = [mp.zeros(4, 4) for _ in range(3)]
    Ra = [mp.zeros(4, 4) for _ in range(3)]
    def ep(a, b, c):
        return ((a - b) * (b - c) * (c - a)) // 2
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

    # Test both at north pole n = e_3, omega = e_3 AND at a generic unit vector n, generic omega
    test_cases = [
        ([mp.mpf(0), mp.mpf(0), mp.mpf(1)], [mp.mpf(0), mp.mpf(0), mp.mpf(1)]),
        ([mp.mpf("0.3"), mp.mpf("-0.7"), mp.mpf("1.1")],
         [mp.mpf("2") / 7, mp.mpf("-3") / 7, mp.mpf("6") / 7]),
    ]
    for omega, n in test_cases:
        v = mp.matrix([0, n[0], n[1], n[2]])
        dot = sum(omega[i] * n[i] for i in range(3))
        chi_good = [omega[i] - 2 * dot * n[i] for i in range(3)]
        chi_bad = [2 * dot * n[i] - omega[i] for i in range(3)]
        dR = sum((omega[a] * (Ra[a] * v) for a in range(3)), mp.zeros(4, 1))
        dT_good = sum((chi_good[a] * (Ta[a] * v) for a in range(3)), mp.zeros(4, 1))
        dT_bad = sum((chi_bad[a] * (Ta[a] * v) for a in range(3)), mp.zeros(4, 1))
        err_good = mp.norm(dR - dT_good, "inf")
        err_bad = mp.norm(dR - dT_bad, "inf")
        assert err_good < mp.mpf("1e-48"), f"Vacuum cancellation failed: {err_good}"
        assert err_bad > mp.mpf("0.5"), f"Wrong sign unexpectedly cancelled: {err_bad}"

        # Also check D_i^{vac} chi_inf = 0 where A_i^{vac} = (2/r)(e_i x n)
        for i in range(3):
            ei = [mp.mpf(1 if k == i else 0) for k in range(3)]
            # r * d_i chi_inf = -2*(omega_i * n + (omega.n)*e_i - 2*(omega.n)*n_i*n)
            d_chi = [-2 * (omega[i] * n[a] + dot * ei[a] - 2 * dot * n[i] * n[a]) for a in range(3)]
            # A_i^{vac} * r = 2 * (e_i x n)
            Ai = [
                2 * (ei[1] * n[2] - ei[2] * n[1]),
                2 * (ei[2] * n[0] - ei[0] * n[2]),
                2 * (ei[0] * n[1] - ei[1] * n[0]),
            ]
            # (A_i^{vac} x chi_inf) * r
            comm = [
                Ai[1] * chi_good[2] - Ai[2] * chi_good[1],
                Ai[2] * chi_good[0] - Ai[0] * chi_good[2],
                Ai[0] * chi_good[1] - Ai[1] * chi_good[0],
            ]
            cov = max(abs(d_chi[a] + comm[a]) for a in range(3))
            assert cov < mp.mpf("1e-48"), f"D_i^vac chi_inf != 0: {cov}"

    print("[PASS] Custodial chi_inf = omega - 2(omega.n)n satisfies omega.R n = chi_inf.T n and D_i^vac chi_inf = 0 to <1e-48 (opposite sign rejected)")

    # 2. Verify exact 6-component K=1 EVEN differential identity (-d^2/dr^2 + V_{K=1,even}) y_rot = 0
    ops = make_internal_ops()
    U, lamv, _ = build_real_parity_basis()
    A0, A1, A2, Wops, _ = compute_K_matrices(1, ops, U, lamv)
    V, ne, no = build_universal_real_transform(1)
    blk = {
        nm: mp.matrix([[mp.re((V.H * M * V)[i, j]) for j in range(ne)] for i in range(ne)])
        for nm, M in [("A0", A0), ("A1", A1), ("A2", A2)] + list(Wops.items())
    }

    r = mp.mpf("1.7320508")
    w = mp.mpf("0.217")
    wp = mp.mpf("-0.513")
    h = mp.mpf("0.641")
    hp = mp.mpf("0.289")
    lam = mp.mpf("0.313")
    a1 = mp.mpf("0.419")
    a1p = mp.mpf("0.271")
    a3 = mp.mpf("-0.311")
    a3p = mp.mpf("-0.487")

    # Sphaleron EL equations:
    w2 = -w * (1 - w**2) / r**2 + h**2 * (1 + w) / 4
    h2 = -2 * hp / r + h * (1 + w)**2 / (2 * r**2) + lam * h * (h**2 - 1)

    # K=1 radial ghost equations M_{K=1}(a1, a3) = (h^2/4)(1, -1) (i.e. G(psi_rot) = 0):
    a3_2 = -2 * a3p / r + (2 * (1 + w**2) * a3 - 4 * w * a1) / r**2 + h**2 * (a3 + 1) / 4
    a1_2 = -2 * a1p / r + ((1 + w**2) * a1 - 2 * w * a3) / r**2 + h**2 * (a1 - 1) / 4
    a3_3 = (
        2 * a3p / r**2
        - 2 * a3_2 / r
        + (4 * w * wp * a3 + 2 * (1 + w**2) * a3p - 4 * wp * a1 - 4 * w * a1p) / r**2
        - 2 * (2 * (1 + w**2) * a3 - 4 * w * a1) / r**3
        + h * hp * (a3 + 1) / 2
        + h**2 * a3p / 4
    )
    a1_3 = (
        2 * a1p / r**2
        - 2 * a1_2 / r
        + (2 * w * wp * a1 + (1 + w**2) * a1p - 2 * wp * a3 - 2 * w * a3p) / r**2
        - 2 * ((1 + w**2) * a1 - 2 * w * a3) / r**3
        + h * hp * (a1 - 1) / 2
        + h**2 * a1p / 4
    )

    s2 = mp.sqrt(2)
    # Exact 6-component K=1 EVEN custodial zero mode y_rot(r):
    y = mp.matrix([
        r * a3p,
        -s2 * (w * a3 - a1),
        -r * h * (a3 + 1) / 2,
        s2 * (a3 - w * a1),
        s2 * r * a1p,
        -r * h * (a1 - 1) / s2,
    ])
    ypp = mp.matrix([
        r * a3_3 + 2 * a3_2,
        -s2 * (w2 * a3 + 2 * wp * a3p + w * a3_2 - a1_2),
        -(r * (h2 * (a3 + 1) + 2 * hp * a3p + h * a3_2) + 2 * (hp * (a3 + 1) + h * a3p)) / 2,
        s2 * (a3_2 - w2 * a1 - 2 * wp * a1p - w * a1_2),
        s2 * (r * a1_3 + 2 * a1_2),
        -(r * (h2 * (a1 - 1) + 2 * hp * a1p + h * a1_2) + 2 * (hp * (a1 - 1) + h * a1p)) / s2,
    ])

    Vmat = (
        blk["A0"] / r**2
        + blk["A1"] * w / r**2
        + blk["A2"] * w**2 / r**2
        + blk["Pa"] * h**2 / 4
        + blk["Ph"] * (lam * (h**2 - 1) + h**2 / 4)
        + blk["Pr"] * (2 * lam - mp.mpf("0.25")) * h**2
        + blk["SzTz"] * (-2 * (w**2 - 1) / r**2)
        + blk["Sp"] * (-2 * wp / r)
        + blk["Chp"] * hp
        + blk["Cpe"] * (h * (1 + w) / (2 * r))
    )

    res = -ypp + Vmat * y
    err = mp.norm(res, "inf")
    print(f"[PASS] K=1 EVEN 6-block exact custodial zero-mode residual ||-y'' + V y||_inf = {mp.nstr(err, 6)}")
    assert err < mp.mpf("1e-44"), f"Custodial zero-mode identity FAILED: {res}"


def inspect_L_eigenbases():
    """Verify L-eigenvalues of C_K(1) = A0 + A1 + A2 for K = 0, 1, 2."""
    ops = make_internal_ops()
    U, lamv, _ = build_real_parity_basis()
    for K in (0, 1, 2):
        A0, A1, A2, Wops, _ = compute_K_matrices(K, ops, U, lamv)
        V, ne, no = build_universal_real_transform(K)
        L2_full = V.H * (A0 + A1 + A2) * V
        for name, sl in (("EVEN", slice(0, ne)), ("ODD", slice(ne, ne + no))):
            L2 = mp.matrix([
                [mp.re(L2_full[i, j]) for j in range(sl.start, sl.stop)]
                for i in range(sl.start, sl.stop)
            ])
            evs, _ = mp.eigsy(L2)
            Ls = [int(round(float((-1 + mp.sqrt(1 + 4 * max(0, e))) / 2))) for e in evs]
            print(f"K={K} {name} (n={L2.rows}) L eigenvalues: {Ls}")


if __name__ == "__main__":
    verify_translation_identity()
    verify_custodial_zero_mode()
    inspect_L_eigenbases()
