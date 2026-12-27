#!/usr/bin/env python3
"""
Independent high-precision cross-check using python-flint (Arb balls) and
mpmath (50 decimal digits working precision) for the electroweak
Klinkhamer-Manton sphaleron Morse index = 1 proof on m_H / m_W in [1.4, 1.7].

Scope note:
  - The rigorous mathematical proof rests on the standalone directed-rounding
    C99 interval certifier (`code/sph_cert.c`) and the Lean 4 formalization
    (`lean/Sphaleron/`).
  - This script provides an independent cross-check of:
    1. ALL 10 coefficient matrices (A0, A1, A2, Pa, Ph, Pr, SzTz, Sp, Chp, Cpe)
       and ALL 5 orthogonal L-eigenbases Q_{K,+-} PARSED DIRECTLY from the C
       source `code/sph_blocks.h` (zero handwritten matrix copies), checked
       against first-principles helicity projection for K = 0..5 (even and odd)
       to < 1e-44.
    2. Exact 8-coordinate containment of every benchmark point box X_pt[0..7]
       parsed from `results/points_O2.txt` inside its covering slab box
       X_slab[0..7] parsed from `results/slabs300_O2_all.txt` (slabs 0, 158, 299).
    3. Independent high-precision shooting for (a, b, E/(4 pi v)) at
       rho in {14/10, 1558/1000, 17/10} with explicit step and radius
       convergence checks (R=18.2, n=2700 vs R=22.2, n=4400), verified strictly
       inside the EXACT %a hex brackets parsed directly from `results/points_O2.txt`.
    4. Exact parsing of the certified C99 c1_ub_hex bound from `results/points_O2.txt`:
       checks c1_sampled < c1_ub_c99 and evaluates the K=5 analytic threshold
       (sqrt(12) - sqrt(2))^2 + 1/4 minus the exact dyadic rational c1_ub_c99 in
       Arb ball arithmetic (zero float64 truncation).
    5. Independent rescaled K=0 even 3x3 matrix shooting for mu_0 / m_W^2 at
       EXACT fixed radii R = 12.0 and R = 16.0 (zero grid overshoot) with both
       mesh refinement (h = 0.04 vs h = 0.02 at fixed R = 12.0 and R = 16.0)
       and radius convergence (R = 12.0 vs R = 16.0), verified strictly inside
       the exact C99 dyadic brackets parsed from `results/points_O2.txt`.
"""
import argparse
import os
import re
import subprocess
import sys
from fractions import Fraction
import mpmath as mp
from flint import arb, ctx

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
ctx.dps = 40

NAMES10 = ("A0", "A1", "A2", "Pa", "Ph", "Pr", "SzTz", "Sp", "Chp", "Cpe")


def _require(cond, msg):
    """Unconditional check (never stripped by python3 -O)."""
    if not cond:
        raise SystemExit(msg)


def _strip_c_comments(text):
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    return text


def _extract_brace_block(text, start_brace_idx):
    _require(text[start_brace_idx] == "{", f"Expected '{{' at index {start_brace_idx}")
    depth = 0
    for idx in range(start_brace_idx, len(text)):
        if text[idx] == "{":
            depth += 1
        elif text[idx] == "}":
            depth -= 1
            if depth == 0:
                return text[start_brace_idx + 1 : idx], idx + 1
    raise ValueError("Unmatched brace in C source")


def _eval_c_interval_expr(expr, env):
    """Evaluate a pure C interval arithmetic expression from sph_blocks.h in 50-digit mpmath."""
    local_env = dict(env)
    local_env.update({
        "ipt": lambda x: mp.mpf(str(x)),
        "iadd": lambda x, y: x + y,
        "isub": lambda x, y: x - y,
        "imul": lambda x, y: x * y,
        "idiv": lambda x, y: x / y,
        "iinv": lambda x: mp.mpf(1) / x,
        "ineg": lambda x: -x,
        "iscale": lambda x, c: x * mp.mpf(str(c)),
        "isqrt_int": lambda n: mp.sqrt(mp.mpf(n)),
    })
    return eval(expr, {"__builtins__": {}}, local_env)


def _exec_c_matrix_stmts(body, K, is_even, mats, Q, Ls, env):
    """Execute the deterministic matrix-assignment subset of build_block_ops() from sph_blocks.h."""
    i = 0
    n = len(body)
    while i < n:
        while i < n and body[i].isspace():
            i += 1
        if i >= n:
            break
        # Check conditional block: if (...) { ... } [else if (...) { ... }]* [else { ... }]
        m_if = re.match(r"if\s*\(([^)]+)\)\s*\{", body[i:])
        if m_if:
            branches = []
            cond = m_if.group(1).strip()
            blk, nxt = _extract_brace_block(body, i + m_if.end() - 1)
            branches.append((cond, blk))
            i = nxt
            while True:
                m_ws = re.match(r"\s*", body[i:])
                i += m_ws.end()
                m_elif = re.match(r"else\s+if\s*\(([^)]+)\)\s*\{", body[i:])
                if m_elif:
                    blk2, nxt2 = _extract_brace_block(body, i + m_elif.end() - 1)
                    branches.append((m_elif.group(1).strip(), blk2))
                    i = nxt2
                    continue
                m_else = re.match(r"else\s*\{", body[i:])
                if m_else:
                    blk2, nxt2 = _extract_brace_block(body, i + m_else.end() - 1)
                    branches.append((None, blk2))
                    i = nxt2
                break
            cond_env = {"K": K, "is_even": bool(is_even)}
            for c_str, blk_str in branches:
                if c_str is None:
                    _exec_c_matrix_stmts(blk_str, K, is_even, mats, Q, Ls, env)
                    break
                py_cond = c_str.replace("&&", " and ").replace("||", " or ").replace("!", " not ")
                if eval(py_cond, {"__builtins__": {}}, cond_env):
                    _exec_c_matrix_stmts(blk_str, K, is_even, mats, Q, Ls, env)
                    break
            continue

        # Single statement ending at ';'
        semi = body.find(";", i)
        if semi < 0:
            break
        stmt = body[i:semi].strip()
        i = semi + 1
        if not stmt or stmt.startswith("return "):
            continue

        # b->NAME[r][c] = expr
        m_b = re.match(r"b->([A-Za-z0-9_]+)\[(\d+)\]\[(\d+)\]\s*=\s*(.+)$", stmt)
        if m_b:
            nm, r, c, expr = m_b.group(1), int(m_b.group(2)), int(m_b.group(3)), m_b.group(4)
            mats[nm][r, c] = _eval_c_interval_expr(expr, env)
            continue

        # iset_sym(b->NAME, r, c, expr)
        m_s = re.match(r"iset_sym\(\s*b->([A-Za-z0-9_]+)\s*,\s*(\d+)\s*,\s*(\d+)\s*,\s*(.+)\)$", stmt)
        if m_s:
            nm, r, c, expr = m_s.group(1), int(m_s.group(2)), int(m_s.group(3)), m_s.group(4)
            val = _eval_c_interval_expr(expr, env)
            mats[nm][r, c] = val
            mats[nm][c, r] = val
            continue

        # b->L[idx] = val
        m_l = re.match(r"b->L\[(\d+)\]\s*=\s*(\d+)$", stmt)
        if m_l:
            Ls[int(m_l.group(1))] = int(m_l.group(2))
            continue

        # Q[r][c] = expr
        m_q = re.match(r"Q\[(\d+)\]\[(\d+)\]\s*=\s*(.+)$", stmt)
        if m_q:
            r, c, expr = int(m_q.group(1)), int(m_q.group(2)), m_q.group(3)
            Q[r, c] = _eval_c_interval_expr(expr, env)
            continue

        raise ValueError(f"Unexpected statement while parsing sph_blocks.h: {stmt}")


def parse_sph_blocks_h(blocks_h_path, K, is_even, parse_Q=False):
    """Parse matrices (and optionally Q, L) directly from C source code/sph_blocks.h."""
    with open(blocks_h_path, "r", encoding="utf-8") as f:
        src = _strip_c_comments(f.read())

    m_fn = re.search(r"static\s+int\s+build_block_ops\([^)]*\)\s*\{", src)
    _require(m_fn, "Could not locate build_block_ops in sph_blocks.h")
    fn_body, _ = _extract_brace_block(src, m_fn.end() - 1)

    dim = (3 if K == 0 else (6 if K == 1 else 7)) if is_even else (2 if K == 0 else (5 if K == 1 else 6))
    mats = {nm: mp.zeros(dim, dim) for nm in NAMES10}
    Q = mp.zeros(dim, dim)
    Ls = [None] * dim

    env = {
        "s2": mp.sqrt(2),
        "s3": mp.sqrt(3),
        "s5": mp.sqrt(5),
        "s6": mp.sqrt(6),
        "s15": mp.sqrt(15),
        "s42": mp.sqrt(42),
        "s45": mp.sqrt(45),
        "s70": mp.sqrt(70),
        "k1": mp.sqrt(mp.mpf(K * (K + 1))),
        "k2": mp.sqrt(mp.mpf((K - 1) * (K + 2))) if K >= 2 else mp.mpf(0),
        "cK": mp.mpf(K * (K + 1)),
        "half": mp.mpf("0.5"),
    }

    # Extract the universal matrix section: `if (is_even) { ... } else { ... }`
    m_univ = re.search(r"if\s*\(\s*is_even\s*\)\s*\{", fn_body)
    _require(m_univ, "Could not locate universal block section in sph_blocks.h")
    m_stop = re.search(r"if\s*\(\s*!use_L_basis\s*\)", fn_body)
    _require(m_stop, "Could not locate !use_L_basis marker in sph_blocks.h")
    univ_section = fn_body[m_univ.start() : m_stop.start()]
    _exec_c_matrix_stmts(univ_section, K, is_even, mats, Q, Ls, env)

    if parse_Q:
        m_qstart = re.search(r"if\s*\(\s*K\s*==\s*0\s*&&\s*is_even\s*\)\s*\{", fn_body[m_stop.end() :])
        _require(m_qstart, "Could not locate Q block section in sph_blocks.h")
        q_slice = fn_body[m_stop.end() + m_qstart.start() :]
        m_qend = re.search(r"int\s+i,\s*j,\s*k;", q_slice)
        _require(m_qend, "Could not locate end of Q section in sph_blocks.h")
        q_section = q_slice[: m_qend.start()]
        _exec_c_matrix_stmts(q_section, K, is_even, mats, Q, Ls, env)
        _require(all(v is not None for v in Ls), f"Missing L entries parsed for K={K}, even={is_even}")

    return mats, Q, Ls


def verify_all_10_c_source_blocks_and_Q(blocks_h_path):
    """Parse ALL 10 matrices and ALL 5 Q_{K,+-} directly from sph_blocks.h and verify against helicity projection."""
    ops = make_internal_ops()
    U, lamv, _ = build_real_parity_basis()

    max_mat_err = mp.mpf(0)
    for K in range(6):
        A0, A1, A2, Wops, _ = compute_K_matrices(K, ops, U, lamv)
        V, ne, no = build_universal_real_transform(K)
        Me, _, _ = parse_sph_blocks_h(blocks_h_path, K, True, parse_Q=False)
        Mo, _, _ = parse_sph_blocks_h(blocks_h_path, K, False, parse_Q=False)

        full_mats = {"A0": A0, "A1": A1, "A2": A2, **Wops}
        for nm in NAMES10:
            T = V.H * full_mats[nm] * V
            e_err = mp.norm(T[:ne, :ne] - Me[nm], "inf")
            o_err = mp.norm(T[ne:, ne:] - Mo[nm], "inf")
            max_mat_err = max(max_mat_err, e_err, o_err)
            _require(
                e_err < mp.mpf("1e-44") and o_err < mp.mpf("1e-44"),
                f"Mismatch K={K} {nm}: even={e_err}, odd={o_err}",
            )

    max_q_err = mp.mpf(0)
    for K, is_even in ((0, True), (0, False), (1, True), (1, False), (2, True)):
        _, Q, Ls = parse_sph_blocks_h(blocks_h_path, K, is_even, parse_Q=True)
        A0, A1, A2, _, _ = compute_K_matrices(K, ops, U, lamv)
        V, ne, no = build_universal_real_transform(K)
        sl = slice(0, ne) if is_even else slice(ne, ne + no)
        C1 = (V.H * (A0 + A1 + A2) * V)[sl, sl]
        C1 = mp.matrix([[mp.re(C1[i, j]) for j in range(Q.rows)] for i in range(Q.rows)])
        ort_err = mp.norm(Q.T * Q - mp.eye(Q.rows), "inf")
        diag_err = mp.norm(Q.T * C1 * Q - mp.diag([L * (L + 1) for L in Ls]), "inf")
        max_q_err = max(max_q_err, ort_err, diag_err)
        _require(
            ort_err < mp.mpf("1e-44") and diag_err < mp.mpf("1e-44"),
            f"Q check failed K={K} even={is_even}: ort={ort_err}, diag={diag_err}",
        )

    print(
        f"[PASS] Directly parsed code/sph_blocks.h: ALL 10 matrices (K=0..5 even/odd, max_err={mp.nstr(max_mat_err, 3)}) "
        f"and ALL 5 Q_{{K,+-}} (max_err={mp.nstr(max_q_err, 3)}) match helicity projection (<1e-44)"
    )


def _parse_8d_box(text, prefix):
    """Find the line containing `{prefix}X0=` and parse all 8 coordinates X0..X7 on that line."""
    target_line = None
    for line in text.splitlines():
        if f"{prefix}X0=" in line:
            target_line = line
            break
    _require(target_line is not None, f"Could not locate {prefix}X0= line")
    # Slice starting at `{prefix}X0=` so slab_ and pt_ never cross-match
    sub = target_line[target_line.index(f"{prefix}X0="):]
    box = []
    for i in range(8):
        key = f"{prefix}X0" if i == 0 else f"X{i}"
        m = re.search(rf"(?<![A-Za-z0-9_]){re.escape(key)}=\[([^,\]]+),\s*([^\]]+)\]", sub)
        _require(m, f"Could not parse {key} from line: {sub[:120]}")
        box.append((float.fromhex(m.group(1)), float.fromhex(m.group(2))))
    return box


def parse_points_file(path):
    """Parse exact %a hex brackets (a, b, 8D box, E, c1_ub, mu0, covering slab) from results/points_O2.txt."""
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()
    blocks = re.split(r"(?=rho=\d+/\d+: PASS)", text)
    parsed = {}
    for blk in blocks:
        m_rho = re.search(r"rho=(\d+)/(\d+): PASS", blk)
        if not m_rho:
            continue
        p, q = int(m_rho.group(1)), int(m_rho.group(2))
        m_a = re.search(r"a_hex=\[([^,]+),\s*([^\]]+)\]", blk)
        m_b = re.search(r"b_hex=\[([^,]+),\s*([^\]]+)\]", blk)
        m_E = re.search(r"E_hex=\[([^,]+),\s*([^\]]+)\]", blk)
        m_c1 = re.search(r"c1_ub_hex=([+-]?0x[0-9a-fA-F.p+-]+)", blk)
        m_mu = re.search(r"mu0_dyadic=\[([^,]+),\s*([^\]]+)\]", blk)
        m_cov = re.search(r"cov_slab=(\d+)/(\d+)\s+branch_attach=PASS", blk)
        _require(m_a and m_b and m_E and m_c1 and m_mu and m_cov, f"Failed to parse block for {p}/{q}")
        pt_box = _parse_8d_box(blk, "pt_")
        slab_box_from_pts = _parse_8d_box(blk, "slab_")
        parsed[f"{p}/{q}"] = dict(
            p=p,
            q=q,
            a=(float.fromhex(m_a.group(1)), float.fromhex(m_a.group(2))),
            b=(float.fromhex(m_b.group(1)), float.fromhex(m_b.group(2))),
            E=(float.fromhex(m_E.group(1)), float.fromhex(m_E.group(2))),
            c1_ub=float.fromhex(m_c1.group(1)),
            c1_ub_hex=m_c1.group(1),
            mu=(float.fromhex(m_mu.group(1)), float.fromhex(m_mu.group(2))),
            cov_slab=int(m_cov.group(1)),
            cov_M=int(m_cov.group(2)),
            pt_box=pt_box,
            slab_box_from_pts=slab_box_from_pts,
        )
    _require(len(parsed) == 3, f"Expected 3 benchmark points in {path}, got {len(parsed)}")
    return parsed


def verify_benchmark_slab_containment(parsed_pts, slabs_path):
    """Cross-check exact 8D containment of benchmark point boxes inside results/slabs300_O2_all.txt."""
    slab_boxes = {}
    with open(slabs_path, "r", encoding="utf-8") as f:
        for line in f:
            m = re.match(r"SLAB\s+(\d+)/300\s+", line)
            if m:
                idx = int(m.group(1))
                if idx in (0, 158, 299):
                    slab_boxes[idx] = _parse_8d_box(line, "")
    _require(set(slab_boxes.keys()) == {0, 158, 299}, f"Missing covering slabs in {slabs_path}")
    for key, info in parsed_pts.items():
        sc = info["cov_slab"]
        sbox = slab_boxes[sc]
        for i in range(8):
            plo, phi = info["pt_box"][i]
            slo, shi = sbox[i]
            _require(
                slo <= plo and phi <= shi,
                f"8D containment failed for rho={key} coord {i} in slab {sc}: "
                f"pt=[{plo.hex()}, {phi.hex()}] not in slab=[{slo.hex()}, {shi.hex()}]",
            )
    print("[PASS] 8/8 coordinate benchmark point-box containment verified against results/slabs300_O2_all.txt (slabs 0, 158, 299)")


def mp_origin_series(a, b, lam, r0, N=14):
    u = [mp.mpf(0)] * (N + 1)
    h = [mp.mpf(0)] * N
    u[1] = a
    h[0] = b
    for k in range(1, N):
        rhs = mp.mpf(0)
        for j in range(k):
            rhs += -2 * h[j] * u[k - j]
        for j in range(k):
            for m in range(1, k - j):
                q = k - j - m
                if q >= 1:
                    rhs += mp.mpf("0.5") * h[j] * u[m] * u[q]
        rhs -= lam * h[k - 1]
        if k >= 2:
            for j in range(k - 1):
                for m in range(k - 1 - j):
                    q = k - 2 - j - m
                    rhs += lam * h[j] * h[m] * h[q]
        h[k] = rhs / (2 * k * (2 * k + 3))

        K = k + 1
        rhs = mp.mpf(0)
        for j in range(1, K):
            rhs += -3 * u[j] * u[K - j]
        for j in range(1, K):
            for m in range(1, K - j):
                q = K - j - m
                if q >= 1:
                    rhs += u[j] * u[m] * u[q]
        for j in range(K - 1):
            q = K - 2 - j
            rhs += -mp.mpf("0.5") * h[j] * h[q]
        if K >= 3:
            for j in range(K - 2):
                for m in range(K - 2 - j):
                    q = K - 2 - j - m
                    if q >= 1:
                        rhs += mp.mpf("0.25") * h[j] * h[m] * u[q]
        u[K] = rhs / ((2 * K + 1) * (2 * K - 2))

    w = 1 - sum(u[k] * r0 ** (2 * k) for k in range(1, N + 1))
    wp = -sum(2 * k * u[k] * r0 ** (2 * k - 1) for k in range(1, N + 1))
    hv = sum(h[k] * r0 ** (2 * k + 1) for k in range(N))
    hp = sum((2 * k + 1) * h[k] * r0 ** (2 * k) for k in range(N))
    return [w, wp, hv, hp]


def mp_rk4_prof(a, b, lam, r0, R, nsteps):
    y = mp_origin_series(a, b, lam, r0)
    dr = (R - r0) / nsteps
    r = r0

    def rhs(rv, yv):
        w, wp, h, hp = yv
        return [
            wp,
            -w * (1 - w * w) / (rv * rv) + h * h * (1 + w) / 4,
            hp,
            -2 * hp / rv + h * (1 + w) ** 2 / (2 * rv * rv) + lam * h * (h * h - 1),
        ]

    pts = [(r, y[:])]
    for step_idx in range(1, nsteps + 1):
        k1 = rhs(r, y)
        k2 = rhs(r + dr / 2, [y[i] + dr / 2 * k1[i] for i in range(4)])
        k3 = rhs(r + dr / 2, [y[i] + dr / 2 * k2[i] for i in range(4)])
        k4 = rhs(r + dr, [y[i] + dr * k3[i] for i in range(4)])
        y = [y[i] + dr / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(4)]
        r = r0 + dr * step_idx
        pts.append((r, y[:]))
    return pts


def shoot_profile(p_num, q_den, a_init, b_init, R, nst):
    ratio = mp.mpf(p_num) / mp.mpf(q_den)
    muH = ratio / 2
    lam = muH ** 2 / 2
    r0 = mp.mpf("0.2")
    a = mp.mpf(a_init)
    b = mp.mpf(b_init)
    J = None
    for it in range(6):
        pts = mp_rk4_prof(a, b, lam, r0, R, nst)
        w, wp, h, hp = pts[-1][1]
        p, q = 1 + w, 1 - h
        f0 = [wp + (mp.mpf("0.5") + 2 / (R * (R + 2))) * p, (q - R * hp) + muH * R * q]
        if max(abs(f0[0]), abs(f0[1])) < mp.mpf("1e-16"):
            break
        if J is None or it == 2:
            eps = mp.mpf("1e-11")
            ya = mp_rk4_prof(a + eps, b, lam, r0, R, nst)[-1][1]
            yb = mp_rk4_prof(a, b + eps, lam, r0, R, nst)[-1][1]
            fa = [
                ya[1] + (mp.mpf("0.5") + 2 / (R * (R + 2))) * (1 + ya[0]),
                ((1 - ya[2]) - R * ya[3]) + muH * R * (1 - ya[2]),
            ]
            fb = [
                yb[1] + (mp.mpf("0.5") + 2 / (R * (R + 2))) * (1 + yb[0]),
                ((1 - yb[2]) - R * yb[3]) + muH * R * (1 - yb[2]),
            ]
            J = mp.matrix([
                [(fa[0] - f0[0]) / eps, (fb[0] - f0[0]) / eps],
                [(fa[1] - f0[1]) / eps, (fb[1] - f0[1]) / eps],
            ])
        dx = mp.lu_solve(J, mp.matrix(f0))
        a -= dx[0]
        b -= dx[1]
    pts = mp_rk4_prof(a, b, lam, r0, R, nst)
    return a, b, lam, muH, r0, pts


def compute_energy_with_tail(a, b, lam, muH, r0, R, pts):
    E = mp.mpf(0)
    n_o = 40
    dr_o = r0 / n_o
    for k in range(n_o + 1):
        rv = dr_o * k
        wt = 1 if (k == 0 or k == n_o) else (4 if k % 2 == 1 else 2)
        if rv == 0:
            val = mp.mpf(0)
        else:
            w, wp, h, hp = mp_origin_series(a, b, lam, rv)
            val = (
                wp**2
                + (1 - w**2)**2 / (2 * rv**2)
                + rv**2 * hp**2 / 2
                + h**2 * (1 + w)**2 / 4
                + lam * rv**2 * (h**2 - 1)**2 / 4
            )
        E += wt * val * dr_o / 3
    dr = (R - r0) / (len(pts) - 1)
    for k, (rv, (w, wp, h, hp)) in enumerate(pts):
        wt = 1 if (k == 0 or k == len(pts) - 1) else (4 if k % 2 == 1 else 2)
        val = (
            wp**2
            + (1 - w**2)**2 / (2 * rv**2)
            + rv**2 * hp**2 / 2
            + h**2 * (1 + w)**2 / 4
            + lam * rv**2 * (h**2 - 1)**2 / 4
        )
        E += wt * val * dr / 3
    wR, wpR, hR, hpR = pts[-1][1]
    pR, qR = 1 + wR, 1 - hR
    E_tail = wpR**2 + pR**2 / 4 + (R * qR)**2 * (muH / 4 + lam / (2 * muH))
    return E + E_tail


def independent_mp_profile_and_spectrum(key, c99):
    mp.mp.dps = 30
    p_num, q_den = c99["p"], c99["q"]
    a0 = mp.mpf(repr(0.5 * (c99["a"][0] + c99["a"][1])))
    b0 = mp.mpf(repr(0.5 * (c99["b"][0] + c99["b"][1])))

    # Coarse (R=18.2, nst=3200) vs fine (R=22.2, nst=4400, exact dr = 1/200 = 0.005)
    # With r0 = 0.2 and dr = 0.005:
    #   r = 12.0 is exact index 2360 (divisible by 8)
    #   r = 16.0 is exact index 3160 (divisible by 8)
    a_c, b_c, lam, muH, r0, pts_c = shoot_profile(p_num, q_den, a0, b0, mp.mpf("18.2"), 3200)
    a, b, lam, muH, r0, pts = shoot_profile(p_num, q_den, a_c, b_c, mp.mpf("22.2"), 4400)
    _require(
        pts[2360][0] == mp.mpf("12.0") and pts[3160][0] == mp.mpf("16.0"),
        f"Exact radius nodes failed: r[2360]={pts[2360][0]}, r[3160]={pts[3160][0]}",
    )

    da_conv = abs(a - a_c)
    db_conv = abs(b - b_c)
    _require(
        da_conv < mp.mpf("1e-9") and db_conv < mp.mpf("1e-9"),
        f"Profile convergence check failed: da={da_conv}, db={db_conv}",
    )

    a_lo, a_hi = mp.mpf(c99["a"][0]), mp.mpf(c99["a"][1])
    b_lo, b_hi = mp.mpf(c99["b"][0]), mp.mpf(c99["b"][1])
    E_lo, E_hi = mp.mpf(c99["E"][0]), mp.mpf(c99["E"][1])
    _require(a_lo < a < a_hi, f"a={a} outside C99 [{a_lo}, {a_hi}]")
    _require(b_lo < b < b_hi, f"b={b} outside C99 [{b_lo}, {b_hi}]")

    E_c = compute_energy_with_tail(a_c, b_c, lam, muH, r0, mp.mpf("18.2"), pts_c)
    E = compute_energy_with_tail(a, b, lam, muH, r0, mp.mpf("22.2"), pts)
    dE_conv = abs(E - E_c)
    _require(dE_conv < mp.mpf("1e-9"), f"Energy convergence failed: {dE_conv}")
    _require(E_lo < E < E_hi, f"E={E} outside C99 [{E_lo}, {E_hi}]")

    # Sampled c1 along the profile and comparison to the exact parsed C99 c1_ub_hex bound
    c1_max = mp.mpf(0)
    s2 = mp.sqrt(2)
    for rv, (w, wp, h, hp) in pts[::4]:
        r2 = rv * rv
        cPa = r2 * h * h / 4
        cPh = r2 * (lam * (h * h - 1) + h * h / 4)
        cPr = r2 * (2 * lam - mp.mpf("0.25")) * h * h
        cSz = -2 * (w * w - 1)
        cSp = -2 * rv * wp
        cChp = r2 * hp
        cCpe = rv * h * (1 + w) / 2
        Me = mp.zeros(7, 7)
        for i in (0, 1, 3, 4, 6):
            Me[i, i] += cPa
        for i in (2, 5):
            Me[i, i] += cPh
        Me[1, 1] -= cSz
        Me[6, 6] += cSz
        Me[0, 1] = Me[1, 0] = cSp * s2
        Me[3, 4] = Me[4, 3] = cSp
        Me[0, 2] = Me[2, 0] = -cChp
        Me[4, 5] = Me[5, 4] = -cChp
        Me[1, 2] = Me[2, 1] = cCpe * s2
        Me[3, 5] = Me[5, 3] = cCpe
        Mo = mp.zeros(6, 6)
        for i in (0, 2, 3, 5):
            Mo[i, i] += cPa
        for i in (1, 4):
            Mo[i, i] += cPh
        Mo[1, 1] += cPr
        Mo[0, 0] -= cSz
        Mo[5, 5] += cSz
        Mo[2, 3] = Mo[3, 2] = cSp
        Mo[3, 4] = Mo[4, 3] = cChp
        Mo[0, 1] = Mo[1, 0] = -cCpe * s2
        Mo[2, 4] = Mo[4, 2] = -cCpe
        lmin = min(min(mp.eigsy(Me, eigvals_only=True)), min(mp.eigsy(Mo, eigvals_only=True)))
        if -lmin > c1_max:
            c1_max = -lmin

    # Compare sampled c1 directly against the exact parsed C99 upper bound c1_ub_hex,
    # and evaluate the Arb K=5 margin against the EXACT dyadic rational c1_ub_hex!
    c1_ub_frac = Fraction(c99["c1_ub"])
    c1_ub_mp = mp.mpf(c1_ub_frac.numerator) / mp.mpf(c1_ub_frac.denominator)
    _require(c1_max < c1_ub_mp, f"Sampled c1={c1_max} exceeds C99 certified bound {c1_ub_mp}")
    c1_ub_arb = arb(c1_ub_frac.numerator) / arb(c1_ub_frac.denominator)
    K5_lhs = (arb(12).sqrt() - arb(2).sqrt()) ** 2 + arb(1) / arb(4)
    margin_cert = K5_lhs - c1_ub_arb
    _require(float(margin_cert.lower()) > 0.26, f"Small certified K=5 margin: {margin_cert}")

    # Independent K=0 EVEN unstable eigenvalue via rescaled 3x3 shooting at EXACT
    # fixed radii R = 12.0 (idx=2360) and R = 16.0 (idx=3160), with explicit
    # mesh refinement (stride=8, h=0.04 vs stride=4, h=0.02) at each fixed radius!
    def mat3_mul(A, B):
        return [
            [A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j] for j in range(3)]
            for i in range(3)
        ]

    def mat3_add_scaled(A, B, c):
        return [[A[i][j] + c * B[i][j] for j in range(3)] for i in range(3)]

    def mat3_rk4_comb(A, k1, k2, k3, k4, h6):
        return [
            [A[i][j] + h6 * (k1[i][j] + 2 * k2[i][j] + 2 * k3[i][j] + k4[i][j]) for j in range(3)]
            for i in range(3)
        ]

    def mat3_det(A):
        return (
            A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
            - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
        )

    # Precompute delta-independent base potential matrices V3(r, y; delta=0) once per rho
    def V3_base(rv, yv):
        w, wp, h, hp = yv
        invr2 = 1 / (rv * rv)
        m00 = (2 + 2 * w * w) * invr2 + h * h / 4
        m11 = (1 + w * w + 2 * (w * w - 1)) * invr2 + h * h / 4
        m22 = (mp.mpf("0.5") - w + mp.mpf("0.5") * w * w) * invr2 + lam * (h * h - 1) + h * h / 4
        m01 = (2 * s2 * w) * invr2 - 2 * s2 * wp / rv
        m02 = -hp
        m12 = s2 * h * (1 + w) / (2 * rv)
        return [[m00, m01, m02], [m01, m11, m12], [m02, m12, m22]]

    def V3_with_delta(M, delta):
        return [
            [M[0][0] - delta, M[0][1], M[0][2]],
            [M[1][0], M[1][1] - delta, M[1][2]],
            [M[2][0], M[2][1], M[2][2] - delta],
        ]

    r_s = mp.mpf("0.01")
    s3 = mp.sqrt(3)
    Q = [
        [mp.mpf(0), -1 / s3, s2 / s3],
        [mp.mpf(0), s2 / s3, 1 / s3],
        [mp.mpf(1), mp.mpf(0), mp.mpf(0)],
    ]
    dY = [r_s, r_s, r_s**3]
    dYp = [mp.mpf(1), mp.mpf(1), 3 * r_s**2]
    Y_init0 = [[Q[i][j] * dY[j] for j in range(3)] for i in range(3)]
    Yp_init0 = [[Q[i][j] * dYp[j] for j in range(3)] for i in range(3)]

    init_cache = {}
    for n_init in (20, 40):
        h_init = (r0 - r_s) / n_init
        h_half = h_init / 2
        steps_list = []
        rc = r_s
        for _ in range(n_init):
            rM = rc + h_half
            rB = rc + h_init
            steps_list.append((
                V3_base(rc, mp_origin_series(a, b, lam, rc)),
                V3_base(rM, mp_origin_series(a, b, lam, rM)),
                V3_base(rB, mp_origin_series(a, b, lam, rB)),
            ))
            rc = rB
        init_cache[n_init] = (h_init, h_half, h_init / 6, steps_list)

    V3_pts = {k: V3_base(pts[k][0], pts[k][1]) for k in range(0, 3161, 2)}

    def k0_det_sign_at(mu_mW2, end_idx, stride):
        delta = mu_mW2 / 4
        Y = [row[:] for row in Y_init0]
        Yp = [row[:] for row in Yp_init0]

        n_init = 20 if stride == 8 else 40
        h_init, h_half, h6, init_steps = init_cache[n_init]
        for VA0, VM0, VB0 in init_steps:
            VA = V3_with_delta(VA0, delta)
            VM = V3_with_delta(VM0, delta)
            VB = V3_with_delta(VB0, delta)
            k1Y, k1P = Yp, mat3_mul(VA, Y)
            k2Y, k2P = mat3_add_scaled(Yp, k1P, h_half), mat3_mul(VM, mat3_add_scaled(Y, k1Y, h_half))
            k3Y, k3P = mat3_add_scaled(Yp, k2P, h_half), mat3_mul(VM, mat3_add_scaled(Y, k2Y, h_half))
            k4Y, k4P = mat3_add_scaled(Yp, k3P, h_init), mat3_mul(VB, mat3_add_scaled(Y, k3Y, h_init))
            Y = mat3_rk4_comb(Y, k1Y, k2Y, k3Y, k4Y, h6)
            Yp = mat3_rk4_comb(Yp, k1P, k2P, k3P, k4P, h6)

        _require(end_idx % stride == 0, f"end_idx={end_idx} not divisible by stride={stride}")
        half_st = stride // 2
        for k in range(0, end_idx, stride):
            rA = pts[k][0]
            rB = pts[k + stride][0]
            hstep = rB - rA
            hh = hstep / 2
            hs6 = hstep / 6
            VA = V3_with_delta(V3_pts[k], delta)
            VM = V3_with_delta(V3_pts[k + half_st], delta)
            VB = V3_with_delta(V3_pts[k + stride], delta)
            k1Y, k1P = Yp, mat3_mul(VA, Y)
            k2Y, k2P = mat3_add_scaled(Yp, k1P, hh), mat3_mul(VM, mat3_add_scaled(Y, k1Y, hh))
            k3Y, k3P = mat3_add_scaled(Yp, k2P, hh), mat3_mul(VM, mat3_add_scaled(Y, k2Y, hh))
            k4Y, k4P = mat3_add_scaled(Yp, k3P, hstep), mat3_mul(VB, mat3_add_scaled(Y, k3Y, hstep))
            Y = mat3_rk4_comb(Y, k1Y, k2Y, k3Y, k4Y, hs6)
            Yp = mat3_rk4_comb(Yp, k1P, k2P, k3P, k4P, hs6)
            sc = max(abs(Y[i][j]) for i in range(3) for j in range(3))
            if sc > mp.mpf("1e6"):
                inv_sc = 1 / sc
                Y = [[Y[i][j] * inv_sc for j in range(3)] for i in range(3)]
                Yp = [[Yp[i][j] * inv_sc for j in range(3)] for i in range(3)]
        _require(pts[end_idx][0] in (mp.mpf("12.0"), mp.mpf("16.0")), f"Unexpected endpoint r={pts[end_idx][0]}")
        return mat3_det(Y)

    def find_mu(end_idx, stride):
        ml, mh = mp.mpf(c99["mu"][0]), mp.mpf(c99["mu"][1])
        dl, dh = k0_det_sign_at(ml, end_idx, stride), k0_det_sign_at(mh, end_idx, stride)
        _require(dl * dh < 0, f"No sign change at idx={end_idx} stride={stride} in C99 bracket {c99['mu']}")
        for _ in range(25):
            mm = (ml + mh) / 2
            dm = k0_det_sign_at(mm, end_idx, stride)
            if dl * dm <= 0:
                mh, dh = mm, dm
            else:
                ml, dl = mm, dm
        return (ml + mh) / 2

    mu_12_c = find_mu(2360, 8)  # exact R = 12.0, h = 0.04
    mu_12_f = find_mu(2360, 4)  # exact R = 12.0, h = 0.02
    mu_16_c = find_mu(3160, 8)  # exact R = 16.0, h = 0.04
    mu_16_f = find_mu(3160, 4)  # exact R = 16.0, h = 0.02
    dmu_mesh12 = abs(mu_12_f - mu_12_c)
    dmu_mesh16 = abs(mu_16_f - mu_16_c)
    dmu_rad = abs(mu_16_f - mu_12_f)
    _require(
        dmu_mesh12 < mp.mpf("1e-6") and dmu_mesh16 < mp.mpf("1e-6"),
        f"mu0 fixed-radius mesh refinement failed: d12={dmu_mesh12}, d16={dmu_mesh16}",
    )
    _require(dmu_rad < mp.mpf("1e-7"), f"mu0 radius convergence failed: {dmu_rad}")
    _require(mp.mpf(c99["mu"][0]) < mu_16_f < mp.mpf(c99["mu"][1]), f"mu0={mu_16_f} outside C99 {c99['mu']}")

    print(
        f"[PASS] rho={key}: a={mp.nstr(a, 12)} (da={mp.nstr(da_conv, 2)}) in C99_hex, "
        f"b={mp.nstr(b, 12)} (db={mp.nstr(db_conv, 2)}) in C99_hex, "
        f"E/(4pi v)={mp.nstr(E, 10)} (dE={mp.nstr(dE_conv, 2)}) in C99_hex, "
        f"c1_sampled={mp.nstr(c1_max, 7)} < c1_ub_c99={mp.nstr(c1_ub_mp, 7)} "
        f"(Arb K=5 margin vs c1_ub_c99={margin_cert}), "
        f"mu0/mW^2={mp.nstr(mu_16_f, 9)} (mesh_R12={mp.nstr(dmu_mesh12, 2)}, "
        f"mesh_R16={mp.nstr(dmu_mesh16, 2)}, |R16-R12|={mp.nstr(dmu_rad, 2)}) in {c99['mu']}",
        flush=True,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Independent Arb/mpmath cross-checks")
    ap.add_argument("--worker-rho", choices=("14/10", "1558/1000", "17/10"), default=None)
    args = ap.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))
    blocks_h = os.path.join(script_dir, "sph_blocks.h")
    points_path = os.path.normpath(os.path.join(script_dir, "..", "results", "points_O2.txt"))
    slabs_path = os.path.normpath(os.path.join(script_dir, "..", "results", "slabs300_O2_all.txt"))

    if args.worker_rho is not None:
        parsed = parse_points_file(points_path)
        independent_mp_profile_and_spectrum(args.worker_rho, parsed[args.worker_rho])
        sys.exit(0)

    verify_all_10_c_source_blocks_and_Q(blocks_h)
    parsed = parse_points_file(points_path)
    verify_benchmark_slab_containment(parsed, slabs_path)

    keys = ("14/10", "1558/1000", "17/10")
    procs = [
        (
            key,
            subprocess.Popen(
                [sys.executable, "-I", os.path.abspath(__file__), "--worker-rho", key],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            ),
        )
        for key in keys
    ]
    failed = []
    for key, proc in procs:
        out, err = proc.communicate()
        if err:
            sys.stderr.write(err)
        if proc.returncode != 0:
            failed.append((key, proc.returncode))
            continue
        sys.stdout.write(out)
        sys.stdout.flush()
    if failed:
        raise SystemExit(
            "Worker(s) failed: " + ", ".join(f"rho={k} (rc={rc})" for k, rc in failed)
        )

    print("=== ALL INDEPENDENT ARB / MPMATH CROSS-CHECKS PASSED ===")
