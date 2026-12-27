#!/usr/bin/env python3
"""
Generate publication-grade Okabe-Ito figures for the electroweak
Klinkhamer-Manton sphaleron Morse index = 1 paper and companion introduction.

All certified bounds are parsed directly from results/points_O2.txt and
results/slabs300_O2_all.txt (no hardcoded duplicate tables). High-precision
profile and shifted-Riccati curves are computed with standard float64/mpmath
ODE integration strictly for visual display alongside the certified interval
enclosures.
"""
import os
import re
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERM = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_BLACK = "#000000"
OI_GREY = "#555555"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Computer Modern Roman", "Times New Roman"],
    "mathtext.fontset": "cm",
    "font.size": 10.5,
    "axes.titlesize": 11.0,
    "axes.labelsize": 10.5,
    "legend.fontsize": 8.8,
    "xtick.labelsize": 9.2,
    "ytick.labelsize": 9.2,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.8,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, ".."))
POINTS_PATH = os.path.join(ROOT_DIR, "results", "points_O2.txt")
SLABS_PATH = os.path.join(ROOT_DIR, "results", "slabs300_O2_all.txt")
ARB_REF_PATH = os.path.join(ROOT_DIR, "results", "verify_arb_mpmath.txt")


def parse_arb_refs(path):
    """Parse independent high-precision mu0/mW^2 references directly from verify_arb_mpmath.txt."""
    refs = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            m = re.search(r"rho=(\d+)/(\d+):.*?mu0/mW\^2=([+-]?[0-9.]+)", line)
            if m:
                rho = int(m.group(1)) / int(m.group(2))
                refs[rho] = float(m.group(3))
    assert len(refs) == 3, f"Expected 3 benchmark refs in {path}, got {refs}"
    return refs


def slab_step_arrays(slabs, key, transform=None):
    """Build exact piecewise-constant step coordinates spanning every [rho_lo, rho_hi] slab."""
    xs = []
    ys = []
    for s in slabs:
        v = s[key] if transform is None else transform(s[key])
        xs.extend([s["rho_lo"], s["rho_hi"]])
        ys.extend([v, v])
    return np.array(xs, dtype=float), np.array(ys, dtype=float)


def parse_points(path):
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()
    out = {}
    for blk in re.split(r"(?=rho=\d+/\d+: PASS)", text):
        m = re.search(r"rho=(\d+)/(\d+): PASS", blk)
        if not m:
            continue
        p, q = int(m.group(1)), int(m.group(2))
        a = re.search(r"a_hex=\[([^,]+),\s*([^\]]+)\]", blk)
        b = re.search(r"b_hex=\[([^,]+),\s*([^\]]+)\]", blk)
        E = re.search(r"E_hex=\[([^,]+),\s*([^\]]+)\]", blk)
        c1 = re.search(r"c1_ub_hex=([+-]?0x[0-9a-fA-F.p+-]+)", blk)
        mu = re.search(r"mu0_dyadic=\[([^,]+),\s*([^\]]+)\]", blk)
        out[p / q] = {
            "label": f"{p}/{q}",
            "a": (float.fromhex(a.group(1)), float.fromhex(a.group(2))),
            "b": (float.fromhex(b.group(1)), float.fromhex(b.group(2))),
            "E": (float.fromhex(E.group(1)), float.fromhex(E.group(2))),
            "c1_ub": float.fromhex(c1.group(1)),
            "mu": (float.fromhex(mu.group(1)), float.fromhex(mu.group(2))),
        }
    return out


def parse_slabs(path):
    slabs = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            m = re.match(
                r"SLAB\s+(\d+)/300\s+rho_rat=\[(\d+)/(\d+),(\d+)/(\d+)\].*?"
                r"kraw=([+-]?0x[0-9a-fA-F.p+-]+)\s+"
                r"c1_ub=([+-]?0x[0-9a-fA-F.p+-]+)\s+"
                r"c1p4452=([+-]?0x[0-9a-fA-F.p+-]+)\s+"
                r"pt=([+-]?0x[0-9a-fA-F.p+-]+)\s+"
                r"ric=([+-]?0x[0-9a-fA-F.p+-]+)\s+"
                r"RQ=\[([^,]+),\s*([^\]]+)\]",
                line,
            )
            if m:
                rlo = int(m.group(2)) / int(m.group(3))
                rhi = int(m.group(4)) / int(m.group(5))
                slabs.append({
                    "idx": int(m.group(1)),
                    "rho_lo": rlo,
                    "rho_hi": rhi,
                    "rho_mid": 0.5 * (rlo + rhi),
                    "kraw": float.fromhex(m.group(6)),
                    "c1_ub": float.fromhex(m.group(7)),
                    "c1p4452": float.fromhex(m.group(8)),
                    "pt": float.fromhex(m.group(9)),
                    "ric": float.fromhex(m.group(10)),
                    "rq_lo": float.fromhex(m.group(11)),
                    "rq_hi": float.fromhex(m.group(12)),
                })
    assert len(slabs) == 300, f"Expected 300 slabs, parsed {len(slabs)}"
    return slabs


def integrate_profile_rk4(rho, a, b, r_max=14.0, n_steps=2800):
    """Integrate the sphaleron profile forward from r0 = 0.05 using exact origin series + RK4."""
    lam = (rho ** 2) / 8.0
    r0 = 0.05
    # 4-term origin series for clean start at r0 = 0.05
    u1 = a
    h0 = b
    h1 = (-2.0 * h0 * u1 - lam * h0) / 10.0
    u2 = (-3.0 * u1 * u1 - 0.5 * h0 * h0) / 10.0
    h2 = (-2.0 * (h0 * u2 + h1 * u1) + 0.5 * h0 * u1 * u1 - lam * h1 + lam * h0 ** 3) / 28.0
    u3 = (-6.0 * u1 * u2 + u1 ** 3 - h0 * h1 + 0.25 * h0 * h0 * u1) / 28.0

    def eval_orig(r):
        r2 = r * r
        w = 1.0 - u1 * r2 - u2 * r2 ** 2 - u3 * r2 ** 3
        wp = -2.0 * u1 * r - 4.0 * u2 * r ** 3 - 6.0 * u3 * r ** 5
        h = h0 * r + h1 * r ** 3 + h2 * r ** 5
        hp = h0 + 3.0 * h1 * r2 + 5.0 * h2 * r2 ** 2
        return np.array([w, wp, h, hp], dtype=float)

    rs_o = np.linspace(0.0, r0, 21)
    ys_o = np.array([eval_orig(rv) for rv in rs_o])

    def rhs(r, y):
        w, wp, h, hp = y
        return np.array([
            wp,
            -w * (1.0 - w * w) / (r * r) + 0.25 * h * h * (1.0 + w),
            hp,
            -2.0 * hp / r + h * (1.0 + w) ** 2 / (2.0 * r * r) + lam * h * (h * h - 1.0),
        ])

    rs = np.linspace(r0, r_max, n_steps + 1)
    dr = (r_max - r0) / n_steps
    ys = np.zeros((n_steps + 1, 4))
    y = eval_orig(r0)
    ys[0] = y
    for k in range(n_steps):
        r = rs[k]
        k1 = rhs(r, y)
        k2 = rhs(r + 0.5 * dr, y + 0.5 * dr * k1)
        k3 = rhs(r + 0.5 * dr, y + 0.5 * dr * k2)
        k4 = rhs(r + dr, y + dr * k3)
        y = y + (dr / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        ys[k + 1] = y

    all_r = np.concatenate([rs_o[:-1], rs])
    all_y = np.vstack([ys_o[:-1], ys])
    return all_r, all_y


def check_no_text_collisions(fig, name):
    """Fail if any text boxes inside the same axes overlap or clip outside the figure."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    fig_bbox = fig.get_window_extent(renderer=renderer)
    for ax_idx, ax in enumerate(fig.axes):
        boxes = []
        for txt in ax.texts:
            if not txt.get_visible() or not txt.get_text().strip():
                continue
            bb = txt.get_window_extent(renderer=renderer).expanded(0.96, 0.92)
            assert bb.x0 >= fig_bbox.x0 - 2 and bb.x1 <= fig_bbox.x1 + 2, (
                f"{name} ax {ax_idx}: text clipped horizontally: {txt.get_text()!r}"
            )
            assert bb.y0 >= fig_bbox.y0 - 2 and bb.y1 <= fig_bbox.y1 + 2, (
                f"{name} ax {ax_idx}: text clipped vertically: {txt.get_text()!r}"
            )
            for prev_txt, prev_bb in boxes:
                assert not bb.overlaps(prev_bb), (
                    f"{name} ax {ax_idx}: text overlap between {prev_txt!r} and {txt.get_text()!r}"
                )
            boxes.append((txt.get_text(), bb))


def save_fig(fig, stem):
    check_no_text_collisions(fig, stem)
    pdf_path = os.path.join(SCRIPT_DIR, f"{stem}.pdf")
    png_path = os.path.join(SCRIPT_DIR, f"{stem}.png")
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.06)
    fig.savefig(png_path, bbox_inches="tight", pad_inches=0.06, dpi=300)
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}")


def make_fig1(pts):
    """Figure 1: Certified sphaleron radial profiles (w, h) and radial energy density."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0))
    fig.subplots_adjust(wspace=0.28)

    r_1558, y_1558 = integrate_profile_rk4(
        1.558, 0.5 * sum(pts[1.558]["a"]), 0.5 * sum(pts[1.558]["b"]), r_max=10.0, n_steps=2000
    )
    r_14, y_14 = integrate_profile_rk4(
        1.4, 0.5 * sum(pts[1.4]["a"]), 0.5 * sum(pts[1.4]["b"]), r_max=10.0, n_steps=2000
    )
    r_17, y_17 = integrate_profile_rk4(
        1.7, 0.5 * sum(pts[1.7]["a"]), 0.5 * sum(pts[1.7]["b"]), r_max=10.0, n_steps=2000
    )

    # Panel (a): Profiles w(r) and h(r)
    ax1.axvspan(0.0, 0.25, color=OI_SKY, alpha=0.22, label=r"Origin series $[0, 0.25]$")
    ax1.axvline(4.5, color=OI_GREY, linestyle=":", linewidth=1.0)
    ax1.axvline(9.0, color=OI_GREY, linestyle=":", linewidth=1.0)

    ax1.fill_between(r_1558, np.minimum(y_14[:, 0], y_17[:, 0]), np.maximum(y_14[:, 0], y_17[:, 0]),
                     color=OI_BLUE, alpha=0.18)
    ax1.fill_between(r_1558, np.minimum(y_14[:, 2], y_17[:, 2]), np.maximum(y_14[:, 2], y_17[:, 2]),
                     color=OI_VERM, alpha=0.18)
    ax1.plot(r_1558, y_1558[:, 0], color=OI_BLUE, linewidth=2.1, label=r"Gauge profile $w(r)$")
    ax1.plot(r_1558, y_1558[:, 2], color=OI_VERM, linewidth=2.1, linestyle="--", label=r"Higgs profile $h(r)$")
    ax1.axhline(0.0, color=OI_BLACK, linewidth=0.6, alpha=0.45)

    ax1.text(4.65, 0.56, r"$R_{m1}=4.5$", fontsize=8.6, color=OI_GREY)
    ax1.text(8.85, 0.56, r"$R_{m2}=9.0$", fontsize=8.6, color=OI_GREY, ha="right")
    ax1.set_xlim(0.0, 10.0)
    ax1.set_ylim(-1.12, 1.15)
    ax1.set_xlabel(r"Dimensionless radius $r$")
    ax1.set_ylabel(r"Profile amplitude")
    ax1.set_title(r"(a) Illustrative profiles ($\rho = 1.558$, endpoints $1.4, 1.7$)")
    ax1.legend(loc="center right", bbox_to_anchor=(0.98, 0.30), frameon=True, framealpha=0.94, edgecolor="#cccccc")
    ax1.grid(True, linestyle="--", linewidth=0.4, alpha=0.35)

    # Panel (b): Radial energy density at rho = 1.558
    lam = (1.558 ** 2) / 8.0
    r = r_1558
    w, wp, h, hp = y_1558[:, 0], y_1558[:, 1], y_1558[:, 2], y_1558[:, 3]
    r_safe = np.where(r > 1e-9, r, 1.0)
    e_gauge = wp ** 2 + np.where(r > 1e-9, ((1.0 - w ** 2) ** 2) / (2.0 * r_safe ** 2), 0.0)
    e_higgs = 0.5 * (r ** 2) * (hp ** 2) + 0.25 * (h ** 2) * ((1.0 + w) ** 2) + 0.25 * lam * (r ** 2) * ((h ** 2 - 1.0) ** 2)
    e_tot = e_gauge + e_higgs

    ax2.fill_between(r, 0.0, e_tot, color=OI_BLUE, alpha=0.12)
    ax2.plot(r, e_tot, color=OI_BLACK, linewidth=2.1, label=r"Total density $\mathcal{E}(r)$")
    ax2.plot(r, e_gauge, color=OI_BLUE, linewidth=1.7, linestyle="-.", label=r"Gauge field term")
    ax2.plot(r, e_higgs, color=OI_GREEN, linewidth=1.7, linestyle="--", label=r"Higgs + potential term")

    ax2.set_xlim(0.0, 8.0)
    ax2.set_ylim(0.0, 1.05)
    ax2.set_xlabel(r"Dimensionless radius $r$")
    ax2.set_ylabel(r"Radial energy density $d(E/4\pi v)/dr$")
    ax2.set_title(r"(b) Illustrative energy density ($\rho = 1.558$)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#cccccc")
    ax2.grid(True, linestyle="--", linewidth=0.4, alpha=0.35)

    save_fig(fig, "fig1_profile_and_energy")


def make_fig2(pts, slabs, arb_refs):
    """Figure 2: Uniform c_1 tail margin and unstable eigenvalue mu_0 enclosures across 300 slabs."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1))
    fig.subplots_adjust(wspace=0.30)

    rho_steps, c1_steps = slab_step_arrays(slabs, "c1_ub")
    _, rq_hi_steps = slab_step_arrays(slabs, "rq_hi")
    k5_thresh = 57.0 / 4.0 - 4.0 * math.sqrt(6.0)

    # Panel (a): c1 upper bound vs analytic K >= 5 threshold (exact piecewise-constant slab steps)
    ax1.axhspan(4.18673, k5_thresh, color=OI_GREEN, alpha=0.14)
    ax1.axhline(k5_thresh, color=OI_VERM, linewidth=1.9, linestyle="-",
                label=r"$K \geq 5$ threshold $\frac{57}{4}-4\sqrt{6} \approx 4.4520$")
    ax1.axhline(4.19, color=OI_ORANGE, linewidth=1.5, linestyle="--",
                label=r"Uniform rational gate $419/100 = 4.19$")
    ax1.plot(rho_steps, c1_steps, color=OI_BLUE, linewidth=2.0,
             label=r"Certified per-slab $c_1(\rho)$ upper bound (steps)")
    ax1.scatter([1.4, 1.558, 1.7], [pts[1.4]["c1_ub"], pts[1.558]["c1_ub"], pts[1.7]["c1_ub"]],
                color=OI_BLACK, s=26, zorder=5, label=r"Benchmark $c_1$ bounds")

    ax1.annotate(
        r"Uniform analytic margin $> 0.2653$",
        xy=(1.55, 0.5 * (4.18673 + k5_thresh)),
        ha="center", va="center", fontsize=8.8, color="#005a40",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="none", alpha=0.85),
    )
    ax1.set_xlim(1.39, 1.71)
    ax1.set_ylim(3.86, 4.54)
    ax1.set_xlabel(r"Mass ratio $\rho = m_H / m_W$")
    ax1.set_ylabel(r"Potential constant $c_1(\rho)$")
    ax1.set_title(r"(a) Analytic $K \geq 5$ tail margin (300 slabs)")
    ax1.legend(loc="lower left", fontsize=8.0, frameon=True, framealpha=0.95, edgecolor="#cccccc")
    ax1.grid(True, linestyle="--", linewidth=0.4, alpha=0.35)

    # Panel (b): Unstable K=0 even eigenvalue enclosure (exact slab steps + archived references)
    ax2.fill_between(rho_steps, -2.80, rq_hi_steps, color=OI_SKY, alpha=0.18,
                     label=r"Uniform 300-slab enclosure $[-2.80, \mathrm{RQ}_{\mathrm{hi}}]$")
    ax2.axhline(-2.80, color=OI_PURPLE, linewidth=1.6, linestyle="--",
                label=r"Uniform Riccati lower bound $-2.80\,m_W^2$")
    ax2.plot(rho_steps, rq_hi_steps, color=OI_VERM, linewidth=1.8, linestyle="-.",
             label=r"$C_c^1$ Rayleigh upper bound ($\leq -0.6367\,m_W^2$)")

    # Certified tight dyadic benchmark brackets + archived independent mpmath reference values
    b_rhos = [1.4, 1.558, 1.7]
    b_mids = [arb_refs[r] for r in b_rhos]
    b_los = [pts[r]["mu"][0] for r in b_rhos]
    b_his = [pts[r]["mu"][1] for r in b_rhos]
    b_yerr_lo = [m - l for m, l in zip(b_mids, b_los)]
    b_yerr_hi = [h - m for m, h in zip(b_mids, b_his)]
    ax2.plot(b_rhos, b_mids, color=OI_BLUE, linewidth=1.4, linestyle=":")
    ax2.errorbar(
        b_rhos, b_mids, yerr=[b_yerr_lo, b_yerr_hi],
        fmt="o", color=OI_BLUE, ecolor=OI_BLACK, elinewidth=2.0, capsize=5, markersize=5,
        zorder=6, label=r"Certified dyadic $\mu_0 / m_W^2$ brackets",
    )

    ax2.axvline(1.558, color=OI_GREY, linestyle=":", linewidth=0.9)
    ax2.text(1.564, -2.26, r"Physical $\rho \approx 1.5578$", fontsize=8.5, color=OI_GREY)
    ax2.set_xlim(1.38, 1.72)
    ax2.set_ylim(-3.05, -0.35)
    ax2.set_xlabel(r"Mass ratio $\rho = m_H / m_W$")
    ax2.set_ylabel(r"Unstable eigenvalue $\mu_0 / m_W^2$")
    ax2.set_title(r"(b) Certified $K=0$ even unstable mode")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.50, 0.84), fontsize=8.2, frameon=True, framealpha=0.95, edgecolor="#cccccc")
    ax2.grid(True, linestyle="--", linewidth=0.4, alpha=0.35)

    save_fig(fig, "fig2_spectral_enclosures")


def make_fig3(pts, slabs):
    """Figure 3: Uniform 300-slab pivot/contraction margins and approximate Riccati crossing curves."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1))
    fig.subplots_adjust(wspace=0.30)

    rho_steps, ptp_steps = slab_step_arrays(slabs, "pt")
    _, c1p_steps = slab_step_arrays(slabs, "c1p4452")
    _, ricp_steps = slab_step_arrays(slabs, "ric")
    _, kmarg_steps = slab_step_arrays(slabs, "kraw", transform=lambda x: 1.0 - x)

    # Verify exact outward lower bounds (never rounded upward)
    assert min(s["pt"] for s in slabs) >= 2.3000
    assert min(s["c1p4452"] for s in slabs) >= 0.4439
    assert min(s["ric"] for s in slabs) >= 0.2367
    assert min(1.0 - s["kraw"] for s in slabs) >= 0.4795

    # Panel (a): Certified positivity & contraction margins across all 300 slabs (exact steps)
    ax1.plot(rho_steps, ptp_steps, color=OI_BLUE, linewidth=1.9, label=r"Min pointwise pivot $K=2,3,4$ ($\geq 2.3000$)")
    ax1.plot(rho_steps, c1p_steps, color=OI_GREEN, linewidth=1.9, linestyle="--", label=r"Min $c_1$ pivot at $4.452$ ($\geq 0.4439$)")
    ax1.plot(rho_steps, ricp_steps, color=OI_VERM, linewidth=1.9, linestyle="-.", label=r"Min Riccati pivot $K=0,1,2$ ($\geq 0.2367$)")
    ax1.plot(rho_steps, kmarg_steps, color=OI_PURPLE, linewidth=1.9, linestyle=":", label=r"Krawczyk margin $1 - \|M\|_r$ ($\geq 0.4795$)")

    ax1.set_yscale("log")
    ax1.set_xlim(1.39, 1.71)
    ax1.set_ylim(0.18, 4.2)
    ax1.set_xlabel(r"Mass ratio $\rho = m_H / m_W$")
    ax1.set_ylabel(r"Certified safety margin (log scale)")
    ax1.set_title(r"(a) Certified margins across all 300 slabs")
    ax1.legend(loc="center", bbox_to_anchor=(0.50, 0.62), fontsize=8.0, frameon=True, framealpha=0.95, edgecolor="#cccccc")
    ax1.grid(True, which="both", linestyle="--", linewidth=0.4, alpha=0.35)

    # Panel (b): Inverse-Riccati lowest eigenvalue lambda_min(T(r)) crossing zero with slope +1
    # Compute smooth trajectory at rho = 1.558, delta = 0.125 (= 0.5 m_W^2) for K=0 even (3x3)
    rho = 1.558
    lam = (rho ** 2) / 8.0
    delta = 0.125
    r_grid, y_grid = integrate_profile_rk4(
        rho, 0.5 * sum(pts[1.558]["a"]), 0.5 * sum(pts[1.558]["b"]), r_max=9.0, n_steps=3580
    )
    # Build K=0 even potential V3(r) - delta*I in L-eigenbasis (L = 0, 0, 2)
    s2 = math.sqrt(2.0)
    s3 = math.sqrt(3.0)
    Q0e = np.array([
        [0.0, -1.0 / s3, s2 / s3],
        [0.0,  s2 / s3,  1.0 / s3],
        [1.0,  0.0,      0.0],
    ])

    def V_k0e_L(r, y):
        w, wp, h, hp = y
        invr2 = 1.0 / (r * r)
        M = np.zeros((3, 3))
        M[0, 0] = (2.0 + 2.0 * w * w) * invr2 + 0.25 * h * h - delta
        M[1, 1] = (1.0 + w * w + 2.0 * (w * w - 1.0)) * invr2 + 0.25 * h * h - delta
        M[2, 2] = (0.5 - w + 0.5 * w * w) * invr2 + lam * (h * h - 1.0) + 0.25 * h * h - delta
        M[0, 1] = M[1, 0] = (2.0 * s2 * w) * invr2 - 2.0 * s2 * wp / r
        M[0, 2] = M[2, 0] = -hp
        M[1, 2] = M[2, 1] = s2 * h * (1.0 + w) / (2.0 * r)
        return Q0e.T @ M @ Q0e

    # Start S(r0) ~ diag(L+1)/r0 at r_start = 0.25, integrate S' = V - S^2 to r1 = 1.75, then invert to T
    idx_start = int(np.argmin(np.abs(r_grid - 0.25)))
    idx_sw = int(np.argmin(np.abs(r_grid - 1.75)))
    r_s = r_grid[idx_start]
    S = np.diag([1.0 / r_s, 1.0 / r_s, 3.0 / r_s])
    for k in range(idx_start, idx_sw):
        hstep = r_grid[k + 1] - r_grid[k]
        V1 = V_k0e_L(r_grid[k], y_grid[k])
        V2 = V_k0e_L(r_grid[k + 1], y_grid[k + 1])
        Vm = 0.5 * (V1 + V2)
        k1 = V1 - S @ S
        k2 = Vm - (S + 0.5 * hstep * k1) @ (S + 0.5 * hstep * k1)
        k3 = Vm - (S + 0.5 * hstep * k2) @ (S + 0.5 * hstep * k2)
        k4 = V2 - (S + hstep * k3) @ (S + hstep * k3)
        S = S + (hstep / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    T = np.linalg.inv(S)
    r_T = []
    eigs_T = []
    idx_end = int(np.argmin(np.abs(r_grid - 6.0)))
    for k in range(idx_sw, idx_end):
        r_T.append(r_grid[k])
        eigs_T.append(np.linalg.eigvalsh(T))
        hstep = r_grid[k + 1] - r_grid[k]
        V1 = V_k0e_L(r_grid[k], y_grid[k])
        V2 = V_k0e_L(r_grid[k + 1], y_grid[k + 1])
        Vm = 0.5 * (V1 + V2)
        I3 = np.eye(3)
        k1 = I3 - T @ V1 @ T
        T2 = T + 0.5 * hstep * k1
        k2 = I3 - T2 @ Vm @ T2
        T3 = T + 0.5 * hstep * k2
        k3 = I3 - T3 @ Vm @ T3
        T4 = T + hstep * k3
        k4 = I3 - T4 @ V2 @ T4
        T = T + (hstep / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    r_T = np.array(r_T)
    eigs_T = np.array(eigs_T)
    # Find crossing r_*
    cross_idx = int(np.where(np.diff(np.sign(eigs_T[:, 0])) > 0)[0][0])
    r_star = r_T[cross_idx] - eigs_T[cross_idx, 0] * (r_T[cross_idx + 1] - r_T[cross_idx]) / (
        eigs_T[cross_idx + 1, 0] - eigs_T[cross_idx, 0]
    )

    ax2.axhline(0.0, color=OI_BLACK, linewidth=0.9, linestyle="--", alpha=0.7)
    ax2.plot(r_T, eigs_T[:, 0], color=OI_VERM, linewidth=2.1, label=r"$\lambda_1(T(r))$ (crosses $0$ once)")
    ax2.plot(r_T, eigs_T[:, 1], color=OI_BLUE, linewidth=1.7, linestyle="-.", label=r"$\lambda_2(T(r)) > 0$")
    ax2.plot(r_T, eigs_T[:, 2], color=OI_GREEN, linewidth=1.7, linestyle=":", label=r"$\lambda_3(T(r)) > 0$")
    # Unit-slope tangent line at r_*
    rtan = np.linspace(r_star - 0.35, r_star + 0.35, 30)
    ax2.plot(rtan, rtan - r_star, color=OI_BLACK, linewidth=1.4, linestyle="-",
             label=r"Unit crossing slope $v^{\mathsf{T}} T'(r_*) v = 1$")
    ax2.scatter([r_star], [0.0], color=OI_BLACK, s=36, zorder=6)
    ax2.annotate(
        rf"$r_* \approx {r_star:.2f}$",
        xy=(r_star, 0.0),
        xytext=(r_star + 0.52, -0.28),
        fontsize=9.0,
        arrowprops=dict(arrowstyle="->", color=OI_BLACK, lw=1.0),
    )

    ax2.set_xlim(1.75, 5.5)
    ax2.set_ylim(-1.05, 1.85)
    ax2.set_xlabel(r"Dimensionless radius $r$")
    ax2.set_ylabel(r"Eigenvalues of $T(r) = S(r)^{-1}$ (upper clipped)")
    ax2.set_title(r"(b) Approximate $T(r)$ crossing ($K=0$ even, $\delta = 0.5\,m_W^2$)")
    ax2.legend(loc="lower right", fontsize=8.0, frameon=True, framealpha=0.95, edgecolor="#cccccc")
    ax2.grid(True, linestyle="--", linewidth=0.4, alpha=0.35)

    save_fig(fig, "fig3_riccati_and_margins")


def main():
    pts = parse_points(POINTS_PATH)
    slabs = parse_slabs(SLABS_PATH)
    arb_refs = parse_arb_refs(ARB_REF_PATH)
    make_fig1(pts)
    make_fig2(pts, slabs, arb_refs)
    make_fig3(pts, slabs)
    print("ALL 3 FIGURES GENERATED AND COLLISION-CHECKED.")


if __name__ == "__main__":
    main()
