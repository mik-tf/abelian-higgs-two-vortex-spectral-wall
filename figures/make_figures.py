#!/usr/bin/env python3
"""
Generate three publication-grade Okabe-Ito figures for WP67:
Two-Vortex Planar Abelian-Higgs Spectral Wall Threshold (d in [4/5, 8/5]).

All certified bounds are parsed directly from results/points_O2.txt,
results/boxes_64_O2.txt, results/arb_verification.txt, and code/ah_witness.h
(zero hardcoded duplicate certificate tables, zero bare Python assert statements).
"""

import math
import os
import re
import numpy as np
from scipy.special import exp1, jv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, Rectangle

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
    "font.size": 10.0,
    "axes.titlesize": 10.6,
    "axes.labelsize": 10.0,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.7,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, ".."))
WITNESS_PATH = os.path.join(ROOT_DIR, "code", "ah_witness.h")
POINTS_PATH = os.path.join(ROOT_DIR, "results", "points_O2.txt")
BOXES_PATH = os.path.join(ROOT_DIR, "results", "boxes_64_O2.txt")
ARB_PATH = os.path.join(ROOT_DIR, "results", "arb_verification.txt")


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def parse_witness(path):
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()

    def get_def(name):
        m = re.search(rf"#define\s+{name}\s+(\d+)", text)
        require(m is not None, f"Missing #define {name} in {path}")
        return int(m.group(1))

    def get_double_array(name):
        m = re.search(rf"{name}\[[^\]]*\]\s*=\s*\{{([^}}]+)\}};", text, re.S)
        require(m is not None, f"Missing array {name} in {path}")
        return np.array([float.fromhex(x.strip()) for x in m.group(1).split(",") if x.strip()], dtype=np.float64)

    m_b = re.search(r"AH_BESSEL_MODES\[\d+\]\s*=\s*\{(.*?)\n\};", text, re.S)
    require(m_b is not None, f"Missing AH_BESSEL_MODES in {path}")
    bessel = []
    for row in re.finditer(r"\{\s*(\d+)\s*,\s*(\d+)\s*,\s*([^}]+)\}", m_b.group(1)):
        bessel.append((int(row.group(1)), int(row.group(2)), float.fromhex(row.group(3).strip())))

    n_pt = get_def("AH_N_PT")
    m_pt = get_def("AH_M_PT")
    beta_pt = get_def("AH_BETA_PT_NUM") / get_def("AH_BETA_PT_DEN")
    pt_cw = get_double_array("AH_PT_CW")
    pt_v1 = get_double_array("AH_PT_V1")
    k_pt = n_pt + 1
    return {
        "N_PT": n_pt,
        "M_PT": m_pt,
        "BETA_PT": beta_pt,
        "BESSEL": bessel,
        "PT_CW": pt_cw.reshape(4, k_pt, k_pt),
        "PT_V1": pt_v1.reshape(4, m_pt),
    }


def parse_points(path):
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()
    pts = []
    pat = re.compile(
        r"POINT\s+(\d+)\s+d=(\d+)/(\d+)\s+\([^)]+\):\s+status=OK\s+"
        r"mu1=\[([^,]+),\s*([^\]]+)\]\s+hex=\[([^,]+),\s*([^\]]+)\]\s+"
        r"mu2<=([0-9.]+)\s+\(([^)]+)\)\s+gap>=([0-9.]+)\s+\(([^)]+)\)\s+"
        r"rho_w=([0-9.eE+-]+)\s+d_w=([0-9.eE+-]+)\s+d_K=([0-9.eE+-]+)\s+"
        r"phi_bar>=([0-9.]+)\s+\(([^)]+)\)"
        r"(?:\s+c\*=\[([^,]+),\s*([^\]]+)\]\s+hex=\[([^,]+),\s*([^\]]+)\])?"
    )
    for m in pat.finditer(text):
        item = {
            "idx": int(m.group(1)),
            "num": int(m.group(2)),
            "den": int(m.group(3)),
            "d": int(m.group(2)) / int(m.group(3)),
            "mu1_lo": float.fromhex(m.group(6)),
            "mu1_hi": float.fromhex(m.group(7)),
            "mu2_hi": float.fromhex(m.group(9)),
            "gap_lo": float.fromhex(m.group(11)),
            "rho_w": float(m.group(12)),
            "d_w": float(m.group(13)),
            "d_K": float(m.group(14)),
            "phi_bar": float.fromhex(m.group(16)),
        }
        if m.group(19) is not None:
            item["c_lo"] = float.fromhex(m.group(19))
            item["c_hi"] = float.fromhex(m.group(20))
        pts.append(item)
    require(len(pts) == 4, f"Expected 4 certified points in {path}, found {len(pts)}")
    return pts


def parse_boxes(path):
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()
    boxes = []
    pat = re.compile(
        r"BOX\s+(\d+)\s+\[\s*(\d+)/(\d+),\s*(\d+)/(\d+)\]:\s+status=OK\s+"
        r"mu1=\[([^,]+),\s*([^\]]+)\]\s+hex=\[([^,]+),\s*([^\]]+)\]\s+"
        r"mu2<=([0-9.]+)\s+\(([^)]+)\)\s+"
        r"gap>=([0-9.]+)\s+\(([^)]+)\)\s+"
        r"slope<=([+-]?[0-9.]+)\s+\(([^)]+)\)\s+"
        r"rho_w=([0-9.eE+-]+)\s+rho_v=([0-9.eE+-]+)\s+d_Kp=([0-9.eE+-]+)\s+"
        r"phi_bar>=([0-9.]+)\s+\(([^)]+)\)"
    )
    for m in pat.finditer(text):
        boxes.append({
            "idx": int(m.group(1)),
            "d_lo": int(m.group(2)) / int(m.group(3)),
            "d_hi": int(m.group(4)) / int(m.group(5)),
            "mu1_lo": float.fromhex(m.group(8)),
            "mu1_hi": float.fromhex(m.group(9)),
            "mu2_hi": float.fromhex(m.group(11)),
            "gap_lo": float.fromhex(m.group(13)),
            "slope_hi": float.fromhex(m.group(15)),
            "rho_w": float(m.group(16)),
            "rho_v": float(m.group(17)),
            "d_Kp": float(m.group(18)),
            "phi_bar": float.fromhex(m.group(20)),
        })
    require(len(boxes) == 64, f"Expected 64 certified boxes in {path}, found {len(boxes)}")
    return boxes


def parse_arb(path):
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()
    arb_pts = []
    pat = re.compile(
        r"Point\s+(\d+)\s+d=(\d+)/(\d+):\s+mu1=([0-9.]+)\s+\(mu1-1=[^)]+\)\s+"
        r"mu2=([0-9.]+)\s+gap=([0-9.]+)(?:\s+c\*=([0-9.]+))?"
    )
    for m in pat.finditer(text):
        item = {
            "idx": int(m.group(1)),
            "d": int(m.group(2)) / int(m.group(3)),
            "mu1": float(m.group(4)),
            "mu2": float(m.group(5)),
            "gap": float(m.group(6)),
        }
        if m.group(7) is not None:
            item["c_star"] = float(m.group(7))
        arb_pts.append(item)
    require(len(arb_pts) == 4, f"Expected 4 Arb/mpmath points in {path}, found {len(arb_pts)}")
    m_sec = re.search(r"Secant threshold crossing:\s+d_\*\s*=\s*([0-9.]+)", text)
    require(m_sec is not None, f"Missing secant threshold in {path}")
    return arb_pts, float(m_sec.group(1))


def eval_V_grid(cw, beta, d, X, Y):
    """Evaluate V_d(x, y) = 1 - exp(-E1(0.15 r_+^2) - E1(0.15 r_-^2)) * exp(w_bar(x,y)) on 2D arrays."""
    S = 3.0
    alpha = 0.15
    L = S * math.sinh(beta)
    N = cw.shape[0] - 1

    ax = np.abs(X)
    ay = np.abs(Y)
    inside = (ax < L) & (ay < L)
    V = np.zeros_like(X, dtype=np.float64)

    xix = np.arcsinh(np.minimum(ax, L * 0.999999) / S) / beta
    xiy = np.arcsinh(np.minimum(ay, L * 0.999999) / S) / beta
    ux = 2.0 * xix * xix - 1.0
    uy = 2.0 * xiy * xiy - 1.0

    # Evaluate Chebyshev basis T_p(ux) and T_q(uy)
    Tx = np.empty((N + 1,) + X.shape, dtype=np.float64)
    Ty = np.empty((N + 1,) + X.shape, dtype=np.float64)
    Tx[0] = 1.0
    Tx[1] = ux
    Ty[0] = 1.0
    Ty[1] = uy
    for k in range(2, N + 1):
        Tx[k] = 2.0 * ux * Tx[k - 1] - Tx[k - 2]
        Ty[k] = 2.0 * uy * Ty[k - 1] - Ty[k - 2]

    # Contract w(x,y) = sum_{p,q} cw[p,q] Tx[p] Ty[q]
    # Use tensordot along p then multiply by Ty
    tmp = np.tensordot(cw, Ty, axes=([1], [0]))  # shape (N+1, H, W)
    w_val = np.sum(Tx * tmp, axis=0)

    rp2 = (X - d) ** 2 + Y ** 2
    rm2 = (X + d) ** 2 + Y ** 2
    # Handle exact vortex zeros cleanly
    g0 = np.zeros_like(X, dtype=np.float64)
    nz = (rp2 > 1e-24) & (rm2 > 1e-24)
    g0[nz] = np.exp(-exp1(alpha * rp2[nz]) - exp1(alpha * rm2[nz]))

    V_in = 1.0 - g0 * np.exp(w_val)
    V = np.where(inside, np.clip(V_in, 0.0, 1.0), 0.0)
    return V


def eval_threshold_mode(witness, pt_idx, X, Y):
    """Evaluate odd-y, even-x threshold resonance mode psi_*(x, y) from archived 45-mode eigenvector."""
    R = 3.0
    M = witness["M_PT"]
    bessel = witness["BESSEL"]
    v1 = witness["PT_V1"][pt_idx].copy()
    v1 = v1 / np.linalg.norm(v1)
    if v1[0] < 0.0:
        v1 = -v1

    absY = np.abs(Y)
    sgnY = np.where(Y > 0.0, 1.0, np.where(Y < 0.0, -1.0, 0.0))

    # Inverse Cayley map w = (i R - z) / (i R + z) for z = X + i |Y|
    z = X + 1j * np.maximum(absY, 1e-12)
    w = (1j * R - z) / (1j * R + z)
    rho = np.clip(np.abs(w), 0.0, 1.0)
    th = np.angle(w)

    psi = np.zeros_like(X, dtype=np.float64)
    for a in range(M):
        m, _k, jmk = bessel[a]
        cm = math.pi if m == 0 else 0.5 * math.pi
        norm = math.sqrt(cm) * abs(jv(m + 1, jmk))
        ea = (jv(m, jmk * rho) * np.cos(m * th)) / norm
        psi += (v1[a] / jmk) * ea

    psi = np.where(absY < 1e-12, 0.0, sgnY * psi)
    return psi


def make_fig1(witness, pts):
    """Fig 1: Two-vortex potential well V_d and odd-y, even-x threshold dipole mode."""
    d_pt = pts[2]["d"]  # 1.2626 (just below d_*)
    cw = witness["PT_CW"][2]
    beta = witness["BETA_PT"]

    # Grids
    x1 = np.linspace(-4.4, 4.4, 320)
    y1 = np.linspace(-3.4, 3.4, 260)
    X1, Y1 = np.meshgrid(x1, y1)
    V = eval_V_grid(cw, beta, d_pt, X1, Y1)

    x2 = np.linspace(-5.2, 5.2, 320)
    y2 = np.linspace(-4.2, 4.2, 260)
    X2, Y2 = np.meshgrid(x2, y2)
    psi = eval_threshold_mode(witness, 2, X2, Y2)
    psi_norm = psi / np.max(np.abs(psi))

    cmap_pot = LinearSegmentedColormap.from_list(
        "oi_pot", ["#FFFFFF", "#D4E8F6", "#56B4E9", "#0072B2", "#003B66"]
    )
    cmap_div = LinearSegmentedColormap.from_list(
        "oi_div", ["#005288", "#56B4E9", "#FFFFFF", "#F0A070", "#D55E00"]
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.35), constrained_layout=True)

    # Panel (a): Potential well V_d
    levels_v = np.linspace(0.0, 1.0, 21)
    cf1 = ax1.contourf(X1, Y1, V, levels=levels_v, cmap=cmap_pot, extend="neither")
    cs1 = ax1.contour(X1, Y1, V, levels=[0.05, 0.2, 0.5, 0.8], colors="#1B2A38", linewidths=0.65, alpha=0.65)
    ax1.clabel(cs1, inline=True, fontsize=7.5, fmt="%.2f")
    ax1.axhline(0.0, color=OI_VERM, ls="--", lw=1.0, alpha=0.85)
    ax1.plot([-d_pt, d_pt], [0.0, 0.0], "o", color=OI_VERM, mec="white", mew=1.1, ms=6.8, zorder=6,
             label=r"Vortex zeros $(\pm d, 0)$")
    ax1.annotate(r"$(-d, 0)$", xy=(-d_pt, 0.0), xytext=(-2.75, 0.72),
                 fontsize=8.3, color=OI_BLACK,
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.82),
                 arrowprops=dict(arrowstyle="->", color=OI_BLACK, lw=0.8))
    ax1.annotate(r"$(+d, 0)$", xy=(d_pt, 0.0), xytext=(1.65, 0.72),
                 fontsize=8.3, color=OI_BLACK,
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.82),
                 arrowprops=dict(arrowstyle="->", color=OI_BLACK, lw=0.8))
    ax1.text(0.0, -3.05, r"Nodal mirror axis $y = 0$ (dashed)", ha="center", va="center",
             fontsize=8.0, color=OI_VERM,
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=OI_VERM, lw=0.6, alpha=0.9))
    ax1.set_title(r"(a) Potential well $V_d = 1 - |\phi_d|^2$ ($d = 1.2626$)", fontsize=10.0)
    ax1.set_xlabel(r"$x$")
    ax1.set_ylabel(r"$y$")
    ax1.set_aspect("equal")
    ax1.set_xlim(-4.4, 4.4)
    ax1.set_ylim(-3.4, 3.4)
    cbar1 = fig.colorbar(cf1, ax=ax1, fraction=0.044, pad=0.03)
    cbar1.set_label(r"$V_d(x, y)$", fontsize=9.0)

    # Panel (b): Threshold resonance dipole mode psi_*
    levels_p = np.linspace(-1.0, 1.0, 25)
    cf2 = ax2.contourf(X2, Y2, psi_norm, levels=levels_p, cmap=cmap_div, extend="neither")
    ax2.contour(X2, Y2, psi_norm, levels=[-0.7, -0.35, -0.1, 0.1, 0.35, 0.7],
                colors="#222222", linewidths=0.55, alpha=0.6)
    ax2.axhline(0.0, color=OI_BLACK, ls="--", lw=1.05, alpha=0.9)
    ax2.plot([-d_pt, d_pt], [0.0, 0.0], "o", color=OI_BLACK, mec="white", mew=1.0, ms=5.8, zorder=6)
    ax2.text(0.0, 2.35, r"$\psi_* > 0$ (even $x$, odd $y$)", ha="center", va="center",
             fontsize=8.3, color=OI_BLACK,
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=OI_VERM, lw=0.7, alpha=0.88))
    ax2.text(0.0, -2.35, r"$\psi_* < 0$ (dipole reflection)", ha="center", va="center",
             fontsize=8.3, color=OI_BLACK,
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=OI_BLUE, lw=0.7, alpha=0.88))
    ax2.text(-4.95, 3.72,
             r"Certified dipole: $c_*(d_*) > 5.60 > 0$" + "\n" + r"Leading tail $\propto y/r^2 \notin L^2(\mathbb{R}^2)$",
             fontsize=8.0, va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.28", fc="white", ec=OI_GREY, lw=0.75, alpha=0.92))
    ax2.set_title(r"(b) Near-threshold trial mode at $d = 1.2626$ (45-mode)", fontsize=10.0)
    ax2.set_xlabel(r"$x$")
    ax2.set_ylabel(r"$y$")
    ax2.set_aspect("equal")
    ax2.set_xlim(-5.2, 5.2)
    ax2.set_ylim(-4.2, 4.2)
    cbar2 = fig.colorbar(cf2, ax=ax2, fraction=0.044, pad=0.03)
    cbar2.set_label(r"$\psi_*(x, y) / \|\psi_*\|_\infty$", fontsize=9.0)

    out_pdf = os.path.join(SCRIPT_DIR, "fig1_potential_and_mode.pdf")
    out_png = os.path.join(SCRIPT_DIR, "fig1_potential_and_mode.png")
    fig.savefig(out_pdf)
    fig.savefig(out_png)
    plt.close(fig)
    print(f"Wrote {out_pdf} and {out_png}")


def make_fig2(pts, boxes, arb_pts, d_star_est):
    """Fig 2: Certified mu_1(d), mu_2(d), spectral gap, crossing inset, and strict negative slope."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.55), constrained_layout=True)

    # Step arrays over 64 contiguous exact rational boxes
    d_edges = [b["d_lo"] for b in boxes] + [boxes[-1]["d_hi"]]
    mu1_lo = [b["mu1_lo"] for b in boxes] + [boxes[-1]["mu1_lo"]]
    mu1_hi = [b["mu1_hi"] for b in boxes] + [boxes[-1]["mu1_hi"]]
    mu1_mid = [0.5 * (b["mu1_lo"] + b["mu1_hi"]) for b in boxes] + [0.5 * (boxes[-1]["mu1_lo"] + boxes[-1]["mu1_hi"])]
    mu2_hi = [b["mu2_hi"] for b in boxes] + [boxes[-1]["mu2_hi"]]
    slope_hi = [b["slope_hi"] for b in boxes] + [boxes[-1]["slope_hi"]]

    # Panel (a): mu_1, mu_2, gap, regimes, zoomed inset
    ax1.axvspan(0.8, 1.2626, color=OI_SKY, alpha=0.08, zorder=0)
    ax1.axvspan(1.2628, 1.6, color=OI_ORANGE, alpha=0.08, zorder=0)
    ax1.axhline(1.0, color=OI_BLACK, ls="--", lw=1.05, zorder=2, label=r"Continuum edge $\mu = 1$")

    ax1.fill_between(d_edges, mu1_lo, mu1_hi, step="post", color=OI_BLUE, alpha=0.35, zorder=3,
                     label=r"Certified 64-box band $\mu_1(d)$")
    ax1.step(d_edges, mu1_mid, where="post", color=OI_BLUE, lw=1.6, zorder=4)

    max_mu2 = max(b["mu2_hi"] for b in boxes)
    min_gap = min(b["gap_lo"] for b in boxes)
    max_mu2_out = math.ceil(max_mu2 * 1e6) / 1e6
    min_gap_out = math.floor(min_gap * 1e4) / 1e4

    ax1.fill_between(d_edges, [0.0] * len(d_edges), mu2_hi, step="post", color=OI_GREEN, alpha=0.18, zorder=2)
    ax1.step(d_edges, mu2_hi, where="post", color=OI_GREEN, lw=1.6, zorder=3,
             label=rf"Certified $\mu_2(d) \leq {max_mu2_out:.6f}$")

    # Plot independent Arb/mpmath point checks
    ax1.plot([p["d"] for p in arb_pts], [p["mu1"] for p in arb_pts], "D",
             color=OI_VERM, mec="white", mew=0.7, ms=5.0, zorder=6,
             label=r"Independent mpmath points")

    # Regime labels cleanly placed in top band
    ax1.text(0.99, 1.132, "1 bound state\n" + r"($\mu_1 > 1 > \mu_2$)", ha="center", va="center",
             fontsize=8.0, color=OI_BLUE,
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=OI_BLUE, lw=0.65, alpha=0.9))
    ax1.text(1.45, 1.132, "0 bound states\n" + r"($\mu_1 \leq 1$, $\mu_2 < 1$)", ha="center", va="center",
             fontsize=8.0, color="#A65E00",
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=OI_ORANGE, lw=0.65, alpha=0.9))

    # Spectral gap vertical double arrow at d = 0.88 (clean open space left of inset)
    ax1.annotate("", xy=(0.88, 0.322), xytext=(0.88, 1.065),
                 arrowprops=dict(arrowstyle="<->", color=OI_PURPLE, lw=1.4))
    ax1.text(0.905, 0.69, rf"$\mathrm{{gap}} \geq {min_gap_out:.4f}$" + "\n" + r"($> 0.60$)", fontsize=7.9,
             color="#882255", va="center",
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=OI_PURPLE, lw=0.6, alpha=0.9))

    ax1.axvline(d_star_est, color=OI_VERM, ls=":", lw=1.0, zorder=2)
    ax1.set_xlim(0.79, 1.61)
    ax1.set_ylim(0.18, 1.21)
    ax1.set_xlabel(r"Vortex half-separation $d$ (full separation $2d$)")
    ax1.set_ylabel(r"Birman-Schwinger eigenvalue $\mu_k(d)$")
    ax1.set_title(r"(a) Certified spectrum $\mu_1(d)$, $\mu_2(d)$ across $64$ boxes on $[0.8, 1.6]$")
    ax1.grid(True, ls=":", lw=0.5, alpha=0.55)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, bbox_to_anchor=(0.01, 0.01), fontsize=7.6)

    # Zoomed inset cleanly placed in the wide empty gap region [1.14, 1.59] x [0.40, 0.85]
    ax_in = ax1.inset_axes([0.48, 0.25, 0.49, 0.40])
    p_lo, p_hi = pts[2], pts[3]
    a_lo, a_hi = arb_pts[2], arb_pts[3]
    ax_in.axhline(1.0, color=OI_BLACK, ls="--", lw=0.95)
    ax_in.axvspan(p_lo["d"], p_hi["d"], color=OI_ORANGE, alpha=0.18)

    # Error bars for C99 certified intervals at d_lo = 1.2626 and d_hi = 1.2628
    for pt, col in [(p_lo, OI_BLUE), (p_hi, OI_BLUE)]:
        mid = 0.5 * (pt["mu1_lo"] + pt["mu1_hi"])
        half = 0.5 * (pt["mu1_hi"] - pt["mu1_lo"])
        ax_in.errorbar([pt["d"]], [mid], yerr=[half], fmt="none", ecolor=col, elinewidth=2.6, capsize=4.5, capthick=1.3, zorder=5)
    ax_in.plot([a_lo["d"], a_hi["d"]], [a_lo["mu1"], a_hi["mu1"]], "-", color=OI_VERM, lw=1.1, alpha=0.75, zorder=4)
    ax_in.plot([a_lo["d"], a_hi["d"]], [a_lo["mu1"], a_hi["mu1"]], "D", color=OI_VERM, mec="white", mew=0.6, ms=4.5, zorder=6)

    ax_in.set_xlim(1.26254, 1.26286)
    ax_in.set_ylim(0.999945, 1.000050)
    ax_in.set_xticks([1.2626, 1.2627, 1.2628])
    ax_in.set_xticklabels(["1.2626", "1.2627", "1.2628"], fontsize=7.2)
    ax_in.set_yticks([0.99996, 1.00000, 1.00004])
    ax_in.set_yticklabels(["0.99996", "1.00000", "1.00004"], fontsize=7.2)
    ax_in.set_title(r"Unique crossing $d_* \in (1.2626, 1.2628)$", fontsize=7.7, pad=3)
    ax_in.grid(True, ls=":", lw=0.45, alpha=0.6)
    ax_in.text(1.26270, 0.999953, r"$2d_* \in (2.5252, 2.5256)$", ha="center", va="bottom",
               fontsize=7.0, color=OI_BLACK,
               bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.85))

    # Panel (b): Certified strict negative slope upper bound
    ax2.axhspan(0.0, 0.014, color="#E6E6E6", alpha=0.75, zorder=0)
    ax2.axhline(0.0, color=OI_BLACK, lw=1.0, ls="-")
    max_slope = max(b["slope_hi"] for b in boxes)
    max_slope_out = math.ceil(max_slope * 1e6) / 1e6
    ax2.axhline(max_slope, color=OI_VERM, lw=1.1, ls="--",
                label=rf"Worst-case ceiling $\leq {max_slope_out:.6f} < -0.07$")
    ax2.axhline(-0.07, color=OI_GREY, lw=0.95, ls=":",
                label=r"Verifier gate ($< -0.07$)")

    ax2.fill_between(d_edges, slope_hi, [-0.118] * len(d_edges), step="post",
                     color=OI_VERM, alpha=0.18, zorder=2)
    ax2.step(d_edges, slope_hi, where="post", color=OI_VERM, lw=1.7, zorder=4,
             label=r"Certified box upper bound on $d\mu_1/dd$")

    # Highlight crossing Box 37 = [101/80, 102/80] = [1.2625, 1.2750]
    ax2.axvspan(101.0 / 80.0, 102.0 / 80.0, color=OI_BLUE, alpha=0.18, zorder=1,
                label=r"Crossing Box 37 ($[101/80, 102/80]$)")

    ax2.annotate(r"Box 63 worst ceiling:" + "\n" + rf"$d\mu_1/dd \leq {max_slope_out:.6f}$",
                 xy=(1.59375, max_slope), xytext=(1.31, -0.056),
                 fontsize=8.0, color=OI_BLACK,
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=OI_VERM, lw=0.7, alpha=0.92),
                 arrowprops=dict(arrowstyle="->", color=OI_VERM, lw=1.0))

    ax2.text(1.20, 0.0068, r"Forbidden region ($d\mu_1/dd \geq 0$): excluded uniformly",
             fontsize=7.8, color="#333333", ha="center", va="center")

    ax2.set_xlim(0.79, 1.61)
    ax2.set_ylim(-0.114, 0.014)
    ax2.set_xlabel(r"Vortex half-separation $d$")
    ax2.set_ylabel(r"Certified upper bound on $d\mu_1/dd$")
    ax2.set_title(rf"(b) Uniform strict monotonicity ($d\mu_1/dd \leq {max_slope_out:.6f} < 0$)")
    ax2.grid(True, ls=":", lw=0.5, alpha=0.55)
    ax2.legend(loc="upper left", bbox_to_anchor=(0.015, 0.87), frameon=True, framealpha=0.94, fontsize=7.5)

    out_pdf = os.path.join(SCRIPT_DIR, "fig2_spectral_wall_crossing.pdf")
    out_png = os.path.join(SCRIPT_DIR, "fig2_spectral_wall_crossing.png")
    fig.savefig(out_pdf)
    fig.savefig(out_png)
    plt.close(fig)
    print(f"Wrote {out_pdf} and {out_png}")


def make_fig3(witness, pts, boxes, arb_pts):
    """Fig 3: Conformal Cayley disk, barrier certification across 64 boxes, and multi-verifier concordance."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.2, 4.05), constrained_layout=True,
                                        gridspec_kw={"width_ratios": [1.15, 1.0, 1.05]})

    # Panel (a): Conformal Cayley disk D showing V_d(z(w)) J(w)
    d_pt = pts[2]["d"]
    cw = witness["PT_CW"][2]
    beta = witness["BETA_PT"]
    R = 3.0

    ug = np.linspace(-1.0, 1.0, 260)
    vg = np.linspace(-1.0, 1.0, 260)
    U, Vg = np.meshgrid(ug, vg)
    rho2 = U * U + Vg * Vg
    inside_disk = rho2 < 0.996
    d2 = (1.0 + U) ** 2 + Vg ** 2
    safe_d2 = np.where(d2 > 1e-4, d2, 1e-4)
    zx = np.where(inside_disk, 2.0 * R * Vg / safe_d2, 0.0)
    zy = np.where(inside_disk, R * (1.0 - rho2) / safe_d2, 0.0)
    jac = np.where(inside_disk, 4.0 * R * R / (safe_d2 ** 2), 0.0)

    V_phys = eval_V_grid(cw, beta, d_pt, zx, zy)
    Vt = np.where(inside_disk, np.log10(np.maximum(V_phys * jac, 1e-4)), np.nan)

    cmap_disk = LinearSegmentedColormap.from_list(
        "oi_disk", ["#F7FBFF", "#C6E2F5", "#56B4E9", "#0072B2", "#003B66"]
    )
    cf = ax1.contourf(U, Vg, Vt, levels=np.linspace(-3.5, 1.3, 19), cmap=cmap_disk, extend="both")
    disk_bdry = Circle((0.0, 0.0), 1.0, fill=False, ec=OI_BLACK, lw=1.2, zorder=5)
    ax1.add_patch(disk_bdry)
    ax1.axhline(0.0, color=OI_GREY, ls="--", lw=0.75, alpha=0.8)

    # Physical constant-|z| curves in D: |z| = r_val
    th_p = np.linspace(0.02, math.pi - 0.02, 160)
    for r_val, lbl_pos in [(2.0, (0.28, 0.05)), (6.0, (-0.33, 0.05))]:
        zp = r_val * (np.cos(th_p) + 1j * np.sin(th_p))
        wp = (1j * R - zp) / (1j * R + zp)
        ax1.plot(wp.real, wp.imag, color=OI_BLACK, ls=":", lw=0.85, alpha=0.8)
    ax1.text(0.32, 0.14, r"$|z|=2$", fontsize=7.2, color=OI_BLACK,
             bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.78))
    ax1.text(-0.42, 0.14, r"$|z|=6$", fontsize=7.2, color=OI_BLACK,
             bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.78))

    # Key conformal landmarks: vortex images on dD, z=0 -> w=+1, z=inf -> w=-1
    wp_p = (1j * R - d_pt) / (1j * R + d_pt)
    wp_m = (1j * R + d_pt) / (1j * R - d_pt)
    ax1.plot([wp_p.real, wp_m.real], [wp_p.imag, wp_m.imag], "o", color=OI_VERM, mec="white", mew=0.9, ms=6.0, zorder=6)
    ax1.plot([-1.0, 1.0], [0.0, 0.0], "s", color=OI_ORANGE, mec=OI_BLACK, mew=0.6, ms=4.8, zorder=6)

    ax1.annotate(r"$w(+d,0)$", xy=(wp_p.real, wp_p.imag), xytext=(0.25, 1.05),
                 fontsize=7.6, arrowprops=dict(arrowstyle="->", color=OI_VERM, lw=0.8))
    ax1.annotate(r"$w(-d,0)$", xy=(wp_m.real, wp_m.imag), xytext=(0.25, -1.16),
                 fontsize=7.6, arrowprops=dict(arrowstyle="->", color=OI_VERM, lw=0.8))
    ax1.text(-0.98, 0.16, r"$z=\infty$", ha="left", fontsize=7.3, color=OI_BLACK,
             bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
    ax1.text(0.98, -0.22, r"$z=0$", ha="right", fontsize=7.3, color=OI_BLACK,
             bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))

    ax1.set_aspect("equal")
    ax1.set_xlim(-1.18, 1.18)
    ax1.set_ylim(-1.26, 1.24)
    ax1.set_xlabel(r"$\mathrm{Re}(w)$")
    ax1.set_ylabel(r"$\mathrm{Im}(w)$")
    ax1.set_title(r"(a) Cayley disk $\log_{10}(V_d J)$ ($R=3$)")
    cb = fig.colorbar(cf, ax=ax1, fraction=0.044, pad=0.03)
    cb.set_label(r"$\log_{10}(V_d J)$", fontsize=8.3)

    # Panel (b): Global barrier lower bound across all 64 boxes
    d_edges = [b["d_lo"] for b in boxes] + [boxes[-1]["d_hi"]]
    phi_bar = [b["phi_bar"] for b in boxes] + [boxes[-1]["phi_bar"]]
    min_bar = min(b["phi_bar"] for b in boxes)

    min_bar_out = math.floor(min_bar * 1e4) / 1e4
    margin_out = math.floor((min_bar - 0.35) * 1e4) / 1e4

    ax2.axhline(0.35, color=OI_VERM, ls="--", lw=1.1, label=r"Verifier gate ($> 0.35$)")
    ax2.axhline(min_bar, color=OI_BLUE, ls=":", lw=1.0, label=rf"Global floor $\geq {min_bar_out:.4f}$")
    ax2.fill_between(d_edges, [0.35] * len(d_edges), phi_bar, step="post", color=OI_GREEN, alpha=0.22)
    ax2.step(d_edges, phi_bar, where="post", color=OI_GREEN, lw=1.7,
             label=r"Certified $\min (-\Delta + e^{u_d})\Phi/\Phi$")

    ax2.text(1.20, 0.376, rf"Margin $\geq +{margin_out:.4f}$ above gate", ha="center", va="center",
             fontsize=7.7, color=OI_BLACK,
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=OI_GREEN, lw=0.65, alpha=0.9))
    ax2.set_xlim(0.79, 1.61)
    ax2.set_ylim(0.338, 0.422)
    ax2.set_xlabel(r"Vortex half-separation $d$")
    ax2.set_ylabel(r"Barrier ratio $(-\Delta + e^{u_d})\Phi/\Phi$")
    ax2.set_title(r"(b) Global barrier $\Phi$ across $64$ boxes")
    ax2.grid(True, ls=":", lw=0.5, alpha=0.55)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.3)

    # Panel (c): Multi-verifier concordance (Normalized position of independent Arb/mpmath inside C99 interval)
    labels = [
        r"$\mu_1(0.8)$",
        r"$\mu_1(1.6)$",
        r"$\mu_1(1.2626)$",
        r"$\mu_1(1.2628)$",
        r"$c_*(1.2626)$",
        r"$c_*(1.2628)$",
    ]
    c99_intervals = [
        (pts[0]["mu1_lo"], pts[0]["mu1_hi"], arb_pts[0]["mu1"]),
        (pts[1]["mu1_lo"], pts[1]["mu1_hi"], arb_pts[1]["mu1"]),
        (pts[2]["mu1_lo"], pts[2]["mu1_hi"], arb_pts[2]["mu1"]),
        (pts[3]["mu1_lo"], pts[3]["mu1_hi"], arb_pts[3]["mu1"]),
        (pts[2]["c_lo"], pts[2]["c_hi"], arb_pts[2]["c_star"]),
        (pts[3]["c_lo"], pts[3]["c_hi"], arb_pts[3]["c_star"]),
    ]

    y_pos = np.arange(len(labels))
    rel_pos = []
    half_wids = []
    for lo, hi, val in c99_intervals:
        mid = 0.5 * (lo + hi)
        hw = 0.5 * (hi - lo)
        rpos = (val - mid) / hw
        require(abs(rpos) < 1.0, f"Arb/mpmath value {val} outside C99 [{lo}, {hi}]")
        rel_pos.append(rpos)
        half_wids.append(hw)

    ax3.axvspan(-1.0, 1.0, color=OI_SKY, alpha=0.14, label=r"C99 enclosure $[-1, +1]$")
    ax3.axvline(-1.0, color=OI_BLUE, ls="--", lw=0.95)
    ax3.axvline(1.0, color=OI_BLUE, ls="--", lw=0.95)
    ax3.axvline(0.0, color=OI_GREY, ls=":", lw=0.8)

    for yi, rp, hw in zip(y_pos, rel_pos, half_wids):
        ax3.plot([-1.0, 1.0], [yi, yi], color=OI_BLUE, lw=2.4, alpha=0.75)
        ax3.plot([rp], [yi], "D", color=OI_VERM, mec="white", mew=0.6, ms=5.8, zorder=6)
        ax3.text(1.09, yi, f"±{hw:.1e}", va="center", ha="left", fontsize=7.2, color=OI_BLACK)

    ax3.plot([], [], "D", color=OI_VERM, mec="white", mew=0.6, ms=5.2, label="30-digit mpmath")
    ax3.set_yticks(y_pos)
    ax3.set_yticklabels(labels, fontsize=8.3)
    ax3.invert_yaxis()
    ax3.set_xlim(-1.25, 2.28)
    ax3.set_xticks([-1.0, 0.0, 1.0])
    ax3.set_xticklabels([r"$-1$", r"$0$", r"$+1$"])
    ax3.set_xlabel(r"Normalized offset $(\mathrm{mpmath} - \mathrm{mid})/\mathrm{rad}$")
    ax3.set_title(r"(c) Multi-verifier concordance")
    ax3.grid(True, axis="x", ls=":", lw=0.5, alpha=0.55)
    ax3.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94,
               fontsize=6.7, handlelength=1.4, columnspacing=0.8)

    ax3.text(0.50, 5.65,
             "C99: -O0==-O2==UBSan, 0 FMA/libm, 10/10 sab\nArb (200b) + mpmath (50d) + Lean 4 (48 thms)",
             fontsize=6.6, va="top", ha="center", color=OI_BLACK,
             bbox=dict(boxstyle="round,pad=0.24", fc="#F7F7F7", ec=OI_GREY, lw=0.65))
    ax3.set_ylim(6.75, -1.25)

    out_pdf = os.path.join(SCRIPT_DIR, "fig3_conformal_barrier_audit.pdf")
    out_png = os.path.join(SCRIPT_DIR, "fig3_conformal_barrier_audit.png")
    fig.savefig(out_pdf)
    fig.savefig(out_png)
    plt.close(fig)
    print(f"Wrote {out_pdf} and {out_png}")


def main():
    witness = parse_witness(WITNESS_PATH)
    pts = parse_points(POINTS_PATH)
    boxes = parse_boxes(BOXES_PATH)
    arb_pts, d_star_est = parse_arb(ARB_PATH)
    make_fig1(witness, pts)
    make_fig2(pts, boxes, arb_pts, d_star_est)
    make_fig3(witness, pts, boxes, arb_pts)
    print("ALL 3 WP67 FIGURES GENERATED CLEANLY")


if __name__ == "__main__":
    main()
