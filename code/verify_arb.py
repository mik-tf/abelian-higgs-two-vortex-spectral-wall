#!/usr/bin/env python3
"""
verify_arb.py

Independent arbitrary-precision FLINT/Arb (200-bit rigorous ball arithmetic) and
mpmath (50-digit) cross-check for WP67 (Two-Vortex Planar Abelian-Higgs
Spectral Wall Threshold).

Focused independent spot audit from code/ah_witness.h (not a replacement for the
global C99 interval certifier ah_cert.c):
  1. Rigorous 200-bit FLINT/Arb checks of:
       - the a priori tail inequality (1 - e^{-t0})/t0 > 0.85^2,
       - three vortex-core modified-Bessel barrier ratios (-Delta Phi)/Phi > 0.40
         at (d, 0) for d in {4/5, 12626/10000, 8/5},
       - 2D Taubes PDE residuals |-Delta w_bar + g_0 e^{w_bar} - 1 + s_0| across
         8 x 8 = 64 interior sample points and Dirichlet boundary accuracy
         |w_bar| on dOmega_L (< 1e-12) at the 4 exact rational points
         d in {4/5, 8/5, 12626/10000, 12628/10000}.
  2. Independent 50-digit mpmath check of the 46 listed Bessel-Dirichlet
     zeros j_{m,k} (M_BOX = 18, M_PT = 45 + next) and strict ordering.
  3. Independent 30-digit mpmath Gauss-Legendre finite-dimensional (M_PT = 45)
     conformal-disk spectral projections at the 4 rational points (mu_1, mu_2,
     gap), endpoint vertical dipole moments at 12626/10000 and 12628/10000, and
     one local secant crossing and slope estimate across [12626/10000, 12628/10000].
     Does not check a global barrier, polynomial barrier bound, uniform
     derivative over [4/5, 8/5], or exact crossing-point dipole.
"""

import math
import os
import re
import sys
import flint
from flint import arb, ctx
import mpmath as mp

ctx.dps = 60
mp.mp.dps = 50

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
WITNESS_PATH = os.path.join(SCRIPT_DIR, "ah_witness.h")


def parse_witness(path):
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()

    def get_def(name):
        m = re.search(rf"#define\s+{name}\s+(\d+)", text)
        if not m:
            raise RuntimeError(f"Missing #define {name}")
        return int(m.group(1))

    def get_int_array(name):
        m = re.search(rf"{name}\[[^\]]*\]\s*=\s*\{{([^}}]+)\}};", text)
        if not m:
            raise RuntimeError(f"Missing array {name}")
        return [int(x.strip()) for x in m.group(1).split(",") if x.strip()]

    def get_double_array(name):
        m = re.search(rf"{name}\[[^\]]*\]\s*=\s*\{{([^}}]+)\}};", text, re.S)
        if not m:
            raise RuntimeError(f"Missing array {name}")
        return [float.fromhex(x.strip()) for x in m.group(1).split(",") if x.strip()]

    def get_bessel_modes():
        m = re.search(r"AH_BESSEL_MODES\[\d+\]\s*=\s*\{(.*?)\n\};", text, re.S)
        if not m:
            raise RuntimeError("Missing AH_BESSEL_MODES")
        modes = []
        for row in re.finditer(r"\{\s*(\d+)\s*,\s*(\d+)\s*,\s*([^}]+)\}", m.group(1)):
            modes.append((int(row.group(1)), int(row.group(2)), float.fromhex(row.group(3).strip())))
        return modes

    return {
        "N_PTS": get_def("AH_N_PTS"),
        "N_PT": get_def("AH_N_PT"),
        "M_PT": get_def("AH_M_PT"),
        "N_BOXES": get_def("AH_N_BOXES"),
        "N_BOX": get_def("AH_N_BOX"),
        "M_BOX": get_def("AH_M_BOX"),
        "BETA_PT": (get_def("AH_BETA_PT_NUM"), get_def("AH_BETA_PT_DEN")),
        "BETA_BOX": (get_def("AH_BETA_BOX_NUM"), get_def("AH_BETA_BOX_DEN")),
        "PT_NUM": get_int_array("AH_PT_NUM"),
        "PT_DEN": get_int_array("AH_PT_DEN"),
        "BESSEL": get_bessel_modes(),
        "PT_CW": get_double_array("AH_PT_CW"),
        "PT_V1": get_double_array("AH_PT_V1"),
    }


def arb_E1_exp_neg(t):
    """Rigorous 200-bit FLINT/Arb enclosure of g(t) = exp(-E1(t)) for t >= 0."""
    if t == 0:
        return arb(0)
    # In python-flint, t.gamma_upper(s) computes Gamma(s, t), so E1(t) = Gamma(0, t)
    e1 = t.gamma_upper(arb(0))
    return (-e1).exp()


def cheb_diff_1d_even_arb(N, c_in):
    """Exact 1D Chebyshev first and second derivatives for even polynomial sum c_p T_{2p}."""
    M = 2 * N
    b = [arb(0)] * (M + 3)
    d = [arb(0)] * (M + 3)
    for k in range(M - 1, -1, -1):
        a_next = c_in[(k + 1) // 2] if (k + 1) % 2 == 0 else arb(0)
        val = b[k + 2] + arb(2 * (k + 1)) * a_next
        if k == 0:
            val = val / arb(2)
        b[k] = val
    for k in range(M - 2, -1, -1):
        val = d[k + 2] + arb(2 * (k + 1)) * b[k + 1]
        if k == 0:
            val = val / arb(2)
        d[k] = val
    return [b[2 * p + 1] for p in range(N)], [d[2 * p] for p in range(N)]


def build_cheb_2d_arb(N, cw_floats):
    K = N + 1
    c = [[arb(cw_floats[p * K + q]) for q in range(K)] for p in range(K)]
    cx = [[arb(0)] * K for _ in range(N)]
    cxx = [[arb(0)] * K for _ in range(N)]
    cy = [[arb(0)] * N for _ in range(K)]
    cyy = [[arb(0)] * N for _ in range(K)]
    for q in range(K):
        bo, de = cheb_diff_1d_even_arb(N, [c[p][q] for p in range(K)])
        for p in range(N):
            cx[p][q] = bo[p]
            cxx[p][q] = de[p]
    for p in range(K):
        bo, de = cheb_diff_1d_even_arb(N, [c[p][q] for q in range(K)])
        for q in range(N):
            cy[p][q] = bo[q]
            cyy[p][q] = de[q]
    return c, cx, cxx, cy, cyy


def eval_w_and_lap_arb(N, mats, S, beta, tx, ty):
    c, cx, cxx, cy, cyy = mats
    K = N + 1
    # Evaluate cos(k * tx), cos(k * ty)
    ct_x = [(arb(k) * tx).cos() for k in range(2 * N + 1)]
    ct_y = [(arb(k) * ty).cos() for k in range(2 * N + 1)]

    def eval_mat(A, np_len, nq_len, odd_p, odd_q):
        tot = arb(0)
        for p in range(np_len):
            kp = 2 * p + 1 if odd_p else 2 * p
            row_s = arb(0)
            for q in range(nq_len):
                lq = 2 * q + 1 if odd_q else 2 * q
                row_s += A[p][q] * ct_y[lq]
            tot += ct_x[kp] * row_s
        return tot

    w = eval_mat(c, K, K, False, False)
    wx = eval_mat(cx, N, K, True, False)
    wxx = eval_mat(cxx, N, K, False, False)
    wy = eval_mat(cy, K, N, False, True)
    wyy = eval_mat(cyy, K, N, False, False)

    xix, xiy = tx.cos(), ty.cos()
    x = S * (beta * xix).sinh()
    y = S * (beta * xiy).sinh()
    chx, shx = (beta * xix).cosh(), (beta * xix).sinh()
    chy, shy = (beta * xiy).cosh(), (beta * xiy).sinh()
    invJx2 = arb(1) / ((S * beta * chx) ** 2)
    invJy2 = arb(1) / ((S * beta * chy) ** 2)
    drx = beta * (shx / chx) * invJx2
    dry = beta * (shy / chy) * invJy2
    lap = (wxx * invJx2 - wx * drx) + (wyy * invJy2 - wy * dry)
    return x, y, w, lap


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def verify_apriori_and_barriers_arb():
    print("=== [1] RIGOROUS 200-BIT FLINT/ARB A PRIORI & BARRIER CHECKS ===")
    rmin = arb(32) / arb(5)
    t0 = -arb(2) * (rmin ** 2 / (rmin ** 2 + arb(9))).log()
    lhs = (arb(1) - (-t0).exp()) / t0
    g2 = (arb(17) / arb(20)) ** 2
    require(lhs > g2, f"A priori tail inequality failed: {lhs} vs {g2}")
    print(f"  A priori t0 = {t0.str(12, radius=True)}")
    print(f"  (1 - e^-t0)/t0 = {lhs.str(12, radius=True)} > 0.85^2 = 0.7225 [PASS]")

    # Verify global barrier ratio at vortex core (x=d, y=0) for Phi = K0(0.7 s_+) + K0(0.7 s_-)
    gam = arb(7) / arb(10)
    a2 = arb(25) / arb(4)
    for d_num, d_den in [(4, 5), (12626, 10000), (8, 5)]:
        d = arb(d_num) / arb(d_den)
        # At (d, 0): r_+ = 0, s_+ = 2.5, r_- = 2 d, s_- = sqrt(4 d^2 + 6.25), phi2 = 0
        sp = a2.sqrt()
        sm = (arb(4) * d * d + a2).sqrt()
        up, um = gam * sp, gam * sm
        k0p, k1p = up.bessel_k(arb(0)), up.bessel_k(arb(1))
        k0m, k1m = um.bessel_k(arb(0)), um.bessel_k(arb(1))
        qp = arb(2) * gam * (a2 / (sp ** 3)) * (k1p / k0p)
        qm = -gam * gam * (arb(4) * d * d / (arb(4) * d * d + a2)) + arb(2) * gam * (a2 / (sm ** 3)) * (k1m / k0m)
        rat = (qp * k0p + qm * k0m) / (k0p + k0m)
        require(rat > arb("0.40"), f"Barrier ratio too small at vortex core d={d_num}/{d_den}: {rat}")
        print(f"  Vortex-core (-Delta Phi)/Phi at d={d_num}/{d_den}: {rat.str(10, radius=True)} > 0.40 [PASS]")


def verify_bessel_mpmath(w):
    print("\n=== [2] INDEPENDENT 50-DIGIT MPMATH BESSEL-DIRICHLET SPECTRUM ===")
    modes = w["BESSEL"]
    prev_z = mp.mpf(0)
    max_err = mp.mpf(0)
    zeros_mp = []
    for idx, (m, k, j_hex) in enumerate(modes):
        z = mp.besseljzero(m, k)
        err = abs(z - mp.mpf(j_hex))
        if err > max_err:
            max_err = err
        require(err < mp.mpf("1e-13"), f"Bessel zero mismatch at ({m},{k}): {err}")
        require(z > prev_z, f"Bessel ordering violated at idx={idx}")
        prev_z = z
        zeros_mp.append((m, k, z))
    lam_box = zeros_mp[w["M_BOX"]][2] ** 2
    lam_pt = zeros_mp[w["M_PT"]][2] ** 2
    print(f"  All {len(modes)} Bessel zeros (M_BOX={w['M_BOX']}, M_PT={w['M_PT']} + next) verified: max |err| = {mp.nstr(max_err, 4)} [PASS]")
    print(f"  Lam_next(M_BOX={w['M_BOX']}) = {mp.nstr(lam_box, 12)}, Lam_next(M_PT={w['M_PT']}) = {mp.nstr(lam_pt, 12)}")
    return zeros_mp


def verify_pde_residuals_arb(w):
    print("\n=== [3] RIGOROUS 200-BIT FLINT/ARB 2D TAUBES PDE RESIDUAL & BOUNDARY AUDIT ===")
    N = w["N_PT"]
    K = N + 1
    S = arb(3)
    beta = arb(w["BETA_PT"][0]) / arb(w["BETA_PT"][1])
    alpha = arb(3) / arb(20)
    hp = arb.pi() / arb(2)

    # Sample 8 x 8 = 64 non-collocation interior points across [0, pi/2]^2
    thetas = [hp * arb(2 * i + 1) / arb(16) for i in range(8)]
    mats_all = []
    for p in range(w["N_PTS"]):
        d = arb(w["PT_NUM"][p]) / arb(w["PT_DEN"][p])
        cw = w["PT_CW"][p * K * K : (p + 1) * K * K]
        mats = build_cheb_2d_arb(N, cw)
        mats_all.append(mats)

        # Exact boundary check on x=L and y=L
        c = mats[0]
        bx = sum(abs(sum(c[i][j] for i in range(K))) for j in range(K))
        by = sum(abs(sum(c[i][j] for j in range(K))) for i in range(K))
        bdry = max(bx, by)
        require(bdry < arb("1e-12"), f"Boundary too large on pt {p}: {bdry}")

        max_res = arb(0)
        for tx in thetas:
            for ty in thetas:
                x, y, wv, lap = eval_w_and_lap_arb(N, mats, S, beta, tx, ty)
                rp2 = (x - d) ** 2 + y ** 2
                rm2 = (x + d) ** 2 + y ** 2
                g0 = arb_E1_exp_neg(alpha * rp2) * arb_E1_exp_neg(alpha * rm2)
                s0 = arb(4) * alpha * ((-alpha * rp2).exp() + (-alpha * rm2).exp())
                res = abs(-lap + g0 * wv.exp() - arb(1) + s0)
                if res > max_res:
                    max_res = res
        require(max_res < arb("1e-9"), f"PDE residual too large on pt {p}: {max_res}")
        print(f"  Point {p} d={w['PT_NUM'][p]}/{w['PT_DEN'][p]}: max |R_w| (64 pts) = {max_res.str(6, radius=True)}, "
              f"|w_bar|_dOmega <= {bdry.str(6, radius=True)} [PASS]")
    return mats_all


def verify_spectrum_mpmath(w, zeros_mp):
    print("\n=== [4] INDEPENDENT HIGH-PRECISION CONFORMAL-DISK SPECTRAL CROSS-CHECK ===")
    # Use 30-digit mpmath Gauss-Legendre quadrature on conformal disk D with M = M_PT = 45
    mp.mp.dps = 30
    N = w["N_PT"]
    K = N + 1
    M = w["M_PT"]
    S = mp.mpf(3)
    beta = mp.mpf(w["BETA_PT"][0]) / mp.mpf(w["BETA_PT"][1])
    L = S * mp.sinh(beta)
    alpha = mp.mpf("0.15")
    R_conf = mp.mpf(3)

    # Precompute 64-point Gauss-Legendre on [0, 1] for rho and 64-point midpoint on [0, pi] for theta
    Nr, Nt = 64, 64
    gl_x, gl_w = mp.gauss_quadrature(Nr, "legendre")
    r_nodes = [mp.mpf("0.5") * (x + 1) for x in gl_x]
    r_wts = [mp.mpf("0.5") * wt for wt in gl_w]
    th_nodes = [(mp.mpf(it) + mp.mpf("0.5")) * mp.pi / Nt for it in range(Nt)]
    dth = mp.pi / Nt

    # Precompute orthonormal Bessel basis E[a][ir][it]
    norms = []
    jr_tab = []
    cm_tab = {}
    for a in range(M):
        m, k, jmk = zeros_mp[a]
        norm = mp.sqrt(mp.pi if m == 0 else mp.pi / 2) * abs(mp.besselj(m + 1, jmk))
        norms.append(norm)
        jr_tab.append([mp.besselj(m, jmk * rho) / norm for rho in r_nodes])
        if m not in cm_tab:
            cm_tab[m] = [mp.cos(m * th) for th in th_nodes]

    # Precompute conformal coordinates (zx, zy) and Jacobian on grid
    grid = []
    for ir, rho in enumerate(r_nodes):
        row = []
        for it, th in enumerate(th_nodes):
            u = rho * mp.cos(th)
            v = rho * mp.sin(th)
            d2 = 1 + 2 * u + rho * rho
            zx = 2 * R_conf * v / d2
            zy = R_conf * (1 - rho * rho) / d2
            jac = 4 * R_conf * R_conf / (d2 * d2)
            wt = 2 * dth * rho * r_wts[ir]
            row.append((zx, zy, jac, wt))
        grid.append(row)

    def eval_V_mp(cw_mp, d_mp, zx, zy):
        ax, ay = abs(zx), abs(zy)
        if ax >= L or ay >= L:
            return mp.mpf(0)
        xix = mp.asinh(ax / S) / beta
        xiy = mp.asinh(ay / S) / beta
        ux = 2 * xix * xix - 1
        uy = 2 * xiy * xiy - 1
        Tx = [mp.mpf(1), ux]
        Ty = [mp.mpf(1), uy]
        for _ in range(2, N + 1):
            Tx.append(2 * ux * Tx[-1] - Tx[-2])
            Ty.append(2 * uy * Ty[-1] - Ty[-2])
        wv = mp.mpf(0)
        for p in range(K):
            s = mp.mpf(0)
            row_c = cw_mp[p]
            for q in range(K):
                s += row_c[q] * Ty[q]
            wv += s * Tx[p]
        rp2 = (zx - d_mp) ** 2 + zy ** 2
        rm2 = (zx + d_mp) ** 2 + zy ** 2
        g0 = mp.exp(-mp.e1(alpha * rp2) - mp.e1(alpha * rm2))
        val = 1 - g0 * mp.exp(wv)
        return val if val > 0 else mp.mpf(0)

    mu1_vals = []
    for p in range(w["N_PTS"]):
        d_mp = mp.mpf(w["PT_NUM"][p]) / mp.mpf(w["PT_DEN"][p])
        cw_raw = w["PT_CW"][p * K * K : (p + 1) * K * K]
        cw_mp = [[mp.mpf(cw_raw[i * K + j]) for j in range(K)] for i in range(K)]

        # Evaluate Vt and compute Fourier cosine transforms along theta
        m_max = max(zeros_mp[a][0] for a in range(M))
        cos_n = [[mp.cos(n * th) for th in th_nodes] for n in range(2 * m_max + 1)]
        V1_hat = [[mp.mpf(0)] * Nr for _ in range(2 * m_max + 1)]
        dip_hat = [[mp.mpf(0)] * Nr for _ in range(m_max + 1)]

        for ir in range(Nr):
            for it in range(Nt):
                zx, zy, jac, wt = grid[ir][it]
                vt = eval_V_mp(cw_mp, d_mp, zx, zy) * jac
                w_th = dth * vt
                for n in range(2 * m_max + 1):
                    V1_hat[n][ir] += w_th * cos_n[n][it]
                if p >= 2:
                    w_dip = 2 * dth * zy * vt
                    for n in range(m_max + 1):
                        dip_hat[n][ir] += w_dip * cos_n[n][it]

        # Build M x M matrix K11
        K11 = mp.matrix(M, M)
        for a in range(M):
            ma, _, ja = zeros_mp[a]
            for b in range(a, M):
                mb, _, jb = zeros_mp[b]
                md, ms = abs(ma - mb), ma + mb
                s = mp.mpf(0)
                for ir in range(Nr):
                    s += r_nodes[ir] * r_wts[ir] * jr_tab[a][ir] * jr_tab[b][ir] * (V1_hat[md][ir] + V1_hat[ms][ir])
                val = s / (ja * jb)
                K11[a, b] = val
                K11[b, a] = val

        evals, evecs = mp.eigsy(K11)
        mu1 = evals[M - 1]
        mu2 = evals[M - 2]
        mu1_vals.append((d_mp, mu1, mu2))

        dip_str = ""
        if p >= 2:
            v1 = [evecs[a, M - 1] for a in range(M)]
            if v1[0] < 0:
                v1 = [-x for x in v1]
            c_star = mp.mpf(0)
            for a in range(M):
                ma, _, ja = zeros_mp[a]
                ba = sum(r_nodes[ir] * r_wts[ir] * jr_tab[a][ir] * dip_hat[ma][ir] for ir in range(Nr))
                c_star += ba * (v1[a] / ja)
            require(c_star > mp.mpf("0.5"), f"Dipole c_* too small: {c_star}")
            dip_str = f" c*={mp.nstr(c_star, 10)}"

        print(f"  Point {p} d={w['PT_NUM'][p]}/{w['PT_DEN'][p]}: mu1={mp.nstr(mu1, 13)} "
              f"(mu1-1={mp.nstr(mu1 - 1, 5)}) mu2={mp.nstr(mu2, 8)} gap={mp.nstr(mu1 - mu2, 8)}{dip_str} [PASS]")

    # Verify strict sign change at endpoints and tight threshold bracket
    require(mu1_vals[0][1] > 1, "mu1(0.8) <= 1")
    require(mu1_vals[1][1] < 1, "mu1(1.6) >= 1")
    require(mu1_vals[2][1] > 1, "mu1(1.2626) <= 1")
    require(mu1_vals[3][1] < 1, "mu1(1.2628) >= 1")
    require(all(x[2] < 1 for x in mu1_vals), "mu2 >= 1")

    # Secant estimate of d_* and local slope at d_*
    d_lo, m_lo, _ = mu1_vals[2]
    d_hi, m_hi, _ = mu1_vals[3]
    slope_loc = (m_hi - m_lo) / (d_hi - d_lo)
    d_star_est = d_lo + (1 - m_lo) / slope_loc
    print(f"  Secant threshold crossing: d_* = {mp.nstr(d_star_est, 12)} (2 d_* = {mp.nstr(2 * d_star_est, 12)})")
    print(f"  Local secant slope (endpoints 12626/10000, 12628/10000): {mp.nstr(slope_loc, 8)} (< -0.15)")
    require(d_lo < d_star_est < d_hi, "d_* outside tight bracket")
    require(slope_loc < mp.mpf("-0.15"), "Local slope not strongly negative")


def main():
    w = parse_witness(WITNESS_PATH)
    verify_apriori_and_barriers_arb()
    zeros_mp = verify_bessel_mpmath(w)
    verify_pde_residuals_arb(w)
    verify_spectrum_mpmath(w, zeros_mp)
    print("\nALL INDEPENDENT FLINT/ARB AND MPMATH SPOT CHECKS PASSED")


if __name__ == "__main__":
    main()
