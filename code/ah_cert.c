/* ah_cert.c
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * certified proof engine for WP67 (Two-Vortex Planar Abelian-Higgs Spectral
 * Wall Threshold, GitHub #67).
 *
 * Certifies across d in [4/5, 8/5] = [0.8, 1.6]:
 *   1. Exact global a priori Taubes subsolution + exponential exterior decay
 *      + explicit global analytic barrier Phi(x,y) = K0(0.7 s_+) + K0(0.7 s_-).
 *   2. Certified 2D Taubes PDE solutions w_d and parametric derivatives dw_d/dd
 *      on Omega_L with 1-step exterior bootstrap and Ladyzhenskaya L^2(D)
 *      conformal perturbation bounds.
 *   3. Exact conformal Cayley map z = i R (1-w)/(1+w) + certified Bessel-Dirichlet
 *      spectrum completeness + separable Taylor-2 quadrature + Schur-complement
 *      Cholesky SPD enclosures + rank-1 deflation + Davis-Kahan slope bounds:
 *        - mu_1(4/5) > 1 > mu_1(8/5),
 *        - mu_1(d_lo) > 1 > mu_1(d_hi) (tight threshold bracket [1.2626, 1.2628]),
 *        - mu_2(d) < 1 and spectral gap mu_1(d) - mu_2(d) >= 0.60 on [0.8, 1.6],
 *        - strict negative slope d(mu_1)/dd < -0.07 < 0 uniformly on [0.8, 1.6],
 *        - simple dipole threshold resonance at d_* with certified c_* > 0.
 *   4. Paired 10-mutant reason-specific sabotage suite (zero bare asserts).
 */

#include "ah_interval.h"
#include "ah_witness.h"

/* ==================== Explicit Machine-Checked Status Codes ==================== */

typedef enum {
    AH_OK = 0,
    AH_ERR_BAD_FP,
    AH_ERR_APRIORI_TAIL,
    AH_ERR_BESSEL_COMPLETENESS,
    AH_ERR_RESIDUAL,
    AH_ERR_BARRIER,
    AH_ERR_CHOLESKY_MU1,
    AH_ERR_CHOLESKY_MU2,
    AH_ERR_SIGN_LO,
    AH_ERR_SIGN_HI,
    AH_ERR_GAP,
    AH_ERR_SLOPE,
    AH_ERR_COVER_GAP,
    AH_ERR_DIPOLE
} AHStatus;

static const char *ah_status_name(AHStatus s) {
    switch (s) {
        case AH_OK:                      return "OK";
        case AH_ERR_BAD_FP:              return "BAD_FP";
        case AH_ERR_APRIORI_TAIL:        return "APRIORI_TAIL";
        case AH_ERR_BESSEL_COMPLETENESS: return "BESSEL_COMPLETENESS";
        case AH_ERR_RESIDUAL:            return "RESIDUAL";
        case AH_ERR_BARRIER:             return "BARRIER";
        case AH_ERR_CHOLESKY_MU1:        return "CHOLESKY_MU1";
        case AH_ERR_CHOLESKY_MU2:        return "CHOLESKY_MU2";
        case AH_ERR_SIGN_LO:             return "SIGN_LO";
        case AH_ERR_SIGN_HI:             return "SIGN_HI";
        case AH_ERR_GAP:                 return "GAP";
        case AH_ERR_SLOPE:               return "SLOPE";
        case AH_ERR_COVER_GAP:           return "COVER_GAP";
        case AH_ERR_DIPOLE:              return "DIPOLE";
        default:                         return "UNKNOWN";
    }
}

/* ==================== Strict Outward-Rounded Decimal Formatting ==================== */
/* Formats binary64 x to 'digits' decimal places (1 <= digits <= 9, |x| < 1e4)
 * strictly rounded DOWN (fmt_lo: printed <= x) or strictly rounded UP (fmt_hi: printed >= x),
 * verified against exact interval scaling by 10^digits with zero libm calls.
 */
static void fmt_dec_scaled(char *buf, size_t n, int64_t q, int64_t scale, int digits) {
    int neg = 0;
    uint64_t uq;
    if (q < 0) {
        neg = 1;
        uq = (uint64_t)(-(q + 1)) + 1u;
    } else {
        uq = (uint64_t)q;
    }
    uint64_t ip = uq / (uint64_t)scale;
    uint64_t fp = uq % (uint64_t)scale;
    if (neg) snprintf(buf, n, "-%llu.%0*llu", (unsigned long long)ip, digits, (unsigned long long)fp);
    else     snprintf(buf, n, "%llu.%0*llu",  (unsigned long long)ip, digits, (unsigned long long)fp);
}

static void fmt_lo(char *buf, size_t n, double x, int digits) {
    int64_t scale = 1;
    int k;
    for (k = 0; k < digits; k++) scale *= 10;
    double lo_prod = ilo(imul(ipt(x), ipt((double)scale)));
    int64_t q = (int64_t)lo_prod;
    while ((double)q > lo_prod) q--;
    while ((double)(q + 1) <= lo_prod) q++;
    fmt_dec_scaled(buf, n, q, scale, digits);
}

static void fmt_hi(char *buf, size_t n, double x, int digits) {
    int64_t scale = 1;
    int k;
    for (k = 0; k < digits; k++) scale *= 10;
    double hi_prod = ihi(imul(ipt(x), ipt((double)scale)));
    int64_t q = (int64_t)hi_prod;
    while ((double)q < hi_prod) q++;
    while ((double)(q - 1) >= hi_prod) q--;
    fmt_dec_scaled(buf, n, q, scale, digits);
}

/* ==================== Certified Bessel-Dirichlet Spectrum ==================== */

#define AH_MAX_N    50
#define AH_MAX_K    (AH_MAX_N + 1)
#define AH_MAX_M    48
#define AH_MAX_NMAX 44

typedef struct {
    int M;
    int m[AH_MAX_M];
    int k[AH_MAX_M];
    int m_max;
    I jmk[AH_MAX_M];
    I norm[AH_MAX_M];
    I lam_next;
} AHBesselSpec;

static AHStatus certify_bessel_spec(int M, int sabotage_drop_mode, AHBesselSpec *sp) {
    int i, m;
    if (M > AH_MAX_M) return AH_ERR_BESSEL_COMPLETENESS;
    sp->M = M;
    sp->m_max = 0;

    /* 1. Certify each candidate zero j_{m,k} (all M+1 roots) via IVT sign change + strict derivative nonzero */
    I j_all[AH_MAX_M + 1];
    double nb_lo[AH_MAX_M + 1], nb_hi[AH_MAX_M + 1];
    int m_all[AH_MAX_M + 1];
    for (i = 0; i <= M; i++) {
        int mm = AH_BESSEL_MODES[i].m;
        double ja = AH_BESSEL_MODES[i].j_approx;
        double eps = 1e-11;
        double a0 = ilo(isub(ipt(ja), ipt(eps)));
        double b0 = ihi(iadd(ipt(ja), ipt(eps)));
        I fa = ibessel_J(mm, ipt(a0));
        I fb = ibessel_J(mm, ipt(b0));
        if (!ineg_s(imul(fa, fb))) {
            eps = 1e-5;
            a0 = ilo(isub(ipt(ja), ipt(eps)));
            b0 = ihi(iadd(ipt(ja), ipt(eps)));
            fa = ibessel_J(mm, ipt(a0));
            fb = ibessel_J(mm, ipt(b0));
            if (!ineg_s(imul(fa, fb))) return AH_ERR_BESSEL_COMPLETENESS;
        }
        double lo = a0, hi = b0;
        int it;
        for (it = 0; it < 40; it++) {
            double mid = imid(iiv(lo, hi));
            if (!(mid > lo && mid < hi)) break;
            I fm = ibessel_J(mm, ipt(mid));
            if (ineg_s(imul(fa, fm))) {
                hi = mid; fb = fm;
            } else if (ineg_s(imul(fm, fb))) {
                lo = mid; fa = fm;
            } else {
                /* mid is inside the machine-precision zero band: shrink both sides inward */
                int shrunk = 0;
                double q1 = imid(iiv(lo, mid));
                I f1 = ibessel_J(mm, ipt(q1));
                if (ineg_s(imul(f1, fb))) { lo = q1; fa = f1; shrunk = 1; }
                double q3 = imid(iiv(mid, hi));
                I f3 = ibessel_J(mm, ipt(q3));
                if (ineg_s(imul(fa, f3))) { hi = q3; fb = f3; shrunk = 1; }
                if (!shrunk) break;
            }
        }
        /* Verify J_m' != 0 on exact enclosed neighborhood [nb_lo, nb_hi] => at most one zero inside */
        j_all[i] = iiv(lo, hi);
        m_all[i] = mm;
        nb_lo[i] = ilo(isub(j_all[i], ipt(0.012)));
        nb_hi[i] = ihi(iadd(j_all[i], ipt(0.012)));
        I jp = ibessel_Jp_iv(mm, iiv(nb_lo[i], nb_hi[i]));
        if (!(ipos(jp) || ineg_s(jp))) return AH_ERR_BESSEL_COMPLETENESS;
        if (i < M) {
            sp->m[i] = mm;
            sp->k[i] = AH_BESSEL_MODES[i].k;
            sp->jmk[i] = j_all[i];
            if (mm > sp->m_max) sp->m_max = mm;
            /* Orthonormalization constant: sqrt((m==0 ? pi : pi/2)) * |J_{m+1}(j_{m,k})| */
            I cm = (mm == 0) ? ah_pi() : iscale(ah_pi(), 0.5);
            I jm1 = iabs_iv(ibessel_J_iv(mm + 1, j_all[i]));
            if (!ipos(jm1)) return AH_ERR_BESSEL_COMPLETENESS;
            sp->norm[i] = imul(isqrt(cm), jm1);
        }
    }

    /* Sabotage hook: drop one mode from the list to prove completeness sweep catches it */
    int skip_idx = sabotage_drop_mode ? 2 : -1;

    /* Verify strict ordering j_all[0] < ... < j_all[M-1] < j_all[M] */
    for (i = 0; i < M; i++) {
        if (!(ihi(j_all[i]) < ilo(j_all[i + 1]))) return AH_ERR_BESSEL_COMPLETENESS;
    }

    /* Extend completeness sweep through the upper endpoint of the (M+1)-st root j_all[M],
     * counting ALL M+1 roots in (0, X_cut] with zero unchecked gap below j_all[M]! */
    double x_cut = ihi(j_all[M]);
    sp->lam_next = isq(j_all[M]);

    /* 2. Completeness sweep: for every m <= floor(x_cut), count ALL zeros in (0, x_cut].
     * For m > x_cut, j_{m,1} > m > x_cut holds analytically (Bessel ODE energy identity).
     * For m >= 1 and 0 < x <= min(1.0, (double)m), J_m(x) > 0 since x^2/(4(m+1)) < 1.
     */
    int total_found = 0;
    int m_lim = (int)x_cut;
    for (m = 0; m <= m_lim; m++) {
        double x_start = (m == 0) ? 0.5 : (m == 1 ? 0.5 : (double)m);
        if (m == 0) {
            if (!ipos(ibessel_J_iv(0, iiv(0.0, 0.5)))) return AH_ERR_BESSEL_COMPLETENESS;
        } else if (m == 1) {
            /* J_1(x) = (x/2)*(1 - x^2/8 + ...): strictly positive on (0, 0.5] */
            I check = isub(ipt(1.0), idiv(isq(iiv(0.0, 0.5)), ipt(8.0)));
            if (!ipos(check)) return AH_ERR_BESSEL_COMPLETENESS;
        }
        /* For m >= 2, j_{m,1} > m holds analytically */

        /* Collect ALL M+1 certified zero neighborhoods for this m up to x_cut = ihi(j_all[M]) */
        double z_lo[16], z_hi[16];
        int nz = 0;
        for (i = 0; i <= M; i++) {
            if (i == skip_idx) continue;
            if (m_all[i] == m) {
                if (nz >= 16) return AH_ERR_BESSEL_COMPLETENESS;
                z_lo[nz] = nb_lo[i];
                z_hi[nz] = nb_hi[i];
                if (nz == 0 && !(z_lo[0] > x_start)) return AH_ERR_BESSEL_COMPLETENESS;
                if (nz > 0 && !(z_hi[nz - 1] < z_lo[nz])) return AH_ERR_BESSEL_COMPLETENESS;
                nz++;
            }
        }
        total_found += nz;

        /* Verify J_m != 0 on every gap outside the nz monotone neighborhoods in [x_start, x_cut] */
        double cur = x_start;
        int zi = 0;
        while (cur < x_cut) {
            double seg_end = x_cut;
            if (zi < nz && cur < z_lo[zi]) {
                seg_end = z_lo[zi];
            } else if (zi < nz && cur >= z_lo[zi] && cur < z_hi[zi]) {
                cur = z_hi[zi];
                zi++;
                continue;
            }
            /* Cover [cur, seg_end] with small steps checking 0 not in J_m */
            double x0 = cur;
            while (x0 < seg_end) {
                double step = 0.04;
                double x1 = x0 + step;
                if (x1 > seg_end) x1 = seg_end;
                int sub_ok = 0;
                int tries;
                for (tries = 0; tries < 10; tries++) {
                    I jv = ibessel_J_iv(m, iiv(x0, x1));
                    if (ipos(jv) || ineg_s(jv)) { sub_ok = 1; break; }
                    step *= 0.5;
                    x1 = x0 + step;
                }
                if (!sub_ok) return AH_ERR_BESSEL_COMPLETENESS;
                x0 = x1;
            }
            cur = seg_end;
        }
    }

    if (total_found != M + 1) return AH_ERR_BESSEL_COMPLETENESS;
    return g_ah_bad ? AH_ERR_BAD_FP : AH_OK;
}

/* ==================== Exact Global A Priori Taubes Tail Bound ==================== */
/* From the Lean-verified global subsolution v_0(x,y) = ln(rp2/(rp2+9)) + ln(rm2/(rm2+9)) < u_d < 0:
 * On |z| = 8 (for all d in [0.8, 1.6]), r_pm >= 6.4 => -u_d <= t0 = -2 ln(6.4^2/(6.4^2+9)).
 * If (1 - exp(-t0))/t0 > 0.85^2, then for all |z| >= 8:
 *   0 < -u_d(z) <= t0 * K0(0.85 |z|) / K0(0.85 * 8).
 */

typedef struct {
    I t0;
    I K0_68;
    I bdry_w0;      /* a priori bound on |w_d| on dOmega_L */
    I ext_phi2_10;  /* lower bound on |phi_d|^2 for |z| >= 10 */
    I phi_ratio_ext;/* lower bound on (-Delta+|phi_d|^2)Phi / Phi for |z| >= 10 */
} AHApriori;

static AHStatus certify_apriori(I L_iv, AHApriori *ap) {
    I rmin = irat(32, 5); /* 6.4 = 8 - 1.6 */
    I rmin2 = isq(rmin);
    I frac = idiv(rmin2, iadd(rmin2, ipt(9.0)));
    ap->t0 = iscale(ineg(ilog(frac)), 2.0);
    /* Check (1 - exp(-t0))/t0 > 0.85^2 = 289/400 */
    I lhs = idiv(isub(ipt(1.0), iexp(ineg(ap->t0))), ap->t0);
    I g2 = isq(irat(17, 20));
    if (!(ilo(lhs) > ihi(g2))) return AH_ERR_APRIORI_TAIL;

    I K0_68, K1_68, K0_85L, K1_85L, K0_85, K1_85;
    ibessel_K01(irat(34, 5), &K0_68, &K1_68);   /* 0.85 * 8 = 6.8 */
    ibessel_K01(imul(irat(17, 20), L_iv), &K0_85L, &K1_85L);
    ibessel_K01(irat(17, 2), &K0_85, &K1_85);   /* 0.85 * 10 = 8.5 */
    ap->K0_68 = K0_68;

    I u_L = imul(ap->t0, idiv(K0_85L, K0_68));
    /* |u_0| <= 2 E1(0.15 * (L - 1.6)^2) on dOmega_L */
    I rL = isub(L_iv, irat(8, 5));
    I argL = imul(irat(3, 20), isq(rL));
    I u0_L = iscale(iE1_pt(ilo(argL)), 2.0);
    ap->bdry_w0 = iadd(u_L, u0_L);

    /* On |z| >= 10: |phi_d|^2 = exp(u_d) >= exp(-t0 * K0(8.5)/K0(6.8)) */
    I u_10 = imul(ap->t0, idiv(K0_85, K0_68));
    ap->ext_phi2_10 = iexp(ineg(u_10));
    /* For Phi = K0(0.7 s_+) + K0(0.7 s_-), -Delta K0 > -0.49 K0 everywhere! */
    ap->phi_ratio_ext = isub(ap->ext_phi2_10, isq(irat(7, 10)));
    if (!(ilo(ap->phi_ratio_ext) > 0.40)) return AH_ERR_APRIORI_TAIL;

    return g_ah_bad ? AH_ERR_BAD_FP : AH_OK;
}

/* ==================== Exact 2D Chebyshev Differentiation ==================== */
/* Given even-even coeffs c[p][q] (0 <= p,q <= N), compute exact Chebyshev coeffs of:
 *   f_xi1(xi_x, xi_y) = sum_{p=0}^{N-1} sum_{q=0}^N cx[p][q] T_{2p+1}(xi_x) T_{2q}(xi_y)
 *   f_xi2(xi_x, xi_y) = sum_{p=0}^{N-1} sum_{q=0}^N cxx[p][q] T_{2p}(xi_x) T_{2q}(xi_y)
 * and similarly cy, cyy along axis y.
 */

static void cheb_diff_1d_even(int N, const double *c_in, I *b_odd, I *d_even) {
    /* a_{2p} = c_in[p] for p=0..N, M = 2N */
    int M = 2 * N;
    I b[2 * AH_MAX_N + 4], d[2 * AH_MAX_N + 4];
    int k;
    for (k = 0; k <= M + 2; k++) { b[k] = ipt(0.0); d[k] = ipt(0.0); }
    for (k = M - 1; k >= 0; k--) {
        I a_next = ((k + 1) % 2 == 0) ? ipt(c_in[(k + 1) / 2]) : ipt(0.0);
        I val = iadd(b[k + 2], iscale(a_next, 2.0 * (double)(k + 1)));
        if (k == 0) val = iscale(val, 0.5);
        b[k] = val;
    }
    for (k = M - 2; k >= 0; k--) {
        I val = iadd(d[k + 2], iscale(b[k + 1], 2.0 * (double)(k + 1)));
        if (k == 0) val = iscale(val, 0.5);
        d[k] = val;
    }
    int p;
    for (p = 0; p < N; p++) {
        b_odd[p] = b[2 * p + 1];
        d_even[p] = d[2 * p];
    }
}

typedef struct {
    int N;
    I c[AH_MAX_K * AH_MAX_K];
    I cx[AH_MAX_K * AH_MAX_K];  /* index p in 0..N-1 (T_{2p+1}), q in 0..N (T_{2q}) */
    I cxx[AH_MAX_K * AH_MAX_K]; /* index p in 0..N-1 (T_{2p}),   q in 0..N (T_{2q}) */
    I cy[AH_MAX_K * AH_MAX_K];  /* index p in 0..N (T_{2p}),     q in 0..N-1 (T_{2q+1}) */
    I cyy[AH_MAX_K * AH_MAX_K]; /* index p in 0..N (T_{2p}),     q in 0..N-1 (T_{2q}) */
    /* Exact global 5th-derivative bounds M5[r] = sum |A_{pq}| k_p^{5-r} l_q^r for r=0..5 */
    double m5_c[6], m5_cx[6], m5_cxx[6], m5_cy[6], m5_cyy[6];
    /* Exact global 4th-derivative bounds M4[r] for eval_cheb_at_phi_tm */
    double m4_c[5];
} ChebPoly2D;

static void accum_m5(double *m5, double a_mag, double kp, double lq) {
    double k1 = kp, k2 = k1 * k1, k3 = k2 * k1, k4 = k2 * k2, k5 = k4 * k1;
    double l1 = lq, l2 = l1 * l1, l3 = l2 * l1, l4 = l2 * l2, l5 = l4 * l1;
    m5[0] += a_mag * k5;
    m5[1] += a_mag * k4 * l1;
    m5[2] += a_mag * k3 * l2;
    m5[3] += a_mag * k2 * l3;
    m5[4] += a_mag * k1 * l4;
    m5[5] += a_mag * l5;
}

static void build_cheb_poly2d(int N, const double *cw, ChebPoly2D *P) {
    int K = N + 1, p, q, r;
    memset(P, 0, sizeof(*P));
    P->N = N;
    for (p = 0; p <= N; p++)
        for (q = 0; q <= N; q++)
            P->c[p * K + q] = ipt(cw[p * K + q]);

    double col[AH_MAX_K];
    I bo[AH_MAX_K], de[AH_MAX_K];
    for (q = 0; q <= N; q++) {
        for (p = 0; p <= N; p++) col[p] = cw[p * K + q];
        cheb_diff_1d_even(N, col, bo, de);
        for (p = 0; p < N; p++) {
            P->cx[p * K + q] = bo[p];
            P->cxx[p * K + q] = de[p];
        }
    }
    for (p = 0; p <= N; p++) {
        for (q = 0; q <= N; q++) col[q] = cw[p * K + q];
        cheb_diff_1d_even(N, col, bo, de);
        for (q = 0; q < N; q++) {
            P->cy[p * K + q] = bo[q];
            P->cyy[p * K + q] = de[q];
        }
    }
    /* Compute rigorous upper bounds M5 and M4 (under RC = +inf, all += round UP!) */
    for (r = 0; r < 6; r++) { P->m5_c[r] = P->m5_cx[r] = P->m5_cxx[r] = P->m5_cy[r] = P->m5_cyy[r] = 0.0; }
    for (r = 0; r < 5; r++) P->m4_c[r] = 0.0;
    for (p = 0; p <= N; p++) {
        double kp_e = (double)(2 * p), kp_o = (double)(2 * p + 1);
        for (q = 0; q <= N; q++) {
            double lq_e = (double)(2 * q), lq_o = (double)(2 * q + 1);
            double mc = imag(P->c[p * K + q]);
            accum_m5(P->m5_c, mc, kp_e, lq_e);
            {
                double k2 = kp_e * kp_e, l2 = lq_e * lq_e;
                P->m4_c[0] += mc * k2 * k2;
                P->m4_c[1] += mc * k2 * kp_e * lq_e;
                P->m4_c[2] += mc * k2 * l2;
                P->m4_c[3] += mc * kp_e * l2 * lq_e;
                P->m4_c[4] += mc * l2 * l2;
            }
            if (p < N) {
                accum_m5(P->m5_cx,  imag(P->cx[p * K + q]),  kp_o, lq_e);
                accum_m5(P->m5_cxx, imag(P->cxx[p * K + q]), kp_e, lq_e);
            }
            if (q < N) {
                accum_m5(P->m5_cy,  imag(P->cy[p * K + q]),  kp_e, lq_o);
                accum_m5(P->m5_cyy, imag(P->cyy[p * K + q]), kp_e, lq_e);
            }
        }
    }
}

/* Precompute 1D coordinate T1D maps and point cosine derivatives C_k^(0..4)(tc) on slice [tc - h, tc + h] */
typedef struct {
    T1D x;
    T1D invJ2;
    T1D drift;
    I ck0[2 * AH_MAX_N + 4], ck1[2 * AH_MAX_N + 4], ck2[2 * AH_MAX_N + 4],
      ck3[2 * AH_MAX_N + 4], ck4[2 * AH_MAX_N + 4]; /* d^m/dth^m cos(k*th) at th = tc */
} ThetaSlice;

static void build_theta_slice(int N, double tc, double h, I S_iv, I beta_iv, ThetaSlice *sl) {
    int k;
    for (k = 0; k <= 2 * N; k++) {
        if (k == 0) {
            sl->ck0[0] = ipt(1.0);
            sl->ck1[0] = sl->ck2[0] = sl->ck3[0] = sl->ck4[0] = ipt(0.0);
        } else {
            I sk, ck;
            isincos(iscale(ipt(tc), (double)k), &sk, &ck);
            double kd = (double)k, k2 = kd * kd, k3 = k2 * kd, k4 = k2 * k2;
            sl->ck0[k] = ck;
            sl->ck1[k] = ineg(iscale(sk, kd));
            sl->ck2[k] = ineg(iscale(ck, k2));
            sl->ck3[k] = iscale(sk, k3);
            sl->ck4[k] = iscale(ck, k4);
        }
    }
    /* xi(theta) = cos(theta) as 1D T1D */
    T1D xi = t1d_cos_k(1, tc, h);
    T1D bxi = t1d_scale(&xi, beta_iv);
    I rng = t1d_bound(&bxi, h);
    double m = imid(bxi.c0);
    I shm = isinh(ipt(m)), chm = icosh(ipt(m));
    I shr = isinh(rng), chr = icosh(rng);

    /* sinh(m + d) = shm + chm*d + (1/2)shm*d^2 + (1/6)chm*d^3 + (1/24)sh(rng)*d^4 */
    T1D d = bxi; d.c0 = isub(bxi.c0, ipt(m));
    T1D d2 = t1d_mul(&d, &d, h);
    T1D d3 = t1d_mul(&d2, &d, h);
    I bd = t1d_bound(&d, h);
    I bd4 = isq(isq(bd));

    T1D sh_t = t1d_const(shm);
    T1D s1 = t1d_scale(&d, chm);
    T1D s2 = t1d_scale(&d2, iscale(shm, 0.5));
    T1D s3 = t1d_scale(&d3, idiv(chm, ipt(6.0)));
    sh_t = t1d_add(&sh_t, &s1);
    sh_t = t1d_add(&sh_t, &s2);
    sh_t = t1d_add(&sh_t, &s3);
    sh_t.rem = iadd(sh_t.rem, idiv(imul(shr, bd4), ipt(24.0)));

    /* cosh(m + d) = chm + shm*d + (1/2)chm*d^2 + (1/6)shm*d^3 + (1/24)ch(rng)*d^4 */
    T1D ch_t = t1d_const(chm);
    T1D c1 = t1d_scale(&d, shm);
    T1D c2 = t1d_scale(&d2, iscale(chm, 0.5));
    T1D c3 = t1d_scale(&d3, idiv(shm, ipt(6.0)));
    ch_t = t1d_add(&ch_t, &c1);
    ch_t = t1d_add(&ch_t, &c2);
    ch_t = t1d_add(&ch_t, &c3);
    ch_t.rem = iadd(ch_t.rem, idiv(imul(chr, bd4), ipt(24.0)));

    sl->x = t1d_scale(&sh_t, S_iv);

    I ch_rng = t1d_bound(&ch_t, h);
    double cm_val = imid(ch_t.c0);
    T1D dc = ch_t; dc.c0 = isub(ch_t.c0, ipt(cm_val));
    T1D dc2 = t1d_mul(&dc, &dc, h);
    T1D dc3 = t1d_mul(&dc2, &dc, h);
    I bdc = t1d_bound(&dc, h);
    I bdc4 = isq(isq(bdc));
    I icm = iinv(ipt(cm_val));
    I icm2 = isq(icm), icm3 = imul(icm2, icm), icm4 = isq(icm2);
    I icr = iinv(ch_rng), icr5 = imul(icr, isq(isq(icr)));
    T1D inv_ch = t1d_const(icm);
    T1D ic1 = t1d_scale(&dc, ineg(icm2));
    T1D ic2 = t1d_scale(&dc2, icm3);
    T1D ic3 = t1d_scale(&dc3, ineg(icm4));
    inv_ch = t1d_add(&inv_ch, &ic1);
    inv_ch = t1d_add(&inv_ch, &ic2);
    inv_ch = t1d_add(&inv_ch, &ic3);
    inv_ch.rem = iadd(inv_ch.rem, imul(icr5, bdc4)); /* (1/24)*(24/r^5) = 1/r^5 */

    T1D inv_ch2 = t1d_mul(&inv_ch, &inv_ch, h);
    I inv_sb2 = iinv(isq(imul(S_iv, beta_iv)));
    sl->invJ2 = t1d_scale(&inv_ch2, inv_sb2);
    T1D th = t1d_mul(&sh_t, &inv_ch, h);
    T1D bth = t1d_scale(&th, beta_iv);
    sl->drift = t1d_mul(&bth, &sl->invJ2, h);
}

/* Precontracted 5 derivatives along y for one 2D polynomial component */
typedef struct {
    I d[5][AH_MAX_K]; /* d[m][p] = sum_q A[p][q] * d^m/dth_y^m cos(l_q * th_y_c) for m=0..4 */
} RowD5;

typedef struct {
    RowD5 w, wx, wxx, wy, wyy;
} RowContract;

static void precontract_comp(int np, int nq, int stride, int odd_q, const I *A, const ThetaSlice *sy, RowD5 *out) {
    int p, q, m;
    for (p = 0; p < np; p++) {
        I s0 = ipt(0.0), s1 = ipt(0.0), s2 = ipt(0.0), s3 = ipt(0.0), s4 = ipt(0.0);
        for (q = 0; q < nq; q++) {
            int lq = odd_q ? (2 * q + 1) : (2 * q);
            I a = A[p * stride + q];
            s0 = iadd(s0, imul(a, sy->ck0[lq]));
            s1 = iadd(s1, imul(a, sy->ck1[lq]));
            s2 = iadd(s2, imul(a, sy->ck2[lq]));
            s3 = iadd(s3, imul(a, sy->ck3[lq]));
            s4 = iadd(s4, imul(a, sy->ck4[lq]));
        }
        out->d[0][p] = s0; out->d[1][p] = s1; out->d[2][p] = s2; out->d[3][p] = s3; out->d[4][p] = s4;
    }
    for (m = 0; m < 5; m++)
        for (p = np; p < AH_MAX_K; p++)
            out->d[m][p] = ipt(0.0);
}

static void precontract_y(const ChebPoly2D *P, const ThetaSlice *sy, RowContract *rc) {
    int N = P->N, K = N + 1;
    precontract_comp(N + 1, N + 1, K, 0, P->c,   sy, &rc->w);
    precontract_comp(N,     N + 1, K, 0, P->cx,  sy, &rc->wx);
    precontract_comp(N,     N + 1, K, 0, P->cxx, sy, &rc->wxx);
    precontract_comp(N + 1, N,     K, 1, P->cy,  sy, &rc->wy);
    precontract_comp(N + 1, N,     K, 0, P->cyy, sy, &rc->wyy);
}

/* Center-cancelled 2D Taylor-2 evaluation of one component from RowD5 + sx:
 * Cancels all p,q sums up through order 4 at (txc, tyc), leaving only O(h^3) of the TRUE smooth function
 * plus O(h^5) * M5! Eliminates 10,000x term-by-term cancellation loss!
 */
static TM eval_comp_tm(int np, int odd_p, const ThetaSlice *sx, const RowD5 *rd,
                       const double *m5, double hx, double hy) {
    I f00 = ipt(0.0), f10 = ipt(0.0), f01 = ipt(0.0);
    I f20 = ipt(0.0), f11 = ipt(0.0), f02 = ipt(0.0);
    I f30 = ipt(0.0), f21 = ipt(0.0), f12 = ipt(0.0), f03 = ipt(0.0);
    I f40 = ipt(0.0), f31 = ipt(0.0), f22 = ipt(0.0), f13 = ipt(0.0), f04 = ipt(0.0);
    int p;
    for (p = 0; p < np; p++) {
        int kp = odd_p ? (2 * p + 1) : (2 * p);
        I c0 = sx->ck0[kp], c1 = sx->ck1[kp], c2 = sx->ck2[kp], c3 = sx->ck3[kp], c4 = sx->ck4[kp];
        I y0 = rd->d[0][p], y1 = rd->d[1][p], y2 = rd->d[2][p], y3 = rd->d[3][p], y4 = rd->d[4][p];
        f00 = iadd(f00, imul(c0, y0));
        f10 = iadd(f10, imul(c1, y0));
        f01 = iadd(f01, imul(c0, y1));
        f20 = iadd(f20, imul(c2, y0));
        f11 = iadd(f11, imul(c1, y1));
        f02 = iadd(f02, imul(c0, y2));
        f30 = iadd(f30, imul(c3, y0));
        f21 = iadd(f21, imul(c2, y1));
        f12 = iadd(f12, imul(c1, y2));
        f03 = iadd(f03, imul(c0, y3));
        f40 = iadd(f40, imul(c4, y0));
        f31 = iadd(f31, imul(c3, y1));
        f22 = iadd(f22, imul(c2, y2));
        f13 = iadd(f13, imul(c1, y3));
        f04 = iadd(f04, imul(c0, y4));
    }
    TM r = tm_const(f00);
    r.cu   = f10;
    r.cv   = f01;
    r.cuu  = iscale(f20, 0.5);
    r.cuv  = f11;
    r.cvv  = iscale(f02, 0.5);
    r.cuuu = idiv(f30, ipt(6.0));
    r.cuuv = iscale(f21, 0.5);
    r.cuvv = iscale(f12, 0.5);
    r.cvvv = idiv(f03, ipt(6.0));

    /* Rigorous upper bound on ONLY order-4 + order-5 Lagrange tail (purely O(h^4)!) */
    double hx2 = hx * hx, hx3 = hx2 * hx, hx4 = hx2 * hx2, hx5 = hx4 * hx;
    double hy2 = hy * hy, hy3 = hy2 * hy, hy4 = hy2 * hy2, hy5 = hy4 * hy;
    double r4 = (imag(f40) * hx4 + 4.0 * imag(f31) * hx3 * hy
               + 6.0 * imag(f22) * hx2 * hy2 + 4.0 * imag(f13) * hx * hy3
               + imag(f04) * hy4) / 24.0;
    double r5 = (m5[0] * hx5 + 5.0 * m5[1] * hx4 * hy + 10.0 * m5[2] * hx3 * hy2
               + 10.0 * m5[3] * hx2 * hy3 + 5.0 * m5[4] * hx * hy4 + m5[5] * hy5) / 120.0;
    r.rem = isym(r4 + r5);
    return r;
}

/* Evaluate f and Delta f as 2D TMs on cell (sx, sy) with half-widths (hx, hy) */
static void eval_poly_and_lap_tm(const ChebPoly2D *P, const ThetaSlice *sx, const ThetaSlice *sy,
                                 const RowContract *rc, double hx, double hy, TM *f_out, TM *lap_out) {
    int N = P->N;
    TM f   = eval_comp_tm(N + 1, 0, sx, &rc->w,   P->m5_c,   hx, hy);
    TM fx  = eval_comp_tm(N,     1, sx, &rc->wx,  P->m5_cx,  hx, hy);
    TM fxx = eval_comp_tm(N,     0, sx, &rc->wxx, P->m5_cxx, hx, hy);
    TM fy  = eval_comp_tm(N + 1, 0, sx, &rc->wy,  P->m5_cy,  hx, hy);
    TM fyy = eval_comp_tm(N + 1, 0, sx, &rc->wyy, P->m5_cyy, hx, hy);

    TMBox b0 = {hx, hy, 0.0};
    T1D one = t1d_const(ipt(1.0));
    TM invJ2x = tm_from_t1d_pair(&sx->invJ2, &one, hx, hy);
    TM drx    = tm_from_t1d_pair(&sx->drift, &one, hx, hy);
    TM invJ2y = tm_from_t1d_pair(&one, &sy->invJ2, hx, hy);
    TM dry    = tm_from_t1d_pair(&one, &sy->drift, hx, hy);

    TM lx1 = tm_mul(&fxx, &invJ2x, b0);
    TM lx2 = tm_mul(&fx, &drx, b0);
    TM ly1 = tm_mul(&fyy, &invJ2y, b0);
    TM ly2 = tm_mul(&fy, &dry, b0);
    TM lx = tm_sub(&lx1, &lx2);
    TM ly = tm_sub(&ly1, &ly2);
    *f_out = f;
    *lap_out = tm_add(&lx, &ly);
}

/* ==================== Certified 2D Taubes Residual + Barrier Check ==================== */
/* Polynomial-decay + exponential barrier:
 *   h(r) = (1 + r^2 / 64)^{-2}  =>  Delta h / h = (8/64)*(2/u - 3/u^2) <= 1/24 everywhere on R^2!
 *   Phi(x,y) = K0(0.7 s_+) + K0(0.7 s_-), a = 2.5
 *   Psi_p(x,y) = h(r) + 6 * Phi(x,y)
 */

typedef struct {
    double rho_w;        /* certified ||R_w||_inf on Omega_L */
    double rho_w_phi;    /* certified max |R_w| / Phi on core (r <= 6) */
    double rho_w_far_h;  /* certified max |R_w| / h on far field (r > 6) */
    double rho_v;        /* certified ||R_v||_inf on Omega_L (boxes only) */
    double rho_v_phi;    /* certified max |R_v| / Phi on core (r <= 6) */
    double rho_v_far_h;  /* certified max |R_v| / h on far field (r > 6) */
    double bdry_w_poly;  /* certified max |w_bar| on dOmega_L */
    double bdry_v_poly;  /* certified max |v_bar| on dOmega_L */
    double max_w_boot;   /* certified max |w_bar| on |z| = R_boot */
    double max_v_boot;   /* certified max |v_bar| on |z| = R_boot */
    double max_ew;       /* certified max exp(w_bar) on Omega_L */
    double max_v_inf;    /* certified max |v_bar| on Omega_L */
    double min_phi_rat;  /* certified min (-Delta + g0 e^{w_bar}) Phi / Phi on Omega_L */
    double min_psi_h;    /* certified min ((-Delta + g0 e^{w_bar}) Psi_p) / h on Omega_L */
    double max_psi_rel;  /* certified max Psi_p / h on Omega_L */
    double max_f_over_phi;    /* certified max |f_bar| / Phi on [0,10]^2 */
    double max_dgew_over_phi; /* certified max |(dg0)*e^{w_bar}| / Phi on [0,10]^2 */
} TaubesScanOut;

/* Exact monotone enclosure of h(r) = (1 + r^2 / 64)^{-2} given r^2 interval */
static inline I eval_h_poly(I r2_iv) {
    I u = iadd(ipt(1.0), idiv(r2_iv, ipt(64.0)));
    return iinv(isq(u));
}

/* Dependency-free lower bound on (-Delta + phi2) Phi / Phi and ((-Delta + phi2) Psi_p) / h
 * for Phi(x,y) = K0(0.7 s_+) + K0(0.7 s_-), a = 2.5, Psi_p = h(r) + 6*Phi.
 * Exact identity: -Delta h >= -(1/24) h everywhere on R^2 (8 / (3 * 64) = 1/24).
 */
static void eval_barrier_lower(I X, I Y, I D, I phi2_bnd,
                               double *rat_lo_out, double *psi_h_lo_out, double *psi_rel_hi_out) {
    I r2 = iadd(isq(X), isq(Y));
    I h_iv = eval_h_poly(r2);
    I neg_lap_h_coef = irat(1, 24);

    /* Fast analytic branch: whenever phi2 >= 0.90, -Delta K0 > -0.49 K0 gives >= 0.41 immediately!
     * Also since cosh(t) >= 1 + t^2/2 => K0(u) <= sqrt(pi/(2u))*exp(-u) < exp(-u) for all u >= 1.75! */
    if (ilo(phi2_bnd) >= 0.90) {
        *rat_lo_out = ilo(isub(phi2_bnd, isq(irat(7, 10))));
        *psi_h_lo_out = ilo(isub(phi2_bnd, neg_lap_h_coef));
        I gam = irat(7, 10), a2 = irat(25, 4);
        I rp2 = iadd(isq(isub(X, D)), isq(Y));
        I rm2 = iadd(isq(iadd(X, D)), isq(Y));
        I up_lo = imul(gam, isqrt(iadd(ipt(ilo(rp2)), a2)));
        I um_lo = imul(gam, isqrt(iadd(ipt(ilo(rm2)), a2)));
        I phi_hi = iadd(iexp(ineg(up_lo)), iexp(ineg(um_lo)));
        *psi_rel_hi_out = ihi(iadd(ipt(1.0), iscale(idiv(phi_hi, ipt(ilo(h_iv))), 6.0)));
        return;
    }
    I gam = irat(7, 10), gam2 = isq(gam);
    I a2 = irat(25, 4); /* 2.5^2 = 6.25 */
    I rp2 = iadd(isq(isub(X, D)), isq(Y));
    I rm2 = iadd(isq(iadd(X, D)), isq(Y));
    I sp2 = iadd(rp2, a2), sm2 = iadd(rm2, a2);
    I sp = isqrt(sp2), sm = isqrt(sm2);
    I up = imul(gam, sp), um = imul(gam, sm);

    /* Evaluate K1/K0 at upper endpoint u_hi (point eval => zero dependency inflation!).
     * Rigorous monotonicity: K1(u)/K0(u) = E_u[cosh T] under p_u(t) = exp(-u cosh t)/K0(u),
     * so d/du (K1(u)/K0(u)) = -Var_u(cosh T) < 0 strictly for all u > 0; hence u -> K1(u)/K0(u)
     * is strictly decreasing and attains its minimum on [u_lo, u_hi] at u_hi.
     */
    I K0p_hi, K1p_hi, K0m_hi, K1m_hi;
    ibessel_K01_pt(ihi(up), &K0p_hi, &K1p_hi);
    ibessel_K01_pt(ihi(um), &K0m_hi, &K1m_hi);
    I rK_p = idiv(K1p_hi, K0p_hi);
    I rK_m = idiv(K1m_hi, K0m_hi);

    /* r^2 / (r^2 + a^2) = 1 - a^2 / s^2 is increasing in r^2 => evaluate upper bound at rp2_hi */
    I frac_p_hi = idiv(ipt(ihi(rp2)), iadd(ipt(ihi(rp2)), a2));
    I frac_m_hi = idiv(ipt(ihi(rm2)), iadd(ipt(ihi(rm2)), a2));

    I qp_lo_iv = iadd(isub(ipt(ilo(phi2_bnd)), imul(gam2, frac_p_hi)),
                      imul(iscale(gam, 2.0), imul(idiv(a2, imul(sp2, sp)), rK_p)));
    I qm_lo_iv = iadd(isub(ipt(ilo(phi2_bnd)), imul(gam2, frac_m_hi)),
                      imul(iscale(gam, 2.0), imul(idiv(a2, imul(sm2, sm)), rK_m)));
    double qp_lo = ilo(qp_lo_iv), qm_lo = ilo(qm_lo_iv);

    /* Enclosure of weight w = K0_+ / (K0_+ + K0_-) = 1 / (1 + K0_- / K0_+) */
    I K0p, K1p, K0m, K1m;
    ibessel_K01(up, &K0p, &K1p);
    ibessel_K01(um, &K0m, &K1m);
    I w_iv = iinv(iadd(ipt(1.0), idiv(K0m, K0p)));
    double wl = ah_dmax(0.0, ilo(w_iv)), wh = ah_dmin(1.0, ihi(w_iv));

    /* Exact minimum of linear combination qp_lo*w + qm_lo*(1-w) over w in [wl, wh] */
    I v1 = iadd(imul(ipt(qp_lo), ipt(wl)), imul(ipt(qm_lo), isub(ipt(1.0), ipt(wl))));
    I v2 = iadd(imul(ipt(qp_lo), ipt(wh)), imul(ipt(qm_lo), isub(ipt(1.0), ipt(wh))));
    double rat_lo = ah_dmin(ilo(v1), ilo(v2));

    /* ((-Delta + phi2) Psi_p) / h >= (phi2 - 1/24) + 6 * rat * Phi / h */
    I phi_iv = iadd(K0p, K0m);
    I psi_h_iv = iadd(isub(ipt(ilo(phi2_bnd)), neg_lap_h_coef),
                      iscale(idiv(imul(ipt(rat_lo), ipt(ilo(phi_iv))), ipt(ihi(h_iv))), 6.0));
    *rat_lo_out = rat_lo;
    *psi_h_lo_out = ilo(psi_h_iv);
    *psi_rel_hi_out = ihi(iadd(ipt(1.0), iscale(idiv(ipt(ihi(phi_iv)), ipt(ilo(h_iv))), 6.0)));
}

static void eval_barrier_phi_only(I X, I Y, I D, I *phi_out) {
    I gam = irat(7, 10), a2 = irat(25, 4);
    I rp2 = iadd(isq(isub(X, D)), isq(Y));
    I rm2 = iadd(isq(iadd(X, D)), isq(Y));
    I sp = isqrt(iadd(rp2, a2)), sm = isqrt(iadd(rm2, a2));
    I K0p, K1p, K0m, K1m;
    ibessel_K01(imul(gam, sp), &K0p, &K1p);
    ibessel_K01(imul(gam, sm), &K0m, &K1m);
    *phi_out = iadd(K0p, K0m);
}

/* Evaluate one cell (sx, sy) and return local bounds */
typedef struct {
    double rw_max, rw_phi, rw_far_h;
    double rv_max, rv_phi, rv_far_h;
    double r_lo, p_lo, psi_rel, ew_hi, v_hi, f_over_phi, dgew_over_phi;
    double w_boot, v_boot;
} CellEval;

static void eval_single_cell(
    double hx, double hy, double hd, int use_d_poly, int with_deriv, double R_boot,
    I d_iv, I d_box_iv,
    const ChebPoly2D *Pw, const ChebPoly2D *Pv, const ChebPoly2D *Pa,
    const ThetaSlice *sx, const ThetaSlice *sy,
    const RowContract *rcw, const RowContract *rcv, const RowContract *rca,
    CellEval *ce)
{
    I alpha = irat(3, 20);
    TMBox bdbox = {hx, hy, hd};
    T1D one = t1d_const(ipt(1.0));
    TM dd_tm = tm_const(ipt(0.0)); dd_tm.cd = ipt(1.0);
    TM d_tm = tm_const(d_iv); if (hd > 0.0) d_tm.cd = ipt(1.0);
    I hd2_half = iiv(0.0, 0.5 * hd * hd);

    TM x_tm = tm_from_t1d_pair(&sx->x, &one, hx, hy);
    TM y_tm = tm_from_t1d_pair(&one, &sy->x, hx, hy);
    I x_rng = t1d_bound(&sx->x, hx);
    I y_rng = t1d_bound(&sy->x, hy);
    I r2_rng = iadd(isq(x_rng), isq(y_rng));
    I h_rng = eval_h_poly(r2_rng);

    TM xm_d = tm_sub(&x_tm, &d_tm);
    TM xp_d = tm_add(&x_tm, &d_tm);
    TM dm_x = tm_sub(&d_tm, &x_tm);
    TM xm_d2 = tm_sq(&xm_d, bdbox);
    TM xp_d2 = tm_sq(&xp_d, bdbox);
    TM y2 = tm_sq(&y_tm, bdbox);

    TM rp2 = tm_add(&xm_d2, &y2);
    TM rm2 = tm_add(&xp_d2, &y2);
    TM arp2 = tm_scale(&rp2, alpha);
    TM arm2 = tm_scale(&rm2, alpha);

    TM gp = tm_g_mE1(&arp2, bdbox);
    TM gm = tm_g_mE1(&arm2, bdbox);
    TM g0 = tm_mul(&gp, &gm, bdbox);

    TM neg_arp2 = tm_scale(&arp2, ipt(-1.0));
    TM neg_arm2 = tm_scale(&arm2, ipt(-1.0));
    TM ep = tm_exp(&neg_arp2, bdbox);
    TM em = tm_exp(&neg_arm2, bdbox);
    TM ep_p_em = tm_add(&ep, &em);
    TM s0 = tm_scale(&ep_p_em, iscale(alpha, 4.0));

    TM w_tm, lapw_tm;
    eval_poly_and_lap_tm(Pw, sx, sy, rcw, hx, hy, &w_tm, &lapw_tm);

    TM v_tm = tm_const(ipt(0.0)), lapv_tm = tm_const(ipt(0.0));
    if (use_d_poly && Pv != NULL && rcv != NULL) {
        eval_poly_and_lap_tm(Pv, sx, sy, rcv, hx, hy, &v_tm, &lapv_tm);
        TM ddv = tm_mul(&dd_tm, &v_tm, bdbox);
        TM ddlv = tm_mul(&dd_tm, &lapv_tm, bdbox);
        w_tm = tm_add(&w_tm, &ddv);
        lapw_tm = tm_add(&lapw_tm, &ddlv);
        if (Pa != NULL && rca != NULL) {
            TM a_tm, lapa_tm;
            eval_poly_and_lap_tm(Pa, sx, sy, rca, hx, hy, &a_tm, &lapa_tm);
            double a0_m = imid(a_tm.c0), la0_m = imid(lapa_tm.c0);
            w_tm.cdd = iadd(w_tm.cdd, iscale(ipt(a0_m), 0.5));
            lapw_tm.cdd = iadd(lapw_tm.cdd, iscale(ipt(la0_m), 0.5));
            w_tm.rem = iadd(w_tm.rem, imul(tm_delta_bound(&a_tm, a0_m, bdbox), hd2_half));
            lapw_tm.rem = iadd(lapw_tm.rem, imul(tm_delta_bound(&lapa_tm, la0_m, bdbox), hd2_half));

            TM dda = tm_mul(&dd_tm, &a_tm, bdbox);
            TM ddla = tm_mul(&dd_tm, &lapa_tm, bdbox);
            v_tm = tm_add(&v_tm, &dda);
            lapv_tm = tm_add(&lapv_tm, &ddla);
        }
    }

    TM ew = tm_exp(&w_tm, bdbox);
    TM phi2 = tm_mul(&g0, &ew, bdbox);
    TM t_one = tm_const(ipt(1.0));
    TM rw = tm_add(&phi2, &s0);
    rw = tm_sub(&rw, &lapw_tm);
    rw = tm_sub(&rw, &t_one);

    ce->rw_max = imag(tm_bound(&rw, bdbox));
    ce->rw_phi = 0.0;
    ce->rw_far_h = 0.0;
    /* Cells completely inside {r <= 6} contribute to rho_w_phi; all other cells (including
     * cells straddling r = 6) contribute to rho_w_far_h, so |R_w| <= rho_w_phi*Phi + rho_w_far_h*h
     * holds globally on Omega_L.
     */
    int in_core = (ihi(r2_rng) <= 36.0); /* r <= 6.0 */
    I phi_cell = ipt(0.0);
    if (in_core) {
        eval_barrier_phi_only(x_rng, y_rng, d_box_iv, &phi_cell);
        ce->rw_phi = ihi(idiv(ipt(ce->rw_max), ipt(ilo(phi_cell))));
    } else {
        ce->rw_far_h = ihi(idiv(ipt(ce->rw_max), ipt(ilo(h_rng))));
    }
    ce->ew_hi = ihi(tm_bound(&ew, bdbox));
    ce->rv_max = 0.0;
    ce->rv_phi = 0.0;
    ce->rv_far_h = 0.0;
    ce->v_hi = 0.0;
    ce->f_over_phi = 0.0;
    ce->dgew_over_phi = 0.0;
    ce->w_boot = 0.0;
    ce->v_boot = 0.0;

    /* Track max |w_bar| and |v_bar| on the bootstrap circle |z| = R_boot */
    double rb2 = R_boot * R_boot;
    if (ilo(r2_rng) <= rb2 && ihi(r2_rng) >= rb2) {
        ce->w_boot = imag(tm_bound(&w_tm, bdbox));
        if (with_deriv) ce->v_boot = imag(tm_bound(&v_tm, bdbox));
    }

    if (with_deriv) {
        TM dgp = tm_dg_mE1(&arp2, bdbox);
        TM dgm = tm_dg_mE1(&arm2, bdbox);
        TM term1 = tm_mul(&dm_x, &dgp, bdbox); term1 = tm_mul(&term1, &gm, bdbox);
        TM term2 = tm_mul(&xp_d, &gp, bdbox);  term2 = tm_mul(&term2, &dgm, bdbox);
        TM sm_g = tm_add(&term1, &term2);
        TM dg0 = tm_scale(&sm_g, iscale(alpha, 2.0));
        TM s1 = tm_mul(&dm_x, &ep, bdbox);
        TM s2 = tm_mul(&xp_d, &em, bdbox);
        TM sm_s = tm_add(&s1, &s2);
        TM ds0 = tm_scale(&sm_s, iscale(isq(alpha), -8.0));
        TM pv = tm_mul(&phi2, &v_tm, bdbox);
        TM dgew = tm_mul(&dg0, &ew, bdbox);
        TM rv = tm_add(&pv, &dgew);
        rv = tm_add(&rv, &ds0);
        rv = tm_sub(&rv, &lapv_tm);
        ce->rv_max = imag(tm_bound(&rv, bdbox));
        if (in_core) {
            ce->rv_phi = ihi(idiv(ipt(ce->rv_max), ipt(ilo(phi_cell))));
        } else {
            ce->rv_far_h = ihi(idiv(ipt(ce->rv_max), ipt(ilo(h_rng))));
        }
        ce->v_hi = imag(tm_bound(&v_tm, bdbox));
        if (ilo(x_rng) <= 10.0 && ilo(y_rng) <= 10.0) {
            I dgew_b = tm_bound(&dgew, bdbox);
            I fd_bnd = iadd(dgew_b, tm_bound(&ds0, bdbox));
            I phi_b = in_core ? phi_cell : ipt(0.0);
            if (!in_core) eval_barrier_phi_only(x_rng, y_rng, d_box_iv, &phi_b);
            ce->f_over_phi = ihi(idiv(iabs_iv(fd_bnd), phi_b));
            ce->dgew_over_phi = ihi(idiv(iabs_iv(dgew_b), phi_b));
        }
    }

    I phi2_bnd = tm_bound(&phi2, bdbox);
    eval_barrier_lower(x_rng, y_rng, d_box_iv, phi2_bnd, &ce->r_lo, &ce->p_lo, &ce->psi_rel);
}

/* Compute (c, h) enclosing exact binary64 interval [a, b] with explicit coverage check */
static inline void cell_center_radius(double a, double b, double *c_out, double *h_out) {
    double c = imid(iiv(a, b));
    double h = ah_dmax(ihi(isub(ipt(b), ipt(c))), ihi(isub(ipt(c), ipt(a))));
    if (!(a < b && ilo(isub(ipt(c), ipt(h))) <= a && ihi(iadd(ipt(c), ipt(h))) >= b)) {
        g_ah_bad = 1;
    }
    *c_out = c;
    *h_out = h;
}

static void refine_cell_rec(
    int depth, int max_depth,
    int N, double x_lo, double x_hi, double y_lo, double y_hi, double R_boot,
    I S_iv, I beta_iv, I d_iv, I d_box_iv, double hd, int use_d_poly, int with_deriv,
    double tgt_rw_phi, double tgt_rw_far, double tgt_rv_phi, double tgt_rv_far,
    const ChebPoly2D *Pw, const ChebPoly2D *Pv, const ChebPoly2D *Pa,
    TaubesScanOut *acc)
{
    double xm = imid(iiv(x_lo, x_hi));
    double ym = imid(iiv(y_lo, y_hi));
    if (!(x_lo < xm && xm < x_hi && y_lo < ym && ym < y_hi)) {
        g_ah_bad = 1;
        return;
    }
    double xe[3] = {x_lo, xm, x_hi};
    double ye[3] = {y_lo, ym, y_hi};
    double tx[2], hx_c[2], ty[2], hy_c[2];
    ThetaSlice sx[2], sy[2];
    RowContract rcw[2], rcv[2], rca[2];
    int a, b;
    for (a = 0; a < 2; a++) {
        cell_center_radius(xe[a], xe[a + 1], &tx[a], &hx_c[a]);
        cell_center_radius(ye[a], ye[a + 1], &ty[a], &hy_c[a]);
        build_theta_slice(N, tx[a], hx_c[a], S_iv, beta_iv, &sx[a]);
        build_theta_slice(N, ty[a], hy_c[a], S_iv, beta_iv, &sy[a]);
        precontract_y(Pw, &sy[a], &rcw[a]);
        if (use_d_poly && Pv != NULL) precontract_y(Pv, &sy[a], &rcv[a]);
        if (use_d_poly && Pa != NULL) precontract_y(Pa, &sy[a], &rca[a]);
    }
    for (a = 0; a < 2; a++) {
        for (b = 0; b < 2; b++) {
            CellEval ce;
            eval_single_cell(hx_c[a], hy_c[b], hd, use_d_poly, with_deriv, R_boot, d_iv, d_box_iv,
                             Pw, Pv, Pa,
                             &sx[a], &sy[b], &rcw[b],
                             (use_d_poly && Pv != NULL) ? &rcv[b] : NULL,
                             (use_d_poly && Pa != NULL) ? &rca[b] : NULL, &ce);
            int need_split = (ce.rw_phi > tgt_rw_phi)
                          || (ce.rw_far_h > tgt_rw_far)
                          || (with_deriv && (ce.rv_phi > tgt_rv_phi || ce.rv_far_h > tgt_rv_far))
                          || (ce.r_lo < 0.39)
                          || (ce.p_lo < 0.50);
            if (need_split && depth + 1 < max_depth) {
                refine_cell_rec(depth + 1, max_depth, N, xe[a], xe[a + 1], ye[b], ye[b + 1], R_boot,
                                S_iv, beta_iv, d_iv, d_box_iv, hd, use_d_poly, with_deriv,
                                tgt_rw_phi, tgt_rw_far, tgt_rv_phi, tgt_rv_far, Pw, Pv, Pa, acc);
            } else {
                acc->rho_w = ah_dmax(acc->rho_w, ce.rw_max);
                acc->rho_w_phi = ah_dmax(acc->rho_w_phi, ce.rw_phi);
                acc->rho_w_far_h = ah_dmax(acc->rho_w_far_h, ce.rw_far_h);
                acc->rho_v = ah_dmax(acc->rho_v, ce.rv_max);
                acc->rho_v_phi = ah_dmax(acc->rho_v_phi, ce.rv_phi);
                acc->rho_v_far_h = ah_dmax(acc->rho_v_far_h, ce.rv_far_h);
                acc->max_ew = ah_dmax(acc->max_ew, ce.ew_hi);
                acc->max_v_inf = ah_dmax(acc->max_v_inf, ce.v_hi);
                acc->max_w_boot = ah_dmax(acc->max_w_boot, ce.w_boot);
                acc->max_v_boot = ah_dmax(acc->max_v_boot, ce.v_boot);
                acc->max_f_over_phi = ah_dmax(acc->max_f_over_phi, ce.f_over_phi);
                acc->max_dgew_over_phi = ah_dmax(acc->max_dgew_over_phi, ce.dgew_over_phi);
                acc->min_phi_rat = ah_dmin(acc->min_phi_rat, ce.r_lo);
                acc->min_psi_h = ah_dmin(acc->min_psi_h, ce.p_lo);
                acc->max_psi_rel = ah_dmax(acc->max_psi_rel, ce.psi_rel);
            }
        }
    }
}

static AHStatus scan_taubes_domain(
    int N, int G_core, I S_iv, I beta_iv,
    I d_iv, double hd, int use_d_poly, int with_deriv, double R_boot,
    double tgt_rw_phi, double tgt_rw_far, double tgt_rv_phi, double tgt_rv_far, int max_depth,
    const ChebPoly2D *Pw, const ChebPoly2D *Pv, const ChebPoly2D *Pa,
    TaubesScanOut *out)
{
    /* Zero-gap shared-endpoint 1D partition of [0, pi/2]:
     *   [0, 0.55]    : G_far cells (far field)
     *   [0.55, pi/2] : G_core cells (interior region)
     * Adjacent cells share the exact same binary64 endpoint th_pts[i], and every
     * cell's (tc, h) is explicitly verified to satisfy [tc - h, tc + h] supset [th_pts[i], th_pts[i+1]].
     */
    I half_pi = iscale(ah_pi(), 0.5);
    double hp = ihi(half_pi);
    double split_th = 0.55;
    int G_far = with_deriv ? 32 : (G_core >= 200 ? 180 : 48);
    int G = G_far + G_core;

    double *th_pts = (double *)malloc((size_t)(G + 1) * sizeof(double));
    double *tc_arr = (double *)malloc((size_t)G * sizeof(double));
    double *h_arr  = (double *)malloc((size_t)G * sizeof(double));
    ThetaSlice *sl = (ThetaSlice *)malloc((size_t)G * sizeof(ThetaSlice));
    RowContract *rcw = (RowContract *)malloc((size_t)G * sizeof(RowContract));
    RowContract *rcv = (use_d_poly && Pv != NULL) ? (RowContract *)malloc((size_t)G * sizeof(RowContract)) : NULL;
    RowContract *rca = (use_d_poly && Pa != NULL) ? (RowContract *)malloc((size_t)G * sizeof(RowContract)) : NULL;
    if (!th_pts || !tc_arr || !h_arr || !sl || !rcw
        || (use_d_poly && Pv != NULL && !rcv)
        || (use_d_poly && Pa != NULL && !rca)) {
        free(th_pts); free(tc_arr); free(h_arr); free(sl); free(rcw); free(rcv); free(rca);
        return AH_ERR_BAD_FP;
    }

    int i, j;
    th_pts[0] = 0.0;
    for (i = 1; i < G_far; i++) {
        th_pts[i] = imid(idiv(imul(ipt(split_th), ipt((double)i)), ipt((double)G_far)));
    }
    th_pts[G_far] = split_th;
    for (i = 1; i < G_core; i++) {
        th_pts[G_far + i] = imid(iadd(ipt(split_th),
                                      idiv(imul(isub(ipt(hp), ipt(split_th)), ipt((double)i)),
                                           ipt((double)G_core))));
    }
    th_pts[G] = hp;
    if (!(th_pts[0] == 0.0 && th_pts[G] >= ihi(half_pi))) {
        g_ah_bad = 1;
    }
    for (i = 0; i < G; i++) {
        cell_center_radius(th_pts[i], th_pts[i + 1], &tc_arr[i], &h_arr[i]);
        build_theta_slice(N, tc_arr[i], h_arr[i], S_iv, beta_iv, &sl[i]);
        precontract_y(Pw, &sl[i], &rcw[i]);
        if (use_d_poly && Pv != NULL) precontract_y(Pv, &sl[i], &rcv[i]);
        if (use_d_poly && Pa != NULL) precontract_y(Pa, &sl[i], &rca[i]);
    }

    /* Exact 1D Chebyshev boundary bound along theta = 0 (x=L or y=L):
     * On x=L (theta_x=0, cos(2p*0)=1): f(L, theta_y) = sum_q (sum_p c[p][q]) cos(2q theta_y),
     * so |f(L, y)| <= sum_q |sum_p c[p][q]|; symmetrically |f(x, L)| <= sum_p |sum_q c[p][q]|!
     * Eliminates O(h^5) wrapping on dOmega_L where Dirichlet collocation makes f ~ 1e-14.
     */
    double bdry_w0 = 0.0, bdry_v0 = 0.0, bdry_a0 = 0.0;
    {
        int K = N + 1, p, q;
        I swx = ipt(0.0), swy = ipt(0.0), svx = ipt(0.0), svy = ipt(0.0), sax = ipt(0.0), say = ipt(0.0);
        for (q = 0; q <= N; q++) {
            I rw = ipt(0.0), rv = ipt(0.0), ra = ipt(0.0);
            for (p = 0; p <= N; p++) {
                rw = iadd(rw, Pw->c[p * K + q]);
                if (use_d_poly && Pv != NULL) rv = iadd(rv, Pv->c[p * K + q]);
                if (use_d_poly && Pa != NULL) ra = iadd(ra, Pa->c[p * K + q]);
            }
            swx = iadd(swx, iabs_iv(rw));
            if (use_d_poly && Pv != NULL) svx = iadd(svx, iabs_iv(rv));
            if (use_d_poly && Pa != NULL) sax = iadd(sax, iabs_iv(ra));
        }
        for (p = 0; p <= N; p++) {
            I rw = ipt(0.0), rv = ipt(0.0), ra = ipt(0.0);
            for (q = 0; q <= N; q++) {
                rw = iadd(rw, Pw->c[p * K + q]);
                if (use_d_poly && Pv != NULL) rv = iadd(rv, Pv->c[p * K + q]);
                if (use_d_poly && Pa != NULL) ra = iadd(ra, Pa->c[p * K + q]);
            }
            swy = iadd(swy, iabs_iv(rw));
            if (use_d_poly && Pv != NULL) svy = iadd(svy, iabs_iv(rv));
            if (use_d_poly && Pa != NULL) say = iadd(say, iabs_iv(ra));
        }
        bdry_w0 = ah_dmax(ihi(swx), ihi(swy));
        if (use_d_poly && Pv != NULL) bdry_v0 = ah_dmax(ihi(svx), ihi(svy));
        if (use_d_poly && Pa != NULL) bdry_a0 = ah_dmax(ihi(sax), ihi(say));
    }
    double bdry_w = ihi(iadd(ipt(bdry_w0),
                        iadd(imul(ipt(bdry_v0), ipt(hd)),
                             imul(ipt(bdry_a0), ipt(0.5 * hd * hd)))));
    double bdry_v = with_deriv ? ihi(iadd(ipt(bdry_v0), imul(ipt(bdry_a0), ipt(hd)))) : 0.0;

    memset(out, 0, sizeof(*out));
    out->bdry_w_poly = bdry_w;
    out->bdry_v_poly = bdry_v;
    out->min_phi_rat = 1e9;
    out->min_psi_h = 1e9;

    I d_box_iv = iadd(d_iv, isym(hd));

    for (i = 0; i < G; i++) {
        for (j = 0; j < G; j++) {
            CellEval ce;
            eval_single_cell(h_arr[i], h_arr[j], hd, use_d_poly, with_deriv, R_boot, d_iv, d_box_iv,
                             Pw, Pv, Pa,
                             &sl[i], &sl[j], &rcw[j],
                             (use_d_poly && Pv != NULL) ? &rcv[j] : NULL,
                             (use_d_poly && Pa != NULL) ? &rca[j] : NULL, &ce);
            int need_split = (ce.rw_phi > tgt_rw_phi)
                          || (ce.rw_far_h > tgt_rw_far)
                          || (with_deriv && (ce.rv_phi > tgt_rv_phi || ce.rv_far_h > tgt_rv_far))
                          || (ce.r_lo < 0.39)
                          || (ce.p_lo < 0.50);
            if (need_split && max_depth > 0) {
                refine_cell_rec(0, max_depth, N, th_pts[i], th_pts[i + 1], th_pts[j], th_pts[j + 1], R_boot,
                                S_iv, beta_iv, d_iv, d_box_iv, hd, use_d_poly, with_deriv,
                                tgt_rw_phi, tgt_rw_far, tgt_rv_phi, tgt_rv_far, Pw, Pv, Pa, out);
            } else {
                out->rho_w = ah_dmax(out->rho_w, ce.rw_max);
                out->rho_w_phi = ah_dmax(out->rho_w_phi, ce.rw_phi);
                out->rho_w_far_h = ah_dmax(out->rho_w_far_h, ce.rw_far_h);
                out->rho_v = ah_dmax(out->rho_v, ce.rv_max);
                out->rho_v_phi = ah_dmax(out->rho_v_phi, ce.rv_phi);
                out->rho_v_far_h = ah_dmax(out->rho_v_far_h, ce.rv_far_h);
                out->max_ew = ah_dmax(out->max_ew, ce.ew_hi);
                out->max_v_inf = ah_dmax(out->max_v_inf, ce.v_hi);
                out->max_w_boot = ah_dmax(out->max_w_boot, ce.w_boot);
                out->max_v_boot = ah_dmax(out->max_v_boot, ce.v_boot);
                out->max_f_over_phi = ah_dmax(out->max_f_over_phi, ce.f_over_phi);
                out->max_dgew_over_phi = ah_dmax(out->max_dgew_over_phi, ce.dgew_over_phi);
                out->min_phi_rat = ah_dmin(out->min_phi_rat, ce.r_lo);
                out->min_psi_h = ah_dmin(out->min_psi_h, ce.p_lo);
                out->max_psi_rel = ah_dmax(out->max_psi_rel, ce.psi_rel);
            }
        }
    }

    free(th_pts); free(tc_arr); free(h_arr); free(sl); free(rcw); free(rcv); free(rca);
    return g_ah_bad ? AH_ERR_BAD_FP : AH_OK;
}

/* ==================== Conformal-Disk Separable Quadrature ==================== */
/* Computes certified M x M interval matrices M1, M2 (and optionally dM1),
 * plus certified ||Vt||_inf, ||dVt||_inf, dipole vector b_a = <z_y * Vt, e_a>,
 * and minimum radius r_min_out over all cells skipped as outside R_split.
 */

typedef struct {
    I M1[AH_MAX_M * AH_MAX_M];
    I M2[AH_MAX_M * AH_MAX_M];
    I dM1[AH_MAX_M * AH_MAX_M];
    I dip_b[AH_MAX_M];
    I zy_Vt_L2_sq;
    double vt_max;
    double dvt_max;
    double r_min_out;
} BSQuadOut;

/* Center-cancelled 2D Taylor-3 evaluation of even-even Chebyshev polynomial P at (phix, phiy) TMs:
 * Uses orthogonal 2x2 rotation recurrence (1 isincos instead of 2*N) and exact center-cancelled
 * 4th derivatives f40..f04 + O(h^5) Lagrange remainder from P->m5_c!
 */
static TM eval_cheb_at_phi_tm(const ChebPoly2D *P, const TM *phix, const TM *phiy, TMBox box) {
    int N = P->N, K = N + 1, p, q;
    double mx = imid(phix->c0), my = imid(phiy->c0);
    TM dpx = *phix; dpx.c0 = isub(phix->c0, ipt(mx));
    TM dpy = *phiy; dpy.c0 = isub(phiy->c0, ipt(my));
    double hx = imag(tm_bound(&dpx, box));
    double hy = imag(tm_bound(&dpy, box));

    I cx0[AH_MAX_K], cx1[AH_MAX_K], cx2[AH_MAX_K], cx3[AH_MAX_K], cx4[AH_MAX_K];
    I cy0[AH_MAX_K], cy1[AH_MAX_K], cy2[AH_MAX_K], cy3[AH_MAX_K], cy4[AH_MAX_K];
    I s1x, c1x, s1y, c1y;
    isincos(iscale(ipt(mx), 2.0), &s1x, &c1x);
    isincos(iscale(ipt(my), 2.0), &s1y, &c1y);
    I spx = ipt(0.0), cpx = ipt(1.0);
    I spy = ipt(0.0), cpy = ipt(1.0);
    for (p = 0; p <= N; p++) {
        if (p == 0) {
            cx0[0] = cy0[0] = ipt(1.0);
            cx1[0] = cx2[0] = cx3[0] = cx4[0] = ipt(0.0);
            cy1[0] = cy2[0] = cy3[0] = cy4[0] = ipt(0.0);
        } else {
            I ncx = isub(imul(cpx, c1x), imul(spx, s1x));
            I nsx = iadd(imul(spx, c1x), imul(cpx, s1x));
            I ncy = isub(imul(cpy, c1y), imul(spy, s1y));
            I nsy = iadd(imul(spy, c1y), imul(cpy, s1y));
            cpx = iiv(ah_dmax(-1.0, ilo(ncx)), ah_dmin(1.0, ihi(ncx)));
            spx = iiv(ah_dmax(-1.0, ilo(nsx)), ah_dmin(1.0, ihi(nsx)));
            cpy = iiv(ah_dmax(-1.0, ilo(ncy)), ah_dmin(1.0, ihi(ncy)));
            spy = iiv(ah_dmax(-1.0, ilo(nsy)), ah_dmin(1.0, ihi(nsy)));
            double k = (double)(2 * p), k2 = k * k, k3 = k2 * k, k4 = k2 * k2;
            cx0[p] = cpx; cx1[p] = ineg(iscale(spx, k)); cx2[p] = ineg(iscale(cpx, k2));
            cx3[p] = iscale(spx, k3); cx4[p] = iscale(cpx, k4);
            cy0[p] = cpy; cy1[p] = ineg(iscale(spy, k)); cy2[p] = ineg(iscale(cpy, k2));
            cy3[p] = iscale(spy, k3); cy4[p] = iscale(cpy, k4);
        }
    }

    I f00 = ipt(0.0), f10 = ipt(0.0), f01 = ipt(0.0);
    I f20 = ipt(0.0), f11 = ipt(0.0), f02 = ipt(0.0);
    I f30 = ipt(0.0), f21 = ipt(0.0), f12 = ipt(0.0), f03 = ipt(0.0);
    I f40 = ipt(0.0), f31 = ipt(0.0), f22 = ipt(0.0), f13 = ipt(0.0), f04 = ipt(0.0);
    for (p = 0; p <= N; p++) {
        I y0 = ipt(0.0), y1 = ipt(0.0), y2 = ipt(0.0), y3 = ipt(0.0), y4 = ipt(0.0);
        const I *row = &P->c[p * K];
        for (q = 0; q <= N; q++) {
            I c = row[q];
            y0 = iadd(y0, imul(c, cy0[q]));
            y1 = iadd(y1, imul(c, cy1[q]));
            y2 = iadd(y2, imul(c, cy2[q]));
            y3 = iadd(y3, imul(c, cy3[q]));
            y4 = iadd(y4, imul(c, cy4[q]));
        }
        f00 = iadd(f00, imul(cx0[p], y0));
        f10 = iadd(f10, imul(cx1[p], y0));
        f01 = iadd(f01, imul(cx0[p], y1));
        f20 = iadd(f20, imul(cx2[p], y0));
        f11 = iadd(f11, imul(cx1[p], y1));
        f02 = iadd(f02, imul(cx0[p], y2));
        f30 = iadd(f30, imul(cx3[p], y0));
        f21 = iadd(f21, imul(cx2[p], y1));
        f12 = iadd(f12, imul(cx1[p], y2));
        f03 = iadd(f03, imul(cx0[p], y3));
        f40 = iadd(f40, imul(cx4[p], y0));
        f31 = iadd(f31, imul(cx3[p], y1));
        f22 = iadd(f22, imul(cx2[p], y2));
        f13 = iadd(f13, imul(cx1[p], y3));
        f04 = iadd(f04, imul(cx0[p], y4));
    }

    TM dpx2 = tm_sq(&dpx, box);
    TM dpy2 = tm_sq(&dpy, box);
    TM dpxy = tm_mul(&dpx, &dpy, box);
    TM dpx3 = tm_mul(&dpx2, &dpx, box);
    TM dpy3 = tm_mul(&dpy2, &dpy, box);
    TM dpx2y = tm_mul(&dpx2, &dpy, box);
    TM dpxy2 = tm_mul(&dpx, &dpy2, box);
    TM res = tm_const(f00);
    TM t1 = tm_scale(&dpx, f10); res = tm_add(&res, &t1);
    TM t2 = tm_scale(&dpy, f01); res = tm_add(&res, &t2);
    TM t3 = tm_scale(&dpx2, iscale(f20, 0.5)); res = tm_add(&res, &t3);
    TM t4 = tm_scale(&dpxy, f11); res = tm_add(&res, &t4);
    TM t5 = tm_scale(&dpy2, iscale(f02, 0.5)); res = tm_add(&res, &t5);
    TM t6 = tm_scale(&dpx3, idiv(f30, ipt(6.0))); res = tm_add(&res, &t6);
    TM t7 = tm_scale(&dpx2y, iscale(f21, 0.5)); res = tm_add(&res, &t7);
    TM t8 = tm_scale(&dpxy2, iscale(f12, 0.5)); res = tm_add(&res, &t8);
    TM t9 = tm_scale(&dpy3, idiv(f03, ipt(6.0))); res = tm_add(&res, &t9);

    double hx2 = hx * hx, hx3 = hx2 * hx, hx4 = hx2 * hx2, hx5 = hx4 * hx;
    double hy2 = hy * hy, hy3 = hy2 * hy, hy4 = hy2 * hy2, hy5 = hy4 * hy;
    double r4 = (imag(f40) * hx4 + 4.0 * imag(f31) * hx3 * hy
               + 6.0 * imag(f22) * hx2 * hy2 + 4.0 * imag(f13) * hx * hy3
               + imag(f04) * hy4) / 24.0;
    double r5 = (P->m5_c[0] * hx5 + 5.0 * P->m5_c[1] * hx4 * hy + 10.0 * P->m5_c[2] * hx3 * hy2
               + 10.0 * P->m5_c[3] * hx2 * hy3 + 5.0 * P->m5_c[4] * hx * hy4 + P->m5_c[5] * hy5) / 120.0;
    res.rem = iadd(res.rem, isym(r4 + r5));
    return res;
}

static inline I ibessel_J_signed(int m, I x) {
    if (m >= 0) return ibessel_J_iv(m, x);
    return ((-m) % 2 == 1) ? ineg(ibessel_J_iv(-m, x)) : ibessel_J_iv(-m, x);
}

/* Precompute 1D degree-3 radial T1D of J_m(j_{m,k} * rho) / norm on cell [rc - hr, rc + hr]
 * Exact derivatives up to order 3 + global |J_m''''(x)| <= 1 => remainder jmk^4 * hr^4 / 24.
 */
static T1D bessel_radial_t1d(int m, I jmk, I norm, double rc, double hr) {
    I jm = jmk, jm2 = isq(jm), jm3 = imul(jm2, jm), jm4 = isq(jm2);
    I x0 = imul(jm, ipt(rc));
    I f0 = ibessel_J_iv(m, x0);
    I jm_m1 = ibessel_J_signed(m - 1, x0);
    I jm_p1 = ibessel_J_iv(m + 1, x0);
    I f1 = imul(iscale(isub(jm_m1, jm_p1), 0.5), jm);
    I jm_m2 = ibessel_J_signed(m - 2, x0);
    I jm_p2 = ibessel_J_iv(m + 2, x0);
    I f2 = imul(iscale(iadd(isub(jm_m2, iscale(f0, 2.0)), jm_p2), 0.25), jm2);
    I jm_m3 = ibessel_J_signed(m - 3, x0);
    I jm_p3 = ibessel_J_iv(m + 3, x0);
    I d3 = isub(iadd(isub(jm_m3, iscale(jm_m1, 3.0)), iscale(jm_p1, 3.0)), jm_p3);
    I f3 = imul(iscale(d3, 0.125), jm3);
    I inv_n = iinv(norm);
    T1D r;
    r.c0 = imul(f0, inv_n);
    r.c1 = imul(f1, inv_n);
    r.c2 = imul(iscale(f2, 0.5), inv_n);
    r.c3 = imul(idiv(f3, ipt(6.0)), inv_n);
    double hr2 = hr * hr, hr4 = hr2 * hr2;
    r.rem = isym(ihi(imul(jm4, inv_n)) * hr4 / 24.0);
    return r;
}

/* Exact monotone lower bound on |z(w)| over a (rho, theta) cell [rlo, rhi] x [tlo, thi] */
static double cayley_r_min_cell(double rlo, double rhi, double tlo, double R_val) {
    I c_max = icos(ipt(tlo));
    I r_iv = iiv(rlo, rhi);
    I d2_iv = iadd(ipt(1.0), iadd(iscale(imul(r_iv, c_max), 2.0), isq(r_iv)));
    double d2_hi = ihi(d2_iv);
    if (!(d2_hi > 0.0)) return 1e9;
    I num = iscale(iadd(ipt(1.0), isq(ipt(rlo))), 2.0);
    I ratio = isub(idiv(num, ipt(d2_hi)), ipt(1.0));
    if (ilo(ratio) <= 0.0) return 0.0;
    return ilo(imul(ipt(R_val), isqrt(ratio)));
}

/* Exact analytical projection of a 2D+d TM P(u, v, d) against cos(n*(tc + v)) over v in [-ht, ht] */
static inline void project_tm_fourier(const TM *P, I W0, I W1, I W2, I W3,
                                      I two_ht_iv, I dd_iv, I dd2_iv, T1D *accum) {
    I p00 = iadd(P->c0, iadd(imul(P->cd, dd_iv), imul(P->cdd, dd2_iv)));
    I p01 = iadd(P->cu, imul(P->cud, dd_iv));
    I p02 = iadd(P->cuu, imul(P->cuud, dd_iv));
    I p10 = iadd(P->cv, imul(P->cvd, dd_iv));
    I p11 = iadd(P->cuv, imul(P->cuvd, dd_iv));
    I p20 = iadd(P->cvv, imul(P->cvvd, dd_iv));

    T1D q;
    q.c0 = iadd(iadd(imul(W0, p00), imul(W1, p10)), iadd(imul(W2, p20), imul(W3, P->cvvv)));
    q.c1 = iadd(iadd(imul(W0, p01), imul(W1, p11)), imul(W2, P->cuvv));
    q.c2 = iadd(imul(W0, p02), imul(W1, P->cuuv));
    q.c3 = imul(W0, P->cuuu);
    q.rem = isym(ihi(two_ht_iv) * imag(P->rem));
    *accum = t1d_add(accum, &q);
}

/* Precomputed Fourier moments for a top-level theta cell */
typedef struct {
    I W0[AH_MAX_NMAX], W1[AH_MAX_NMAX], W2[AH_MAX_NMAX], W3[AH_MAX_NMAX];
} ThetaFourier;

/* Recursively integrate one (rho, theta) cell into V1_hat, V2_hat, dV_hat, dip_hat */
static void quad_cell_rec(
    int depth, int max_depth,
    int Nmax, int m_max, I S_iv, I beta_iv,
    I d_iv, double hd, int use_d_poly, int with_deriv, int with_dipole, double R_split,
    double rem_tol,
    double rlo, double rhi, double rc, double hr, I tc_iv, I ht_iv,
    const ThetaFourier *tf_pre, /* non-NULL only at depth == 0 */
    const ChebPoly2D *Pw, const ChebPoly2D *Pv, const ChebPoly2D *Pa,
    T1D *V1_hat, T1D *V2_hat, T1D *dV_hat, T1D *dip_hat,
    double *vt_max_io, double *dvt_max_io, double *r_min_out_io, I *zy_Vt_L2_sq_io)
{
    double tlo = ah_dmax(0.0, ilo(isub(tc_iv, ht_iv)));
    double r_cell_lo = cayley_r_min_cell(rlo, rhi, tlo, 3.0);

    /* Fast skip if entire cell is outside R_split */
    if (r_cell_lo >= R_split) {
        *r_min_out_io = ah_dmin(*r_min_out_io, r_cell_lo);
        return;
    }

    double ht_hi = ihi(ht_iv);
    I two_ht_iv = iscale(ht_iv, 2.0);
    TMBox box = {hr, ht_hi, hd};
    I alpha = irat(3, 20), R_iv = ipt(3.0), four_R2 = ipt(36.0);
    I dd_iv = isym(hd), dd2_iv = iiv(0.0, hd * hd), hd2_half = iiv(0.0, 0.5 * hd * hd);
    TM dd_tm = tm_const(ipt(0.0)); dd_tm.cd = ipt(1.0);
    TM d_tm = tm_const(d_iv); if (hd > 0.0) d_tm.cd = ipt(1.0);
    T1D one = t1d_const(ipt(1.0));
    TM one_tm = tm_const(ipt(1.0));
    TM rho_tm = tm_var_u(rc);
    TM rho2_tm = tm_sq(&rho_tm, box);
    TM om_rho2 = tm_sub(&one_tm, &rho2_tm);

    /* Exact degree-3 Taylor models of cos(theta) and sin(theta) centered at exact tc_iv */
    I s1, c1;
    isincos(tc_iv, &s1, &c1);
    double ht2 = ht_hi * ht_hi, ht4 = ht2 * ht2;
    T1D cth1, sth1;
    cth1.c0 = c1; cth1.c1 = ineg(s1); cth1.c2 = ineg(iscale(c1, 0.5));
    cth1.c3 = idiv(s1, ipt(6.0)); cth1.rem = isym(ht4 / 24.0);
    sth1.c0 = s1; sth1.c1 = c1; sth1.c2 = ineg(iscale(s1, 0.5));
    sth1.c3 = ineg(idiv(c1, ipt(6.0))); sth1.rem = isym(ht4 / 24.0);

    TM cth_tm = tm_from_t1d_pair(&one, &cth1, hr, ht_hi);
    TM sth_tm = tm_from_t1d_pair(&one, &sth1, hr, ht_hi);
    TM pr_rc = tm_mul(&rho_tm, &cth_tm, box);
    TM two_r_cth = tm_scale(&pr_rc, ipt(2.0));
    TM d2_tm = tm_add(&one_tm, &two_r_cth);
    d2_tm = tm_add(&d2_tm, &rho2_tm);
    I d2_bnd = tm_bound(&d2_tm, box);

    if (!(ilo(d2_bnd) > 0.015)) {
        if (depth < max_depth) {
            I ht2_iv = iscale(ht_iv, 0.5);
            quad_cell_rec(depth + 1, max_depth, Nmax, m_max, S_iv, beta_iv, d_iv, hd,
                          use_d_poly, with_deriv, with_dipole, R_split, rem_tol, rlo, rhi, rc, hr,
                          isub(tc_iv, ht2_iv), ht2_iv, NULL,
                          Pw, Pv, Pa, V1_hat, V2_hat, dV_hat, dip_hat,
                          vt_max_io, dvt_max_io, r_min_out_io, zy_Vt_L2_sq_io);
            quad_cell_rec(depth + 1, max_depth, Nmax, m_max, S_iv, beta_iv, d_iv, hd,
                          use_d_poly, with_deriv, with_dipole, R_split, rem_tol, rlo, rhi, rc, hr,
                          iadd(tc_iv, ht2_iv), ht2_iv, NULL,
                          Pw, Pv, Pa, V1_hat, V2_hat, dV_hat, dip_hat,
                          vt_max_io, dvt_max_io, r_min_out_io, zy_Vt_L2_sq_io);
            return;
        }
        *r_min_out_io = ah_dmin(*r_min_out_io, r_cell_lo);
        return;
    }

    TM inv_d2 = tm_inv(&d2_tm, box);
    TM zx_tm = tm_mul(&rho_tm, &sth_tm, box);
    zx_tm = tm_mul(&zx_tm, &inv_d2, box);
    zx_tm = tm_scale(&zx_tm, iscale(R_iv, 2.0));
    TM zy_tm = tm_mul(&om_rho2, &inv_d2, box);
    zy_tm = tm_scale(&zy_tm, R_iv);

    I zx_bnd = tm_bound(&zx_tm, box);
    I zy_bnd = tm_bound(&zy_tm, box);
    I r2_bnd = iadd(isq(zx_bnd), isq(zy_bnd));

    I inv_S = iinv(S_iv), inv_b = iinv(beta_iv);
    TM xs_tm = tm_scale(&zx_tm, inv_S);
    TM ys_tm = tm_scale(&zy_tm, inv_S);
    TM xix_tm = tm_asinh(&xs_tm, box); xix_tm = tm_scale(&xix_tm, inv_b);
    TM xiy_tm = tm_asinh(&ys_tm, box); xiy_tm = tm_scale(&xiy_tm, inv_b);
    I xix_b = tm_bound(&xix_tm, box), xiy_b = tm_bound(&xiy_tm, box);

    if (ihi(r2_bnd) > R_split * R_split || imag(xix_b) >= 0.985 || imag(xiy_b) >= 0.985) {
        if (depth < max_depth && r_cell_lo < R_split) {
            I ht2_iv = iscale(ht_iv, 0.5);
            quad_cell_rec(depth + 1, max_depth, Nmax, m_max, S_iv, beta_iv, d_iv, hd,
                          use_d_poly, with_deriv, with_dipole, R_split, rem_tol, rlo, rhi, rc, hr,
                          isub(tc_iv, ht2_iv), ht2_iv, NULL,
                          Pw, Pv, Pa, V1_hat, V2_hat, dV_hat, dip_hat,
                          vt_max_io, dvt_max_io, r_min_out_io, zy_Vt_L2_sq_io);
            quad_cell_rec(depth + 1, max_depth, Nmax, m_max, S_iv, beta_iv, d_iv, hd,
                          use_d_poly, with_deriv, with_dipole, R_split, rem_tol, rlo, rhi, rc, hr,
                          iadd(tc_iv, ht2_iv), ht2_iv, NULL,
                          Pw, Pv, Pa, V1_hat, V2_hat, dV_hat, dip_hat,
                          vt_max_io, dvt_max_io, r_min_out_io, zy_Vt_L2_sq_io);
            return;
        }
        *r_min_out_io = ah_dmin(*r_min_out_io, r_cell_lo);
        return;
    }

    TM phix_tm = tm_acos(&xix_tm, box);
    TM phiy_tm = tm_acos(&xiy_tm, box);
    TM jac_tm = tm_sq(&inv_d2, box);
    jac_tm = tm_scale(&jac_tm, four_R2);

    TM xm_d = tm_sub(&zx_tm, &d_tm);
    TM xp_d = tm_add(&zx_tm, &d_tm);
    TM y2 = tm_sq(&zy_tm, box);
    TM xm2 = tm_sq(&xm_d, box);
    TM xp2 = tm_sq(&xp_d, box);
    TM rp2 = tm_add(&xm2, &y2);
    TM rm2 = tm_add(&xp2, &y2);
    TM arp2 = tm_scale(&rp2, alpha);
    TM arm2 = tm_scale(&rm2, alpha);
    TM gp = tm_g_mE1(&arp2, box);
    TM gm = tm_g_mE1(&arm2, box);
    TM g0 = tm_mul(&gp, &gm, box);

    TM w_tm = eval_cheb_at_phi_tm(Pw, &phix_tm, &phiy_tm, box);
    TM v_tm = tm_const(ipt(0.0));
    if (use_d_poly && Pv != NULL) {
        TM v0_tm = eval_cheb_at_phi_tm(Pv, &phix_tm, &phiy_tm, box);
        TM ddv = tm_mul(&dd_tm, &v0_tm, box);
        w_tm = tm_add(&w_tm, &ddv);
        v_tm = v0_tm;
        if (Pa != NULL) {
            TM a0_tm = eval_cheb_at_phi_tm(Pa, &phix_tm, &phiy_tm, box);
            double a0_m = imid(a0_tm.c0);
            w_tm.cdd = iadd(w_tm.cdd, iscale(ipt(a0_m), 0.5));
            w_tm.rem = iadd(w_tm.rem, imul(tm_delta_bound(&a0_tm, a0_m, box), hd2_half));
            TM dda = tm_mul(&dd_tm, &a0_tm, box);
            v_tm = tm_add(&v0_tm, &dda);
        }
    }

    TM ew = tm_exp(&w_tm, box);
    TM phi2 = tm_mul(&g0, &ew, box);
    TM V_tm = tm_sub(&one_tm, &phi2);
    TM Vt_tm = tm_mul(&V_tm, &jac_tm, box);

    /* If Vt remainder is wide, subdivide in theta! */
    if (imag(Vt_tm.rem) > rem_tol && depth < max_depth) {
        I ht2_iv = iscale(ht_iv, 0.5);
        quad_cell_rec(depth + 1, max_depth, Nmax, m_max, S_iv, beta_iv, d_iv, hd,
                      use_d_poly, with_deriv, with_dipole, R_split, rem_tol, rlo, rhi, rc, hr,
                      isub(tc_iv, ht2_iv), ht2_iv, NULL,
                      Pw, Pv, Pa, V1_hat, V2_hat, dV_hat, dip_hat,
                      vt_max_io, dvt_max_io, r_min_out_io, zy_Vt_L2_sq_io);
        quad_cell_rec(depth + 1, max_depth, Nmax, m_max, S_iv, beta_iv, d_iv, hd,
                      use_d_poly, with_deriv, with_dipole, R_split, rem_tol, rlo, rhi, rc, hr,
                      iadd(tc_iv, ht2_iv), ht2_iv, NULL,
                      Pw, Pv, Pa, V1_hat, V2_hat, dV_hat, dip_hat,
                      vt_max_io, dvt_max_io, r_min_out_io, zy_Vt_L2_sq_io);
        return;
    }

    TM Vt2_tm = tm_sq(&Vt_tm, box);
    I vt_b = tm_bound(&Vt_tm, box);
    *vt_max_io = ah_dmax(*vt_max_io, ihi(vt_b));

    TM dVt_tm = tm_const(ipt(0.0));
    if (with_deriv) {
        TM dm_x = tm_sub(&d_tm, &zx_tm);
        TM dgp = tm_dg_mE1(&arp2, box);
        TM dgm = tm_dg_mE1(&arm2, box);
        TM t1 = tm_mul(&dm_x, &dgp, box); t1 = tm_mul(&t1, &gm, box);
        TM t2 = tm_mul(&xp_d, &gp, box);  t2 = tm_mul(&t2, &dgm, box);
        TM sm_g = tm_add(&t1, &t2);
        TM dg0 = tm_scale(&sm_g, iscale(alpha, 2.0));
        TM g0v = tm_mul(&g0, &v_tm, box);
        TM sum_d = tm_add(&dg0, &g0v);
        TM dV_tm = tm_mul(&sum_d, &ew, box);
        dV_tm = tm_scale(&dV_tm, ipt(-1.0));
        dVt_tm = tm_mul(&dV_tm, &jac_tm, box);
        *dvt_max_io = ah_dmax(*dvt_max_io, imag(tm_bound(&dVt_tm, box)));
    }

    TM zy_Vt = tm_const(ipt(0.0));
    if (with_dipole) {
        zy_Vt = tm_mul(&zy_tm, &Vt_tm, box);
        TM zy_Vt2 = tm_sq(&zy_Vt, box);
        TM r_zy2 = tm_mul(&rho_tm, &zy_Vt2, box);
        /* Fold any dd-dependent terms into (u, v) interval coefficients before exact 2D integration */
        TM r_zy2_d = r_zy2;
        r_zy2_d.c0  = iadd(r_zy2.c0,  iadd(imul(r_zy2.cd, dd_iv), imul(r_zy2.cdd, dd2_iv)));
        r_zy2_d.cu  = iadd(r_zy2.cu,  imul(r_zy2.cud, dd_iv));
        r_zy2_d.cv  = iadd(r_zy2.cv,  imul(r_zy2.cvd, dd_iv));
        r_zy2_d.cuu = iadd(r_zy2.cuu, imul(r_zy2.cuud, dd_iv));
        r_zy2_d.cuv = iadd(r_zy2.cuv, imul(r_zy2.cuvd, dd_iv));
        r_zy2_d.cvv = iadd(r_zy2.cvv, imul(r_zy2.cvvd, dd_iv));
        r_zy2_d.cd = r_zy2_d.cud = r_zy2_d.cvd = r_zy2_d.cdd = ipt(0.0);
        r_zy2_d.cuud = r_zy2_d.cuvd = r_zy2_d.cvvd = ipt(0.0);
        I cell_int = iscale(tm_integrate_2d_iv(&r_zy2_d, ipt(hr), ht_iv), 2.0);
        *zy_Vt_L2_sq_io = iadd(*zy_Vt_L2_sq_io, cell_int);
    }

    /* Exact analytical Fourier projection against cos(n*(tc + dt)) for n = 0..Nmax! */
    int n;
    for (n = 0; n <= Nmax; n++) {
        I W0, W1, W2, W3;
        if (tf_pre) {
            W0 = tf_pre->W0[n]; W1 = tf_pre->W1[n]; W2 = tf_pre->W2[n]; W3 = tf_pre->W3[n];
        } else {
            ah_fourier_moments(n, tc_iv, ht_iv, &W0, &W1, &W2, &W3);
        }

        project_tm_fourier(&Vt_tm,  W0, W1, W2, W3, two_ht_iv, dd_iv, dd2_iv, &V1_hat[n]);
        project_tm_fourier(&Vt2_tm, W0, W1, W2, W3, two_ht_iv, dd_iv, dd2_iv, &V2_hat[n]);
        if (with_deriv) {
            project_tm_fourier(&dVt_tm, W0, W1, W2, W3, two_ht_iv, dd_iv, dd2_iv, &dV_hat[n]);
        }
        if (with_dipole && n <= m_max) {
            project_tm_fourier(&zy_Vt, W0, W1, W2, W3, two_ht_iv, dd_iv, dd2_iv, &dip_hat[n]);
        }
    }
}

static AHStatus compute_bs_quadrature(
    const AHBesselSpec *sp,
    I S_iv, I beta_iv,
    I d_iv, double hd, int use_d_poly, int with_deriv, int with_dipole,
    double R_split, int Nr_scale, int Nt_scale,
    const ChebPoly2D *Pw, const ChebPoly2D *Pv, const ChebPoly2D *Pa,
    BSQuadOut *out)
{
    int M = sp->M;
    int Nmax = 2 * sp->m_max;
    if (M > AH_MAX_M || Nmax >= AH_MAX_NMAX) return AH_ERR_BAD_FP;
    int a, b, n, ir, it, sub;
    for (a = 0; a < M * M; a++) {
        out->M1[a] = ipt(0.0);
        out->M2[a] = ipt(0.0);
        out->dM1[a] = ipt(0.0);
    }
    for (a = 0; a < M; a++) out->dip_b[a] = ipt(0.0);
    out->zy_Vt_L2_sq = ipt(0.0);
    out->vt_max = 0.0;
    out->dvt_max = 0.0;
    out->r_min_out = 1e9;

    /* Exact dyadic 3-zone radial partition of [0, 1]:
     *   [0, 1/2], [1/2, 7/8], [7/8, 1]
     * Every cell endpoint r_lo, r_hi, midpoint rc, half-width hr, subcell midpoint rc_s,
     * shift, and subcell half-width hs is an EXACT dyadic binary64 rational (zero rounding
     * error in center or radius, verified explicitly at runtime for every cell and subcell!).
     */
    int Nr1, Nr2, Nr3;
    if (with_deriv) {
        Nr1 = 32; Nr2 = 24; Nr3 = 16; /* steps: 1/64, 1/64, 1/128 */
    } else if (with_dipole && Nr_scale >= 40) {
        Nr1 = 32; Nr2 = 96; Nr3 = 64; /* steps: 1/64, 1/256, 1/512 */
    } else if (with_dipole) {
        Nr1 = 32; Nr2 = 48; Nr3 = 32; /* steps: 1/64, 1/128, 1/256 */
    } else {
        Nr1 = 32; Nr2 = 24; Nr3 = 16; /* steps: 1/64, 1/64, 1/128 */
    }
    int Nr_tot = Nr1 + Nr2 + Nr3;
    double *r_pts = (double *)malloc((size_t)(Nr_tot + 1) * sizeof(double));

    /* 3-zone graded exact partition of [0, pi]:
     *   [0, 3*pi/5], [3*pi/5, 17*pi/20], [17*pi/20, pi]
     */
    int Nt1 = with_deriv ? 24 : Nt_scale;
    int Nt2 = with_deriv ? 24 : Nt_scale;
    int Nt3 = with_deriv ? 24 : (with_dipole ? 2 * Nt_scale : Nt_scale);
    int Nt_tot = Nt1 + Nt2 + Nt3;
    I *tc_arr = (I *)malloc((size_t)Nt_tot * sizeof(I));
    I *ht_arr = (I *)malloc((size_t)Nt_tot * sizeof(I));
    ThetaFourier *tf_arr = (ThetaFourier *)malloc((size_t)Nt_tot * sizeof(ThetaFourier));
    if (!r_pts || !tc_arr || !ht_arr || !tf_arr) {
        free(r_pts); free(tc_arr); free(ht_arr); free(tf_arr);
        return AH_ERR_BAD_FP;
    }

    double dr1 = 0.5 / (double)Nr1;
    double dr2 = 0.375 / (double)Nr2;
    double dr3 = 0.125 / (double)Nr3;
    for (ir = 0; ir <= Nr1; ir++) r_pts[ir] = (double)ir * dr1;
    for (ir = 1; ir <= Nr2; ir++) r_pts[Nr1 + ir] = 0.5 + (double)ir * dr2;
    for (ir = 1; ir <= Nr3; ir++) r_pts[Nr1 + Nr2 + ir] = 0.875 + (double)ir * dr3;
    if (!(r_pts[0] == 0.0 && r_pts[Nr1] == 0.5 && r_pts[Nr1 + Nr2] == 0.875 && r_pts[Nr_tot] == 1.0)) {
        g_ah_bad = 1;
    }

    I pi_iv = ah_pi();
    I t_sp1 = imul(pi_iv, irat(3, 5));   /* 0.60*pi */
    I t_sp2 = imul(pi_iv, irat(17, 20)); /* 0.85*pi */
    I dt1 = idiv(t_sp1, ipt((double)Nt1));
    I dt2 = idiv(isub(t_sp2, t_sp1), ipt((double)Nt2));
    I dt3 = idiv(isub(pi_iv, t_sp2), ipt((double)Nt3));
    for (it = 0; it < Nt1; it++) {
        tc_arr[it] = imul(dt1, iadd(ipt((double)it), ipt(0.5)));
        ht_arr[it] = iscale(dt1, 0.5);
    }
    for (it = 0; it < Nt2; it++) {
        tc_arr[Nt1 + it] = iadd(t_sp1, imul(dt2, iadd(ipt((double)it), ipt(0.5))));
        ht_arr[Nt1 + it] = iscale(dt2, 0.5);
    }
    for (it = 0; it < Nt3; it++) {
        tc_arr[Nt1 + Nt2 + it] = iadd(t_sp2, imul(dt3, iadd(ipt((double)it), ipt(0.5))));
        ht_arr[Nt1 + Nt2 + it] = iscale(dt3, 0.5);
    }
    /* Precompute exact Fourier moments ONCE per theta cell! */
    for (it = 0; it < Nt_tot; it++) {
        for (n = 0; n <= Nmax; n++) {
            ah_fourier_moments(n, tc_arr[it], ht_arr[it],
                               &tf_arr[it].W0[n], &tf_arr[it].W1[n],
                               &tf_arr[it].W2[n], &tf_arr[it].W3[n]);
        }
    }

    double rem_tol = with_deriv ? 5e-4 : (with_dipole ? 2e-6 : 2e-5);
    int max_qdep = with_deriv ? 1 : 2;

    T1D V1_hat[AH_MAX_NMAX], V2_hat[AH_MAX_NMAX], dV_hat[AH_MAX_NMAX], dip_hat[AH_MAX_NMAX];
    T1D V1_sh[AH_MAX_NMAX], V2_sh[AH_MAX_NMAX], dV_sh[AH_MAX_NMAX], dip_sh[AH_MAX_NMAX];
    T1D phi_r[AH_MAX_M];

    for (ir = 0; ir < Nr_tot; ir++) {
        double rlo = r_pts[ir], rhi = r_pts[ir + 1];
        double rc = 0.5 * (rlo + rhi);
        double hr = 0.5 * (rhi - rlo);
        /* Verify exact dyadic midpoint & half-width with ZERO rounding error */
        I chk_lo = isub(ipt(rc), ipt(hr));
        I chk_hi = iadd(ipt(rc), ipt(hr));
        if (!(rlo < rhi && ilo(chk_lo) == rlo && ihi(chk_lo) == rlo
              && ilo(chk_hi) == rhi && ihi(chk_hi) == rhi)) {
            g_ah_bad = 1;
        }

        for (n = 0; n <= Nmax; n++) {
            V1_hat[n] = t1d_const(ipt(0.0));
            V2_hat[n] = t1d_const(ipt(0.0));
            dV_hat[n] = t1d_const(ipt(0.0));
            dip_hat[n] = t1d_const(ipt(0.0));
        }

        for (it = 0; it < Nt_tot; it++) {
            quad_cell_rec(0, max_qdep, Nmax, sp->m_max, S_iv, beta_iv, d_iv, hd,
                          use_d_poly, with_deriv, with_dipole, R_split, rem_tol, rlo, rhi, rc, hr,
                          tc_arr[it], ht_arr[it], &tf_arr[it],
                          Pw, Pv, Pa, V1_hat, V2_hat, dV_hat, dip_hat,
                          &out->vt_max, &out->dvt_max, &out->r_min_out, &out->zy_Vt_L2_sq);
        }

        /* Integrate radially over 2 exact dyadic sub-intervals [rlo, rc] and [rc, rhi] */
        for (sub = 0; sub < 2; sub++) {
            double sub_lo = (sub == 0) ? rlo : rc;
            double sub_hi = (sub == 0) ? rc  : rhi;
            double hs = 0.5 * hr;
            double shift = (sub == 0) ? (-hs) : hs;
            double rc_s = rc + shift;
            /* Verify exact subcell midpoint, shift, and half-width in both directions */
            I chk_rc = iadd(ipt(rc), ipt(shift));
            I chk_slo = isub(ipt(rc_s), ipt(hs));
            I chk_shi = iadd(ipt(rc_s), ipt(hs));
            if (!(ilo(chk_rc) == rc_s && ihi(chk_rc) == rc_s
                  && ilo(chk_slo) == sub_lo && ihi(chk_slo) == sub_lo
                  && ilo(chk_shi) == sub_hi && ihi(chk_shi) == sub_hi)) {
                g_ah_bad = 1;
            }
            T1D rho_1d;
            rho_1d.c0 = ipt(rc_s); rho_1d.c1 = ipt(1.0); rho_1d.c2 = ipt(0.0); rho_1d.c3 = ipt(0.0); rho_1d.rem = ipt(0.0);

            for (n = 0; n <= Nmax; n++) {
                V1_sh[n] = t1d_shift_iv(&V1_hat[n], ipt(shift));
                V2_sh[n] = t1d_shift_iv(&V2_hat[n], ipt(shift));
                if (with_deriv) dV_sh[n] = t1d_shift_iv(&dV_hat[n], ipt(shift));
                if (with_dipole && n <= sp->m_max) dip_sh[n] = t1d_shift_iv(&dip_hat[n], ipt(shift));
            }
            for (a = 0; a < M; a++) {
                phi_r[a] = bessel_radial_t1d(sp->m[a], sp->jmk[a], sp->norm[a], rc_s, hs);
            }

            I hs_int = ipt(hs);
            I hs_int2 = isq(hs_int);
            for (a = 0; a < M; a++) {
                T1D r_pa = t1d_mul(&rho_1d, &phi_r[a], hs);
                if (with_dipole) {
                    T1D prod_b = t1d_mul(&r_pa, &dip_sh[sp->m[a]], hs);
                    I inner = iadd(prod_b.c0, iadd(idiv(imul(prod_b.c2, hs_int2), ipt(3.0)), prod_b.rem));
                    out->dip_b[a] = iadd(out->dip_b[a], iscale(imul(hs_int, inner), 4.0));
                }
                for (b = a; b < M; b++) {
                    int md = sp->m[a] - sp->m[b];
                    if (md < 0) md = -md;
                    int ms = sp->m[a] + sp->m[b];
                    T1D papb = t1d_mul(&r_pa, &phi_r[b], hs);

                    T1D v1_comb = t1d_add(&V1_sh[md], &V1_sh[ms]);
                    T1D i1 = t1d_mul(&papb, &v1_comb, hs);
                    I in1 = iadd(i1.c0, iadd(idiv(imul(i1.c2, hs_int2), ipt(3.0)), i1.rem));
                    out->M1[a * M + b] = iadd(out->M1[a * M + b], iscale(imul(hs_int, in1), 2.0));

                    T1D v2_comb = t1d_add(&V2_sh[md], &V2_sh[ms]);
                    T1D i2 = t1d_mul(&papb, &v2_comb, hs);
                    I in2 = iadd(i2.c0, iadd(idiv(imul(i2.c2, hs_int2), ipt(3.0)), i2.rem));
                    out->M2[a * M + b] = iadd(out->M2[a * M + b], iscale(imul(hs_int, in2), 2.0));

                    if (with_deriv) {
                        T1D dv_comb = t1d_add(&dV_sh[md], &dV_sh[ms]);
                        T1D id_t = t1d_mul(&papb, &dv_comb, hs);
                        I ind = iadd(id_t.c0, iadd(idiv(imul(id_t.c2, hs_int2), ipt(3.0)), id_t.rem));
                        out->dM1[a * M + b] = iadd(out->dM1[a * M + b], iscale(imul(hs_int, ind), 2.0));
                    }
                }
            }
        }
    }

    free(r_pts); free(tc_arr); free(ht_arr); free(tf_arr);

    for (a = 0; a < M; a++) {
        for (b = a + 1; b < M; b++) {
            out->M1[b * M + a] = out->M1[a * M + b];
            out->M2[b * M + a] = out->M2[a * M + b];
            out->dM1[b * M + a] = out->dM1[a * M + b];
        }
    }

    return g_ah_bad ? AH_ERR_BAD_FP : AH_OK;
}

/* ==================== Exact Closed-Form Ladyzhenskaya L^2(D) Bounds ==================== */

static I ladyzhenskaya_int_weight_sq(double R_split) {
    I B = iadd(ipt(R_split), ipt(3.0));
    I B5 = imul(isq(B), imul(isq(B), B));
    I B6 = imul(B5, B);
    I fB = isub(idiv(B6, ipt(6.0)), idiv(iscale(B5, 3.0), ipt(5.0)));
    I f0 = irat(-243, 10);
    return imul(idiv(ah_pi(), ipt(36.0)), isub(fB, f0));
}

/* Rigorous upper bounds on ||h||_{L^2(W, |z|<=R_split)} and ||Phi||_{L^2(W, |z|<=R_split)}
 * via monotone Riemann sums, where h(r) = (1 + r^2/64)^{-2} and W(r) = (r+3)^4 / 36 on R^2_+.
 */
static void ladyzhenskaya_barrier_L2(double R_split, I *h_L2_out, I *phi_L2_out) {
    I pi_36 = idiv(ah_pi(), ipt(36.0));
    int N1 = 128, k;
    I dr1 = idiv(ipt(R_split), ipt((double)N1));
    I h_sq = ipt(0.0);
    for (k = 0; k < N1; k++) {
        I r0 = iscale(dr1, (double)k);
        I r1 = iscale(dr1, (double)(k + 1));
        I h0 = eval_h_poly(isq(r0));
        I b1 = iadd(r1, ipt(3.0));
        I w1 = imul(isq(isq(b1)), r1);
        h_sq = iadd(h_sq, imul(dr1, imul(isq(h0), w1)));
    }
    h_sq = imul(pi_36, h_sq);

    /* ||Phi||_{L^2(W)}^2: split at r = 6 */
    I K0_175, K1_175;
    ibessel_K01(irat(7, 4), &K0_175, &K1_175);
    I phi_sq = imul(isq(iscale(K0_175, 2.0)), ladyzhenskaya_int_weight_sq(6.0));
    if (R_split > 6.0) {
        int N2 = 64;
        I dr2 = idiv(isub(ipt(R_split), ipt(6.0)), ipt((double)N2));
        I gam = irat(7, 10), a2 = irat(25, 4), dmax = irat(8, 5);
        I ring = ipt(0.0);
        for (k = 0; k < N2; k++) {
            I r0 = iadd(ipt(6.0), iscale(dr2, (double)k));
            I r1 = iadd(ipt(6.0), iscale(dr2, (double)(k + 1)));
            I s0 = isqrt(iadd(isq(isub(r0, dmax)), a2));
            I K0_0, K1_0;
            ibessel_K01_pt(ilo(imul(gam, s0)), &K0_0, &K1_0);
            I p2 = iscale(K0_0, 2.0);
            I b1 = iadd(r1, ipt(3.0));
            I w1 = imul(isq(isq(b1)), r1);
            ring = iadd(ring, imul(dr2, imul(isq(p2), w1)));
        }
        phi_sq = iadd(phi_sq, imul(pi_36, ring));
    }
    *h_L2_out = isqrt(h_sq);
    *phi_L2_out = isqrt(phi_sq);
}

static I ladyzhenskaya_ext_L2_sq(I C_coeff, I gam, double A) {
    I lam = iscale(gam, 2.0);
    I inv_l = iinv(lam);
    I B = iadd(ipt(A), ipt(3.0));
    I B2 = isq(B), B3 = imul(B2, B), B4 = isq(B2);
    I l2 = isq(inv_l), l3 = imul(l2, inv_l), l4 = isq(l2);
    I poly = iadd(B4, iadd(imul(iscale(B3, 4.0), inv_l),
                  iadd(imul(iscale(B2, 12.0), l2),
                  iadd(imul(iscale(B, 24.0), l3), iscale(l4, 24.0)))));
    I e_la = iexp(ineg(imul(lam, ipt(A))));
    I pi2 = isq(ah_pi());
    I pref = idiv(pi2, iscale(gam, 72.0));
    return imul(imul(pref, isq(C_coeff)), imul(imul(e_la, inv_l), poly));
}

/* ==================== Point & Box Certification Drivers ==================== */

typedef struct {
    double mu1_lo, mu1_hi;
    double mu2_hi;
    double gap_lo;
    double slope_hi;
    double c_star_lo, c_star_hi;
    double rho_w, delta_w, delta_K;
    double rho_v, delta_v, delta_Kp;
    double min_phi_rat;
} AHCertRes;

typedef struct {
    int sabotage_residual;
    int sabotage_barrier;
    int sabotage_cholesky_mu1;
    int sabotage_cholesky_mu2;
    int sabotage_sign_lo;
    int sabotage_sign_hi;
    int sabotage_gap;
    int sabotage_slope;
    int sabotage_dipole;
} AHSabFlags;

static AHStatus certify_item(
    const AHBesselSpec *sp,
    int N, int G_res, int Nr, int Nt,
    I S_iv, I beta_iv,
    I d_iv, double hd, int use_d_poly, int with_deriv, int with_dipole,
    int req_sign, /* +1 => mu1 > 1, -1 => mu1 < 1, 0 => no sign req */
    double R_split,
    const double *cw, const double *cv, const double *ca,
    const double *v1_approx,
    const AHSabFlags *sab,
    AHCertRes *res)
{
    memset(res, 0, sizeof(*res));
    g_ah_bad = 0;
    ah_check_mxcsr_up();

    I L_iv = imul(S_iv, isinh(beta_iv));
    AHApriori ap;
    AHStatus st = certify_apriori(L_iv, &ap);
    if (st != AH_OK) return st;

    ChebPoly2D Pw, Pv, Pa;
    build_cheb_poly2d(N, cw, &Pw);
    if (use_d_poly && cv != NULL) build_cheb_poly2d(N, cv, &Pv);
    if (use_d_poly && ca != NULL) build_cheb_poly2d(N, ca, &Pa);

    double R_boot = with_deriv ? 10.0 : 14.0;
    TaubesScanOut sc;
    double tgt_rw_phi = with_deriv ? 8.0e-5 : (with_dipole ? (use_d_poly ? 1.0e-5 : 3.0e-7) : 2.0e-5);
    double tgt_rw_far = with_deriv ? 4.0e-6 : (with_dipole ? (use_d_poly ? 2.0e-6 : 8.0e-8) : 4.0e-6);
    double tgt_rv_phi = 2.0e-4;
    double tgt_rv_far = 1.5e-5;
    int max_dep = with_deriv ? 2 : ((with_dipole && !use_d_poly) ? 0 : 2);
    st = scan_taubes_domain(N, G_res, S_iv, beta_iv, d_iv, hd, use_d_poly, with_deriv, R_boot,
                            tgt_rw_phi, tgt_rw_far, tgt_rv_phi, tgt_rv_far, max_dep,
                            &Pw, (use_d_poly && cv != NULL) ? &Pv : NULL,
                            (use_d_poly && ca != NULL) ? &Pa : NULL, &sc);
    if (st != AH_OK) return st;

    if (sab && sab->sabotage_residual) { sc.rho_w += 0.5; sc.rho_w_phi += 0.5; sc.rho_w_far_h += 0.5; }
    if (sab && sab->sabotage_barrier) sc.min_phi_rat = ilo(isub(ipt(sc.min_phi_rat), ipt(0.6)));

    /* 1. Verify global analytic barrier Phi and Psi_p positivity */
    double min_phi_global = ah_dmin(sc.min_phi_rat, ilo(ap.phi_ratio_ext));
    res->rho_w = sc.rho_w;
    res->rho_v = sc.rho_v;
    res->min_phi_rat = min_phi_global;
    if (!(min_phi_global > 0.35 && sc.min_psi_h > 0.45 && sc.max_psi_rel < 8.0)) return AH_ERR_BARRIER;

    /* Upper bounds on ||Phi||_inf <= 2*K0(1.75), ||Psi_p||_inf <= 1 + 12*K0(1.75),
     * and lower bound on h(r) = (1 + r^2/64)^{-2} on dOmega_L */
    I K0_175, K1_175;
    ibessel_K01(irat(7, 4), &K0_175, &K1_175);
    I phi_max = iscale(K0_175, 2.0);
    I psi_max = iadd(ipt(1.0), iscale(K0_175, 12.0));
    I h_bdry = eval_h_poly(iscale(isq(L_iv), 2.0)); /* r^2 <= 2 L^2 on dOmega_L */
    I h_bdry_lo = ipt(ilo(h_bdry));

    /* 2. Stage 2A: Two-term nonlinear comparison B_0 = eps0_phi * Phi + eps0_h * Psi_p on Omega_L:
     *    (-Delta + g0 e^{w_bar}) B_0 - 0.5 g0 e^{w_bar} B_0^2 >= rho_w_phi * Phi + rho_w_far_h * h >= |R_w|
     */
    I c_phi = ipt(min_phi_global);
    I c_psi = ipt(sc.min_psi_h);
    I bdry0 = iadd(ap.bdry_w0, ipt(sc.bdry_w_poly));
    I bdry0_h = idiv(bdry0, h_bdry_lo);
    I eps0_h   = idiv(ipt(sc.rho_w_far_h), iscale(c_psi, 0.90));
    if (ihi(bdry0_h) > ihi(eps0_h)) eps0_h = bdry0_h;
    I eps0_phi = idiv(iadd(ipt(sc.rho_w_phi), imul(ipt(sc.max_ew), iscale(isq(eps0_h), 15.0))), iscale(c_phi, 0.85));
    I B0_max = iadd(imul(eps0_phi, phi_max), imul(eps0_h, psi_max));
    I half_ew_B0 = imul(iscale(ipt(sc.max_ew), 0.5), B0_max);
    I lhs0_phi = isub(imul(c_phi, eps0_phi), imul(half_ew_B0, iadd(eps0_phi, iscale(eps0_h, 6.0))));
    I lhs0_h   = isub(imul(c_psi, eps0_h),   imul(half_ew_B0, eps0_h));
    if (!(ilo(lhs0_phi) >= sc.rho_w_phi && ilo(lhs0_h) >= sc.rho_w_far_h && ihi(B0_max) < 0.05))
        return AH_ERR_RESIDUAL;

    /* 3. 1-step exterior bootstrap on |z| = R_boot */
    I K0_pboot, K1_pboot;
    {
        I s_boot = isqrt(iadd(isq(isub(ipt(R_boot), irat(8, 5))), irat(25, 4)));
        ibessel_K01_pt(ilo(imul(irat(7, 10), s_boot)), &K0_pboot, &K1_pboot);
    }
    I phi_boot = iscale(K0_pboot, 2.0);
    I psi_p_boot = iadd(eval_h_poly(isq(ipt(R_boot))), iscale(K0_pboot, 12.0));
    I delta0_boot = iadd(imul(eps0_phi, phi_boot), imul(eps0_h, psi_p_boot));
    I u0_boot = iscale(iE1_pt(ilo(imul(irat(3, 20), isq(isub(ipt(R_boot), irat(8, 5)))))), 2.0);
    I t1 = iadd(iadd(ipt(sc.max_w_boot), delta0_boot), u0_boot);
    I gam_b = with_deriv ? irat(49, 50) : irat(999, 1000);
    I chk1 = idiv(isub(ipt(1.0), iexp(ineg(t1))), t1);
    if (!(ilo(chk1) > ihi(isq(gam_b)))) return AH_ERR_RESIDUAL;

    I K0_bR, K1_bR, K0_bL, K1_bL;
    ibessel_K01(imul(gam_b, ipt(R_boot)), &K0_bR, &K1_bR);
    ibessel_K01(imul(gam_b, L_iv), &K0_bL, &K1_bL);
    I C_ext_w = idiv(t1, K0_bR);
    I u_L1 = imul(C_ext_w, K0_bL);
    I u0_L = iscale(iE1_pt(ilo(imul(irat(3, 20), isq(isub(L_iv, irat(8, 5)))))), 2.0);
    I bdry1 = iadd(iadd(u_L1, u0_L), ipt(sc.bdry_w_poly));
    I bdry1_h = idiv(bdry1, h_bdry_lo);

    /* Stage 2B: Re-run two-term comparison with bootstrapped boundary bound! */
    I eps1_h   = idiv(ipt(sc.rho_w_far_h), iscale(c_psi, 0.95));
    if (ihi(bdry1_h) > ihi(eps1_h)) eps1_h = bdry1_h;
    I eps1_phi = idiv(iadd(ipt(sc.rho_w_phi), imul(ipt(sc.max_ew), iscale(isq(eps1_h), 15.0))), iscale(c_phi, 0.92));
    I delta_w = iadd(imul(eps1_phi, phi_max), imul(eps1_h, psi_max));
    I half_ew_B1 = imul(iscale(ipt(sc.max_ew), 0.5), delta_w);
    I lhs1_phi = isub(imul(c_phi, eps1_phi), imul(half_ew_B1, iadd(eps1_phi, iscale(eps1_h, 6.0))));
    I lhs1_h   = isub(imul(c_psi, eps1_h),   imul(half_ew_B1, eps1_h));
    if (!(ilo(lhs1_phi) >= sc.rho_w_phi && ilo(lhs1_h) >= sc.rho_w_far_h && ihi(delta_w) < 0.01))
        return AH_ERR_RESIDUAL;

    /* Check true barrier positivity (-Delta + exp(u_d)) Phi / Phi > 0.35 and Psi_p / h > 0.45
     * using exact downward-rounded interval subtraction (zero raw double '-' under FE_UPWARD!).
     */
    I d_phi2 = imul(ipt(sc.max_ew), isub(iexp(delta_w), ipt(1.0)));
    double min_phi_true = ilo(isub(ipt(min_phi_global), d_phi2));
    double min_psi_true_h = ilo(isub(ipt(sc.min_psi_h), imul(d_phi2, ipt(sc.max_psi_rel))));
    if (!(min_phi_true > 0.35 && min_psi_true_h > 0.45)) return AH_ERR_BARRIER;

    res->rho_w = sc.rho_w;
    res->delta_w = ihi(delta_w);
    res->min_phi_rat = min_phi_true;

    /* 4. Two-term derivative enclosure for boxes (with_deriv = 1) with 1-step exterior bootstrap */
    I eps_v_phi = ipt(0.0);
    I eps_v_h   = ipt(0.0);
    I delta_v   = ipt(0.0);
    I C_ext_v   = ipt(0.0);
    I C_ext_dv  = ipt(0.0);
    I gam_v     = irat(19, 20); /* 0.95 */
    if (with_deriv) {
        /* Rigorous exterior forcing bound for ALL |z| = r >= R_boot (= 10.0) and d in [0.8, 1.6]:
         * Since r_pm >= r - 1.6 >= 8.4, u_d < 0 => e^{w_d} = e^{u_d - u_0} < e^{-u_0} <= ew_ext10,
         * and g'(t) = g(t) e^{-t}/t <= e^{-t}/t, we have:
         *   |(dg0) e^{w_d}| <= (4/(r - 1.6)) ew_ext10 e^{-0.15(r-1.6)^2} <= G(r) := dg0_coeff * e^{-0.15(r-1.6)^2},
         *   |ds0|           <= 16 * 0.15^2 * (r - 1.6) e^{-0.15(r-1.6)^2} = (9/25)(r-1.6) e^{-0.15(r-1.6)^2},
         * so |f_d(z)| <= F(r) := (dg0_coeff + (9/25)(r - 1.6)) e^{-0.15(r-1.6)^2} for ALL |z| >= 10.
         */
        I r10_m = isub(ipt(R_boot), irat(8, 5)); /* 8.4 */
        I arg10 = imul(irat(3, 20), isq(r10_m));
        I e_g10 = iexp(ineg(arg10));
        I ew_ext10 = iexp(iscale(iE1_pt(ilo(arg10)), 2.0));
        I dg0_coeff = imul(idiv(ipt(4.0), r10_m), ew_ext10);
        I G10 = imul(dg0_coeff, e_g10);
        I ds0_10 = imul(imul(irat(9, 25), r10_m), e_g10);
        I F10 = iadd(G10, ds0_10);

        /* Upper bound on d/dr log F(r) for all r >= 10 (strictly negative, <= -2.41):
         *   (9/25) / (dg0_coeff + (9/25)*8.4) - (3/10)*8.4
         */
        I dlogF_hi = isub(idiv(irat(9, 25), iadd(ipt(ilo(dg0_coeff)), imul(irat(9, 25), r10_m))),
                          imul(irat(3, 10), r10_m));

        /* For all r >= 10, s_pm <= sqrt((r+1.6)^2 + 6.25) <= r + 2.0 (since 0.8*r >= 8 > 4.81),
         * so Phi(z) >= 2 K0(0.7*(r + 2)). Verify d/dr log(F(r)/K0(0.7(r+2))) < 0 for all r >= 10!
         */
        I K0_84, K1_84;
        ibessel_K01(imul(irat(7, 10), iadd(ipt(R_boot), ipt(2.0))), &K0_84, &K1_84);
        I dlogPhi_lo = ineg(imul(irat(7, 10), idiv(K1_84, K0_84)));
        if (!(ihi(dlogF_hi) < ilo(dlogPhi_lo))) return AH_ERR_RESIDUAL;
        I mf_ext = idiv(F10, iscale(K0_84, 2.0));

        /* On [-10, 10]^2, bound |f_d| <= |f_bar| + |(dg0) e^{w_bar}| * (e^{delta_w} - 1)
         * separately (never multiplying a signed sum by e^{delta_w}!).
         */
        I mf_scan = iadd(ipt(sc.max_f_over_phi),
                         imul(ipt(sc.max_dgew_over_phi), isub(iexp(delta_w), ipt(1.0))));
        double mf_num = ah_dmax(ihi(mf_scan), ihi(mf_ext));
        I M_f = idiv(ipt(mf_num), ipt(min_phi_true));
        I K0_pL, K1_pL;
        ibessel_K01(imul(irat(7, 10), isub(L_iv, irat(8, 5))), &K0_pL, &K1_pL);
        I bdry_v0 = iadd(imul(M_f, iscale(K0_pL, 2.0)), ipt(sc.bdry_v_poly));

        /* Pointwise coupling error: |dg0*(e^{u_d}-e^{w_bar}) + g0*(e^{u_d}-e^{w_bar})*v_bar|
         * <= (2 + max_v_inf) * max_ew * e^{delta_w} * ((eps1_phi + 6 eps1_h)*Phi + eps1_h*h) */
        I M_err = imul(iadd(ipt(2.0), ipt(sc.max_v_inf)), imul(ipt(sc.max_ew), iexp(delta_w)));
        I rho_v_eff_phi = iadd(ipt(sc.rho_v_phi), imul(M_err, iadd(eps1_phi, iscale(eps1_h, 6.0))));
        I rho_v_eff_h   = iadd(ipt(sc.rho_v_far_h), imul(M_err, eps1_h));

        /* Stage 1 for v_d */
        I bdry_v0_h = idiv(bdry_v0, h_bdry_lo);
        I eps_v0_phi = idiv(rho_v_eff_phi, ipt(min_phi_true));
        I eps_v0_h   = idiv(rho_v_eff_h, ipt(min_psi_true_h));
        if (ihi(bdry_v0_h) > ihi(eps_v0_h)) eps_v0_h = bdry_v0_h;

        /* 1-step exterior bootstrap for v_d on |z| >= R_boot (= 10.0) with gamma_v = 0.95:
         * Verify d/dr log(F(r) / K0(0.95 r)) < 0 for ALL r >= 10 (via decreasing K1/K0),
         * AND (1 - t1 - 0.95^2) * B_v10 > F(10), proving
         *   |f_d(z)| <= F(r) <= F(10) K0(0.95 r)/K0(9.5) < margin_v * B_v10 * K0(0.95 r)/K0(9.5)
         * throughout the ENTIRE exterior |z| >= 10!
         */
        I B_v10 = iadd(ipt(sc.max_v_boot), iadd(imul(eps_v0_phi, phi_boot), imul(eps_v0_h, psi_p_boot)));
        if (ihi(B_v10) < 1.4e-3) B_v10 = ipt(1.4e-3);
        I eud_10 = isub(ipt(1.0), t1);
        I margin_v = isub(eud_10, isq(gam_v));
        I K0_v10, K1_v10, K0_vL, K1_vL;
        ibessel_K01(imul(gam_v, ipt(R_boot)), &K0_v10, &K1_v10);
        ibessel_K01(imul(gam_v, L_iv), &K0_vL, &K1_vL);
        I dlogKv_lo = ineg(imul(gam_v, idiv(K1_v10, K0_v10)));
        if (!(ihi(dlogF_hi) < ilo(dlogKv_lo))) return AH_ERR_RESIDUAL;
        if (!(ilo(margin_v) > 0.08 && ilo(imul(margin_v, B_v10)) > ihi(F10))) return AH_ERR_RESIDUAL;

        C_ext_v = idiv(B_v10, K0_v10);
        /* Since d/dr log(G(r)/K0(0.95 r)) < d/dr log(F(r)/K0(0.95 r)) < 0 for all r >= 10,
         * |(dg0) e^{w_d}| <= G(r) <= (G(10)/K0(9.5)) K0(0.95 r) on all |z| >= 10; hence
         * |d_d V_d| <= |v_d| + |(dg0) e^{w_d}| <= (C_ext_v + G(10)/K0(9.5)) K0(0.95 r) globally on |z| >= 10!
         */
        C_ext_dv = iadd(C_ext_v, idiv(G10, K0_v10));

        I bdry_v1 = iadd(imul(C_ext_v, K0_vL), ipt(sc.bdry_v_poly));
        I bdry_v1_h = idiv(bdry_v1, h_bdry_lo);

        /* Stage 2 for v_d with bootstrapped boundary */
        eps_v_phi = idiv(rho_v_eff_phi, ipt(min_phi_true));
        eps_v_h   = idiv(rho_v_eff_h, ipt(min_psi_true_h));
        if (ihi(bdry_v1_h) > ihi(eps_v_h)) eps_v_h = bdry_v1_h;
        delta_v = iadd(imul(eps_v_phi, phi_max), imul(eps_v_h, psi_max));

        res->rho_v = sc.rho_v;
        res->delta_v = ihi(delta_v);
    }

    /* 5. Conformal-disk separable quadrature of M1, M2, dM1 (and dipole vector) */
    BSQuadOut bq;
    st = compute_bs_quadrature(sp, S_iv, beta_iv, d_iv, hd, use_d_poly, with_deriv, with_dipole,
                               R_split, Nr, Nt, &Pw,
                               (use_d_poly && cv != NULL) ? &Pv : NULL,
                               (use_d_poly && ca != NULL) ? &Pa : NULL, &bq);
    if (st != AH_OK) return st;

    /* 6. Exact two-term Minkowski Ladyzhenskaya L^2(D) perturbation bounds Delta_K and Delta_Kp.
     * V_ref is defined on the actual retained quadrature region Q subset D (where z(Q) subset {|z| <= R_split})
     * and set to 0 on Q^c = D \ Q (where z(Q^c) subset {|z| >= A_tail}). Since Q and Q^c are disjoint
     * and the integrands are nonnegative, each integral is enlarged independently to {|z| <= R_split}
     * and {|z| >= A_tail} respectively, requiring A_tail >= R_boot so the exterior decay bound applies.
     */
    I h_L2, phi_L2;
    ladyzhenskaya_barrier_L2(R_split, &h_L2, &phi_L2);

    I j01 = sp->jmk[0];
    I inv_rt2_j01 = iinv(imul(isqrt(ipt(2.0)), j01));
    double A_tail = ah_dmin(R_split, bq.r_min_out);
    if (!(A_tail >= R_boot)) return AH_ERR_RESIDUAL;

    I ew_scale = imul(ipt(sc.max_ew), iexp(delta_w));
    I Bw_L2 = iadd(imul(iadd(eps1_phi, iscale(eps1_h, 6.0)), phi_L2), imul(eps1_h, h_L2));
    I int_w_sq = isq(imul(iexp(delta_w), Bw_L2));
    I ext_w_sq = ladyzhenskaya_ext_L2_sq(C_ext_w, gam_b, A_tail);
    I delta_K = imul(inv_rt2_j01, isqrt(iadd(int_w_sq, ext_w_sq)));
    res->delta_K = ihi(delta_K);

    I delta_Kp = ipt(0.0);
    if (with_deriv) {
        I Bv_L2 = iadd(imul(iadd(eps_v_phi, iscale(eps_v_h, 6.0)), phi_L2), imul(eps_v_h, h_L2));
        I dV_L2 = imul(ew_scale, iadd(imul(iadd(ipt(2.0), ipt(sc.max_v_inf)), Bw_L2), Bv_L2));
        I int_v_sq = isq(dV_L2);
        I ext_v_sq = ladyzhenskaya_ext_L2_sq(C_ext_dv, gam_v, A_tail);
        delta_Kp = imul(inv_rt2_j01, isqrt(iadd(int_v_sq, ext_v_sq)));
        res->delta_Kp = ihi(delta_Kp);
    }

    /* 7. Build K11, dK11, and Schur error matrix E = D^{-1/2} (M2 - M1^2) D^{-1/2} / Lam_next */
    int M = sp->M;
    I K11[AH_MAX_M * AH_MAX_M], dK11[AH_MAX_M * AH_MAX_M], E[AH_MAX_M * AH_MAX_M];
    int a, b, c;
    for (a = 0; a < M; a++) {
        I inv_ja = iinv(sp->jmk[a]);
        for (b = 0; b < M; b++) {
            I inv_jb = iinv(sp->jmk[b]);
            I jab = imul(inv_ja, inv_jb);
            K11[a * M + b] = imul(jab, bq.M1[a * M + b]);
            if (with_deriv) dK11[a * M + b] = imul(jab, bq.dM1[a * M + b]);
            I m1sq = ipt(0.0);
            for (c = 0; c < M; c++) m1sq = iadd(m1sq, imul(bq.M1[a * M + c], bq.M1[c * M + b]));
            E[a * M + b] = idiv(imul(jab, isub(bq.M2[a * M + b], m1sq)), sp->lam_next);
        }
    }

    /* Normalize v1_approx rigorously */
    I v1[AH_MAX_M];
    I v1_n2 = ipt(0.0);
    for (a = 0; a < M; a++) {
        v1[a] = ipt(v1_approx[a]);
        v1_n2 = iadd(v1_n2, isq(v1[a]));
    }
    I inv_v1n = iinv(isqrt(v1_n2));
    for (a = 0; a < M; a++) v1[a] = imul(v1[a], inv_v1n);

    /* Rayleigh-Ritz certified lower bound on mu_1(K_ref) (exact downward subtraction!) */
    I Kv[AH_MAX_M];
    I ray1 = ipt(0.0), vEv = ipt(0.0);
    for (a = 0; a < M; a++) {
        I sk = ipt(0.0), se = ipt(0.0);
        for (b = 0; b < M; b++) {
            sk = iadd(sk, imul(K11[a * M + b], v1[b]));
            se = iadd(se, imul(E[a * M + b], v1[b]));
        }
        Kv[a] = sk;
        ray1 = iadd(ray1, imul(v1[a], sk));
        vEv = iadd(vEv, imul(v1[a], se));
    }
    double mu1_ref_lo = ilo(ray1);
    double mu1_lo = ilo(isub(ipt(mu1_ref_lo), delta_K));

    /* Floor mu_floor = ||Vt_ref||_inf / Lam_next */
    I mu_floor = idiv(ipt(bq.vt_max), sp->lam_next);

    /* Certified Schur + Cholesky upper bound on mu_1(K_ref) with fine initial step */
    double mu1_ref_hi = -1.0;
    {
        double base = ihi(ray1);
        double step = with_deriv ? 1e-5 : 2e-8;
        int it;
        for (it = 0; it < 28; it++) {
            double mu_try = (sab && sab->sabotage_cholesky_mu1) ? ilo(isub(ipt(mu1_ref_lo), ipt(0.05))) : (base + step);
            if (mu_try > ihi(mu_floor) + 1e-6) {
                I coeff = iinv(isub(ipt(mu_try), mu_floor));
                I Smat[AH_MAX_M * AH_MAX_M];
                for (a = 0; a < M; a++)
                    for (b = 0; b < M; b++) {
                        I diag = (a == b) ? ipt(mu_try) : ipt(0.0);
                        Smat[a * M + b] = isub(isub(diag, K11[a * M + b]), imul(coeff, E[a * M + b]));
                    }
                if (ah_interval_cholesky_spd(M, Smat)) {
                    mu1_ref_hi = mu_try;
                    break;
                }
            }
            if (sab && sab->sabotage_cholesky_mu1) break;
            step = step * 1.8 + 1e-8;
        }
    }
    if (!(mu1_ref_hi > 0.0)) return AH_ERR_CHOLESKY_MU1;
    double mu1_hi = ihi(iadd(ipt(mu1_ref_hi), delta_K));

    /* Certified Schur + Rank-1 Deflation + Cholesky upper bound on mu_2(K_ref) */
    double mu2_ref_hi = -1.0;
    {
        double alpha_def = (mu1_ref_hi - 0.25) + 0.5;
        double mu_cands[6] = {0.27, 0.29, 0.31, 0.34, 0.38, 0.45};
        int ci;
        for (ci = 0; ci < 6; ci++) {
            double mu_try = (sab && sab->sabotage_cholesky_mu2) ? 0.20 : mu_cands[ci];
            if (mu_try > ihi(mu_floor) + 1e-4) {
                I coeff = iinv(isub(ipt(mu_try), mu_floor));
                I Smat[AH_MAX_M * AH_MAX_M];
                for (a = 0; a < M; a++)
                    for (b = 0; b < M; b++) {
                        I diag = (a == b) ? ipt(mu_try) : ipt(0.0);
                        I def = imul(ipt(alpha_def), imul(v1[a], v1[b]));
                        Smat[a * M + b] = iadd(isub(isub(diag, K11[a * M + b]), imul(coeff, E[a * M + b])), def);
                    }
                if (ah_interval_cholesky_spd(M, Smat)) {
                    mu2_ref_hi = mu_try;
                    break;
                }
            }
            if (sab && sab->sabotage_cholesky_mu2) break;
        }
    }
    if (!(mu2_ref_hi > 0.0)) return AH_ERR_CHOLESKY_MU2;
    double mu2_hi = ihi(iadd(ipt(mu2_ref_hi), delta_K));
    if (sab && sab->sabotage_gap) mu2_hi = ilo(isub(ipt(mu1_lo), ipt(0.30)));
    double gap_lo = ilo(isub(ipt(mu1_lo), ipt(mu2_hi)));

    if (!(mu2_hi < 1.0 && gap_lo >= 0.60)) return AH_ERR_GAP;

    if (sab && sab->sabotage_sign_lo) mu1_lo = 0.99;
    if (sab && sab->sabotage_sign_hi) mu1_hi = 1.01;
    if (req_sign > 0 && !(mu1_lo > 1.0)) return AH_ERR_SIGN_LO;
    if (req_sign < 0 && !(mu1_hi < 1.0)) return AH_ERR_SIGN_HI;

    res->mu1_lo = mu1_lo;
    res->mu1_hi = mu1_hi;
    res->mu2_hi = mu2_hi;
    res->gap_lo = gap_lo;

    /* 8. Infinite-dimensional eigenvector residual rho_1 */
    I p_res2 = ipt(0.0);
    for (a = 0; a < M; a++) {
        I diff = isub(Kv[a], imul(ray1, v1[a]));
        p_res2 = iadd(p_res2, isq(diff));
    }
    I vEv_pos = iiv(ah_dmax(0.0, ilo(vEv)), ah_dmax(0.0, ihi(vEv)));
    I rho1 = iadd(isqrt(iadd(p_res2, vEv_pos)), delta_K);
    I sin_th = idiv(rho1, ipt(gap_lo));
    if (!(ihi(sin_th) < 0.25)) return AH_ERR_GAP;

    /* 9. Certified Hellmann-Feynman + Davis-Kahan slope bound (boxes) */
    if (with_deriv) {
        I ray_d = ipt(0.0);
        for (a = 0; a < M; a++) {
            I sd = ipt(0.0);
            for (b = 0; b < M; b++) sd = iadd(sd, imul(dK11[a * M + b], v1[b]));
            ray_d = iadd(ray_d, imul(v1[a], sd));
        }
        I dK_op = iadd(idiv(ipt(bq.dvt_max), isq(j01)), delta_Kp);
        I slope_err = iadd(delta_Kp, imul(iscale(dK_op, 2.0), sin_th));
        double slope_hi = ihi(iadd(ray_d, slope_err));
        if (sab && sab->sabotage_slope) slope_hi += 0.30;
        res->slope_hi = slope_hi;
        if (!(slope_hi < -0.07)) return AH_ERR_SLOPE;
    }

    /* 10. Certified quantitative dipole resonance strength c_* > 5.60
     *     (threshold points AND direct narrow crossing bracket [12626/10000, 12628/10000])
     */
    if (with_dipole) {
        if (!(ilo(gam_b) >= 0.99)) return AH_ERR_DIPOLE;
        I c_approx = ipt(0.0);
        for (a = 0; a < M; a++) {
            c_approx = iadd(c_approx, imul(bq.dip_b[a], idiv(v1[a], sp->jmk[a])));
        }
        I zy_ext_sq = imul(ipt(400.0), ladyzhenskaya_ext_L2_sq(C_ext_w, irat(4, 5), A_tail));
        I zy_err_L2 = isqrt(iadd(imul(isq(ipt(R_split)), int_w_sq), zy_ext_sq));
        I eig_err = imul(idiv(isqrt(bq.zy_Vt_L2_sq), j01), imul(isqrt(ipt(2.0)), sin_th));
        I pot_err = idiv(zy_err_L2, j01);
        I c_tot_err = iadd(eig_err, pot_err);
        I c_iv = iadd(c_approx, isym(ihi(c_tot_err)));
        double clo = ilo(c_iv), chi = ihi(c_iv);
        if (sab && sab->sabotage_dipole) clo = -0.05;
        res->c_star_lo = clo;
        res->c_star_hi = chi;
        if (!(clo > 5.60)) return AH_ERR_DIPOLE;
    }

    ah_check_mxcsr_up();
    return g_ah_bad ? AH_ERR_BAD_FP : AH_OK;
}

/* Direct interval certification over the entire narrow crossing bracket
 * d in [12626/10000, 12628/10000] (center 12627/10000, half-width 1/10000):
 * proves c(d) > 5.60 > 0 uniformly across every d in the bracket (including d_*),
 * with zero undischarged hand constants!
 */
static AHStatus certify_crossing_bracket(
    const AHBesselSpec *sp_pt,
    int sabotage_flip_v1,
    AHCertRes *res)
{
    const int K_pt = (AH_N_PT + 1) * (AH_N_PT + 1);
    double *cw_mid = (double *)malloc((size_t)K_pt * sizeof(double));
    double *cv_mid = (double *)malloc((size_t)K_pt * sizeof(double));
    double v1_mid[AH_MAX_M];
    if (!cw_mid || !cv_mid) {
        free(cw_mid); free(cv_mid);
        return AH_ERR_BAD_FP;
    }
    int k, a;
    /* Build approximate midpoint polynomial and finite-difference slope polynomial */
    ah_set_round_near();
    for (k = 0; k < K_pt; k++) {
        double w2 = AH_PT_CW[2 * K_pt + k];
        double w3 = AH_PT_CW[3 * K_pt + k];
        cw_mid[k] = 0.5 * (w2 + w3);
        cv_mid[k] = (w3 - w2) * 5000.0; /* (w3 - w2) / 0.0002 */
    }
    for (a = 0; a < AH_M_PT; a++) {
        double v = 0.5 * (AH_PT_V1[2 * AH_M_PT + a] + AH_PT_V1[3 * AH_M_PT + a]);
        v1_mid[a] = sabotage_flip_v1 ? (-v) : v;
    }
    ah_set_round_up();

    I S_iv = ipt(3.0);
    I beta_pt = irat(AH_BETA_PT_NUM, AH_BETA_PT_DEN);
    I d_mid = irat(12627, 10000);
    double hd = ihi(irat(1, 10000));
    /* Check [d_mid - hd, d_mid + hd] strictly encloses [12626/10000, 12628/10000] */
    I d_lo_iv = irat(12626, 10000), d_hi_iv = irat(12628, 10000);
    if (!(ilo(isub(d_mid, ipt(hd))) <= ilo(d_lo_iv) && ihi(iadd(d_mid, ipt(hd))) >= ihi(d_hi_iv))) {
        free(cw_mid); free(cv_mid);
        return AH_ERR_COVER_GAP;
    }

    AHStatus st = certify_item(sp_pt, AH_N_PT, 64, 24, 24, S_iv, beta_pt,
                               d_mid, hd, 1, 0, 1, 0, 21.5,
                               cw_mid, cv_mid, NULL, v1_mid, NULL, res);
    free(cw_mid); free(cv_mid);
    return st;
}

/* ==================== Standardized Outward-Decimal + Full-Hex Printers ==================== */

static void print_bessel_header(const AHBesselSpec *sp_box, const AHBesselSpec *sp_pt) {
    char b_lo[64], b_hi[64], p_lo[64], p_hi[64];
    fmt_lo(b_lo, sizeof(b_lo), ilo(sp_box->lam_next), 6);
    fmt_hi(b_hi, sizeof(b_hi), ihi(sp_box->lam_next), 6);
    fmt_lo(p_lo, sizeof(p_lo), ilo(sp_pt->lam_next), 6);
    fmt_hi(p_hi, sizeof(p_hi), ihi(sp_pt->lam_next), 6);
    printf("BESSEL SPECTRUM CERTIFIED: M_BOX=%d (Lam_next=[%s, %s] hex=[%a, %a]), "
           "M_PT=%d (Lam_next=[%s, %s] hex=[%a, %a])\n",
           sp_box->M, b_lo, b_hi, ilo(sp_box->lam_next), ihi(sp_box->lam_next),
           sp_pt->M, p_lo, p_hi, ilo(sp_pt->lam_next), ihi(sp_pt->lam_next));
}

static void print_point_line(const char *prefix, int idx, int64_t num, int64_t den,
                             double d_mid, AHStatus st, int has_dip, const AHCertRes *r) {
    char m1l[64], m1h[64], m2h[64], gl[64], pb[64], cl[64], ch[64];
    fmt_lo(m1l, sizeof(m1l), r->mu1_lo, 9);
    fmt_hi(m1h, sizeof(m1h), r->mu1_hi, 9);
    fmt_hi(m2h, sizeof(m2h), r->mu2_hi, 6);
    fmt_lo(gl,  sizeof(gl),  r->gap_lo, 6);
    fmt_lo(pb,  sizeof(pb),  r->min_phi_rat, 4);
    printf("%s %d d=%lld/%lld (%.6f): status=%s mu1=[%s, %s] hex=[%a, %a] "
           "mu2<=%s (%a) gap>=%s (%a) rho_w=%.2e d_w=%.2e d_K=%.2e phi_bar>=%s (%a)",
           prefix, idx, (long long)num, (long long)den, d_mid, ah_status_name(st),
           m1l, m1h, r->mu1_lo, r->mu1_hi,
           m2h, r->mu2_hi, gl, r->gap_lo,
           r->rho_w, r->delta_w, r->delta_K, pb, r->min_phi_rat);
    if (has_dip) {
        fmt_lo(cl, sizeof(cl), r->c_star_lo, 6);
        fmt_hi(ch, sizeof(ch), r->c_star_hi, 6);
        printf(" c*=[%s, %s] hex=[%a, %a]", cl, ch, r->c_star_lo, r->c_star_hi);
    }
    printf("\n");
}

static void print_crossing_line(AHStatus st, const AHCertRes *r) {
    char m1l[64], m1h[64], m2h[64], gl[64], pb[64], cl[64], ch[64];
    fmt_lo(m1l, sizeof(m1l), r->mu1_lo, 6);
    fmt_hi(m1h, sizeof(m1h), r->mu1_hi, 6);
    fmt_hi(m2h, sizeof(m2h), r->mu2_hi, 6);
    fmt_lo(gl,  sizeof(gl),  r->gap_lo, 6);
    fmt_lo(pb,  sizeof(pb),  r->min_phi_rat, 4);
    fmt_lo(cl,  sizeof(cl),  r->c_star_lo, 6);
    fmt_hi(ch,  sizeof(ch),  r->c_star_hi, 6);
    printf("CROSSING [12626/10000, 12628/10000]: status=%s mu1=[%s, %s] hex=[%a, %a] "
           "mu2<=%s (%a) gap>=%s (%a) rho_w=%.2e d_w=%.2e d_K=%.2e phi_bar>=%s (%a) "
           "c*=[%s, %s] hex=[%a, %a]\n",
           ah_status_name(st), m1l, m1h, r->mu1_lo, r->mu1_hi,
           m2h, r->mu2_hi, gl, r->gap_lo,
           r->rho_w, r->delta_w, r->delta_K, pb, r->min_phi_rat,
           cl, ch, r->c_star_lo, r->c_star_hi);
}

static void print_box_line(const char *prefix, int j, AHStatus st, const AHCertRes *r) {
    char m1l[64], m1h[64], m2h[64], gl[64], sl[64], pb[64];
    fmt_lo(m1l, sizeof(m1l), r->mu1_lo, 6);
    fmt_hi(m1h, sizeof(m1h), r->mu1_hi, 6);
    fmt_hi(m2h, sizeof(m2h), r->mu2_hi, 6);
    fmt_lo(gl,  sizeof(gl),  r->gap_lo, 6);
    fmt_hi(sl,  sizeof(sl),  r->slope_hi, 6);
    fmt_lo(pb,  sizeof(pb),  r->min_phi_rat, 4);
    printf("%s %2d [%3d/80, %3d/80]: status=%s mu1=[%s, %s] hex=[%a, %a] "
           "mu2<=%s (%a) gap>=%s (%a) slope<=%s (%a) "
           "rho_w=%.2e rho_v=%.2e d_Kp=%.2e phi_bar>=%s (%a)\n",
           prefix, j, 64 + j, 65 + j, ah_status_name(st),
           m1l, m1h, r->mu1_lo, r->mu1_hi,
           m2h, r->mu2_hi, gl, r->gap_lo, sl, r->slope_hi,
           r->rho_w, r->rho_v, r->delta_Kp, pb, r->min_phi_rat);
}

static void print_cover_summary(double max_mu2, double min_gap, double max_slope, double min_phi) {
    char m2h[64], gl[64], sl[64], pb[64];
    fmt_hi(m2h, sizeof(m2h), max_mu2, 6);
    fmt_lo(gl,  sizeof(gl),  min_gap, 6);
    fmt_hi(sl,  sizeof(sl),  max_slope, 6);
    fmt_lo(pb,  sizeof(pb),  min_phi, 4);
    printf("UNIFORM COVER SUMMARY [4/5, 8/5]: max_mu2<=%s (%a) (<1), min_gap>=%s (%a) (>=0.60), "
           "max_slope<=%s (%a) (<0), min_phi_barrier>=%s (%a)\n",
           m2h, max_mu2, gl, min_gap, sl, max_slope, pb, min_phi);
}

/* ==================== Cover Continuity Check ==================== */

static AHStatus verify_cover_continuity(int n_boxes, int sabotage_gap) {
    int j;
    /* Exact rational cover of [4/5, 8/5] by 64 intervals [(64+j)/80, (65+j)/80] */
    int64_t start_num = 64, end_num = 128, den = 80;
    if (n_boxes != 64) return AH_ERR_COVER_GAP;
    if (start_num * 5 != 4 * den) return AH_ERR_COVER_GAP;
    if (end_num * 5 != 8 * den) return AH_ERR_COVER_GAP;
    for (j = 0; j < n_boxes; j++) {
        int64_t lo_j = start_num + j;
        int64_t hi_j = start_num + j + 1;
        if (sabotage_gap && j == 10) hi_j = lo_j; /* inject zero-width gap */
        if (!(hi_j > lo_j)) return AH_ERR_COVER_GAP;
        if (j + 1 < n_boxes) {
            int64_t next_lo = start_num + j + 1;
            if (hi_j != next_lo) return AH_ERR_COVER_GAP;
        } else {
            if (hi_j != end_num) return AH_ERR_COVER_GAP;
        }
    }
    return AH_OK;
}

/* ==================== 10-Mutant Paired Sabotage Suite ==================== */
/* Tests 1-4 verify gate-wire status returns (post-computation gate checks);
 * Tests 5-10 inject real witness, operator, residual, barrier, spectrum, crossing-bracket,
 * and cover-continuity perturbations that propagate through the full certification pipeline.
 */

static int run_sabotage_suite(const AHBesselSpec *sp_box, const AHBesselSpec *sp_pt) {
    printf("=== PAIRED 10-MUTANT SABOTAGE SUITE (ZERO BARE ASSERTS) ===\n");
    int passed = 0;
    I S_iv = ipt(3.0);
    I beta_pt = irat(AH_BETA_PT_NUM, AH_BETA_PT_DEN);
    I beta_box = irat(AH_BETA_BOX_NUM, AH_BETA_BOX_DEN);
    const int K_pt = (AH_N_PT + 1) * (AH_N_PT + 1);
    const int K_bx = (AH_N_BOX + 1) * (AH_N_BOX + 1);
    AHSabFlags clean;
    memset(&clean, 0, sizeof(clean));
    AHCertRes rc, rs;

    double hd_box = ihi(irat(1, 160));
    I d_box0 = irat(129, 160);

    /* Test 1 (gate-wire check): Left endpoint sign mu1(0.8) > 1 */
    {
        AHSabFlags s = clean; s.sabotage_sign_lo = 1;
        I d0 = irat(AH_PT_NUM[0], AH_PT_DEN[0]);
        AHStatus st_c = certify_item(sp_pt, AH_N_PT, 48, 24, 24, S_iv, beta_pt,
                                     d0, 0.0, 0, 0, 0, +1, 20.0,
                                     &AH_PT_CW[0 * K_pt], NULL, NULL, &AH_PT_V1[0 * AH_M_PT], &clean, &rc);
        AHStatus st_s = certify_item(sp_pt, AH_N_PT, 48, 24, 24, S_iv, beta_pt,
                                     d0, 0.0, 0, 0, 0, +1, 20.0,
                                     &AH_PT_CW[0 * K_pt], NULL, NULL, &AH_PT_V1[0 * AH_M_PT], &s, &rs);
        int ok = (st_c == AH_OK && st_s == AH_ERR_SIGN_LO);
        printf("  Test  1 (Gate: Sign mu1(0.8) > 1)  : CTRL=%s SAB=%s (%s) (%s)\n",
               st_c == AH_OK ? "PASS" : "FAIL",
               st_s == AH_ERR_SIGN_LO ? "REJECTED" : "UNEXPECTED",
               ah_status_name(st_s), ok ? "OK" : "FAIL");
        if (ok) passed++;
    }
    /* Test 2 (gate-wire check): Right endpoint sign mu1(1.6) < 1 */
    {
        AHSabFlags s = clean; s.sabotage_sign_hi = 1;
        I d1 = irat(AH_PT_NUM[1], AH_PT_DEN[1]);
        AHStatus st_c = certify_item(sp_pt, AH_N_PT, 48, 24, 24, S_iv, beta_pt,
                                     d1, 0.0, 0, 0, 0, -1, 20.0,
                                     &AH_PT_CW[1 * K_pt], NULL, NULL, &AH_PT_V1[1 * AH_M_PT], &clean, &rc);
        AHStatus st_s = certify_item(sp_pt, AH_N_PT, 48, 24, 24, S_iv, beta_pt,
                                     d1, 0.0, 0, 0, 0, -1, 20.0,
                                     &AH_PT_CW[1 * K_pt], NULL, NULL, &AH_PT_V1[1 * AH_M_PT], &s, &rs);
        int ok = (st_c == AH_OK && st_s == AH_ERR_SIGN_HI);
        printf("  Test  2 (Gate: Sign mu1(1.6) < 1)  : CTRL=%s SAB=%s (%s) (%s)\n",
               st_c == AH_OK ? "PASS" : "FAIL",
               st_s == AH_ERR_SIGN_HI ? "REJECTED" : "UNEXPECTED",
               ah_status_name(st_s), ok ? "OK" : "FAIL");
        if (ok) passed++;
    }
    /* Test 3 (gate-wire check): Spectral gap mu1 - mu2 >= 0.60 */
    {
        AHSabFlags s = clean; s.sabotage_gap = 1;
        AHStatus st_c = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &clean, &rc);
        AHStatus st_s = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &s, &rs);
        int ok = (st_c == AH_OK && st_s == AH_ERR_GAP);
        printf("  Test  3 (Gate: Gap >= 0.60)        : CTRL=%s SAB=%s (%s) (%s)\n",
               st_c == AH_OK ? "PASS" : "FAIL",
               st_s == AH_ERR_GAP ? "REJECTED" : "UNEXPECTED",
               ah_status_name(st_s), ok ? "OK" : "FAIL");
        if (ok) passed++;
    }
    /* Test 4 (gate-wire check): Strict negative slope d(mu1)/dd < -0.07 */
    {
        AHSabFlags s = clean; s.sabotage_slope = 1;
        AHStatus st_c = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &clean, &rc);
        AHStatus st_s = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &s, &rs);
        int ok = (st_c == AH_OK && st_s == AH_ERR_SLOPE);
        printf("  Test  4 (Gate: Slope < -0.07)      : CTRL=%s SAB=%s (%s) (%s)\n",
               st_c == AH_OK ? "PASS" : "FAIL",
               st_s == AH_ERR_SLOPE ? "REJECTED" : "UNEXPECTED",
               ah_status_name(st_s), ok ? "OK" : "FAIL");
        if (ok) passed++;
    }
    /* Test 5 (perturbation): Taubes PDE residual blowup */
    {
        AHSabFlags s = clean; s.sabotage_residual = 1;
        AHStatus st_c = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &clean, &rc);
        AHStatus st_s = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &s, &rs);
        int ok = (st_c == AH_OK && st_s == AH_ERR_RESIDUAL);
        printf("  Test  5 (Taubes PDE residual)      : CTRL=%s SAB=%s (%s) (%s)\n",
               st_c == AH_OK ? "PASS" : "FAIL",
               st_s == AH_ERR_RESIDUAL ? "REJECTED" : "UNEXPECTED",
               ah_status_name(st_s), ok ? "OK" : "FAIL");
        if (ok) passed++;
    }
    /* Test 6 (perturbation): Global analytic barrier Phi positivity */
    {
        AHSabFlags s = clean; s.sabotage_barrier = 1;
        AHStatus st_c = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &clean, &rc);
        AHStatus st_s = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &s, &rs);
        int ok = (st_c == AH_OK && st_s == AH_ERR_BARRIER);
        printf("  Test  6 (Global barrier Phi > 0)   : CTRL=%s SAB=%s (%s) (%s)\n",
               st_c == AH_OK ? "PASS" : "FAIL",
               st_s == AH_ERR_BARRIER ? "REJECTED" : "UNEXPECTED",
               ah_status_name(st_s), ok ? "OK" : "FAIL");
        if (ok) passed++;
    }
    /* Test 7 (perturbation): Schur-complement Cholesky SPD for mu_1 upper bound */
    {
        AHSabFlags s = clean; s.sabotage_cholesky_mu1 = 1;
        AHStatus st_c = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &clean, &rc);
        AHStatus st_s = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &s, &rs);
        int ok = (st_c == AH_OK && st_s == AH_ERR_CHOLESKY_MU1);
        printf("  Test  7 (Schur Cholesky mu1)       : CTRL=%s SAB=%s (%s) (%s)\n",
               st_c == AH_OK ? "PASS" : "FAIL",
               st_s == AH_ERR_CHOLESKY_MU1 ? "REJECTED" : "UNEXPECTED",
               ah_status_name(st_s), ok ? "OK" : "FAIL");
        if (ok) passed++;
    }
    /* Test 8 (perturbation): Rank-1 deflated Schur Cholesky SPD for mu_2 upper bound */
    {
        AHSabFlags s = clean; s.sabotage_cholesky_mu2 = 1;
        AHStatus st_c = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &clean, &rc);
        AHStatus st_s = certify_item(sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                                     d_box0, hd_box, 1, 1, 0, 0, 14.5,
                                     &AH_BOX_CW[0 * K_bx], &AH_BOX_CV[0 * K_bx], &AH_BOX_CA[0 * K_bx],
                                     &AH_BOX_V1[0 * AH_M_BOX], &s, &rs);
        int ok = (st_c == AH_OK && st_s == AH_ERR_CHOLESKY_MU2);
        printf("  Test  8 (Deflated Cholesky mu2)    : CTRL=%s SAB=%s (%s) (%s)\n",
               st_c == AH_OK ? "PASS" : "FAIL",
               st_s == AH_ERR_CHOLESKY_MU2 ? "REJECTED" : "UNEXPECTED",
               ah_status_name(st_s), ok ? "OK" : "FAIL");
        if (ok) passed++;
    }
    /* Test 9 (perturbation): Bessel-Dirichlet spectrum completeness (dropped eigenmode) */
    {
        AHBesselSpec tmp_c, tmp_s;
        AHStatus st_c = certify_bessel_spec(AH_M_BOX, 0, &tmp_c);
        AHStatus st_s = certify_bessel_spec(AH_M_BOX, 1, &tmp_s);
        int ok = (st_c == AH_OK && st_s == AH_ERR_BESSEL_COMPLETENESS);
        printf("  Test  9 (Bessel completeness)      : CTRL=%s SAB=%s (%s) (%s)\n",
               st_c == AH_OK ? "PASS" : "FAIL",
               st_s == AH_ERR_BESSEL_COMPLETENESS ? "REJECTED" : "UNEXPECTED",
               ah_status_name(st_s), ok ? "OK" : "FAIL");
        if (ok) passed++;
    }
    /* Test 10 (real witness perturbation): Crossing-bracket dipole c*>5.60 (flipped trial vector) + cover gap */
    {
        AHStatus st_c = certify_crossing_bracket(sp_pt, 0, &rc);
        AHStatus st_s = certify_crossing_bracket(sp_pt, 1, &rs);
        AHStatus cov_c = verify_cover_continuity(AH_N_BOXES, 0);
        AHStatus cov_s = verify_cover_continuity(AH_N_BOXES, 1);
        int ok = (st_c == AH_OK && st_s == AH_ERR_DIPOLE && cov_c == AH_OK && cov_s == AH_ERR_COVER_GAP);
        printf("  Test 10 (Crossing c*>5.60 + cover) : CTRL=%s SAB=%s (%s+%s) (%s)\n",
               (st_c == AH_OK && cov_c == AH_OK) ? "PASS" : "FAIL",
               (st_s == AH_ERR_DIPOLE && cov_s == AH_ERR_COVER_GAP) ? "REJECTED" : "UNEXPECTED",
               ah_status_name(st_s), ah_status_name(cov_s), ok ? "OK" : "FAIL");
        if (ok) passed++;
    }
    printf("SABOTAGE SUMMARY: %d/10 PAIRED TESTS PASSED\n", passed);
    return (passed == 10) ? 0 : 1;
}

/* ==================== Main Entrypoint ==================== */

int main(int argc, char **argv) {
    ah_set_round_up();

    int mode_all = 1, mode_spot = 0, mode_sab = 0, mode_pts = 0, mode_cross = 0, mode_boxes = 0;
    int single_pt = -1, single_box = -1;
    int shard_k = -1, shard_n = 0;
    int ai;
    for (ai = 1; ai < argc; ai++) {
        if (strcmp(argv[ai], "--spot") == 0) { mode_all = 0; mode_spot = 1; }
        else if (strcmp(argv[ai], "--sabotage") == 0) { mode_all = 0; mode_sab = 1; }
        else if (strcmp(argv[ai], "--points") == 0) { mode_all = 0; mode_pts = 1; }
        else if (strcmp(argv[ai], "--crossing") == 0) { mode_all = 0; mode_cross = 1; }
        else if (strcmp(argv[ai], "--boxes") == 0) { mode_all = 0; mode_boxes = 1; }
        else if (strcmp(argv[ai], "--all") == 0) { mode_all = 1; }
        else if (strcmp(argv[ai], "--point") == 0 && ai + 1 < argc) { mode_all = 0; single_pt = atoi(argv[++ai]); }
        else if (strcmp(argv[ai], "--box") == 0 && ai + 1 < argc) { mode_all = 0; single_box = atoi(argv[++ai]); }
        else if (strcmp(argv[ai], "--shard") == 0 && ai + 2 < argc) {
            mode_all = 0;
            shard_k = atoi(argv[++ai]);
            shard_n = atoi(argv[++ai]);
        }
    }

    /* Certify Bessel-Dirichlet spectra M_BOX=18 and M_PT=45 (complete through j_{M+1,hi}) */
    AHBesselSpec sp_box, sp_pt;
    AHStatus st = certify_bessel_spec(AH_M_BOX, 0, &sp_box);
    if (st != AH_OK) { printf("FATAL: Bessel M_BOX failed (%s)\n", ah_status_name(st)); return 1; }
    st = certify_bessel_spec(AH_M_PT, 0, &sp_pt);
    if (st != AH_OK) { printf("FATAL: Bessel M_PT failed (%s)\n", ah_status_name(st)); return 1; }
    print_bessel_header(&sp_box, &sp_pt);

    I S_iv = ipt(3.0);
    I beta_pt = irat(AH_BETA_PT_NUM, AH_BETA_PT_DEN);
    I beta_box = irat(AH_BETA_BOX_NUM, AH_BETA_BOX_DEN);
    const int K_pt = (AH_N_PT + 1) * (AH_N_PT + 1);
    const int K_bx = (AH_N_BOX + 1) * (AH_N_BOX + 1);
    const int req_sign[4] = {+1, -1, +1, -1};
    const int req_dip[4] = {0, 0, 1, 1};

    if (mode_sab) {
        int r = run_sabotage_suite(&sp_box, &sp_pt);
        if (r != 0) return 1;
        printf("ALL WP67 SABOTAGE CHECKS PASSED\n");
        return 0;
    }

    double hd_box = ihi(irat(1, 160));

    if (mode_cross) {
        AHCertRes r;
        st = certify_crossing_bracket(&sp_pt, 0, &r);
        print_crossing_line(st, &r);
        return (st == AH_OK) ? 0 : 1;
    }

    if (single_pt >= 0 && single_pt < AH_N_PTS) {
        AHCertRes r;
        I d_iv = irat(AH_PT_NUM[single_pt], AH_PT_DEN[single_pt]);
        int nq = (single_pt >= 2) ? 40 : 24;
        int gr = (single_pt >= 2) ? 460 : 48;
        double rspl = (single_pt >= 2) ? 21.5 : 20.0;
        st = certify_item(&sp_pt, AH_N_PT, gr, nq, nq, S_iv, beta_pt,
                          d_iv, 0.0, 0, 0, req_dip[single_pt], req_sign[single_pt], rspl,
                          &AH_PT_CW[single_pt * K_pt], NULL, NULL,
                          &AH_PT_V1[single_pt * AH_M_PT], NULL, &r);
        print_point_line("POINT", single_pt, AH_PT_NUM[single_pt], AH_PT_DEN[single_pt],
                         imid(d_iv), st, req_dip[single_pt], &r);
        return (st == AH_OK) ? 0 : 1;
    }

    if (single_box >= 0 && single_box < AH_N_BOXES) {
        AHCertRes r;
        I d_iv = irat(129 + 2 * single_box, 160);
        st = certify_item(&sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                          d_iv, hd_box, 1, 1, 0, 0, 14.5,
                          &AH_BOX_CW[single_box * K_bx], &AH_BOX_CV[single_box * K_bx],
                          &AH_BOX_CA[single_box * K_bx], &AH_BOX_V1[single_box * AH_M_BOX],
                          NULL, &r);
        print_box_line("BOX", single_box, st, &r);
        return (st == AH_OK) ? 0 : 1;
    }

    if (mode_pts) {
        int p;
        for (p = 0; p < AH_N_PTS; p++) {
            AHCertRes r;
            I d_iv = irat(AH_PT_NUM[p], AH_PT_DEN[p]);
            int nq = (p >= 2) ? 40 : 24;
            int gr = (p >= 2) ? 460 : 48;
            double rspl = (p >= 2) ? 21.5 : 20.0;
            st = certify_item(&sp_pt, AH_N_PT, gr, nq, nq, S_iv, beta_pt,
                              d_iv, 0.0, 0, 0, req_dip[p], req_sign[p], rspl,
                              &AH_PT_CW[p * K_pt], NULL, NULL,
                              &AH_PT_V1[p * AH_M_PT], NULL, &r);
            print_point_line("POINT", p, AH_PT_NUM[p], AH_PT_DEN[p],
                             imid(d_iv), st, req_dip[p], &r);
            fflush(stdout);
            if (st != AH_OK) return 1;
        }
        {
            AHCertRes rc;
            st = certify_crossing_bracket(&sp_pt, 0, &rc);
            print_crossing_line(st, &rc);
            fflush(stdout);
            if (st != AH_OK) return 1;
        }
        printf("ALL WP67 POINT CERTIFICATIONS PASSED\n");
        return 0;
    }

    if (mode_boxes) {
        st = verify_cover_continuity(AH_N_BOXES, 0);
        if (st != AH_OK) { printf("FATAL: Cover continuity failed (%s)\n", ah_status_name(st)); return 1; }
        printf("COVER CONTINUITY CERTIFIED: 64 exact rational intervals [(64+j)/80, (65+j)/80] covering [4/5, 8/5]\n");
        double max_mu2_all = 0.0, min_gap_all = 1e9, max_slope_all = -1e9, min_phi_all = 1e9;
        int j;
        for (j = 0; j < AH_N_BOXES; j++) {
            AHCertRes r;
            I d_iv = irat(129 + 2 * j, 160);
            st = certify_item(&sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                              d_iv, hd_box, 1, 1, 0, 0, 14.5,
                              &AH_BOX_CW[j * K_bx], &AH_BOX_CV[j * K_bx],
                              &AH_BOX_CA[j * K_bx], &AH_BOX_V1[j * AH_M_BOX],
                              NULL, &r);
            print_box_line("BOX", j, st, &r);
            fflush(stdout);
            if (st != AH_OK) return 1;
            max_mu2_all = ah_dmax(max_mu2_all, r.mu2_hi);
            min_gap_all = ah_dmin(min_gap_all, r.gap_lo);
            max_slope_all = ah_dmax(max_slope_all, r.slope_hi);
            min_phi_all = ah_dmin(min_phi_all, r.min_phi_rat);
        }
        print_cover_summary(max_mu2_all, min_gap_all, max_slope_all, min_phi_all);
        return 0;
    }

    if (shard_k >= 0 && shard_n > 0) {
        int j;
        for (j = shard_k; j < AH_N_BOXES; j += shard_n) {
            AHCertRes r;
            I d_iv = irat(129 + 2 * j, 160);
            st = certify_item(&sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                              d_iv, hd_box, 1, 1, 0, 0, 14.5,
                              &AH_BOX_CW[j * K_bx], &AH_BOX_CV[j * K_bx],
                              &AH_BOX_CA[j * K_bx], &AH_BOX_V1[j * AH_M_BOX],
                              NULL, &r);
            print_box_line("BOX", j, st, &r);
            fflush(stdout);
            if (st != AH_OK) return 1;
        }
        printf("SHARD %d/%d PASSED\n", shard_k, shard_n);
        return 0;
    }

    if (mode_spot) {
        printf("=== WP67 SPOT CERTIFICATION (-O0 == -O2 == UBSan) ===\n");
        int p_list[4] = {0, 1, 2, 3};
        int pi;
        for (pi = 0; pi < 4; pi++) {
            int p = p_list[pi];
            AHCertRes r;
            I d_iv = irat(AH_PT_NUM[p], AH_PT_DEN[p]);
            int nq = (p >= 2) ? 40 : 24;
            int gr = (p >= 2) ? 460 : 48;
            double rspl = (p >= 2) ? 21.5 : 20.0;
            st = certify_item(&sp_pt, AH_N_PT, gr, nq, nq, S_iv, beta_pt,
                              d_iv, 0.0, 0, 0, req_dip[p], req_sign[p], rspl,
                              &AH_PT_CW[p * K_pt], NULL, NULL,
                              &AH_PT_V1[p * AH_M_PT], NULL, &r);
            print_point_line("SPOT POINT", p, AH_PT_NUM[p], AH_PT_DEN[p],
                             imid(d_iv), st, req_dip[p], &r);
            if (st != AH_OK) return 1;
        }
        {
            AHCertRes rc;
            st = certify_crossing_bracket(&sp_pt, 0, &rc);
            print_crossing_line(st, &rc);
            if (st != AH_OK) return 1;
        }
        int b_list[3] = {0, 37, 63};
        int bi;
        for (bi = 0; bi < 3; bi++) {
            int b = b_list[bi];
            AHCertRes r;
            I d_iv = irat(129 + 2 * b, 160);
            st = certify_item(&sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                              d_iv, hd_box, 1, 1, 0, 0, 14.5,
                              &AH_BOX_CW[b * K_bx], &AH_BOX_CV[b * K_bx],
                              &AH_BOX_CA[b * K_bx], &AH_BOX_V1[b * AH_M_BOX],
                              NULL, &r);
            print_box_line("SPOT BOX", b, st, &r);
            if (st != AH_OK) return 1;
        }
        if (run_sabotage_suite(&sp_box, &sp_pt) != 0) return 1;
        printf("ALL WP67 SPOT CERTIFICATIONS PASSED\n");
        return 0;
    }

    if (mode_all) {
        printf("=== WP67 FULL CERTIFICATION: POINTS + CROSSING + 64-BOX MONOTONE COVER + 10-MUTANT SABOTAGE ===\n");
        st = verify_cover_continuity(AH_N_BOXES, 0);
        if (st != AH_OK) { printf("FATAL: Cover continuity failed (%s)\n", ah_status_name(st)); return 1; }
        printf("COVER CONTINUITY CERTIFIED: 64 exact rational intervals [(64+j)/80, (65+j)/80] covering [4/5, 8/5]\n");

        int p;
        for (p = 0; p < AH_N_PTS; p++) {
            AHCertRes r;
            I d_iv = irat(AH_PT_NUM[p], AH_PT_DEN[p]);
            int nq = (p >= 2) ? 40 : 24;
            int gr = (p >= 2) ? 460 : 48;
            double rspl = (p >= 2) ? 21.5 : 20.0;
            st = certify_item(&sp_pt, AH_N_PT, gr, nq, nq, S_iv, beta_pt,
                              d_iv, 0.0, 0, 0, req_dip[p], req_sign[p], rspl,
                              &AH_PT_CW[p * K_pt], NULL, NULL,
                              &AH_PT_V1[p * AH_M_PT], NULL, &r);
            print_point_line("POINT", p, AH_PT_NUM[p], AH_PT_DEN[p],
                             imid(d_iv), st, req_dip[p], &r);
            fflush(stdout);
            if (st != AH_OK) return 1;
        }
        {
            AHCertRes rc;
            st = certify_crossing_bracket(&sp_pt, 0, &rc);
            print_crossing_line(st, &rc);
            fflush(stdout);
            if (st != AH_OK) return 1;
        }

        double max_mu2_all = 0.0, min_gap_all = 1e9, max_slope_all = -1e9, min_phi_all = 1e9;
        int j;
        for (j = 0; j < AH_N_BOXES; j++) {
            AHCertRes r;
            I d_iv = irat(129 + 2 * j, 160);
            st = certify_item(&sp_box, AH_N_BOX, 32, 24, 24, S_iv, beta_box,
                              d_iv, hd_box, 1, 1, 0, 0, 14.5,
                              &AH_BOX_CW[j * K_bx], &AH_BOX_CV[j * K_bx],
                              &AH_BOX_CA[j * K_bx], &AH_BOX_V1[j * AH_M_BOX],
                              NULL, &r);
            print_box_line("BOX", j, st, &r);
            fflush(stdout);
            if (st != AH_OK) return 1;
            max_mu2_all = ah_dmax(max_mu2_all, r.mu2_hi);
            min_gap_all = ah_dmin(min_gap_all, r.gap_lo);
            max_slope_all = ah_dmax(max_slope_all, r.slope_hi);
            min_phi_all = ah_dmin(min_phi_all, r.min_phi_rat);
        }

        print_cover_summary(max_mu2_all, min_gap_all, max_slope_all, min_phi_all);

        if (run_sabotage_suite(&sp_box, &sp_pt) != 0) return 1;
        printf("ALL WP67 CERTIFICATIONS PASSED\n");
    }

    return 0;
}
