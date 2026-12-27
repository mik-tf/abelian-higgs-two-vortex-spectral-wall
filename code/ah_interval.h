/* ah_interval.h
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * interval arithmetic, 2D+d Taylor-model (TM) engine, special functions
 * (exp, log, sinh, cosh, asinh, sin, cos, E1, g(x)=exp(-E1(x)), g'(x),
 * modified Bessel K0/K1, Bessel J_m/J_m'), certified Bessel zero completeness,
 * and interval Cholesky SPD certification for WP67 (Two-Vortex Planar
 * Abelian-Higgs Spectral Wall Threshold).
 */
#ifndef AH_INTERVAL_H
#define AH_INTERVAL_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

/* ==================== MXCSR Directed Rounding (Zero-libm) ==================== */

static inline uint32_t ah_get_mxcsr(void) {
    uint32_t m = 0u;
    __asm__ volatile ("stmxcsr %0" : "=m"(m) : : "memory");
    return m;
}

static inline void ah_set_mxcsr(uint32_t m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m) : "memory");
}

static int g_ah_bad = 0;

static __attribute__((noinline)) void ah_check_mxcsr_up(void) {
    uint32_t m = ah_get_mxcsr();
    /* Require RC == +inf (0x4000) and FTZ (0x8000) == 0 and DAZ (0x0040) == 0 */
    if (((m & 0x6000u) != 0x4000u) || ((m & 0x8040u) != 0u)) {
        g_ah_bad = 1;
    }
}

static __attribute__((noinline)) void ah_set_round_up(void) {
    uint32_t m = ah_get_mxcsr();
    m = (m & ~(0x6000u | 0x8000u | 0x0040u)) | 0x4000u; /* RC = +inf, FTZ=0, DAZ=0 */
    ah_set_mxcsr(m);
    ah_check_mxcsr_up();
}

static __attribute__((noinline)) void ah_set_round_near(void) {
    uint32_t m = ah_get_mxcsr();
    m = (m & ~(0x6000u | 0x8000u | 0x0040u)); /* RC = nearest-even, FTZ=0, DAZ=0 */
    ah_set_mxcsr(m);
}

/* ==================== Directed-Rounding Interval Arithmetic ==================== */
/* Under RC = +inf, I { n, h } represents [-n, h]. */

typedef struct { double n, h; } I;

static inline double ah_dmax(double a, double b) { return a > b ? a : b; }
static inline double ah_dmin(double a, double b) { return a < b ? a : b; }
static inline double ah_dabs(double a) { return a < 0.0 ? -a : a; }

static inline I ipt(double x) {
    I r;
    r.n = -x;
    r.h = x;
    if (!(x <= 1e300 && x >= -1e300)) g_ah_bad = 1;
    return r;
}

static inline I iiv(double a, double b) {
    I r;
    r.n = -a;
    r.h = b;
    if (!(a <= b && a >= -1e300 && b <= 1e300)) g_ah_bad = 1;
    return r;
}

static inline double ilo(I a) { return -a.n; }
static inline double ihi(I a) { return a.h; }
static inline double imag(I a) { return ah_dmax(ah_dabs(a.n), ah_dabs(a.h)); }
static inline double iwid(I a) { return a.h + a.n; }

static __attribute__((noinline)) double imid(I a) {
    double m;
    ah_set_round_near();
    m = 0.5 * (a.h - a.n);
    ah_set_round_up();
    return m;
}

static inline I iadd(I a, I b) {
    I r;
    r.n = a.n + b.n;
    r.h = a.h + b.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_ah_bad = 1;
    return r;
}

static inline I ineg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static inline I isub(I a, I b) { return iadd(a, ineg(b)); }

static inline I imul(I a, I b) {
    I r;
    double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = ah_dmax(ah_dmax(an * bn, ah * bh), ah_dmax((-an) * bh, ah * (-bn)));
    r.n = ah_dmax(ah_dmax(an * (-bn), (-ah) * bh), ah_dmax(an * bh, ah * bn));
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_ah_bad = 1;
    return r;
}

static inline I isq(I a) {
    I r;
    double l = -a.n, h = a.h;
    double m = ah_dmax(ah_dabs(l), ah_dabs(h));
    double s = ah_dmin(ah_dabs(l), ah_dabs(h));
    r.h = m * m;
    r.n = (l <= 0.0 && h >= 0.0) ? 0.0 : ((-s) * s);
    if (!(r.h <= 1e300)) g_ah_bad = 1;
    return r;
}

static inline I iinv(I a) {
    I r;
    if (!(-a.n > 0.0 || a.h < 0.0)) {
        g_ah_bad = 1;
        r.n = r.h = 1e300;
        return r;
    }
    r.h = 1.0 / (-a.n);
    r.n = (-1.0) / a.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_ah_bad = 1;
    return r;
}

static inline I idiv(I a, I b) { return imul(a, iinv(b)); }
static inline I irat(int64_t p, int64_t q) { return idiv(ipt((double)p), ipt((double)q)); }
static inline I iscale(I a, double c) { return imul(a, ipt(c)); }
static inline I ihull(I a, I b) { I r; r.n = ah_dmax(a.n, b.n); r.h = ah_dmax(a.h, b.h); return r; }
static inline I isym(double r) { return iiv(-r, r); }
static inline int ipos(I a) { return (-a.n) > 0.0; }
static inline int ineg_s(I a) { return a.h < 0.0; }

static inline I iabs_iv(I a) {
    double l = -a.n, h = a.h;
    if (l >= 0.0) return a;
    if (h <= 0.0) return ineg(a);
    return iiv(0.0, ah_dmax(-l, h));
}

/* ==================== Exact Outward-Rounded Mathematical Constants ==================== */
/* Each constant is enclosed by exact binary64 adjacent brackets verified in 400-bit precision. */

static inline I ah_pi(void) {
    return iiv(0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1);
}

static inline I ah_ln2(void) {
    return iiv(0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1);
}

static inline I ah_euler_gamma(void) {
    return iiv(0x1.2788cfc6fb618p-1, 0x1.2788cfc6fb619p-1);
}

static inline I ah_exp_gamma(void) {
    return iiv(0x1.c7f45cab1356bp+0, 0x1.c7f45cab1356cp+0);
}

/* ==================== Software sqrt (Zero hwsqrt, Zero libm) ==================== */

static __attribute__((noinline)) double ah_nsqrt_guess(double x) {
    double y;
    int k;
    ah_set_round_near();
    if (!(x > 0.0)) { ah_set_round_up(); return 0.0; }
    y = x > 1.0 ? x : 1.0;
    for (k = 0; k < 80; k++) {
        double z = 0.5 * (y + x / y);
        if (ah_dabs(z - y) <= 1e-15 * z) { y = z; break; }
        y = z;
    }
    ah_set_round_up();
    return y;
}

static I isqrt(I a) {
    I r;
    double xlo = -a.n, xhi = a.h, y, e;
    if (!(xlo >= 0.0 && xhi < 1e300)) { g_ah_bad = 1; return ipt(0.0); }
    if (xhi == 0.0) return ipt(0.0);
    y = ah_nsqrt_guess(xhi);
    if (y <= 0.0) y = 1e-150;
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        double s = -((-y) * y);
        if (s >= xhi) break;
        y = y + e;
        e = e * 2.0;
    }
    r.h = y;
    if (xlo == 0.0) { r.n = 0.0; return r; }
    y = ah_nsqrt_guess(xlo);
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        if (y <= 0.0) { y = 0.0; break; }
        if (y * y <= xlo) break;
        y = -((-y) + e);
        e = e * 2.0;
    }
    r.n = -y;
    return r;
}

/* ==================== Exact Scaling by 2^k (Zero UB, Zero libm) ==================== */

static I iscale_pow2(I a, int k) {
    I r = a;
    if (k > 0) {
        while (k > 0) {
            int step = k > 60 ? 60 : k;
            double f = 1.0;
            int j;
            for (j = 0; j < step; j++) f = f * 2.0;
            r.n = r.n * f;
            r.h = r.h * f;
            k -= step;
        }
    } else if (k < 0) {
        int m = -k;
        while (m > 0) {
            int step = m > 60 ? 60 : m;
            double f = 1.0;
            int j;
            for (j = 0; j < step; j++) f = f * 0.5;
            r.n = r.n * f;
            r.h = r.h * f;
            m -= step;
        }
    }
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_ah_bad = 1;
    return r;
}

/* ==================== Rigorous exp(I), log(I), sinh, cosh, asinh ==================== */

static __attribute__((noinline)) int ah_round_near_int(double x) {
    int k;
    ah_set_round_near();
    if (x >= 0.0) k = (int)(x + 0.5);
    else k = -(int)(-x + 0.5);
    ah_set_round_up();
    return k;
}

static I iexp_pt(double x) {
    if (x < -700.0) return iiv(0.0, 1e-300);
    if (x > 680.0) { g_ah_bad = 1; return ipt(1e300); }
    int k = ah_round_near_int(x * 1.4426950408889634);
    I r = isub(ipt(x), iscale(ah_ln2(), (double)k));
    /* |r| <= 0.4; Taylor sum_{j=0}^{18} r^j/j! + Lagrange remainder <= |r|^19/19! * 1.6 */
    I sum = ipt(1.0);
    I term = ipt(1.0);
    int j;
    for (j = 1; j <= 18; j++) {
        term = idiv(imul(term, r), ipt((double)j));
        sum = iadd(sum, term);
    }
    /* Next term bound: |term| * |r| / 19 * exp(|r|) <= |term| * |r| / 19 * 2.0 */
    double rm = imag(r);
    double rem = imag(term) * rm * (2.0 / 19.0);
    sum = iadd(sum, isym(rem));
    if (ilo(sum) < 0.0) sum = iiv(0.0, ihi(sum));
    return iscale_pow2(sum, k);
}

static I iexp(I a) {
    I lo = iexp_pt(ilo(a));
    I hi = iexp_pt(ihi(a));
    return iiv(ilo(lo), ihi(hi));
}

static I ilog_pt(double x) {
    if (!(x > 0.0 && x < 1e300)) { g_ah_bad = 1; return ipt(0.0); }
    int k = 0;
    double m = x;
    while (m >= 1.4142135623730951) { m = m * 0.5; k++; }
    while (m < 0.7071067811865475) { m = m * 2.0; k--; }
    /* Exact power-of-2 scaling means x = 2^k * m identically! */
    I mi = ipt(m);
    I t = idiv(isub(mi, ipt(1.0)), iadd(mi, ipt(1.0)));
    I t2 = isq(t);
    /* ln(m) = 2 * sum_{j=0}^{12} t^{2j+1}/(2j+1) + R, |R| <= 2*|t|^27 / (27*(1 - t^2)) */
    I p = t;
    I sum = ipt(0.0);
    int j;
    for (j = 0; j <= 12; j++) {
        sum = iadd(sum, idiv(p, ipt((double)(2 * j + 1))));
        p = imul(p, t2);
    }
    /* p now encloses t^27 */
    I rem_b = idiv(iscale(iabs_iv(p), 2.0), imul(ipt(27.0), isub(ipt(1.0), t2)));
    sum = iadd(iscale(sum, 2.0), isym(ihi(rem_b)));
    return iadd(sum, iscale(ah_ln2(), (double)k));
}

static I ilog(I a) {
    if (!(ilo(a) > 0.0)) { g_ah_bad = 1; return ipt(0.0); }
    I lo = ilog_pt(ilo(a));
    I hi = ilog_pt(ihi(a));
    return iiv(ilo(lo), ihi(hi));
}

static I isinh(I a) {
    /* Strictly increasing */
    double xl = ilo(a), xh = ihi(a);
    I el = iexp_pt(xl), eml = iexp_pt(-xl);
    I eh = iexp_pt(xh), emh = iexp_pt(-xh);
    I lo = iscale(isub(el, eml), 0.5);
    I hi = iscale(isub(eh, emh), 0.5);
    return iiv(ilo(lo), ihi(hi));
}

static I icosh(I a) {
    /* Even, increasing for x >= 0 */
    I aa = iabs_iv(a);
    double xl = ilo(aa), xh = ihi(aa);
    I el = iexp_pt(xl), eml = iexp_pt(-xl);
    I eh = iexp_pt(xh), emh = iexp_pt(-xh);
    I lo = iscale(iadd(el, eml), 0.5);
    I hi = iscale(iadd(eh, emh), 0.5);
    double lval = ilo(lo) < 1.0 ? 1.0 : ilo(lo);
    return iiv(lval, ihi(hi));
}

static inline I itanh(I a) {
    /* Strictly increasing: tanh(x) = (e^{2x} - 1)/(e^{2x} + 1) */
    double xl = ilo(a), xh = ihi(a);
    I e2l = iexp_pt(2.0 * xl), e2h = iexp_pt(2.0 * xh);
    I lo = idiv(isub(e2l, ipt(1.0)), iadd(e2l, ipt(1.0)));
    I hi = idiv(isub(e2h, ipt(1.0)), iadd(e2h, ipt(1.0)));
    return iiv(ah_dmax(-1.0, ilo(lo)), ah_dmin(1.0, ihi(hi)));
}

static I iasinh_pt(double x) {
    int neg = 0;
    if (x < 0.0) { neg = 1; x = -x; }
    I xi = ipt(x);
    I res = ilog(iadd(xi, isqrt(iadd(isq(xi), ipt(1.0)))));
    return neg ? ineg(res) : res;
}

static inline I iasinh(I a) {
    I lo = iasinh_pt(ilo(a));
    I hi = iasinh_pt(ihi(a));
    return iiv(ilo(lo), ihi(hi));
}

/* ==================== Rigorous sin(I), cos(I) ==================== */

static void isincos_red(I r, I *s_out, I *c_out) {
    /* Valid for any |r| <= 1.0: Taylor to degree 16/17 with exact Lagrange remainder */
    I r2 = isq(r);
    I sp = r, cp = ipt(1.0);
    I ssum = r, csum = ipt(1.0);
    int k;
    for (k = 1; k <= 8; k++) {
        cp = idiv(ineg(imul(cp, r2)), ipt((double)(2 * k - 1) * (double)(2 * k)));
        csum = iadd(csum, cp);
        sp = idiv(ineg(imul(sp, r2)), ipt((double)(2 * k) * (double)(2 * k + 1)));
        ssum = iadd(ssum, sp);
    }
    /* Remainder bounds: |r|^18 / 18! for cos, |r|^19 / 19! for sin */
    double rm = imag(r);
    double crem = imag(cp) * (rm * rm) / (17.0 * 18.0);
    double srem = imag(sp) * (rm * rm) / (18.0 * 19.0);
    csum = iadd(csum, isym(crem));
    ssum = iadd(ssum, isym(srem));
    *c_out = iiv(ah_dmax(-1.0, ilo(csum)), ah_dmin(1.0, ihi(csum)));
    *s_out = iiv(ah_dmax(-1.0, ilo(ssum)), ah_dmin(1.0, ihi(ssum)));
}

static void isincos(I a, I *s_out, I *c_out) {
    if (iwid(a) > 1.0) {
        *s_out = iiv(-1.0, 1.0);
        *c_out = iiv(-1.0, 1.0);
        return;
    }
    double m = imid(a);
    int q = ah_round_near_int(m * 0.636619772367581343); /* m / (pi/2) */
    I half_pi = iscale(ah_pi(), 0.5);
    I r = isub(a, iscale(half_pi, (double)q));
    if (imag(r) > 1.0) {
        *s_out = iiv(-1.0, 1.0);
        *c_out = iiv(-1.0, 1.0);
        return;
    }
    I sr, cr;
    isincos_red(r, &sr, &cr);
    int mod4 = ((q % 4) + 4) % 4;
    if (mod4 == 0)      { *s_out = sr;        *c_out = cr; }
    else if (mod4 == 1) { *s_out = cr;        *c_out = ineg(sr); }
    else if (mod4 == 2) { *s_out = ineg(sr);  *c_out = ineg(cr); }
    else                { *s_out = ineg(cr);  *c_out = sr; }
}

static inline I icos(I a) { I s, c; isincos(a, &s, &c); return c; }
static inline I isin(I a) { I s, c; isincos(a, &s, &c); return s; }

/* Rigorous arccos(x) for x in [0, 0.999] (zero libm):
 * cos is strictly decreasing on [0, pi/2]. We find a floating-point guess y
 * via Newton on cos(y) - x = 0, then verify cos(y_lo) >= x and cos(y_hi) <= x
 * in rigorous directed-rounding interval arithmetic!
 */
static __attribute__((noinline)) double ah_acos_guess(double x) {
    /* Initial guess on [0, 1] -> [0, pi/2] */
    double y;
    int k;
    ah_set_round_near();
    if (x <= 0.0) { ah_set_round_up(); return 1.5707963267948966; }
    if (x >= 1.0) { ah_set_round_up(); return 0.0; }
    y = 1.5707963267948966 * (1.0 - x);
    if (y < 1e-4) y = 1e-4;
    ah_set_round_up();
    for (k = 0; k < 25; k++) {
        I s, c;
        isincos(ipt(y), &s, &c);
        double cy = imid(c), sy = imid(s);
        if (sy < 1e-12) break;
        ah_set_round_near();
        double dy = (cy - x) / sy;
        y = y + dy;
        if (y < 0.0) y = 0.0;
        if (y > 1.5707963267948966) y = 1.5707963267948966;
        ah_set_round_up();
        if (ah_dabs(dy) < 1e-15) break;
    }
    return y;
}

static I iacos_pt(double x) {
    if (!(x >= -1.0 && x <= 1.0)) { g_ah_bad = 1; return ipt(0.0); }
    if (x < 0.0) return isub(ah_pi(), iacos_pt(-x));
    if (x == 0.0) return iscale(ah_pi(), 0.5);
    if (x == 1.0) return ipt(0.0);
    double y = ah_acos_guess(x);
    double ylo = y, yhi = y;
    double step = 1e-14;
    /* Certify cos(ylo) >= x => ilo(icos(ipt(ylo))) >= x */
    while (ilo(icos(ipt(ylo))) < x) {
        ylo = -((-ylo) + step);
        if (ylo <= 0.0) { ylo = 0.0; break; }
        step = step * 2.0;
    }
    /* Certify cos(yhi) <= x => ihi(icos(ipt(yhi))) <= x */
    step = 1e-14;
    double hp = ihi(iscale(ah_pi(), 0.5));
    while (ihi(icos(ipt(yhi))) > x) {
        yhi = yhi + step;
        if (yhi >= hp) { yhi = hp; break; }
        step = step * 2.0;
    }
    return iiv(ylo, yhi);
}

static inline I iacos(I a) {
    /* Strictly decreasing on [0, 1] */
    I lo = iacos_pt(ihi(a));
    I hi = iacos_pt(ilo(a));
    return iiv(ilo(lo), ihi(hi));
}

/* ==================== Rigorous E1(x), g(x)=exp(-E1(x)), g'(x), q1/q2/q3 ==================== */
/* For x >= 0:
 *   E1(x) = -gamma_E - ln(x) + S(x),  S(x) = sum_{k=1}^inf (-1)^{k-1} x^k / (k * k!)
 *   g(x) = exp(-E1(x)) = x * exp(gamma_E) * exp(-S(x))  (strictly increasing on [0, inf))
 *   g'(x) = g(x) * exp(-x) / x = exp(gamma_E) * exp(-S(x) - x)  (strictly decreasing on [0, inf))
 * For x > 4.0: Stieltjes continued fraction for exp(x)*E1(x):
 *   even convergent C_{2m}(x) < exp(x)*E1(x) < odd convergent C_{2m+1}(x) strictly for all x > 0!
 */

static I ah_stieltjes_exE1_cf(I x, int N) {
    I v = ipt(0.0);
    int n;
    for (n = N; n >= 2; n--) {
        int an = (n % 2 == 0) ? (n / 2) : ((n - 1) / 2);
        I bn = (n % 2 == 0) ? ipt(1.0) : x;
        v = idiv(ipt((double)an), iadd(bn, v));
    }
    return idiv(ipt(1.0), iadd(x, v));
}

static I iE1_pt(double x) {
    if (!(x > 0.0)) { g_ah_bad = 1; return ipt(0.0); }
    if (x > 650.0) {
        /* 0 < E1(x) < exp(-x)/x < 1e-280 */
        return iiv(0.0, 1e-280);
    }
    if (x <= 4.0) {
        I xi = ipt(x);
        I S = ipt(0.0);
        I pow_x = xi;
        I fact = ipt(1.0);
        int k;
        for (k = 1; k <= 34; k++) {
            if (k > 1) {
                pow_x = imul(pow_x, xi);
                fact = imul(fact, ipt((double)k));
            }
            I term = idiv(pow_x, imul(ipt((double)k), fact));
            if (k % 2 == 1) S = iadd(S, term);
            else S = isub(S, term);
        }
        /* Next term magnitude (k=35): x^35 / (35 * 35!) < 1e-19 for x <= 4 */
        I next_t = idiv(imul(pow_x, xi), imul(ipt(35.0), imul(fact, ipt(35.0))));
        S = iadd(S, isym(ihi(next_t)));
        I res = isub(S, iadd(ah_euler_gamma(), ilog_pt(x)));
        if (ilo(res) < 0.0) res = iiv(0.0, ihi(res));
        return res;
    } else {
        I xi = ipt(x);
        I lo_cf = ah_stieltjes_exE1_cf(xi, 72); /* even -> lower bound on e^x E1(x) */
        I hi_cf = ah_stieltjes_exE1_cf(xi, 73); /* odd  -> upper bound on e^x E1(x) */
        I exE1 = iiv(ilo(lo_cf), ihi(hi_cf));
        I emx = iexp_pt(-x);
        I res = imul(emx, exE1);
        if (ilo(res) < 0.0) res = iiv(0.0, ihi(res));
        return res;
    }
}

static I ah_S_series_pt(double x) {
    /* Valid for 0 <= x <= 4.0 */
    I xi = ipt(x);
    I S = ipt(0.0);
    I pow_x = xi;
    I fact = ipt(1.0);
    int k;
    for (k = 1; k <= 34; k++) {
        if (k > 1) {
            pow_x = imul(pow_x, xi);
            fact = imul(fact, ipt((double)k));
        }
        I term = idiv(pow_x, imul(ipt((double)k), fact));
        if (k % 2 == 1) S = iadd(S, term);
        else S = isub(S, term);
    }
    I next_t = idiv(imul(pow_x, xi), imul(ipt(35.0), imul(fact, ipt(35.0))));
    return iadd(S, isym(ihi(next_t)));
}

static I ig_mE1_pt(double x) {
    if (x < 0.0) { g_ah_bad = 1; return ipt(0.0); }
    if (x == 0.0) return ipt(0.0);
    if (x <= 4.0) {
        I S = ah_S_series_pt(x);
        I r = imul(imul(ipt(x), ah_exp_gamma()), iexp(ineg(S)));
        return iiv(ah_dmax(0.0, ilo(r)), ah_dmin(1.0, ihi(r)));
    }
    if (x > 650.0) return iiv(0x1.fffffffffffffp-1, 1.0);
    I e1 = iE1_pt(x);
    I r = iexp(ineg(e1));
    return iiv(ah_dmax(0.0, ilo(r)), ah_dmin(1.0, ihi(r)));
}

static I idg_mE1_pt(double x) {
    if (x < 0.0) { g_ah_bad = 1; return ipt(0.0); }
    if (x <= 4.0) {
        I S = ah_S_series_pt(x);
        I r = imul(ah_exp_gamma(), iexp(ineg(iadd(S, ipt(x)))));
        return iiv(ah_dmax(0.0, ilo(r)), ihi(r));
    }
    if (x > 650.0) return iiv(0.0, 1e-280);
    I g = ig_mE1_pt(x);
    I r = idiv(imul(g, iexp_pt(-x)), ipt(x));
    return iiv(ah_dmax(0.0, ilo(r)), ihi(r));
}

/* g(x) = exp(-E1(x)) is strictly increasing on [0, inf) */
static inline I ig_mE1(I a) {
    I aa = iiv(ah_dmax(0.0, ilo(a)), ah_dmax(0.0, ihi(a)));
    I lo = ig_mE1_pt(ilo(aa));
    I hi = ig_mE1_pt(ihi(aa));
    return iiv(ilo(lo), ihi(hi));
}

/* g'(x) is strictly decreasing on [0, inf) */
static I idg_mE1(I a) {
    I aa = iiv(ah_dmax(0.0, ilo(a)), ah_dmax(0.0, ihi(a)));
    I lo = idg_mE1_pt(ihi(aa));
    I hi = idg_mE1_pt(ilo(aa));
    return iiv(ilo(lo), ihi(hi));
}

/* Helper smooth functions on [0, inf):
 *   q1(t) = (1 - e^{-t}) / t  in (0, 1], strictly decreasing
 *   q2(t) = (1 - (1+t)e^{-t}) / t^2 in (0, 1/2], strictly decreasing
 *   q3(t) = (2 - (2+2t+t^2)e^{-t}) / t^3 in (0, 1/3], strictly decreasing
 */
static I iq1_pt(double t) {
    if (t <= 0.5) {
        /* sum_{k=0}^{14} (-t)^k / (k+1)! */
        I ti = ipt(t), sum = ipt(0.0), p = ipt(1.0), f = ipt(1.0);
        int k;
        for (k = 0; k <= 14; k++) {
            if (k > 0) { p = imul(p, ti); f = imul(f, ipt((double)(k + 1))); }
            I term = idiv(p, f);
            if (k % 2 == 0) sum = iadd(sum, term); else sum = isub(sum, term);
        }
        I rem = idiv(imul(p, ti), imul(f, ipt(16.0)));
        return iadd(sum, isym(ihi(rem)));
    }
    return idiv(isub(ipt(1.0), iexp_pt(-t)), ipt(t));
}

static I iq2_pt(double t) {
    if (t <= 0.5) {
        /* sum_{k=0}^{14} (-t)^k / ((k+2) * k!) */
        I ti = ipt(t), sum = ipt(0.0), p = ipt(1.0), f = ipt(1.0);
        int k;
        for (k = 0; k <= 14; k++) {
            if (k > 0) { p = imul(p, ti); f = imul(f, ipt((double)k)); }
            I term = idiv(p, imul(ipt((double)(k + 2)), f));
            if (k % 2 == 0) sum = iadd(sum, term); else sum = isub(sum, term);
        }
        I rem = idiv(imul(p, ti), imul(ipt(17.0), imul(f, ipt(15.0))));
        return iadd(sum, isym(ihi(rem)));
    }
    I ti = ipt(t), et = iexp_pt(-t);
    return idiv(isub(ipt(1.0), imul(iadd(ipt(1.0), ti), et)), isq(ti));
}

static inline I iq1(I a) {
    I aa = iiv(ah_dmax(0.0, ilo(a)), ah_dmax(0.0, ihi(a)));
    I lo = iq1_pt(ihi(aa)), hi = iq1_pt(ilo(aa));
    return iiv(ah_dmax(0.0, ilo(lo)), ah_dmin(1.0, ihi(hi)));
}

static inline I iq2(I a) {
    I aa = iiv(ah_dmax(0.0, ilo(a)), ah_dmax(0.0, ihi(a)));
    I lo = iq2_pt(ihi(aa)), hi = iq2_pt(ilo(aa));
    return iiv(ah_dmax(0.0, ilo(lo)), ah_dmin(0.5, ihi(hi)));
}

static I iq3_pt(double t) {
    if (t <= 0.5) {
        /* sum_{k=0}^{14} (-t)^k / ((k+3) * k!) */
        I ti = ipt(t), sum = ipt(0.0), p = ipt(1.0), f = ipt(1.0);
        int k;
        for (k = 0; k <= 14; k++) {
            if (k > 0) { p = imul(p, ti); f = imul(f, ipt((double)k)); }
            I term = idiv(p, imul(ipt((double)(k + 3)), f));
            if (k % 2 == 0) sum = iadd(sum, term); else sum = isub(sum, term);
        }
        I rem = idiv(imul(p, ti), imul(ipt(18.0), imul(f, ipt(15.0))));
        return iadd(sum, isym(ihi(rem)));
    }
    I ti = ipt(t), t2 = isq(ti), et = iexp_pt(-t);
    I poly = iadd(ipt(2.0), iadd(iscale(ti, 2.0), t2));
    return idiv(isub(ipt(2.0), imul(poly, et)), imul(t2, ti));
}

/* ==================== Rigorous Modified Bessel K0(u), K1(u) (Zero-libm) ==================== */
/* K_nu(u) = int_0^inf exp(-u cosh t) cosh(nu t) dt for u > 0.
 * Strictly decreasing in u. On [0, T] we use 1D order-2 Taylor integration per cell
 * (exact 2nd derivative evaluated in interval arithmetic, so integral of c0 + c1*dt + (1/2) f''(cell)*dt^2
 * over [-h, h] is 2*h*(c0 + (1/6) f''(cell)*h^2) -- 100% rigorous!).
 * Tail int_T^inf <= (coth T / u) * exp(-u cosh T).
 */

static void ibessel_K01_pt(double u, I *K0_out, I *K1_out) {
    if (!(u > 0.0)) { g_ah_bad = 1; *K0_out = *K1_out = ipt(0.0); return; }
    if (u > 600.0) {
        *K0_out = iiv(0.0, 1e-250);
        *K1_out = iiv(0.0, 1e-250);
        return;
    }
    /* Pick T so u * cosh(T) >= 35 (tail < 1e-15) */
    double T = (u >= 8.0) ? 2.5 : (u >= 3.0 ? 3.5 : 4.2);
    int Ncells = 64;
    I ui = ipt(u);
    I h = idiv(ipt(T), ipt((double)(2 * Ncells)));
    I h2_6 = idiv(isq(h), ipt(6.0));
    I two_h = iscale(h, 2.0);
    I sum0 = ipt(0.0), sum1 = ipt(0.0);
    int j;
    for (j = 0; j < Ncells; j++) {
        I t_lo = iscale(two_h, (double)j);
        I t_hi = iscale(two_h, (double)(j + 1));
        I tc = iadd(t_lo, h);
        I tb = iiv(ilo(t_lo), ihi(t_hi));
        /* Midpoint values */
        I chc = icosh(tc);
        I ec = iexp(ineg(imul(ui, chc)));
        /* Box values for exact 2nd derivative enclosure:
         * f0(t) = e^{-u cosh t}
         * f0'(t) = -u sinh(t) f0
         * f0''(t) = (u^2 sinh^2(t) - u cosh(t)) f0
         * f1(t) = cosh(t) f0
         * f1'(t) = (sinh(t) - u sinh(t) cosh(t)) f0
         * f1''(t) = (cosh(t) - u(2 sinh^2(t) + cosh^2(t)) + u^2 sinh^2(t) cosh(t)) f0
         */
        I chb = icosh(tb), shb = isinh(tb);
        I eb = iexp(ineg(imul(ui, chb)));
        I sh2 = isq(shb), ch2 = isq(chb), u2 = isq(ui);
        I f0_dd = imul(isub(imul(u2, sh2), imul(ui, chb)), eb);
        I f1_dd = imul(iadd(isub(chb, imul(ui, iadd(iscale(sh2, 2.0), ch2))),
                            imul(u2, imul(sh2, chb))), eb);
        sum0 = iadd(sum0, imul(two_h, iadd(ec, imul(h2_6, f0_dd))));
        sum1 = iadd(sum1, imul(two_h, iadd(imul(chc, ec), imul(h2_6, f1_dd))));
    }
    /* Rigorous tail: 0 <= int_T^inf <= (coth(T)/u) * exp(-u cosh(T)) */
    I chT = icosh(ipt(T)), shT = isinh(ipt(T));
    I tail_hi = imul(idiv(chT, imul(ui, shT)), iexp(ineg(imul(ui, chT))));
    I tail = iiv(0.0, ihi(tail_hi));
    *K0_out = iadd(sum0, tail);
    *K1_out = iadd(sum1, tail);
    if (ilo(*K0_out) < 0.0) *K0_out = iiv(0.0, ihi(*K0_out));
    if (ilo(*K1_out) < 0.0) *K1_out = iiv(0.0, ihi(*K1_out));
}

static void ibessel_K01(I u, I *K0_out, I *K1_out) {
    I K0_l, K1_l, K0_h, K1_h;
    ibessel_K01_pt(ihi(u), &K0_l, &K1_l);
    ibessel_K01_pt(ilo(u), &K0_h, &K1_h);
    *K0_out = iiv(ilo(K0_l), ihi(K0_h));
    *K1_out = iiv(ilo(K1_l), ihi(K1_h));
}

/* ==================== Rigorous Bessel J_m(x), J_m'(x) (Zero-libm) ==================== */
/* Alternating series J_m(x) = (x/2)^m * sum_{n=0}^{N} (-1)^n (x/2)^{2n} / (n! (n+m)!) + R.
 * Uses double-double-free pure outward-rounded intervals with exact tail check:
 * once (x_hi/2)^2 < (N+1)*(N+1+m), the tail is bounded in magnitude by term_{N+1}.
 * For x <= 20, N = 50 has (x/2)^2 <= 100 << 51*51 = 2601 and tail < 1e-24!
 */

static I ibessel_J(int m, I x) {
    I xh = iscale(x, 0.5);
    I xh2 = isq(xh);
    /* Compute (x/2)^m / m! */
    I lead = ipt(1.0);
    int j;
    for (j = 1; j <= m; j++) {
        lead = idiv(imul(lead, xh), ipt((double)j));
    }
    I sum = ipt(1.0);
    I term = ipt(1.0);
    int Nser = 58;
    int n;
    for (n = 1; n <= Nser; n++) {
        term = idiv(ineg(imul(term, xh2)), ipt((double)n * (double)(n + m)));
        sum = iadd(sum, term);
    }
    /* Next term bound: verify strict ratio < 1/2 so geometric tail <= 2 * |next_term| */
    double xm = imag(xh);
    double ratio = (xm * xm) / ((double)(Nser + 1) * (double)(Nser + 1 + m));
    if (!(ratio < 0.5)) {
        g_ah_bad = 1;
        return iiv(-1.0, 1.0);
    }
    I next_t = idiv(imul(term, xh2), ipt((double)(Nser + 1) * (double)(Nser + 1 + m)));
    sum = iadd(sum, isym(2.0 * imag(next_t)));
    I res = imul(lead, sum);
    return iiv(ah_dmax(-1.0, ilo(res)), ah_dmin(1.0, ihi(res)));
}

static inline I ibessel_Jp(int m, I x) {
    if (m == 0) return ineg(ibessel_J(1, x));
    return iscale(isub(ibessel_J(m - 1, x), ibessel_J(m + 1, x)), 0.5);
}

/* Mean-value-form Bessel evaluation on an interval [lo, hi] (zero series wrapping!):
 * Uses exact global bounds |J_m'(x)| <= 1 and |J_m''(x)| <= 1 for all m >= 0, x >= 0.
 */
static inline I ibessel_J_iv(int m, I x) {
    double xm = imid(x);
    double r = ah_dmax(xm - ilo(x), ihi(x) - xm);
    I fm = ibessel_J(m, ipt(xm));
    I res = iadd(fm, isym(r));
    return iiv(ah_dmax(-1.0, ilo(res)), ah_dmin(1.0, ihi(res)));
}

static inline I ibessel_Jp_iv(int m, I x) {
    double xm = imid(x);
    double r = ah_dmax(xm - ilo(x), ihi(x) - xm);
    I fm = ibessel_Jp(m, ipt(xm));
    I res = iadd(fm, isym(r));
    return iiv(ah_dmax(-1.0, ilo(res)), ah_dmin(1.0, ihi(res)));
}

/* ==================== 2D+d Taylor Model (Degree 3 in (u,v), Degree 1 in d) ==================== */
/* Represents f(u_c + du, v_c + dv, d_c + dd) for |du| <= hu, |dv| <= hv, |dd| <= hd as:
 *   c0 + cu*du + cv*dv + cd*dd
 *      + cuu*du^2 + cuv*du*dv + cvv*dv^2 + cud*du*dd + cvd*dv*dd
 *      + cuuu*du^3 + cuuv*du^2*dv + cuvv*du*dv^2 + cvvv*dv^3 + rem
 * Every operation tracks ALL higher-order terms rigorously into rem (O(h^4 + h^2*hd + hd^2))!
 */

typedef struct {
    I c0, cu, cv, cd;
    I cuu, cuv, cvv, cud, cvd, cdd;
    I cuuu, cuuv, cuvv, cvvv;
    I cuud, cuvd, cvvd;
    I rem;
} TM;

typedef struct {
    double hu, hv, hd;
} TMBox;

static inline TM tm_const(I c) {
    TM t;
    I z = ipt(0.0);
    t.c0 = c; t.cu = z; t.cv = z; t.cd = z;
    t.cuu = z; t.cuv = z; t.cvv = z; t.cud = z; t.cvd = z; t.cdd = z;
    t.cuuu = z; t.cuuv = z; t.cuvv = z; t.cvvv = z;
    t.cuud = z; t.cuvd = z; t.cvvd = z;
    t.rem = z;
    return t;
}

static inline TM tm_var_u(double uc) {
    TM t = tm_const(ipt(uc));
    t.cu = ipt(1.0);
    return t;
}

static inline TM tm_var_v(double vc) {
    TM t = tm_const(ipt(vc));
    t.cv = ipt(1.0);
    return t;
}

static inline TM tm_var_d(double dc) {
    TM t = tm_const(ipt(dc));
    t.cd = ipt(1.0);
    return t;
}

static inline I tm_bound(const TM *t, TMBox b) {
    I du = isym(b.hu), dv = isym(b.hv), dd = isym(b.hd);
    double hu2 = b.hu * b.hu, hv2 = b.hv * b.hv, hd2 = b.hd * b.hd;
    I du2 = iiv(0.0, hu2), dv2 = iiv(0.0, hv2), dd2 = iiv(0.0, hd2);
    I du3 = isym(hu2 * b.hu), dv3 = isym(hv2 * b.hv);
    I du2v = isym(hu2 * b.hv), duv2 = isym(b.hu * hv2);
    I du2d = isym(hu2 * b.hd), duvd = isym(b.hu * b.hv * b.hd), dv2d = isym(hv2 * b.hd);
    I s = t->c0;
    s = iadd(s, imul(t->cu, du));
    s = iadd(s, imul(t->cv, dv));
    s = iadd(s, imul(t->cd, dd));
    s = iadd(s, imul(t->cuu, du2));
    s = iadd(s, imul(t->cuv, imul(du, dv)));
    s = iadd(s, imul(t->cvv, dv2));
    s = iadd(s, imul(t->cud, imul(du, dd)));
    s = iadd(s, imul(t->cvd, imul(dv, dd)));
    s = iadd(s, imul(t->cdd, dd2));
    s = iadd(s, imul(t->cuuu, du3));
    s = iadd(s, imul(t->cuuv, du2v));
    s = iadd(s, imul(t->cuvv, duv2));
    s = iadd(s, imul(t->cvvv, dv3));
    s = iadd(s, imul(t->cuud, du2d));
    s = iadd(s, imul(t->cuvd, duvd));
    s = iadd(s, imul(t->cvvd, dv2d));
    s = iadd(s, t->rem);
    return s;
}

static inline I tm_delta_bound(const TM *t, double c0_mid, TMBox b) {
    TM d = *t;
    d.c0 = isub(t->c0, ipt(c0_mid));
    return tm_bound(&d, b);
}

static inline TM tm_add(const TM *a, const TM *b) {
    TM r;
    r.c0   = iadd(a->c0,   b->c0);
    r.cu   = iadd(a->cu,   b->cu);
    r.cv   = iadd(a->cv,   b->cv);
    r.cd   = iadd(a->cd,   b->cd);
    r.cuu  = iadd(a->cuu,  b->cuu);
    r.cuv  = iadd(a->cuv,  b->cuv);
    r.cvv  = iadd(a->cvv,  b->cvv);
    r.cud  = iadd(a->cud,  b->cud);
    r.cvd  = iadd(a->cvd,  b->cvd);
    r.cdd  = iadd(a->cdd,  b->cdd);
    r.cuuu = iadd(a->cuuu, b->cuuu);
    r.cuuv = iadd(a->cuuv, b->cuuv);
    r.cuvv = iadd(a->cuvv, b->cuvv);
    r.cvvv = iadd(a->cvvv, b->cvvv);
    r.cuud = iadd(a->cuud, b->cuud);
    r.cuvd = iadd(a->cuvd, b->cuvd);
    r.cvvd = iadd(a->cvvd, b->cvvd);
    r.rem  = iadd(a->rem,  b->rem);
    return r;
}

static inline TM tm_sub(const TM *a, const TM *b) {
    TM r;
    r.c0   = isub(a->c0,   b->c0);
    r.cu   = isub(a->cu,   b->cu);
    r.cv   = isub(a->cv,   b->cv);
    r.cd   = isub(a->cd,   b->cd);
    r.cuu  = isub(a->cuu,  b->cuu);
    r.cuv  = isub(a->cuv,  b->cuv);
    r.cvv  = isub(a->cvv,  b->cvv);
    r.cud  = isub(a->cud,  b->cud);
    r.cvd  = isub(a->cvd,  b->cvd);
    r.cdd  = isub(a->cdd,  b->cdd);
    r.cuuu = isub(a->cuuu, b->cuuu);
    r.cuuv = isub(a->cuuv, b->cuuv);
    r.cuvv = isub(a->cuvv, b->cuvv);
    r.cvvv = isub(a->cvvv, b->cvvv);
    r.cuud = isub(a->cuud, b->cuud);
    r.cuvd = isub(a->cuvd, b->cuvd);
    r.cvvd = isub(a->cvvd, b->cvvd);
    r.rem  = isub(a->rem,  b->rem);
    return r;
}

static inline TM tm_scale(const TM *a, I s) {
    TM r;
    r.c0   = imul(a->c0,   s);
    r.cu   = imul(a->cu,   s);
    r.cv   = imul(a->cv,   s);
    r.cd   = imul(a->cd,   s);
    r.cuu  = imul(a->cuu,  s);
    r.cuv  = imul(a->cuv,  s);
    r.cvv  = imul(a->cvv,  s);
    r.cud  = imul(a->cud,  s);
    r.cvd  = imul(a->cvd,  s);
    r.cdd  = imul(a->cdd,  s);
    r.cuuu = imul(a->cuuu, s);
    r.cuuv = imul(a->cuuv, s);
    r.cuvv = imul(a->cuvv, s);
    r.cvvv = imul(a->cvvv, s);
    r.cuud = imul(a->cuud, s);
    r.cuvd = imul(a->cuvd, s);
    r.cvvd = imul(a->cvvd, s);
    r.rem  = imul(a->rem,  s);
    return r;
}

static TM tm_mul(const TM *a, const TM *b, TMBox box) {
    TM r;
    r.c0   = imul(a->c0, b->c0);
    r.cu   = iadd(imul(a->c0, b->cu), imul(a->cu, b->c0));
    r.cv   = iadd(imul(a->c0, b->cv), imul(a->cv, b->c0));
    r.cd   = iadd(imul(a->c0, b->cd), imul(a->cd, b->c0));
    r.cuu  = iadd(iadd(imul(a->c0, b->cuu), imul(a->cuu, b->c0)), imul(a->cu, b->cu));
    r.cvv  = iadd(iadd(imul(a->c0, b->cvv), imul(a->cvv, b->c0)), imul(a->cv, b->cv));
    r.cuv  = iadd(iadd(imul(a->c0, b->cuv), imul(a->cuv, b->c0)),
                  iadd(imul(a->cu, b->cv),  imul(a->cv, b->cu)));
    r.cud  = iadd(iadd(imul(a->c0, b->cud), imul(a->cud, b->c0)),
                  iadd(imul(a->cu, b->cd),  imul(a->cd, b->cu)));
    r.cvd  = iadd(iadd(imul(a->c0, b->cvd), imul(a->cvd, b->c0)),
                  iadd(imul(a->cv, b->cd),  imul(a->cd, b->cv)));
    r.cdd  = iadd(iadd(imul(a->c0, b->cdd), imul(a->cdd, b->c0)), imul(a->cd, b->cd));
    r.cuuu = iadd(iadd(imul(a->c0, b->cuuu), imul(a->cuuu, b->c0)),
                  iadd(imul(a->cu, b->cuu),  imul(a->cuu, b->cu)));
    r.cvvv = iadd(iadd(imul(a->c0, b->cvvv), imul(a->cvvv, b->c0)),
                  iadd(imul(a->cv, b->cvv),  imul(a->cvv, b->cv)));
    r.cuuv = iadd(iadd(imul(a->c0, b->cuuv), imul(a->cuuv, b->c0)),
                  iadd(iadd(imul(a->cu, b->cuv), imul(a->cuv, b->cu)),
                       iadd(imul(a->cv, b->cuu), imul(a->cuu, b->cv))));
    r.cuvv = iadd(iadd(imul(a->c0, b->cuvv), imul(a->cuvv, b->c0)),
                  iadd(iadd(imul(a->cv, b->cuv), imul(a->cuv, b->cv)),
                       iadd(imul(a->cu, b->cvv), imul(a->cvv, b->cu))));
    r.cuud = iadd(iadd(imul(a->c0, b->cuud), imul(a->cuud, b->c0)),
                  iadd(iadd(imul(a->cd, b->cuu), imul(a->cuu, b->cd)),
                       iadd(imul(a->cu, b->cud), imul(a->cud, b->cu))));
    r.cvvd = iadd(iadd(imul(a->c0, b->cvvd), imul(a->cvvd, b->c0)),
                  iadd(iadd(imul(a->cd, b->cvv), imul(a->cvv, b->cd)),
                       iadd(imul(a->cv, b->cvd), imul(a->cvd, b->cv))));
    r.cuvd = iadd(iadd(imul(a->c0, b->cuvd), imul(a->cuvd, b->c0)),
                  iadd(iadd(imul(a->cd, b->cuv), imul(a->cuv, b->cd)),
                       iadd(iadd(imul(a->cu, b->cvd), imul(a->cvd, b->cu)),
                            iadd(imul(a->cv, b->cud), imul(a->cud, b->cv)))));

    /* Omitted terms: purely O(h^4 + h^3*hd + h^2*hd^2 + h*hd^2 + hd^3)! (All h^2*hd terms kept!) */
    double hu = box.hu, hv = box.hv, hd = box.hd;
    double hu2 = hu * hu, hv2 = hv * hv, hd2 = hd * hd;
    double La = imag(a->cu)*hu + imag(a->cv)*hv;
    double Lb = imag(b->cu)*hu + imag(b->cv)*hv;
    double Da = imag(a->cd)*hd;
    double Db = imag(b->cd)*hd;
    double Qa = imag(a->cuu)*hu2 + imag(a->cuv)*hu*hv + imag(a->cvv)*hv2;
    double Qb = imag(b->cuu)*hu2 + imag(b->cuv)*hu*hv + imag(b->cvv)*hv2;
    double Ma = (imag(a->cud)*hu + imag(a->cvd)*hv)*hd;
    double Mb = (imag(b->cud)*hu + imag(b->cvd)*hv)*hd;
    double DDa = imag(a->cdd)*hd2;
    double DDb = imag(b->cdd)*hd2;
    double Ca = imag(a->cuuu)*hu2*hu + imag(a->cuuv)*hu2*hv + imag(a->cuvv)*hu*hv2 + imag(a->cvvv)*hv2*hv;
    double Cb = imag(b->cuuu)*hu2*hu + imag(b->cuuv)*hu2*hv + imag(b->cuvv)*hu*hv2 + imag(b->cvvv)*hv2*hv;
    double QDa = (imag(a->cuud)*hu2 + imag(a->cuvd)*hu*hv + imag(a->cvvd)*hv2)*hd;
    double QDb = (imag(b->cuud)*hu2 + imag(b->cuvd)*hu*hv + imag(b->cvvd)*hv2)*hd;
    double HPa = Qa + Ma + DDa + Ca + QDa;
    double HPb = Qb + Mb + DDb + Cb + QDb;
    double om = Da*(Mb + DDb + Cb + QDb) + (Ma + DDa + Ca + QDa)*Db
              + La*(DDb + Cb + QDb) + (DDa + Ca + QDa)*Lb
              + HPa*HPb;
    double Pa_mag = imag(a->c0) + La + Da + HPa;
    double Bb_mag = imag(b->c0) + Lb + Db + HPb + imag(b->rem);
    r.rem = isym(om + imag(a->rem)*Bb_mag + Pa_mag*imag(b->rem));
    return r;
}

static TM tm_sq(const TM *a, TMBox box) { return tm_mul(a, a, box); }

/* Degree-3 smooth composition phi(A) around m = mid(A.c0):
 *   phi(A) = f0 + f1*d + (1/2)*f2*d^2 + (1/6)*f3*d^3 + (1/24)*f4(range(A))*d^4
 */
static TM tm_compose3(const TM *a, TMBox box, I f0, I f1, I f2, I f3, I f4_range) {
    double m = imid(a->c0);
    TM d = *a;
    d.c0 = isub(a->c0, ipt(m));
    TM d2 = tm_sq(&d, box);
    TM d3 = tm_mul(&d2, &d, box);
    I bd = tm_bound(&d, box);
    I bd4 = isq(isq(bd));
    I r4 = idiv(imul(f4_range, bd4), ipt(24.0));
    TM res = tm_const(f0);
    TM t1 = tm_scale(&d, f1);
    TM t2 = tm_scale(&d2, iscale(f2, 0.5));
    TM t3 = tm_scale(&d3, idiv(f3, ipt(6.0)));
    res = tm_add(&res, &t1);
    res = tm_add(&res, &t2);
    res = tm_add(&res, &t3);
    res.rem = iadd(res.rem, r4);
    return res;
}

static TM tm_exp(const TM *a, TMBox box) {
    I rng = tm_bound(a, box);
    double m = imid(a->c0);
    I em = iexp_pt(m);
    I erng = iexp(rng);
    return tm_compose3(a, box, em, em, em, em, erng);
}

static TM tm_inv(const TM *a, TMBox box) {
    I rng = tm_bound(a, box);
    double m = imid(a->c0);
    I inv_m = iinv(ipt(m));
    I inv_m2 = isq(inv_m);
    I inv_m3 = imul(inv_m2, inv_m);
    I inv_m4 = isq(inv_m2);
    I inv_r = iinv(rng);
    I inv_r2 = isq(inv_r);
    I inv_r5 = imul(inv_r, isq(inv_r2));
    return tm_compose3(a, box, inv_m, ineg(inv_m2), iscale(inv_m3, 2.0), iscale(inv_m4, -6.0), iscale(inv_r5, 24.0));
}

/* g(t) = exp(-E1(t)) for t >= 0:
 *   g'(t) = idg_mE1(t), g'' = -g'*(1+q1), g''' = g'*((1+q1)^2 + q2),
 *   g^(4) in [-34/3 * g'(t), 0]
 */
static TM tm_g_mE1(const TM *a, TMBox box) {
    I rng = tm_bound(a, box);
    if (ilo(rng) < 0.0) rng = iiv(0.0, ah_dmax(0.0, ihi(rng)));
    double m = imid(a->c0);
    if (m < 0.0) m = 0.0;
    I f0 = ig_mE1_pt(m);
    I f1 = idg_mE1_pt(m);
    I q1m = iq1_pt(m), q2m = iq2_pt(m);
    I opq = iadd(ipt(1.0), q1m);
    I f2 = ineg(imul(f1, opq));
    I f3 = imul(f1, iadd(isq(opq), q2m));
    I gp_r = idg_mE1(rng);
    I f4r = iiv(ilo(iscale(gp_r, -11.34)), 0.0);
    return tm_compose3(a, box, f0, f1, f2, f3, f4r);
}

/* g'(t) for t >= 0:
 *   (g')' = g'', (g')'' = g''', (g')''' = g^(4) = -g'*((1+q1)^3 + 3*(1+q1)*q2 + q3),
 *   (g')^(4) = g^(5) in [0, 31.7 * g'(t)]
 */
static TM tm_dg_mE1(const TM *a, TMBox box) {
    I rng = tm_bound(a, box);
    if (ilo(rng) < 0.0) rng = iiv(0.0, ah_dmax(0.0, ihi(rng)));
    double m = imid(a->c0);
    if (m < 0.0) m = 0.0;
    I g1 = idg_mE1_pt(m);
    I q1m = iq1_pt(m), q2m = iq2_pt(m), q3m = iq3_pt(m);
    I opq = iadd(ipt(1.0), q1m), opq2 = isq(opq);
    I f1 = ineg(imul(g1, opq));
    I f2 = imul(g1, iadd(opq2, q2m));
    I p3 = iadd(imul(opq2, opq), iadd(iscale(imul(opq, q2m), 3.0), q3m));
    I f3 = ineg(imul(g1, p3));
    I gp_r = idg_mE1(rng);
    I f4r = iiv(0.0, ihi(iscale(gp_r, 31.7)));
    return tm_compose3(a, box, g1, f1, f2, f3, f4r);
}

/* 1D Degree-3 Taylor Model: c0 + c1*dt + c2*dt^2 + c3*dt^3 + rem on |dt| <= h */
typedef struct {
    I c0, c1, c2, c3, rem;
} T1D;

static inline T1D t1d_const(I c) {
    T1D r; I z = ipt(0.0);
    r.c0 = c; r.c1 = z; r.c2 = z; r.c3 = z; r.rem = z;
    return r;
}

static inline I t1d_bound(const T1D *a, double h) {
    double h2 = h * h;
    I dt = isym(h), dt2 = iiv(0.0, h2), dt3 = isym(h2 * h);
    return iadd(iadd(a->c0, imul(a->c1, dt)),
                iadd(iadd(imul(a->c2, dt2), imul(a->c3, dt3)), a->rem));
}

static inline T1D t1d_add(const T1D *a, const T1D *b) {
    T1D r;
    r.c0 = iadd(a->c0, b->c0); r.c1 = iadd(a->c1, b->c1);
    r.c2 = iadd(a->c2, b->c2); r.c3 = iadd(a->c3, b->c3);
    r.rem = iadd(a->rem, b->rem);
    return r;
}

static inline T1D t1d_scale(const T1D *a, I s) {
    T1D r;
    r.c0 = imul(a->c0, s); r.c1 = imul(a->c1, s);
    r.c2 = imul(a->c2, s); r.c3 = imul(a->c3, s);
    r.rem = imul(a->rem, s);
    return r;
}

static inline T1D t1d_mul(const T1D *a, const T1D *b, double h) {
    T1D r;
    r.c0 = imul(a->c0, b->c0);
    r.c1 = iadd(imul(a->c0, b->c1), imul(a->c1, b->c0));
    r.c2 = iadd(iadd(imul(a->c0, b->c2), imul(a->c2, b->c0)), imul(a->c1, b->c1));
    r.c3 = iadd(iadd(imul(a->c0, b->c3), imul(a->c3, b->c0)),
                iadd(imul(a->c1, b->c2), imul(a->c2, b->c1)));
    double h2 = h * h, h3 = h2 * h, h4 = h2 * h2, h5 = h4 * h, h6 = h3 * h3;
    double om = (imag(a->c1)*imag(b->c3) + imag(a->c2)*imag(b->c2) + imag(a->c3)*imag(b->c1)) * h4
              + (imag(a->c2)*imag(b->c3) + imag(a->c3)*imag(b->c2)) * h5
              + imag(a->c3)*imag(b->c3) * h6;
    double pa = imag(a->c0) + imag(a->c1)*h + imag(a->c2)*h2 + imag(a->c3)*h3;
    double bb = imag(b->c0) + imag(b->c1)*h + imag(b->c2)*h2 + imag(b->c3)*h3 + imag(b->rem);
    r.rem = isym(om + imag(a->rem) * bb + pa * imag(b->rem));
    return r;
}

static inline T1D t1d_cos_k(int k, double tc, double h) {
    T1D r;
    if (k == 0) return t1d_const(ipt(1.0));
    I sk, ck;
    isincos(iscale(ipt(tc), (double)k), &sk, &ck);
    double kd = (double)k, k2 = kd * kd, k3 = k2 * kd, k4 = k2 * k2;
    r.c0 = ck;
    r.c1 = ineg(iscale(sk, kd));
    r.c2 = ineg(iscale(ck, 0.5 * k2));
    r.c3 = idiv(iscale(sk, k3), ipt(6.0));
    double h2 = h * h, h4 = h2 * h2;
    r.rem = isym(k4 * h4 / 24.0);
    return r;
}

static inline T1D t1d_shift_iv(const T1D *a, I si) {
    /* Exact cubic shift b(v) = a(s + v) for exact interval shift s in si */
    I s2 = isq(si), s3 = imul(s2, si);
    T1D b;
    b.c0 = iadd(iadd(a->c0, imul(a->c1, si)), iadd(imul(a->c2, s2), imul(a->c3, s3)));
    b.c1 = iadd(a->c1, iadd(iscale(imul(a->c2, si), 2.0), iscale(imul(a->c3, s2), 3.0)));
    b.c2 = iadd(a->c2, iscale(imul(a->c3, si), 3.0));
    b.c3 = a->c3;
    b.rem = a->rem;
    return b;
}

static inline T1D t1d_shift(const T1D *a, double s) {
    return t1d_shift_iv(a, ipt(s));
}

static inline I t1d_integrate(const T1D *a, double h) {
    /* Odd powers dt and dt^3 integrate to ZERO identically over [-h, h]! */
    I h2 = isq(ipt(h));
    I inner = iadd(a->c0, iadd(idiv(imul(a->c2, h2), ipt(3.0)), a->rem));
    return iscale(imul(ipt(h), inner), 2.0);
}

/* Exact closed-form Fourier moments over [-ht, ht] for arbitrary integer n >= 0:
 *   W0 = int_{-ht}^{ht}     cos(n (tc + t)) dt =  2*ht   * cos(n*tc) * f0(n*ht)
 *   W1 = int_{-ht}^{ht} t   cos(n (tc + t)) dt = -2*ht^2 * sin(n*tc) * f1(n*ht)
 *   W2 = int_{-ht}^{ht} t^2 cos(n (tc + t)) dt =  2*ht^3 * cos(n*tc) * f2(n*ht)
 *   W3 = int_{-ht}^{ht} t^3 cos(n (tc + t)) dt = -2*ht^4 * sin(n*tc) * f3(n*ht)
 * Uses rigorously bounded alternating Taylor series in x = n*ht (zero cancellation near 0,
 * zero n^4*ht^4 Taylor-wrapping error for any n).
 */
static void ah_fourier_moments(int n, I tc_iv, I ht_iv, I *W0, I *W1, I *W2, I *W3) {
    I h2 = isq(ht_iv), h3 = imul(h2, ht_iv), h4 = isq(h2);
    if (n == 0) {
        *W0 = iscale(ht_iv, 2.0);
        *W1 = ipt(0.0);
        *W2 = idiv(iscale(h3, 2.0), ipt(3.0));
        *W3 = ipt(0.0);
        return;
    }
    I sn, cn;
    isincos(iscale(tc_iv, (double)n), &sn, &cn);
    I x = iscale(ht_iv, (double)n);
    I x2 = isq(x);

    /* Alternating series with K = 16 terms (up to x^31/31!):
     *   f0(x) = sum_{k=0}^{K-1} (-1)^k x^{2k}   / ((2k)!   * (2k+1))
     *   f2(x) = sum_{k=0}^{K-1} (-1)^k x^{2k}   / ((2k)!   * (2k+3))
     *   f1(x) = sum_{k=0}^{K-1} (-1)^k x^{2k+1} / ((2k+1)! * (2k+3))
     *   f3(x) = sum_{k=0}^{K-1} (-1)^k x^{2k+1} / ((2k+1)! * (2k+5))
     */
    const int K = 16;
    I pe = ipt(1.0); /* (-1)^k x^{2k} / (2k)! */
    I po = x;        /* (-1)^k x^{2k+1} / (2k+1)! */
    I f0 = ipt(0.0), f1 = ipt(0.0), f2 = ipt(0.0), f3 = ipt(0.0);
    int k;
    for (k = 0; k < K; k++) {
        f0 = iadd(f0, idiv(pe, ipt((double)(2 * k + 1))));
        f2 = iadd(f2, idiv(pe, ipt((double)(2 * k + 3))));
        f1 = iadd(f1, idiv(po, ipt((double)(2 * k + 3))));
        f3 = iadd(f3, idiv(po, ipt((double)(2 * k + 5))));
        pe = idiv(ineg(imul(pe, x2)), ipt((double)(2 * k + 1) * (double)(2 * k + 2)));
        po = idiv(ineg(imul(po, x2)), ipt((double)(2 * k + 2) * (double)(2 * k + 3)));
    }
    double xm = imag(x);
    double ratio = (xm * xm) / ((double)(2 * K + 1) * (double)(2 * K + 2));
    if (!(ratio < 0.5)) { g_ah_bad = 1; }
    double re = 2.0 * imag(pe);
    double ro = 2.0 * imag(po);
    f0 = iadd(f0, isym(re / (double)(2 * K + 1)));
    f2 = iadd(f2, isym(re / (double)(2 * K + 3)));
    f1 = iadd(f1, isym(ro / (double)(2 * K + 3)));
    f3 = iadd(f3, isym(ro / (double)(2 * K + 5)));

    *W0 = imul(iscale(ht_iv, 2.0), imul(cn, f0));
    *W1 = ineg(imul(iscale(h2, 2.0), imul(sn, f1)));
    *W2 = imul(iscale(h3, 2.0), imul(cn, f2));
    *W3 = ineg(imul(iscale(h4, 2.0), imul(sn, f3)));
}

static inline TM tm_from_t1d_pair(const T1D *ax, const T1D *by, double hu, double hv) {
    TM r;
    I z = ipt(0.0);
    r.c0   = imul(ax->c0, by->c0);
    r.cu   = imul(ax->c1, by->c0);
    r.cv   = imul(ax->c0, by->c1);
    r.cd   = z;
    r.cuu  = imul(ax->c2, by->c0);
    r.cuv  = imul(ax->c1, by->c1);
    r.cvv  = imul(ax->c0, by->c2);
    r.cud  = z;
    r.cvd  = z;
    r.cdd  = z;
    r.cuuu = imul(ax->c3, by->c0);
    r.cuuv = imul(ax->c2, by->c1);
    r.cuvv = imul(ax->c1, by->c2);
    r.cvvv = imul(ax->c0, by->c3);
    r.cuud = z;
    r.cuvd = z;
    r.cvvd = z;
    /* Omitted terms: degree >= 4 in (hu, hv) + remainder cross terms */
    double hu2 = hu * hu, hu3 = hu2 * hu, hv2 = hv * hv, hv3 = hv2 * hv;
    double a1 = imag(ax->c1)*hu, a2 = imag(ax->c2)*hu2, a3 = imag(ax->c3)*hu3;
    double b1 = imag(by->c1)*hv, b2 = imag(by->c2)*hv2, b3 = imag(by->c3)*hv3;
    double om = a1*b3 + a2*b2 + a3*b1 + a2*b3 + a3*b2 + a3*b3;
    double pa = imag(ax->c0) + a1 + a2 + a3;
    double bb = imag(by->c0) + b1 + b2 + b3 + imag(by->rem);
    r.rem = isym(om + imag(ax->rem) * bb + pa * imag(by->rem));
    return r;
}

static inline TM tm_asinh(const TM *a, TMBox box) {
    I rng = tm_bound(a, box);
    double m = imid(a->c0);
    I mi = ipt(m), m2 = isq(mi);
    I f0 = iasinh_pt(m);
    I s1 = isqrt(iadd(m2, ipt(1.0)));
    I inv_s1 = iinv(s1), inv_s2 = isq(inv_s1), inv_s5 = imul(inv_s1, isq(inv_s2));
    I f1 = inv_s1;
    I f2 = ineg(imul(mi, imul(inv_s1, inv_s2)));
    I f3 = imul(isub(iscale(m2, 2.0), ipt(1.0)), inv_s5);
    /* phi^(4)(x) = 3 x (3 - 2 x^2) / (x^2 + 1)^(7/2) */
    I r2 = isq(rng);
    I sr = isqrt(iadd(r2, ipt(1.0)));
    I isr = iinv(sr), isr2 = isq(isr), isr7 = imul(isr, imul(isr2, isq(isr2)));
    I f4r = imul(iscale(imul(rng, isub(ipt(3.0), iscale(r2, 2.0))), 3.0), isr7);
    return tm_compose3(a, box, f0, f1, f2, f3, f4r);
}

static inline TM tm_acos(const TM *a, TMBox box) {
    I rng = tm_bound(a, box);
    double m = imid(a->c0);
    I mi = ipt(m), m2 = isq(mi);
    I f0 = iacos_pt(m);
    I s1 = isqrt(isub(ipt(1.0), m2));
    I inv_s1 = iinv(s1), inv_s2 = isq(inv_s1), inv_s5 = imul(inv_s1, isq(inv_s2));
    I f1 = ineg(inv_s1);
    I f2 = ineg(imul(mi, imul(inv_s1, inv_s2)));
    I f3 = ineg(imul(iadd(ipt(1.0), iscale(m2, 2.0)), inv_s5));
    /* phi^(4)(x) = -3 x (3 + 2 x^2) / (1 - x^2)^(7/2) */
    I r2 = isq(rng);
    I sr = isqrt(isub(ipt(1.0), r2));
    I isr = iinv(sr), isr2 = isq(isr), isr7 = imul(isr, imul(isr2, isq(isr2)));
    I f4r = ineg(imul(iscale(imul(rng, iadd(ipt(3.0), iscale(r2, 2.0))), 3.0), isr7));
    return tm_compose3(a, box, f0, f1, f2, f3, f4r);
}

/* Exact integral of 2D TM (with hd = 0) over [-hu, hu] x [-hv, hv] with exact intervals hu_iv, hv_iv:
 * All odd degree-1 and degree-3 terms integrate to ZERO identically!
 */
static inline I tm_integrate_2d_iv(const TM *t, I hu_iv, I hv_iv) {
    I hu2 = isq(hu_iv), hv2 = isq(hv_iv);
    I term = iadd(t->c0, iadd(idiv(iadd(imul(t->cuu, hu2), imul(t->cvv, hv2)), ipt(3.0)), t->rem));
    return imul(iscale(imul(hu_iv, hv_iv), 4.0), term);
}

static inline I tm_integrate_2d(const TM *t, TMBox box) {
    return tm_integrate_2d_iv(t, ipt(box.hu), ipt(box.hv));
}

/* ==================== Certified Interval Cholesky (SPD Test) ==================== */
/* Returns 1 iff EVERY symmetric matrix in the interval enclosure A (n x n) is
 * strictly positive definite (A = L L^T with all pivots strictly positive).
 * Returns 0 if any pivot fails to be certified strictly positive.
 */
static int ah_interval_cholesky_spd(int n, const I *A) {
    I *L = (I *)calloc((size_t)(n * n), sizeof(I));
    if (!L) { g_ah_bad = 1; return 0; }
    int ok = 1;
    int i, j, k;
    for (i = 0; i < n && ok; i++) {
        for (j = 0; j < i; j++) {
            I s = A[i * n + j];
            for (k = 0; k < j; k++) {
                s = isub(s, imul(L[i * n + k], L[j * n + k]));
            }
            L[i * n + j] = idiv(s, L[j * n + j]);
        }
        I diag = A[i * n + i];
        for (k = 0; k < i; k++) {
            diag = isub(diag, isq(L[i * n + k]));
        }
        if (!(ilo(diag) > 0.0)) {
            ok = 0;
            break;
        }
        L[i * n + i] = isqrt(diag);
    }
    free(L);
    return ok && !g_ah_bad;
}

#endif /* AH_INTERVAL_H */
