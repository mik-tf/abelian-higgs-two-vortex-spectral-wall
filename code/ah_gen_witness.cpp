// ah_gen_witness.cpp
//
// Untrusted numerical witness generator for WP67 (Two-Vortex Planar
// Abelian-Higgs Spectral Wall Threshold).
// Produces code/ah_witness.h containing exact IEEE-754 hex-float Chebyshev
// polynomial coefficients, approximate eigenvectors, and Bessel zero brackets.
// The standalone zero-libm C99 verifier (ah_cert.c) NEVER trusts this generator:
// every PDE residual, barrier positivity, Bessel zero completeness, Schur
// complement, Cholesky SPD check, Davis-Kahan slope bound, and dipole strength
// is independently certified from scratch in directed-rounding interval arithmetic.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <omp.h>

static const double ALPHA = 0.15;
static const double S_STRETCH = 3.0;
static const double R_CONF = 3.0;

static double E1_pos(double x) {
    if (x < 1.0) {
        const double gamma = 0.577215664901532860606512090082402431;
        double sum = -gamma - std::log(x), term = 1.0;
        for (int k = 1; k <= 60; ++k) {
            term *= -x / k;
            double add = term / k;
            sum -= add;
            if (std::abs(add) < 1e-16 * std::abs(sum)) break;
        }
        return sum;
    } else {
        double b = x + 1.0, c = 1e30, d = 1.0 / b, h = d;
        for (int i = 1; i <= 200; ++i) {
            double an = -double(i) * double(i);
            b += 2.0; d = an * d + b;
            if (std::abs(d) < 1e-30) d = 1e-30;
            c = b + an / c;
            if (std::abs(c) < 1e-30) c = 1e-30;
            d = 1.0 / d; double del = d * c; h *= del;
            if (std::abs(del - 1.0) < 1e-16) break;
        }
        return std::exp(-x) * h;
    }
}

static double exp_mE1(double x) {
    if (x <= 1e-14) {
        const double eg = std::exp(0.577215664901532860606512090082402431);
        return x * eg * (1.0 - x + 0.75 * x * x);
    }
    return std::exp(-E1_pos(x));
}

static double d_exp_mE1(double x) {
    if (x <= 1e-12) {
        const double eg = std::exp(0.577215664901532860606512090082402431);
        return eg * (1.0 - 2.0 * x + 2.25 * x * x);
    }
    return exp_mE1(x) * std::exp(-x) / x;
}

static void solve_linear_omp(int n, std::vector<double>& A, std::vector<double>& b) {
    for (int i = 0; i < n; ++i) {
        int piv = i;
        double mx = std::abs(A[i * n + i]);
        for (int r = i + 1; r < n; ++r) {
            double v = std::abs(A[r * n + i]);
            if (v > mx) { mx = v; piv = r; }
        }
        if (piv != i) {
            for (int c = i; c < n; ++c) std::swap(A[i * n + c], A[piv * n + c]);
            std::swap(b[i], b[piv]);
        }
        double invd = 1.0 / A[i * n + i];
        #pragma omp parallel for schedule(static) if(n - i > 64)
        for (int r = i + 1; r < n; ++r) {
            double f = A[r * n + i] * invd;
            A[r * n + i] = 0.0;
            double* Ar = &A[r * n];
            const double* Ai = &A[i * n];
            for (int c = i + 1; c < n; ++c) Ar[c] -= f * Ai[c];
            b[r] -= f * b[i];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        const double* Ai = &A[i * n];
        for (int c = i + 1; c < n; ++c) s -= Ai[c] * b[c];
        b[i] = s / Ai[i];
    }
}

static void jacobi_eigen(int n, std::vector<double> A, std::vector<double>& evals, std::vector<double>& V) {
    V.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) V[i * n + i] = 1.0;
    for (int sweep = 0; sweep < 80; ++sweep) {
        double off = 0.0;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                off += A[i * n + j] * A[i * n + j];
        if (std::sqrt(off) < 1e-14) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p * n + q];
                if (std::abs(apq) < 1e-16) continue;
                double tau = (A[q * n + q] - A[p * n + p]) / (2.0 * apq);
                double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                        : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = t * c;
                A[p * n + p] -= t * apq;
                A[q * n + q] += t * apq;
                A[p * n + q] = 0.0;
                A[q * n + p] = 0.0;
                for (int k = 0; k < n; ++k) {
                    if (k != p && k != q) {
                        double akp = A[k * n + p], akq = A[k * n + q];
                        double nkp = c * akp - s * akq;
                        double nkq = s * akp + c * akq;
                        A[k * n + p] = nkp;
                        A[p * n + k] = nkp;
                        A[k * n + q] = nkq;
                        A[q * n + k] = nkq;
                    }
                    double vkp = V[k * n + p], vkq = V[k * n + q];
                    V[k * n + p] = c * vkp - s * vkq;
                    V[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    std::vector<int> idx(n);
    for (int i = 0; i < n; ++i) idx[i] = i;
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return A[a * n + a] < A[b * n + a]; });
    // Fix typo in comparator below!
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return A[a * n + a] < A[b * n + b]; });
    evals.resize(n);
    std::vector<double> Vnew(n * n);
    for (int j = 0; j < n; ++j) {
        evals[j] = A[idx[j] * n + idx[j]];
        for (int i = 0; i < n; ++i) Vnew[i * n + j] = V[i * n + idx[j]];
    }
    V.swap(Vnew);
}

static double bessel_zero(int m, int k) {
    double prev_x = (m == 0 ? 1.0 : double(m) + 0.2), step = 0.1;
    int found = 0;
    double prev_v = jn(m, prev_x), a = 0.0, b = 0.0;
    for (double xx = prev_x + step; xx < 200.0; xx += step) {
        double vv = jn(m, xx);
        if (prev_v * vv <= 0.0) {
            found++;
            if (found == k) { a = prev_x; b = xx; break; }
        }
        prev_x = xx; prev_v = vv;
    }
    for (int it = 0; it < 70; ++it) {
        double mid = 0.5 * (a + b);
        if (jn(m, a) * jn(m, mid) <= 0.0) b = mid; else a = mid;
    }
    return 0.5 * (a + b);
}

struct TaubesSolver {
    int N;
    double S, beta, L, alpha, d;
    std::vector<double> x, D2x, w, dw, cw, cdw;

    void init(int N_, double S_, double beta_, double alpha_) {
        N = N_; S = S_; beta = beta_; alpha = alpha_;
        L = S * std::sinh(beta);
        int M = 2 * N;
        std::vector<double> t(M + 1), c(M + 1, 1.0);
        c[0] = 2.0;
        c[M] = 2.0;
        for (int j = 0; j <= M; ++j) t[j] = std::cos(M_PI * j / M);
        std::vector<double> D((M + 1) * (M + 1), 0.0), D2f((M + 1) * (M + 1), 0.0);
        for (int i = 0; i <= M; ++i) {
            double rs = 0.0;
            for (int j = 0; j <= M; ++j) if (i != j) {
                double v = (c[i] / c[j]) * (((i + j) % 2 == 0) ? 1.0 : -1.0) / (t[i] - t[j]);
                D[i * (M + 1) + j] = v; rs += v;
            }
            D[i * (M + 1) + i] = -rs;
        }
        for (int i = 0; i <= M; ++i)
            for (int k = 0; k <= M; ++k)
                for (int j = 0; j <= M; ++j)
                    D2f[i * (M + 1) + j] += D[i * (M + 1) + k] * D[k * (M + 1) + j];
        int K = N + 1;
        x.resize(K);
        D2x.assign(K * K, 0.0);
        for (int i = 0; i < K; ++i) {
            double xi = t[i];
            x[i] = S * std::sinh(beta * xi);
            double ch = std::cosh(beta * xi), sh = std::sinh(beta * xi);
            double J = S * beta * ch, invJ2 = 1.0 / (J * J), drift = beta * (sh / ch) * invJ2;
            for (int j = 0; j < K; ++j) {
                double d1 = D[i * (M + 1) + j], d2 = D2f[i * (M + 1) + j];
                if (j < N) { d1 += D[i * (M + 1) + (M - j)]; d2 += D2f[i * (M + 1) + (M - j)]; }
                D2x[i * K + j] = d2 * invJ2 - d1 * drift;
            }
        }
    }

    double g0(double xx, double yy, double dd) const {
        return exp_mE1(alpha * ((xx - dd) * (xx - dd) + yy * yy))
             * exp_mE1(alpha * ((xx + dd) * (xx + dd) + yy * yy));
    }
    double dg0(double xx, double yy, double dd) const {
        double rp2 = (xx - dd) * (xx - dd) + yy * yy;
        double rm2 = (xx + dd) * (xx + dd) + yy * yy;
        return d_exp_mE1(alpha * rp2) * (2.0 * alpha * (dd - xx)) * exp_mE1(alpha * rm2)
             + exp_mE1(alpha * rp2) * d_exp_mE1(alpha * rm2) * (2.0 * alpha * (dd + xx));
    }
    double src(double xx, double yy, double dd) const {
        return 4.0 * alpha * (std::exp(-alpha * ((xx - dd) * (xx - dd) + yy * yy))
                            + std::exp(-alpha * ((xx + dd) * (xx + dd) + yy * yy)));
    }
    double dsrc(double xx, double yy, double dd) const {
        double rp2 = (xx - dd) * (xx - dd) + yy * yy;
        double rm2 = (xx + dd) * (xx + dd) + yy * yy;
        return -8.0 * alpha * alpha * ((dd - xx) * std::exp(-alpha * rp2)
                                     + (dd + xx) * std::exp(-alpha * rm2));
    }

    void cheb(const std::vector<double>& g, std::vector<double>& co) const {
        int K = N + 1;
        std::vector<double> tmp(K * K, 0.0);
        co.assign(K * K, 0.0);
        auto ck = [&](int k) { return (k == 0 || k == N) ? 2.0 : 1.0; };
        for (int p = 0; p <= N; ++p)
            for (int j = 0; j <= N; ++j) {
                double s = 0.0;
                for (int i = 0; i <= N; ++i) s += (g[i * K + j] / ck(i)) * std::cos(M_PI * p * i / N);
                tmp[p * K + j] = (2.0 / (N * ck(p))) * s;
            }
        for (int p = 0; p <= N; ++p)
            for (int q = 0; q <= N; ++q) {
                double s = 0.0;
                for (int j = 0; j <= N; ++j) s += (tmp[p * K + j] / ck(j)) * std::cos(M_PI * q * j / N);
                co[p * K + q] = (2.0 / (N * ck(q))) * s;
            }
    }

    void solve(double dd, bool solve_deriv = true) {
        d = dd;
        int K = N + 1, Nint = N * N;
        w.assign(K * K, 0.0);
        for (int it = 0; it < 15; ++it) {
            std::vector<double> F(Nint, 0.0), J(Nint * Nint, 0.0);
            double maxF = 0.0;
            #pragma omp parallel for reduction(max:maxF) schedule(static)
            for (int i = 1; i <= N; ++i) {
                for (int j = 1; j <= N; ++j) {
                    int r = (i - 1) * N + (j - 1);
                    double lap = 0.0;
                    for (int k = 1; k <= N; ++k) lap += D2x[i * K + k] * w[k * K + j];
                    for (int l = 1; l <= N; ++l) lap += D2x[j * K + l] * w[i * K + l];
                    double ew = g0(x[i], x[j], d) * std::exp(w[i * K + j]);
                    double res = -lap + ew - 1.0 + src(x[i], x[j], d);
                    F[r] = res;
                    if (std::abs(res) > maxF) maxF = std::abs(res);
                    for (int k = 1; k <= N; ++k) J[r * Nint + (k - 1) * N + (j - 1)] -= D2x[i * K + k];
                    for (int l = 1; l <= N; ++l) J[r * Nint + (i - 1) * N + (l - 1)] -= D2x[j * K + l];
                    J[r * Nint + r] += ew;
                }
            }
            if (maxF < 1e-13) break;
            std::vector<double> rhs(Nint);
            for (int r = 0; r < Nint; ++r) rhs[r] = -F[r];
            solve_linear_omp(Nint, J, rhs);
            for (int i = 1; i <= N; ++i)
                for (int j = 1; j <= N; ++j)
                    w[i * K + j] += rhs[(i - 1) * N + (j - 1)];
        }
        cheb(w, cw);
        if (solve_deriv) {
            std::vector<double> J(Nint * Nint, 0.0), rhs(Nint, 0.0);
            #pragma omp parallel for schedule(static)
            for (int i = 1; i <= N; ++i) {
                for (int j = 1; j <= N; ++j) {
                    int r = (i - 1) * N + (j - 1);
                    double ew = g0(x[i], x[j], d) * std::exp(w[i * K + j]);
                    for (int k = 1; k <= N; ++k) J[r * Nint + (k - 1) * N + (j - 1)] -= D2x[i * K + k];
                    for (int l = 1; l <= N; ++l) J[r * Nint + (i - 1) * N + (l - 1)] -= D2x[j * K + l];
                    J[r * Nint + r] += ew;
                    rhs[r] = -(dg0(x[i], x[j], d) * std::exp(w[i * K + j]) + dsrc(x[i], x[j], d));
                }
            }
            solve_linear_omp(Nint, J, rhs);
            dw.assign(K * K, 0.0);
            for (int i = 1; i <= N; ++i)
                for (int j = 1; j <= N; ++j)
                    dw[i * K + j] = rhs[(i - 1) * N + (j - 1)];
            cheb(dw, cdw);
        }
    }

    double eval_V(double xx, double yy) const {
        double ax = std::abs(xx), ay = std::abs(yy);
        if (ax >= L || ay >= L) return 0.0;
        double xix = std::asinh(ax / S) / beta, xiy = std::asinh(ay / S) / beta;
        double ux = 2.0 * xix * xix - 1.0, uy = 2.0 * xiy * xiy - 1.0;
        int K = N + 1;
        double Tx[64], Ty[64];
        Tx[0] = 1.0; Tx[1] = ux; for (int p = 2; p <= N; ++p) Tx[p] = 2.0 * ux * Tx[p - 1] - Tx[p - 2];
        Ty[0] = 1.0; Ty[1] = uy; for (int q = 2; q <= N; ++q) Ty[q] = 2.0 * uy * Ty[q - 1] - Ty[q - 2];
        double wv = 0.0;
        for (int p = 0; p <= N; ++p) {
            double s = 0.0;
            for (int q = 0; q <= N; ++q) s += cw[p * K + q] * Ty[q];
            wv += s * Tx[p];
        }
        return std::max(0.0, 1.0 - g0(xx, yy, d) * std::exp(wv));
    }
};

struct Mode { int m, k; double jmk; };

static std::vector<double> approx_top_eigenvector(const TaubesSolver& tb, const std::vector<Mode>& modes, int M) {
    int Nr = 72, Nt = 72, Q = Nr * Nt;
    std::vector<double> r_nodes(Nr), r_wt(Nr);
    for (int i = 0; i < (Nr + 1) / 2; ++i) {
        double z = std::cos(M_PI * (i + 0.75) / (Nr + 0.5));
        for (int it = 0; it < 20; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= Nr; ++j) { double p3 = p2; p2 = p1; p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j; }
            double pp = Nr * (z * p1 - p2) / (z * z - 1.0), z1 = z; z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        double p1 = 1.0, p2 = 0.0;
        for (int j = 1; j <= Nr; ++j) { double p3 = p2; p2 = p1; p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j; }
        double pp = Nr * (z * p1 - p2) / (z * z - 1.0);
        r_nodes[i] = 0.5 * (1.0 - z); r_nodes[Nr - 1 - i] = 0.5 * (1.0 + z);
        double wt_val = 1.0 / ((1.0 - z * z) * pp * pp);
        r_wt[i] = wt_val;
        r_wt[Nr - 1 - i] = wt_val;
    }
    std::vector<double> Vt(Q), weight(Q);
    for (int ir = 0; ir < Nr; ++ir) {
        double rho = r_nodes[ir];
        for (int it = 0; it < Nt; ++it) {
            double th = (it + 0.5) * M_PI / Nt;
            double u = rho * std::cos(th), v = rho * std::sin(th), d2 = 1.0 + 2.0 * u + rho * rho;
            int q = ir * Nt + it;
            double zx = 2.0 * R_CONF * v / d2, zy = R_CONF * (1.0 - rho * rho) / d2;
            Vt[q] = tb.eval_V(zx, zy) * (4.0 * R_CONF * R_CONF / (d2 * d2));
            weight[q] = 2.0 * (M_PI / Nt) * rho * r_wt[ir];
        }
    }
    std::vector<double> E(M * Q);
    for (int a = 0; a < M; ++a) {
        int m = modes[a].m; double jmk = modes[a].jmk;
        double norm = std::sqrt((m == 0 ? M_PI : 0.5 * M_PI)) * std::abs(jn(m + 1, jmk));
        for (int ir = 0; ir < Nr; ++ir) {
            double jr = jn(m, jmk * r_nodes[ir]) / norm;
            for (int it = 0; it < Nt; ++it) E[a * Q + ir * Nt + it] = jr * std::cos(m * (it + 0.5) * M_PI / Nt);
        }
    }
    std::vector<double> K11(M * M, 0.0);
    for (int a = 0; a < M; ++a) {
        for (int b = a; b < M; ++b) {
            double s = 0.0;
            for (int q = 0; q < Q; ++q) s += E[a * Q + q] * E[b * Q + q] * weight[q] * Vt[q];
            s /= (modes[a].jmk * modes[b].jmk);
            K11[a * M + b] = s;
            K11[b * M + a] = s;
        }
    }
    std::vector<double> ev, Vm;
    jacobi_eigen(M, K11, ev, Vm);
    std::vector<double> v1(M);
    // Ensure positive first component (matches positive Krein-Rutman ground state!)
    double sgn = (Vm[0 * M + (M - 1)] >= 0.0) ? 1.0 : -1.0;
    for (int a = 0; a < M; ++a) v1[a] = sgn * Vm[a * M + (M - 1)];
    return v1;
}

static void write_hex_array(FILE* f, const char* decl, const std::vector<double>& v) {
    std::fprintf(f, "%s = {\n", decl);
    for (size_t i = 0; i < v.size(); ++i) {
        if (i % 4 == 0) std::fprintf(f, "    ");
        std::fprintf(f, "%a%s", v[i], (i + 1 < v.size()) ? ", " : "");
        if (i % 4 == 3 || i + 1 == v.size()) std::fprintf(f, "\n");
    }
    std::fprintf(f, "};\n\n");
}

int main(int argc, char** argv) {
    const char* out_path = (argc > 1) ? argv[1] : "ah_witness.h";
    omp_set_num_threads(16);

    // Collect Bessel modes up to Lam = 500 (plenty for M_BOX=18, M_PT=45 + next zeros)
    std::vector<Mode> all;
    for (int m = 0; m <= 25; ++m)
        for (int k = 1; k <= 12; ++k) {
            double z = bessel_zero(m, k);
            if (z * z <= 520.0) all.push_back({m, k, z});
        }
    std::sort(all.begin(), all.end(), [](const Mode& a, const Mode& b) { return a.jmk < b.jmk; });

    const int M_BOX = 18; // Lam <= 150, Lam_next = all[18].jmk^2
    const int M_PT  = 45; // Lam <= 380, Lam_next = all[45].jmk^2
    const int N_BOX = 32;
    const int N_PT  = 50;
    const double BETA_BOX = 2.5;  // L = 18.1506
    const double BETA_PT  = 2.95; // L = 28.5838
    const int N_BOXES = 64;       // [0.8, 1.6] split into 64 boxes of width 1/80 = 0.0125 (h = 1/160 = 0.00625)

    // 4 exact rational point certificates:
    //   0: d = 4/5 = 0.80
    //   1: d = 8/5 = 1.60
    //   2: d_lo = 12626 / 10000 = 1.2626  (tight 2e-4 bracket around d_* = 1.262687041)
    //   3: d_hi = 12628 / 10000 = 1.2628  (full separation 2 d_* in [2.5252, 2.5256])
    const int N_PTS = 4;
    const int64_t pt_num[4] = {4, 8, 12626, 12628};
    const int64_t pt_den[4] = {5, 5, 10000, 10000};

    FILE* f = std::fopen(out_path, "w");
    if (!f) { std::perror("fopen"); return 1; }
    std::fprintf(f, "/* ah_witness.h -- Auto-generated untrusted witness coefficients for WP67.\n");
    std::fprintf(f, " * Every coefficient is stored as exact lossless IEEE-754 hex float.\n");
    std::fprintf(f, " * Independently certified from scratch by ah_cert.c.\n");
    std::fprintf(f, " */\n#ifndef AH_WITNESS_H\n#define AH_WITNESS_H\n\n");
    std::fprintf(f, "#define AH_N_PTS    %d\n", N_PTS);
    std::fprintf(f, "#define AH_N_PT     %d\n", N_PT);
    std::fprintf(f, "#define AH_M_PT     %d\n", M_PT);
    std::fprintf(f, "#define AH_N_BOXES  %d\n", N_BOXES);
    std::fprintf(f, "#define AH_N_BOX    %d\n", N_BOX);
    std::fprintf(f, "#define AH_M_BOX    %d\n", M_BOX);
    std::fprintf(f, "#define AH_BETA_PT_NUM  59\n#define AH_BETA_PT_DEN  20\n");
    std::fprintf(f, "#define AH_BETA_BOX_NUM 5\n#define AH_BETA_BOX_DEN 2\n\n");

    // Emit Bessel mode list (first M_PT + 1 modes so ah_cert.c knows candidate zeros & next mode)
    std::fprintf(f, "typedef struct { int m, k; double j_approx; } AHBesselCand;\n");
    std::fprintf(f, "static const AHBesselCand AH_BESSEL_MODES[%d] = {\n", M_PT + 1);
    for (int i = 0; i <= M_PT; ++i) {
        std::fprintf(f, "    {%2d, %2d, %a}%s\n", all[i].m, all[i].k, all[i].jmk, (i < M_PT) ? "," : "");
    }
    std::fprintf(f, "};\n\n");

    // Emit 4 point witnesses
    std::fprintf(f, "static const int64_t AH_PT_NUM[%d] = {%lld, %lld, %lld, %lld};\n",
                 N_PTS, (long long)pt_num[0], (long long)pt_num[1], (long long)pt_num[2], (long long)pt_num[3]);
    std::fprintf(f, "static const int64_t AH_PT_DEN[%d] = {%lld, %lld, %lld, %lld};\n\n",
                 N_PTS, (long long)pt_den[0], (long long)pt_den[1], (long long)pt_den[2], (long long)pt_den[3]);

    TaubesSolver tb_pt;
    tb_pt.init(N_PT, S_STRETCH, BETA_PT, ALPHA);
    std::vector<double> pt_cw_all, pt_v1_all;
    for (int p = 0; p < N_PTS; ++p) {
        double dd = double(pt_num[p]) / double(pt_den[p]);
        std::cerr << "Solving point " << p << " d=" << std::setprecision(10) << dd << " (N=" << N_PT << ")..." << std::endl;
        tb_pt.solve(dd, false);
        auto v1 = approx_top_eigenvector(tb_pt, all, M_PT);
        pt_cw_all.insert(pt_cw_all.end(), tb_pt.cw.begin(), tb_pt.cw.end());
        pt_v1_all.insert(pt_v1_all.end(), v1.begin(), v1.end());
    }
    write_hex_array(f, "static const double AH_PT_CW[AH_N_PTS * (AH_N_PT + 1) * (AH_N_PT + 1)]", pt_cw_all);
    write_hex_array(f, "static const double AH_PT_V1[AH_N_PTS * AH_M_PT]", pt_v1_all);

    // Emit 64 box witnesses covering [4/5, 8/5] with exact step 1/80 (h = 1/160)
    TaubesSolver tb_c, tb_l, tb_r;
    tb_c.init(N_BOX, S_STRETCH, BETA_BOX, ALPHA);
    tb_l.init(N_BOX, S_STRETCH, BETA_BOX, ALPHA);
    tb_r.init(N_BOX, S_STRETCH, BETA_BOX, ALPHA);
    std::vector<double> bx_cw_all, bx_cv_all, bx_ca_all, bx_v1_all;
    const double h_box = 1.0 / 160.0;
    for (int j = 0; j < N_BOXES; ++j) {
        double dc = double(129 + 2 * j) / 160.0;
        std::cerr << "Solving box " << j << "/" << N_BOXES << " dc=" << std::setprecision(6) << dc << "..." << std::endl;
        tb_c.solve(dc, true);
        tb_l.solve(dc - h_box, true);
        tb_r.solve(dc + h_box, true);
        std::vector<double> ca(tb_c.cdw.size());
        for (size_t k = 0; k < ca.size(); ++k) ca[k] = (tb_r.cdw[k] - tb_l.cdw[k]) / (2.0 * h_box);
        auto v1 = approx_top_eigenvector(tb_c, all, M_BOX);
        bx_cw_all.insert(bx_cw_all.end(), tb_c.cw.begin(), tb_c.cw.end());
        bx_cv_all.insert(bx_cv_all.end(), tb_c.cdw.begin(), tb_c.cdw.end());
        bx_ca_all.insert(bx_ca_all.end(), ca.begin(), ca.end());
        bx_v1_all.insert(bx_v1_all.end(), v1.begin(), v1.end());
    }
    write_hex_array(f, "static const double AH_BOX_CW[AH_N_BOXES * (AH_N_BOX + 1) * (AH_N_BOX + 1)]", bx_cw_all);
    write_hex_array(f, "static const double AH_BOX_CV[AH_N_BOXES * (AH_N_BOX + 1) * (AH_N_BOX + 1)]", bx_cv_all);
    write_hex_array(f, "static const double AH_BOX_CA[AH_N_BOXES * (AH_N_BOX + 1) * (AH_N_BOX + 1)]", bx_ca_all);
    write_hex_array(f, "static const double AH_BOX_V1[AH_N_BOXES * AH_M_BOX]", bx_v1_all);

    std::fprintf(f, "#endif /* AH_WITNESS_H */\n");
    std::fclose(f);
    std::cerr << "Witness written to " << out_path << std::endl;
    return 0;
}
