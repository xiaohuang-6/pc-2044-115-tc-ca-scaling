// eliashberg_115.cpp
// Zero-dependency C++17 3D anisotropic spin-fluctuation Eliashberg solver
// implementing Monthoux & Lonzarich, Phys. Rev. B 66, 224504 (2002)
// [arXiv:cond-mat/0207556v1], Eqs. (2.1)-(2.7), (3.1)-(3.12), (7.3)-(7.6),
// plus a Hertz-Millis constant-damping AFM robustness mode and
// exact single-precision-free double-precision mixed-radix 2/3 FFT.
//
// License: Apache-2.0
// Author: xiaohuang-6 (PC-2044)

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;
using cd = std::complex<double>;

// ------------------------- Mixed-radix 2/3/5 1D FFT -------------------------
// Exact recursive Cooley-Tukey for any N = 2^a * 3^b * 5^c (e.g. 16,24,32,48,64,128,256,512).
// Deterministic, zero external dependencies.
struct FFTPlan1D {
    int n = 0;
    std::vector<int> factors;
    std::vector<cd> tw;

    explicit FFTPlan1D(int N) : n(N) {
        if (N <= 0) throw std::invalid_argument("FFT size must be positive");
        int tmp = N;
        while (tmp % 2 == 0) { factors.push_back(2); tmp /= 2; }
        while (tmp % 3 == 0) { factors.push_back(3); tmp /= 3; }
        while (tmp % 5 == 0) { factors.push_back(5); tmp /= 5; }
        if (tmp != 1) {
            throw std::invalid_argument("FFT size must factor into 2, 3, 5: got " + std::to_string(N));
        }
        tw.resize(N);
        for (int k = 0; k < N; ++k) {
            double ang = -2.0 * PI * static_cast<double>(k) / static_cast<double>(N);
            tw[k] = cd(std::cos(ang), std::sin(ang));
        }
    }

    void run_rec(const cd* in, cd* out, int len, int stride, int fi, bool inverse) const {
        if (len == 1) {
            out[0] = in[0];
            return;
        }
        int r = factors[fi];
        int m = len / r;
        for (int j = 0; j < r; ++j) {
            run_rec(in + j * stride, out + j * m, m, stride * r, fi + 1, inverse);
        }
        int tw_step = n / len;
        if (r == 2) {
            for (int k = 0; k < m; ++k) {
                cd w = tw[(k * tw_step) % n];
                if (inverse) w = std::conj(w);
                cd a = out[k];
                cd b = w * out[k + m];
                out[k] = a + b;
                out[k + m] = a - b;
            }
        } else {
            // General small radix r in {3, 5}
            cd buf[5];
            for (int k = 0; k < m; ++k) {
                for (int j = 0; j < r; ++j) {
                    int idx = (k * j * tw_step) % n;
                    cd w = inverse ? std::conj(tw[idx]) : tw[idx];
                    buf[j] = w * out[k + j * m];
                }
                for (int p = 0; p < r; ++p) {
                    cd acc(0.0, 0.0);
                    for (int j = 0; j < r; ++j) {
                        int idx = (p * j * (n / r)) % n;
                        cd w = inverse ? std::conj(tw[idx]) : tw[idx];
                        acc += w * buf[j];
                    }
                    out[k + p * m] = acc;
                }
            }
        }
    }

    void exec(std::vector<cd>& data, std::vector<cd>& scratch, bool inverse) const {
        if (n == 1) return;
        run_rec(data.data(), scratch.data(), n, 1, 0, inverse);
        if (inverse) {
            double inv_n = 1.0 / static_cast<double>(n);
            for (int i = 0; i < n; ++i) data[i] = scratch[i] * inv_n;
        } else {
            data.swap(scratch);
        }
    }
};

// -------------------------- Iterative radix-2 fast path --------------------------
inline bool is_pow2(int n) { return n > 0 && (n & (n - 1)) == 0; }

void fft1d_pow2(cd* a, int n, bool inverse) {
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = (inverse ? 2.0 : -2.0) * PI / static_cast<double>(len);
        cd wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            cd w(1.0, 0.0);
            int half = len >> 1;
            for (int j = 0; j < half; ++j) {
                cd u = a[i + j];
                cd v = a[i + j + half] * w;
                a[i + j] = u + v;
                a[i + j + half] = u - v;
                w *= wlen;
            }
        }
    }
    if (inverse) {
        double inv = 1.0 / static_cast<double>(n);
        for (int i = 0; i < n; ++i) a[i] *= inv;
    }
}

struct FFT3D {
    int nx, ny, nz;
    FFTPlan1D px, py, pz;
    bool pow2x, pow2y, pow2z;
    mutable std::vector<cd> line, scr;

    FFT3D(int Nx, int Ny, int Nz)
        : nx(Nx), ny(Ny), nz(Nz), px(Nx), py(Ny), pz(Nz),
          pow2x(is_pow2(Nx)), pow2y(is_pow2(Ny)), pow2z(is_pow2(Nz)) {
        int m = std::max({nx, ny, nz});
        line.resize(m);
        scr.resize(m);
    }

    inline int idx(int ix, int iy, int iz) const { return (ix * ny + iy) * nz + iz; }

    void exec(std::vector<cd>& grid, bool inverse) const {
        // z direction
        if (nz > 1) {
            for (int ix = 0; ix < nx; ++ix) {
                for (int iy = 0; iy < ny; ++iy) {
                    int base = (ix * ny + iy) * nz;
                    if (pow2z) {
                        fft1d_pow2(grid.data() + base, nz, inverse);
                    } else {
                        for (int iz = 0; iz < nz; ++iz) line[iz] = grid[base + iz];
                        pz.exec(line, scr, inverse);
                        for (int iz = 0; iz < nz; ++iz) grid[base + iz] = line[iz];
                    }
                }
            }
        }
        // y direction
        if (ny > 1) {
            line.resize(ny);
            scr.resize(ny);
            for (int ix = 0; ix < nx; ++ix) {
                for (int iz = 0; iz < nz; ++iz) {
                    int base = ix * ny * nz + iz;
                    for (int iy = 0; iy < ny; ++iy) line[iy] = grid[base + iy * nz];
                    if (pow2y) fft1d_pow2(line.data(), ny, inverse);
                    else py.exec(line, scr, inverse);
                    for (int iy = 0; iy < ny; ++iy) grid[base + iy * nz] = line[iy];
                }
            }
        }
        // x direction
        if (nx > 1) {
            line.resize(nx);
            scr.resize(nx);
            int stride = ny * nz;
            for (int iy = 0; iy < ny; ++iy) {
                for (int iz = 0; iz < nz; ++iz) {
                    int base = iy * nz + iz;
                    for (int ix = 0; ix < nx; ++ix) line[ix] = grid[base + ix * stride];
                    if (pow2x) fft1d_pow2(line.data(), nx, inverse);
                    else px.exec(line, scr, inverse);
                    for (int ix = 0; ix < nx; ++ix) grid[base + ix * stride] = line[ix];
                }
            }
        }
    }
};

// ------------------------- Physics Model (M&L PRB 66, 224504) -------------------------
struct ModelParams {
    double t = 1.0;
    double tp = 0.45;       // t'/t
    double filling = 1.1;   // n (including spin, in [0,2])
    double alpha_t = 0.0;   // electronic anisotropy (0=2D, 1=3D)
    double alpha_m = 0.0;   // magnetic anisotropy (0=2D, 1=3D)
    double kappa2 = 0.25;   // kappa^2
    double kappa02 = 12.0;  // kappa_0^2
    double g2chi0 = 5.0;    // g^2 * chi_0 / t
    double Tsf = 2.0 / 3.0; // T_sf / t
    int damping_mode = 0;   // 0 = M&L Eq.(2.7) eta = Tsf*qhat_minus; 1 = Hertz-Millis eta = Tsf
    int channel = 0;        // 0 = AFM d-wave singlet (g^2 factor = -g^2, q^2 = q_+^2)
    int nx = 16, ny = 16, nz = 16;
    int n_mats = 48;        // positive fermionic Matsubara frequencies w_n = (2n+1)pi T
    bool auto_mats = false; // if true, ensure 2*pi*n_mats*T >= omega_cut
    double omega_cut = 10.0;
    int n_mats_cap = 512;
};

// Closed-form exact evaluation of M&L Eq. (7.3):
//   chi(q, i*nu) / chi_0 = (2*kappa0^2 / pi) * integral_0^{u0} u^2 du / ((A^2 + u^2)(w^2 + u^2))
// where A = kappa^2 + qhat^2, u0 = kappa0^2 (since omega_0 = eta * kappa0^2), w = |nu| / eta.
double chi_matsubara_norm(double A, double kappa02, double nu_abs, double eta) {
    if (eta <= 1e-15) {
        if (nu_abs <= 1e-15) {
            return (2.0 * kappa02 / (PI * A)) * std::atan(kappa02 / A);
        }
        return 0.0;
    }
    double u0 = kappa02;
    double w = nu_abs / eta;
    double pref = (2.0 * kappa02) / PI;
    if (w <= 1e-15) {
        return (pref / A) * std::atan(u0 / A);
    }
    double diff = w * w - A * A;
    if (std::fabs(diff) <= 1e-7 * std::max(A * A, w * w)) {
        // Stable Taylor expansion around w = A to avoid catastrophic cancellation
        double eps = (w - A) / A;
        double r = u0 / A;
        double at = std::atan(r);
        double d1 = r / (1.0 + r * r);
        double d2 = (r * r) / ((1.0 + r * r) * (1.0 + r * r));
        // Exact limit at eps=0: (kappa02/(pi*A)) * (at - d1)
        // First order correction: d/dw [ (w*atan(u0/w)-A*atan(u0/A))/(w^2-A^2) ] at w=A
        double f0 = 0.5 * (at - d1) / A;
        double f1 = (-0.25 * at + 0.25 * d1 + 0.5 * d2) / A;
        return pref * (f0 + f1 * eps);
    }
    double val = (w * std::atan(u0 / w) - A * std::atan(u0 / A)) / diff;
    return pref * val;
}

// Compute dispersion eps_p on [0, 2pi)^3 grid (M&L Eq. 2.1)
std::vector<double> build_dispersion(const ModelParams& p) {
    std::vector<double> eps(static_cast<size_t>(p.nx) * p.ny * p.nz);
    for (int ix = 0; ix < p.nx; ++ix) {
        double cx = std::cos(2.0 * PI * ix / p.nx);
        for (int iy = 0; iy < p.ny; ++iy) {
            double cy = std::cos(2.0 * PI * iy / p.ny);
            for (int iz = 0; iz < p.nz; ++iz) {
                double cz = std::cos(2.0 * PI * iz / p.nz);
                double e = -2.0 * p.t * (cx + cy + p.alpha_t * cz)
                           -4.0 * p.tp * p.t * (cx * cy + p.alpha_t * cx * cz + p.alpha_t * cy * cz);
                eps[(static_cast<size_t>(ix) * p.ny + iy) * p.nz + iz] = e;
            }
        }
    }
    return eps;
}

// Exact static interaction parameters lambda_Z^*, lambda_d^*, lambda_d^*/lambda_Z^* (M&L Eqs. 3.1-3.12)
struct LambdaResult {
    double mu;
    double fs_avg_1;
    double fs_avg_eta2;
    double lambda_Z_star;
    double lambda_d_star;
    double ratio;
};

LambdaResult compute_static_lambdas(const ModelParams& p, double T_smear = 0.1) {
    const int N = p.nx * p.ny * p.nz;
    FFT3D fft(p.nx, p.ny, p.nz);
    auto eps = build_dispersion(p);

    // Bisection for chemical potential mu to match filling n = (2/N) sum f(eps_p - mu)
    double lo = *std::min_element(eps.begin(), eps.end()) - 5.0 * T_smear - 1.0;
    double hi = *std::max_element(eps.begin(), eps.end()) + 5.0 * T_smear + 1.0;
    auto fermi = [&](double x) {
        double z = x / T_smear;
        if (z > 60.0) return 0.0;
        if (z < -60.0) return 1.0;
        return 1.0 / (std::exp(z) + 1.0);
    };
    double mu = 0.0;
    for (int it = 0; it < 100; ++it) {
        mu = 0.5 * (lo + hi);
        double occ = 0.0;
        for (int i = 0; i < N; ++i) occ += 2.0 * fermi(eps[i] - mu);
        occ /= static_cast<double>(N);
        if (occ < p.filling) lo = mu;
        else hi = mu;
    }

    // Weight w_p = f_p(1-f_p)/T_smear -> delta(eps_p - mu) as T_smear -> 0 (M&L Eq. 3.11)
    std::vector<cd> wgrid(N), wegrid(N), chigrid(N);
    double sum_w = 0.0, sum_we2 = 0.0;
    for (int ix = 0; ix < p.nx; ++ix) {
        double cx = std::cos(2.0 * PI * ix / p.nx);
        for (int iy = 0; iy < p.ny; ++iy) {
            double cy = std::cos(2.0 * PI * iy / p.ny);
            double eta_d = cx - cy;
            for (int iz = 0; iz < p.nz; ++iz) {
                double cz = std::cos(2.0 * PI * iz / p.nz);
                size_t i = (static_cast<size_t>(ix) * p.ny + iy) * p.nz + iz;
                double fp = fermi(eps[i] - mu);
                double w = fp * (1.0 - fp) / T_smear;
                wgrid[i] = cd(w, 0.0);
                wegrid[i] = cd(w * eta_d, 0.0);
                sum_w += w;
                sum_we2 += w * eta_d * eta_d;

                double qp2 = std::max(0.0, (4.0 + 2.0 * p.alpha_m) + 2.0 * (cx + cy + p.alpha_m * cz));
                double A = p.kappa2 + qp2;
                // Static integral: int (d omega / pi) Im chi(q, omega)/omega = (2*chi0*kappa0^2/(pi*A))*atan(kappa0^2/A)
                // Divide by g^2*chi0*kappa0^2/t (Eq. 3.12): factor t/(kappa0^2) * chi_stat/chi0
                double chi_stat_norm = (2.0 / (PI * A)) * std::atan(p.kappa02 / A);
                chigrid[i] = cd(chi_stat_norm, 0.0);
            }
        }
    }

    // FFT convolution: (1/N) sum_p' chi(p - p') f(p') = IFFT( FFT(chi) * FFT(f) )
    fft.exec(chigrid, false);
    fft.exec(wgrid, false);
    fft.exec(wegrid, false);
    std::vector<cd> cz(N), cdw(N);
    for (int i = 0; i < N; ++i) {
        cz[i] = chigrid[i] * wgrid[i];
        cdw[i] = chigrid[i] * wegrid[i];
    }
    fft.exec(cz, true);
    fft.exec(cdw, true);

    double num_z = 0.0, num_d = 0.0;
    for (int ix = 0; ix < p.nx; ++ix) {
        double cx = std::cos(2.0 * PI * ix / p.nx);
        for (int iy = 0; iy < p.ny; ++iy) {
            double cy = std::cos(2.0 * PI * iy / p.ny);
            double eta_d = cx - cy;
            for (int iz = 0; iz < p.nz; ++iz) {
                size_t i = (static_cast<size_t>(ix) * p.ny + iy) * p.nz + iz;
                double fp = fermi(eps[i] - mu);
                double w = fp * (1.0 - fp) / T_smear;
                num_z += w * cz[i].real();
                // Singlet d-wave interaction V_d = -g^2 chi (M&L Eq. 3.6 sign matches Eq. 7.6):
                // minus sign cancels cos(px)-cos(py) sign flip across Q=(pi,pi,pi)
                num_d += -w * eta_d * cdw[i].real();
            }
        }
    }
    double inv_N = 1.0 / static_cast<double>(N);
    double lz = (p.t * num_z * inv_N) / sum_w;
    double ld = (p.t * num_d * inv_N) / sum_we2;
    return {mu, sum_w * inv_N, sum_we2 * inv_N, lz, ld, (lz > 0 ? ld / lz : 0.0)};
}

// Compute static lambda without cutoff (u0 -> inf) for analytic limit check
LambdaResult compute_static_lambdas_nocut(const ModelParams& p, double T_smear = 0.1) {
    const int N = p.nx * p.ny * p.nz;
    FFT3D fft(p.nx, p.ny, p.nz);
    auto eps = build_dispersion(p);
    double lo = *std::min_element(eps.begin(), eps.end()) - 5.0 * T_smear - 1.0;
    double hi = *std::max_element(eps.begin(), eps.end()) + 5.0 * T_smear + 1.0;
    auto fermi = [&](double x) {
        double z = x / T_smear;
        if (z > 60.0) return 0.0;
        if (z < -60.0) return 1.0;
        return 1.0 / (std::exp(z) + 1.0);
    };
    double mu = 0.0;
    for (int it = 0; it < 100; ++it) {
        mu = 0.5 * (lo + hi);
        double occ = 0.0;
        for (int i = 0; i < N; ++i) occ += 2.0 * fermi(eps[i] - mu);
        occ /= static_cast<double>(N);
        if (occ < p.filling) lo = mu; else hi = mu;
    }
    std::vector<cd> wgrid(N), wegrid(N), chigrid(N);
    double sum_w = 0.0, sum_we2 = 0.0;
    for (int ix = 0; ix < p.nx; ++ix) {
        double cx = std::cos(2.0 * PI * ix / p.nx);
        for (int iy = 0; iy < p.ny; ++iy) {
            double cy = std::cos(2.0 * PI * iy / p.ny);
            double eta_d = cx - cy;
            for (int iz = 0; iz < p.nz; ++iz) {
                double cz = std::cos(2.0 * PI * iz / p.nz);
                size_t i = (static_cast<size_t>(ix) * p.ny + iy) * p.nz + iz;
                double fp = fermi(eps[i] - mu);
                double w = fp * (1.0 - fp) / T_smear;
                wgrid[i] = cd(w, 0.0);
                wegrid[i] = cd(w * eta_d, 0.0);
                sum_w += w;
                sum_we2 += w * eta_d * eta_d;
                double qp2 = std::max(0.0, (4.0 + 2.0 * p.alpha_m) + 2.0 * (cx + cy + p.alpha_m * cz));
                chigrid[i] = cd(1.0 / (p.kappa2 + qp2), 0.0);
            }
        }
    }
    fft.exec(chigrid, false); fft.exec(wgrid, false); fft.exec(wegrid, false);
    std::vector<cd> cz(N), cdw(N);
    for (int i = 0; i < N; ++i) { cz[i] = chigrid[i] * wgrid[i]; cdw[i] = chigrid[i] * wegrid[i]; }
    fft.exec(cz, true); fft.exec(cdw, true);
    double num_z = 0.0, num_d = 0.0;
    for (int ix = 0; ix < p.nx; ++ix) {
        double cx = std::cos(2.0 * PI * ix / p.nx);
        for (int iy = 0; iy < p.ny; ++iy) {
            double cy = std::cos(2.0 * PI * iy / p.ny);
            double eta_d = cx - cy;
            for (int iz = 0; iz < p.nz; ++iz) {
                size_t i = (static_cast<size_t>(ix) * p.ny + iy) * p.nz + iz;
                double fp = fermi(eps[i] - mu);
                double w = fp * (1.0 - fp) / T_smear;
                num_z += w * cz[i].real();
                num_d += -w * eta_d * cdw[i].real();
            }
        }
    }
    double inv_N = 1.0 / static_cast<double>(N);
    double lz = (p.t * num_z * inv_N) / sum_w;
    double ld = (p.t * num_d * inv_N) / sum_we2;
    return {mu, sum_w * inv_N, sum_we2 * inv_N, lz, ld, (lz > 0 ? ld / lz : 0.0)};
}

// ------------------------- Full Eliashberg Solver at Temperature T -------------------------
// Solves M&L Eqs. (7.4)-(7.6) using exact 3D FFT in momentum + exact zero-padded 1D FFT
// in Matsubara frequency!
// Exploits exact symmetries:
//   chi(q, i*nu_d) is real, even in d, even under q -> -q
//   Sigma(p, -i*w_n) = Sigma*(p, i*w_n)
//   Phi(p, i*w_n) is real, even in w_n, and d_{x^2-y^2} symmetric
struct SolveResult {
    double T;
    int n_mats;
    double mu;
    double filling_achieved;
    double sigma_max_diff;
    int sigma_iters;
    double Z_node;
    double Z_antinode;
    double lambda_d;
    int eig_iters;
    double eig_resid;
};

int next_smooth(int x) {
    int n = 1;
    while (n < x) n *= 2;
    return n;
}

SolveResult solve_eliashberg_at_T(const ModelParams& p, double T,
                                  double sigma_tol = 1e-6, int sigma_maxit = 60,
                                  double eig_tol = 1e-6, int eig_maxit = 80,
                                  bool direct_check = false) {
    const int N = p.nx * p.ny * p.nz;
    int M = p.n_mats;
    if (p.auto_mats) {
        int need = static_cast<int>(std::ceil(p.omega_cut / (2.0 * PI * T)));
        M = std::clamp(need, p.n_mats, p.n_mats_cap);
    }
    const int Lf = next_smooth(4 * M); // zero-padded frequency FFT length (no wraparound aliasing)
    FFT3D fft3(p.nx, p.ny, p.nz);
    auto eps = build_dispersion(p);

    // Precompute chi(r, i*nu_d) for d = 0 .. 2*M-1 (real, since chi(q) is even in q).
    // Wait: chi(q) is invariant under q -> -q, so FFT(chi(q)) is purely real.
    std::vector<double> chi_r(static_cast<size_t>(2 * M) * N, 0.0);
    std::vector<cd> buf(N);
    for (int d = 0; d < 2 * M; ++d) {
        double nu = 2.0 * PI * d * T;
        for (int ix = 0; ix < p.nx; ++ix) {
            double cx = std::cos(2.0 * PI * ix / p.nx);
            for (int iy = 0; iy < p.ny; ++iy) {
                double cy = std::cos(2.0 * PI * iy / p.ny);
                for (int iz = 0; iz < p.nz; ++iz) {
                    double cz = std::cos(2.0 * PI * iz / p.nz);
                    double qp2 = std::max(0.0, (4.0 + 2.0 * p.alpha_m) + 2.0 * (cx + cy + p.alpha_m * cz));
                    double qm2 = std::max(0.0, (4.0 + 2.0 * p.alpha_m) - 2.0 * (cx + cy + p.alpha_m * cz));
                    double eta = (p.damping_mode == 0) ? (p.Tsf * std::sqrt(qm2)) : p.Tsf;
                    double cval = chi_matsubara_norm(p.kappa2 + qp2, p.kappa02, nu, eta);
                    buf[(static_cast<size_t>(ix) * p.ny + iy) * p.nz + iz] = cd(cval, 0.0);
                }
            }
        }
        // Convolution convention: (1/N) sum_k chi(p - k) G(k)
        // With unnormalized forward DFT: sum_k chi(p-k) G(k) = IDFT( DFT(chi) * DFT(G) ) * N
        // Since FFT3D::exec(false) computes sum_k f(k) e^{-ik.r} and exec(true) divides by N:
        //   IFFT( FFT(chi) * FFT(G) ) = sum_k chi(p-k) G(k)  (no extra 1/N).
        // So we multiply by 1/N to get (1/N) sum_k chi(p-k) G(k)!
        // Equivalently: transform chi -> chi_r = FFT(chi) / N, then for each step:
        //   G_r = FFT(G); S_r = chi_r * G_r; S = IFFT(S_r).
        fft3.exec(buf, false);
        double inv_N = 1.0 / static_cast<double>(N);
        size_t off = static_cast<size_t>(d) * N;
        for (int i = 0; i < N; ++i) chi_r[off + i] = buf[i].real() * inv_N;
    }

    // Precompute frequency FFT of chi_r(r, d) for each r (since chi_r is fixed!).
    // Store chi_rw[r * Lf + f] as complex<double>? Wait: chi_r(d) is real & even in d,
    // so its circular DFT of length Lf is REAL! That cuts memory & compute in half.
    std::vector<double> chi_rw(static_cast<size_t>(N) * Lf, 0.0);
    std::vector<cd> fbuf(Lf);
    for (int r = 0; r < N; ++r) {
        std::fill(fbuf.begin(), fbuf.end(), cd(0.0, 0.0));
        fbuf[0] = cd(chi_r[r], 0.0);
        for (int d = 1; d < 2 * M; ++d) {
            double v = chi_r[static_cast<size_t>(d) * N + r];
            fbuf[d] = cd(v, 0.0);
            fbuf[Lf - d] = cd(v, 0.0);
        }
        fft1d_pow2(fbuf.data(), Lf, false);
        size_t off = static_cast<size_t>(r) * Lf;
        for (int f = 0; f < Lf; ++f) chi_rw[off + f] = fbuf[f].real();
    }
    // Free chi_r unless direct_check is requested
    std::vector<double> chi_r_keep;
    if (direct_check) chi_r_keep = chi_r;
    chi_r.clear();
    chi_r.shrink_to_fit();

    // Bare chemical potential initialization
    auto fermi = [&](double x) {
        double z = x / T;
        if (z > 60.0) return 0.0;
        if (z < -60.0) return 1.0;
        return 1.0 / (std::exp(z) + 1.0);
    };
    double e_min = *std::min_element(eps.begin(), eps.end());
    double e_max = *std::max_element(eps.begin(), eps.end());
    // Precompute dispersion-independent reusable complex division (avoid std::complex div overhead)
    auto find_mu = [&](const std::vector<cd>& sigma, double mu_hint, bool has_hint) {
        double lo = e_min - 8.0 * T - 2.0;
        double hi = e_max + 8.0 * T + 2.0;
        auto eval_n = [&](double mu_test) {
            double n_acc = 0.0;
            for (int k = 0; k < N; ++k) {
                double xi = eps[k] - mu_test;
                n_acc += 2.0 * fermi(xi);
                double corr = 0.0;
                for (int n = 0; n < M; ++n) {
                    double wn = (2 * n + 1) * PI * T;
                    const cd& sg = sigma[static_cast<size_t>(n) * N + k];
                    double a = -(xi + sg.real());
                    double b = wn - sg.imag();
                    double gr = a / (a * a + b * b);
                    double g0r = (-xi) / (xi * xi + wn * wn);
                    corr += (gr - g0r);
                }
                n_acc += 4.0 * T * corr;
            }
            return n_acc / static_cast<double>(N);
        };
        if (has_hint) {
            double w = 0.15;
            if (eval_n(mu_hint - w) < p.filling && eval_n(mu_hint + w) > p.filling) {
                lo = mu_hint - w;
                hi = mu_hint + w;
            }
        }
        double mu = 0.5 * (lo + hi);
        for (int it = 0; it < 48; ++it) {
            mu = 0.5 * (lo + hi);
            double n_acc = eval_n(mu);
            if (std::fabs(n_acc - p.filling) < 1e-11 || (hi - lo) < 1e-12) break;
            if (n_acc < p.filling) lo = mu;
            else hi = mu;
        }
        return mu;
    };

    // Sigma(n, k) for n = 0..M-1 (positive fermionic Matsubara)
    std::vector<cd> sigma(static_cast<size_t>(M) * N, cd(0.0, 0.0));
    std::vector<cd> sigma_new(static_cast<size_t>(M) * N, cd(0.0, 0.0));
    std::vector<cd> Gr(static_cast<size_t>(M) * N, cd(0.0, 0.0));
    std::vector<cd> G_buf(N);
    double mu = find_mu(sigma, 0.0, false);
    double diff = 0.0;
    int s_it = 0;
    const double mix = 0.5;
    const double pref_sigma = p.g2chi0 * T; // g^2 * chi_0 * T (chi already normalized by chi_0)

    // Note: in M&L Eqs. (7.4)-(7.6), chi(q, i*nu_d) includes chi_0 and Eq. (7.3) keeps kappa_0^2!
    // chi_matsubara_norm ALREADY includes kappa_0^2 (pref = 2*kappa0^2/pi), so pref_sigma = g^2*chi_0*T!
    for (s_it = 1; s_it <= sigma_maxit; ++s_it) {
        // Compute G(n, k) and transform to real space Gr(n, r)
        for (int n = 0; n < M; ++n) {
            double wn = (2 * n + 1) * PI * T;
            size_t off = static_cast<size_t>(n) * N;
            for (int k = 0; k < N; ++k) {
                double a = -(eps[k] - mu + sigma[off + k].real());
                double b = wn - sigma[off + k].imag();
                double invd = 1.0 / (a * a + b * b);
                G_buf[k] = cd(a * invd, -b * invd);
            }
            fft3.exec(G_buf, false);
            for (int r = 0; r < N; ++r) Gr[off + r] = G_buf[r];
        }

        // For each r, perform 1D circular convolution in Matsubara frequency:
        //   indices j = 0..M-1 correspond to +w_j = (2j+1)pi T -> G_r(j, r)
        //   indices j = Lf - 1 - m (m=0..M-1) correspond to -w_m = -(2m+1)pi T -> conj(G_r(m, r))
        // Wait: careful! FFT(G_r) expects a real-space G_r(-w_m, r). Is G_r(-w_m, r) = conj(G_r(+w_m, r))?
        // YES, because G(k, -w_m) = conj(G(k, +w_m)) and G(k) is even under k -> -k, so:
        //   sum_k G(k, -w_m) e^{-ik.r} = sum_k conj(G(-k, +w_m)) e^{i(-k).r} = conj(sum_k G(k, +w_m) e^{-ik.r}).
        // Let's index j in [0, 2M-1]: slot m = 0..M-1 holds +w_m, slot Lf-1-m holds -w_m.
        // Difference between slot n and slot (Lf-1-m) mod Lf is n + m + 1 = (w_n - (-w_m))/(2pi T). EXACT!
        for (int r = 0; r < N; ++r) {
            std::fill(fbuf.begin(), fbuf.end(), cd(0.0, 0.0));
            for (int n = 0; n < M; ++n) {
                cd v = Gr[static_cast<size_t>(n) * N + r];
                fbuf[n] = v;
                fbuf[Lf - 1 - n] = std::conj(v);
            }
            fft1d_pow2(fbuf.data(), Lf, false);
            size_t coff = static_cast<size_t>(r) * Lf;
            for (int f = 0; f < Lf; ++f) fbuf[f] *= chi_rw[coff + f];
            fft1d_pow2(fbuf.data(), Lf, true);
            for (int n = 0; n < M; ++n) {
                Gr[static_cast<size_t>(n) * N + r] = pref_sigma * fbuf[n];
            }
        }

        // Transform Sigma(n, r) back to momentum space
        diff = 0.0;
        for (int n = 0; n < M; ++n) {
            size_t off = static_cast<size_t>(n) * N;
            for (int r = 0; r < N; ++r) G_buf[r] = Gr[off + r];
            fft3.exec(G_buf, true);
            for (int k = 0; k < N; ++k) {
                cd sn = G_buf[k];
                double d = std::abs(sn - sigma[off + k]);
                if (d > diff) diff = d;
                sigma_new[off + k] = (1.0 - mix) * sigma[off + k] + mix * sn;
            }
        }
        sigma.swap(sigma_new);
        mu = find_mu(sigma, mu, true);
        if (diff < sigma_tol && s_it >= 4) break;
    }

    // Optional direct O(M^2) cross-check of the frequency convolution at r=0 for n=0
    if (direct_check && !chi_r_keep.empty()) {
        double max_rel = 0.0;
        for (int n = 0; n < M; ++n) {
            double wn = (2 * n + 1) * PI * T;
            size_t off = static_cast<size_t>(n) * N;
            for (int k = 0; k < N; ++k) G_buf[k] = 1.0 / (cd(0.0, wn) - (eps[k] - mu) - sigma[off + k]);
            fft3.exec(G_buf, false);
            Gr[off] = G_buf[0];
        }
        for (int n = 0; n < std::min(M, 8); ++n) {
            cd acc(0.0, 0.0);
            for (int m = 0; m < M; ++m) {
                int dp = std::abs(n - m);
                int dm = n + m + 1;
                acc += chi_r_keep[static_cast<size_t>(dp) * N] * Gr[static_cast<size_t>(m) * N];
                acc += chi_r_keep[static_cast<size_t>(dm) * N] * std::conj(Gr[static_cast<size_t>(m) * N]);
            }
            acc *= pref_sigma;
            // Recompute via FFT for r=0
            std::fill(fbuf.begin(), fbuf.end(), cd(0.0, 0.0));
            for (int m = 0; m < M; ++m) { fbuf[m] = Gr[static_cast<size_t>(m) * N]; fbuf[Lf - 1 - m] = std::conj(Gr[static_cast<size_t>(m) * N]); }
            fft1d_pow2(fbuf.data(), Lf, false);
            for (int f = 0; f < Lf; ++f) fbuf[f] *= chi_rw[f];
            fft1d_pow2(fbuf.data(), Lf, true);
            cd fft_v = pref_sigma * fbuf[n];
            double err = std::abs(acc - fft_v) / std::max(1.0, std::abs(acc));
            if (err > max_rel) max_rel = err;
        }
        std::cerr << "[direct_check] max_rel_freq_conv_err=" << max_rel << "\n";
    }

    // Achieve filling readout & quasiparticle weights Z = 1 - Im Sigma(p, i*w_0)/w_0
    double n_ach = 0.0;
    std::vector<double> G2(static_cast<size_t>(M) * N);
    for (int k = 0; k < N; ++k) {
        double xi = eps[k] - mu;
        n_ach += 2.0 * fermi(xi);
        double corr = 0.0;
        for (int n = 0; n < M; ++n) {
            double wn = (2 * n + 1) * PI * T;
            cd G = 1.0 / (cd(0.0, wn) - xi - sigma[static_cast<size_t>(n) * N + k]);
            cd G0 = 1.0 / cd(-xi, wn);
            corr += (G.real() - G0.real());
            G2[static_cast<size_t>(n) * N + k] = std::norm(G);
        }
        n_ach += 4.0 * T * corr;
    }
    n_ach /= static_cast<double>(N);
    double w0 = PI * T;
    int idx_node = (p.nx / 4) * p.ny * p.nz + (p.ny / 4) * p.nz;
    int idx_anti = (p.nx / 2) * p.ny * p.nz;
    double Z_node = 1.0 - sigma[idx_node].imag() / w0;
    double Z_anti = 1.0 - sigma[idx_anti].imag() / w0;

    // Linearized d_{x^2-y^2} gap equation (M&L Eq. 7.6, singlet prefactor -g^2):
    //   Lambda * Phi(p, i*w_n) = -g^2*chi_0*T * (1/N) sum_{m,k} chi(p-k, i*w_n-i*w_m) |G(k,i*w_m)|^2 Phi(k,i*w_m)
    std::vector<double> phi(static_cast<size_t>(M) * N, 0.0);
    std::vector<double> phi_new(static_cast<size_t>(M) * N, 0.0);
    auto enforce_dwave_and_norm = [&](std::vector<double>& v) {
        double nrm2 = 0.0;
        for (int n = 0; n < M; ++n) {
            size_t off = static_cast<size_t>(n) * N;
            for (int ix = 0; ix < p.nx; ++ix) {
                for (int iy = 0; iy <= ix && iy < p.ny; ++iy) {
                    int mx = (p.nx - ix) % p.nx;
                    int my = (p.ny - iy) % p.ny;
                    for (int iz = 0; iz < p.nz; ++iz) {
                        int mz = (p.nz - iz) % p.nz;
                        if (ix == iy) {
                            v[off + (ix * p.ny + iy) * p.nz + iz] = 0.0;
                            continue;
                        }
                        double s = 0.0;
                        int cnt = 0;
                        int xs[2] = {ix, mx}, ys[2] = {iy, my}, zs[2] = {iz, mz};
                        for (int a = 0; a < 2; ++a)
                            for (int b = 0; b < 2; ++b)
                                for (int c = 0; c < 2; ++c) {
                                    s += v[off + (xs[a] * p.ny + ys[b]) * p.nz + zs[c]];
                                    s -= v[off + (ys[b] * p.ny + xs[a]) * p.nz + zs[c]];
                                    cnt += 2;
                                }
                        double val = s / static_cast<double>(cnt);
                        for (int a = 0; a < 2; ++a)
                            for (int b = 0; b < 2; ++b)
                                for (int c = 0; c < 2; ++c) {
                                    v[off + (xs[a] * p.ny + ys[b]) * p.nz + zs[c]] = val;
                                    v[off + (ys[b] * p.ny + xs[a]) * p.nz + zs[c]] = -val;
                                }
                    }
                }
            }
            for (int k = 0; k < N; ++k) nrm2 += v[off + k] * v[off + k];
        }
        double nrm = std::sqrt(nrm2);
        if (nrm > 0.0) {
            double inv = 1.0 / nrm;
            for (double& x : v) x *= inv;
        }
    };

    for (int n = 0; n < M; ++n) {
        double wn = (2 * n + 1) * PI * T;
        double wt = 1.0 / (1.0 + (wn / p.Tsf) * (wn / p.Tsf));
        size_t off = static_cast<size_t>(n) * N;
        for (int ix = 0; ix < p.nx; ++ix) {
            double cx = std::cos(2.0 * PI * ix / p.nx);
            for (int iy = 0; iy < p.ny; ++iy) {
                double cy = std::cos(2.0 * PI * iy / p.ny);
                double dval = (cx - cy) * wt;
                for (int iz = 0; iz < p.nz; ++iz) {
                    phi[off + (ix * p.ny + iy) * p.nz + iz] = dval;
                }
            }
        }
    }
    enforce_dwave_and_norm(phi);

    double lam = 0.0, resid = 1.0;
    int e_it = 0;
    for (e_it = 1; e_it <= eig_maxit; ++e_it) {
        for (int n = 0; n < M; ++n) {
            size_t off = static_cast<size_t>(n) * N;
            for (int k = 0; k < N; ++k) G_buf[k] = cd(G2[off + k] * phi[off + k], 0.0);
            fft3.exec(G_buf, false);
            for (int r = 0; r < N; ++r) Gr[off + r] = G_buf[r];
        }
        for (int r = 0; r < N; ++r) {
            std::fill(fbuf.begin(), fbuf.end(), cd(0.0, 0.0));
            for (int n = 0; n < M; ++n) {
                cd v = Gr[static_cast<size_t>(n) * N + r];
                fbuf[n] = v;
                fbuf[Lf - 1 - n] = v; // Phi and |G|^2 are real and EVEN in w_n!
            }
            fft1d_pow2(fbuf.data(), Lf, false);
            size_t coff = static_cast<size_t>(r) * Lf;
            for (int f = 0; f < Lf; ++f) fbuf[f] *= chi_rw[coff + f];
            fft1d_pow2(fbuf.data(), Lf, true);
            for (int n = 0; n < M; ++n) {
                Gr[static_cast<size_t>(n) * N + r] = (-pref_sigma) * fbuf[n];
            }
        }
        double rq = 0.0;
        for (int n = 0; n < M; ++n) {
            size_t off = static_cast<size_t>(n) * N;
            for (int r = 0; r < N; ++r) G_buf[r] = Gr[off + r];
            fft3.exec(G_buf, true);
            for (int k = 0; k < N; ++k) {
                double val = G_buf[k].real();
                phi_new[off + k] = val;
                rq += phi[off + k] * val;
            }
        }
        double r2 = 0.0;
        for (size_t i = 0; i < phi.size(); ++i) {
            double d = phi_new[i] - rq * phi[i];
            r2 += d * d;
        }
        resid = std::sqrt(r2) / std::max(1e-12, std::fabs(rq));
        lam = rq;
        phi.swap(phi_new);
        enforce_dwave_and_norm(phi);
        if (resid < eig_tol && e_it >= 4) break;
    }

    return {T, M, mu, n_ach, diff, s_it, Z_node, Z_anti, lam, e_it, resid};
}

// Find T_c where Lambda(T_c) = 1 via bracket + Brent/secant-bisection
struct TcResult {
    bool found;
    double Tc;
    double Tc_over_Tsf;
    double lam_lo, T_lo;
    double lam_hi, T_hi;
    double Z_node, Z_anti;
    int evals;
    int n_mats_at_Tc;
    int sigma_iters;
    double sigma_diff;
    int eig_iters;
    double eig_resid;
};

TcResult find_Tc(const ModelParams& p, double T_lo = 0.015, double T_hi = 0.40,
                 double T_tol = 2e-4, double sigma_tol = 1e-5, double eig_tol = 1e-5,
                 int sigma_maxit = 120, int eig_maxit = 160) {
    int evals = 0;
    auto r_hi = solve_eliashberg_at_T(p, T_hi, sigma_tol, sigma_maxit, eig_tol, eig_maxit);
    ++evals;
    if (r_hi.lambda_d >= 1.0) {
        return {false, T_hi, T_hi / p.Tsf, r_hi.lambda_d, T_hi, r_hi.lambda_d, T_hi, r_hi.Z_node, r_hi.Z_antinode, evals, r_hi.n_mats, r_hi.sigma_iters, r_hi.sigma_max_diff, r_hi.eig_iters, r_hi.eig_resid};
    }
    auto r_lo = solve_eliashberg_at_T(p, T_lo, sigma_tol, sigma_maxit, eig_tol, eig_maxit);
    ++evals;
    if (r_lo.lambda_d < 1.0) {
        return {false, 0.0, 0.0, r_lo.lambda_d, T_lo, r_hi.lambda_d, T_hi, r_lo.Z_node, r_lo.Z_antinode, evals, r_lo.n_mats, r_lo.sigma_iters, r_lo.sigma_max_diff, r_lo.eig_iters, r_lo.eig_resid};
    }
    double a = T_lo, b = T_hi;
    double fa = r_lo.lambda_d - 1.0, fb = r_hi.lambda_d - 1.0;
    SolveResult last = r_lo;
    for (int it = 0; it < 24; ++it) {
        if ((b - a) <= T_tol * std::max(0.01, 0.5 * (a + b))) break;
        // Log-linear secant safeguarded by bisection (since Lambda(T) ~ -ln T)
        double m = 0.5 * (a + b);
        if (std::fabs(fa - fb) > 1e-6) {
            double log_sec = std::log(a) + (0.0 - fa) * (std::log(b) - std::log(a)) / (fb - fa);
            double s = std::exp(log_sec);
            if (s > a + 0.12 * (b - a) && s < b - 0.12 * (b - a)) m = s;
        }
        auto rm = solve_eliashberg_at_T(p, m, sigma_tol, sigma_maxit, eig_tol, eig_maxit);
        ++evals;
        double fm = rm.lambda_d - 1.0;
        last = rm;
        if (std::fabs(fm) < 1e-4) {
            return {true, m, m / p.Tsf, r_lo.lambda_d, T_lo, r_hi.lambda_d, T_hi, rm.Z_node, rm.Z_antinode, evals, rm.n_mats, rm.sigma_iters, rm.sigma_max_diff, rm.eig_iters, rm.eig_resid};
        }
        if (fm > 0.0) { a = m; fa = fm; }
        else { b = m; fb = fm; }
    }
    double Tc = 0.5 * (a + b);
    return {true, Tc, Tc / p.Tsf, r_lo.lambda_d, T_lo, r_hi.lambda_d, T_hi, last.Z_node, last.Z_antinode, evals, last.n_mats, last.sigma_iters, last.sigma_max_diff, last.eig_iters, last.eig_resid};
}

void write_tc_json(std::ostream& os, const ModelParams& p, const TcResult& r, const LambdaResult& lr) {
    os << std::setprecision(10)
       << "{\"alpha_t\":" << p.alpha_t
       << ",\"alpha_m\":" << p.alpha_m
       << ",\"kappa2\":" << p.kappa2
       << ",\"g2chi0\":" << p.g2chi0
       << ",\"damping_mode\":" << p.damping_mode
       << ",\"nx\":" << p.nx
       << ",\"n_mats\":" << r.n_mats_at_Tc
       << ",\"found\":" << (r.found ? "true" : "false")
       << ",\"Tc\":" << r.Tc
       << ",\"Tc_over_Tsf\":" << r.Tc_over_Tsf
       << ",\"Z_node\":" << r.Z_node
       << ",\"Z_anti\":" << r.Z_anti
       << ",\"lambda_Z_star\":" << lr.lambda_Z_star
       << ",\"lambda_d_star\":" << lr.lambda_d_star
       << ",\"lambda_ratio\":" << lr.ratio
       << ",\"sigma_iters\":" << r.sigma_iters
       << ",\"sigma_diff\":" << r.sigma_diff
       << ",\"eig_iters\":" << r.eig_iters
       << ",\"eig_resid\":" << r.eig_resid
       << ",\"evals\":" << r.evals
       << "}";
}

} // namespace

int main(int argc, char** argv) {
    std::string mode = (argc > 1) ? argv[1] : "full";
    std::string out_path = (argc > 2) ? argv[2] : "";

    std::ostream* out = &std::cout;
    std::ofstream ofs;
    if (!out_path.empty()) {
        ofs.open(out_path);
        if (!ofs) { std::cerr << "Cannot open " << out_path << "\n"; return 1; }
        out = &ofs;
    }

    if (mode == "bench") {
        // Quick benchmark vs M&L Fig. 1a (cond-mat/0207556v1, p. 19):
        // kappa^2=0.25, g^2*chi0/t=5, T_sf=(2/3)t, kappa_0^2=12, t'=0.45t, n=1.1
        ModelParams p;
        p.nx = p.ny = p.nz = 16;
        p.n_mats = 48;
        p.auto_mats = true;
        p.omega_cut = 10.0;
        p.n_mats_cap = 512;
        p.kappa2 = 0.25;
        p.g2chi0 = 5.0;
        auto s0 = solve_eliashberg_at_T(p, 0.16, 1e-6, 60, 1e-6, 80, true);
        std::cerr << "Single point (2D, T=0.16, M=" << s0.n_mats << "): lam=" << s0.lambda_d
                  << " mu=" << s0.mu << " n=" << s0.filling_achieved
                  << " s_it=" << s0.sigma_iters << " e_it=" << s0.eig_iters
                  << " Z_node=" << s0.Z_node << " Z_anti=" << s0.Z_antinode << "\n";
        double corners[4][2] = {{0.0,0.0},{1.0,0.0},{0.0,1.0},{1.0,1.0}};
        for (auto& c : corners) {
            p.alpha_t = c[0]; p.alpha_m = c[1];
            auto r = find_Tc(p, 0.015, 0.35, 3e-4, 1e-5, 1e-5);
            auto lr = compute_static_lambdas(p);
            std::cerr << "  at=" << c[0] << " am=" << c[1]
                      << " Tc/Tsf=" << r.Tc_over_Tsf << " (found=" << r.found
                      << ", evals=" << r.evals << ", M=" << r.n_mats_at_Tc
                      << ", ld*/lz*=" << lr.ratio << ")\n";
        }
        return 0;
    }

    // Also allow running a single independent sweep chunk for parallel Slurm execution
    // while keeping deterministic single-thread output identical to `full`.
    if (mode == "xchk") {
        ModelParams p;
        p.nx = p.ny = p.nz = 8; p.n_mats = 16; p.auto_mats = false;
        p.alpha_t = 0.25; p.alpha_m = 0.25; p.kappa2 = 0.25; p.g2chi0 = 5.0;
        auto s = solve_eliashberg_at_T(p, 0.15, 1e-10, 120, 1e-10, 150, true);
        auto lr = compute_static_lambdas(p);
        auto lrn = compute_static_lambdas_nocut(p);
        *out << std::setprecision(14)
             << "{\"alpha_t\":0.25,\"alpha_m\":0.25,\"kappa2\":0.25,\"g2chi0\":5.0,\"T\":0.15,\"n_mats\":16,"
             << "\"mu\":" << s.mu << ",\"filling\":" << s.filling_achieved
             << ",\"sigma_diff\":" << s.sigma_max_diff << ",\"sigma_iters\":" << s.sigma_iters
             << ",\"Z_node\":" << s.Z_node << ",\"Z_anti\":" << s.Z_antinode
             << ",\"lambda_d\":" << s.lambda_d << ",\"eig_resid\":" << s.eig_resid
             << ",\"static_lambda_Z_star\":" << lr.lambda_Z_star
             << ",\"static_lambda_d_star\":" << lr.lambda_d_star
             << ",\"static_ratio\":" << lr.ratio
             << ",\"static_nocut_lambda_Z_star\":" << lrn.lambda_Z_star
             << ",\"static_nocut_lambda_d_star\":" << lrn.lambda_d_star
             << ",\"static_nocut_ratio\":" << lrn.ratio << "}\n";
        return 0;
    }
    if (mode.rfind("pointx:", 0) == 0) {
        // pointx:nx:nmats:auto:ocut:ncap:at:am:k2:g2:damp:Tlo:Thi:Ttol:stol:etol:smax:emax
        std::stringstream ss(mode.substr(7));
        std::string tok;
        std::vector<double> args;
        while (std::getline(ss, tok, ':')) args.push_back(std::stod(tok));
        if (args.size() != 17) { std::cerr << "bad pointx args\n"; return 1; }
        ModelParams p;
        p.nx = p.ny = p.nz = static_cast<int>(args[0]);
        p.n_mats = static_cast<int>(args[1]);
        p.auto_mats = (args[2] > 0.5);
        p.omega_cut = args[3]; p.n_mats_cap = static_cast<int>(args[4]);
        p.alpha_t = args[5]; p.alpha_m = args[6];
        p.kappa2 = args[7]; p.g2chi0 = args[8];
        p.damping_mode = static_cast<int>(args[9]);
        auto r = find_Tc(p, args[10], args[11], args[12], args[13], args[14],
                         static_cast<int>(args[15]), static_cast<int>(args[16]));
        auto lr = compute_static_lambdas(p);
        write_tc_json(*out, p, r, lr);
        *out << "\n";
        return 0;
    }
    if (mode.rfind("point:", 0) == 0) {
        // point:nx:nmats:auto:at:am:k2:g2:damp:Tlo:Thi:Ttol:stol:etol
        std::stringstream ss(mode.substr(6));
        std::string tok;
        std::vector<double> args;
        while (std::getline(ss, tok, ':')) args.push_back(std::stod(tok));
        if (args.size() != 13) { std::cerr << "bad point args\n"; return 1; }
        ModelParams p;
        p.nx = p.ny = p.nz = static_cast<int>(args[0]);
        p.n_mats = static_cast<int>(args[1]);
        p.auto_mats = (args[2] > 0.5);
        p.omega_cut = 10.0; p.n_mats_cap = 512;
        p.alpha_t = args[3]; p.alpha_m = args[4];
        p.kappa2 = args[5]; p.g2chi0 = args[6];
        p.damping_mode = static_cast<int>(args[7]);
        auto r = find_Tc(p, args[8], args[9], args[10], args[11], args[12]);
        auto lr = compute_static_lambdas(p);
        write_tc_json(*out, p, r, lr);
        *out << "\n";
        return 0;
    }
    if (mode == "static48") {
        double alphas[] = {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0};
        double k2s[] = {0.25, 0.50, 1.00};
        *out << "[\n";
        bool first = true;
        for (double k2 : k2s) {
            for (double a : alphas) {
                ModelParams p; p.nx = p.ny = p.nz = 48; p.alpha_t = a; p.alpha_m = a; p.kappa2 = k2;
                auto lr = compute_static_lambdas(p, 0.1);
                if (!first) *out << ",\n";
                first = false;
                *out << std::setprecision(10)
                     << "  {\"alpha\":" << a << ",\"kappa2\":" << k2
                     << ",\"mu\":" << lr.mu << ",\"fs_avg_1\":" << lr.fs_avg_1
                     << ",\"fs_avg_eta2\":" << lr.fs_avg_eta2
                     << ",\"lambda_Z_star\":" << lr.lambda_Z_star
                     << ",\"lambda_d_star\":" << lr.lambda_d_star
                     << ",\"lambda_ratio\":" << lr.ratio << "}";
            }
        }
        *out << "\n]\n";
        return 0;
    }
    if (mode == "pderiv") {
        double k2s[] = {0.25, 0.50}; double gs[] = {3.5, 5.0}; double a0s[] = {0.15, 0.25, 0.35}; double h = 0.02;
        *out << "[\n";
        bool first = true;
        for (size_t idx = 0; idx < 2; ++idx) {
            for (double a0 : a0s) {
                double pts[5][2] = {{a0,a0},{a0-h,a0},{a0+h,a0},{a0,a0-h},{a0,a0+h}};
                double tcs[5]; bool oks[5];
                for (int j = 0; j < 5; ++j) {
                    ModelParams p; p.nx = p.ny = p.nz = 16; p.n_mats = 48; p.auto_mats = true; p.omega_cut = 10.0; p.n_mats_cap = 512;
                    p.alpha_t = pts[j][0]; p.alpha_m = pts[j][1]; p.kappa2 = k2s[idx]; p.g2chi0 = gs[idx];
                    auto r = find_Tc(p, 0.010, 0.35, 1.5e-4, 1e-6, 1e-6);
                    tcs[j] = r.Tc_over_Tsf; oks[j] = r.found;
                }
                double d_at = (tcs[2] - tcs[1]) / (2.0 * h);
                double d_am = (tcs[4] - tcs[3]) / (2.0 * h);
                if (!first) *out << ",\n";
                first = false;
                *out << std::setprecision(10)
                     << "  {\"kappa2\":" << k2s[idx] << ",\"g2chi0\":" << gs[idx]
                     << ",\"alpha0\":" << a0 << ",\"h\":" << h
                     << ",\"all_found\":" << ((oks[0]&&oks[1]&&oks[2]&&oks[3]&&oks[4]) ? "true" : "false")
                     << ",\"Tc_over_Tsf_0\":" << tcs[0] << ",\"dTc_dalpha_t\":" << d_at
                     << ",\"dTc_dalpha_m\":" << d_am
                     << ",\"dlnTc_dalpha_t\":" << (tcs[0] > 0 ? d_at / tcs[0] : 0.0)
                     << ",\"dlnTc_dalpha_m\":" << (tcs[0] > 0 ? d_am / tcs[0] : 0.0) << "}";
            }
        }
        *out << "\n]\n";
        return 0;
    }

    // Full production run outputting deterministic JSON
    *out << "{\n";
    *out << "  \"model\": \"Monthoux-Lonzarich PRB 66, 224504 (2002) [cond-mat/0207556v1]\",\n";
    *out << "  \"parameters_fixed\": {\"t\":1.0,\"tp\":0.45,\"filling\":1.1,\"kappa02\":12.0,\"Tsf\":0.6666666666666666},\n";

    // 1. Single-point reference trace for exact Python cross-check (small 8^3, M=16, exact match)
    {
        ModelParams p;
        p.nx = p.ny = p.nz = 8;
        p.n_mats = 16;
        p.auto_mats = false;
        p.alpha_t = 0.25;
        p.alpha_m = 0.25;
        p.kappa2 = 0.25;
        p.g2chi0 = 5.0;
        auto s = solve_eliashberg_at_T(p, 0.15, 1e-10, 120, 1e-10, 150, true);
        auto lr = compute_static_lambdas(p);
        auto lrn = compute_static_lambdas_nocut(p);
        *out << std::setprecision(14)
             << "  \"python_crosscheck_8x8x8\": {"
             << "\"alpha_t\":0.25,\"alpha_m\":0.25,\"kappa2\":0.25,\"g2chi0\":5.0,\"T\":0.15,\"n_mats\":16,"
             << "\"mu\":" << s.mu << ",\"filling\":" << s.filling_achieved
             << ",\"sigma_diff\":" << s.sigma_max_diff << ",\"sigma_iters\":" << s.sigma_iters
             << ",\"Z_node\":" << s.Z_node << ",\"Z_anti\":" << s.Z_antinode
             << ",\"lambda_d\":" << s.lambda_d << ",\"eig_resid\":" << s.eig_resid
             << ",\"static_lambda_Z_star\":" << lr.lambda_Z_star
             << ",\"static_lambda_d_star\":" << lr.lambda_d_star
             << ",\"static_ratio\":" << lr.ratio
             << ",\"static_nocut_lambda_Z_star\":" << lrn.lambda_Z_star
             << ",\"static_nocut_lambda_d_star\":" << lrn.lambda_d_star
             << ",\"static_nocut_ratio\":" << lrn.ratio
             << "},\n";
    }

    // 2. Grid and Matsubara convergence study at (alpha_t, alpha_m) in {(0,0), (0.2,0.2), (1,1)}
    *out << "  \"convergence\": [\n";
    {
        struct Cfg { int n; int m; double at; double am; };
        Cfg cfgs[] = {
            {12, 32, 0.0, 0.0}, {16, 32, 0.0, 0.0}, {16, 64, 0.0, 0.0}, {16, 128, 0.0, 0.0}, {24, 32, 0.0, 0.0},
            {16, 32, 0.2, 0.2}, {16, 64, 0.2, 0.2}, {24, 32, 0.2, 0.2},
            {16, 32, 1.0, 1.0}, {16, 64, 1.0, 1.0}, {16, 128, 1.0, 1.0}, {24, 32, 1.0, 1.0}
        };
        for (size_t i = 0; i < sizeof(cfgs)/sizeof(cfgs[0]); ++i) {
            ModelParams p;
            p.nx = p.ny = p.nz = cfgs[i].n;
            p.n_mats = cfgs[i].m;
            p.auto_mats = false;
            p.alpha_t = cfgs[i].at;
            p.alpha_m = cfgs[i].am;
            p.kappa2 = 0.25;
            p.g2chi0 = 5.0;
            auto r = find_Tc(p, 0.02, 0.35, 2e-4, 1e-6, 1e-6);
            auto lr = compute_static_lambdas(p);
            *out << "    ";
            write_tc_json(*out, p, r, lr);
            *out << (i + 1 < sizeof(cfgs)/sizeof(cfgs[0]) ? ",\n" : "\n");
        }
    }
    *out << "  ],\n";

    // 3. Full M&L Fig. 1a diagonal & surface sweep: kappa^2 = 0.25, g^2*chi0/t = 5.0 (16^3, M=64..128)
    *out << "  \"ml_fig1a_surface\": [\n";
    {
        double vals[] = {0.0, 0.2, 0.4, 0.6, 0.8, 1.0};
        bool first = true;
        for (double at : vals) {
            for (double am : vals) {
                ModelParams p;
                p.nx = p.ny = p.nz = 16;
                p.n_mats = 48;
                p.auto_mats = true;
                p.omega_cut = 10.0;
                p.n_mats_cap = 512;
                p.alpha_t = at;
                p.alpha_m = am;
                p.kappa2 = 0.25;
                p.g2chi0 = 5.0;
                auto r = find_Tc(p, 0.015, 0.35, 2.5e-4, 1e-5, 1e-5);
                auto lr = compute_static_lambdas(p);
                if (!first) *out << ",\n";
                first = false;
                *out << "    ";
                write_tc_json(*out, p, r, lr);
            }
        }
        *out << "\n";
    }
    *out << "  ],\n";

    // 4. Fine diagonal sweep alpha_t = alpha_m = alpha across weak-to-strong coupling
    //    AND Hertz-Millis damping comparison (rebracketed to T_lo=0.003, n_mats_cap=512, step 0.05)!
    *out << "  \"anisotropy_coupling_sweeps\": [\n";
    {
        struct Sweep { double kappa2; double g2chi0; int damp; double Tlo; double Thi; };
        Sweep sweeps[] = {
            {0.25, 2.5, 0, 0.003, 0.20},
            {0.25, 3.5, 0, 0.010, 0.25},
            {0.25, 5.0, 0, 0.015, 0.35},
            {0.50, 5.0, 0, 0.010, 0.30},
            {0.50, 10.0, 0, 0.015, 0.45},
            {1.00, 10.0, 0, 0.015, 0.40},
            {0.25, 5.0, 1, 0.003, 0.35}, // Hertz-Millis constant damping eta = Tsf
            {0.50, 10.0, 1, 0.010, 0.45}
        };
        double alphas[] = {0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00};
        bool first = true;
        for (auto& sw : sweeps) {
            for (double a : alphas) {
                ModelParams p;
                p.nx = p.ny = p.nz = 16;
                p.n_mats = 48;
                p.auto_mats = true;
                p.omega_cut = 10.0;
                p.n_mats_cap = 512;
                p.alpha_t = a;
                p.alpha_m = a;
                p.kappa2 = sw.kappa2;
                p.g2chi0 = sw.g2chi0;
                p.damping_mode = sw.damp;
                auto r = find_Tc(p, sw.Tlo, sw.Thi, 2.5e-4, 1e-5, 1e-5);
                auto lr = compute_static_lambdas(p);
                if (!first) *out << ",\n";
                first = false;
                *out << "    ";
                write_tc_json(*out, p, r, lr);
            }
        }
        *out << "\n";
    }
    *out << "  ],\n";

    // 5. High-resolution static lambda_Z*, lambda_d* (M&L Eqs. 3.1-3.12) on 48x48x48 grid
    //    matching M&L Fig. 3 (kappa^2=0.25) across alpha_t = alpha_m = 0..1!
    *out << "  \"static_lambdas_48x48x48\": [\n";
    {
        double alphas[] = {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0};
        double k2s[] = {0.25, 0.50, 1.00};
        bool first = true;
        for (double k2 : k2s) {
            for (double a : alphas) {
                ModelParams p;
                p.nx = p.ny = p.nz = 48;
                p.alpha_t = a;
                p.alpha_m = a;
                p.kappa2 = k2;
                auto lr = compute_static_lambdas(p, 0.1);
                if (!first) *out << ",\n";
                first = false;
                *out << std::setprecision(10)
                     << "    {\"alpha\":" << a << ",\"kappa2\":" << k2
                     << ",\"mu\":" << lr.mu
                     << ",\"fs_avg_1\":" << lr.fs_avg_1
                     << ",\"fs_avg_eta2\":" << lr.fs_avg_eta2
                     << ",\"lambda_Z_star\":" << lr.lambda_Z_star
                     << ",\"lambda_d_star\":" << lr.lambda_d_star
                     << ",\"lambda_ratio\":" << lr.ratio << "}";
            }
        }
        *out << "\n";
    }
    *out << "  ],\n";

    // 6. Electronic-only (alpha_m fixed) vs magnetic-only (alpha_t fixed) derivative decomposition
    //    around 115-like anisotropy alpha_0 = 0.25, 0.35
    *out << "  \"partial_derivatives\": [\n";
    {
        double k2s[] = {0.25, 0.50};
        double gs[] = {3.5, 5.0};
        double a0s[] = {0.15, 0.25, 0.35};
        double h = 0.02;
        bool first = true;
        for (size_t idx = 0; idx < 2; ++idx) {
            double k2 = k2s[idx];
            double gv = gs[idx];
            for (double a0 : a0s) {
                double pts[5][2] = {{a0,a0},{a0-h,a0},{a0+h,a0},{a0,a0-h},{a0,a0+h}};
                double tcs[5];
                bool oks[5];
                for (int j = 0; j < 5; ++j) {
                    ModelParams p;
                    p.nx = p.ny = p.nz = 16;
                    p.n_mats = 48;
                    p.auto_mats = true;
                    p.omega_cut = 10.0;
                    p.n_mats_cap = 512;
                    p.alpha_t = pts[j][0];
                    p.alpha_m = pts[j][1];
                    p.kappa2 = k2;
                    p.g2chi0 = gv;
                    auto r = find_Tc(p, 0.010, 0.35, 1.5e-4, 1e-6, 1e-6);
                    tcs[j] = r.Tc_over_Tsf;
                    oks[j] = r.found;
                }
                double d_at = (tcs[2] - tcs[1]) / (2.0 * h);
                double d_am = (tcs[4] - tcs[3]) / (2.0 * h);
                if (!first) *out << ",\n";
                first = false;
                *out << std::setprecision(10)
                     << "    {\"kappa2\":" << k2 << ",\"g2chi0\":" << gv
                     << ",\"alpha0\":" << a0 << ",\"h\":" << h
                     << ",\"all_found\":" << ((oks[0]&&oks[1]&&oks[2]&&oks[3]&&oks[4]) ? "true" : "false")
                     << ",\"Tc_over_Tsf_0\":" << tcs[0]
                     << ",\"dTc_dalpha_t\":" << d_at
                     << ",\"dTc_dalpha_m\":" << d_am
                     << ",\"dlnTc_dalpha_t\":" << (tcs[0] > 0 ? d_at / tcs[0] : 0.0)
                     << ",\"dlnTc_dalpha_m\":" << (tcs[0] > 0 ? d_am / tcs[0] : 0.0) << "}";
            }
        }
        *out << "\n";
    }
    *out << "  ]\n";
    *out << "}\n";
    return 0;
}
